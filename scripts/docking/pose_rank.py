#!/usr/bin/env python3
"""Step 5b: Global pose ranking, spyrmsd 3x3 Top-1 convergence matrix, and multi-mode clustering."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any

import numpy as np

from common import atomic_write_json, get_cfg, run_cmd
from docking.redocking import compute_inplace_symm_rmsd

VINA_ROW_RE = re.compile(r"^\s*(\d+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*$")


def parse_vina_log(log_path: Path, run_idx: int, seed: int) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = VINA_ROW_RE.match(line)
        if m:
            rows.append(
                {
                    "run": run_idx,
                    "seed": seed,
                    "mode": int(m.group(1)),
                    "affinity": float(m.group(2)),
                    "rmsd_lb": float(m.group(3)),
                    "rmsd_ub": float(m.group(4)),
                }
            )
    return rows


def extract_pdbqt_model(source_pdbqt: Path, mode: int, target_pdbqt: Path) -> Path:
    lines = source_pdbqt.read_text(encoding="utf-8", errors="replace").splitlines(True)
    selected: list[str] = []
    active = False
    saw_model = False
    for ln in lines:
        if ln.startswith("MODEL"):
            saw_model = True
            active = int(ln.split()[1]) == mode
            continue
        if ln.startswith("ENDMDL"):
            if active:
                break
            active = False
            continue
        if active or (not saw_model and mode == 1):
            selected.append(ln)
    if not selected:
        raise ValueError(f"MODEL {mode} not found in {source_pdbqt}")
    target_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    target_pdbqt.write_text("".join(selected), encoding="utf-8")
    return target_pdbqt


def _convert_model_pdb(pdbqt: Path, out_pdb: Path, obabel_cmd: str) -> Path:
    run_cmd([obabel_cmd, str(pdbqt), "-O", str(out_pdb)], check=True)
    return out_pdb


def rank_and_cluster_poses(
    runs: list[dict[str, Any]],
    docking_dir: Path,
    prepared_dir: Path,
    cfg: dict[str, Any],
) -> dict[str, Any]:
    """Rank all poses, compute 3x3 in-place RMSD convergence matrix, and cluster binding modes."""
    obabel_cmd = str(get_cfg(cfg, "environment.obabel_cmd", "obabel"))
    all_poses: list[dict[str, Any]] = []
    run_lookup = {r["run"]: r for r in runs}

    for r in runs:
        parsed = parse_vina_log(Path(r["log_file"]), r["run"], r["seed"])
        if not parsed:
            raise RuntimeError(f"No Vina score rows parsed from {r['log_file']}")
        all_poses.extend(parsed)

    all_poses.sort(key=lambda x: (x["affinity"], x["run"], x["mode"]))
    best = all_poses[0]

    # Write scores.csv
    scores_csv = docking_dir / "scores.csv"
    with scores_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["run", "seed", "mode", "affinity", "rmsd_lb", "rmsd_ub"])
        writer.writeheader()
        writer.writerows(all_poses)

    # Extract global best pose
    best_pdbqt = prepared_dir / "best_pose.pdbqt"
    best_pdb = prepared_dir / "best_pose.pdb"
    extract_pdbqt_model(Path(run_lookup[best["run"]]["out_pdbqt"]), int(best["mode"]), best_pdbqt)
    _convert_model_pdb(best_pdbqt, best_pdb, obabel_cmd)

    # Extract each replicate's Top-1 pose for 3x3 symmetric in-place RMSD matrix
    tmp_poses_dir = docking_dir / "_pose_pdbs"
    tmp_poses_dir.mkdir(parents=True, exist_ok=True)
    top1_rows: list[dict[str, Any]] = []
    top1_pdbs: list[Path] = []
    for r in runs:
        r_poses = [p for p in all_poses if p["run"] == r["run"]]
        r_poses.sort(key=lambda x: (x["affinity"], x["mode"]))
        t1 = r_poses[0]
        p_qt = tmp_poses_dir / f"run{r['run']}_m{t1['mode']}.pdbqt"
        p_pdb = tmp_poses_dir / f"run{r['run']}_m{t1['mode']}.pdb"
        extract_pdbqt_model(Path(r["out_pdbqt"]), int(t1["mode"]), p_qt)
        _convert_model_pdb(p_qt, p_pdb, obabel_cmd)
        top1_rows.append(t1)
        top1_pdbs.append(p_pdb)

    n = len(top1_pdbs)
    rmsd_mat = np.zeros((n, n), dtype=float)
    off_diag: list[float] = []
    for i in range(n):
        for j in range(i + 1, n):
            d = compute_inplace_symm_rmsd(top1_pdbs[i], top1_pdbs[j])
            val = float(d) if d is not None else float("nan")
            rmsd_mat[i, j] = rmsd_mat[j, i] = val
            if not np.isnan(val):
                off_diag.append(val)

    rmsd_csv = docking_dir / "rmsd_matrix.csv"
    labels = [f"run_{r['seed']}" for r in runs]
    with rmsd_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["replicate", *labels])
        for i, lbl in enumerate(labels):
            w.writerow([lbl, *[f"{rmsd_mat[i, j]:.3f}" if not np.isnan(rmsd_mat[i, j]) else "NA" for j in range(n)]])

    # Per-run summary (RMSD to global best)
    run_summary: list[dict[str, Any]] = []
    for idx, r in enumerate(runs):
        d_best = compute_inplace_symm_rmsd(best_pdb, top1_pdbs[idx])
        r_modes = [p for p in all_poses if p["run"] == r["run"]]
        run_summary.append(
            {
                "run": r["run"],
                "seed": r["seed"],
                "best_affinity": top1_rows[idx]["affinity"],
                "num_modes": len(r_modes),
                "rmsd_to_best": float(d_best) if d_best is not None else 0.0,
            }
        )

    # Multi-mode binding clustering on poses within energy window of global best
    energy_window = float(get_cfg(cfg, "docking.cluster_energy_window", 2.0))
    rmsd_thr = float(get_cfg(cfg, "docking.cluster_rmsd_threshold", 2.0))
    top_k = int(get_cfg(cfg, "docking.top_clusters_to_report", 3))
    window_poses = [p for p in all_poses if p["affinity"] <= best["affinity"] + energy_window]

    window_pdbs: list[Path] = []
    for p in window_poses:
        p_qt = tmp_poses_dir / f"run{p['run']}_m{p['mode']}.pdbqt"
        p_pdb = tmp_poses_dir / f"run{p['run']}_m{p['mode']}.pdb"
        if not p_pdb.is_file():
            extract_pdbqt_model(Path(run_lookup[p["run"]]["out_pdbqt"]), int(p["mode"]), p_qt)
            _convert_model_pdb(p_qt, p_pdb, obabel_cmd)
        window_pdbs.append(p_pdb)

    # Greedy leader clustering sorted by best affinity
    clusters_raw: list[dict[str, Any]] = []
    for pose, pdb_f in zip(window_poses, window_pdbs):
        placed = False
        for cl in clusters_raw:
            d = compute_inplace_symm_rmsd(cl["rep_pdb"], pdb_f)
            if d is not None and d <= rmsd_thr:
                cl["members"].append(pose)
                placed = True
                break
        if not placed:
            clusters_raw.append({"rep": pose, "rep_pdb": pdb_f, "members": [pose]})

    total_window = max(1, len(window_poses))
    clusters_raw.sort(key=lambda c: (len(c["members"]), -c["rep"]["affinity"]), reverse=True)
    clusters: list[dict[str, Any]] = []
    for cid, cl in enumerate(clusters_raw[:top_k], 1):
        affs = [m["affinity"] for m in cl["members"]]
        clusters.append(
            {
                "cluster_id": cid,
                "size": len(cl["members"]),
                "occupancy_pct": round(100.0 * len(cl["members"]) / total_window, 1),
                "best_affinity": round(min(affs), 2),
                "mean_affinity": round(float(np.mean(affs)), 2),
                "std_affinity": round(float(np.std(affs)), 2),
                "rep_run": cl["rep"]["run"],
                "rep_seed": cl["rep"]["seed"],
                "rep_mode": cl["rep"]["mode"],
            }
        )

    top1_affs = [t["affinity"] for t in top1_rows]
    summary = {
        "best": best,
        "best_pose_pdbqt": str(best_pdbqt),
        "best_pose_pdb": str(best_pdb),
        "pose_count": len(all_poses),
        "top1_affinities": top1_affs,
        "mean_top1_affinity": round(float(np.mean(top1_affs)), 3),
        "std_top1_affinity": round(float(np.std(top1_affs)), 3),
        "mean_top1_rmsd": round(float(np.mean(off_diag)), 3) if off_diag else None,
        "max_top1_rmsd": round(float(np.max(off_diag)), 3) if off_diag else None,
        "rmsd_matrix": [[round(float(v), 3) if not np.isnan(v) else None for v in row] for row in rmsd_mat],
        "rmsd_labels": labels,
        "run_summary": run_summary,
        "clusters": clusters,
        "scores_csv": str(scores_csv),
        "rmsd_csv": str(rmsd_csv),
    }
    atomic_write_json(docking_dir / "clusters.json", summary)
    return summary
