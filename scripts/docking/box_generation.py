#!/usr/bin/env python3
"""Step 4: 4-tier adaptive Grid Box detection (Co-crystal -> UniProt site -> P2Rank+fpocket -> Explicit/Blind)."""

from __future__ import annotations

import csv
import os
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np

from common import atomic_write_json, atomic_write_text, get_cfg, run_cmd


def _read_atom_coords(pdb_path: Path, filter_fn=None) -> tuple[np.ndarray, list[dict[str, Any]]]:
    pts: list[list[float]] = []
    meta: list[dict[str, Any]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        rec = {
            "record": line[:6].strip(),
            "atom_name": line[12:16].strip(),
            "resn": line[17:20].strip().upper(),
            "chain": line[21:22].strip() or "A",
            "resi": line[22:26].strip(),
            "bfactor": float(line[60:66].strip()) if len(line) >= 66 and line[60:66].strip() else 0.0,
        }
        if filter_fn and not filter_fn(rec):
            continue
        try:
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        except ValueError:
            continue
        pts.append(xyz)
        meta.append(rec)
    return (np.asarray(pts, dtype=float) if pts else np.empty((0, 3), dtype=float)), meta


def compute_pocket_plddt(protein_clean_pdb: Path, center: np.ndarray, radius: float = 10.0) -> float | None:
    """Compute mean CA pLDDT (B-factor) of pocket residues within radius of box center."""
    pts, meta = _read_atom_coords(
        protein_clean_pdb,
        filter_fn=lambda r: r["record"] == "ATOM" and r["atom_name"] == "CA",
    )
    if len(pts) == 0:
        return None
    dists = np.linalg.norm(pts - center[None, :], axis=1)
    vals = [meta[i]["bfactor"] for i in range(len(pts)) if dists[i] <= radius]
    if not vals:
        nearest = np.argsort(dists)[:10]
        vals = [meta[int(i)]["bfactor"] for i in nearest]
    return round(float(np.mean(vals)), 2) if vals else None


def _clamp_box(coords: np.ndarray, padding: float, min_size: float, max_size: float) -> tuple[np.ndarray, np.ndarray]:
    center = coords.mean(axis=0)
    span = coords.max(axis=0) - coords.min(axis=0)
    sizes = np.clip(span + 2.0 * padding, min_size, max_size)
    return center, sizes


def run_p2rank(
    protein_clean_pdb: Path,
    out_dir: Path,
    *,
    p2rank_cmd: str,
    is_alphafold: bool,
) -> list[dict[str, Any]]:
    resolved = p2rank_cmd if Path(p2rank_cmd).is_file() else shutil.which(p2rank_cmd)
    if not resolved:
        return []
    p2_dir = out_dir / "p2rank"
    p2_dir.mkdir(parents=True, exist_ok=True)
    cmd = [resolved, "predict", "-f", str(protein_clean_pdb), "-o", str(p2_dir), "-threads", "4"]
    if is_alphafold:
        cmd.extend(["-c", "alphafold"])
    import sys
    env = {
        "PATH": os.pathsep.join([str(Path(sys.executable).parent), str(Path(resolved).parent), os.environ.get("PATH", "")])
    }
    proc = run_cmd(cmd, cwd=p2_dir, log_path=p2_dir / "p2rank.log", env=env, check=False)
    if proc.returncode != 0:
        return []

    pred_csv = p2_dir / f"{protein_clean_pdb.name}_predictions.csv"
    if not pred_csv.is_file():
        csvs = list(p2_dir.glob("*_predictions.csv"))
        pred_csv = csvs[0] if csvs else pred_csv
    if not pred_csv.is_file():
        return []

    pockets: list[dict[str, Any]] = []
    with pred_csv.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            cleaned = {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in row.items() if k}
            try:
                pockets.append(
                    {
                        "engine": "p2rank",
                        "rank": int(cleaned.get("rank", len(pockets) + 1)),
                        "score": float(cleaned.get("score", 0.0)),
                        "probability": float(cleaned.get("probability", 0.0)),
                        "center": [
                            round(float(cleaned["center_x"]), 3),
                            round(float(cleaned["center_y"]), 3),
                            round(float(cleaned["center_z"]), 3),
                        ],
                        "residue_ids": [r for r in cleaned.get("residue_ids", "").split() if r],
                    }
                )
            except Exception:
                continue
    return pockets


def run_fpocket(protein_clean_pdb: Path, out_dir: Path, *, fpocket_cmd: str) -> list[dict[str, Any]]:
    resolved = fpocket_cmd if Path(fpocket_cmd).is_file() else shutil.which(fpocket_cmd)
    if not resolved:
        return []
    fp_dir = out_dir / "fpocket"
    fp_dir.mkdir(parents=True, exist_ok=True)
    local_pdb = fp_dir / protein_clean_pdb.name
    shutil.copy2(protein_clean_pdb, local_pdb)
    proc = run_cmd([resolved, "-f", str(local_pdb)], cwd=fp_dir, log_path=fp_dir / "fpocket.log", check=False)
    if proc.returncode != 0:
        return []

    result_dir = fp_dir / f"{local_pdb.stem}_out"
    info_txt = result_dir / f"{local_pdb.stem}_info.txt"
    pockets_dir = result_dir / "pockets"
    if not info_txt.is_file() or not pockets_dir.is_dir():
        return []

    raw = info_txt.read_text(encoding="utf-8", errors="replace")
    blocks = re.split(r"Pocket\s+(\d+)\s*:", raw)
    pockets: list[dict[str, Any]] = []
    for idx in range(1, len(blocks), 2):
        pnum = int(blocks[idx])
        body = blocks[idx + 1]
        score_m = re.search(r"Score\s*:\s*([-\d.]+)", body)
        drug_m = re.search(r"Druggability Score\s*:\s*([-\d.]+)", body)
        vol_m = re.search(r"Volume\s*:\s*([-\d.]+)", body)
        atm_pdb = pockets_dir / f"pocket{pnum}_atm.pdb"
        if not atm_pdb.is_file():
            continue
        pts, _ = _read_atom_coords(atm_pdb)
        if len(pts) == 0:
            continue
        pockets.append(
            {
                "engine": "fpocket",
                "rank": pnum,
                "score": float(score_m.group(1)) if score_m else 0.0,
                "druggability": float(drug_m.group(1)) if drug_m else 0.0,
                "volume": float(vol_m.group(1)) if vol_m else 0.0,
                "center": [round(float(v), 3) for v in pts.mean(axis=0)],
                "span": [round(float(v), 2) for v in (pts.max(axis=0) - pts.min(axis=0))],
            }
        )
    pockets.sort(key=lambda p: (p["druggability"], p["score"], p["volume"]), reverse=True)
    return pockets


def write_box_config(
    output_path: Path,
    *,
    receptor_rel: str,
    ligand_rel: str,
    center: list[float],
    size: list[float],
    exhaustiveness: int,
    num_modes: int,
    energy_range: float,
    scoring: str,
) -> Path:
    lines = [
        f"receptor = {receptor_rel}",
        f"ligand = {ligand_rel}",
        f"center_x = {center[0]:.3f}",
        f"center_y = {center[1]:.3f}",
        f"center_z = {center[2]:.3f}",
        f"size_x = {size[0]:.1f}",
        f"size_y = {size[1]:.1f}",
        f"size_z = {size[2]:.1f}",
        f"exhaustiveness = {int(exhaustiveness)}",
        f"num_modes = {int(num_modes)}",
        f"energy_range = {float(energy_range):.1f}",
    ]
    if scoring and scoring != "vina":
        lines.append(f"scoring = {scoring}")
    return atomic_write_text(output_path, "\n".join(lines) + "\n")


def generate_docking_box(
    original_pdb: Path,
    protein_clean_pdb: Path,
    prepared_dir: Path,
    pockets_dir: Path,
    cfg: dict[str, Any],
    *,
    native_ligand: dict[str, Any] | None = None,
    uniprot_active_residues: list[int] | None = None,
    is_alphafold: bool = False,
    box_mode: str = "auto",
    pocket_rank: int = 1,
    explicit_center: list[float] | None = None,
    explicit_size: list[float] | None = None,
    scoring: str | None = None,
) -> dict[str, Any]:
    """Execute 4-tier Grid Box generation and write box_config.txt."""
    padding = float(get_cfg(cfg, "docking.box_padding", 8.0))
    min_size = float(get_cfg(cfg, "docking.box_min_size", 20.0))
    max_size = float(get_cfg(cfg, "docking.box_max_size", 30.0))
    exhaustiveness = int(get_cfg(cfg, "docking.exhaustiveness", 32))
    num_modes = int(get_cfg(cfg, "docking.num_modes", 9))
    energy_range = float(get_cfg(cfg, "docking.energy_range", 3.0))
    eff_scoring = scoring or str(get_cfg(cfg, "docking.scoring_function", "vina"))

    pockets_dir.mkdir(parents=True, exist_ok=True)
    center: np.ndarray | None = None
    sizes: np.ndarray | None = None
    tier = 0
    source = ""
    candidates: list[dict[str, Any]] = []
    warnings: list[str] = []

    # Explicit override
    if explicit_center is not None or box_mode == "explicit":
        if explicit_center is None:
            raise ValueError("--box-mode explicit requires --center X Y Z")
        center = np.asarray(explicit_center, dtype=float)
        sizes = np.asarray(explicit_size or [22.0, 22.0, 22.0], dtype=float)
        tier = 0
        source = "explicit user coordinates"

    # Tier 1: Co-crystal native ligand
    if center is None and box_mode in {"auto", "cocrystal"} and native_ligand:
        pts, _ = _read_atom_coords(
            original_pdb,
            filter_fn=lambda r: r["record"] == "HETATM"
            and r["resn"] == native_ligand["resn"]
            and r["chain"] == native_ligand["chain"]
            and r["resi"] == str(native_ligand["resi"]),
        )
        if len(pts) > 0:
            center, sizes = _clamp_box(pts, padding, min_size, max_size)
            tier = 1
            source = f"co-crystal ligand {native_ligand['resn']}:{native_ligand['chain']}:{native_ligand['resi']}"

    # Tier 2: UniProt active/binding/metal site residues
    if center is None and box_mode in {"auto", "uniprot"} and uniprot_active_residues:
        target_res = {str(r) for r in uniprot_active_residues}
        pts, _ = _read_atom_coords(
            protein_clean_pdb,
            filter_fn=lambda r: r["record"] == "ATOM" and r["resi"] in target_res,
        )
        if len(pts) >= 3:
            center, sizes = _clamp_box(pts, padding, min_size, max_size)
            tier = 2
            source = f"UniProt annotated active/binding residues ({len(target_res)} positions)"

    # Tier 3: P2Rank 2.5 + fpocket cross-check
    if center is None and box_mode in {"auto", "pocket"}:
        p2_pockets = run_p2rank(
            protein_clean_pdb,
            pockets_dir,
            p2rank_cmd=str(get_cfg(cfg, "environment.p2rank_cmd", "prank")),
            is_alphafold=is_alphafold,
        )
        fp_pockets = run_fpocket(
            protein_clean_pdb,
            pockets_dir,
            fpocket_cmd=str(get_cfg(cfg, "environment.fpocket_cmd", "fpocket")),
        )
        # Cross-match fpocket metrics onto P2Rank pockets if both ran
        if p2_pockets:
            for p in p2_pockets:
                pc = np.asarray(p["center"], dtype=float)
                p["pocket_plddt"] = compute_pocket_plddt(protein_clean_pdb, pc) if is_alphafold else None
                best_fp = None
                best_dist = 999.0
                for fp in fp_pockets:
                    d = float(np.linalg.norm(pc - np.asarray(fp["center"], dtype=float)))
                    if d < best_dist:
                        best_dist = d
                        best_fp = fp
                if best_fp is not None and best_dist <= 8.0:
                    p["fpocket_cross_match"] = {
                        "distance_A": round(best_dist, 2),
                        "druggability": best_fp["druggability"],
                        "volume": best_fp["volume"],
                    }
            candidates = p2_pockets[:5]
        elif fp_pockets:
            for fp in fp_pockets:
                fp["pocket_plddt"] = (
                    compute_pocket_plddt(protein_clean_pdb, np.asarray(fp["center"], dtype=float))
                    if is_alphafold
                    else None
                )
            candidates = fp_pockets[:5]

        atomic_write_json(pockets_dir / "candidate_pockets.json", candidates)
        if candidates:
            idx = max(0, min(len(candidates) - 1, int(pocket_rank) - 1))
            chosen = candidates[idx]
            center = np.asarray(chosen["center"], dtype=float)
            # Estimate box size from pocket residues if available, else 24 A cube
            pocket_pts = np.empty((0, 3), dtype=float)
            if chosen.get("residue_ids"):
                res_pairs = set()
                for rid in chosen["residue_ids"]:
                    if "_" in rid:
                        ch, rn = rid.split("_", 1)
                        res_pairs.add((ch.strip(), rn.strip()))
                pocket_pts, _ = _read_atom_coords(
                    protein_clean_pdb,
                    filter_fn=lambda r: r["record"] == "ATOM" and (r["chain"], r["resi"]) in res_pairs,
                )
            if len(pocket_pts) >= 4:
                _, sizes = _clamp_box(pocket_pts, 4.0, min_size, max_size)
            elif chosen.get("span"):
                sizes = np.clip(np.asarray(chosen["span"], dtype=float) + 8.0, min_size, max_size)
            else:
                sizes = np.asarray([24.0, 24.0, 24.0], dtype=float)
            tier = 3
            source = (
                f"{chosen['engine']} top-{idx + 1} pocket "
                f"(score={chosen.get('score')}, prob={chosen.get('probability', chosen.get('druggability'))})"
            )

    # Tier 4: Explicit blind docking only (never silent!)
    if center is None:
        if box_mode != "blind":
            raise RuntimeError(
                "No co-crystal ligand, UniProt site, or P2Rank/fpocket cavity was found. "
                "Re-run with explicit --center X Y Z --size SX SY SZ or explicitly approve --box-mode blind."
            )
        all_pts, _ = _read_atom_coords(protein_clean_pdb, filter_fn=lambda r: r["record"] == "ATOM")
        blind_pad = float(get_cfg(cfg, "docking.blind_padding", 4.0))
        center = all_pts.mean(axis=0)
        sizes = (all_pts.max(axis=0) - all_pts.min(axis=0)) + 2.0 * blind_pad
        exhaustiveness = max(exhaustiveness, 32)
        tier = 4
        source = "explicitly approved blind whole-protein box"
        warnings.append("Blind docking search box exceeds targeted pocket size; interpret pose convergence cautiously.")

    if float(np.max(sizes)) > 30.0:
        exhaustiveness = max(exhaustiveness, 32)
        warnings.append(f"Box axis > 30 A ({[round(float(x), 1) for x in sizes]}); raised exhaustiveness to {exhaustiveness}.")

    pocket_plddt = compute_pocket_plddt(protein_clean_pdb, center) if is_alphafold else None
    if pocket_plddt is not None and pocket_plddt < float(get_cfg(cfg, "plant_protein.min_plddt_pocket", 70.0)):
        warnings.append(
            f"Pocket mean pLDDT is {pocket_plddt:.1f} (< 70.0); AlphaFold binding-site geometry has low confidence."
        )

    center_list = [round(float(v), 3) for v in center]
    size_list = [round(float(v), 1) for v in sizes]
    box_cfg_path = prepared_dir / "box_config.txt"
    write_box_config(
        box_cfg_path,
        receptor_rel="receptor.pdbqt",
        ligand_rel="ligand.pdbqt",
        center=center_list,
        size=size_list,
        exhaustiveness=exhaustiveness,
        num_modes=num_modes,
        energy_range=energy_range,
        scoring=eff_scoring,
    )

    return {
        "box_config": str(box_cfg_path),
        "tier": tier,
        "source": source,
        "center": center_list,
        "size": size_list,
        "exhaustiveness": exhaustiveness,
        "num_modes": num_modes,
        "energy_range": energy_range,
        "scoring": eff_scoring,
        "pocket_plddt": pocket_plddt,
        "candidate_pockets": candidates[:3],
        "warnings": warnings,
    }
