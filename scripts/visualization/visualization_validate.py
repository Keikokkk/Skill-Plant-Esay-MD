#!/usr/bin/env python3
"""Step 7a: Automated QA Gate for PyMOL PSE geometry, 2D/3D consistency, and publication triptych integrity."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image

from common import atomic_write_json, sha256_file

PSE_CHECK_RUNNER = r'''
import json
import sys
from pathlib import Path
import pymol
from pymol import cmd

pse_path, master_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
pymol.finish_launching(["pymol", "-cq"])
cmd.load(pse_path, partial=0)
objs = cmd.get_names("objects")
master = json.loads(Path(master_path).read_text(encoding="utf-8"))
expected_res = sorted({
    f"{r['protein_residue_name']}-{r['protein_residue_number']}:{r['protein_chain']}"
    for r in master.get("interactions", [])
    if r.get("protein_residue_number")
})
contact_res = []
if "Contact_Residues" in objs:
    contact_res = sorted({
        f"{a.resn.upper()}-{a.resi}:{a.chain}"
        for a in cmd.get_model("Contact_Residues").atom
    })
res = {
    "objects": objs,
    "has_protein": "Protein" in objs and cmd.count_atoms("Protein") > 0,
    "has_ligand": "Ligand" in objs and cmd.count_atoms("Ligand") > 0,
    "has_interactions": "Interactions" in objs,
    "expected_residues": expected_res,
    "contact_residues_3d": contact_res,
    "residues_match_master": all(r in contact_res for r in expected_res),
}
Path(out_path).write_text(json.dumps(res), encoding="utf-8")
cmd.quit()
'''


def _check_png(path: Path, min_w: int = 400, min_h: int = 300) -> dict[str, Any]:
    if not path.is_file() or path.stat().st_size == 0:
        return {"exists": False, "ok": False, "error": "Missing or empty"}
    img = Image.open(path).convert("RGB")
    w, h = img.size
    arr = np.asarray(img, dtype=np.float32)
    std = float(arr.std())
    mean = float(arr.mean())
    not_blank = std > 2.0 and 2.0 < mean < 253.5
    ok = (w >= min_w) and (h >= min_h) and not_blank
    return {
        "exists": True,
        "width": w,
        "height": h,
        "std": round(std, 2),
        "not_blank": not_blank,
        "sha256": sha256_file(path),
        "ok": ok,
    }


def validate_all_visualizations(
    run_dir: Path,
    pose_summary: dict[str, Any],
    *,
    timeout: int = 120,
) -> dict[str, Any]:
    """Run full QA Gate on PSE, 2D/3D consistency, PNG integrity, and publication triptych caption/bounds."""
    figs = run_dir / "06_figures"
    master_json = run_dir / "05_analysis" / "interaction_master.json"
    pse_path = figs / "interaction_visualization.pse"
    pml_path = figs / "interaction_visualization.pml"

    # 1. Reopen PSE in headless PyMOL
    pse_info: dict[str, Any] = {"ok": False}
    if pse_path.is_file() and pse_path.stat().st_size >= 1024:
        tmp_out = figs / "_pse_check_out.json"
        tmp_out.unlink(missing_ok=True)
        try:
            proc = subprocess.run(
                [sys.executable, "-B", "-c", PSE_CHECK_RUNNER, str(pse_path), str(master_json), str(tmp_out)],
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=timeout,
                env={**os.environ, "PYTHONIOENCODING": "utf-8"},
            )
            if proc.returncode == 0 and tmp_out.is_file():
                pse_info = json.loads(tmp_out.read_text(encoding="utf-8"))
                pse_info["ok"] = bool(
                    pse_info.get("has_protein")
                    and pse_info.get("has_ligand")
                    and pse_info.get("has_interactions")
                    and pse_info.get("residues_match_master")
                )
            else:
                pse_info["error"] = proc.stderr[-1000:] or f"rc={proc.returncode}"
        finally:
            tmp_out.unlink(missing_ok=True)
    else:
        pse_info["error"] = "PSE missing or < 1024 bytes"

    # 2. Check 2D vs 3D consistency against PLIP master
    disp_2d_path = figs / "display_2d.json"
    disp_2d = json.loads(disp_2d_path.read_text(encoding="utf-8")) if disp_2d_path.is_file() else {}
    res_2d = set(disp_2d.get("plip_residues_displayed", []))
    res_3d = set(pse_info.get("contact_residues_3d", []))
    res_master = set(pse_info.get("expected_residues", []))
    consistency = {
        "master_residues": sorted(res_master),
        "residues_2d": sorted(res_2d),
        "residues_3d": sorted(res_3d),
        "consistent_2d_3d_master": (res_2d == res_master) and res_master.issubset(res_3d),
    }
    atomic_write_json(figs / "interaction_consistency.json", consistency)

    # 3. Validate all PNG images
    png_checks = {
        "3D_overview.png": _check_png(figs / "3D_overview.png", 800, 600),
        "3D_pocket_detail.png": _check_png(figs / "3D_pocket_detail.png", 800, 600),
        "interaction_2D.png": _check_png(figs / "interaction_2D.png", 600, 600),
        "energy_rmsd_summary.png": _check_png(figs / "energy_rmsd_summary.png", 800, 400),
        "docking_triptych_publication.png": _check_png(figs / "docking_triptych_publication.png", 2000, 800),
    }

    # 4. Triptych geometry & caption BE verification
    trip_meta_path = figs / "triptych_metadata.json"
    trip_ok = False
    trip_checks: dict[str, Any] = {}
    if trip_meta_path.is_file():
        tm = json.loads(trip_meta_path.read_text(encoding="utf-8"))
        zx1, zy1, zx2, zy2 = tm["zoom_box_px"]
        cw, ch = tm["canvas"]["width"], tm["canvas"]["height"]
        mid_x1 = tm["center_panel_px"][0]
        box_in_bounds = (0 <= zx1 < zx2 <= mid_x1) and (0 <= zy1 < zy2 <= ch)
        best_val = f"{float(pose_summary['best']['affinity']):.2f}"
        mean_val = f"{float(pose_summary['mean_top1_affinity']):.2f}"
        cap_right = tm.get("caption_right", "")
        be_matches = (best_val in cap_right) or (mean_val in cap_right)
        trip_checks = {
            "box_in_bounds": box_in_bounds,
            "be_caption_matches_scores": be_matches,
            "svg_exists": (figs / "docking_triptych_publication.svg").is_file(),
            "pdf_exists": (figs / "docking_triptych_publication.pdf").is_file(),
            "caption_full": tm.get("caption_full"),
        }
        trip_ok = all(bool(trip_checks[k]) for k in ("box_in_bounds", "be_caption_matches_scores", "svg_exists", "pdf_exists"))

    overall_ok = (
        pse_info.get("ok", False)
        and pml_path.is_file()
        and consistency["consistent_2d_3d_master"]
        and all(v["ok"] for v in png_checks.values())
        and trip_ok
    )

    qa_report = {
        "success": overall_ok,
        "pse": pse_info,
        "pml_exists": pml_path.is_file(),
        "consistency": consistency,
        "png_checks": png_checks,
        "triptych_checks": trip_checks,
    }
    atomic_write_json(figs / "visualization_metadata.json", qa_report)
    return qa_report
