#!/usr/bin/env python3
"""Step 4 (Validation): Co-crystal native ligand redocking with spyrmsd symmetry-aware in-place RMSD."""

from __future__ import annotations

import os
import shutil
from pathlib import Path
from typing import Any

from common import atomic_write_json, get_cfg, run_cmd


def compute_inplace_symm_rmsd(ref_pdb: Path, prb_pdb: Path) -> float | None:
    """Compute symmetry-aware heavy-atom IN-PLACE (no superposition!) RMSD via spyrmsd."""
    try:
        from spyrmsd import io as sp_io
        from spyrmsd import rmsd as sp_rmsd

        ref = sp_io.loadmol(str(ref_pdb))
        prb = sp_io.loadmol(str(prb_pdb))
        ref.strip()
        prb.strip()
        if len(ref.atomicnums) == len(prb.atomicnums) and len(ref.atomicnums) > 0:
            val = sp_rmsd.symmrmsd(
                ref.coordinates,
                prb.coordinates,
                ref.atomicnums,
                prb.atomicnums,
                ref.adjacency_matrix,
                prb.adjacency_matrix,
                center=False,
                minimize=False,
            )
            return round(float(val), 3)
    except Exception:
        pass

    # Fallback: RDKit CalcRMS (in-place, NO superposition — never GetBestRMS!)
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolAlign

        ref_m = Chem.RemoveHs(Chem.MolFromPDBFile(str(ref_pdb), sanitize=False, removeHs=False))
        prb_m = Chem.RemoveHs(Chem.MolFromPDBFile(str(prb_pdb), sanitize=False, removeHs=False))
        if ref_m and prb_m and ref_m.GetNumAtoms() == prb_m.GetNumAtoms():
            return round(float(rdMolAlign.CalcRMS(prb_m, ref_m)), 3)
    except Exception:
        return None
    return None


def run_redocking_validation(
    original_pdb: Path,
    receptor_pdbqt: Path,
    box_info: dict[str, Any],
    native_ligand: dict[str, Any] | None,
    validation_dir: Path,
    cfg: dict[str, Any],
) -> dict[str, Any]:
    """Extract co-crystal ligand, redock into receptor box, and evaluate in-place heavy-atom RMSD."""
    validation_dir.mkdir(parents=True, exist_ok=True)
    if not native_ligand:
        info = {"available": False, "status": "SKIPPED", "rmsd": None, "reason": "No co-crystal native ligand"}
        atomic_write_json(validation_dir / "redocking_info.json", info)
        return info

    resn = native_ligand["resn"]
    chain = native_ligand["chain"]
    resi = str(native_ligand["resi"])
    native_pdb = validation_dir / f"native_{resn}.pdb"
    lines = [
        ln
        for ln in original_pdb.read_text(encoding="utf-8", errors="replace").splitlines()
        if ln.startswith("HETATM")
        and ln[17:20].strip().upper() == resn
        and (ln[21:22].strip() or "A") == chain
        and ln[22:26].strip() == resi
    ]
    if not lines:
        info = {"available": False, "status": "FAILED", "rmsd": None, "reason": "Could not extract native ligand atoms"}
        atomic_write_json(validation_dir / "redocking_info.json", info)
        return info
    native_pdb.write_text("\n".join(lines + ["END"]) + "\n", encoding="utf-8")

    obabel_cmd = str(get_cfg(cfg, "environment.obabel_cmd", "obabel"))
    vina_cmd = str(get_cfg(cfg, "environment.vina_cmd", "vina"))
    native_pdbqt = validation_dir / "native_ligand.pdbqt"
    run_cmd(
        [obabel_cmd, str(native_pdb), "-O", str(native_pdbqt), "-h", "--partialcharge", "gasteiger"],
        cwd=validation_dir,
        log_path=validation_dir / "native_obabel.log",
        check=True,
    )

    out_pdbqt = validation_dir / "redocking_out.pdbqt"
    cpu = max(1, (os.cpu_count() or 4) - int(get_cfg(cfg, "docking.cpu_leave_free", 1)))
    cmd = [
        vina_cmd,
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(native_pdbqt),
        "--center_x", str(box_info["center"][0]),
        "--center_y", str(box_info["center"][1]),
        "--center_z", str(box_info["center"][2]),
        "--size_x", str(box_info["size"][0]),
        "--size_y", str(box_info["size"][1]),
        "--size_z", str(box_info["size"][2]),
        "--exhaustiveness", str(min(int(box_info["exhaustiveness"]), 32)),
        "--num_modes", "9",
        "--seed", "42",
        "--cpu", str(cpu),
        "--out", str(out_pdbqt),
    ]
    if box_info.get("scoring") and box_info["scoring"] != "vina":
        cmd.extend(["--scoring", str(box_info["scoring"])])
    run_cmd(cmd, cwd=validation_dir, log_path=validation_dir / "redocking_vina.log", check=True)

    docked_top1_pdb = validation_dir / "redocking_top1.pdb"
    run_cmd(
        [obabel_cmd, str(out_pdbqt), "-O", str(docked_top1_pdb), "-f", "1", "-l", "1"],
        cwd=validation_dir,
        log_path=validation_dir / "redocking_split.log",
        check=True,
    )

    rmsd_val = compute_inplace_symm_rmsd(native_pdb, docked_top1_pdb)
    pass_thr = float(get_cfg(cfg, "docking.redocking_rmsd_threshold", 2.0))
    border_thr = float(get_cfg(cfg, "docking.redocking_rmsd_borderline", 3.0))
    if rmsd_val is None:
        status = "COULD_NOT_COMPUTE"
    elif rmsd_val < pass_thr:
        status = "PASS"
    elif rmsd_val < border_thr:
        status = "BORDERLINE"
    else:
        status = "FAIL"

    info = {
        "available": True,
        "native_ligand": f"{resn}:{chain}:{resi}",
        "rmsd_method": "spyrmsd_inplace_symmetry_aware",
        "rmsd": rmsd_val,
        "threshold_pass": pass_thr,
        "threshold_borderline": border_thr,
        "status": status,
        "redocking_out_pdbqt": str(out_pdbqt),
    }
    atomic_write_json(validation_dir / "redocking_info.json", info)
    return info
