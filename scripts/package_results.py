#!/usr/bin/env python3
"""Step 8a: Package results into standardized archive and write provenance.json."""

from __future__ import annotations

import shutil
import zipfile
from pathlib import Path
from typing import Any

from common import atomic_write_json, run_layout, sha256_file, utc_now_iso


def write_provenance(run_dir: Path, metadata: dict[str, Any], qa_report: dict[str, Any]) -> Path:
    lay = run_layout(run_dir)
    key_files = [
        lay["prepared"] / "protein_clean.pdb",
        lay["prepared"] / "receptor.pdbqt",
        lay["prepared"] / "ligand.sdf",
        lay["prepared"] / "ligand.pdbqt",
        lay["prepared"] / "best_pose.pdb",
        lay["docking"] / "scores.csv",
        lay["docking"] / "rmsd_matrix.csv",
        lay["analysis"] / "interaction_master.json",
        lay["analysis"] / "plip_report.xml",
        lay["figures"] / "interaction_visualization.pse",
        lay["figures"] / "docking_triptych_publication.svg",
        lay["figures"] / "docking_triptych_publication.png",
        lay["report_html"],
        lay["report_md"],
    ]
    hashes = {}
    for f in key_files:
        if f.is_file():
            hashes[str(f.relative_to(lay["root"]))] = {
                "bytes": f.stat().st_size,
                "sha256": sha256_file(f),
            }
    prov = {
        "schema_version": 3,
        "generated_at": utc_now_iso(),
        "workflow": "easy-MD V3.0",
        "protein": metadata.get("protein", {}),
        "ligand": {k: v for k, v in metadata.get("ligand", {}).items() if k != "audit"},
        "qa_success": bool(qa_report.get("success")),
        "artifacts_sha256": hashes,
    }
    out = lay["meta"] / "provenance.json"
    atomic_write_json(out, prov)
    return out


def create_result_zip(run_dir: Path) -> Path:
    root = Path(run_dir).resolve()
    zip_path = root.parent / f"{root.name}.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(root.rglob("*")):
            if path.is_dir():
                continue
            rel = path.relative_to(root)
            # Skip temporary scratch folders starting with _
            if any(part.startswith("_") for part in rel.parts):
                continue
            zf.write(path, arcname=str(Path(root.name) / rel))
    return zip_path
