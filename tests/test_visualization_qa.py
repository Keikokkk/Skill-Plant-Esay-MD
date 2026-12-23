"""Unit tests for publication triptych caption formatting and mask bounding-box extraction."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from PIL import Image

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from common import load_config  # noqa: E402
from visualization.figure_composite import _extract_mask_bbox, build_caption_strings  # noqa: E402


def test_caption_formatting_pdb_and_alphafold():
    cfg = load_config()
    pose = {"best": {"affinity": -7.84}, "mean_top1_affinity": -7.75, "std_top1_affinity": 0.08}

    meta_pdb = {
        "protein": {"display_name": "PYR1", "pdb_id": "3K3K", "is_alphafold": False},
        "ligand": {"name": "Abscisic acid", "cas": "21293-29-8"},
        "box": {"pocket_plddt": None},
    }
    left, right, _ = build_caption_strings(meta_pdb, pose, cfg)
    assert left == "Abscisic acid - PYR1 (PDB: 3K3K)"
    assert right == "BE: -7.84 kcal/mol"

    meta_af = {
        "protein": {"display_name": "CYP71A1", "uniprot_id": "P12345", "is_alphafold": True},
        "ligand": {"name": "Quercetin", "cas": "117-39-5"},
        "box": {"pocket_plddt": 91.4},
    }
    left_af, _, _ = build_caption_strings(meta_af, pose, cfg)
    assert "AF: P12345" in left_af and "91.4" in left_af


def test_extract_mask_bbox(tmp_path: Path):
    arr = np.zeros((200, 200, 4), dtype=np.uint8)
    arr[60:110, 70:120, 3] = 255
    mask_path = tmp_path / "mask.png"
    Image.fromarray(arr, mode="RGBA").save(mask_path)
    nx1, ny1, nx2, ny2 = _extract_mask_bbox(mask_path, pad_px=10)
    assert 0.25 <= nx1 < nx2 <= 0.70
    assert 0.20 <= ny1 < ny2 <= 0.65
