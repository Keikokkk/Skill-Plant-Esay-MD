"""Unit tests for Vina log parsing, in-place spyrmsd RMSD, and box generation."""

from __future__ import annotations

import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from docking.pose_rank import parse_vina_log  # noqa: E402
from docking.redocking import compute_inplace_symm_rmsd  # noqa: E402


def test_parse_vina_log(tmp_path: Path):
    log = tmp_path / "run.log"
    log.write_text(
        "mode |   affinity | dist from best mode\n"
        "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n"
        "-----+------------+----------+----------\n"
        "   1       -8.210      0.000      0.000\n"
        "   2       -7.850      1.421      2.104\n",
        encoding="utf-8",
    )
    rows = parse_vina_log(log, run_idx=1, seed=42)
    assert len(rows) == 2
    assert rows[0]["affinity"] == -8.210
    assert rows[1]["mode"] == 2


def test_inplace_rmsd_detects_translation_shift(tmp_path: Path):
    """Critical regression check: in-place RMSD MUST NOT superimpose translated ligands!"""
    p1 = tmp_path / "p1.pdb"
    p2 = tmp_path / "p2.pdb"
    p1.write_text(
        "HETATM    1  C1  LIG L   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C2  LIG L   1       1.500   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  O1  LIG L   1       2.200   1.200   0.000  1.00  0.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    # Translate by +5.0 A in X — superposition RMSD would be 0.0, in-place RMSD MUST be 5.0!
    p2.write_text(
        "HETATM    1  C1  LIG L   1       5.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C2  LIG L   1       6.500   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  O1  LIG L   1       7.200   1.200   0.000  1.00  0.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    rmsd = compute_inplace_symm_rmsd(p1, p2)
    assert rmsd is not None
    assert abs(rmsd - 5.0) < 0.05
