"""Unit tests for plant protein normalization, PDB ranking, HETATM classification, and ligand standardization."""

from __future__ import annotations

import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from common import resolve_ph, load_config  # noqa: E402
from ligand.ligand_prepare import desalt_and_audit  # noqa: E402
from protein.normalize import classify_protein_input  # noqa: E402
from protein.pdb_rank import rank_plant_pdb_entries  # noqa: E402


def test_classify_plant_identifiers():
    assert classify_protein_input("3k3k")["kind"] == "pdb_id"
    assert classify_protein_input("O49686")["kind"] == "uniprot"
    assert classify_protein_input("XP_015623456.1")["kind"] == "ncbi_refseq"
    tair = classify_protein_input("AT4G17870.1")
    assert tair["kind"] == "plant_locus" and tair["database"] == "TAIR"
    rice = classify_protein_input("LOC_Os01g01010")
    assert rice["kind"] == "plant_locus" and rice["database"] == "MSU"
    maize = classify_protein_input("Zm00001eb000010")
    assert maize["kind"] == "plant_locus" and maize["database"] == "MaizeGDB"


def test_subcellular_ph_presets():
    cfg = load_config()
    assert resolve_ph(cfg, "cytosol") == 7.4
    assert resolve_ph(cfg, "stroma") == 8.0
    assert resolve_ph(cfg, "vacuole") == 5.5
    assert resolve_ph(cfg, "6.2") == 6.2


def test_plant_pdb_ranking_supports_cryoem_and_cofactors():
    entries = {
        "1AAA": {
            "method": "ELECTRON MICROSCOPY",
            "resolution": 2.4,
            "organisms": ["Arabidopsis thaliana"],
            "organism": "Arabidopsis thaliana",
            "ligands": ["HEM", "ABA"],
            "seq_length": 450,
            "mutation_count": 0,
        },
        "2BBB": {
            "method": "X-RAY DIFFRACTION",
            "resolution": 3.4,
            "organisms": ["Homo sapiens"],
            "organism": "Homo sapiens",
            "ligands": ["SO4"],
            "seq_length": 200,
            "mutation_count": 3,
        },
    }
    ranked = rank_plant_pdb_entries(
        entries,
        target_organism="Arabidopsis thaliana",
        target_seq_length=460,
        cofactors={"HEM"},
    )
    assert ranked[0]["pdb_id"] == "1AAA"
    assert ranked[0]["score"] > ranked[1]["score"]


def test_ligand_desalt_and_chirality_audit():
    # (+)-Abscisic acid sodium salt -> should desalt and keep defined chirality
    _, parent_smi, audit = desalt_and_audit("[Na+].CC1=CC(=O)CC([C@]1(/C=C/C(=C\\C(=O)[O-])/C)O)(C)C")
    assert audit["desalted"] is True
    assert "[Na+]" not in parent_smi
    assert audit["undefined_chiral_centers"] == []
    assert audit["heavy_atoms"] == 19
