#!/usr/bin/env python3
"""Classify and normalize plant protein inputs (local PDB/CIF, PDB ID, UniProt, NCBI, plant loci)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

PDB_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
UNIPROT_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)
NCBI_RE = re.compile(r"^(?:XP|NP|YP|WP|AP|ZP)_\d+(?:\.\d+)?$", re.IGNORECASE)
TAIR_RE = re.compile(r"^AT[1-5CM]G\d{5}(?:\.\d+)?$", re.IGNORECASE)
RICE_MSU_RE = re.compile(r"^LOC_Os\d{2}g\d{5}(?:\.\d+)?$", re.IGNORECASE)
RICE_RAP_RE = re.compile(r"^Os\d{2}g\d{7}(?:-\d+)?$", re.IGNORECASE)
MAIZE_RE = re.compile(r"^Zm\d{5}[a-z]{1,2}\d+(?:_[PT]\d+)?$", re.IGNORECASE)
TOMATO_RE = re.compile(r"^Solyc\d{2}g\d{6}(?:\.\d+)?$", re.IGNORECASE)
SOYBEAN_RE = re.compile(r"^Glyma\.\d{2}G\d{6}(?:\.\d+)?$", re.IGNORECASE)


def classify_protein_input(value: str, local_file: str | Path | None = None) -> dict[str, Any]:
    """Identify the input type for downstream plant-aware resolution."""
    if local_file:
        p = Path(local_file).expanduser().resolve()
        if not p.is_file():
            raise FileNotFoundError(f"Local protein structure not found: {p}")
        return {
            "raw": value or p.stem,
            "kind": "local_file",
            "path": str(p),
            "format": p.suffix.lower().lstrip("."),
            "normalized": p.stem,
        }

    text = str(value).strip()
    maybe_path = Path(text).expanduser()
    if maybe_path.is_file() and maybe_path.suffix.lower() in {".pdb", ".cif", ".mmcif", ".ent"}:
        resolved = maybe_path.resolve()
        return {
            "raw": text,
            "kind": "local_file",
            "path": str(resolved),
            "format": resolved.suffix.lower().lstrip("."),
            "normalized": resolved.stem,
        }

    if PDB_RE.match(text):
        return {"raw": text, "kind": "pdb_id", "normalized": text.upper()}
    if UNIPROT_RE.match(text.upper()):
        return {"raw": text, "kind": "uniprot", "normalized": text.upper().split("-")[0]}
    if NCBI_RE.match(text):
        return {"raw": text, "kind": "ncbi_refseq", "normalized": text.upper()}
    if TAIR_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "TAIR", "organism_hint": "Arabidopsis thaliana", "normalized": text.upper().split(".")[0]}
    if RICE_MSU_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "MSU", "organism_hint": "Oryza sativa", "normalized": text.split(".")[0]}
    if RICE_RAP_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "RAP-DB", "organism_hint": "Oryza sativa", "normalized": text.split("-")[0]}
    if MAIZE_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "MaizeGDB", "organism_hint": "Zea mays", "normalized": text.split("_")[0]}
    if TOMATO_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "SolGenomics", "organism_hint": "Solanum lycopersicum", "normalized": text.split(".")[0]}
    if SOYBEAN_RE.match(text):
        return {"raw": text, "kind": "plant_locus", "database": "SoyBase", "organism_hint": "Glycine max", "normalized": text.split(".")[0]}

    return {"raw": text, "kind": "gene_or_name", "normalized": text}
