#!/usr/bin/env python3
"""Plant-specialized PDB candidate ranking (supports X-ray & Cryo-EM, Viridiplantae priority)."""

from __future__ import annotations

from typing import Any

DEFAULT_IGNORED_NONPOLY = {
    "HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "PEG", "EDO", "ACT", "DMS",
    "DMSO", "EOH", "MPD", "PG4", "MES", "TRS", "CIT", "FMT", "CL", "NA",
    "K", "BR", "IOD", "NO3", "URE", "BME", "NAG", "MAN",
}


def rank_plant_pdb_entries(
    entries: dict[str, dict[str, Any]],
    *,
    target_organism: str | None = None,
    target_seq_length: int | None = None,
    cofactors: set[str] | None = None,
    max_xray_res: float = 2.5,
    max_cryoem_res: float = 3.0,
) -> list[dict[str, Any]]:
    """Score candidate PDB entries for plant protein–small-molecule docking."""
    cofactor_set = {c.upper() for c in (cofactors or set())}
    ranked: list[dict[str, Any]] = []
    target_org_low = (target_organism or "").strip().casefold()

    for pdb_id, info in entries.items():
        if "error" in info:
            continue
        score = 0.0
        positives: list[str] = []
        cautions: list[str] = []

        # 1. Organism / taxonomy match
        orgs = [o.casefold() for o in (info.get("organisms") or [])]
        if target_org_low and any(target_org_low in o for o in orgs):
            score += 4.0
            positives.append(f"exact plant species ({info.get('organism')})")
        elif orgs:
            score += 2.0
            positives.append(f"organism: {info.get('organism')}")

        # 2. Method & resolution (Cryo-EM is NOT penalized for plant membrane proteins!)
        method = str(info.get("method", "")).upper()
        res = info.get("resolution")
        is_xray = "X-RAY" in method
        is_cryoem = "ELECTRON MICROSCOPY" in method or "CRYO" in method
        if is_xray:
            score += 2.0
            positives.append("X-ray diffraction")
        elif is_cryoem:
            score += 1.5
            positives.append("Cryo-EM structure (plant-compatible)")
        else:
            score -= 2.0
            cautions.append(f"non-X-ray/Cryo-EM method ({method or 'unknown'})")

        if res is not None:
            if res <= 2.0:
                score += 3.0
                positives.append(f"high resolution ({res:.2f} A)")
            elif res <= max_xray_res:
                score += 2.0
                positives.append(f"good resolution ({res:.2f} A)")
            elif res <= max_cryoem_res:
                score += 1.0
                positives.append(f"acceptable resolution ({res:.2f} A)")
            else:
                score -= 2.0
                cautions.append(f"low resolution ({res:.2f} A)")

        # 3. Co-crystal ligands & intact plant cofactors
        raw_ligs = [l.upper() for l in (info.get("ligands") or [])]
        relevant_ligs = [l for l in raw_ligs if l not in DEFAULT_IGNORED_NONPOLY and l not in cofactor_set]
        intact_cof = [l for l in raw_ligs if l in cofactor_set]
        if relevant_ligs:
            score += 4.0
            positives.append(f"co-crystal ligand(s): {', '.join(relevant_ligs[:4])}")
        else:
            cautions.append("apo / no non-buffer co-crystal ligand")
        if intact_cof:
            score += 2.0
            positives.append(f"intact cofactor(s): {', '.join(intact_cof[:4])}")

        # 4. Sequence coverage & mutations
        seq_len = int(info.get("seq_length") or 0)
        if target_seq_length and seq_len:
            cov = min(1.0, seq_len / float(target_seq_length))
            if cov >= 0.80:
                score += 2.0
                positives.append(f"coverage ~{cov * 100:.0f}%")
            elif cov < 0.50:
                score -= 2.0
                cautions.append(f"partial construct (~{cov * 100:.0f}% coverage)")

        muts = int(info.get("mutation_count") or 0)
        if muts > 0:
            score -= 1.5
            cautions.append(f"{muts} engineered mutation(s)")

        ranked.append(
            {
                "pdb_id": pdb_id,
                "score": round(score, 2),
                "positives": positives,
                "cautions": cautions,
                "relevant_ligands": relevant_ligs,
                "cofactors": intact_cof,
                "info": info,
            }
        )

    ranked.sort(
        key=lambda r: (
            r["score"],
            -(r["info"].get("resolution") if r["info"].get("resolution") is not None else 99.0),
        ),
        reverse=True,
    )
    return ranked
