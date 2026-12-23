#!/usr/bin/env python3
"""Step 6a: Run PLIP once as sole classifier -> XML, interaction_master.json, summary TXT, key_residues.csv."""

from __future__ import annotations

import csv
import os
import pickle
import re
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

from analysis.interaction_parser import parse_plip_interactions
from common import atomic_write_json, atomic_write_text

FORBIDDEN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
    "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
    "TYR", "VAL", "HOH", "WAT", "DOD", "UNK",
}


def safe_ligand_resname(name: str) -> str:
    clean = re.sub(r"[^A-Za-z]", "", name or "").upper()
    for start in range(max(0, len(clean) - 2)):
        cand = clean[start : start + 3]
        if len(cand) == 3 and cand not in FORBIDDEN_RESNAMES:
            return cand
    return "LIG"


def build_complex_pdb(
    protein_clean_pdb: Path,
    best_pose_pdb: Path,
    output_complex: Path,
    *,
    resname: str,
    chain: str = "L",
    residue_number: int = 1,
) -> Path:
    prot_lines: list[str] = []
    max_serial = 0
    for line in protein_clean_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            prot_lines.append(line[:80])
            try:
                max_serial = max(max_serial, int(line[6:11]))
            except ValueError:
                pass
        elif line.startswith("TER"):
            prot_lines.append(line)

    lig_lines: list[str] = []
    serial = max_serial
    for line in best_pose_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        serial += 1
        padded = line.ljust(80)
        atom_name = padded[12:16]
        altloc = padded[16:17]
        suffix = padded[26:]
        rebuilt = f"HETATM{serial:5d} {atom_name}{altloc}{resname:>3s} {chain:1s}{residue_number:4d}{suffix}"
        lig_lines.append(rebuilt[:80])
    if not lig_lines:
        raise ValueError(f"Best pose PDB contains no ligand atoms: {best_pose_pdb}")

    output_complex.parent.mkdir(parents=True, exist_ok=True)
    output_complex.write_text(
        "\n".join(prot_lines + ["TER"] + lig_lines + ["TER", "END"]) + "\n",
        encoding="utf-8",
    )
    return output_complex


def _select_plip_site(mol: Any, resname: str, chain: str, residue_number: int) -> tuple[Any, Any]:
    matches = []
    for key, iset in mol.interaction_sets.items():
        lig = iset.ligand
        if (
            str(lig.hetid).upper() == resname.upper()
            and str(lig.chain).strip() == chain
            and int(lig.position) == int(residue_number)
        ):
            matches.append((key, iset))
    if len(matches) != 1:
        found = [str(k) for k in mol.interaction_sets]
        raise RuntimeError(
            f"Expected 1 PLIP ligand site for {resname}:{chain}:{residue_number}, found {len(matches)} ({found})"
        )
    return matches[0]


def run_plip_analysis(
    protein_clean_pdb: Path,
    best_pose_pdb: Path,
    prepared_dir: Path,
    analysis_dir: Path,
    *,
    protein_name: str,
    ligand_name: str,
    best_affinity: float,
    uniprot_features: list[dict[str, Any]] | None = None,
    lig_chain: str = "L",
    vdw_cutoff: float = 4.0,
) -> dict[str, Any]:
    """Run PLIP on the best docked complex and write master JSON, XML, TXT, and CSV."""
    from plip.basic.remote import VisualizerData
    from plip.exchange.report import StructureReport
    from plip.structure.preparation import PDBComplex

    analysis_dir.mkdir(parents=True, exist_ok=True)
    resname = safe_ligand_resname(ligand_name)
    complex_pdb = prepared_dir / "complex_for_visualization.pdb"
    build_complex_pdb(protein_clean_pdb, best_pose_pdb, complex_pdb, resname=resname, chain=lig_chain, residue_number=1)

    xml_path = analysis_dir / "plip_report.xml"
    with tempfile.TemporaryDirectory(prefix=".plip_", dir=str(analysis_dir)) as scratch:
        mol = PDBComplex()
        mol.output_path = scratch + os.sep
        mol.load_pdb(str(complex_pdb.resolve()))
        mol.analyze()
        site_key, iset = _select_plip_site(mol, resname, lig_chain, 1)
        report = StructureReport(mol, outputprefix="plip_report")
        report.write_xml()
        shutil.copyfile(Path(scratch) / "plip_report.xml", xml_path)
        master = parse_plip_interactions(
            iset,
            complex_pdb,
            lig_chain=lig_chain,
            lig_resname=resname,
            uniprot_features=uniprot_features,
            vdw_cutoff=vdw_cutoff,
        )
        vis_data = VisualizerData(mol, site_key)

    master.update(
        {
            "protein": protein_name,
            "ligand": ligand_name,
            "best_affinity": best_affinity,
            "ligand_site": {"resname": resname, "chain": lig_chain, "residue_number": 1},
        }
    )
    master_path = analysis_dir / "interaction_master.json"
    atomic_write_json(master_path, master)

    # Save visualizer_data.pkl with safe short pdbid
    vis_data.pdbid = re.sub(r"[^A-Za-z0-9_]", "_", protein_name)[:36] or "easy_md"
    vis_pkl = analysis_dir / "visualizer_data.pkl"
    with vis_pkl.open("wb") as fh:
        pickle.dump(vis_data, fh, protocol=4)

    # Key residues summary CSV (sorted by contact frequency -> directly guides mutagenesis!)
    res_agg: dict[tuple[str, str, str], dict[str, Any]] = defaultdict(
        lambda: {"types": [], "min_dist": 999.0, "domain": ""}
    )
    for row in master["interactions"]:
        key = (row["protein_chain"], row["protein_residue_number"], row["protein_residue_name"])
        rec = res_agg[key]
        rec["types"].append(row["interaction_type"])
        if row.get("distance") is not None:
            rec["min_dist"] = min(rec["min_dist"], float(row["distance"]))
        if row.get("domain_annotation"):
            rec["domain"] = row["domain_annotation"]

    key_rows = sorted(
        [
            {
                "residue": f"{resn}-{resi}",
                "chain": ch,
                "residue_name": resn,
                "residue_number": resi,
                "contact_count": len(info["types"]),
                "interaction_types": "; ".join(sorted(set(info["types"]))),
                "min_distance_A": round(info["min_dist"], 3) if info["min_dist"] < 999 else None,
                "domain_annotation": info["domain"],
            }
            for (ch, resi, resn), info in res_agg.items()
        ],
        key=lambda r: (-r["contact_count"], r["min_distance_A"] or 99.0),
    )

    key_csv = analysis_dir / "key_residues.csv"
    with key_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "residue", "chain", "residue_name", "residue_number",
                "contact_count", "interaction_types", "min_distance_A", "domain_annotation",
            ],
        )
        writer.writeheader()
        writer.writerows(key_rows)

    # Human-readable summary TXT
    lines = [
        f"easy-MD V3.0 PLIP Interaction Summary — {ligand_name} vs {protein_name}",
        "=" * 72,
        f"Best Vina Affinity (BE): {best_affinity:.2f} kcal/mol",
        f"Total PLIP Interactions: {master['interaction_count']}",
        f"Counts by Type: {master['counts']}",
        "",
        "Key Contact Residues (sorted by frequency):",
    ]
    for kr in key_rows:
        dom = f" | Domain: {kr['domain_annotation']}" if kr["domain_annotation"] else ""
        lines.append(
            f"  - {kr['residue']} (Chain {kr['chain']}): {kr['contact_count']} contact(s) "
            f"[{kr['interaction_types']}], min dist = {kr['min_distance_A']} A{dom}"
        )
    summary_txt = analysis_dir / "interaction_summary.txt"
    atomic_write_text(summary_txt, "\n".join(lines) + "\n")

    return {
        "complex_pdb": str(complex_pdb),
        "master_json": str(master_path),
        "xml": str(xml_path),
        "summary_txt": str(summary_txt),
        "key_residues_csv": str(key_csv),
        "visualizer_data_pkl": str(vis_pkl),
        "ligand_resname": resname,
        "ligand_chain": lig_chain,
        "interaction_count": master["interaction_count"],
        "counts": master["counts"],
        "key_residues": key_rows,
    }
