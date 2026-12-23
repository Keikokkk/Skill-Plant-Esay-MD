#!/usr/bin/env python3
"""Step 2: Plant protein receptor preparation (HETATM whitelist, IDR trim, PDBFixer safe fallback, Meeko/OBabel PDBQT + metal validator)."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np

from common import atomic_write_json, get_cfg, run_cmd

VALID_METAL_PDBQT_TYPES = {"FE", "MG", "ZN", "MN", "CA", "CU", "NA", "K", "CO", "NI"}


def classify_hetatm(
    pdb_path: Path,
    *,
    water_names: set[str],
    buffer_names: set[str],
    metal_names: set[str],
    cofactor_names: set[str],
    drop_cofactors: set[str] | None = None,
) -> dict[str, list[dict[str, Any]]]:
    drop_set = {x.upper() for x in (drop_cofactors or set())}
    grouped: dict[tuple[str, str, str], list[str]] = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("HETATM"):
            continue
        resn = line[17:20].strip().upper()
        chain = line[21:22].strip() or "A"
        resi = line[22:26].strip()
        grouped.setdefault((resn, chain, resi), []).append(line)

    out: dict[str, list[dict[str, Any]]] = {
        "native_ligands": [],
        "waters": [],
        "buffers": [],
        "metals": [],
        "cofactors": [],
    }
    for (resn, chain, resi), lines in grouped.items():
        coords = np.array(
            [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines], dtype=float
        )
        rec = {
            "resn": resn,
            "chain": chain,
            "resi": resi,
            "natoms": len(lines),
            "center": [round(float(v), 3) for v in coords.mean(axis=0)],
            "lines": lines,
        }
        if resn in water_names:
            out["waters"].append(rec)
        elif resn in buffer_names:
            out["buffers"].append(rec)
        elif resn in metal_names:
            out["metals"].append(rec)
        elif resn in cofactor_names and resn not in drop_set:
            out["cofactors"].append(rec)
        elif len(lines) >= 4:
            out["native_ligands"].append(rec)
    return out


def select_oligomer_chains(
    pdb_path: Path,
    classification: dict[str, list[dict[str, Any]]],
    forced_chains: list[str] | None = None,
    interface_cutoff: float = 6.0,
) -> list[str]:
    """Select protein chains, preserving homodimer/oligomer interface chains within 6 A of ligand."""
    chain_coords: dict[str, list[list[float]]] = {}
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("ATOM  "):
            ch = line[21:22].strip() or "A"
            chain_coords.setdefault(ch, []).append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            )
    if not chain_coords:
        raise ValueError(f"No ATOM records found in {pdb_path}")
    if forced_chains:
        return [c for c in forced_chains if c in chain_coords] or [sorted(chain_coords)[0]]
    if len(chain_coords) == 1:
        return list(chain_coords.keys())

    nl = classification["native_ligands"]
    if nl:
        primary = max(nl, key=lambda r: r["natoms"])
        lig_xyz = np.array(
            [[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in primary["lines"]],
            dtype=float,
        )
        selected: set[str] = {primary["chain"]} if primary["chain"] in chain_coords else set()
        for ch, pts in chain_coords.items():
            arr = np.asarray(pts, dtype=float)
            # Check minimum distance from chain to ligand
            dists = np.linalg.norm(arr[:, None, :] - lig_xyz[None, :, :], axis=-1)
            if float(dists.min()) <= interface_cutoff:
                selected.add(ch)
        if selected:
            return sorted(selected)
    # Default: largest chain (usually Chain A)
    return [max(chain_coords.items(), key=lambda kv: len(kv[1]))[0]]


def trim_terminal_idr_lines(
    atom_lines: list[str],
    *,
    is_alphafold: bool,
    enabled: bool,
    plddt_cutoff: float = 50.0,
    min_length: int = 15,
) -> tuple[list[str], dict[str, Any]]:
    """Trim contiguous N/C-terminal low-pLDDT disordered tails while preserving residue map."""
    by_chain_res: dict[str, list[tuple[str, float]]] = {}
    seen: set[tuple[str, str]] = set()
    for line in atom_lines:
        if not line.startswith("ATOM  "):
            continue
        ch = line[21:22].strip() or "A"
        resi = line[22:26].strip()
        atom_name = line[12:16].strip()
        if atom_name == "CA" and (ch, resi) not in seen:
            seen.add((ch, resi))
            try:
                bf = float(line[60:66].strip())
            except ValueError:
                bf = 100.0
            by_chain_res.setdefault(ch, []).append((resi, bf))

    trimmed_keys: set[tuple[str, str]] = set()
    trim_summary: dict[str, Any] = {"trimmed": False, "chains": {}}
    if is_alphafold and enabled:
        for ch, residues in by_chain_res.items():
            n = len(residues)
            if n <= min_length * 2:
                continue
            n_cut = 0
            while n_cut < n and residues[n_cut][1] < plddt_cutoff:
                n_cut += 1
            c_cut = 0
            while c_cut < (n - n_cut) and residues[n - 1 - c_cut][1] < plddt_cutoff:
                c_cut += 1
            removed_n = residues[:n_cut] if n_cut >= min_length else []
            removed_c = residues[n - c_cut :] if c_cut >= min_length else []
            for resi, _ in removed_n + removed_c:
                trimmed_keys.add((ch, resi))
            if removed_n or removed_c:
                trim_summary["trimmed"] = True
                trim_summary["chains"][ch] = {
                    "n_term_removed": len(removed_n),
                    "c_term_removed": len(removed_c),
                }

    kept_lines: list[str] = []
    residue_map: list[dict[str, Any]] = []
    mapped_seen: set[tuple[str, str]] = set()
    for line in atom_lines:
        if line.startswith("ATOM  "):
            ch = line[21:22].strip() or "A"
            resi = line[22:26].strip()
            resn = line[17:20].strip()
            if (ch, resi) in trimmed_keys:
                continue
            if (ch, resi) not in mapped_seen:
                mapped_seen.add((ch, resi))
                residue_map.append({"chain": ch, "resname": resn, "original_resnum": resi})
            kept_lines.append(line)
        else:
            kept_lines.append(line)

    trim_summary["residue_map"] = residue_map
    return kept_lines, trim_summary


def decide_retained_metals(
    classification: dict[str, list[dict[str, Any]]],
    selected_chains: list[str],
    proximity_cutoff: float = 10.0,
) -> list[dict[str, Any]]:
    sel_set = set(selected_chains)
    ref_centers: list[np.ndarray] = []
    for item in classification["native_ligands"] + classification["cofactors"]:
        if item["chain"] in sel_set:
            ref_centers.append(np.asarray(item["center"], dtype=float))
    kept: list[dict[str, Any]] = []
    for metal in classification["metals"]:
        if metal["chain"] not in sel_set:
            continue
        if not ref_centers:
            # In apo plant metalloenzymes, keep metals on selected chain
            kept.append(metal)
            continue
        mc = np.asarray(metal["center"], dtype=float)
        if min(float(np.linalg.norm(mc - rc)) for rc in ref_centers) <= proximity_cutoff:
            kept.append(metal)
    return kept


def run_pdbfixer_safe(pre_clean_pdb: Path, output_pdb: Path, ph: float) -> dict[str, Any]:
    """Repair missing atoms/hydrogens via PDBFixer with heterogen-safe fallback."""
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer

    def _fix(src: Path) -> PDBFixer:
        fixer = PDBFixer(filename=str(src))
        fixer.findMissingResidues()
        # Avoid modelling huge terminal missing loops that distort pockets
        chains = list(fixer.topology.chains())
        keys_to_drop = []
        for (chain_idx, res_idx), missing in fixer.missingResidues.items():
            chain_len = len(list(chains[chain_idx].residues()))
            if res_idx == 0 or res_idx >= chain_len or len(missing) > 10:
                keys_to_drop.append((chain_idx, res_idx))
        for k in keys_to_drop:
            fixer.missingResidues.pop(k, None)
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(ph)
        return fixer

    src_lines = pre_clean_pdb.read_text(encoding="utf-8", errors="replace").splitlines()
    het_lines = [ln for ln in src_lines if ln.startswith("HETATM")]
    used_fallback = False
    fallback_reason = None
    try:
        fixer = _fix(pre_clean_pdb)
    except Exception as exc:
        if not het_lines:
            raise
        used_fallback = True
        fallback_reason = str(exc)
        prot_only = pre_clean_pdb.with_suffix(".protein_only.pdb")
        prot_only.write_text(
            "\n".join(ln for ln in src_lines if not ln.startswith("HETATM")) + "\nEND\n",
            encoding="utf-8",
        )
        fixer = _fix(prot_only)

    with output_pdb.open("w", encoding="utf-8") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    if used_fallback and het_lines:
        repaired = output_pdb.read_text(encoding="utf-8").splitlines()
        while repaired and repaired[-1].strip() in {"END", ""}:
            repaired.pop()
        repaired.extend(het_lines)
        repaired.append("END")
        output_pdb.write_text("\n".join(repaired) + "\n", encoding="utf-8")

    return {"used_heterogen_fallback": used_fallback, "fallback_reason": fallback_reason}


def validate_and_fix_pdbqt_metals(pdbqt_path: Path, expected_metals: set[str]) -> dict[str, Any]:
    """Ensure retained metal ions keep proper AutoDock Vina atom types in receptor.pdbqt."""
    lines = pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines()
    fixed_lines: list[str] = []
    metals_found: list[str] = []
    repaired_count = 0
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM")):
            resn = line[17:20].strip().upper()
            atom_name = line[12:16].strip().upper()
            if resn in VALID_METAL_PDBQT_TYPES or (atom_name in expected_metals and len(resn) <= 2):
                metal_sym = resn if resn in VALID_METAL_PDBQT_TYPES else atom_name
                metals_found.append(metal_sym)
                parts = line.rstrip()
                # PDBQT atom type sits in columns 78-79 (index 77:79)
                cur_type = parts[77:].strip().upper() if len(parts) >= 78 else ""
                if cur_type != metal_sym:
                    padded = parts[:77].ljust(77)
                    # Capitalize 2-char metal symbol as AutoDock style e.g. Mg, Zn, Fe, Mn, Ca, Cu
                    ad_type = metal_sym[0].upper() + metal_sym[1:].lower() if len(metal_sym) == 2 else metal_sym.upper()
                    line = f"{padded}{ad_type:<2s}"
                    repaired_count += 1
        fixed_lines.append(line)
    if repaired_count > 0:
        pdbqt_path.write_text("\n".join(fixed_lines) + "\n", encoding="utf-8")
    return {
        "metals_expected": sorted(expected_metals),
        "metals_found": sorted(set(metals_found)),
        "repaired_metal_lines": repaired_count,
        "ok": all(m in set(metals_found) for m in expected_metals) if expected_metals else True,
    }


def convert_receptor_to_pdbqt(
    protein_clean_pdb: Path,
    receptor_pdbqt: Path,
    *,
    obabel_cmd: str,
    expected_metals: set[str],
    log_dir: Path,
) -> dict[str, Any]:
    """Convert cleaned receptor to PDBQT using Meeko (correct -o/-p flags) with OpenBabel fallback."""
    engine = "meeko"
    meeko_err = None
    mk_bin = shutil.which("mk_prepare_receptor.py") or str(Path(obabel_cmd).with_name("mk_prepare_receptor.py"))
    base_out = receptor_pdbqt.with_suffix("")
    if Path(mk_bin).is_file() and not expected_metals:
        try:
            proc = run_cmd(
                [mk_bin, "-i", str(protein_clean_pdb), "-o", str(base_out), "-p", "--allow_bad_res"],
                cwd=receptor_pdbqt.parent,
                log_path=log_dir / "meeko_receptor.log",
                check=False,
            )
            if proc.returncode == 0 and receptor_pdbqt.is_file() and receptor_pdbqt.stat().st_size > 200:
                metal_qa = validate_and_fix_pdbqt_metals(receptor_pdbqt, expected_metals)
                return {"engine": engine, "fallback_reason": None, "metal_qa": metal_qa}
            meeko_err = proc.stderr[-800:] or f"rc={proc.returncode}"
        except Exception as exc:
            meeko_err = str(exc)
    else:
        meeko_err = "retained metals/cofactors or mk_prepare_receptor.py unavailable; using OpenBabel"

    engine = "openbabel"
    run_cmd(
        [obabel_cmd, str(protein_clean_pdb), "-O", str(receptor_pdbqt), "-xr", "--partialcharge", "gasteiger"],
        cwd=receptor_pdbqt.parent,
        log_path=log_dir / "obabel_receptor.log",
        check=True,
    )
    if not receptor_pdbqt.is_file() or receptor_pdbqt.stat().st_size == 0:
        raise RuntimeError("OpenBabel failed to generate non-empty receptor.pdbqt")
    metal_qa = validate_and_fix_pdbqt_metals(receptor_pdbqt, expected_metals)
    return {"engine": engine, "fallback_reason": meeko_err, "metal_qa": metal_qa}


def prepare_plant_receptor(
    original_pdb: Path,
    prepared_dir: Path,
    cfg: dict[str, Any],
    *,
    ph: float,
    is_alphafold: bool = False,
    forced_chains: list[str] | None = None,
    drop_cofactors: set[str] | None = None,
) -> dict[str, Any]:
    """Full Step 2 receptor preparation pipeline."""
    prepared_dir.mkdir(parents=True, exist_ok=True)
    water_names = {x.upper() for x in get_cfg(cfg, "plant_protein.water_names", ["HOH", "WAT"])}
    buffer_names = {x.upper() for x in get_cfg(cfg, "plant_protein.buffer_names", [])}
    metal_names = {x.upper() for x in get_cfg(cfg, "plant_protein.retain_metals", ["MG", "ZN", "MN", "FE", "CU", "CA"])}
    cofactor_names = {x.upper() for x in get_cfg(cfg, "plant_protein.retain_cofactors", [])}

    classification = classify_hetatm(
        original_pdb,
        water_names=water_names,
        buffer_names=buffer_names,
        metal_names=metal_names,
        cofactor_names=cofactor_names,
        drop_cofactors=drop_cofactors,
    )
    selected_chains = select_oligomer_chains(original_pdb, classification, forced_chains=forced_chains)
    sel_set = set(selected_chains)
    kept_metals = decide_retained_metals(
        classification,
        selected_chains,
        proximity_cutoff=float(get_cfg(cfg, "plant_protein.metal_proximity_cutoff", 10.0)),
    )
    kept_cofactors = [c for c in classification["cofactors"] if c["chain"] in sel_set]
    keep_het_keys = {(x["resn"], x["chain"], x["resi"]) for x in kept_cofactors + kept_metals}

    raw_atom_lines: list[str] = []
    het_lines: list[str] = []
    for raw in original_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.rstrip("\r\n")
        if line.startswith("ATOM  "):
            ch = line[21:22].strip() or "A"
            if ch in sel_set:
                raw_atom_lines.append(line[:80])
        elif line.startswith("HETATM"):
            key = (line[17:20].strip().upper(), line[21:22].strip() or "A", line[22:26].strip())
            if key in keep_het_keys:
                het_lines.append(line[:80])

    kept_atom_lines, trim_info = trim_terminal_idr_lines(
        raw_atom_lines,
        is_alphafold=is_alphafold,
        enabled=bool(get_cfg(cfg, "plant_protein.trim_terminal_idr", True)),
        plddt_cutoff=float(get_cfg(cfg, "plant_protein.idr_plddt_cutoff", 50.0)),
        min_length=int(get_cfg(cfg, "plant_protein.idr_min_length", 15)),
    )
    residue_map_path = prepared_dir / "residue_map.json"
    atomic_write_json(residue_map_path, trim_info)

    pre_clean_pdb = prepared_dir / "protein_pre_clean.pdb"
    pre_clean_pdb.write_text("\n".join(kept_atom_lines + het_lines + ["END"]) + "\n", encoding="utf-8")

    protein_clean_pdb = prepared_dir / "protein_clean.pdb"
    fixer_info = run_pdbfixer_safe(pre_clean_pdb, protein_clean_pdb, ph=ph)

    # Preserve pLDDT B-factors on AlphaFold structures after PDBFixer (OpenMM resets B-factors to 0)
    if is_alphafold:
        bf_lookup: dict[tuple[str, str], str] = {}
        for ln in kept_atom_lines:
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
                bf_lookup[(ln[21:22].strip() or "A", ln[22:26].strip())] = ln[60:66]
        patched: list[str] = []
        for ln in protein_clean_pdb.read_text(encoding="utf-8").splitlines():
            if ln.startswith("ATOM  ") and len(ln) >= 66:
                bf = bf_lookup.get((ln[21:22].strip() or "A", ln[22:26].strip()))
                if bf:
                    ln = ln[:60] + bf + ln[66:]
            patched.append(ln)
        protein_clean_pdb.write_text("\n".join(patched) + "\n", encoding="utf-8")

    receptor_pdbqt = prepared_dir / "receptor.pdbqt"
    obabel_cmd = str(get_cfg(cfg, "environment.obabel_cmd", "obabel"))
    expected_metals = {m["resn"] for m in kept_metals}
    pdbqt_info = convert_receptor_to_pdbqt(
        protein_clean_pdb,
        receptor_pdbqt,
        obabel_cmd=obabel_cmd,
        expected_metals=expected_metals,
        log_dir=prepared_dir,
    )

    # Save primary native ligand info if present on selected chains
    chain_ligs = [l for l in classification["native_ligands"] if l["chain"] in sel_set]
    primary_native = max(chain_ligs, key=lambda r: r["natoms"]) if chain_ligs else None
    native_info_path = prepared_dir / "native_ligand_info.json"
    if primary_native:
        atomic_write_json(
            native_info_path,
            {k: v for k, v in primary_native.items() if k != "lines"},
        )

    return {
        "protein_clean_pdb": str(protein_clean_pdb),
        "receptor_pdbqt": str(receptor_pdbqt),
        "residue_map": str(residue_map_path),
        "chains": selected_chains,
        "ph": ph,
        "cofactors": [f"{c['resn']}:{c['chain']}:{c['resi']}" for c in kept_cofactors],
        "metals": [f"{m['resn']}:{m['chain']}:{m['resi']}" for m in kept_metals],
        "native_ligand": {k: v for k, v in primary_native.items() if k != "lines"} if primary_native else None,
        "removed_waters": len(classification["waters"]),
        "removed_buffers": len(classification["buffers"]),
        "idr_trim": {"trimmed": trim_info["trimmed"], "chains": trim_info["chains"]},
        "pdbfixer": fixer_info,
        "pdbqt": pdbqt_info,
    }
