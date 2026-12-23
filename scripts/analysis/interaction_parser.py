#!/usr/bin/env python3
"""Parse all 8 PLIP interaction classes into coordinate-rich interaction_master.json + VdW halo."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from protein.uniprot_search import annotate_residue_domains

INTERACTION_DISPLAY = {
    "hydrogen_bond": "Hydrogen Bond",
    "hydrophobic": "Hydrophobic",
    "salt_bridge": "Salt Bridge",
    "pi_stacking": "Pi-Stacking",
    "pi_cation": "Pi-Cation",
    "halogen_bond": "Halogen Bond",
    "water_bridge": "Water Bridge",
    "metal_coordination": "Metal Coordination",
}


def _coord(value: Any) -> list[float] | None:
    if value is None:
        return None
    try:
        return [round(float(x), 4) for x in list(value)[:3]]
    except Exception:
        return None


def parse_pdb_atoms(path: str | Path) -> dict[int, dict[str, Any]]:
    atoms: dict[int, dict[str, Any]] = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            serial = int(line[6:11])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        except ValueError:
            continue
        atoms[serial] = {
            "serial": serial,
            "record": line[:6].strip(),
            "atom_name": line[12:16].strip(),
            "residue_name": line[17:20].strip().upper(),
            "chain": line[21:22].strip() or "A",
            "residue_number": line[22:26].strip(),
            "element": line[76:78].strip().upper() if len(line) >= 78 else "",
            "coordinate": _coord(xyz),
        }
    return atoms


def _ids(value: Any) -> list[int]:
    if value is None:
        return []
    if isinstance(value, (list, tuple, set)):
        return [int(v) for v in value]
    return [int(value)]


def _atom_names(atom_map: dict[int, dict[str, Any]], values: Iterable[int]) -> list[str]:
    return [atom_map[v]["atom_name"] for v in values if v in atom_map]


def _base_row(
    kind: str,
    item: Any,
    atom_map: dict[int, dict[str, Any]],
    pids: Iterable[int] = (),
    lids: Iterable[int] = (),
) -> dict[str, Any]:
    p_list = [int(v) for v in pids]
    l_list = [int(v) for v in lids]
    pnames = _atom_names(atom_map, p_list)
    lnames = _atom_names(atom_map, l_list)
    return {
        "interaction_id": "",
        "interaction_type": kind,
        "protein_chain": str(getattr(item, "reschain", "") or "A").strip(),
        "protein_residue_name": str(getattr(item, "restype", "") or "").strip().upper(),
        "protein_residue_number": str(getattr(item, "resnr", "") or "").strip(),
        "original_residue_number": str(getattr(item, "resnr", "") or "").strip(),
        "protein_atom_name": pnames[0] if len(pnames) == 1 else None,
        "ligand_atom_name": lnames[0] if len(lnames) == 1 else None,
        "protein_atom_names": pnames,
        "ligand_atom_names": lnames,
        "protein_atom_serials": p_list,
        "ligand_atom_serials": l_list,
        "distance": None,
        "angle": None,
        "protein_coordinate": None,
        "ligand_coordinate": None,
        "ring_center": {"protein": None, "ligand": None},
        "charge_center": {"protein": None, "ligand": None},
        "domain_annotation": "",
        "plip_source": True,
    }


def compute_vdw_surrounding_residues(
    atoms: dict[int, dict[str, Any]],
    *,
    lig_chain: str,
    lig_resname: str,
    plip_residue_keys: set[tuple[str, str, str]],
    cutoff: float = 4.0,
) -> list[dict[str, Any]]:
    """Compute non-PLIP pocket residues within VdW cutoff (for optional 2D pale-green halo)."""
    lig_pts = [
        a["coordinate"]
        for a in atoms.values()
        if a["chain"] == lig_chain and a["residue_name"] == lig_resname and a["element"] != "H" and a["coordinate"]
    ]
    if not lig_pts:
        return []
    lig_arr = np.asarray(lig_pts, dtype=float)
    by_res: dict[tuple[str, str, str], list[list[float]]] = {}
    for a in atoms.values():
        if a["record"] != "ATOM" or a["element"] == "H" or not a["coordinate"]:
            continue
        key = (a["chain"], a["residue_number"], a["residue_name"])
        if key in plip_residue_keys:
            continue
        by_res.setdefault(key, []).append(a["coordinate"])

    vdw_list: list[dict[str, Any]] = []
    for (ch, resi, resn), pts in by_res.items():
        arr = np.asarray(pts, dtype=float)
        dmat = np.linalg.norm(arr[:, None, :] - lig_arr[None, :, :], axis=-1)
        min_d = float(dmat.min())
        if min_d <= cutoff:
            idx_p, idx_l = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
            vdw_list.append(
                {
                    "protein_chain": ch,
                    "protein_residue_number": resi,
                    "protein_residue_name": resn,
                    "min_distance": round(min_d, 3),
                    "protein_coordinate": [round(float(v), 4) for v in arr[idx_p]],
                    "ligand_coordinate": [round(float(v), 4) for v in lig_arr[idx_l]],
                }
            )
    vdw_list.sort(key=lambda r: r["min_distance"])
    return vdw_list


def parse_plip_interactions(
    interaction_set: Any,
    complex_pdb: str | Path,
    *,
    lig_chain: str = "L",
    lig_resname: str = "LIG",
    uniprot_features: list[dict[str, Any]] | None = None,
    vdw_cutoff: float = 4.0,
) -> dict[str, Any]:
    """Convert PLIP interaction_set to unified interaction_master dict."""
    atoms = parse_pdb_atoms(complex_pdb)
    records: list[dict[str, Any]] = []

    for item in interaction_set.hydrophobic_contacts:
        row = _base_row("hydrophobic", item, atoms, [item.bsatom_orig_idx], [item.ligatom_orig_idx])
        row.update(
            distance=round(float(item.distance), 3),
            protein_coordinate=_coord(item.bsatom.coords),
            ligand_coordinate=_coord(item.ligatom.coords),
        )
        records.append(row)

    for item in interaction_set.hbonds_pdon + interaction_set.hbonds_ldon:
        if item.protisdon:
            patom, latom = item.d, item.a
            pids, lids = [item.d_orig_idx], [item.a_orig_idx]
        else:
            patom, latom = item.a, item.d
            pids, lids = [item.a_orig_idx], [item.d_orig_idx]
        row = _base_row("hydrogen_bond", item, atoms, pids, lids)
        row.update(
            distance=round(float(item.distance_ad), 3),
            angle=round(float(item.angle), 3),
            protein_coordinate=_coord(patom.coords),
            ligand_coordinate=_coord(latom.coords),
            donor_side="protein" if item.protisdon else "ligand",
        )
        records.append(row)

    for item in interaction_set.saltbridge_lneg + interaction_set.saltbridge_pneg:
        pg, lg = (item.positive, item.negative) if item.protispos else (item.negative, item.positive)
        row = _base_row("salt_bridge", item, atoms, _ids(pg.atoms_orig_idx), _ids(lg.atoms_orig_idx))
        pc, lc = _coord(pg.center), _coord(lg.center)
        row.update(
            distance=round(float(item.distance), 3),
            protein_coordinate=pc,
            ligand_coordinate=lc,
            charge_center={"protein": pc, "ligand": lc},
        )
        records.append(row)

    for item in interaction_set.pistacking:
        row = _base_row(
            "pi_stacking",
            item,
            atoms,
            _ids(item.proteinring.atoms_orig_idx),
            _ids(item.ligandring.atoms_orig_idx),
        )
        pc, lc = _coord(item.proteinring.center), _coord(item.ligandring.center)
        row.update(
            distance=round(float(item.distance), 3),
            angle=round(float(item.angle), 3),
            protein_coordinate=pc,
            ligand_coordinate=lc,
            ring_center={"protein": pc, "ligand": lc},
            stacking_type=str(item.type),
        )
        records.append(row)

    for item in interaction_set.pication_paro + interaction_set.pication_laro:
        if item.protcharged:
            pids, lids = _ids(item.charge.atoms_orig_idx), _ids(item.ring.atoms_orig_idx)
            pc, lc = _coord(item.charge.center), _coord(item.ring.center)
            rc, cc = {"protein": None, "ligand": lc}, {"protein": pc, "ligand": None}
        else:
            pids, lids = _ids(item.ring.atoms_orig_idx), _ids(item.charge.atoms_orig_idx)
            pc, lc = _coord(item.ring.center), _coord(item.charge.center)
            rc, cc = {"protein": pc, "ligand": None}, {"protein": None, "ligand": lc}
        row = _base_row("pi_cation", item, atoms, pids, lids)
        row.update(
            distance=round(float(item.distance), 3),
            protein_coordinate=pc,
            ligand_coordinate=lc,
            ring_center=rc,
            charge_center=cc,
        )
        records.append(row)

    for item in interaction_set.halogen_bonds:
        row = _base_row("halogen_bond", item, atoms, [item.acc_orig_idx], [item.don_orig_idx])
        row.update(
            distance=round(float(item.distance), 3),
            angle=round(float(item.don_angle), 3),
            protein_coordinate=_coord(item.acc.o.coords),
            ligand_coordinate=_coord(item.don.x.coords),
        )
        records.append(row)

    for item in interaction_set.water_bridges:
        if item.protisdon:
            pids, lids = [item.d_orig_idx], [item.a_orig_idx]
            pc, lc = _coord(item.d.coords), _coord(item.a.coords)
        else:
            pids, lids = [item.a_orig_idx], [item.d_orig_idx]
            pc, lc = _coord(item.a.coords), _coord(item.d.coords)
        row = _base_row("water_bridge", item, atoms, pids, lids)
        row.update(
            distance=round(float(min(item.distance_aw, item.distance_dw)), 3),
            angle=round(float(item.w_angle), 3),
            protein_coordinate=pc,
            ligand_coordinate=lc,
            water_coordinate=_coord(item.water.coords),
        )
        records.append(row)

    for item in interaction_set.metal_complexes:
        pids = [item.target_orig_idx] if item.location == "protein" else []
        lids = [item.target_orig_idx] if item.location == "ligand" else []
        row = _base_row("metal_coordination", item, atoms, pids, lids)
        mc = _coord(item.metal.coords)
        tc = _coord(item.target.atom.coords)
        row.update(
            distance=round(float(item.distance), 3),
            protein_coordinate=tc if item.location == "protein" else mc,
            ligand_coordinate=tc if item.location == "ligand" else mc,
            metal_type=str(item.metal_type),
            metal_location=str(item.location),
        )
        records.append(row)

    features = uniprot_features or []
    plip_keys: set[tuple[str, str, str]] = set()
    for idx, row in enumerate(records, 1):
        row["interaction_id"] = f"I{idx:04d}"
        row["residue"] = f"{row['protein_residue_name']}-{row['protein_residue_number']}"
        plip_keys.add((row["protein_chain"], row["protein_residue_number"], row["protein_residue_name"]))
        try:
            rnum = int(re.sub(r"[^0-9-]", "", row["protein_residue_number"])) if row["protein_residue_number"] else -1
        except Exception:
            rnum = -1
        if rnum > 0 and features:
            row["domain_annotation"] = annotate_residue_domains(rnum, features)

    vdw_halo = compute_vdw_surrounding_residues(
        atoms,
        lig_chain=lig_chain,
        lig_resname=lig_resname,
        plip_residue_keys=plip_keys,
        cutoff=vdw_cutoff,
    )
    counts = Counter(r["interaction_type"] for r in records)
    return {
        "schema_version": 3,
        "source": "PLIP",
        "interaction_count": len(records),
        "counts": dict(sorted(counts.items())),
        "interactions": records,
        "vdw_surrounding": vdw_halo,
    }


import re  # noqa: E402
