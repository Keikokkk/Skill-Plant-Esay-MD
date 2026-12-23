#!/usr/bin/env python3
"""Step 3: Desalt, stereochemistry audit, Dimorphite-DL pH protonation, ETKDGv3 + MMFF94/UFF, Meeko/OBabel PDBQT."""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Any

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, QED, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

from common import get_cfg, run_cmd


def desalt_and_audit(smiles: str) -> tuple[Chem.Mol, str, dict[str, Any]]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    lfc = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
    parent = lfc.choose(mol)
    Chem.SanitizeMol(parent)
    parent_smiles = Chem.MolToSmiles(parent, isomericSmiles=True)

    # Chirality audit (crucial for plant hormones, terpenoids, glycosides)
    chiral_centers = Chem.FindMolChiralCenters(parent, includeUnassigned=True)
    undefined_chiral = [idx for idx, label in chiral_centers if label == "?"]

    mw = round(float(Descriptors.MolWt(parent)), 2)
    logp = round(float(Descriptors.MolLogP(parent)), 2)
    hbd = int(Descriptors.NumHDonors(parent))
    hba = int(Descriptors.NumHAcceptors(parent))
    tpsa = round(float(Descriptors.TPSA(parent)), 2)
    rotb = int(Descriptors.NumRotatableBonds(parent))
    heavy = int(parent.GetNumHeavyAtoms())
    qed_val = round(float(QED.qed(parent)), 3)
    formula = rdMolDescriptors.CalcMolFormula(parent)

    info = {
        "parent_smiles": parent_smiles,
        "desalted": parent_smiles != Chem.MolToSmiles(mol, isomericSmiles=True),
        "formula": formula,
        "mw": mw,
        "logp": logp,
        "hbd": hbd,
        "hba": hba,
        "tpsa": tpsa,
        "rotatable_bonds": rotb,
        "heavy_atoms": heavy,
        "qed": qed_val,
        "chiral_center_count": len(chiral_centers),
        "undefined_chiral_centers": undefined_chiral,
        "chiral_warning": (
            f"{len(undefined_chiral)} undefined chiral center(s) detected; verify stereoisomer for plant natural product."
            if undefined_chiral
            else None
        ),
        "formal_charge_raw": int(Chem.GetFormalCharge(parent)),
    }
    return parent, parent_smiles, info


def protonate_for_ph(
    parent_smiles: str,
    ph: float,
    *,
    use_dimorphite: bool = True,
    ph_tolerance: float = 0.5,
) -> tuple[str, dict[str, Any]]:
    """Use Dimorphite-DL to assign dominant protonation microstate at target plant subcellular pH."""
    if use_dimorphite:
        try:
            from dimorphite_dl import protonate_smiles

            variants = protonate_smiles(
                parent_smiles,
                ph_min=max(1.0, ph - ph_tolerance),
                ph_max=min(13.0, ph + ph_tolerance),
                precision=0.5,
                max_variants=16,
            )
            valid = [s for s in (variants or []) if Chem.MolFromSmiles(s) is not None]
            if valid:
                # Choose variant closest to minimal absolute formal charge while respecting ionizable groups
                def _score_variant(smi: str) -> tuple[int, int]:
                    m = Chem.MolFromSmiles(smi)
                    q = abs(Chem.GetFormalCharge(m))
                    return (q, len(smi))

                # If Dimorphite returns multiple states, prefer the one at exact target pH
                exact = protonate_smiles(
                    parent_smiles,
                    ph_min=ph,
                    ph_max=ph,
                    precision=0.2,
                    max_variants=8,
                )
                exact_valid = [s for s in (exact or []) if Chem.MolFromSmiles(s) is not None]
                chosen = exact_valid[0] if exact_valid else sorted(valid, key=_score_variant)[0]
                m_chosen = Chem.MolFromSmiles(chosen)
                return chosen, {
                    "engine": "dimorphite_dl",
                    "target_ph": ph,
                    "chosen_smiles": chosen,
                    "formal_charge": int(Chem.GetFormalCharge(m_chosen)),
                    "variant_count": len(valid),
                    "all_variants": valid[:6],
                }
        except Exception as exc:
            return parent_smiles, {
                "engine": "raw_fallback",
                "target_ph": ph,
                "chosen_smiles": parent_smiles,
                "formal_charge": int(Chem.GetFormalCharge(Chem.MolFromSmiles(parent_smiles))),
                "warning": f"Dimorphite-DL failed ({exc}); retained standardized SMILES",
            }
    return parent_smiles, {
        "engine": "disabled",
        "target_ph": ph,
        "chosen_smiles": parent_smiles,
        "formal_charge": int(Chem.GetFormalCharge(Chem.MolFromSmiles(parent_smiles))),
    }


def generate_3d_sdf(
    smiles: str,
    output_sdf: Path,
    *,
    num_conformers: int = 50,
    prune_rms_thresh: float = 0.5,
    random_seed: int = 42,
    preferred_ff: str = "MMFF94",
) -> dict[str, Any]:
    """Generate ETKDGv3 conformer ensemble and minimize with MMFF94 (smooth fallback to UFF)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Cannot parse protonated SMILES: {smiles}")
    mol_h = Chem.AddHs(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    params.numThreads = 0
    params.pruneRmsThresh = float(prune_rms_thresh)
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True

    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=int(num_conformers), params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=max(10, int(num_conformers // 2)), params=params))
    if not cids:
        rc = AllChem.EmbedMolecule(mol_h, randomSeed=int(random_seed), useRandomCoords=True)
        if rc != 0:
            raise RuntimeError("RDKit failed to embed 3D coordinates for ligand.")
        cids = [0]

    ff_used = "MMFF94"
    energies: list[tuple[int, float, bool]] = []
    mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h) if preferred_ff.upper().startswith("MMFF") else None
    if mmff_props is not None:
        for cid in cids:
            res = AllChem.MMFFOptimizeMolecule(mol_h, confId=cid, maxIters=500)
            ff = AllChem.MMFFGetMoleculeForceField(mol_h, mmff_props, confId=cid)
            if ff is not None:
                energies.append((cid, float(ff.CalcEnergy()), res == 0))
    if not energies:
        ff_used = "UFF"
        for cid in cids:
            res = AllChem.UFFOptimizeMolecule(mol_h, confId=cid, maxIters=500)
            ff = AllChem.UFFGetMoleculeForceField(mol_h, confId=cid)
            if ff is not None:
                energies.append((cid, float(ff.CalcEnergy()), res == 0))

    energies.sort(key=lambda item: item[1])
    best_cid, best_energy, converged = energies[0]

    output_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output_sdf))
    writer.write(mol_h, confId=best_cid)
    writer.close()

    return {
        "sdf": str(output_sdf),
        "conformers_generated": len(cids),
        "force_field": ff_used,
        "best_conformer_id": int(best_cid),
        "best_energy_kcal": round(best_energy, 3),
        "converged": converged,
    }


def convert_ligand_to_pdbqt(
    ligand_sdf: Path,
    ligand_pdbqt: Path,
    *,
    obabel_cmd: str,
    rigid_macrocycles: bool = True,
    log_dir: Path,
) -> dict[str, Any]:
    """Convert 3D SDF to PDBQT using Meeko (with --rigid_macrocycles) and OpenBabel fallback."""
    mk_bin = shutil.which("mk_prepare_ligand.py") or str(Path(obabel_cmd).with_name("mk_prepare_ligand.py"))
    meeko_err = None
    if Path(mk_bin).is_file():
        cmd = [mk_bin, "-i", str(ligand_sdf), "-o", str(ligand_pdbqt)]
        if rigid_macrocycles:
            cmd.append("--rigid_macrocycles")
        proc = run_cmd(cmd, cwd=ligand_pdbqt.parent, log_path=log_dir / "meeko_ligand.log", check=False)
        if proc.returncode == 0 and ligand_pdbqt.is_file() and ligand_pdbqt.stat().st_size > 80:
            return {"engine": "meeko", "rigid_macrocycles": rigid_macrocycles, "fallback_reason": None}
        meeko_err = proc.stderr[-800:] or f"rc={proc.returncode}"

    run_cmd(
        [obabel_cmd, str(ligand_sdf), "-O", str(ligand_pdbqt), "--partialcharge", "gasteiger"],
        cwd=ligand_pdbqt.parent,
        log_path=log_dir / "obabel_ligand.log",
        check=True,
    )
    return {"engine": "openbabel", "rigid_macrocycles": False, "fallback_reason": meeko_err}


def prepare_ligand(
    smiles_or_sdf: str | Path,
    prepared_dir: Path,
    cfg: dict[str, Any],
    *,
    ph: float,
    is_sdf_file: bool = False,
) -> dict[str, Any]:
    """Full Step 3 ligand standardization, pH protonation, 3D conformer optimization & PDBQT export."""
    prepared_dir.mkdir(parents=True, exist_ok=True)
    if is_sdf_file:
        suppl = Chem.SDMolSupplier(str(smiles_or_sdf), removeHs=True)
        mol = next((m for m in suppl if m is not None), None)
        if mol is None:
            raise ValueError(f"Could not read valid molecule from SDF: {smiles_or_sdf}")
        input_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    else:
        input_smiles = str(smiles_or_sdf).strip()

    _, parent_smiles, audit = desalt_and_audit(input_smiles)
    prot_smiles, prot_info = protonate_for_ph(
        parent_smiles,
        ph=ph,
        use_dimorphite=bool(get_cfg(cfg, "ligand.use_dimorphite_dl", True)),
        ph_tolerance=float(get_cfg(cfg, "ligand.ph_tolerance", 0.5)),
    )

    ligand_sdf = prepared_dir / "ligand.sdf"
    conf_info = generate_3d_sdf(
        prot_smiles,
        ligand_sdf,
        num_conformers=int(get_cfg(cfg, "ligand.num_conformers", 50)),
        prune_rms_thresh=float(get_cfg(cfg, "ligand.prune_rms_thresh", 0.5)),
        random_seed=int(get_cfg(cfg, "ligand.conformer_seed", 42)),
        preferred_ff=str(get_cfg(cfg, "ligand.force_field", "MMFF94")),
    )

    ligand_pdbqt = prepared_dir / "ligand.pdbqt"
    pdbqt_info = convert_ligand_to_pdbqt(
        ligand_sdf,
        ligand_pdbqt,
        obabel_cmd=str(get_cfg(cfg, "environment.obabel_cmd", "obabel")),
        rigid_macrocycles=bool(get_cfg(cfg, "ligand.rigid_macrocycles", True)),
        log_dir=prepared_dir,
    )

    return {
        "ligand_sdf": str(ligand_sdf),
        "ligand_pdbqt": str(ligand_pdbqt),
        "audit": audit,
        "protonation": prot_info,
        "conformer": conf_info,
        "pdbqt": pdbqt_info,
    }
