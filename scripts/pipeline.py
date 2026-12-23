#!/usr/bin/env python3
"""easy-MD V3.0 Master Pipeline: prepare (Steps 0-4 + confirmation) -> execute (Steps 5-8)."""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import traceback
from pathlib import Path
from typing import Any

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from analysis.interaction_report import generate_reports  # noqa: E402
from analysis.plip_analysis import run_plip_analysis  # noqa: E402
from common import (  # noqa: E402
    WORK_MARKER,
    atomic_write_json,
    atomic_write_text,
    get_cfg,
    load_config,
    new_status,
    resolve_ph,
    run_layout,
    safe_slug,
    timestamp_slug,
    update_stage,
    wsl_to_windows_path,
)
from docking.box_generation import generate_docking_box  # noqa: E402
from docking.pose_rank import rank_and_cluster_poses  # noqa: E402
from docking.redocking import run_redocking_validation  # noqa: E402
from docking.vina_run import run_triplicate_vina  # noqa: E402
from ligand.ligand_prepare import prepare_ligand  # noqa: E402
from ligand.ligand_search import download_pubchem_sdf, search_ligand_by_cas_or_name  # noqa: E402
from package_results import create_result_zip, write_provenance  # noqa: E402
from preflight import run_preflight  # noqa: E402
from protein.normalize import classify_protein_input  # noqa: E402
from protein.pdb_rank import rank_plant_pdb_entries  # noqa: E402
from protein.pdb_search import (  # noqa: E402
    download_rcsb_structure,
    enrich_rcsb_entries,
    ensure_pdb_format,
    fetch_alphafold_model,
    search_rcsb_pdb_ids,
)
from protein.protein_prepare import prepare_plant_receptor  # noqa: E402
from protein.uniprot_search import (  # noqa: E402
    fetch_ncbi_fasta,
    fetch_uniprot_by_accession,
    map_ncbi_to_uniprot,
    search_uniprot_plant,
)
from visualization.figure_composite import compose_publication_triptych  # noqa: E402
from visualization.interaction_2d import render_interaction_2d  # noqa: E402
from visualization.scene import render_3d_pymol_scene, render_energy_rmsd_summary  # noqa: E402
from visualization.visualization_validate import validate_all_visualizations  # noqa: E402


def _init_run_dir(output_root: Path, protein_tag: str, ligand_tag: str) -> dict[str, Path]:
    name = f"docking_job_{safe_slug(protein_tag, 'protein')}_{safe_slug(ligand_tag, 'ligand')}_{timestamp_slug()}"
    root = (output_root / name).resolve()
    if root.exists() and any(root.iterdir()):
        raise FileExistsError(f"Refusing to overwrite non-empty directory: {root}")
    lay = run_layout(root)
    for k in ("meta", "raw", "prepared", "pockets", "validation", "docking", "analysis", "figures"):
        lay[k].mkdir(parents=True, exist_ok=True)
    lay["marker"].write_text("easy-MD V3.0 managed run directory\n", encoding="utf-8")
    atomic_write_json(lay["status"], new_status())
    return lay


def _acquire_plant_protein(
    args: argparse.Namespace,
    raw_dir: Path,
    cfg: dict[str, Any],
) -> dict[str, Any]:
    """Resolve plant protein ID or local structure file using 3-tier PDB -> AlphaFold DB -> FASTA fallback."""
    classified = classify_protein_input(args.protein, args.protein_pdb)
    cofactors = {c.upper() for c in get_cfg(cfg, "plant_protein.retain_cofactors", [])}
    timeout = int(get_cfg(cfg, "plant_protein.request_timeout", 30))

    uniprot_info: dict[str, Any] | None = None
    pdb_id: str | None = args.pdb_id.upper() if args.pdb_id else None
    source_label = ""
    raw_struct_path: Path | None = None
    resolution: float | None = None
    method: str | None = None
    organism: str | None = None
    is_alphafold = False
    pdb_ranking: list[dict[str, Any]] = []

    # Local file direct path
    if classified["kind"] == "local_file":
        src = Path(classified["path"])
        raw_struct_path = raw_dir / f"original{src.suffix.lower()}"
        shutil.copy2(src, raw_struct_path)
        source_label = "Local structure file"
        if pdb_id:
            enriched = enrich_rcsb_entries([pdb_id], timeout=timeout).get(pdb_id, {})
            resolution = enriched.get("resolution")
            method = enriched.get("method")
            organism = enriched.get("organism")
    else:
        # Resolve UniProt identity for functional domain annotations + PDB/AF links
        if classified["kind"] == "uniprot":
            uniprot_info = fetch_uniprot_by_accession(classified["normalized"], timeout=timeout)
        elif classified["kind"] == "ncbi_refseq":
            uniprot_info = map_ncbi_to_uniprot(classified["normalized"], timeout=timeout)
        elif classified["kind"] in {"plant_locus", "gene_or_name"}:
            hits = search_uniprot_plant(
                classified["normalized"],
                organism_hint=classified.get("organism_hint"),
                timeout=timeout,
            )
            uniprot_info = hits[0] if hits else None
        elif classified["kind"] == "pdb_id":
            pdb_id = classified["normalized"]

        if uniprot_info:
            atomic_write_json(raw_dir / "uniprot_annotations.json", uniprot_info)
            organism = uniprot_info.get("organism")

        # Tier 1: RCSB PDB (explicit PDB ID or UniProt-linked / plant RCSB search)
        if pdb_id:
            enriched = enrich_rcsb_entries([pdb_id], timeout=timeout).get(pdb_id, {})
            raw_struct_path = download_rcsb_structure(pdb_id, raw_dir, timeout=timeout)
            source_label = "RCSB PDB (explicit)"
            resolution = enriched.get("resolution")
            method = enriched.get("method")
            organism = organism or enriched.get("organism")
            # Try to enrich UniProt from PDB entity if not already fetched
            if not uniprot_info and enriched.get("uniprot_ids"):
                try:
                    uniprot_info = fetch_uniprot_by_accession(enriched["uniprot_ids"][0], timeout=timeout)
                    atomic_write_json(raw_dir / "uniprot_annotations.json", uniprot_info)
                except Exception:
                    pass
        else:
            cand_ids: list[str] = []
            if uniprot_info and uniprot_info.get("pdb_ids"):
                cand_ids.extend(uniprot_info["pdb_ids"])
            if not cand_ids:
                cand_ids.extend(
                    search_rcsb_pdb_ids(
                        uniprot_info["gene_symbol"] if uniprot_info else classified["normalized"],
                        plant_only=True,
                        rows=int(get_cfg(cfg, "plant_protein.pdb_candidates", 15)),
                        timeout=timeout,
                    )
                )
            if cand_ids:
                enriched_map = enrich_rcsb_entries(cand_ids[:15], timeout=timeout)
                pdb_ranking = rank_plant_pdb_entries(
                    enriched_map,
                    target_organism=organism,
                    target_seq_length=uniprot_info.get("sequence_length") if uniprot_info else None,
                    cofactors=cofactors,
                    max_xray_res=float(get_cfg(cfg, "plant_protein.max_pdb_resolution", 2.5)),
                    max_cryoem_res=float(get_cfg(cfg, "plant_protein.max_cryoem_resolution", 3.0)),
                )
                # Accept experimental PDB if resolution is acceptable
                if pdb_ranking and pdb_ranking[0]["score"] >= 3.0:
                    top = pdb_ranking[0]
                    pdb_id = top["pdb_id"]
                    raw_struct_path = download_rcsb_structure(pdb_id, raw_dir, timeout=timeout)
                    source_label = "RCSB PDB (plant-ranked)"
                    resolution = top["info"].get("resolution")
                    method = top["info"].get("method")
                    organism = organism or top["info"].get("organism")

        # Tier 2: Dynamic AlphaFold DB fallback
        if raw_struct_path is None and uniprot_info and uniprot_info.get("accession"):
            af = fetch_alphafold_model(uniprot_info["accession"], raw_dir, timeout=timeout)
            if af:
                raw_struct_path = Path(af["path"])
                source_label = f"AlphaFold DB (v{af.get('model_version')})"
                method = "AlphaFold2 prediction"
                is_alphafold = True

        # Tier 3: Export FASTA + ColabFold/AF3 instructions
        if raw_struct_path is None:
            fasta_text = None
            if uniprot_info and uniprot_info.get("sequence"):
                fasta_text = f">{uniprot_info['accession']} {uniprot_info['protein_name']}\n{uniprot_info['sequence']}\n"
            elif classified["kind"] == "ncbi_refseq":
                fasta_text = fetch_ncbi_fasta(classified["normalized"], timeout=timeout)
            if fasta_text:
                fasta_path = raw_dir / f"{safe_slug(classified['normalized'])}.fasta"
                atomic_write_text(fasta_path, fasta_text)
                raise RuntimeError(
                    f"No PDB or AlphaFold DB structure found for {args.protein}. "
                    f"Exported clean FASTA to {fasta_path}. Run AlphaFold3 Server (recommended with plant cofactors) "
                    f"or ColabFold, then re-run with --protein-pdb <LOCAL_CIF_OR_PDB>."
                )
            raise RuntimeError(f"Could not resolve structure or FASTA sequence for protein: {args.protein}")

    norm_pdb = raw_dir / "original_normalized.pdb"
    norm_pdb, fmt_info = ensure_pdb_format(raw_struct_path, norm_pdb)
    if classified["kind"] == "local_file" and fmt_info.get("is_af_like"):
        is_alphafold = True
        method = method or "Predicted structure (AF/Boltz/ColabFold)"

    display_name = (
        (uniprot_info.get("gene_symbol") if uniprot_info else None)
        or (pdb_id if classified["kind"] == "pdb_id" else classified["normalized"])
    )
    structure_id = pdb_id or (uniprot_info["accession"] if uniprot_info else classified["normalized"])

    return {
        "input": args.protein,
        "display_name": display_name,
        "gene_symbol": uniprot_info.get("gene_symbol") if uniprot_info else display_name,
        "uniprot_id": uniprot_info.get("accession") if uniprot_info else None,
        "pdb_id": pdb_id,
        "structure_id": structure_id,
        "organism": organism,
        "source": source_label,
        "method": method,
        "resolution": resolution,
        "is_alphafold": is_alphafold,
        "raw_structure": str(raw_struct_path),
        "normalized_pdb": str(norm_pdb),
        "format_info": fmt_info,
        "pdb_ranking_top5": pdb_ranking[:5],
        "uniprot_features": uniprot_info.get("features", []) if uniprot_info else [],
        "uniprot_active_residues": uniprot_info.get("active_or_binding_residues", []) if uniprot_info else [],
    }


def _acquire_ligand(args: argparse.Namespace, raw_dir: Path, cfg: dict[str, Any]) -> dict[str, Any]:
    timeout = int(get_cfg(cfg, "plant_protein.request_timeout", 30))
    if args.ligand_sdf:
        src = Path(args.ligand_sdf).expanduser().resolve()
        dst = raw_dir / "ligand_raw.sdf"
        shutil.copy2(src, dst)
        return {
            "name": args.ligand_name or args.cas or src.stem,
            "cas": args.cas,
            "cid": None,
            "source": "Local SDF",
            "local_sdf": str(dst),
            "isomeric_smiles": None,
        }
    if args.smiles:
        return {
            "name": args.ligand_name or args.cas or "Ligand",
            "cas": args.cas,
            "cid": None,
            "source": "User SMILES",
            "local_sdf": None,
            "isomeric_smiles": args.smiles.strip(),
        }
    query = args.cas or args.ligand
    if not query:
        raise ValueError("Provide --cas, --ligand, --smiles, or --ligand-sdf")
    meta = search_ligand_by_cas_or_name(
        query,
        verify_xref=bool(get_cfg(cfg, "ligand.cas_verify_xref", True)),
        timeout=timeout,
    )
    if args.ligand_name:
        meta["name"] = args.ligand_name
    if meta.get("cid"):
        sdf = download_pubchem_sdf(int(meta["cid"]), raw_dir / "ligand_raw.sdf", timeout=timeout)
        meta["raw_sdf"] = str(sdf) if sdf else None
    atomic_write_json(raw_dir / "cas_metadata.json", meta)
    return meta


def cmd_prepare(args: argparse.Namespace) -> int:
    cfg = load_config(args.config)
    output_root = Path(args.output_root or get_cfg(cfg, "environment.output_root", "/mnt/d/docking_results/easy_MD"))
    ph = resolve_ph(cfg, args.subcellular_ph)

    # Step 0: Preflight
    pre = run_preflight(args.config, check_net=False)
    if not pre["ok"]:
        print(json.dumps(pre, indent=2, ensure_ascii=False), file=sys.stderr)
        print("Preflight failed. Fix missing dependencies before running prepare.", file=sys.stderr)
        return 1

    lig_tag = args.cas or args.ligand or args.ligand_name or "ligand"
    prot_tag = args.pdb_id or Path(args.protein_pdb).stem if args.protein_pdb else args.protein
    lay = _init_run_dir(output_root, prot_tag, lig_tag)

    shutil.copy2(cfg["_config_path"], lay["meta"] / "config_snapshot.yaml")
    atomic_write_json(lay["meta"] / "preflight.json", pre)
    update_stage(lay["status"], "preflight", "SUCCESS", artifacts=[str(lay["meta"] / "preflight.json")])

    # Step 1: Acquisition
    update_stage(lay["status"], "acquisition", "RUNNING")
    try:
        prot_meta = _acquire_plant_protein(args, lay["raw"], cfg)
        lig_meta = _acquire_ligand(args, lay["raw"], cfg)
        update_stage(
            lay["status"],
            "acquisition",
            "SUCCESS",
            artifacts=[prot_meta["normalized_pdb"]],
        )
    except Exception as exc:
        update_stage(lay["status"], "acquisition", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    # Step 2 & 3: Receptor & Ligand Preparation
    update_stage(lay["status"], "preparation", "RUNNING")
    try:
        forced_chains = [c.strip() for c in args.chain.split(",")] if args.chain else None
        drop_cof = {c.strip().upper() for c in args.drop_cofactors.split(",")} if args.drop_cofactors else None
        prep_prot = prepare_plant_receptor(
            Path(prot_meta["normalized_pdb"]),
            lay["prepared"],
            cfg,
            ph=ph,
            is_alphafold=bool(prot_meta["is_alphafold"]),
            forced_chains=forced_chains,
            drop_cofactors=drop_cof,
        )
        prep_lig = prepare_ligand(
            lig_meta["local_sdf"] if lig_meta.get("local_sdf") else lig_meta["isomeric_smiles"],
            lay["prepared"],
            cfg,
            ph=ph,
            is_sdf_file=bool(lig_meta.get("local_sdf")),
        )
        lig_meta.update(
            audit=prep_lig["audit"],
            protonation=prep_lig["protonation"],
            conformer=prep_lig["conformer"],
            pdbqt=prep_lig["pdbqt"],
        )
        update_stage(
            lay["status"],
            "preparation",
            "SUCCESS",
            artifacts=[prep_prot["receptor_pdbqt"], prep_lig["ligand_pdbqt"]],
        )
    except Exception as exc:
        update_stage(lay["status"], "preparation", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    # Step 4: Box Detection (+ optional Redocking preview deferred or run here; run redocking in execute or prepare)
    update_stage(lay["status"], "box_and_validation", "RUNNING")
    try:
        box_info = generate_docking_box(
            Path(prot_meta["normalized_pdb"]),
            Path(prep_prot["protein_clean_pdb"]),
            lay["prepared"],
            lay["pockets"],
            cfg,
            native_ligand=prep_prot.get("native_ligand"),
            uniprot_active_residues=prot_meta.get("uniprot_active_residues"),
            is_alphafold=bool(prot_meta["is_alphafold"]),
            box_mode=args.box_mode,
            pocket_rank=args.pocket_rank,
            explicit_center=args.center,
            explicit_size=args.size,
            scoring=args.scoring,
        )
        if args.exhaustiveness:
            box_info["exhaustiveness"] = int(args.exhaustiveness)
        update_stage(lay["status"], "box_and_validation", "SUCCESS", artifacts=[box_info["box_config"]])
    except Exception as exc:
        update_stage(lay["status"], "box_and_validation", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    metadata = {
        "schema_version": 3,
        "workflow": "easy-MD V3.0",
        "config_path": cfg["_config_path"],
        "run_dir": str(lay["root"]),
        "run_dir_windows": wsl_to_windows_path(lay["root"]),
        "panel_label": args.panel_label,
        "protein": prot_meta,
        "ligand": lig_meta,
        "preparation": prep_prot,
        "box": box_info,
        "docking_params": {
            "seeds": [int(s) for s in get_cfg(cfg, "docking.seeds", [42, 2024, 8888])],
            "exhaustiveness": box_info["exhaustiveness"],
            "num_modes": box_info["num_modes"],
            "scoring": box_info["scoring"],
            "run_redocking": bool(get_cfg(cfg, "docking.run_redocking_if_cocrystal", True)) and bool(prep_prot.get("native_ligand")),
            "expected_runtime": str(get_cfg(cfg, "docking.expected_runtime", "2-15 minutes")),
        },
    }
    atomic_write_json(lay["metadata"], metadata)
    update_stage(lay["status"], "docking", "AWAITING_CONFIRMATION")

    # Print structured confirmation block
    print("=" * 72)
    print("easy-MD V3.0 — DOCKING CONFIRMATION (AWAITING USER APPROVAL)")
    print("=" * 72)
    print(f"Protein:      {prot_meta['display_name']} | Organism: {prot_meta.get('organism') or 'N/A'}")
    print(f"Structure:    {prot_meta['structure_id']} ({prot_meta['source']}) | Method: {prot_meta.get('method')} | Res: {prot_meta.get('resolution')} A")
    if box_info.get("pocket_plddt") is not None:
        print(f"Pocket pLDDT: {box_info['pocket_plddt']:.1f} (threshold >= 70.0)")
    print(f"Receptor:     Chains={prep_prot['chains']} | Cofactors={prep_prot['cofactors']} | Metals={prep_prot['metals']} | pH={ph}")
    print(f"Ligand:       {lig_meta['name']} | CAS={lig_meta.get('cas')} (verified={lig_meta.get('cas_verified')}) | CID={lig_meta.get('cid')}")
    print(f"SMILES (pH):  {lig_meta['protonation']['chosen_smiles']} (charge={lig_meta['protonation']['formal_charge']}, FF={lig_meta['conformer']['force_field']})")
    if lig_meta["audit"].get("chiral_warning"):
        print(f"CHIRAL WARN:  {lig_meta['audit']['chiral_warning']}")
    print(f"Binding Site: Tier {box_info['tier']} — {box_info['source']}")
    print(f"Grid Box:     center={box_info['center']} | size={box_info['size']} A")
    if box_info.get("candidate_pockets"):
        print(f"Top Pockets:  {len(box_info['candidate_pockets'])} detected (use --pocket-rank 1..3 to switch)")
    dp = metadata["docking_params"]
    print(f"Vina Params:  seeds={dp['seeds']} | exhaustiveness={dp['exhaustiveness']} | scoring={dp['scoring']} | redocking={dp['run_redocking']}")
    print(f"Runtime Est.: {dp['expected_runtime']}")
    print(f"Output Dir:   {lay['root']} (Windows: {wsl_to_windows_path(lay['root'])})")
    for w in box_info.get("warnings", []):
        print(f"WARNING:      {w}")
    print("-" * 72)
    print(f'To execute after approval: pipeline.py execute --run-dir "{lay["root"]}" --confirm')
    print("=" * 72)

    if args.auto_confirm:
        exec_ns = argparse.Namespace(run_dir=str(lay["root"]), confirm=True, config=args.config)
        return cmd_execute(exec_ns)
    return 0


def cmd_execute(args: argparse.Namespace) -> int:
    if not args.confirm:
        print("Refusing to execute docking without --confirm after user review.", file=sys.stderr)
        return 2

    lay = run_layout(args.run_dir)
    metadata = json.loads(lay["metadata"].read_text(encoding="utf-8"))
    cfg = load_config(args.config or metadata.get("config_path"))
    prot_meta = metadata["protein"]
    lig_meta = metadata["ligand"]
    prep_prot = metadata["preparation"]
    box_info = metadata["box"]

    # Step 5: Optional Redocking + Triplicate Vina + spyrmsd Ranking & Clustering
    update_stage(lay["status"], "docking", "RUNNING")
    try:
        redock_info = {"available": False, "status": "SKIPPED", "rmsd": None}
        if metadata["docking_params"].get("run_redocking"):
            redock_info = run_redocking_validation(
                Path(prot_meta["normalized_pdb"]),
                Path(prep_prot["receptor_pdbqt"]),
                box_info,
                prep_prot.get("native_ligand"),
                lay["validation"],
                cfg,
            )
        metadata["redocking"] = redock_info

        runs = run_triplicate_vina(
            Path(prep_prot["receptor_pdbqt"]),
            lay["prepared"] / "ligand.pdbqt",
            box_info,
            lay["docking"],
            cfg,
        )
        pose_summary = rank_and_cluster_poses(runs, lay["docking"], lay["prepared"], cfg)
        metadata["pose_summary"] = pose_summary
        atomic_write_json(lay["metadata"], metadata)
        update_stage(
            lay["status"],
            "docking",
            "SUCCESS",
            artifacts=[pose_summary["scores_csv"], pose_summary["rmsd_csv"], pose_summary["best_pose_pdb"]],
        )
    except Exception as exc:
        update_stage(lay["status"], "docking", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    # Step 6a: PLIP Single-Source-of-Truth Analysis
    update_stage(lay["status"], "interaction", "RUNNING")
    try:
        plip_out = run_plip_analysis(
            Path(prep_prot["protein_clean_pdb"]),
            Path(pose_summary["best_pose_pdb"]),
            lay["prepared"],
            lay["analysis"],
            protein_name=prot_meta["display_name"],
            ligand_name=lig_meta["name"],
            best_affinity=float(pose_summary["best"]["affinity"]),
            uniprot_features=prot_meta.get("uniprot_features"),
            lig_chain=str(get_cfg(cfg, "analysis.lig_chain", "L")),
            vdw_cutoff=float(get_cfg(cfg, "visualization.vdw_cutoff", 4.0)),
        )
        metadata["interaction"] = plip_out
        atomic_write_json(lay["metadata"], metadata)
        update_stage(
            lay["status"],
            "interaction",
            "SUCCESS",
            artifacts=[plip_out["master_json"], plip_out["xml"], plip_out["key_residues_csv"]],
        )
    except Exception as exc:
        update_stage(lay["status"], "interaction", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    # Step 6b: 3D PyMOL + 2D RDKit/CairoSVG + Publication Triptych + Stats Plot
    update_stage(lay["status"], "visualization", "RUNNING")
    try:
        pymol_out = render_3d_pymol_scene(
            Path(plip_out["complex_pdb"]),
            Path(plip_out["master_json"]),
            lay["figures"],
            cfg,
        )
        two_d_out = render_interaction_2d(
            Path(plip_out["master_json"]),
            Path(pose_summary["best_pose_pdb"]),
            lay["prepared"] / "ligand.sdf",
            lay["figures"],
            show_vdw_halo=bool(get_cfg(cfg, "visualization.show_vdw_halo_2d", True)),
            dpi=int(get_cfg(cfg, "visualization.render_dpi", 300)),
            style=str(get_cfg(cfg, "visualization.diagram_2d_style", "gradient-halos")),
            bond_line_width=float(get_cfg(cfg, "visualization.triptych.bond_line_width_2d", 4.6)),
        )
        stats_png = render_energy_rmsd_summary(
            Path(pose_summary["scores_csv"]),
            pose_summary,
            lay["figures"] / "energy_rmsd_summary.png",
        )
        triptych_out = compose_publication_triptych(
            Path(pymol_out["overview_png"]),
            Path(pymol_out["mask_png"]),
            Path(pymol_out["pocket_png"]),
            Path(two_d_out["svg"]),
            lay["figures"],
            metadata,
            pose_summary,
            cfg,
            panel_label_override=metadata.get("panel_label"),
        )
        metadata["visualization"] = {
            "pymol": pymol_out,
            "two_d": two_d_out,
            "stats_png": str(stats_png),
            "triptych": triptych_out,
        }
        atomic_write_json(lay["metadata"], metadata)
        update_stage(
            lay["status"],
            "visualization",
            "SUCCESS",
            artifacts=[pymol_out["pse"], two_d_out["svg"], triptych_out["png"], triptych_out["svg"]],
        )
    except Exception as exc:
        update_stage(lay["status"], "visualization", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1

    # Step 7 & 8: QA Gate, 4D Scientific Evaluation, HTML/MD Report, Provenance & ZIP
    update_stage(lay["status"], "qa_and_packaging", "RUNNING")
    try:
        qa_report = validate_all_visualizations(lay["root"], pose_summary)
        plip_master = json.loads(Path(plip_out["master_json"]).read_text(encoding="utf-8"))
        reports = generate_reports(
            lay["root"],
            metadata,
            pose_summary,
            plip_master,
            plip_out["key_residues"],
            caption_text=triptych_out["caption_full"],
        )
        prov_path = write_provenance(lay["root"], metadata, qa_report)
        zip_path = create_result_zip(lay["root"]) if get_cfg(cfg, "visualization.create_zip", True) else None

        metadata["qa"] = qa_report
        metadata["reports"] = {"html": reports["report_html"], "md": reports["report_md"], "zip": str(zip_path) if zip_path else None}
        atomic_write_json(lay["metadata"], metadata)

        update_stage(
            lay["status"],
            "qa_and_packaging",
            "SUCCESS" if qa_report["success"] else "FAILED",
            artifacts=[reports["report_html"], reports["report_md"], str(prov_path), *([str(zip_path)] if zip_path else [])],
            error=None if qa_report["success"] else "QA Gate validation reported failures; inspect 06_figures/visualization_metadata.json",
        )
        summary_out = {
            "success": qa_report["success"],
            "run_dir": str(lay["root"]),
            "run_dir_windows": wsl_to_windows_path(lay["root"]),
            "evaluation": reports["evaluation"],
            "triptych_png": wsl_to_windows_path(triptych_out["png"]),
            "triptych_svg": wsl_to_windows_path(triptych_out["svg"]),
            "pse": wsl_to_windows_path(pymol_out["pse"]),
            "report_html": wsl_to_windows_path(reports["report_html"]),
            "zip": wsl_to_windows_path(zip_path) if zip_path else None,
        }
        print(json.dumps(summary_out, indent=2, ensure_ascii=False))
        return 0 if qa_report["success"] else 1
    except Exception as exc:
        update_stage(lay["status"], "qa_and_packaging", "FAILED", error=str(exc))
        traceback.print_exc()
        return 1


def cmd_status(args: argparse.Namespace) -> int:
    lay = run_layout(args.run_dir)
    print(lay["status"].read_text(encoding="utf-8"))
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    lay = run_layout(args.run_dir)
    pose_summary = json.loads((lay["docking"] / "clusters.json").read_text(encoding="utf-8"))
    qa = validate_all_visualizations(lay["root"], pose_summary)
    print(json.dumps(qa, indent=2, ensure_ascii=False))
    return 0 if qa["success"] else 1


def build_parser() -> argparse.ArgumentParser:
    root = argparse.ArgumentParser(description=__doc__)
    root.add_argument("--config", help="Path to config.yaml")
    sub = root.add_subparsers(dest="command", required=True)

    p = sub.add_parser("prepare", help="Steps 0-4: retrieve, prepare, detect pocket, pause for confirmation")
    p.add_argument("--protein", required=True, help="Plant protein ID (UniProt/NCBI/TAIR/MSU/PDB/name)")
    p.add_argument("--protein-pdb", help="Local .pdb or .cif/.mmcif structure file")
    p.add_argument("--pdb-id", help="Explicit 4-char PDB ID")
    p.add_argument("--cas", help="Small-molecule CAS number")
    p.add_argument("--ligand", help="Compound name (alternative to --cas)")
    p.add_argument("--ligand-name", help="Display name override for figure caption")
    p.add_argument("--smiles", help="Direct SMILES override")
    p.add_argument("--ligand-sdf", help="Local ligand .sdf file")
    p.add_argument("--subcellular-ph", help="Preset (cytosol/stroma/vacuole/apoplast) or float pH")
    p.add_argument("--chain", help="Comma-separated chains to force (e.g. A or A,B)")
    p.add_argument("--drop-cofactors", help="Comma-separated cofactor resnames to remove (e.g. UDP,UDG)")
    p.add_argument("--box-mode", default="auto", choices=["auto", "cocrystal", "uniprot", "pocket", "explicit", "blind"])
    p.add_argument("--pocket-rank", type=int, default=1, help="Candidate pocket rank (1-3)")
    p.add_argument("--center", nargs=3, type=float, metavar=("X", "Y", "Z"))
    p.add_argument("--size", nargs=3, type=float, metavar=("SX", "SY", "SZ"))
    p.add_argument("--scoring", choices=["vina", "vinardo", "ad4"])
    p.add_argument("--exhaustiveness", type=int, help="Override Vina exhaustiveness")
    p.add_argument("--panel-label", help="Top-left triptych panel label (e.g. A, B, or empty string)")
    p.add_argument("--output-root", help="Override output root directory")
    p.add_argument("--auto-confirm", action="store_true", help="Proceed directly to execute without pausing")
    p.set_defaults(func=cmd_prepare)

    e = sub.add_parser("execute", help="Steps 5-8: run triplicate docking, PLIP, triptych, QA & report")
    e.add_argument("--run-dir", required=True)
    e.add_argument("--confirm", action="store_true")
    e.set_defaults(func=cmd_execute)

    s = sub.add_parser("status", help="Inspect stage status JSON")
    s.add_argument("--run-dir", required=True)
    s.set_defaults(func=cmd_status)

    v = sub.add_parser("validate", help="Re-run QA Gate validation on a completed run")
    v.add_argument("--run-dir", required=True)
    v.set_defaults(func=cmd_validate)
    return root


def main() -> int:
    args = build_parser().parse_args()
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
