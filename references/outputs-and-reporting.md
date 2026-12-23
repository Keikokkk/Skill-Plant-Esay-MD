# Output Contract, Publication Triptych Spec & Reporting (`easy-MD` V3.0)

## Result Directory Tree

```text
docking_job_<ProteinID>_<CAS>_<Timestamp>/
├── .plant-dock-run
├── run_status.json
├── metadata.json
├── 00_meta/                       # config_snapshot.yaml, preflight.json, provenance.json
├── 01_input_raw/                  # original.pdb/.cif, ligand_raw.sdf, uniprot_annotations.json, cas_metadata.json
├── 02_prepared/                   # protein_clean.pdb, residue_map.json, receptor.pdbqt, ligand.sdf, ligand.pdbqt, box_config.txt, pockets/
├── 03_validation/                 # redocking_out.pdbqt, redocking_info.json
├── 04_docking_runs/               # scores.csv, rmsd_matrix.csv, clusters.json, run_42/, run_2024/, run_8888/
├── 05_analysis/                   # plip_report.xml, interaction_master.json, interaction_summary.txt, key_residues.csv
├── 06_figures/                    # docking_triptych_publication.svg/.pdf/.png, interaction_visualization.pse/.pml, 3D_overview.png, 3D_pocket_detail.png, interaction_2D.svg/.pdf/.png, energy_rmsd_summary.png, interaction_consistency.json
├── report.html
└── report.md
```

## Publication-Grade Molecular Docking Triptych (`docking_triptych_publication.svg/.pdf/.png`)

- **Layout**: Pure white background (`#FFFFFF`), 3 horizontal panels (default `3000 × 1150 px`, 300 DPI), **no top-left panel letter by default** (`panel_label: ""`; pass `--panel-label A` only if needed).
- **Rendering engine**: Photorealistic smooth PyMOL ray tracing (`cmd.ray()`, `ray_trace_mode = 0`, soft `ray_shadows = 1`, `antialias = 2`, `transparency_mode = 2`).
- **Left panel (3D Whole Protein)**: Opaque `#A98CC3` purple cartoon + warm yellow `#F2C94C` ligand sticks. Oriented upright (for transmembrane / ABC transporters, automatically places **TM domains on top and NBD/cytosolic domains on bottom**). Tight-cropped so the protein's **top and bottom edges align 0 px flush** with the center panel's black dashed border, with a pixel-exact black dashed zoom rectangle (from same-camera PyMOL alpha-mask projection) and two solid black callout lines connecting to the center panel.
- **Center panel (3D Pocket Close-Up)**: Black dashed border frame, translucent `#A98CC3` background protein cartoon at **30% opacity (`cartoon_transparency = 0.70`)**, warm yellow `#F2C94C` ligand sticks, cyan-teal `#67BBC6` (`RGB(103, 187, 198)`) contact-residue sticks, non-overlapping foreground black sans-serif `RES-NUM` labels, and PLIP-verified dashed interaction lines color-coded by type (H-bond `#1B8A96`, hydrophobic `#8C6BA8`, etc.).
- **Right panel (2D Interaction Diagram)**: Enlarged, bold RDKit 2D ligand (`680 × 540` canvas, `bondLineWidth = 4.6`, crisp dark carbons) + **borderless radial-gradient residue halos** (deepest at center fading smoothly to transparent at edges, `stroke="none"`: hydrophobic `#A98CC3`, H-bond `#67BBC6`, 4.0 Å VdW `#F2C94C`) + color-coded PLIP dashed lines + matching borderless gradient legend at bottom.
- **Bottom caption**: Single centered line showing both docking partners (with PDB/AF identifier) and Binding Energy (`BE: -X.XX kcal/mol`) populated programmatically from `scores.csv`.

## Four-Dimensional Evaluation Rubric

1. **Affinity & Ligand Efficiency**: Best & Mean ± SD (`< -7.0` strong, `-5.0 to -7.0` moderate, `> -5.0` weak) + `LE = -ΔG / N_heavy`.
2. **Convergence & Clustering**: 3-seed Top-1 in-place `spyrmsd` (`< 2.0 Å` high, `2.0–3.0 Å` moderate, `> 3.0 Å` divergent) + dominant cluster occupancy %.
3. **Structure & Protocol Credibility**: Resolution / pocket mean pLDDT (`< 70` red alert) / redocking in-place RMSD (`< 2.0 Å` PASS).
4. **Interaction & Plant Biological Plausibility**: PLIP 8-type inventory + UniProt functional domain mapping + actionable plant wet-lab validation recommendations.
