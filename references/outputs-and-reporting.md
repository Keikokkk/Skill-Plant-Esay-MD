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

- **Layout**: Pure white background (`#FFFFFF`), 3 horizontal panels (`~1.0 : 1.3 : 1.0`, default `3000 × 1150 px`, 300 DPI), optional bold sans-serif panel label (`A`) at top-left.
- **Left panel**: Opaque steel-blue (or configured palette) whole-protein cartoon + bright-green ligand sticks + pixel-exact black dashed zoom rectangle (computed via same-camera PyMOL alpha-mask projection) with two solid black callout lines connecting to the center panel.
- **Center panel**: Black dashed border frame, semi-transparent background protein cartoon (`0.78`), bright-green ligand sticks, cyan contact-residue sticks, non-overlapping black sans-serif `RES-NUM` labels, and PLIP-verified dashed interaction lines (classic yellow or color-coded by PLIP type).
- **Right panel**: RDKit 2D ligand + radial colored circular residue nodes (`RES` / `CHAIN:NUM`) + color-coded PLIP dashed lines + optional 4.0 Å VdW pale-green outer halo circles + compact bottom Interactions legend.
- **Bottom caption**: Single centered line showing both docking partners (with PDB/AF identifier) and Binding Energy (`BE: -X.XX kcal/mol`) populated programmatically from `scores.csv`.

## Four-Dimensional Evaluation Rubric

1. **Affinity & Ligand Efficiency**: Best & Mean ± SD (`< -7.0` strong, `-5.0 to -7.0` moderate, `> -5.0` weak) + `LE = -ΔG / N_heavy`.
2. **Convergence & Clustering**: 3-seed Top-1 in-place `spyrmsd` (`< 2.0 Å` high, `2.0–3.0 Å` moderate, `> 3.0 Å` divergent) + dominant cluster occupancy %.
3. **Structure & Protocol Credibility**: Resolution / pocket mean pLDDT (`< 70` red alert) / redocking in-place RMSD (`< 2.0 Å` PASS).
4. **Interaction & Plant Biological Plausibility**: PLIP 8-type inventory + UniProt functional domain mapping + actionable plant wet-lab validation recommendations.
