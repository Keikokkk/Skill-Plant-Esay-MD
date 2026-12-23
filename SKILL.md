---
name: easy-MD
description: >-
  Plant protein–small-molecule automated molecular docking workflow (V3.0). Use when the user
  provides a plant protein identifier (UniProt, NCBI XP_/NP_, TAIR/MSU locus, PDB ID) or local
  .pdb/.cif structure file together with a small-molecule CAS number (or name/SMILES/SDF) to
  perform PDB/AlphaFold/PubChem retrieval, plant-aware receptor preparation, 3D ligand generation,
  automatic binding-pocket detection (co-crystal, UniProt site, P2Rank + fpocket), triplicate
  independent AutoDock Vina docking, PLIP interaction analysis, publication-grade 3D+2D triptych
  visualization, scientific evaluation, and packaged HTML/Markdown reporting.
---

# easy-MD (V3.0 — Plant Protein–Small-Molecule Molecular Docking)

Run a reproducible, plant-specialized protein–small-molecule molecular docking pipeline inside the
isolated WSL `plant_docking` Conda environment while outputting Windows-accessible results (`.pse`,
publication triptych `.svg/.pdf/.png`, `report.html`, `report.md`, `.zip`).

Resolve `<skill-root>` relative to this `SKILL.md`. On WSL, convert Windows drive paths
(`D:\...` → `/mnt/d/...`) and always quote paths containing spaces.

## Required Inputs & Slot Check

Extract from the user's request before running:
- **Protein** (`--protein` or `--protein-pdb`): UniProt ID, NCBI `XP_`/`NP_`, plant locus ID
  (e.g. `AT4G17870`, `LOC_Os...`), 4-char PDB ID, or local `.pdb` / `.cif` file path.
- **Ligand** (`--cas` or `--ligand` / `--smiles` / `--ligand-sdf`): Small-molecule CAS number
  (preferred), compound name, SMILES, or local `.sdf` file.
- **Optional overrides**: `--subcellular-ph` (`cytosol`=7.4, `stroma`=8.0, `vacuole`=5.5,
  `apoplast`=5.5, or float), `--box-mode` (`auto`, `cocrystal`, `uniprot`, `pocket`, `explicit`,
  `blind`), `--pocket-rank` (1–3), `--center X Y Z --size SX SY SZ`, `--scoring`
  (`vina`, `vinardo`, `ad4`), `--panel-label` (e.g. `A`), `--output-root`.

Ask the user only when required inputs are missing or identity resolution is ambiguous.

## Non-Negotiable Scientific & Engineering Rules

1. **Preflight first**: Run `scripts/preflight.py` before any docking task. Only read
   [references/environment-wsl.md](./references/environment-wsl.md) if preflight reports missing
   dependencies or WSL path errors.
2. **Prepare → Confirm → Execute gate**: Always run `pipeline.py prepare` first, present the
   printed confirmation summary (resolved protein/source/resolution or pocket pLDDT, retained
   plant cofactors/metals, CAS/CID/IsomericSMILES/protonation, pocket evidence & box coordinates,
   seeds, exhaustiveness, output path, estimated runtime), and wait for explicit user approval
   before running `pipeline.py execute --run-dir <DIR> --confirm`.
3. **No silent blind docking**: Never silently fall back to whole-protein blind docking. Present
   P2Rank + fpocket candidate pockets or ask for explicit confirmation.
4. **PLIP as sole interaction classifier**: Never let PyMOL (`mode=2`) or custom distance rules
   invent hydrogen bonds or contacts. All text reports, 2D diagrams, 3D `.pse` dashes, and the
   publication triptych must derive strictly from `05_analysis/interaction_master.json`.
5. **In-place symmetry-aware RMSD**: Always compute redocking and triplicate Top-1 convergence
   RMSD with `spyrmsd` (no superposition).
6. **Mandatory QA gate & scientific honesty**: Never bypass `visualization_validate.py`, never
   overwrite an existing non-empty run directory, never fabricate affinities or residue lists when
   a tool fails, and always report Vina's scientific boundaries (rigid-receptor noncovalent score,
   not experimental Kd/Ki or MD proof).
7. **Default publication figure standard (`purple-gold-pub` + smooth PyMOL `ray`)**:
   - **Colors**: Whole 3D protein `#A98CC3` (0% transparency); 3D pocket close-up protein `#A98CC3`
     at 30% opacity (`cartoon_transparency = 0.70`, `transparency_mode = 2`); ligand `#F2C94C`
     (warm yellow); PLIP contact residue sticks `#67BBC6` (`RGB(103, 187, 198)` cyan-teal);
     PLIP dashes color-coded by interaction type (H-bond `#1B8A96`, hydrophobic `#8C6BA8`).
   - **3D Rendering & Orientation**: Explicit PyMOL `cmd.ray()` (`ray_trace_mode = 0`, soft
     `ray_shadows = 1`, `antialias = 2`). Orient upright with transmembrane (TM) domains at top and
     nucleotide-binding/cytosolic (NBD) domains at bottom for membrane/ABC transporters. Tight-crop
     the left 3D overview so the protein's top and bottom edges align 0 px flush with the center
     panel's black dashed border.
   - **Triptych & 2D Diagram**: Omit top-left panel letter by default (`panel_label: ""`); render
     the right 2D diagram with an enlarged, bold molecular structure (`bondLineWidth = 4.6`) and
     borderless radial-gradient residue halos (deepest at center fading to transparent at edges,
     no solid outline stroke).

## Execution Steps

### Step 1: Preflight Check

```powershell
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_docking/bin/python "<wsl-skill-root>/scripts/preflight.py" --config "<wsl-skill-root>/config.yaml" --json
```

### Step 2: Prepare & Pause for Confirmation

```powershell
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_docking/bin/python "<wsl-skill-root>/scripts/pipeline.py" --config "<wsl-skill-root>/config.yaml" prepare --protein "<PROTEIN_OR_ID>" --cas "<CAS_NUMBER>"
```

(Pass `--protein-pdb "<WSL_PATH>"` for a local `.pdb`/`.cif` file.)

Present the confirmation block clearly to the user and stop for approval.

### Step 3: Execute After Approval

```powershell
wsl -d Ubuntu -- <CONDA_ROOT>/envs/plant_docking/bin/python "<wsl-skill-root>/scripts/pipeline.py" execute --run-dir "<WSL_RUN_DIR>" --confirm
```

### Step 4: Inspect, Validate, or Repackage

- Check status: `pipeline.py status --run-dir "<WSL_RUN_DIR>"`
- Re-validate outputs: `pipeline.py validate --run-dir "<WSL_RUN_DIR>"`
- Restyle figures/triptych/report without rerunning Vina: `repackage.py "<WSL_RUN_DIR>" --config "<wsl-skill-root>/config.yaml"`

## Completion Report Format

After execution passes validation, report concisely in chat:
- Core metrics summary table: protein source & resolution / pocket mean pLDDT, retained cofactors/metals,
  redocking in-place RMSD (if co-crystal), triplicate Best & Mean ± SD affinity (`kcal/mol`),
  Ligand Efficiency (LE), Top-1 convergence RMSD & dominant cluster occupancy (%), Top interacting
  residues with interaction types and UniProt functional domain mapping.
- Scientific limitations reminder & plant wet-lab validation suggestions.
- Exact local paths (Windows format) to `docking_triptych_publication.png/.svg`, `report.html`,
  `interaction_visualization.pse`, and the packaged `.zip` archive.

## Progressive Reference Docs

Read only when needed:
- [WSL Environment & Troubleshooting](./references/environment-wsl.md)
- [Plant Protein Selection, Cofactors & Validation Criteria](./references/plant-selection-validation.md)
- [CLI Command Reference](./references/workflow-commands.md)
- [Output Contract, Triptych Spec & Reporting](./references/outputs-and-reporting.md)
