# easy-MD (V3.0) — Plant Protein–Small-Molecule Automated Molecular Docking Skill

An Antigravity / AI-agent skill for reproducible, plant-specialized protein–small-molecule molecular docking. Provide a plant protein identifier (UniProt, NCBI `XP_`/`NP_`, TAIR/MSU/RAP-DB/MaizeGDB/SolGenomics/SoyBase locus, PDB ID, or local `.pdb`/`.cif`) and a small-molecule **CAS number** (or name/SMILES/SDF) to automate retrieval, preparation, pocket detection, triplicate docking, PLIP interaction analysis, publication-grade 3D+2D triptych rendering, scientific evaluation, and packaged reporting.

## Highlights

- **Plant-Specialized Structure Cascade**: Local `.pdb`/`.cif` (AlphaFold3 / Boltz / ColabFold) → Plant-ranked RCSB PDB / PDBe EBI mirror (X-ray & Cryo-EM friendly) → Dynamic AlphaFold DB API → Clean FASTA fallback for non-model plants.
- **Plant Biochemistry Preparation**: Expanded plant cofactor & metal whitelist (`HEM`, `FAD`, `NAD/NAP/NDP`, `UDP/UDG`, `SAM/SAH`, `COA`, `AKG`, `CLA`, `FES`, `MG/ZN/FE/MN/CA/CU`), homodimer/oligomer interface retention, subcellular pH presets (`cytosol` 7.4, `stroma` 8.0, `vacuole`/`apoplast` 5.5), AlphaFold terminal IDR trimming with residue-map preservation, heterogen-safe `PDBFixer`, and PDBQT metal atom-type verification.
- **CAS Natural-Product Pipeline**: PubChem PUG-REST + `xrefs/RN` reverse CAS verification + NCI CACTUS fallback, strict `IsomericSMILES` chirality preservation, `Dimorphite-DL` pH protonation, RDKit `ETKDGv3` + `MMFF94`/`UFF`, and `Meeko` (`--rigid_macrocycles`).
- **4-Tier Pocket Detection & Confirmation Gate**: Co-crystal native ligand (with `spyrmsd` in-place redocking validation) → UniProt active/binding sites → **P2Rank 2.5 (`-c alphafold`) + fpocket** cross-check → Explicitly approved blind docking. Always pauses after `prepare` for human confirmation before running `execute`.
- **Triplicate Docking & In-Place RMSD Clustering**: 3 independent AutoDock Vina seeds, `spyrmsd` symmetry-aware **in-place** (no superposition) Top-1 convergence matrix, and multi-mode binding clustering.
- **PLIP Single Source of Truth + Publication Triptych**: All text tables, 2D vector diagrams (`RDKit` + `CairoSVG`), editable 3D PyMOL sessions (`.pse`), and the **3-panel SCI publication triptych** (`docking_triptych_publication.svg/.pdf/.png`: 3D overview with auto-projected zoom box → 3D pocket close-up → 2D interaction diagram + bottom partner & BE caption) derive strictly from `interaction_master.json`, validated by an automated QA Gate.

## Quick Setup (WSL2 Ubuntu + Conda/Mamba)

```bash
# 1. Create isolated Python 3.10 environment
conda create -n plant_docking -c conda-forge --override-channels \
  python=3.10 vina openbabel rdkit pdbfixer openmm \
  fpocket pymol-open-source gemmi openjdk=17 cairosvg lxml -y

# 2. Install specialized Python packages
conda activate plant_docking
pip install meeko spyrmsd dimorphite-dl biopython requests pandas \
  matplotlib seaborn jinja2 pyyaml pillow pytest
pip install --no-deps plip

# 3. Install P2Rank 2.5
mkdir -p "$HOME/opt" && cd "$HOME/opt"
wget -O p2rank_2.5.tar.gz "https://github.com/rdk/p2rank/releases/download/2.5/p2rank_2.5.tar.gz"
tar -xzf p2rank_2.5.tar.gz
```

Copy `config.example.yaml` to `config.yaml`, replace `<CONDA_ROOT>` and `<HOME>` with your real local WSL paths, and run preflight:

```bash
python scripts/preflight.py --config config.yaml --check-network
pytest -v tests/
```

## Usage

```bash
# 1. Prepare & inspect confirmation summary (e.g., Arabidopsis PYR1 + (+)-ABA)
python scripts/pipeline.py --config config.yaml prepare \
  --protein AT4G17870 --cas 21293-29-8 --panel-label A

# 2. Execute after reviewing parameters
python scripts/pipeline.py execute --run-dir <RUN_DIR> --confirm

# 3. Restyle figures/triptych/report without rerunning Vina
python scripts/repackage.py <RUN_DIR> --config config.yaml --panel-label B
```

## Validation Benchmark

Verified end-to-end on *Arabidopsis thaliana* **PYR1 (`AT4G17870` / `3K3K`) + (+)-Abscisic Acid (`CAS 21293-29-8`)**:
- Co-crystal redocking in-place RMSD (`spyrmsd`): `0.88 Å` (`PASS`)
- Triplicate Vina affinity: `-8.65 kcal/mol` (`mean -8.64 ± 0.01 kcal/mol`, `LE = 0.455`)
- Triplicate Top-1 in-place convergence RMSD: `0.093 Å`
- QA Gate (`PSE` + 2D/3D consistency + publication triptych): `PASS`
