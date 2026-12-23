# WSL Environment & Troubleshooting Guide (`easy-MD` V3.0)

## Architecture

- **Execution engine**: Isolated WSL2 Ubuntu Conda environment `plant_docking` (Python 3.10) under
  `$HOME/miniconda3/envs/plant_docking` (or `$HOME/miniforge3/envs/plant_docking`).
- **Interactive inspection**: Windows desktop PyMOL opens `.pse` sessions directly from the shared
  ASCII output directory (`D:\docking_results\easy_MD` ↔ `/mnt/d/docking_results/easy_MD`).

## Installation Commands (Official Sources)

```bash
# 1. Create isolated Python 3.10 environment via conda-forge
conda create -n plant_docking -c conda-forge --override-channels \
  python=3.10 vina openbabel rdkit pdbfixer openmm \
  fpocket pymol-open-source gemmi openjdk=17 cairosvg lxml -y

# 2. Install specialized Python tools (including PLIP)
conda activate plant_docking
pip install \
  meeko spyrmsd dimorphite-dl biopython requests pandas numpy scipy \
  matplotlib seaborn jinja2 pyyaml pillow pytest
pip install --no-deps plip

# 3. Install P2Rank 2.5 (uses openjdk=17 from conda env, no sudo needed)
mkdir -p "$HOME/opt" && cd "$HOME/opt"
wget -O p2rank_2.5.tar.gz "https://github.com/rdk/p2rank/releases/download/2.5/p2rank_2.5.tar.gz"
tar -xzf p2rank_2.5.tar.gz
```

## Path Rules

- Always convert Windows paths (`C:\...`, `D:\...`) to `/mnt/c/...`, `/mnt/d/...` when invoking WSL.
- Always quote paths containing spaces (such as `/mnt/d/Google Antigravity/...`).
- Keep `environment.output_root` on an ASCII, space-free path (`/mnt/d/docking_results/easy_MD`).
- `.pml` files reference sibling files by relative path so Windows PyMOL opens `.pse` cleanly.

## Common Fixes

- **`plip` import error**: Ensure `openbabel` was installed from `conda-forge` in the same Python 3.10 environment (`from openbabel import openbabel`).
- **`prank` Java error**: Ensure `JAVA_HOME` or `PATH` includes `$CONDA_PREFIX/bin` (`openjdk=17`).
- **Headless PyMOL OpenGL warning**: Safe to ignore when `pymol -cq` exits 0 and writes valid `.pse`/`.png`.
