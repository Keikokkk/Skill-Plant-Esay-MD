# CLI Command Reference (`easy-MD` V3.0)

All commands execute via the WSL `plant_docking` Python interpreter:
`PYTHON=<CONDA_ROOT>/envs/plant_docking/bin/python`
`SKILL=<wsl-skill-root>`

## 1. Preflight

```bash
$PYTHON "$SKILL/scripts/preflight.py" --config "$SKILL/config.yaml" --json
```

## 2. Prepare (Step 0 – Step 4, pauses for user confirmation)

```bash
# By protein ID + CAS number
$PYTHON "$SKILL/scripts/pipeline.py" --config "$SKILL/config.yaml" prepare \
  --protein AT4G17870 --cas 21293-29-8

# By local PDB or mmCIF + CAS number
$PYTHON "$SKILL/scripts/pipeline.py" --config "$SKILL/config.yaml" prepare \
  --protein MyPlantEnzyme --protein-pdb /mnt/d/structures/enzyme.cif --cas 117-39-5 \
  --subcellular-ph vacuole --pocket-rank 1

# Explicit PDB ID + custom scoring/panel label
$PYTHON "$SKILL/scripts/pipeline.py" --config "$SKILL/config.yaml" prepare \
  --protein PYR1 --pdb-id 3K3K --cas 21293-29-8 --panel-label A
```

## 3. Execute (Step 5 – Step 8, after explicit user approval)

```bash
$PYTHON "$SKILL/scripts/pipeline.py" execute --run-dir /mnt/d/docking_results/easy_MD/<RUN_NAME> --confirm
```

## 4. Status, Validation & Repackage

```bash
$PYTHON "$SKILL/scripts/pipeline.py" status --run-dir "<RUN_DIR>"
$PYTHON "$SKILL/scripts/pipeline.py" validate --run-dir "<RUN_DIR>"
$PYTHON "$SKILL/scripts/repackage.py" "<RUN_DIR>" --config "$SKILL/config.yaml" --panel-label B --palette blue-green-pub
```
