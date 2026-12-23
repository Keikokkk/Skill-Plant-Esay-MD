#!/usr/bin/env python3
"""Step 5a: Triplicate independent AutoDock Vina execution across distinct random seeds."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

from common import get_cfg, run_cmd


def run_triplicate_vina(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    box_info: dict[str, Any],
    docking_dir: Path,
    cfg: dict[str, Any],
) -> list[dict[str, Any]]:
    """Run independent AutoDock Vina replicates for all configured seeds."""
    docking_dir.mkdir(parents=True, exist_ok=True)
    vina_cmd = str(get_cfg(cfg, "environment.vina_cmd", "vina"))
    seeds = [int(s) for s in get_cfg(cfg, "docking.seeds", [42, 2024, 8888])]
    cpu_leave = int(get_cfg(cfg, "docking.cpu_leave_free", 1))
    cpus = max(1, (os.cpu_count() or 4) - cpu_leave)

    runs: list[dict[str, Any]] = []
    for idx, seed in enumerate(seeds, 1):
        run_subdir = docking_dir / f"run_{seed}"
        run_subdir.mkdir(parents=True, exist_ok=True)
        out_pdbqt = run_subdir / f"run_{seed}_out.pdbqt"
        log_file = run_subdir / f"run_{seed}.log"

        cmd = [
            vina_cmd,
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--center_x", str(box_info["center"][0]),
            "--center_y", str(box_info["center"][1]),
            "--center_z", str(box_info["center"][2]),
            "--size_x", str(box_info["size"][0]),
            "--size_y", str(box_info["size"][1]),
            "--size_z", str(box_info["size"][2]),
            "--exhaustiveness", str(int(box_info["exhaustiveness"])),
            "--num_modes", str(int(box_info["num_modes"])),
            "--energy_range", str(float(box_info["energy_range"])),
            "--seed", str(seed),
            "--cpu", str(cpus),
            "--out", str(out_pdbqt),
        ]
        scoring = box_info.get("scoring")
        if scoring and scoring != "vina":
            cmd.extend(["--scoring", str(scoring)])

        run_cmd(cmd, cwd=run_subdir, log_path=log_file, check=True)
        if not out_pdbqt.is_file() or out_pdbqt.stat().st_size == 0:
            raise RuntimeError(f"Vina replicate seed={seed} produced empty output: {out_pdbqt}")
        runs.append(
            {
                "run": idx,
                "seed": seed,
                "out_pdbqt": str(out_pdbqt),
                "log_file": str(log_file),
            }
        )
    return runs
