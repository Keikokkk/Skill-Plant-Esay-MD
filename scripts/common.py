#!/usr/bin/env python3
"""Shared utilities for easy-MD V3.0 (config, atomic I/O, stage state machine, paths)."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

SKILL_ROOT = Path(__file__).resolve().parents[1]
WORK_MARKER = ".plant-dock-run"

SUBCELLULAR_PH_PRESETS: dict[str, float] = {
    "cytosol": 7.4,
    "nucleus": 7.4,
    "er": 7.4,
    "stroma": 8.0,
    "chloroplast_stroma": 8.0,
    "vacuole": 5.5,
    "apoplast": 5.5,
    "thylakoid_lumen": 5.8,
}

STAGES = (
    "preflight",
    "acquisition",
    "preparation",
    "box_and_validation",
    "docking",
    "interaction",
    "visualization",
    "qa_and_packaging",
)


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def timestamp_slug() -> str:
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def safe_slug(text: str, fallback: str = "item", max_len: int = 48) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text or "").strip()).strip("._-")
    if not cleaned:
        return fallback
    return cleaned[:max_len]


def sha256_file(path: str | Path) -> str | None:
    p = Path(path)
    if not p.is_file():
        return None
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    cfg_path = Path(path).resolve() if path else (SKILL_ROOT / "config.yaml")
    if not cfg_path.is_file():
        cfg_path = SKILL_ROOT / "config.example.yaml"
    with cfg_path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh) or {}
    data["_config_path"] = str(cfg_path)
    return data


def get_cfg(cfg: dict[str, Any], dotted: str, default: Any = None) -> Any:
    cur: Any = cfg
    for part in dotted.split("."):
        if not isinstance(cur, dict) or part not in cur:
            return default
        cur = cur[part]
    return default if cur is None else cur


def resolve_ph(cfg: dict[str, Any], override: str | float | None = None) -> float:
    if override is not None:
        if isinstance(override, (int, float)):
            return float(override)
        key = str(override).strip().lower()
        if key in SUBCELLULAR_PH_PRESETS:
            return SUBCELLULAR_PH_PRESETS[key]
        return float(key)
    preset = str(get_cfg(cfg, "plant_protein.subcellular_ph_preset", "") or "").strip().lower()
    if preset in SUBCELLULAR_PH_PRESETS:
        return SUBCELLULAR_PH_PRESETS[preset]
    return float(get_cfg(cfg, "plant_protein.ph", 7.4))


def atomic_write_text(path: str | Path, text: str) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".tmp_", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp_name, target)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise
    return target


def atomic_write_json(path: str | Path, payload: Any) -> Path:
    return atomic_write_text(path, json.dumps(payload, indent=2, ensure_ascii=False) + "\n")


def new_status() -> dict[str, Any]:
    return {
        "schema_version": 3,
        "workflow": "easy-MD-plant-v3",
        "created_at": utc_now_iso(),
        "updated_at": utc_now_iso(),
        "stages": {
            stage: {
                "status": "PENDING",
                "updated_at": None,
                "artifacts": [],
                "error": None,
            }
            for stage in STAGES
        },
    }


def update_stage(
    status_path: str | Path,
    stage: str,
    state: str,
    *,
    artifacts: list[str] | None = None,
    error: str | None = None,
    details: dict[str, Any] | None = None,
) -> dict[str, Any]:
    path = Path(status_path)
    data = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else new_status()
    entry = data["stages"].setdefault(stage, {})
    entry["status"] = state
    entry["updated_at"] = utc_now_iso()
    if artifacts is not None:
        entry["artifacts"] = [str(a) for a in artifacts]
    entry["error"] = error
    if details is not None:
        entry["details"] = details
    data["updated_at"] = utc_now_iso()
    atomic_write_json(path, data)
    return data


def run_cmd(
    cmd: list[str],
    *,
    cwd: str | Path | None = None,
    timeout: int | None = None,
    log_path: str | Path | None = None,
    env: dict[str, str] | None = None,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    merged_env = dict(os.environ)
    if env:
        merged_env.update(env)
    proc = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        env=merged_env,
    )
    if log_path is not None:
        atomic_write_text(
            log_path,
            f"COMMAND: {json.dumps(cmd)}\nRETURN_CODE: {proc.returncode}\n\n"
            f"--- STDOUT ---\n{proc.stdout}\n\n--- STDERR ---\n{proc.stderr}\n",
        )
    if check and proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd[:4])}\n"
            f"STDERR: {proc.stderr[-2500:]}\nSTDOUT: {proc.stdout[-1500:]}"
        )
    return proc


def wsl_to_windows_path(path: str | Path) -> str:
    text = str(path)
    m = re.match(r"^/mnt/([a-zA-Z])/(.*)$", text)
    if m:
        drive = m.group(1).upper()
        rest = m.group(2).replace("/", "\\")
        return f"{drive}:\\{rest}"
    return text


def run_layout(run_dir: str | Path) -> dict[str, Path]:
    root = Path(run_dir).resolve()
    return {
        "root": root,
        "marker": root / WORK_MARKER,
        "status": root / "run_status.json",
        "metadata": root / "metadata.json",
        "meta": root / "00_meta",
        "raw": root / "01_input_raw",
        "prepared": root / "02_prepared",
        "pockets": root / "02_prepared" / "pockets",
        "validation": root / "03_validation",
        "docking": root / "04_docking_runs",
        "analysis": root / "05_analysis",
        "figures": root / "06_figures",
        "report_html": root / "report.html",
        "report_md": root / "report.md",
    }
