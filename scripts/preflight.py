#!/usr/bin/env python3
"""Step 0: Preflight environment, binary, Python import, and network verification."""

from __future__ import annotations

import argparse
import importlib
import json
import os
import shutil
import ssl
import subprocess
import sys
import urllib.request
from pathlib import Path
from typing import Any

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from common import get_cfg, load_config  # noqa: E402

REQUIRED_IMPORTS = {
    "rdkit": "rdkit",
    "pdbfixer": "pdbfixer",
    "openmm": "openmm",
    "gemmi": "gemmi",
    "biopython": "Bio",
    "meeko": "meeko",
    "spyrmsd": "spyrmsd",
    "dimorphite_dl": "dimorphite_dl",
    "openbabel": "openbabel.openbabel",
    "plip": "plip.structure.preparation",
    "pymol": "pymol",
    "cairosvg": "cairosvg",
    "numpy": "numpy",
    "scipy": "scipy",
    "pandas": "pandas",
    "matplotlib": "matplotlib",
    "seaborn": "seaborn",
    "jinja2": "jinja2",
    "yaml": "yaml",
    "PIL": "PIL",
    "requests": "requests",
}

NETWORK_ENDPOINTS = {
    "pdbe_mirror": "https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/3k3k",
    "rcsb_files": "https://files.rcsb.org/download/3K3K.pdb",
    "uniprot": "https://rest.uniprot.org/uniprotkb/O49686.json",
    "alphafold_db": "https://alphafold.ebi.ac.uk/api/prediction/O49686",
    "pubchem": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5280896/property/MolecularFormula/JSON",
}


def check_binary(cmd: str, version_args: list[str]) -> dict[str, Any]:
    resolved = cmd if Path(cmd).is_file() else shutil.which(cmd)
    if not resolved:
        return {"configured": cmd, "resolved": None, "ok": False, "version": None, "error": "Not found"}
    try:
        env = dict(os.environ)
        bin_dirs = os.pathsep.join([str(Path(sys.executable).parent), str(Path(resolved).parent)])
        env["PATH"] = bin_dirs + os.pathsep + env.get("PATH", "")
        proc = subprocess.run(
            [resolved, *version_args],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=20,
            env=env,
        )
        out = (proc.stdout + "\n" + proc.stderr).strip()
        first_line = next((ln.strip() for ln in out.splitlines() if ln.strip()), "")
        has_java_err = "Could not find or load main class" in out or "Exception in thread" in out
        ok = (not has_java_err) and (proc.returncode == 0 or (bool(first_line) and "fpocket" in cmd.lower()))
        return {"configured": cmd, "resolved": resolved, "ok": ok, "version": first_line[:160], "error": None}
    except Exception as exc:
        return {"configured": cmd, "resolved": resolved, "ok": False, "version": None, "error": str(exc)}


def check_imports() -> dict[str, dict[str, Any]]:
    results: dict[str, dict[str, Any]] = {}
    for label, mod_name in REQUIRED_IMPORTS.items():
        try:
            mod = importlib.import_module(mod_name)
            ver = getattr(mod, "__version__", None)
            results[label] = {"ok": True, "version": str(ver) if ver else "installed", "error": None}
        except Exception as exc:
            results[label] = {"ok": False, "version": None, "error": str(exc)}
    return results


def check_network(timeout: int = 8) -> dict[str, dict[str, Any]]:
    ctx = ssl.create_default_context()
    res: dict[str, dict[str, Any]] = {}
    for name, url in NETWORK_ENDPOINTS.items():
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "easy-MD/3.0"})
            with urllib.request.urlopen(req, context=ctx, timeout=timeout) as resp:
                res[name] = {"ok": 200 <= resp.status < 400, "status": resp.status, "error": None}
        except Exception as exc:
            res[name] = {"ok": False, "status": None, "error": str(exc)}
    return res


def run_preflight(config_path: str | Path | None = None, check_net: bool = False) -> dict[str, Any]:
    cfg = load_config(config_path)
    binaries = {
        "vina": check_binary(str(get_cfg(cfg, "environment.vina_cmd", "vina")), ["--version"]),
        "obabel": check_binary(str(get_cfg(cfg, "environment.obabel_cmd", "obabel")), ["-V"]),
        "fpocket": check_binary(str(get_cfg(cfg, "environment.fpocket_cmd", "fpocket")), ["-h"]),
        "p2rank": check_binary(str(get_cfg(cfg, "environment.p2rank_cmd", "prank")), ["-v"]),
        "pymol": check_binary(str(get_cfg(cfg, "environment.pymol_headless_cmd", "pymol")), ["-cq", "-d", "quit"]),
    }
    imports = check_imports()
    output_root = Path(str(get_cfg(cfg, "environment.output_root", "/mnt/d/docking_results/easy_MD")))
    output_writable = True
    output_err = None
    try:
        output_root.mkdir(parents=True, exist_ok=True)
    except Exception as exc:
        output_writable = False
        output_err = str(exc)

    core_bin_ok = binaries["vina"]["ok"] and binaries["obabel"]["ok"]
    core_imp_ok = all(
        imports[k]["ok"]
        for k in ("rdkit", "pdbfixer", "openmm", "gemmi", "meeko", "spyrmsd", "openbabel", "plip", "pymol", "cairosvg")
    )
    pocket_ok = binaries["p2rank"]["ok"] or binaries["fpocket"]["ok"]
    network = check_network() if check_net else {}
    ok = core_bin_ok and core_imp_ok and pocket_ok and output_writable

    return {
        "ok": ok,
        "python": sys.executable,
        "python_version": sys.version.split()[0],
        "config_path": cfg.get("_config_path"),
        "output_root": {"path": str(output_root), "writable": output_writable, "error": output_err},
        "binaries": binaries,
        "imports": imports,
        "capabilities": {
            "core_docking": core_bin_ok,
            "pocket_p2rank": binaries["p2rank"]["ok"],
            "pocket_fpocket": binaries["fpocket"]["ok"],
            "plip_analysis": imports["plip"]["ok"] and imports["openbabel"]["ok"],
            "headless_pymol": imports["pymol"]["ok"] and binaries["pymol"]["ok"],
            "triptych_2d_svg": imports["cairosvg"]["ok"] and imports["PIL"]["ok"],
            "dimorphite_ph": imports["dimorphite_dl"]["ok"],
        },
        "network": network,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", help="Path to config.yaml")
    parser.add_argument("--check-network", action="store_true", help="Also verify API reachability")
    parser.add_argument("--json", action="store_true", help="Print JSON output")
    args = parser.parse_args()
    report = run_preflight(args.config, check_net=args.check_network)
    if args.json:
        print(json.dumps(report, indent=2, ensure_ascii=False))
    else:
        print(f"easy-MD V3.0 Preflight — Python {report['python_version']} ({report['python']})")
        for name, info in report["binaries"].items():
            print(f"  [BIN] {name:10s}: {'OK' if info['ok'] else 'MISSING'}  ({info['version'] or info['error']})")
        missing_imp = [k for k, v in report["imports"].items() if not v["ok"]]
        print(f"  [IMP] Required Python modules: {len(report['imports']) - len(missing_imp)}/{len(report['imports'])} OK")
        if missing_imp:
            print(f"        Missing: {', '.join(missing_imp)}")
        print(f"  [OUT] Output root: {report['output_root']['path']} ({'OK' if report['output_root']['writable'] else 'ERROR'})")
        print(f"OVERALL: {'PASS' if report['ok'] else 'FAIL'}")
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
