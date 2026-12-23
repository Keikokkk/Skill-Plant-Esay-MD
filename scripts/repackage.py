#!/usr/bin/env python3
"""Step 8b: Zero-recompute repackaging — restyle 3D/2D/triptych figures and reports without rerunning Vina/PLIP."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from analysis.interaction_report import generate_reports  # noqa: E402
from common import atomic_write_json, get_cfg, load_config, run_layout, update_stage  # noqa: E402
from package_results import create_result_zip, write_provenance  # noqa: E402
from visualization.figure_composite import compose_publication_triptych  # noqa: E402
from visualization.interaction_2d import render_interaction_2d  # noqa: E402
from visualization.scene import render_3d_pymol_scene, render_energy_rmsd_summary  # noqa: E402
from visualization.visualization_validate import validate_all_visualizations  # noqa: E402


def repackage_run(
    run_dir: Path,
    *,
    config_path: str | Path | None = None,
    palette: str | None = None,
    panel_label: str | None = None,
    be_display: str | None = None,
    create_zip: bool = True,
) -> dict[str, object]:
    lay = run_layout(run_dir)
    if not lay["metadata"].is_file():
        raise FileNotFoundError(f"metadata.json not found in {run_dir}")
    metadata = json.loads(lay["metadata"].read_text(encoding="utf-8"))
    cfg = load_config(config_path or metadata.get("config_path"))
    if be_display:
        cfg.setdefault("visualization", {}).setdefault("triptych", {})["be_display"] = be_display

    pose_summary = json.loads((lay["docking"] / "clusters.json").read_text(encoding="utf-8"))
    plip_master = json.loads((lay["analysis"] / "interaction_master.json").read_text(encoding="utf-8"))
    key_residues = metadata.get("interaction", {}).get("key_residues", [])

    pymol_out = render_3d_pymol_scene(
        lay["prepared"] / "complex_for_visualization.pdb",
        lay["analysis"] / "interaction_master.json",
        lay["figures"],
        cfg,
        palette_override=palette,
    )
    two_d_out = render_interaction_2d(
        lay["analysis"] / "interaction_master.json",
        lay["prepared"] / "best_pose.pdb",
        lay["prepared"] / "ligand.sdf",
        lay["figures"],
        show_vdw_halo=bool(get_cfg(cfg, "visualization.show_vdw_halo_2d", True)),
        dpi=int(get_cfg(cfg, "visualization.render_dpi", 300)),
        style=str(get_cfg(cfg, "visualization.diagram_2d_style", "gradient-halos")),
        bond_line_width=float(get_cfg(cfg, "visualization.triptych.bond_line_width_2d", 4.6)),
    )
    render_energy_rmsd_summary(
        lay["docking"] / "scores.csv",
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
        panel_label_override=panel_label,
    )
    qa = validate_all_visualizations(lay["root"], pose_summary)
    reports = generate_reports(
        lay["root"],
        metadata,
        pose_summary,
        plip_master,
        key_residues,
        caption_text=triptych_out["caption_full"],
    )
    prov = write_provenance(lay["root"], metadata, qa)
    zip_path = create_result_zip(lay["root"]) if create_zip else None

    metadata["visualization"] = {"pymol": pymol_out, "two_d": two_d_out, "triptych": triptych_out}
    metadata["qa"] = qa
    atomic_write_json(lay["metadata"], metadata)
    update_stage(lay["status"], "visualization", "SUCCESS" if qa["success"] else "FAILED", artifacts=[triptych_out["png"], pymol_out["pse"]])
    update_stage(lay["status"], "qa_and_packaging", "SUCCESS" if qa["success"] else "FAILED", artifacts=[reports["report_html"], str(prov), *([str(zip_path)] if zip_path else [])])

    return {
        "success": qa["success"],
        "triptych_png": triptych_out["png"],
        "triptych_svg": triptych_out["svg"],
        "report_html": reports["report_html"],
        "zip": str(zip_path) if zip_path else None,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", help="Completed easy-MD run directory")
    parser.add_argument("--config", help="Optional config.yaml override")
    parser.add_argument("--palette", choices=["purple-gold-pub", "blue-green-pub", "purple-green", "ice-blue-amber"])
    parser.add_argument("--panel-label", help="Override top-left panel label (e.g. A, B, or empty)")
    parser.add_argument("--be-display", choices=["best", "mean_sd"])
    parser.add_argument("--no-zip", action="store_true")
    args = parser.parse_args()
    res = repackage_run(
        Path(args.run_dir),
        config_path=args.config,
        palette=args.palette,
        panel_label=args.panel_label,
        be_display=args.be_display,
        create_zip=not args.no_zip,
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
