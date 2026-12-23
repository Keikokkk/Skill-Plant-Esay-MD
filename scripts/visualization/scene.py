#!/usr/bin/env python3
"""PyMOL 3D scene builder, headless renderer (overview + alpha mask + pocket detail), and stats plot."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import atomic_write_json, atomic_write_text, get_cfg

PALETTES: dict[str, dict[str, str]] = {
    "blue-green-pub": {
        "protein": "4678B2",       # steel-blue matching reference publication figure
        "ligand": "52C41A",        # bright lime-green carbons
        "contacts": "2EC4D6",      # cyan/turquoise contact sticks
        "cofactor": "F2994A",      # warm amber cofactors/metals
        "dash_yellow": "E6B800",   # crisp golden-yellow dashes
    },
    "purple-green": {
        "protein": "9682C4",
        "ligand": "5DC99F",
        "contacts": "2D7D59",
        "cofactor": "F2994A",
        "dash_yellow": "E6B800",
    },
    "ice-blue-amber": {
        "protein": "75A3D1",
        "ligand": "E69F00",
        "contacts": "2B6CB0",
        "cofactor": "9B59B6",
        "dash_yellow": "E6B800",
    },
}

PLIP_DASH_COLORS: dict[str, str] = {
    "hydrogen_bond": "2E9E44",
    "hydrophobic": "94A3B8",
    "salt_bridge": "E67E22",
    "pi_stacking": "9B59B6",
    "pi_cation": "D97706",
    "halogen_bond": "0EA5E9",
    "water_bridge": "3B82F6",
    "metal_coordination": "7C3AED",
}

PYMOL_RENDER_SCRIPT = r'''
import json
import math
import sys
from pathlib import Path
import numpy as np
import pymol
from pymol import cmd

cfg_path = Path(sys.argv[1])
cfg = json.loads(cfg_path.read_text(encoding="utf-8"))

pymol.finish_launching(["pymol", "-cq"])
cmd.reinitialize()
cmd.bg_color("white")
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_trace_gain", 0.08)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("stick_radius", 0.18)
cmd.set("orthoscopic", 1)
cmd.set("label_font_id", 7)
cmd.set("label_size", 15)
cmd.set("label_color", "black")
cmd.set("label_outline_color", "white")
cmd.set("label_connector", 1)
cmd.set("label_connector_color", "gray50")
cmd.set("label_connector_width", 1.2)
cmd.set("dash_gap", 0.28)
cmd.set("dash_length", 0.25)
cmd.set("dash_radius", 0.065)
cmd.set("dash_round_ends", 1)

def set_hex_color(name, hex_code):
    h = hex_code.lstrip("#")
    cmd.set_color(name, [int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0])

pal = cfg["palette_colors"]
set_hex_color("pub_protein", pal["protein"])
set_hex_color("pub_ligand", pal["ligand"])
set_hex_color("pub_contacts", pal["contacts"])
set_hex_color("pub_cofactor", pal["cofactor"])
set_hex_color("pub_yellow", pal["dash_yellow"])
for k, hx in cfg["plip_dash_colors"].items():
    set_hex_color(f"plip_{k}", hx)

master = json.loads(Path(cfg["master_json"]).read_text(encoding="utf-8"))
site = master["ligand_site"]
lig_sel = f"(chain {site['chain']} and resn {site['resname']} and resi {site['residue_number']})"

cmd.load(cfg["complex_pdb"], "_src")
cmd.create("Ligand", f"_src and {lig_sel}")
cmd.create("Protein", f"_src and polymer.protein")

# Optional Cofactor_Metal object
cof_sel = f"_src and hetatm and not ({lig_sel})"
has_cofactor = cmd.count_atoms(cof_sel) > 0
if has_cofactor:
    cmd.create("Cofactor_Metal", cof_sel)

# Build Contact_Residues from PLIP master
contact_keys = sorted({
    (r["protein_chain"], str(r["protein_residue_number"]))
    for r in master.get("interactions", [])
    if r.get("protein_residue_number")
})
if contact_keys:
    sel_parts = [f"(chain {ch} and resi {rn})" for ch, rn in contact_keys]
    cmd.create("Contact_Residues", f"Protein and ({' or '.join(sel_parts)})")
else:
    cmd.create("Contact_Residues", "none")

cmd.delete("_src")

# Styling: Protein, Ligand, Contact_Residues, Cofactor_Metal
cmd.hide("everything", "all")
cmd.show("cartoon", "Protein")
cmd.color("pub_protein", "Protein")

cmd.show("sticks", "Ligand")
cmd.color("pub_ligand", "Ligand and elem C")
cmd.util.cnc("Ligand")

if has_cofactor:
    cmd.show("sticks", "Cofactor_Metal and not (elem MG+ZN+FE+MN+CA+CU)")
    cmd.show("spheres", "Cofactor_Metal and (elem MG+ZN+FE+MN+CA+CU)")
    cmd.set("sphere_scale", 0.45, "Cofactor_Metal")
    cmd.color("pub_cofactor", "Cofactor_Metal and elem C")
    cmd.util.cnc("Cofactor_Metal")

if contact_keys:
    cmd.show("sticks", "Contact_Residues and not (name C+O+N and not resn PRO)")
    cmd.color("pub_contacts", "Contact_Residues and elem C")
    cmd.util.cnc("Contact_Residues")

# Create exact PLIP Interactions object via coordinate pseudoatoms -> cmd.distance
dash_style = cfg.get("dash_style", "yellow")
seg_count = 0
dist_objs = []
for idx, row in enumerate(master.get("interactions", []), 1):
    pc = row.get("protein_coordinate")
    lc = row.get("ligand_coordinate")
    if not pc or not lc:
        continue
    p_nm = f"_p{idx}"
    l_nm = f"_l{idx}"
    cmd.pseudoatom(p_nm, pos=pc)
    cmd.pseudoatom(l_nm, pos=lc)
    d_nm = f"_d{idx}"
    cmd.distance(d_nm, p_nm, l_nm)
    cmd.hide("labels", d_nm)
    if dash_style == "by_type":
        cmd.color(f"plip_{row['interaction_type']}", d_nm)
    else:
        cmd.color("pub_yellow", d_nm)
    dist_objs.append(d_nm)
    cmd.delete(p_nm)
    cmd.delete(l_nm)
    seg_count += 1

if dist_objs:
    cmd.group("Interactions", " ".join(dist_objs))
else:
    cmd.pseudoatom("Interactions", pos=[0, 0, 0])
    cmd.hide("everything", "Interactions")

# Compute nice orientation facing the binding pocket from the exterior
prot_coords = np.array(cmd.get_coords("Protein") if cmd.count_atoms("Protein") else [[0, 0, 0]])
lig_coords = np.array(cmd.get_coords("Ligand") if cmd.count_atoms("Ligand") else [[0, 0, 0]])
prot_center = prot_coords.mean(axis=0)
lig_center = lig_coords.mean(axis=0)

cmd.orient("Protein")

# --- 1. Render 3D Overview (whole protein opaque + ligand sticks, hide contact sticks/dashes for clean global look) ---
cmd.set("cartoon_transparency", 0.0, "Protein")
if contact_keys:
    cmd.hide("sticks", "Contact_Residues")
if dist_objs:
    cmd.disable("Interactions")
cmd.zoom("Protein", buffer=3.0)
overview_view = cmd.get_view()
cmd.set("ray_opaque_background", 1)
cmd.png(cfg["overview_png"], width=1200, height=1050, dpi=300, ray=1)

# --- 2. Render SAME-CAMERA alpha mask of pocket (Ligand + Contact_Residues) for exact zoom-box coordinates ---
cmd.disable("Protein")
if has_cofactor:
    cmd.disable("Cofactor_Metal")
if contact_keys:
    cmd.enable("Contact_Residues")
    cmd.show("sticks", "Contact_Residues")
cmd.set_view(overview_view)
cmd.set("ray_opaque_background", 0)
cmd.png(cfg["mask_png"], width=1200, height=1050, dpi=300, ray=0)

# --- 3. Render 3D Pocket Detail (semi-transparent cartoon + cyan contact sticks + PLIP dashes + non-overlapping RES-NUM labels) ---
cmd.enable("Protein")
if has_cofactor:
    cmd.enable("Cofactor_Metal")
if dist_objs:
    cmd.enable("Interactions")
if contact_keys:
    cmd.show("sticks", "Contact_Residues and not (name C+O+N and not resn PRO)")

cmd.set("cartoon_transparency", float(cfg.get("pocket_transparency", 0.78)), "Protein")
cmd.set("ray_opaque_background", 1)
zoom_sel = "Ligand or Contact_Residues" if contact_keys else "Ligand"
cmd.orient(zoom_sel)
cmd.zoom(zoom_sel, buffer=4.0)

# Screen-space 2D repulsion for non-overlapping 3D residue labels (using exact PyMOL camera view rotation)
view = cmd.get_view()
# PyMOL view[0..8] is 3x3 rotation matrix from world -> camera space
R = np.array([[view[0], view[1], view[2]], [view[3], view[4], view[5]], [view[6], view[7], view[8]]], dtype=float)
lig_cam = R @ lig_center

label_items = []
for ch, rn in contact_keys:
    sel = f"Contact_Residues and chain {ch} and resi {rn} and not elem H"
    model = cmd.get_model(sel)
    if not model.atom:
        continue
    best_atom = max(model.atom, key=lambda a: math.dist(a.coord, lig_center.tolist()))
    cam_pt = R @ np.array(best_atom.coord, dtype=float)
    d2 = cam_pt[:2] - lig_cam[:2]
    n2 = float(np.linalg.norm(d2))
    ux, uy = (d2 / n2) if n2 > 1e-3 else (1.0, 0.0)
    # Initial radial push outward in camera XY plane
    label_items.append({
        "sel": f"Contact_Residues and chain {ch} and resi {rn} and name {best_atom.name}",
        "text": f"{best_atom.resn.upper()}-{rn}",
        "base": cam_pt[:2].copy(),
        "pos": cam_pt[:2] + np.array([ux, uy]) * 2.2,
    })

# Repel overlapping labels in camera XY plane (box width ~4.2 A, height ~1.7 A)
for _ in range(90):
    for i in range(len(label_items)):
        for j in range(i + 1, len(label_items)):
            dx = label_items[j]["pos"][0] - label_items[i]["pos"][0]
            dy = label_items[j]["pos"][1] - label_items[i]["pos"][1]
            ox = 4.4 - abs(dx)
            oy = 1.9 - abs(dy)
            if ox > 0 and oy > 0:
                if oy <= ox:
                    push = (oy * 0.55) * (1.0 if dy >= 0 else -1.0)
                    label_items[i]["pos"][1] -= push
                    label_items[j]["pos"][1] += push
                else:
                    push = (ox * 0.55) * (1.0 if dx >= 0 else -1.0)
                    label_items[i]["pos"][0] -= push
                    label_items[j]["pos"][0] += push
    # Keep labels outside ligand core radius (>= 3.2 A from ligand centroid)
    for it in label_items:
        v = it["pos"] - lig_cam[:2]
        vn = float(np.linalg.norm(v))
        if vn < 3.4:
            it["pos"] = lig_cam[:2] + (v / max(vn, 1e-3)) * 3.4

for it in label_items:
    cmd.label(it["sel"], f'"{it["text"]}"')
    delta = it["pos"] - it["base"]
    # label_position is already in camera coordinates (X=right, Y=up, Z=toward viewer)
    cmd.set("label_position", [float(delta[0]), float(delta[1]), 1.8], it["sel"])

# Render aspect-matched to triptych center frame (1080/935 ~= 1.155 -> 1386 x 1200)
cmd.png(cfg["pocket_png"], width=1386, height=1200, dpi=300, ray=1)

# --- 4. Save clean editable PSE (reset transparency=0.35 or keep pocket view for interactive use) ---
cmd.save(cfg["pse_path"])

result = {
    "success": True,
    "objects": cmd.get_names("objects"),
    "has_cofactor": has_cofactor,
    "contact_residue_count": len(contact_keys),
    "segment_count": seg_count,
}
Path(cfg["result_json"]).write_text(json.dumps(result, indent=2), encoding="utf-8")
cmd.quit()
'''


def write_relative_pml(pml_path: Path, pse_name: str) -> Path:
    text = (
        "# easy-MD V3.0 — Portable PyMOL Session Loader (relative path)\n"
        f"load {pse_name}\n"
        "bg_color white\n"
    )
    return atomic_write_text(pml_path, text)


def render_3d_pymol_scene(
    complex_pdb: Path,
    master_json: Path,
    figures_dir: Path,
    cfg: dict[str, Any],
    *,
    palette_override: str | None = None,
) -> dict[str, Any]:
    """Run headless PyMOL to produce .pse, .pml, 3D_overview.png, _overview_pocket_mask.png, 3D_pocket_detail.png."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    palette_name = palette_override or str(get_cfg(cfg, "visualization.palette", "blue-green-pub"))
    if palette_name not in PALETTES:
        palette_name = "blue-green-pub"

    pse_path = figures_dir / "interaction_visualization.pse"
    pml_path = figures_dir / "interaction_visualization.pml"
    overview_png = figures_dir / "3D_overview.png"
    mask_png = figures_dir / "_overview_pocket_mask.png"
    pocket_png = figures_dir / "3D_pocket_detail.png"
    result_json = figures_dir / "_pymol_render_result.json"
    runner_py = figures_dir / "_pymol_render_runner.py"
    runner_cfg = figures_dir / "_pymol_render_cfg.json"

    atomic_write_json(
        runner_cfg,
        {
            "complex_pdb": str(complex_pdb.resolve()),
            "master_json": str(master_json.resolve()),
            "pse_path": str(pse_path.resolve()),
            "overview_png": str(overview_png.resolve()),
            "mask_png": str(mask_png.resolve()),
            "pocket_png": str(pocket_png.resolve()),
            "result_json": str(result_json.resolve()),
            "palette_colors": PALETTES[palette_name],
            "plip_dash_colors": PLIP_DASH_COLORS,
            "dash_style": str(get_cfg(cfg, "visualization.triptych.dash_style", "yellow")),
            "pocket_transparency": float(get_cfg(cfg, "visualization.triptych.pocket_cartoon_transparency", 0.78)),
        },
    )
    runner_py.write_text(PYMOL_RENDER_SCRIPT, encoding="utf-8")
    timeout = int(get_cfg(cfg, "visualization.pymol_timeout", 180))

    try:
        proc = subprocess.run(
            [sys.executable, "-B", str(runner_py), str(runner_cfg)],
            cwd=str(figures_dir),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        )
        if proc.returncode != 0 or not result_json.is_file():
            raise RuntimeError(
                f"Headless PyMOL rendering failed (rc={proc.returncode}):\n{proc.stderr[-2000:]}\n{proc.stdout[-1000:]}"
            )
        details = json.loads(result_json.read_text(encoding="utf-8"))
    finally:
        runner_py.unlink(missing_ok=True)
        runner_cfg.unlink(missing_ok=True)
        result_json.unlink(missing_ok=True)

    write_relative_pml(pml_path, pse_path.name)
    return {
        "pse": str(pse_path),
        "pml": str(pml_path),
        "overview_png": str(overview_png),
        "mask_png": str(mask_png),
        "pocket_png": str(pocket_png),
        "palette": palette_name,
        **details,
    }


def render_energy_rmsd_summary(
    scores_csv: Path,
    pose_summary: dict[str, Any],
    output_png: Path,
) -> Path:
    """Plot triplicate Vina affinity distribution (left) and 3x3 in-place RMSD convergence heatmap (right)."""
    by_seed: dict[str, list[float]] = {}
    with scores_csv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            key = f"Seed {row['seed']}"
            by_seed.setdefault(key, []).append(float(row["affinity"]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), dpi=300)
    fig.patch.set_facecolor("white")

    # Left: Boxplot + individual pose dots
    labels = list(by_seed.keys())
    data = [by_seed[k] for k in labels]
    bp = ax1.boxplot(data, tick_labels=labels, patch_artist=True, widths=0.45)
    for patch in bp["boxes"]:
        patch.set_facecolor("#DBEAFE")
        patch.set_edgecolor("#2563EB")
    for idx, vals in enumerate(data, 1):
        xs = np.random.default_rng(idx).normal(idx, 0.05, size=len(vals))
        ax1.scatter(xs, vals, color="#1D4ED8", s=26, alpha=0.85, zorder=3)
    ax1.set_ylabel("Vina Binding Energy (kcal/mol)", fontsize=10.5, fontweight="bold")
    ax1.set_title("Triplicate Docking Affinity Distribution", fontsize=11.5, fontweight="bold")
    ax1.grid(axis="y", linestyle="--", alpha=0.4)

    # Right: 3x3 RMSD convergence heatmap
    mat = np.array(
        [[v if v is not None else np.nan for v in row] for row in pose_summary["rmsd_matrix"]],
        dtype=float,
    )
    vmax = max(3.0, float(np.nanmax(mat)) if mat.size else 3.0)
    im = ax2.imshow(mat, cmap="YlGnBu_r", vmin=0.0, vmax=vmax)
    rlabs = pose_summary["rmsd_labels"]
    ax2.set_xticks(range(len(rlabs)))
    ax2.set_yticks(range(len(rlabs)))
    ax2.set_xticklabels(rlabs, fontsize=9.5)
    ax2.set_yticklabels(rlabs, fontsize=9.5)
    for i in range(len(rlabs)):
        for j in range(len(rlabs)):
            val = mat[i, j]
            txt = f"{val:.2f} Å" if not np.isnan(val) else "N/A"
            txt_color = "white" if (not np.isnan(val) and val < vmax * 0.55) else "#111827"
            ax2.text(j, i, txt, ha="center", va="center", color=txt_color, fontsize=9.5, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("In-place Heavy-Atom RMSD (Å)", fontsize=9.5)
    ax2.set_title("Top-1 Pose Convergence Matrix (spyrmsd)", fontsize=11.5, fontweight="bold")

    plt.tight_layout()
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(output_png), dpi=300, facecolor="white")
    plt.close(fig)
    return output_png
