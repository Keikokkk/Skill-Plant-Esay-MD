#!/usr/bin/env python3
"""PyMOL 3D scene builder, headless ray-traced renderer (overview + alpha mask + pocket detail), and stats plot."""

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
    "purple-gold-pub": {
        "protein": "A98CC3",         # Soft royal-lilac purple (#A98CC3) whole protein & 30%-opacity pocket
        "protein_pocket": "A98CC3",  # Same #A98CC3 rendered at 0.70 transparency (30% opacity) in pocket detail
        "ligand": "F2C94C",          # Warm golden yellow ligand carbons
        "contacts": "67BBC6",        # Cyan-teal RGB(103,187,198) contact sticks
        "cofactor": "E69F45",        # Warm amber cofactors/metals
        "dash_yellow": "8C6BA8",     # Harmonized deeper purple fallback dash
    },
    "blue-green-pub": {
        "protein": "4678B2",         # steel-blue
        "protein_pocket": "4678B2",
        "ligand": "52C41A",          # bright lime-green carbons
        "contacts": "2EC4D6",        # cyan/turquoise contact sticks
        "cofactor": "F2994A",        # warm amber cofactors/metals
        "dash_yellow": "E6B800",     # crisp golden-yellow dashes
    },
    "purple-green": {
        "protein": "9682C4",
        "protein_pocket": "9682C4",
        "ligand": "5DC99F",
        "contacts": "2D7D59",
        "cofactor": "F2994A",
        "dash_yellow": "E6B800",
    },
    "ice-blue-amber": {
        "protein": "75A3D1",
        "protein_pocket": "75A3D1",
        "ligand": "E69F00",
        "contacts": "2B6CB0",
        "cofactor": "9B59B6",
        "dash_yellow": "E6B800",
    },
}

PLIP_DASH_COLORS: dict[str, str] = {
    "hydrogen_bond": "1B8A96",
    "hydrophobic": "8C6BA8",
    "salt_bridge": "D97A2B",
    "pi_stacking": "B34D94",
    "pi_cation": "C9821E",
    "halogen_bond": "2A7FA8",
    "water_bridge": "4E7AC7",
    "metal_coordination": "6352B8",
}

PYMOL_RENDER_SCRIPT = r'''
import json
import math
import re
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

# Photorealistic smooth PyMOL Ray-Tracing settings (defaults: ray_trace_mode=0, soft shadows, uni-layer transparency)
ray_mode = int(cfg.get("ray_trace_mode", 0))
ray_shadows = int(cfg.get("ray_shadows", 1))
cmd.set("ray_trace_mode", ray_mode)
cmd.set("ray_shadows", ray_shadows)
cmd.set("ray_trace_fog", 0)
cmd.set("depth_cue", 0)
cmd.set("antialias", 2)
cmd.set("ambient", 0.48)
cmd.set("direct", 0.55)
cmd.set("reflect", 0.35)
cmd.set("specular", 0.30)
cmd.set("spec_reflect", 0.25)
cmd.set("shininess", 25.0)
cmd.set("light_count", 2)
cmd.set("transparency_mode", 2)
cmd.set("ray_transparency_oblique", 0.35)
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_smooth_loops", 1)
cmd.set("cartoon_sampling", 10)
cmd.set("stick_radius", 0.20)
cmd.set("stick_quality", 16)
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
cmd.set("dash_radius", 0.075)
cmd.set("dash_round_ends", 1)

def set_hex_color(name, hex_code):
    h = hex_code.lstrip("#")
    cmd.set_color(name, [int(h[0:2], 16) / 255.0, int(h[2:4], 16) / 255.0, int(h[4:6], 16) / 255.0])

pal = cfg["palette_colors"]
set_hex_color("pub_protein", pal["protein"])
set_hex_color("pub_protein_pocket", pal.get("protein_pocket", pal["protein"]))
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

cof_sel = f"_src and hetatm and not ({lig_sel})"
has_cofactor = cmd.count_atoms(cof_sel) > 0
if has_cofactor:
    cmd.create("Cofactor_Metal", cof_sel)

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

# Exact PLIP Interactions via coordinate pseudoatoms -> cmd.distance
dash_style = cfg.get("dash_style", "by_type")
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
    itype = row.get("interaction_type", "")
    if dash_style == "by_type" and itype in cfg["plip_dash_colors"]:
        cmd.color(f"plip_{itype}", d_nm)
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

lig_coords = np.array(cmd.get_coords("Ligand") if cmd.count_atoms("Ligand") else [[0, 0, 0]])
lig_center = lig_coords.mean(axis=0)

# Upright orientation: align longest axis vertically; for TM/ABC transporters place TM on TOP and NBD on BOTTOM
cmd.orient("Protein")
if cfg.get("upright_orientation", True):
    cmd.turn("z", -90)
    KD = {
        "ILE": 4.5, "VAL": 4.2, "LEU": 3.8, "PHE": 2.8, "CYS": 2.5, "MET": 1.9, "ALA": 1.8,
        "GLY": -0.4, "THR": -0.7, "SER": -0.8, "TRP": -0.9, "TYR": -1.3, "PRO": -1.6,
        "HIS": -3.2, "GLU": -3.5, "GLN": -3.5, "ASP": -3.5, "ASN": -3.5, "LYS": -3.9, "ARG": -4.5,
    }
    ca_atoms = cmd.get_model("Protein and name CA").atom
    if len(ca_atoms) >= 80:
        vals = [KD.get(a.resn.upper(), 0.0) for a in ca_atoms]
        win = 19
        half = win // 2
        tm_pts, nbd_pts = [], []
        # Also detect Walker A motif (G..G.GK[ST]) for ABC transporter NBD anchoring
        aa3_to_1 = {
            "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I",
            "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
        }
        seq1 = "".join(aa3_to_1.get(a.resn.upper(), "X") for a in ca_atoms)
        walker_centers = [m.start() for m in re.finditer(r"G..G.GK[ST]", seq1)]
        for idx_a, atom in enumerate(ca_atoms):
            lo, hi = max(0, idx_a - half), min(len(vals), idx_a + half + 1)
            mean_kd = sum(vals[lo:hi]) / max(1, hi - lo)
            if mean_kd >= 1.5:
                tm_pts.append(atom.coord)
            elif walker_centers and any(abs(idx_a - wc) <= 130 for wc in walker_centers):
                nbd_pts.append(atom.coord)
        if not nbd_pts and len(tm_pts) >= 40:
            # Generic membrane protein: non-TM soluble domain vs TM domain
            tm_set = set(tuple(p) for p in tm_pts)
            nbd_pts = [a.coord for a in ca_atoms if tuple(a.coord) not in tm_set]
        if len(tm_pts) >= 40 and len(nbd_pts) >= 40:
            v0 = cmd.get_view()
            M0 = np.array([[v0[0], v0[1], v0[2]], [v0[3], v0[4], v0[5]], [v0[6], v0[7], v0[8]]], dtype=float)
            R_cam = M0.T
            delta_cam = R_cam @ (np.mean(tm_pts, axis=0) - np.mean(nbd_pts, axis=0))
            if delta_cam[1] < 0:
                cmd.turn("z", 180)

# --- 1. Render 3D Overview (opaque #A98CC3 protein + yellow ligand, explicit ray rendering) ---
cmd.color("pub_protein", "Protein")
cmd.set("cartoon_transparency", 0.0, "Protein")
if contact_keys:
    cmd.hide("sticks", "Contact_Residues")
if dist_objs:
    cmd.disable("Interactions")
cmd.zoom("Protein", buffer=1.5, complete=1)
overview_view = cmd.get_view()
cmd.set("ray_opaque_background", 1)
ov_w, ov_h = 1280, 1440
cmd.ray(ov_w, ov_h)
cmd.png(cfg["overview_png"], width=ov_w, height=ov_h, dpi=300, ray=0)

# --- 2. Render SAME-CAMERA alpha mask of pocket for exact zoom-box alignment ---
cmd.disable("Protein")
if has_cofactor:
    cmd.disable("Cofactor_Metal")
if contact_keys:
    cmd.enable("Contact_Residues")
    cmd.show("sticks", "Contact_Residues")
cmd.set_view(overview_view)
cmd.set("ray_opaque_background", 0)
cmd.png(cfg["mask_png"], width=ov_w, height=ov_h, dpi=300, ray=0)

# --- 3. Render 3D Pocket Detail (30%-opacity #A98CC3 cartoon + yellow ligand + cyan-teal contacts + ray rendering) ---
cmd.enable("Protein")
cmd.color("pub_protein_pocket", "Protein")
if has_cofactor:
    cmd.enable("Cofactor_Metal")
if dist_objs:
    cmd.enable("Interactions")
if contact_keys:
    cmd.show("sticks", "Contact_Residues and not (name C+O+N and not resn PRO)")

cmd.set("cartoon_transparency", float(cfg.get("pocket_transparency", 0.70)), "Protein")
cmd.set("ray_opaque_background", 1)
zoom_sel = "Ligand or Contact_Residues" if contact_keys else "Ligand"
cmd.orient(zoom_sel)
cmd.zoom(zoom_sel, buffer=5.0)

# Screen-space 2D repulsion for non-overlapping foreground 3D residue labels (PyMOL get_view matrix transpose!)
view = cmd.get_view()
M_pk = np.array([[view[0], view[1], view[2]], [view[3], view[4], view[5]], [view[6], view[7], view[8]]], dtype=float)
R = M_pk.T
lig_cam = R @ lig_center
lig_cam_pts = (R @ lig_coords.T).T
lig_rad = float(np.max(np.linalg.norm(lig_cam_pts[:, :2] - lig_cam[:2], axis=1))) if len(lig_cam_pts) else 3.5
keepout_r = max(5.6, min(8.2, lig_rad + 1.8))

label_items = []
for idx_k, (ch, rn) in enumerate(contact_keys):
    sel = f"Contact_Residues and chain {ch} and resi {rn} and not elem H"
    model = cmd.get_model(sel)
    if not model.atom:
        continue
    best_atom = max(model.atom, key=lambda a: math.dist(a.coord, lig_center.tolist()))
    cam_pt = R @ np.array(best_atom.coord, dtype=float)
    d2 = cam_pt[:2] - lig_cam[:2]
    n2 = float(np.linalg.norm(d2))
    if n2 > 0.6:
        ux, uy = d2 / n2
    else:
        ang = 2.0 * math.pi * (idx_k / max(1, len(contact_keys))) + 0.4
        ux, uy = math.cos(ang), math.sin(ang)
    start_pos = lig_cam[:2] + np.array([ux, uy]) * max(keepout_r, n2 + 2.6)
    label_items.append({
        "sel": f"Contact_Residues and chain {ch} and resi {rn} and name {best_atom.name}",
        "text": f"{best_atom.resn.upper()}-{rn}",
        "base": cam_pt[:2].copy(),
        "pos": start_pos,
    })

for _ in range(180):
    for i in range(len(label_items)):
        for j in range(i + 1, len(label_items)):
            dx = label_items[j]["pos"][0] - label_items[i]["pos"][0]
            dy = label_items[j]["pos"][1] - label_items[i]["pos"][1]
            ox = 7.4 - abs(dx)
            oy = 2.8 - abs(dy)
            if ox > 0 and oy > 0:
                if oy <= ox:
                    push = (oy * 0.55) * (1.0 if dy >= 0 else -1.0)
                    label_items[i]["pos"][1] -= push
                    label_items[j]["pos"][1] += push
                else:
                    push = (ox * 0.55) * (1.0 if dx >= 0 else -1.0)
                    label_items[i]["pos"][0] -= push
                    label_items[j]["pos"][0] += push
    for it in label_items:
        v = it["pos"] - lig_cam[:2]
        vn = float(np.linalg.norm(v))
        if vn < keepout_r:
            it["pos"] = lig_cam[:2] + (v / max(vn, 1e-3)) * keepout_r

for it in label_items:
    cmd.label(it["sel"], f'"{it["text"]}"')
    delta = it["pos"] - it["base"]
    cmd.set("label_position", [float(delta[0]), float(delta[1]), 8.0], it["sel"])

pk_w, pk_h = 1340, 1200
cmd.ray(pk_w, pk_h)
cmd.png(cfg["pocket_png"], width=pk_w, height=pk_h, dpi=300, ray=0)

# --- 4. Save clean editable PSE ---
cmd.save(cfg["pse_path"])

result = {
    "success": True,
    "objects": cmd.get_names("objects"),
    "has_cofactor": has_cofactor,
    "contact_residue_count": len(contact_keys),
    "segment_count": seg_count,
    "ray_traced": True,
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
    """Run headless ray-traced PyMOL to produce .pse, .pml, 3D_overview.png, _overview_pocket_mask.png, 3D_pocket_detail.png."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    palette_name = palette_override or str(get_cfg(cfg, "visualization.palette", "purple-gold-pub"))
    if palette_name not in PALETTES:
        palette_name = "purple-gold-pub"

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
            "dash_style": str(get_cfg(cfg, "visualization.triptych.dash_style", "by_type")),
            "pocket_transparency": float(get_cfg(cfg, "visualization.triptych.pocket_cartoon_transparency", 0.70)),
            "ray_trace_mode": int(get_cfg(cfg, "visualization.triptych.ray_trace_mode", 0)),
            "ray_shadows": int(get_cfg(cfg, "visualization.triptych.ray_shadows", 1)),
            "upright_orientation": bool(get_cfg(cfg, "visualization.triptych.upright_orientation", True)),
        },
    )
    runner_py.write_text(PYMOL_RENDER_SCRIPT, encoding="utf-8")
    timeout = max(240, int(get_cfg(cfg, "visualization.pymol_timeout", 240)))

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

    labels = list(by_seed.keys())
    data = [by_seed[k] for k in labels]
    bp = ax1.boxplot(data, tick_labels=labels, patch_artist=True, widths=0.45)
    for patch in bp["boxes"]:
        patch.set_facecolor("#EFE8F6")
        patch.set_edgecolor("#A98CC3")
        patch.set_linewidth(1.5)
    for med in bp["medians"]:
        med.set_color("#E2B02B")
        med.set_linewidth(2.2)
    for idx, vals in enumerate(data, 1):
        xs = np.random.default_rng(idx).normal(idx, 0.05, size=len(vals))
        ax1.scatter(xs, vals, color="#67BBC6", edgecolor="#563C70", linewidth=0.6, s=36, alpha=0.92, zorder=3)
    ax1.set_ylabel("Vina Binding Energy (kcal/mol)", fontsize=10.5, fontweight="bold")
    ax1.set_title("Triplicate Docking Affinity Distribution", fontsize=11.5, fontweight="bold")
    ax1.grid(axis="y", linestyle="--", alpha=0.4)

    mat = np.array(
        [[v if v is not None else np.nan for v in row] for row in pose_summary["rmsd_matrix"]],
        dtype=float,
    )
    vmax = max(3.0, float(np.nanmax(mat)) if mat.size else 3.0)
    im = ax2.imshow(mat, cmap="Purples_r", vmin=0.0, vmax=vmax)
    rlabs = pose_summary["rmsd_labels"]
    ax2.set_xticks(range(len(rlabs)))
    ax2.set_yticks(range(len(rlabs)))
    ax2.set_xticklabels(rlabs, fontsize=9.5)
    ax2.set_yticklabels(rlabs, fontsize=9.5)
    for i in range(len(rlabs)):
        for j in range(len(rlabs)):
            val = mat[i, j]
            txt = f"{val:.2f} Å" if not np.isnan(val) else "N/A"
            txt_color = "white" if (not np.isnan(val) and val < vmax * 0.55) else "#1E1030"
            ax2.text(j, i, txt, ha="center", va="center", color=txt_color, fontsize=9.5, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("In-place Heavy-Atom RMSD (Å)", fontsize=9.5)
    ax2.set_title("Top-1 Pose Convergence Matrix (spyrmsd)", fontsize=11.5, fontweight="bold")

    plt.tight_layout()
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(output_png), dpi=300, facecolor="white")
    plt.close(fig)
    return output_png
