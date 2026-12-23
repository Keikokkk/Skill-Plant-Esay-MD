#!/usr/bin/env python3
"""2D publication interaction diagram (enlarged bold RDKit ligand + borderless radial-gradient residue halos + CairoSVG)."""

from __future__ import annotations

import json
import math
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Any

import cairosvg
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from common import atomic_write_json

SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)

# Harmonized Purple (#A98CC3) + Cyan-Teal (#67BBC6) + Warm Yellow (#F2C94C) borderless radial-gradient styles
TYPE_STYLE: dict[str, dict[str, str]] = {
    "hydrogen_bond":      {"label": "Hydrogen Bond",        "stroke": "#2A94A1", "fill": "#D8F1F4", "grad_center": "#67BBC6", "grad_mid": "#9AD5DD", "dash": "5,4"},
    "pi_stacking":        {"label": "Pi-Stacking",          "stroke": "#B34D94", "fill": "#F5DCEF", "grad_center": "#CE79B4", "grad_mid": "#E5B4D7", "dash": "5,4"},
    "pi_cation":          {"label": "Pi-Cation",            "stroke": "#C9821E", "fill": "#FCE8C5", "grad_center": "#E8B054", "grad_mid": "#F4D49B", "dash": "5,4"},
    "salt_bridge":        {"label": "Salt Bridge",          "stroke": "#D97A2B", "fill": "#FCE1CC", "grad_center": "#EA9E60", "grad_mid": "#F5CBA6", "dash": "5,4"},
    "hydrophobic":        {"label": "Hydrophobic / Alkyl",  "stroke": "#8C6BA8", "fill": "#EFE8F6", "grad_center": "#A98CC3", "grad_mid": "#CEBBE0", "dash": "4,4"},
    "halogen_bond":       {"label": "Halogen Bond",         "stroke": "#2A7FA8", "fill": "#D2EAF6", "grad_center": "#64ADD1", "grad_mid": "#A4D2E8", "dash": "5,4"},
    "metal_coordination": {"label": "Metal Coordination",   "stroke": "#6352B8", "fill": "#E2DDF8", "grad_center": "#9082D4", "grad_mid": "#C2B9EA", "dash": "4,3"},
    "water_bridge":       {"label": "Water Bridge",         "stroke": "#4E7AC7", "fill": "#DBE7FA", "grad_center": "#7FA4E0", "grad_mid": "#B6CCF0", "dash": "4,4"},
    "vdw":                {"label": "van der Waals (<=4A)", "stroke": "#D9AA26", "fill": "#FDF3CF", "grad_center": "#F2C94C", "grad_mid": "#F8E196", "dash": ""},
}

TYPE_PRIORITY = [
    "metal_coordination",
    "salt_bridge",
    "hydrogen_bond",
    "pi_stacking",
    "pi_cation",
    "halogen_bond",
    "water_bridge",
    "hydrophobic",
]


def _el(parent: ET.Element, tag: str, text: str | None = None, **attrs: Any) -> ET.Element:
    elem = ET.SubElement(
        parent,
        f"{{{SVG_NS}}}{tag}",
        {k.replace("_", "-"): str(v) for k, v in attrs.items()},
    )
    if text is not None:
        elem.text = text
    return elem


def _load_pose_mol_with_bond_orders(best_pose_pdb: Path, ligand_sdf: Path) -> tuple[Chem.Mol, list[list[float]]]:
    """Load docked 3D pose with exact bond orders from prepared SDF and preserve 3D stereochemistry."""
    pose_raw = Chem.MolFromPDBFile(str(best_pose_pdb), sanitize=False, removeHs=False)
    if pose_raw is None:
        raise ValueError(f"RDKit could not read docked pose PDB: {best_pose_pdb}")
    heavy_pose = Chem.RemoveHs(pose_raw, sanitize=False)

    with ligand_sdf.open("rb") as fh:
        tmpl = next(Chem.ForwardSDMolSupplier(fh, removeHs=True), None)
    if tmpl is not None and heavy_pose.GetNumAtoms() == tmpl.GetNumAtoms():
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(tmpl, heavy_pose)
            Chem.AssignStereochemistryFrom3D(mol)
            conf = mol.GetConformer()
            coords_3d = [[float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y), float(conf.GetAtomPosition(i).z)] for i in range(mol.GetNumAtoms())]
            return mol, coords_3d
        except Exception:
            pass

    if tmpl is not None:
        conf = heavy_pose.GetConformer()
        coords_3d = [[float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y), float(conf.GetAtomPosition(i).z)] for i in range(heavy_pose.GetNumAtoms())]
        return tmpl, coords_3d
    Chem.SanitizeMol(heavy_pose, catchErrors=True)
    conf = heavy_pose.GetConformer()
    coords_3d = [[float(conf.GetAtomPosition(i).x), float(conf.GetAtomPosition(i).y), float(conf.GetAtomPosition(i).z)] for i in range(heavy_pose.GetNumAtoms())]
    return heavy_pose, coords_3d


def _nearest_2d_anchor(
    lig_xyz: list[float] | None,
    coords_3d: list[list[float]],
    coords_2d: list[tuple[float, float]],
    default_xy: tuple[float, float],
) -> tuple[float, float]:
    if not lig_xyz or not coords_3d or len(coords_3d) != len(coords_2d):
        return default_xy
    best_i = min(
        range(len(coords_3d)),
        key=lambda i: math.dist(coords_3d[i], lig_xyz),
    )
    return coords_2d[best_i]


def _relax_around_mol_bbox(
    nodes: list[dict[str, Any]],
    mol_bbox: tuple[float, float, float, float],
    max_x: float,
    max_y: float,
    radius: float,
) -> None:
    """Iterative collision relaxation keeping residue halos cleanly outside the enlarged 2D molecule bbox and non-overlapping."""
    min_dist = radius * 2.15
    pad = radius + 8.0
    mx1, my1, mx2, my2 = mol_bbox
    ex1 = mx1 - radius - 18.0
    ey1 = my1 - radius - 18.0
    ex2 = mx2 + radius + 18.0
    ey2 = my2 + radius + 18.0
    mcx, mcy = (mx1 + mx2) / 2.0, (my1 + my2) / 2.0

    for _ in range(180):
        moved = False
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                dx = nodes[j]["x"] - nodes[i]["x"]
                dy = nodes[j]["y"] - nodes[i]["y"]
                d = math.hypot(dx, dy)
                if d < min_dist:
                    if d < 1e-3:
                        ang = (i * 1.618 + j) % (2 * math.pi)
                        dx, dy, d = math.cos(ang), math.sin(ang), 1.0
                    push = (min_dist - d) * 0.52
                    ux, uy = dx / d, dy / d
                    nodes[i]["x"] -= ux * push
                    nodes[i]["y"] -= uy * push
                    nodes[j]["x"] += ux * push
                    nodes[j]["y"] += uy * push
                    moved = True

        for n in nodes:
            x, y = n["x"], n["y"]
            if ex1 < x < ex2 and ey1 < y < ey2:
                d_left = x - ex1
                d_right = ex2 - x
                d_top = y - ey1
                d_bot = ey2 - y
                m = min(d_left, d_right, d_top, d_bot)
                if m == d_top:
                    y = ey1
                elif m == d_bot:
                    y = ey2
                elif m == d_left:
                    x = ex1
                else:
                    x = ex2
                moved = True

            if n.get("kind") == "plip":
                ax, ay = n["anchor_mean"]
                dx, dy = x - ax, y - ay
                dist_a = math.hypot(dx, dy)
                if dist_a > 240.0:
                    x -= dx * 0.04
                    y -= dy * 0.04
            elif n.get("kind") == "vdw":
                vx, vy = x - mcx, y - mcy
                vr = math.hypot(vx, vy)
                if vr < 255.0 and vr > 1e-3:
                    x = mcx + (vx / vr) * 255.0
                    y = mcy + (vy / vr) * 255.0

            n["x"] = max(pad, min(max_x - pad, x))
            n["y"] = max(pad + 6, min(max_y - pad, y))
        if not moved:
            break


def render_interaction_2d(
    master_json: Path,
    best_pose_pdb: Path,
    ligand_sdf: Path,
    figures_dir: Path,
    *,
    show_vdw_halo: bool = True,
    dpi: int = 300,
    style: str = "gradient-halos",
    bond_line_width: float = 4.6,
) -> dict[str, Any]:
    """Generate editable interaction_2D.svg + PDF + PNG strictly driven by PLIP interaction_master.json."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    master = json.loads(master_json.read_text(encoding="utf-8"))
    mol, coords_3d = _load_pose_mol_with_bond_orders(best_pose_pdb, ligand_sdf)

    width, height = 980, 980
    lig_area_h = 840
    cx, cy = width / 2.0, lig_area_h / 2.0

    # Enlarged, bold central 2D ligand
    lig_w, lig_h = 680, 540
    lig_ox, lig_oy = cx - lig_w / 2.0, cy - lig_h / 2.0

    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(lig_w, lig_h)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = float(bond_line_width)
    opts.multipleBondOffset = 0.19
    opts.addStereoAnnotation = True
    opts.padding = 0.03
    opts.minFontSize = 20
    opts.maxFontSize = 30
    opts.updateAtomPalette(
        {
            6: (0.10, 0.11, 0.14),
            8: (0.82, 0.14, 0.18),
            7: (0.14, 0.30, 0.78),
            16: (0.72, 0.52, 0.05),
            15: (0.82, 0.38, 0.08),
            9: (0.10, 0.58, 0.32),
            17: (0.10, 0.58, 0.32),
        }
    )
    drawer.DrawMolecule(mol)
    coords_2d = [(lig_ox + drawer.GetDrawCoords(i).x, lig_oy + drawer.GetDrawCoords(i).y) for i in range(mol.GetNumAtoms())]
    drawer.FinishDrawing()
    lig_svg = ET.fromstring(drawer.GetDrawingText())

    xs_m = [p[0] for p in coords_2d]
    ys_m = [p[1] for p in coords_2d]
    mol_bbox = (min(xs_m), min(ys_m), max(xs_m), max(ys_m))
    mw_actual = max(10.0, mol_bbox[2] - mol_bbox[0])
    mh_actual = max(10.0, mol_bbox[3] - mol_bbox[1])

    by_res: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in master.get("interactions", []):
        key = (row["protein_chain"], str(row["protein_residue_number"]), row["protein_residue_name"])
        by_res[key].append(row)

    use_gradient = style != "reference-circles"
    nodes: list[dict[str, Any]] = []
    circle_r = 41.0 if use_gradient else 34.0
    used_types: list[str] = []

    def _project_outside_bbox(ax: float, ay: float, extra_pad: float, idx_fallback: int, total_fallback: int) -> tuple[float, float]:
        vx, vy = ax - cx, ay - cy
        if math.hypot(vx, vy) < 12.0:
            ang = 2.0 * math.pi * idx_fallback / max(1, total_fallback) + 0.35
            vx, vy = math.cos(ang), math.sin(ang)
        rx = mw_actual / 2.0 + circle_r + extra_pad
        ry = mh_actual / 2.0 + circle_r + extra_pad
        ang = math.atan2(vy / max(ry, 1.0), vx / max(rx, 1.0))
        return (cx + math.cos(ang) * rx, cy + math.sin(ang) * ry)

    for idx, ((ch, resi, resn), rows) in enumerate(by_res.items()):
        types_here = [r["interaction_type"] for r in rows]
        primary_type = next((t for t in TYPE_PRIORITY if t in types_here), types_here[0])
        for t in types_here:
            if t not in used_types:
                used_types.append(t)

        anchors = [
            _nearest_2d_anchor(r.get("ligand_coordinate"), coords_3d, coords_2d, (cx, cy))
            for r in rows
        ]
        ax = sum(a[0] for a in anchors) / len(anchors)
        ay = sum(a[1] for a in anchors) / len(anchors)
        nx, ny = _project_outside_bbox(ax, ay, 36.0, idx, len(by_res))
        nodes.append(
            {
                "kind": "plip",
                "chain": ch,
                "resi": resi,
                "resn": resn,
                "primary_type": primary_type,
                "rows": rows,
                "anchors": anchors,
                "anchor_mean": (ax, ay),
                "x": nx,
                "y": ny,
            }
        )

    if show_vdw_halo:
        vdw_items = (master.get("vdw_surrounding") or [])[:10]
        if vdw_items and "vdw" not in used_types:
            used_types.append("vdw")
        for idx, v in enumerate(vdw_items):
            ax, ay = _nearest_2d_anchor(v.get("ligand_coordinate"), coords_3d, coords_2d, (cx, cy))
            nx, ny = _project_outside_bbox(ax, ay, 114.0, idx + 1, max(1, len(vdw_items)))
            nodes.append(
                {
                    "kind": "vdw",
                    "chain": v["protein_chain"],
                    "resi": str(v["protein_residue_number"]),
                    "resn": v["protein_residue_name"],
                    "primary_type": "vdw",
                    "rows": [],
                    "anchors": [],
                    "anchor_mean": (ax, ay),
                    "x": nx,
                    "y": ny,
                }
            )

    _relax_around_mol_bbox(nodes, mol_bbox, width, lig_area_h - 10, circle_r)

    root = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "viewBox": f"0 0 {width} {height}",
            "width": str(width),
            "height": str(height),
            "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
        },
    )

    if use_gradient:
        defs = _el(root, "defs")
        for t_key, st in TYPE_STYLE.items():
            rg = _el(defs, "radialGradient", id=f"grad_{t_key}", cx="50%", cy="50%", r="50%", fx="50%", fy="50%")
            _el(rg, "stop", offset="0%", stop_color=st["grad_center"], stop_opacity="0.92")
            _el(rg, "stop", offset="52%", stop_color=st["grad_mid"], stop_opacity="0.62")
            _el(rg, "stop", offset="82%", stop_color=st["grad_mid"], stop_opacity="0.22")
            _el(rg, "stop", offset="100%", stop_color=st["grad_mid"], stop_opacity="0.0")

    _el(root, "rect", x=0, y=0, width=width, height=height, fill="#FFFFFF")

    # 1. Dashed interaction lines
    lines_g = _el(root, "g", id="plip_lines")
    for n in nodes:
        if n["kind"] != "plip":
            continue
        for row, (ax, ay) in zip(n["rows"], n["anchors"]):
            st = TYPE_STYLE.get(row["interaction_type"], TYPE_STYLE["hydrophobic"])
            dx, dy = n["x"] - ax, n["y"] - ay
            d = math.hypot(dx, dy)
            stop_r = circle_r * 0.78 if use_gradient else circle_r
            if d > stop_r + 4:
                ex = n["x"] - (dx / d) * stop_r
                ey = n["y"] - (dy / d) * stop_r
            else:
                ex, ey = n["x"], n["y"]
            _el(
                lines_g,
                "line",
                x1=f"{ax:.1f}",
                y1=f"{ay:.1f}",
                x2=f"{ex:.1f}",
                y2=f"{ey:.1f}",
                stroke=st["stroke"],
                stroke_width="2.6",
                stroke_dasharray=st["dash"] or "5,4",
                opacity="0.90",
            )

    # 2. Enlarged bold RDKit 2D Ligand
    lig_g = _el(root, "g", id="ligand_2d", transform=f"translate({lig_ox:.1f},{lig_oy:.1f})")
    for child in list(lig_svg):
        if child.tag.endswith("rect") and child.attrib.get("style", "").find("fill:#FFFFFF") >= 0:
            continue
        lig_g.append(child)

    # 3. Residue nodes (borderless radial gradient by default)
    nodes_g = _el(root, "g", id="residue_nodes")
    for n in nodes:
        ptype = n["primary_type"] if n["primary_type"] in TYPE_STYLE else "vdw"
        st = TYPE_STYLE[ptype]
        if use_gradient:
            _el(
                nodes_g,
                "circle",
                cx=f"{n['x']:.1f}",
                cy=f"{n['y']:.1f}",
                r=f"{circle_r:.1f}",
                fill=f"url(#grad_{ptype})",
                stroke="none",
            )
        else:
            _el(
                nodes_g,
                "circle",
                cx=f"{n['x']:.1f}",
                cy=f"{n['y']:.1f}",
                r=f"{circle_r:.1f}",
                fill=st["fill"],
                stroke=st["stroke"],
                stroke_width="2.2",
            )
        _el(
            nodes_g,
            "text",
            text=n["resn"],
            x=f"{n['x']:.1f}",
            y=f"{n['y'] - 4:.1f}",
            text_anchor="middle",
            font_size="16",
            font_weight="700",
            fill="#141414",
        )
        _el(
            nodes_g,
            "text",
            text=f"{n['chain']}:{n['resi']}",
            x=f"{n['x']:.1f}",
            y=f"{n['y'] + 15:.1f}",
            text_anchor="middle",
            font_size="14",
            font_weight="500",
            fill="#222222",
        )

    # 4. Compact bottom Interactions legend
    leg_g = _el(root, "g", id="legend", transform=f"translate(36,{lig_area_h + 12})")
    _el(leg_g, "text", text="Interactions", x=0, y=18, font_size="16", font_weight="700", fill="#111827")
    cols = 3
    col_w = 305
    for idx, t in enumerate(used_types):
        t_key = t if t in TYPE_STYLE else "vdw"
        st = TYPE_STYLE[t_key]
        r_idx = idx // cols
        c_idx = idx % cols
        lx = c_idx * col_w
        ly = 44 + r_idx * 32
        if use_gradient:
            _el(leg_g, "circle", cx=lx + 11, cy=ly - 6, r=13, fill=f"url(#grad_{t_key})", stroke="none")
        else:
            _el(leg_g, "rect", x=lx, y=ly - 13, width=22, height=14, rx=3, fill=st["fill"], stroke=st["stroke"], stroke_width="1.8")
        _el(leg_g, "text", text=st["label"], x=lx + 30, y=ly - 1, font_size="14", fill="#1F2937")

    svg_path = figures_dir / "interaction_2D.svg"
    pdf_path = figures_dir / "interaction_2D.pdf"
    png_path = figures_dir / "interaction_2D.png"

    svg_bytes = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    svg_path.write_bytes(svg_bytes)
    cairosvg.svg2pdf(bytestring=svg_bytes, write_to=str(pdf_path))
    scale = dpi / 96.0
    cairosvg.svg2png(bytestring=svg_bytes, write_to=str(png_path), output_width=int(width * min(2.0, scale)))

    meta = {
        "svg": str(svg_path),
        "pdf": str(pdf_path),
        "png": str(png_path),
        "plip_residues_displayed": sorted(
            f"{n['resn']}-{n['resi']}:{n['chain']}" for n in nodes if n["kind"] == "plip"
        ),
        "vdw_residues_displayed": sorted(
            f"{n['resn']}-{n['resi']}:{n['chain']}" for n in nodes if n["kind"] == "vdw"
        ),
        "interaction_types_displayed": used_types,
    }
    atomic_write_json(figures_dir / "display_2d.json", meta)
    return meta
