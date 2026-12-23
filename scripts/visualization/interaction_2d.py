#!/usr/bin/env python3
"""2D publication interaction diagram (RDKit + radial colored residue circles + optional 4A VdW halo + CairoSVG)."""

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

# Discovery-Studio / reference-circles inspired clean publication styling
TYPE_STYLE: dict[str, dict[str, str]] = {
    "hydrogen_bond":      {"label": "Hydrogen Bond",      "stroke": "#3CB44B", "fill": "#BFEEC4", "dash": "5,4"},
    "pi_stacking":        {"label": "Pi-Stacking",        "stroke": "#C060B8", "fill": "#F0CEF0", "dash": "5,4"},
    "pi_cation":          {"label": "Pi-Cation",          "stroke": "#E09124", "fill": "#FAE3BF", "dash": "5,4"},
    "salt_bridge":        {"label": "Salt Bridge",        "stroke": "#E05A2B", "fill": "#FAD3C5", "dash": "5,4"},
    "hydrophobic":        {"label": "Hydrophobic / Alkyl","stroke": "#A076C8", "fill": "#E7D9F6", "dash": "4,4"},
    "halogen_bond":       {"label": "Halogen Bond",       "stroke": "#18A2B8", "fill": "#CBEFF5", "dash": "5,4"},
    "metal_coordination": {"label": "Metal Coordination", "stroke": "#7B61FF", "fill": "#DFD7FF", "dash": "4,3"},
    "water_bridge":       {"label": "Water Bridge",       "stroke": "#3B82F6", "fill": "#D2E5FF", "dash": "4,4"},
    "vdw":                {"label": "van der Waals (<=4A)","stroke": "#9AD98E", "fill": "#DCF5D6", "dash": ""},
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

    # Fallback: use template geometry for 2D drawing if atom mapping differs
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


def _relax_circle_positions(
    nodes: list[dict[str, Any]],
    cx: float,
    cy: float,
    min_r: float,
    max_x: float,
    max_y: float,
    radius: float,
) -> None:
    """Iterative collision relaxation keeping residue circles radial, inside bounds, and non-overlapping."""
    min_dist = radius * 2.38
    pad = radius + 12.0
    for _ in range(140):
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
            vx, vy = n["x"] - cx, n["y"] - cy
            vr = math.hypot(vx, vy)
            target_r = n.get("target_r", min_r)
            if vr < target_r:
                if vr < 1e-3:
                    vx, vy, vr = 1.0, 0.0, 1.0
                n["x"] = cx + (vx / vr) * target_r
                n["y"] = cy + (vy / vr) * target_r
            n["x"] = max(pad, min(max_x - pad, n["x"]))
            n["y"] = max(pad + 8, min(max_y - pad, n["y"]))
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
) -> dict[str, Any]:
    """Generate editable interaction_2D.svg + PDF + PNG strictly driven by PLIP interaction_master.json."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    master = json.loads(master_json.read_text(encoding="utf-8"))
    mol, coords_3d = _load_pose_mol_with_bond_orders(best_pose_pdb, ligand_sdf)

    width, height = 980, 980
    lig_area_h = 840
    cx, cy = width / 2.0, lig_area_h / 2.0
    lig_w, lig_h = 430, 390
    lig_ox, lig_oy = cx - lig_w / 2.0, cy - lig_h / 2.0

    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(lig_w, lig_h)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2.1
    opts.addStereoAnnotation = True
    opts.padding = 0.12
    opts.updateAtomPalette(
        {
            6: (0.34, 0.36, 0.39),
            8: (0.85, 0.20, 0.22),
            7: (0.19, 0.34, 0.80),
            16: (0.76, 0.58, 0.10),
            15: (0.82, 0.44, 0.14),
            9: (0.10, 0.65, 0.35),
            17: (0.10, 0.65, 0.35),
        }
    )
    drawer.DrawMolecule(mol)
    coords_2d = [(lig_ox + drawer.GetDrawCoords(i).x, lig_oy + drawer.GetDrawCoords(i).y) for i in range(mol.GetNumAtoms())]
    drawer.FinishDrawing()
    lig_svg = ET.fromstring(drawer.GetDrawingText())

    # Aggregate PLIP interactions by residue
    by_res: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in master.get("interactions", []):
        key = (row["protein_chain"], str(row["protein_residue_number"]), row["protein_residue_name"])
        by_res[key].append(row)

    nodes: list[dict[str, Any]] = []
    circle_r = 35.0
    used_types: list[str] = []

    for idx, ((ch, resi, resn), rows) in enumerate(by_res.items()):
        # Choose primary display type by priority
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
        vx, vy = ax - cx, ay - cy
        vn = math.hypot(vx, vy)
        if vn < 8.0:
            ang = 2.0 * math.pi * idx / max(1, len(by_res))
            vx, vy, vn = math.cos(ang), math.sin(ang), 1.0
        target_r = 255.0
        nodes.append(
            {
                "kind": "plip",
                "chain": ch,
                "resi": resi,
                "resn": resn,
                "primary_type": primary_type,
                "rows": rows,
                "anchors": anchors,
                "x": cx + (vx / vn) * target_r,
                "y": cy + (vy / vn) * target_r,
                "target_r": target_r,
            }
        )

    if show_vdw_halo:
        vdw_items = (master.get("vdw_surrounding") or [])[:10]
        if vdw_items and "vdw" not in used_types:
            used_types.append("vdw")
        for idx, v in enumerate(vdw_items):
            ax, ay = _nearest_2d_anchor(v.get("ligand_coordinate"), coords_3d, coords_2d, (cx, cy))
            vx, vy = ax - cx, ay - cy
            vn = math.hypot(vx, vy)
            if vn < 8.0:
                ang = 2.0 * math.pi * (idx + 0.5) / max(1, len(vdw_items))
                vx, vy, vn = math.cos(ang), math.sin(ang), 1.0
            target_r = 345.0
            nodes.append(
                {
                    "kind": "vdw",
                    "chain": v["protein_chain"],
                    "resi": str(v["protein_residue_number"]),
                    "resn": v["protein_residue_name"],
                    "primary_type": "vdw",
                    "rows": [],
                    "anchors": [],
                    "x": cx + (vx / vn) * target_r,
                    "y": cy + (vy / vn) * target_r,
                    "target_r": target_r,
                }
            )

    _relax_circle_positions(nodes, cx, cy, 240.0, width, lig_area_h - 10, circle_r)

    # Assemble clean SVG
    root = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "viewBox": f"0 0 {width} {height}",
            "width": str(width),
            "height": str(height),
            "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
        },
    )
    _el(root, "rect", x=0, y=0, width=width, height=height, fill="#FFFFFF")

    # 1. Dashed interaction lines (drawn under circles and ligand)
    lines_g = _el(root, "g", id="plip_lines")
    for n in nodes:
        if n["kind"] != "plip":
            continue
        for row, (ax, ay) in zip(n["rows"], n["anchors"]):
            st = TYPE_STYLE.get(row["interaction_type"], TYPE_STYLE["hydrophobic"])
            dx, dy = n["x"] - ax, n["y"] - ay
            d = math.hypot(dx, dy)
            if d > circle_r + 4:
                ex = n["x"] - (dx / d) * circle_r
                ey = n["y"] - (dy / d) * circle_r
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
                stroke_width="2.4",
                stroke_dasharray=st["dash"] or "5,4",
                opacity="0.92",
            )

    # 2. Central RDKit 2D Ligand
    lig_g = _el(root, "g", id="ligand_2d", transform=f"translate({lig_ox:.1f},{lig_oy:.1f})")
    for child in list(lig_svg):
        if child.tag.endswith("rect") and child.attrib.get("style", "").find("fill:#FFFFFF") >= 0:
            continue
        lig_g.append(child)

    # 3. Circular residue nodes (RES / CHAIN:NUM)
    nodes_g = _el(root, "g", id="residue_nodes")
    for n in nodes:
        st = TYPE_STYLE.get(n["primary_type"], TYPE_STYLE["vdw"])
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
            fill="#1A1A1A",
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
            fill="#262626",
        )

    # 4. Compact bottom Interactions legend
    leg_g = _el(root, "g", id="legend", transform=f"translate(36,{lig_area_h + 12})")
    _el(leg_g, "text", text="Interactions", x=0, y=18, font_size="16", font_weight="700", fill="#111827")
    cols = 3
    col_w = 305
    for idx, t in enumerate(used_types):
        st = TYPE_STYLE.get(t, TYPE_STYLE["vdw"])
        r_idx = idx // cols
        c_idx = idx % cols
        lx = c_idx * col_w
        ly = 44 + r_idx * 30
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
