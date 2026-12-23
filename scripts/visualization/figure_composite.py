#!/usr/bin/env python3
"""Publication-grade molecular docking triptych compositor (3D Overview + 3D Pocket + 2D Diagram + Caption)."""

from __future__ import annotations

import base64
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import cairosvg
import numpy as np
from PIL import Image

from common import atomic_write_json, get_cfg

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)


def _el(parent: ET.Element, tag: str, text: str | None = None, **attrs: Any) -> ET.Element:
    elem = ET.SubElement(
        parent,
        f"{{{SVG_NS}}}{tag}",
        {k.replace("_", "-"): str(v) for k, v in attrs.items()},
    )
    if text is not None:
        elem.text = text
    return elem


def _extract_mask_bbox(mask_png: Path, pad_px: int = 34) -> tuple[float, float, float, float]:
    """Compute exact normalized [0..1] bounding box of pocket from same-camera PyMOL alpha mask."""
    img = Image.open(mask_png).convert("RGBA")
    arr = np.asarray(img)
    h, w = arr.shape[:2]
    alpha = arr[:, :, 3]
    ys, xs = np.where(alpha > 15)
    if len(xs) == 0:
        return (0.32, 0.32, 0.68, 0.68)
    x1 = max(8, int(xs.min()) - pad_px)
    y1 = max(8, int(ys.min()) - pad_px)
    x2 = min(w - 8, int(xs.max()) + pad_px)
    y2 = min(h - 8, int(ys.max()) + pad_px)
    # Keep a reasonable minimum zoom box size so dashed frame looks balanced
    min_side = int(min(w, h) * 0.22)
    if (x2 - x1) < min_side:
        cx = (x1 + x2) // 2
        x1, x2 = max(8, cx - min_side // 2), min(w - 8, cx + min_side // 2)
    if (y2 - y1) < min_side:
        cy = (y1 + y2) // 2
        y1, y2 = max(8, cy - min_side // 2), min(h - 8, cy + min_side // 2)
    return (x1 / w, y1 / h, x2 / w, y2 / h)


def build_caption_strings(
    metadata: dict[str, Any],
    pose_summary: dict[str, Any],
    cfg: dict[str, Any],
) -> tuple[str, str, str]:
    """Build normalized publication caption parts: left partner+structure tag, right BE string, full text."""
    prot = metadata.get("protein", {})
    lig = metadata.get("ligand", {})
    box = metadata.get("box", {})

    lig_name = str(lig.get("name") or lig.get("cas") or "Ligand").strip()
    prot_name = str(prot.get("display_name") or prot.get("gene_symbol") or "Protein").strip()

    if prot.get("is_alphafold"):
        af_id = prot.get("uniprot_id") or prot.get("structure_id") or "AlphaFold"
        plddt = box.get("pocket_plddt")
        tag = f"AF: {af_id}, pocket pLDDT: {plddt:.1f}" if plddt is not None else f"AF: {af_id}"
    elif prot.get("pdb_id"):
        tag = f"PDB: {str(prot['pdb_id']).upper()}"
    else:
        tag = f"Local: {prot.get('structure_id', 'Structure')}"

    left_text = f"{lig_name} - {prot_name} ({tag})"

    decimals = int(get_cfg(cfg, "visualization.triptych.be_decimals", 2))
    be_mode = str(get_cfg(cfg, "visualization.triptych.be_display", "best"))
    best_aff = float(pose_summary["best"]["affinity"])
    if be_mode == "mean_sd":
        mean_aff = float(pose_summary["mean_top1_affinity"])
        std_aff = float(pose_summary["std_top1_affinity"])
        right_text = f"BE: {mean_aff:.{decimals}f} ± {std_aff:.{decimals}f} kcal/mol"
    else:
        right_text = f"BE: {best_aff:.{decimals}f} kcal/mol"

    full_text = f"{left_text}        {right_text}"
    return left_text, right_text, full_text


def compose_publication_triptych(
    overview_png: Path,
    mask_png: Path,
    pocket_png: Path,
    interaction_2d_svg: Path,
    figures_dir: Path,
    metadata: dict[str, Any],
    pose_summary: dict[str, Any],
    cfg: dict[str, Any],
    *,
    panel_label_override: str | None = None,
) -> dict[str, Any]:
    """Compose 3-panel publication figure (3D Overview + 3D Pocket + 2D Diagram + Bottom Caption)."""
    W = int(get_cfg(cfg, "visualization.triptych.canvas_width_px", 3000))
    H = int(get_cfg(cfg, "visualization.triptych.canvas_height_px", 1150))
    dpi = int(get_cfg(cfg, "visualization.render_dpi", 300))
    panel_label = (
        panel_label_override
        if panel_label_override is not None
        else str(get_cfg(cfg, "visualization.triptych.panel_label", "A"))
    )

    # Panel coordinates (clean ~1.0 : 1.3 : 1.0 horizontal ratio + 110px bottom caption band)
    top_y = 65.0
    panel_h = 935.0
    left_x, left_w = 45.0, 860.0
    mid_x, mid_w = 975.0, 1080.0
    right_x, right_w = 2095.0, 865.0

    # Exact zoom box in Left Panel from same-camera alpha mask
    nx1, ny1, nx2, ny2 = _extract_mask_bbox(mask_png)
    zx1 = left_x + nx1 * left_w
    zy1 = top_y + ny1 * panel_h
    zx2 = left_x + nx2 * left_w
    zy2 = top_y + ny2 * panel_h

    root = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "viewBox": f"0 0 {W} {H}",
            "width": str(W),
            "height": str(H),
            "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
        },
    )
    _el(root, "rect", x=0, y=0, width=W, height=H, fill="#FFFFFF")

    # Optional top-left panel letter (e.g., A)
    if panel_label.strip():
        _el(
            root,
            "text",
            text=panel_label.strip(),
            x=36,
            y=56,
            font_size="48",
            font_weight="700",
            fill="#111111",
        )

    # 1. Left Panel: 3D Overview
    ov_b64 = base64.b64encode(overview_png.read_bytes()).decode("ascii")
    _el(
        root,
        "image",
        x=f"{left_x:.1f}",
        y=f"{top_y:.1f}",
        width=f"{left_w:.1f}",
        height=f"{panel_h:.1f}",
        preserveAspectRatio="xMidYMid meet",
        **{f"{{{XLINK_NS}}}href": f"data:image/png;base64,{ov_b64}"},
    )

    # 2. Center Panel: 3D Pocket Close-up
    pk_b64 = base64.b64encode(pocket_png.read_bytes()).decode("ascii")
    _el(
        root,
        "image",
        x=f"{mid_x:.1f}",
        y=f"{top_y:.1f}",
        width=f"{mid_w:.1f}",
        height=f"{panel_h:.1f}",
        preserveAspectRatio="xMidYMid meet",
        **{f"{{{XLINK_NS}}}href": f"data:image/png;base64,{pk_b64}"},
    )

    # 3. Zoom dashed rectangle on Left Panel + solid black callout lines + dashed frame around Center Panel
    _el(
        root,
        "rect",
        x=f"{zx1:.1f}",
        y=f"{zy1:.1f}",
        width=f"{zx2 - zx1:.1f}",
        height=f"{zy2 - zy1:.1f}",
        fill="none",
        stroke="#111111",
        stroke_width="5.0",
        stroke_dasharray="18,12",
    )
    _el(
        root,
        "line",
        x1=f"{zx2:.1f}",
        y1=f"{zy1:.1f}",
        x2=f"{mid_x:.1f}",
        y2=f"{top_y:.1f}",
        stroke="#111111",
        stroke_width="4.5",
    )
    _el(
        root,
        "line",
        x1=f"{zx2:.1f}",
        y1=f"{zy2:.1f}",
        x2=f"{mid_x:.1f}",
        y2=f"{top_y + panel_h:.1f}",
        stroke="#111111",
        stroke_width="4.5",
    )
    _el(
        root,
        "rect",
        x=f"{mid_x:.1f}",
        y=f"{top_y:.1f}",
        width=f"{mid_w:.1f}",
        height=f"{panel_h:.1f}",
        fill="none",
        stroke="#111111",
        stroke_width="6.0",
        stroke_dasharray="24,14",
    )

    # 4. Right Panel: Pure Vector 2D Interaction Diagram
    svg_2d_root = ET.fromstring(interaction_2d_svg.read_bytes())
    vb = svg_2d_root.attrib.get("viewBox", "0 0 980 980").split()
    src_w = float(vb[2]) if len(vb) == 4 else 980.0
    src_h = float(vb[3]) if len(vb) == 4 else 980.0
    scale_2d = min(right_w / src_w, panel_h / src_h)
    tx = right_x + (right_w - src_w * scale_2d) / 2.0
    ty = top_y + (panel_h - src_h * scale_2d) / 2.0
    g_2d = _el(root, "g", id="panel_2d", transform=f"translate({tx:.1f},{ty:.1f}) scale({scale_2d:.5f})")
    for child in list(svg_2d_root):
        g_2d.append(child)

    # 5. Bottom Centered Caption Bar (Docking Partners + BE Value)
    left_caption, right_caption, full_caption = build_caption_strings(metadata, pose_summary, cfg)
    cap_y = H - 46
    _el(
        root,
        "text",
        text=left_caption,
        x=f"{W * 0.37:.1f}",
        y=f"{cap_y:.1f}",
        text_anchor="middle",
        font_size="34",
        font_weight="600",
        fill="#111111",
    )
    _el(
        root,
        "text",
        text=right_caption,
        x=f"{W * 0.72:.1f}",
        y=f"{cap_y:.1f}",
        text_anchor="middle",
        font_size="34",
        font_weight="600",
        fill="#111111",
    )

    svg_out = figures_dir / "docking_triptych_publication.svg"
    pdf_out = figures_dir / "docking_triptych_publication.pdf"
    png_out = figures_dir / "docking_triptych_publication.png"

    svg_bytes = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    svg_out.write_bytes(svg_bytes)
    cairosvg.svg2pdf(bytestring=svg_bytes, write_to=str(pdf_out))
    out_w = W if dpi <= 300 else int(W * (dpi / 300.0))
    cairosvg.svg2png(bytestring=svg_bytes, write_to=str(png_out), output_width=out_w)

    triptych_meta = {
        "svg": str(svg_out),
        "pdf": str(pdf_out),
        "png": str(png_out),
        "canvas": {"width": W, "height": H, "dpi": dpi},
        "panel_label": panel_label,
        "zoom_box_px": [round(zx1, 1), round(zy1, 1), round(zx2, 1), round(zy2, 1)],
        "center_panel_px": [mid_x, top_y, mid_x + mid_w, top_y + panel_h],
        "caption_left": left_caption,
        "caption_right": right_caption,
        "caption_full": full_caption,
    }
    atomic_write_json(figures_dir / "triptych_metadata.json", triptych_meta)
    return triptych_meta
