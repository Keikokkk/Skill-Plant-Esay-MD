#!/usr/bin/env python3
"""Step 7b: Four-dimensional plant scientific evaluation + HTML/Markdown report rendering."""

from __future__ import annotations

import base64
import json
from datetime import datetime
from pathlib import Path
from typing import Any

from jinja2 import Environment, FileSystemLoader

from common import SKILL_ROOT, atomic_write_json, atomic_write_text


def _img_b64(path: Path | None) -> str | None:
    if path is None or not path.is_file() or path.stat().st_size == 0:
        return None
    return base64.b64encode(path.read_bytes()).decode("ascii")


def evaluate_docking_4d(
    metadata: dict[str, Any],
    pose_summary: dict[str, Any],
    plip_master: dict[str, Any],
    key_residues: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute the V3.0 four-dimensional scientific evaluation and plant wet-lab recommendations."""
    best_aff = float(pose_summary["best"]["affinity"])
    mean_top1 = float(pose_summary["mean_top1_affinity"])
    std_top1 = float(pose_summary["std_top1_affinity"])
    heavy_atoms = max(1, int(metadata.get("ligand", {}).get("audit", {}).get("heavy_atoms", 1)))
    le = round(-best_aff / heavy_atoms, 3)

    if best_aff < -7.0:
        aff_grade, aff_badge = "强结合 (Strong)", "ok"
    elif best_aff <= -5.0:
        aff_grade, aff_badge = "中等结合 (Moderate)", "warn"
    else:
        aff_grade, aff_badge = "弱结合 (Weak)", "bad"

    mean_rmsd = pose_summary.get("mean_top1_rmsd")
    dom_pct = pose_summary["clusters"][0]["occupancy_pct"] if pose_summary.get("clusters") else 0.0
    if mean_rmsd is not None and mean_rmsd < 2.0:
        conv_grade, conv_badge = "高收敛可信", "ok"
    elif mean_rmsd is not None and mean_rmsd <= 3.0:
        conv_grade, conv_badge = "中等收敛", "warn"
    else:
        conv_grade, conv_badge = "发散警告", "bad"

    warnings: list[dict[str, str]] = []
    prot = metadata.get("protein", {})
    box = metadata.get("box", {})
    redock = metadata.get("redocking", {}) or {}
    pocket_plddt = box.get("pocket_plddt")

    if prot.get("is_alphafold"):
        if pocket_plddt is not None and pocket_plddt < 50.0:
            struct_badge = f"AF 低置信 (pLDDT {pocket_plddt:.1f})"
            warnings.append({"level": "bad", "message": f"红色警示：AlphaFold 结合口袋平均 pLDDT = {pocket_plddt:.1f} (< 50)，口袋结构高度不可靠，不建议直接下生物学结论。"})
        elif pocket_plddt is not None and pocket_plddt < 70.0:
            struct_badge = f"AF 需谨慎 (pLDDT {pocket_plddt:.1f})"
            warnings.append({"level": "bad", "message": f"警示：AlphaFold 口袋平均 pLDDT = {pocket_plddt:.1f} (< 70)，建议结合实验晶体或 MD 模拟复核口袋柔性。"})
        else:
            struct_badge = f"AF 高置信 (pLDDT {pocket_plddt:.1f})" if pocket_plddt is not None else "AlphaFold 模型"
    else:
        res = prot.get("resolution")
        struct_badge = f"实验结构 ({res:.2f} Å)" if res else "实验结构"

    if redock.get("available"):
        rd_val = redock.get("rmsd")
        rd_status = redock.get("status")
        redock_text = f"{rd_val:.2f} Å ({rd_status})" if rd_val is not None else str(rd_status)
        if rd_status == "FAIL":
            warnings.append({"level": "warn", "message": f"共晶原位重对接 RMSD = {rd_val:.2f} Å (≥ 3.0 Å)，建议检查盒子尺寸、辅因子/金属或质子化状态。"})
    else:
        redock_text = "N/A（无共晶原生配体）"

    if mean_rmsd is not None and mean_rmsd > 3.0:
        warnings.append({"level": "warn", "message": f"三组独立对接 Top-1 平均原位 RMSD = {mean_rmsd:.2f} Å (> 3.0 Å)，提示存在多结合态或柔性较大，请结合多结合态聚类结果判读。"})

    chiral_warn = metadata.get("ligand", {}).get("audit", {}).get("chiral_warning")
    if chiral_warn:
        warnings.append({"level": "warn", "message": f"配体手性提示：{chiral_warn}"})

    for bw in box.get("warnings", []) or []:
        warnings.append({"level": "warn", "message": bw})

    # Actionable plant wet-lab recommendations
    top_res_labels = [f"{r['residue']} ({r['interaction_types']})" for r in key_residues[:5]]
    recs = []
    if top_res_labels:
        recs.append(
            f"定点丙氨酸突变（Alanine Scanning）首选候选位点：{', '.join(top_res_labels)}——优先验证形成氢键、盐桥或金属配位的关键残基。"
        )
    recs.append(
        "体外直接结合亲和力验证：建议通过微量热泳动（MST）、生物膜干涉（BLI）或等温滴定量热（ITC）测定野生型与突变体对目标小分子的实际解离常数 Kd。"
    )
    recs.append(
        "植物体内/酶学功能验证：针对植物酶/受体体系，可结合本氏烟草（Nicotiana benthamiana）叶片瞬时表达、酵母异源表达或体外重组蛋白酶活测定验证底物结合与催化/信号传导效应。"
    )
    if best_aff < -6.5:
        recs.append(
            "计算深化建议：当前结合能较优，投稿前建议追加 50–100 ns 显式溶剂分子动力学（MD）模拟及 MM-GBSA 结合自由能分解，验证复合物构象稳定性。"
        )

    return {
        "best_affinity": best_aff,
        "mean_top1": mean_top1,
        "std_top1": std_top1,
        "heavy_atoms": heavy_atoms,
        "ligand_efficiency": le,
        "affinity_grade": aff_grade,
        "affinity_badge": aff_badge,
        "mean_top1_rmsd": mean_rmsd,
        "dominant_cluster_pct": dom_pct,
        "convergence_grade": conv_grade,
        "convergence_badge": conv_badge,
        "structure_badge_text": struct_badge,
        "redocking_text": redock_text,
        "warnings": warnings,
        "wetlab_recommendations": recs,
    }


def generate_reports(
    run_dir: Path,
    metadata: dict[str, Any],
    pose_summary: dict[str, Any],
    plip_master: dict[str, Any],
    key_residues: list[dict[str, Any]],
    *,
    caption_text: str,
) -> dict[str, Any]:
    """Render report.html and report.md from evaluated metrics and generated figures."""
    figs = run_dir / "06_figures"
    evaluation = evaluate_docking_4d(metadata, pose_summary, plip_master, key_residues)
    atomic_write_json(run_dir / "05_analysis" / "evaluation_4d.json", evaluation)

    prot = metadata.get("protein", {})
    lig = metadata.get("ligand", {})
    audit = lig.get("audit", {})
    prep = metadata.get("preparation", {})
    box = metadata.get("box", {})

    title = f"{lig.get('name', 'Ligand')} - {prot.get('display_name', 'Protein')} 分子对接报告"
    context = {
        "title": title,
        "generated_at": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "caption_text": caption_text,
        "eval": evaluation,
        "protein": {
            "display_name": prot.get("display_name", "Protein"),
            "organism": prot.get("organism"),
            "source": prot.get("source"),
            "structure_id": prot.get("structure_id"),
            "method": prot.get("method"),
            "resolution": prot.get("resolution"),
            "pocket_plddt": box.get("pocket_plddt"),
        },
        "prep": {
            "chains": prep.get("chains", []),
            "cofactors": prep.get("cofactors", []),
            "metals": prep.get("metals", []),
            "ph": prep.get("ph", 7.4),
        },
        "ligand": {
            "name": lig.get("name"),
            "cas": lig.get("cas"),
            "cid": lig.get("cid"),
            "formula": audit.get("formula") or lig.get("formula"),
            "mw": audit.get("mw"),
            "logp": audit.get("logp"),
            "hbd": audit.get("hbd"),
            "hba": audit.get("hba"),
            "tpsa": audit.get("tpsa"),
            "rotatable_bonds": audit.get("rotatable_bonds"),
        },
        "box": box,
        "run_summary": pose_summary.get("run_summary", []),
        "clusters": pose_summary.get("clusters", []),
        "plip": plip_master,
        "triptych_b64": _img_b64(figs / "docking_triptych_publication.png"),
        "energy_rmsd_b64": _img_b64(figs / "energy_rmsd_summary.png"),
        "fig_3d_pocket_b64": _img_b64(figs / "3D_pocket_detail.png"),
        "fig_2d_b64": _img_b64(figs / "interaction_2D.png"),
    }

    env = Environment(loader=FileSystemLoader(str(SKILL_ROOT / "templates")), autoescape=True)
    html_str = env.get_template("report_template.html").render(**context)
    report_html = run_dir / "report.html"
    atomic_write_text(report_html, html_str)

    # Synchronized Markdown report
    md_lines = [
        f"# {title}",
        "",
        f"- **生成时间**：{context['generated_at']}",
        f"- **论文发表级三联图**：`06_figures/docking_triptych_publication.png`（矢量：`docking_triptych_publication.svg` / `.pdf`）",
        f"- **图注**：{caption_text}",
        "",
        "## 1. 四维科学评价核心指标",
        "",
        "| 维度 | 指标结果 | 判定 |",
        "| :--- | :--- | :--- |",
        f"| 结合亲和力 (BE) | 最优 `{evaluation['best_affinity']:.2f}` kcal/mol（三组均值 `{evaluation['mean_top1']:.2f} ± {evaluation['std_top1']:.2f}`） | {evaluation['affinity_grade']} |",
        f"| 配体效率 (LE) | `{evaluation['ligand_efficiency']:.3f}`（重原子数 {evaluation['heavy_atoms']}） | 参考指标 |",
        f"| 三组收敛性 (In-place RMSD) | 均值 `{evaluation['mean_top1_rmsd'] if evaluation['mean_top1_rmsd'] is not None else 'N/A'}` Å；主簇占比 `{evaluation['dominant_cluster_pct']:.1f}%` | {evaluation['convergence_grade']} |",
        f"| 结构与协议可信度 | {evaluation['structure_badge_text']}；重对接：{evaluation['redocking_text']} | 见核验详情 |",
        "",
    ]
    if evaluation["warnings"]:
        md_lines.append("### 科学警示")
        for w in evaluation["warnings"]:
            md_lines.append(f"- **{w['message']}**")
        md_lines.append("")

    md_lines.extend(
        [
            "## 2. PLIP 关键互作残基清单",
            "",
            "| 残基 | 链 | 作用力次数 | 作用力类型 | 最短距离 (Å) | UniProt 功能域注释 |",
            "| :--- | :--- | :--- | :--- | :--- | :--- |",
        ]
    )
    for kr in key_residues:
        md_lines.append(
            f"| {kr['residue']} | {kr['chain']} | {kr['contact_count']} | {kr['interaction_types']} | "
            f"{kr['min_distance_A']} | {kr['domain_annotation'] or '-'} |"
        )
    md_lines.extend(
        [
            "",
            "## 3. 植物湿实验验证建议",
            "",
            *[f"- {rec}" for rec in evaluation["wetlab_recommendations"]],
            "",
            "## 4. 科学局限性声明",
            "",
            "AutoDock Vina 为刚性受体-柔性配体非共价经验打分函数，不直接模拟共价键形成、酶原激活或大尺度诱导契合构象变化；结合能打分仅作相对排序估算，不能直接换算为实验解离常数 Kd / Ki 或体内活性证明。",
        ]
    )
    report_md = run_dir / "report.md"
    atomic_write_text(report_md, "\n".join(md_lines) + "\n")

    return {"report_html": str(report_html), "report_md": str(report_md), "evaluation": evaluation}
