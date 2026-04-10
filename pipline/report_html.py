from __future__ import annotations

import html
import io
from datetime import datetime
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _safe_svg(fig: Any) -> str:
    buffer = io.StringIO()
    fig.savefig(buffer, format="svg", bbox_inches="tight")
    plt.close(fig)
    svg = buffer.getvalue()
    if "<svg" in svg:
        svg = svg[svg.index("<svg"):]
    return svg


def _pick_period(state: dict[str, Any]) -> int:
    merged = state.get("merged_candidates", []) or []
    kmer = state.get("kmer_candidates", []) or []
    top = merged[0] if merged else (kmer[0] if kmer else {})
    return int(top.get("period", 0) or 0)


def _build_subtype_map(state: dict[str, Any]) -> dict[int, str]:
    refined_units = state.get("refined_units", []) or []
    architecture = (state.get("repeat_types", {}) or {}).get("architecture", "")
    tokens = architecture.split("-") if architecture else []
    subtype_map: dict[int, str] = {}
    for idx, unit in enumerate(refined_units):
        if unit.get("type") == "spacer":
            subtype_map[idx] = "spacer"
        elif idx < len(tokens):
            subtype_map[idx] = tokens[idx]
        else:
            subtype_map[idx] = "A"
    return subtype_map


def _unit_conf_map(state: dict[str, Any]) -> dict[int, dict[str, Any]]:
    return {
        int(item.get("unit_id", i + 1)): item
        for i, item in enumerate(state.get("unit_confidences", []) or [])
    }


def _subtype_color(label: str) -> str:
    palette = {
        "A": "#d97706",
        "B": "#2563eb",
        "C": "#16a34a",
        "D": "#9333ea",
        "E": "#dc2626",
        "F": "#0891b2",
        "spacer": "#9ca3af",
    }
    if label in palette:
        return palette[label]
    cycle = ["#b45309", "#1d4ed8", "#15803d", "#7e22ce", "#be123c", "#0f766e"]
    return cycle[sum(ord(ch) for ch in label) % len(cycle)]


def _plot_architecture_band(state: dict[str, Any]) -> str:
    seq = state.get("full_sequence", "") or ""
    seq_len = len(seq)
    if seq_len <= 0:
        return "<div>数据不可用</div>"

    ntd = state.get("ntd_region", {}) or {}
    central = state.get("central_region", {}) or {}
    ctd = state.get("ctd_region", {}) or {}
    refined_units = state.get("refined_units", []) or []
    subtype_map = _build_subtype_map(state)
    conf_map = _unit_conf_map(state)

    fig, ax = plt.subplots(figsize=(10, 1.6))
    ax.broken_barh([(0, seq_len)], (10, 20), facecolors="#e5e7eb", edgecolors="none")

    def _region_block(region: dict[str, Any], color: str) -> None:
        start = int(region.get("start", 0) or 0)
        end = int(region.get("end", 0) or 0)
        if end > start:
            ax.broken_barh([(start, end - start)], (10, 20), facecolors=color, edgecolors="none", alpha=0.65)

    _region_block(ntd, "#60a5fa")
    _region_block(central, "#fdba74")
    _region_block(ctd, "#4ade80")

    for idx, unit in enumerate(refined_units):
        start = int(unit.get("start", 0) or 0)
        end = int(unit.get("end", 0) or 0)
        if end <= start:
            continue
        label = subtype_map.get(idx, "A")
        color = _subtype_color(label)
        alpha = 0.95 if unit.get("type") == "repeat_unit" else 0.45
        ax.broken_barh([(start, end - start)], (18, 8), facecolors=color, edgecolors="white", linewidth=0.6, alpha=alpha)
        if idx < 25:
            conf = conf_map.get(idx + 1, {}).get("confidence", "n/a")
            ax.text((start + end) / 2, 28.5, f"{label}|{conf}", ha="center", va="bottom", fontsize=5, rotation=45)

    ax.set_xlim(0, seq_len)
    ax.set_ylim(8, 34)
    ax.set_yticks([])
    step = 500 if seq_len > 1000 else max(50, seq_len // 10 or 1)
    ax.set_xticks(np.arange(0, seq_len + 1, step))
    ax.set_xlabel("Amino acid position")
    ax.set_title("Protein architecture band")
    ax.spines[["left", "right", "top"]].set_visible(False)
    return _safe_svg(fig)


def _plot_length_histogram(state: dict[str, Any]) -> str:
    refined_units = state.get("refined_units", []) or []
    repeat_units = [u for u in refined_units if u.get("type") == "repeat_unit"]
    if not repeat_units:
        return "<div>数据不可用</div>"

    subtype_map = _build_subtype_map(state)
    lengths = [len(u.get("seq", "") or "") for u in repeat_units]
    period = _pick_period(state)
    details = (state.get("global_confidence", {}) or {}).get("details", {}) or {}
    cv = details.get("unit_cv", None)

    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    ax.hist(lengths, bins=min(20, max(5, len(lengths))), color="#f59e0b", alpha=0.75, edgecolor="white")
    if period > 0:
        ax.axvline(period, color="#1d4ed8", linestyle="--", linewidth=2, label=f"Top-1 period={period}")
    if cv is not None:
        ax.text(0.98, 0.95, f"CV={cv:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=10,
                bbox={"facecolor": "white", "edgecolor": "#d1d5db", "boxstyle": "round,pad=0.3"})
    ax.set_title("Repeat unit length distribution")
    ax.set_xlabel("Unit length (aa)")
    ax.set_ylabel("Count")
    if period > 0:
        ax.legend(loc="upper left", fontsize=9)
    return _safe_svg(fig)


def _aa_freq_vector(seq: str) -> np.ndarray:
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    if not seq:
        return np.zeros(len(alphabet), dtype=float)
    counts = np.array([seq.count(aa) for aa in alphabet], dtype=float)
    total = counts.sum()
    return counts / total if total > 0 else counts


def _plot_similarity_heatmap(state: dict[str, Any]) -> str:
    central = state.get("central_region", {}) or {}
    central_seq = central.get("seq", "") or ""
    period = _pick_period(state)
    if len(central_seq) < 20:
        return "<div>数据不可用</div>"

    window = max(period, 20)
    seq = central_seq[: min(2000, len(central_seq))]
    if len(seq) < window:
        window = max(10, len(seq) // 2)
    if window <= 0 or len(seq) < window:
        return "<div>数据不可用</div>"

    step = 10
    starts = list(range(0, max(1, len(seq) - window + 1), step))
    if len(starts) > 50:
        idx = np.linspace(0, len(starts) - 1, 50).astype(int)
        starts = [starts[i] for i in idx]
    windows = [seq[s:s + window] for s in starts if len(seq[s:s + window]) == window]
    if not windows:
        return "<div>数据不可用</div>"

    vectors = np.array([_aa_freq_vector(w) for w in windows], dtype=float)
    norms = np.linalg.norm(vectors, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    normed = vectors / norms
    sim = normed @ normed.T

    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    im = ax.imshow(sim, cmap="RdYlBu_r", vmin=0, vmax=1, aspect="auto", origin="lower")
    ax.set_title(f"Self-similarity heatmap (window={window}, n={len(windows)})")
    ax.set_xlabel("Window index")
    ax.set_ylabel("Window index")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    return _safe_svg(fig)


def _plot_evidence_radar(state: dict[str, Any]) -> str:
    scores = (state.get("global_confidence", {}) or {}).get("scores", {}) or {}
    values = [
        float(scores.get("area", 0.0) or 0.0),
        float(scores.get("discovery", 0.0) or 0.0),
        float(scores.get("unit", 0.0) or 0.0),
        float(scores.get("biology", 0.0) or 0.0),
    ]
    labels = ["Area", "Discovery", "Unit", "Biology"]

    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    bars = ax.bar(labels, values, color=["#0ea5e9", "#8b5cf6", "#f59e0b", "#22c55e"])
    ax.set_ylim(0, 1.05)
    ax.set_title("Evidence scoring summary")
    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, value + 0.03, f"{value:.2f}", ha="center", va="bottom", fontsize=10)
    return _safe_svg(fig)


def generate_html_report(state: dict[str, Any], output_dir: str) -> str:
    seq_id = state.get("sequence_id", "unknown")
    safe_id = seq_id.replace("/", "_").replace("\\", "_").replace(" ", "_")
    output_path = f"{output_dir}/{safe_id}_report.html"

    seq_len = len(state.get("full_sequence", "") or "")
    gc = state.get("global_confidence", {}) or {}
    routing_log = state.get("routing_decisions", []) or []
    errors = state.get("errors", []) or []

    rows = []
    for item in routing_log:
        rows.append(
            f"<tr><td>{html.escape(str(item.get('node', '')))}</td>"
            f"<td>{html.escape(str(item.get('decision', '')))}</td>"
            f"<td>{html.escape(str(item.get('reason', '')))}</td></tr>"
        )
    routing_table = "".join(rows) if rows else "<tr><td colspan='3'>No routing log</td></tr>"

    error_items = "".join(f"<li>{html.escape(str(err))}</li>" for err in errors) if errors else "<li>None</li>"

    repeat_types = state.get("repeat_types", {}) or {}
    arch_type = repeat_types.get("architecture_type", "")
    arch_desc = repeat_types.get("architecture_description", "")
    if arch_type:
        badge_class = arch_type.lower().replace(" ", "_")
        arch_badge_html = (
            f'<div class="arch-type">'
            f'<span class="arch-badge {html.escape(badge_class)}">{html.escape(arch_type)}</span>'
            f'<span class="arch-desc">{html.escape(arch_desc)}</span>'
            f'</div>'
        )
    else:
        arch_badge_html = ""

    html_doc = f"""<!DOCTYPE html>
<html>
<head>
  <meta charset=\"utf-8\" />
  <title>{html.escape(seq_id)} — SpidroinRepeatAgent Report</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 24px; color: #111827; background: #fff; }}
    h1, h2 {{ color: #1f2937; }}
    .meta {{ background: #f9fafb; border: 1px solid #e5e7eb; border-radius: 8px; padding: 12px 16px; margin-bottom: 20px; }}
    .grid {{ display: grid; grid-template-columns: 1fr; gap: 24px; }}
    .panel {{ border: 1px solid #e5e7eb; border-radius: 10px; padding: 16px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }}
    table {{ border-collapse: collapse; width: 100%; }}
    th, td {{ border: 1px solid #e5e7eb; padding: 8px; text-align: left; font-size: 14px; }}
    th {{ background: #f3f4f6; }}
    ul {{ padding-left: 20px; }}
    svg {{ max-width: 100%; height: auto; }}
    .summary {{ display: flex; gap: 16px; flex-wrap: wrap; }}
    .chip {{ background: #eef2ff; color: #3730a3; border-radius: 999px; padding: 6px 10px; font-size: 13px; }}
    .arch-type {{ display: flex; align-items: center; gap: 10px; margin: 12px 0 16px; }}
    .arch-desc {{ font-size: 14px; color: #374151; }}
    .arch-badge {{ border-radius: 6px; padding: 4px 12px; font-size: 13px; font-weight: 600; color: #fff; }}
    .arch-badge.linear               {{ background: #2563eb; }}
    .arch-badge.alternating          {{ background: #16a34a; }}
    .arch-badge.dominant_with_variant{{ background: #d97706; }}
    .arch-badge.regional             {{ background: #9333ea; }}
    .arch-badge.complex              {{ background: #6b7280; }}
  </style>
</head>
<body>
  <h1>{html.escape(seq_id)}</h1>
  <div class=\"meta\">
    <div class=\"summary\">
      <span class=\"chip\">分析时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</span>
      <span class=\"chip\">序列长度: {seq_len} aa</span>
      <span class=\"chip\">Global confidence: {html.escape(str(gc.get('level', 'n/a')))} ({gc.get('weighted_total', 'n/a')})</span>
    </div>
  </div>
  <div class=\"grid\">
    <div class=\"panel\">
      <h2>蛋白架构</h2>
      {_plot_architecture_band(state)}
    </div>
    <div class=\"panel\">
      <h2>重复单元长度分布</h2>
      {_plot_length_histogram(state)}
    </div>
    <div class=\"panel\">
      <h2>自相似热图</h2>
      {_plot_similarity_heatmap(state)}
    </div>
    <div class=\"panel\">
      <h2>证据评分</h2>
      {_plot_evidence_radar(state)}
      {arch_badge_html}
      <h3>Routing log</h3>
      <table>
        <thead><tr><th>Node</th><th>Decision</th><th>Reason</th></tr></thead>
        <tbody>{routing_table}</tbody>
      </table>
      <h3>Errors / Warnings</h3>
      <ul>{error_items}</ul>
    </div>
  </div>
</body>
</html>
"""

    with open(output_path, "w", encoding="utf-8") as f:
        f.write(html_doc)
    return output_path
