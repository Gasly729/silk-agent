"""
SpidroinRepeatAgent 批量分析汇总脚本
运行前提：
  - 当前目录为 pipline/
  - parsed_spidroins.json 位于 pipline/ 目录下
  - output_results/ 目录存在（或自动创建）
用法：python batch_summary.py
输出：output_results/batch_summary.csv
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
import traceback

from agent_graph import build_graph, run_single_sequence

# ============================================================
# 列定义（保持顺序）
# ============================================================

COLUMNS = [
    "sequence_id",
    "species",
    "seq_length",
    "is_spidroin",
    "validator_enrichment",
    "validator_motif_types",
    "region_method",
    "central_region_length",
    "is_fragment",
    "period_top1",
    "discovery_source",
    "discovery_score",
    "total_units",
    "spacer_count",
    "unit_length_mean",
    "unit_length_cv",
    "architecture_type",
    "architecture_description",
    "n_subtypes",
    "global_confidence_level",
    "global_confidence_score",
    "area_score",
    "discovery_score_dim",
    "unit_score",
    "biology_score",
    "routing_parser",
    "routing_merge",
    "error_count",
    "errors_summary",
    "processing_time_s",
]


# ============================================================
# 行提取
# ============================================================

def _cv(lengths: list[float]) -> float:
    if len(lengths) < 2:
        return 0.0
    mean = sum(lengths) / len(lengths)
    if mean == 0:
        return 0.0
    variance = sum((x - mean) ** 2 for x in lengths) / len(lengths)
    return math.sqrt(variance) / mean


def extract_row(state: dict, seq_id: str, full_seq: str, species: str) -> dict:
    is_sp = state.get("is_spidroin", False)
    ev = state.get("validation_evidence", {}) or {}
    motif_summary = ev.get("motif_summary", {}) or {}
    errors = state.get("errors", []) or []
    errors_str = "|".join(str(e) for e in errors)
    if len(errors_str) > 200:
        errors_str = errors_str[:197] + "..."

    routing = state.get("routing_decisions", []) or []
    routing_parser = next(
        (r.get("decision", "") for r in routing if r.get("node") == "route_after_parser"),
        "NA",
    )
    routing_merge = next(
        (r.get("decision", "") for r in routing if r.get("node") == "route_after_merge"),
        "NA",
    )

    row: dict = {
        "sequence_id": seq_id,
        "species": species,
        "seq_length": len(full_seq),
        "is_spidroin": str(is_sp),
        "validator_enrichment": round(float(ev.get("enrichment", 0.0) or 0.0), 4),
        "validator_motif_types": motif_summary.get("motif_types_found", 0),
        "error_count": len(errors),
        "errors_summary": errors_str,
        "routing_parser": routing_parser,
        "routing_merge": routing_merge,
        "processing_time_s": "NA",
    }

    if not is_sp:
        for col in [
            "region_method", "central_region_length", "is_fragment",
            "period_top1", "discovery_source", "discovery_score",
            "total_units", "spacer_count", "unit_length_mean", "unit_length_cv",
            "architecture_type", "architecture_description", "n_subtypes",
            "global_confidence_level", "global_confidence_score",
            "area_score", "discovery_score_dim", "unit_score", "biology_score",
        ]:
            row[col] = "NA"
        return row

    # Region
    cr = state.get("central_region", {}) or {}
    rc = state.get("region_confidence", {}) or {}
    row["region_method"] = rc.get("method", "NA")
    row["central_region_length"] = len(cr.get("seq", "") or "")
    row["is_fragment"] = str(rc.get("is_fragment", False))

    # Discovery
    merged = state.get("merged_candidates", []) or []
    kmer = state.get("kmer_candidates", []) or []
    top = merged[0] if merged else (kmer[0] if kmer else None)
    if top:
        row["period_top1"] = top.get("period", "NA")
        row["discovery_source"] = "+".join(top.get("source", []))
        row["discovery_score"] = round(float(top.get("score", 0.0) or 0.0), 4)
    else:
        row["period_top1"] = "NA"
        row["discovery_source"] = "NA"
        row["discovery_score"] = "NA"

    # Units
    refined = state.get("refined_units", []) or []
    rep_units = [u for u in refined if u.get("type") == "repeat_unit"]
    spacers = [u for u in refined if u.get("type") == "spacer"]
    rep_lengths = [len(u.get("seq", "") or "") for u in rep_units]
    row["total_units"] = len(refined)
    row["spacer_count"] = len(spacers)
    row["unit_length_mean"] = round(sum(rep_lengths) / len(rep_lengths), 2) if rep_lengths else "NA"
    row["unit_length_cv"] = round(_cv(rep_lengths), 4) if len(rep_lengths) >= 2 else "NA"

    # Typing
    rt = state.get("repeat_types", {}) or {}
    row["architecture_type"] = rt.get("architecture_type", "NA")
    row["architecture_description"] = rt.get("architecture_description", "NA")
    row["n_subtypes"] = len(rt.get("subtypes", {}) or {})

    # Confidence
    gc = state.get("global_confidence", {}) or {}
    scores = gc.get("scores", {}) or {}
    row["global_confidence_level"] = gc.get("level", "NA")
    row["global_confidence_score"] = round(float(gc.get("weighted_total", 0.0) or 0.0), 4)
    row["area_score"] = round(float(scores.get("area", 0.0) or 0.0), 4)
    row["discovery_score_dim"] = round(float(scores.get("discovery", 0.0) or 0.0), 4)
    row["unit_score"] = round(float(scores.get("unit", 0.0) or 0.0), 4)
    row["biology_score"] = round(float(scores.get("biology", 0.0) or 0.0), 4)

    return row


def make_error_row(seq_id: str, full_seq: str, species: str, error_msg: str,
                   elapsed: float = 0.0) -> dict:
    row = {col: "NA" for col in COLUMNS}
    row["sequence_id"] = seq_id
    row["species"] = species
    row["seq_length"] = len(full_seq)
    row["is_spidroin"] = "ERROR"
    row["error_count"] = 1
    row["errors_summary"] = error_msg[:200]
    row["processing_time_s"] = round(elapsed, 3)
    return row


# ============================================================
# 汇总统计打印
# ============================================================

def _print_stats(rows: list[dict]) -> None:
    total = len(rows)
    passed = sum(1 for r in rows if r["is_spidroin"] == "True")
    errors_crashed = sum(1 for r in rows if r["is_spidroin"] == "ERROR")

    arch_counts: dict[str, int] = {}
    conf_counts: dict[str, int] = {}
    times: list[float] = []
    for r in rows:
        at = str(r.get("architecture_type", "NA"))
        arch_counts[at] = arch_counts.get(at, 0) + 1
        cl = str(r.get("global_confidence_level", "NA"))
        conf_counts[cl] = conf_counts.get(cl, 0) + 1
        t = r.get("processing_time_s", "NA")
        if t != "NA":
            try:
                times.append(float(t))
            except (TypeError, ValueError):
                pass

    print(f"\n{'='*60}")
    print(f"=== Batch Summary ===")
    print(f"{'='*60}")
    print(f"Total sequences      : {total}")
    print(f"is_spidroin=True     : {passed} ({passed/total:.1%})")
    print(f"is_spidroin=False    : {total - passed - errors_crashed} ({(total-passed-errors_crashed)/total:.1%})")
    print(f"Crashed (exception)  : {errors_crashed}")

    print(f"\nArchitecture type distribution:")
    for t, c in sorted(arch_counts.items(), key=lambda x: -x[1]):
        print(f"  {t:<28}: {c}")

    print(f"\nGlobal confidence distribution:")
    for level in ["high", "medium", "low", "NA"]:
        c = conf_counts.get(level, 0)
        print(f"  {level:<8}: {c}")

    if times:
        avg_t = sum(times) / len(times)
        slow = [(r["sequence_id"], float(r["processing_time_s"]))
                for r in rows if r.get("processing_time_s", "NA") != "NA"
                and float(r["processing_time_s"]) > 10.0]
        print(f"\nProcessing time:")
        print(f"  Total   : {sum(times):.1f}s")
        print(f"  Average : {avg_t:.2f}s")
        print(f"  Min     : {min(times):.2f}s  ({min(rows, key=lambda r: float(r.get('processing_time_s',0) or 0))['sequence_id']})")
        print(f"  Max     : {max(times):.2f}s  ({max(rows, key=lambda r: float(r.get('processing_time_s',0) or 0))['sequence_id']})")
        print(f"  >10s    : {len(slow)} sequences")
        for sid, t in sorted(slow, key=lambda x: -x[1]):
            print(f"    {sid}: {t:.1f}s")
    print(f"{'='*60}\n")


# ============================================================
# 主函数
# ============================================================

def main() -> None:
    script_dir = os.path.dirname(os.path.abspath(__file__))
    json_path = os.path.join(script_dir, "parsed_spidroins.json")
    output_dir = os.path.join(script_dir, "..", "output_results")
    os.makedirs(output_dir, exist_ok=True)
    csv_path = os.path.join(output_dir, "batch_summary.csv")

    with open(json_path, "r", encoding="utf-8") as f:
        sequences = json.load(f)

    print(f"Loading {len(sequences)} sequences from {json_path}")
    graph = build_graph()
    rows: list[dict] = []

    for i, item in enumerate(sequences):
        seq_id = item["sequence_id"]
        full_seq = item.get("repeat_sequence", "")
        species = item.get("species", "_".join(seq_id.split("_")[:2]))
        print(f"[{i+1:3d}/{len(sequences)}] {seq_id} (len={len(full_seq)}) ...", end=" ", flush=True)
        t0 = time.time()
        try:
            state = run_single_sequence(graph, seq_id, full_seq)
            elapsed = round(time.time() - t0, 3)
            row = extract_row(state, seq_id, full_seq, species)
            row["processing_time_s"] = elapsed
            rows.append(row)
            is_sp = row["is_spidroin"]
            arch = row.get("architecture_type", "NA")
            conf = row.get("global_confidence_level", "NA")
            print(f"spidroin={is_sp}, arch={arch}, conf={conf}, t={elapsed}s")
        except Exception as exc:
            elapsed = round(time.time() - t0, 3)
            tb = traceback.format_exc()
            print(f"CRASH: {exc} ({elapsed}s)")
            rows.append(make_error_row(seq_id, full_seq, species, f"{exc}\n{tb[:300]}", elapsed))

    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n✅ Done. {len(rows)} sequences → {csv_path}")
    _print_stats(rows)


if __name__ == "__main__":
    main()
