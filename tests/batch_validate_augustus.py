#!/usr/bin/env python3
"""
Augustus 碎片化数据批量压测脚本
==================================
遍历 data/*/augustus_output.aa 中的所有蛋白序列，
使用 LangGraph 的 validator_node + parser_node 进行端到端验证，
统计通过率、拦截原因、区域划分方法分布。

用法：python tests/batch_validate_augustus.py
"""

import os
import sys
import json
import logging
from collections import Counter

from Bio import SeqIO

# 将 pipline 目录加入 sys.path
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(SCRIPT_DIR)
PIPLINE_DIR = os.path.join(PROJECT_ROOT, "pipline")
sys.path.insert(0, PIPLINE_DIR)

from region_tools import (
    shannon_entropy,
    spidroin_enrichment,
    detect_spidroin_motifs,
    has_low_entropy_region,
    parse_regions,
)
from agent_graph import build_graph, run_single_sequence

# ============================================================
# 配置
# ============================================================
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
MIN_SEQ_LEN = 0  # 压测不过滤，全部送入图


def collect_augustus_sequences(data_dir: str) -> list[dict]:
    """
    扫描 data/*/augustus_output.aa，收集所有序列。
    返回 [{species, seq_id, sequence, length}, ...]
    """
    records = []
    if not os.path.isdir(data_dir):
        print(f"[ERROR] data 目录不存在: {data_dir}")
        return records

    for species_dir in sorted(os.listdir(data_dir)):
        aa_path = os.path.join(data_dir, species_dir, "augustus_output.aa")
        if not os.path.isfile(aa_path):
            continue

        for rec in SeqIO.parse(aa_path, "fasta"):
            seq = str(rec.seq).upper()
            records.append({
                "species": species_dir,
                "seq_id": rec.id,
                "sequence": seq,
                "length": len(seq),
            })

    return records


def main():
    logging.basicConfig(
        level=logging.WARNING,  # 压测时减少日志噪音
        format="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%H:%M:%S",
    )

    print("=" * 70)
    print("SpidroinRepeatAgent — Augustus 碎片批量压测")
    print("=" * 70)

    # 收集数据
    all_seqs = collect_augustus_sequences(DATA_DIR)
    print(f"\n[数据收集] 共扫描到 {len(all_seqs)} 条 Augustus 预测序列")

    species_counts = Counter(s["species"] for s in all_seqs)
    for sp, cnt in sorted(species_counts.items()):
        print(f"  {sp}: {cnt} 条")

    if not all_seqs:
        print("[ERROR] 无数据可测试")
        sys.exit(1)

    # 编译图
    print("\n[编译] 构建 LangGraph 图...")
    graph = build_graph()

    # 批量运行
    print(f"\n[压测] 开始处理 {len(all_seqs)} 条序列...\n")

    # 统计变量
    total = len(all_seqs)
    n_passed = 0
    n_rejected = 0
    reject_reasons: list[str] = []
    method_counter = Counter()
    fragment_count = 0
    length_bins = {"<200": 0, "200-500": 0, "500-1000": 0,
                   "1000-3000": 0, "3000+": 0}
    passed_species = Counter()
    rejected_species = Counter()

    for i, item in enumerate(all_seqs):
        seq_id = item["seq_id"]
        species = item["species"]
        seq = item["sequence"]
        length = item["length"]

        # 长度分箱
        if length < 200:
            length_bins["<200"] += 1
        elif length < 500:
            length_bins["200-500"] += 1
        elif length < 1000:
            length_bins["500-1000"] += 1
        elif length < 3000:
            length_bins["1000-3000"] += 1
        else:
            length_bins["3000+"] += 1

        try:
            final_state = run_single_sequence(graph, seq_id, seq)
        except Exception as e:
            print(f"  [{i+1}/{total}] ❌ {seq_id} ({species}) — 异常: {e}")
            n_rejected += 1
            reject_reasons.append(f"{seq_id}: EXCEPTION {e}")
            rejected_species[species] += 1
            continue

        is_sp = final_state.get("is_spidroin", False)
        ev = final_state.get("validation_evidence", {})
        rc = final_state.get("region_confidence", {})
        cr = final_state.get("central_region", {})

        method = rc.get("method", "n/a")
        is_frag = rc.get("is_fragment", False)

        if is_sp:
            n_passed += 1
            passed_species[species] += 1
            method_counter[method] += 1
            if is_frag:
                fragment_count += 1

            cr_len = len(cr.get("seq", ""))
            status = "✅"
            detail = (f"len={length}, enrich={ev.get('enrichment', 0):.1%}, "
                      f"motif_types={ev.get('motif_summary', {}).get('motif_types_found', 0)}, "
                      f"method={method}, central_len={cr_len}")
        else:
            n_rejected += 1
            rejected_species[species] += 1
            reasons = ev.get("verdict_reasons", ["unknown"])
            reject_reasons.append(f"{seq_id} ({species}, len={length}): "
                                  + "; ".join(reasons))
            status = "🚫"
            detail = (f"len={length}, enrich={ev.get('enrichment', 0):.1%}, "
                      f"reasons={'; '.join(reasons)}")

        # 每条都打印简洁行
        print(f"  [{i+1:3d}/{total}] {status} {seq_id:45s} {detail}")

    # ============================================================
    # 汇总报告
    # ============================================================
    print("\n" + "=" * 70)
    print("压测结果汇总")
    print("=" * 70)

    print(f"\n  总序列数: {total}")
    print(f"  ✅ 通过 Validator (is_spidroin=True): {n_passed} ({n_passed/total*100:.1f}%)")
    print(f"  🚫 被拦截 (is_spidroin=False):        {n_rejected} ({n_rejected/total*100:.1f}%)")

    print(f"\n  长度分布:")
    for bin_name, cnt in length_bins.items():
        print(f"    {bin_name:>10}: {cnt:3d} 条")

    print(f"\n  通过序列的区域划分方法:")
    for method, cnt in method_counter.most_common():
        print(f"    {method:>20}: {cnt:3d}")
    print(f"    识别为碎片 (fragment): {fragment_count}")

    print(f"\n  按物种统计 (通过/总数):")
    for sp in sorted(species_counts.keys()):
        passed = passed_species.get(sp, 0)
        total_sp = species_counts[sp]
        print(f"    {sp:>30}: {passed:3d}/{total_sp:3d} "
              f"({passed/total_sp*100:.0f}%)")

    if reject_reasons:
        print(f"\n  拦截原因明细 (共 {len(reject_reasons)} 条):")
        for reason in reject_reasons[:30]:  # 最多显示 30 条
            print(f"    🚫 {reason}")
        if len(reject_reasons) > 30:
            print(f"    ... (还有 {len(reject_reasons) - 30} 条)")

    print("\n" + "=" * 70)
    print("压测完成")
    print("=" * 70)


if __name__ == "__main__":
    main()
