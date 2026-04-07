#!/usr/bin/env python3
"""
SpidroinRepeatAgent Phase 1 MVP
================================
批量处理蛛丝蛋白序列，自动截取中央重复区，输出结构化 JSON，
并生成供 R 语言绘制 Dotplot 的中间文件。

用法：python spidroin_agent_mvp.py
"""

import os
import sys
import json
import math
import glob
import csv
from collections import Counter
from Bio import SeqIO

# ============================================================
# 配置参数
# ============================================================
AA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "aa")
OUTPUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "parsed_spidroins.json")
REPEAT_SEQ_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "repeat_sequences")
MIN_SEQ_LEN = 500          # 质控：最短氨基酸长度
WINDOW_SIZE = 100           # 滑动窗口大小
STEP = 10                   # 滑动窗口步长
SPIDROIN_AAS = set("GAPSQ") # 蛛丝特征氨基酸

# ============================================================
# 工具函数
# ============================================================

def shannon_entropy(seq: str) -> float:
    """计算氨基酸序列的 Shannon 熵。"""
    if len(seq) == 0:
        return 0.0
    counts = Counter(seq)
    total = len(seq)
    entropy = 0.0
    for count in counts.values():
        p = count / total
        if p > 0:
            entropy -= p * math.log2(p)
    return entropy


def spidroin_enrichment(seq: str) -> float:
    """计算蛛丝特征氨基酸 (G, A, P, S, Q) 在窗口中的富集度（占比）。"""
    if len(seq) == 0:
        return 0.0
    count = sum(1 for aa in seq if aa in SPIDROIN_AAS)
    return count / len(seq)


def sliding_window_profile(seq: str, window_size: int, step: int):
    """
    在序列上滑动窗口，返回每个窗口的：
      - 起始位置 (0-based)
      - Shannon 熵
      - 蛛丝特征氨基酸富集度
    """
    profiles = []
    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i: i + window_size]
        ent = shannon_entropy(window)
        enrich = spidroin_enrichment(window)
        profiles.append((i, ent, enrich))
    return profiles


def infer_species(filename: str) -> str:
    """从文件名推断物种名称。"""
    base = os.path.basename(filename)
    # 去掉后缀 _augustus_output.aa
    name = base.replace("_augustus_output.aa", "")
    return name.replace("_", " ")


# ============================================================
# 核心：区域划分 (Region Parsing)
# ============================================================

def parse_regions(seq: str, window_size: int = WINDOW_SIZE, step: int = STEP):
    """
    基于滑动窗口的氨基酸组成复杂度分析，划分 NTD / RepeatRegion / CTD。

    策略：
    - 中央重复区特征：低 Shannon 熵 + 高蛛丝特征氨基酸富集度
    - NTD/CTD 特征：高 Shannon 熵 + 低蛛丝特征氨基酸富集度
    - 使用组合评分 = enrichment - normalized_entropy 来判定
    - 从 N 端扫描找到第一个进入"重复区"的窗口 → NTD 终点
    - 从 C 端扫描找到第一个进入"重复区"的窗口 → CTD 起点
    """
    if len(seq) < window_size:
        return {
            "NTD": [0, 0],
            "RepeatRegion": [0, len(seq) - 1],
            "CTD": [len(seq) - 1, len(seq) - 1]
        }

    profiles = sliding_window_profile(seq, window_size, step)

    if len(profiles) == 0:
        return {
            "NTD": [0, 0],
            "RepeatRegion": [0, len(seq) - 1],
            "CTD": [len(seq) - 1, len(seq) - 1]
        }

    # 计算组合评分: 蛛丝富集度高 & 熵低 → 得分高 → 重复区
    # 归一化熵到 [0,1]，理论最大值 log2(20) ≈ 4.32
    max_entropy = math.log2(20)
    scores = []
    for (pos, ent, enrich) in profiles:
        norm_ent = ent / max_entropy
        score = enrich - norm_ent  # 高富集 + 低熵 → 正值（重复区）
        scores.append((pos, score))

    # 动态阈值：取所有 score 的中位数作为阈值
    all_scores = [s for _, s in scores]
    all_scores_sorted = sorted(all_scores)
    median_score = all_scores_sorted[len(all_scores_sorted) // 2]

    # 阈值取中位数和 0 的较大值，确保有一定选择性
    threshold = max(median_score, 0.0)

    # 从 N 端扫描：找到连续进入重复区的起始位置
    ntd_end = 0
    for pos, score in scores:
        if score > threshold:
            ntd_end = pos
            break

    # 从 C 端扫描：找到最后一个处于重复区的位置
    ctd_start = len(seq) - 1
    for pos, score in reversed(scores):
        if score > threshold:
            ctd_start = pos + window_size
            break

    # 边界修正：确保逻辑一致
    ntd_end = max(0, ntd_end)
    ctd_start = min(len(seq), ctd_start)
    if ntd_end >= ctd_start:
        # 退化情况：无法清晰区分
        ntd_end = int(len(seq) * 0.05)
        ctd_start = int(len(seq) * 0.95)

    # 确保中央区至少占序列的 50%
    if (ctd_start - ntd_end) < len(seq) * 0.5:
        ntd_end = int(len(seq) * 0.05)
        ctd_start = int(len(seq) * 0.95)

    return {
        "NTD": [0, ntd_end],
        "RepeatRegion": [ntd_end, ctd_start],
        "CTD": [ctd_start, len(seq)]
    }


# ============================================================
# 主流程
# ============================================================

def main():
    print("=" * 60)
    print("SpidroinRepeatAgent Phase 1 MVP")
    print("=" * 60)

    # 创建输出目录
    os.makedirs(REPEAT_SEQ_DIR, exist_ok=True)

    # 步骤 1：批量读取与质控
    print("\n[步骤 1] 批量读取与质控...")
    aa_files = sorted(glob.glob(os.path.join(AA_DIR, "*.aa")))
    if not aa_files:
        print(f"错误：在 {AA_DIR} 中未找到 .aa 文件")
        sys.exit(1)

    print(f"  找到 {len(aa_files)} 个 .aa 文件")

    all_results = []
    all_repeat_seqs = []  # (seq_id, species, repeat_seq) 供 R 脚本使用

    for filepath in aa_files:
        species = infer_species(filepath)
        filename = os.path.basename(filepath)
        print(f"\n  处理文件: {filename} (物种: {species})")

        records = list(SeqIO.parse(filepath, "fasta"))
        print(f"    读入 {len(records)} 条序列")

        for record in records:
            seq = str(record.seq).upper()
            seq_len = len(seq)

            # 质控：过滤短序列
            if seq_len < MIN_SEQ_LEN:
                print(f"    [跳过] {record.id} 长度 {seq_len} < {MIN_SEQ_LEN}")
                continue

            # 步骤 2：区域划分
            regions = parse_regions(seq)
            ntd_start, ntd_end = regions["NTD"]
            rep_start, rep_end = regions["RepeatRegion"]
            ctd_start, ctd_end = regions["CTD"]

            repeat_seq = seq[rep_start:rep_end]

            result = {
                "sequence_id": record.id,
                "species": species,
                "source_file": filename,
                "total_length": seq_len,
                "NTD": {"start": ntd_start, "end": ntd_end, "length": ntd_end - ntd_start},
                "RepeatRegion": {
                    "start": rep_start,
                    "end": rep_end,
                    "length": rep_end - rep_start
                },
                "CTD": {"start": ctd_start, "end": ctd_end, "length": ctd_end - ctd_start},
                "repeat_sequence": repeat_seq
            }
            all_results.append(result)
            all_repeat_seqs.append((record.id, species, repeat_seq))

            print(f"    [OK] {record.id}: 总长={seq_len}, "
                  f"NTD=[{ntd_start},{ntd_end}], "
                  f"Repeat=[{rep_start},{rep_end}] (len={rep_end - rep_start}), "
                  f"CTD=[{ctd_start},{ctd_end}]")

    print(f"\n[步骤 1-2 完成] 共处理 {len(all_results)} 条合格序列")

    # 步骤 3：结构化输出 JSON
    print("\n[步骤 3] 生成 parsed_spidroins.json...")
    with open(OUTPUT_JSON, "w", encoding="utf-8") as f:
        json.dump(all_results, f, indent=2, ensure_ascii=False)
    print(f"  已保存至 {OUTPUT_JSON}")

    # 步骤 4：导出中央重复区序列供 R 脚本读取
    print("\n[步骤 4] 导出中央重复区序列为 CSV...")

    # 按重复区长度排序，取前 5 条最长的
    all_repeat_seqs.sort(key=lambda x: len(x[2]), reverse=True)
    top5 = all_repeat_seqs[:5]

    csv_path = os.path.join(REPEAT_SEQ_DIR, "top5_repeat_regions.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["seq_id", "species", "length", "sequence"])
        for seq_id, species, repeat_seq in top5:
            writer.writerow([seq_id, species, len(repeat_seq), repeat_seq])
    print(f"  Top 5 最长中央重复区序列已保存至 {csv_path}")
    for i, (seq_id, species, repeat_seq) in enumerate(top5, 1):
        print(f"    {i}. {seq_id} ({species}) - 长度 {len(repeat_seq)}")

    # 同时为每条序列单独导出 FASTA，方便其他分析
    for seq_id, species, repeat_seq in all_repeat_seqs:
        safe_name = seq_id.replace("/", "_").replace("\\", "_")
        fasta_path = os.path.join(REPEAT_SEQ_DIR, f"{safe_name}_repeat.fasta")
        with open(fasta_path, "w") as f:
            f.write(f">{seq_id} [repeat_region] species={species}\n")
            # 每行 80 字符
            for j in range(0, len(repeat_seq), 80):
                f.write(repeat_seq[j:j+80] + "\n")

    print(f"  所有中央区序列已单独保存为 FASTA 文件至 {REPEAT_SEQ_DIR}/")

    print("\n" + "=" * 60)
    print("Phase 1 Python 处理完成！")
    print(f"  - JSON 结果: {OUTPUT_JSON}")
    print(f"  - 重复区序列: {REPEAT_SEQ_DIR}/")
    print(f"  - Top5 CSV (供 R 绘图): {csv_path}")
    print("请运行 Rscript generate_dotplots.R 生成点阵图")
    print("=" * 60)


if __name__ == "__main__":
    main()
