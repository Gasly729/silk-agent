#!/usr/bin/env python3
"""
K-mer 周期发现器（Route A）
============================
纯计算模块，不依赖 LangGraph，可独立测试。

核心思路：
1. 在中央重复区序列上滑动窗口提取短 K-mer（k=3~15）
2. 统计全局频率，筛选高频 Motif
3. 对每个高频 K-mer 获取所有出现位置，计算成对距离（Pairwise distances）
4. 对距离集合做频数统计，提取众数/显著峰值 → 候选重复单元长度
"""

from __future__ import annotations

import logging
from collections import Counter, defaultdict
from itertools import combinations
from typing import Any

import numpy as np

logger = logging.getLogger(__name__)

# ============================================================
# 默认参数
# ============================================================
DEFAULT_K_MIN = 3
DEFAULT_K_MAX = 15
DEFAULT_TOP_PERCENTILE = 95  # 取频率排名前 5% 的 K-mer
DEFAULT_MIN_OCCURRENCES = 5  # 最少出现次数
DEFAULT_MAX_DISTANCE = 2000  # 距离上限（避免超长距离噪音）


# ============================================================
# 核心函数
# ============================================================

def extract_kmers(sequence: str,
                  k_min: int = DEFAULT_K_MIN,
                  k_max: int = DEFAULT_K_MAX) -> dict[int, Counter]:
    """
    对序列提取 k_min 到 k_max 范围内的所有 K-mer 及其频率。

    返回：{k: Counter({kmer_str: count, ...}), ...}
    """
    if not sequence:
        return {}

    seq_len = len(sequence)
    kmer_counts: dict[int, Counter] = {}

    for k in range(k_min, min(k_max, seq_len) + 1):
        counter = Counter()
        for i in range(seq_len - k + 1):
            kmer = sequence[i:i + k]
            counter[kmer] += 1
        kmer_counts[k] = counter

    return kmer_counts


def filter_high_frequency_kmers(kmer_counts: dict[int, Counter],
                                top_percentile: int = DEFAULT_TOP_PERCENTILE,
                                min_occurrences: int = DEFAULT_MIN_OCCURRENCES
                                ) -> list[tuple[str, int, int]]:
    """
    从所有 K 值的 K-mer 计数中筛选高频 Motif。

    筛选策略：
    - 对每个 k 值独立计算频率阈值（排名前 top_percentile 分位）
    - 同时要求最少出现 min_occurrences 次

    返回：[(kmer_str, count, k), ...] 按 count 降序排列
    """
    high_freq: list[tuple[str, int, int]] = []

    for k, counter in kmer_counts.items():
        if not counter:
            continue

        counts = list(counter.values())
        threshold = float(np.percentile(counts, top_percentile))
        threshold = max(threshold, min_occurrences)

        for kmer, count in counter.items():
            if count >= threshold:
                high_freq.append((kmer, count, k))

    high_freq.sort(key=lambda x: x[1], reverse=True)
    return high_freq


def get_kmer_positions(sequence: str, kmer: str) -> list[int]:
    """
    获取某个 K-mer 在序列中所有出现的起始位置索引（0-based）。
    """
    positions = []
    k = len(kmer)
    start = 0
    while True:
        idx = sequence.find(kmer, start)
        if idx == -1:
            break
        positions.append(idx)
        start = idx + 1
    return positions


def compute_pairwise_distances(positions: list[int],
                               max_distance: int = DEFAULT_MAX_DISTANCE
                               ) -> list[int]:
    """
    计算位置列表中所有可能对的距离（Pairwise distances）。
    使用所有组合而非仅相邻距离，以抵抗 Motif 在单一重复单元内多次出现的干扰。

    当位置数过多（>500）时，降采样避免组合爆炸。
    """
    n = len(positions)
    if n < 2:
        return []

    # 降采样策略：位置过多时均匀采样
    if n > 500:
        indices = np.linspace(0, n - 1, 500, dtype=int)
        positions = [positions[i] for i in indices]
        n = len(positions)

    distances = []
    for i, j in combinations(range(n), 2):
        d = abs(positions[j] - positions[i])
        if 0 < d <= max_distance:
            distances.append(d)

    return distances


def find_distance_peaks(distances: list[int],
                        bin_width: int = 1,
                        min_peak_height_ratio: float = 0.1
                        ) -> list[dict[str, Any]]:
    """
    对距离集合做频数统计，提取显著的局部峰值。

    返回：[{distance: int, count: int, ratio: float}, ...] 按 count 降序
    """
    if not distances:
        return []

    dist_counter = Counter(distances)
    max_count = max(dist_counter.values())

    # 使用简单的局部极大值检测：一个距离值的计数大于其左右邻居
    peaks = []
    sorted_distances = sorted(dist_counter.keys())

    for i, d in enumerate(sorted_distances):
        count = dist_counter[d]
        ratio = count / max_count

        if ratio < min_peak_height_ratio:
            continue

        # 检查是否为局部峰值（比左右 bin_width 范围内的邻居都高或相等）
        is_peak = True
        for neighbor in range(d - bin_width, d + bin_width + 1):
            if neighbor != d and dist_counter.get(neighbor, 0) > count:
                is_peak = False
                break

        if is_peak:
            peaks.append({
                "distance": d,
                "count": count,
                "ratio": round(ratio, 4),
            })

    peaks.sort(key=lambda x: x["count"], reverse=True)
    return peaks


def find_candidate_periods(peaks: list[dict[str, Any]],
                           tolerance: float = 0.05
                           ) -> list[dict[str, Any]]:
    """
    从峰值列表中提取候选重复单元长度。

    策略：
    - 取最显著的峰值作为基础周期 P
    - 检查是否存在 2P, 3P 等谐波峰（验证周期一致性）
    - 合并相近的峰值

    返回：[{period: int, score: float, harmonic_support: int}, ...]
    """
    if not peaks:
        return []

    candidates = []
    used = set()

    for peak in peaks:
        d = peak["distance"]
        if d in used or d < 5:  # 过短的周期不可信
            continue

        # 计算谐波支持度
        harmonic_support = 0
        for multiplier in [2, 3, 4, 5]:
            expected = d * multiplier
            for other_peak in peaks:
                od = other_peak["distance"]
                if abs(od - expected) <= expected * tolerance:
                    harmonic_support += 1
                    break

        # 检查是否为其他候选的谐波
        is_harmonic = False
        for cand in candidates:
            cp = cand["period"]
            for div in [2, 3, 4, 5]:
                if abs(d - cp * div) <= cp * div * tolerance:
                    is_harmonic = True
                    cand["harmonic_support"] += 1
                    break
            if is_harmonic:
                break

        if not is_harmonic:
            score = peak["ratio"] * (1 + 0.2 * harmonic_support)
            candidates.append({
                "period": d,
                "score": round(score, 4),
                "harmonic_support": harmonic_support,
                "peak_count": peak["count"],
            })
            used.add(d)

    candidates.sort(key=lambda x: x["score"], reverse=True)
    return candidates


# ============================================================
# 主入口函数（供 LangGraph 节点调用）
# ============================================================

def kmer_period_discovery(sequence: str,
                          k_min: int = DEFAULT_K_MIN,
                          k_max: int = DEFAULT_K_MAX,
                          top_percentile: int = DEFAULT_TOP_PERCENTILE,
                          min_occurrences: int = DEFAULT_MIN_OCCURRENCES,
                          max_distance: int = DEFAULT_MAX_DISTANCE
                          ) -> dict[str, Any]:
    """
    K-mer 周期发现器主函数。

    参数：
        sequence: 中央重复区氨基酸序列字符串
        k_min / k_max: K-mer 长度范围
        top_percentile: 高频筛选的百分位阈值
        min_occurrences: 最低出现次数
        max_distance: 距离上限

    返回：
        {
            "seq_length": int,
            "high_freq_kmers": [{kmer, count, k}, ...],
            "distance_peaks": [{distance, count, ratio}, ...],
            "candidate_periods": [{period, score, harmonic_support}, ...],
            "best_period": int | None,
        }
    """
    if not sequence or len(sequence) < k_min:
        return {
            "seq_length": len(sequence) if sequence else 0,
            "high_freq_kmers": [],
            "distance_peaks": [],
            "candidate_periods": [],
            "best_period": None,
            "error": "序列过短，无法进行 K-mer 分析",
        }

    logger.info("开始 K-mer 周期发现：序列长度=%d, k=%d~%d", len(sequence), k_min, k_max)

    # Step 1: 提取全部 K-mer
    kmer_counts = extract_kmers(sequence, k_min, k_max)
    logger.info("K-mer 提取完成，共 %d 个 k 值", len(kmer_counts))

    # Step 2: 筛选高频 K-mer
    high_freq = filter_high_frequency_kmers(
        kmer_counts,
        top_percentile=top_percentile,
        min_occurrences=min_occurrences,
    )
    logger.info("筛选出 %d 个高频 K-mer", len(high_freq))

    # Step 3: 对每个高频 K-mer 计算成对距离，汇总
    all_distances: list[int] = []
    kmer_details = []

    for kmer, count, k in high_freq[:100]:  # 限制分析数量避免过慢
        positions = get_kmer_positions(sequence, kmer)
        if len(positions) < 2:
            continue

        distances = compute_pairwise_distances(positions, max_distance=max_distance)
        all_distances.extend(distances)

        kmer_details.append({
            "kmer": kmer,
            "count": count,
            "k": k,
            "n_positions": len(positions),
        })

    logger.info("距离计算完成，共 %d 条距离记录", len(all_distances))

    # Step 4: 距离分布峰值检测
    distance_peaks = find_distance_peaks(all_distances)
    logger.info("检测到 %d 个距离峰值", len(distance_peaks))

    # Step 5: 提取候选周期
    candidate_periods = find_candidate_periods(distance_peaks)
    best_period = candidate_periods[0]["period"] if candidate_periods else None

    if best_period:
        logger.info("最佳候选周期: %d", best_period)
    else:
        logger.warning("未发现显著候选周期")

    return {
        "seq_length": len(sequence),
        "high_freq_kmers": kmer_details[:20],  # 返回前20个高频 K-mer 的摘要
        "distance_peaks": distance_peaks[:10],  # 返回前10个峰值
        "candidate_periods": candidate_periods[:5],  # 返回前5个候选周期
        "best_period": best_period,
    }


# ============================================================
# 独立测试入口
# ============================================================

if __name__ == "__main__":
    import json
    import sys

    logging.basicConfig(level=logging.INFO, format="%(levelname)s | %(message)s")

    # 示例：从命令行读入 FASTA 或直接使用测试序列
    if len(sys.argv) > 1:
        fasta_path = sys.argv[1]
        from Bio import SeqIO
        record = next(SeqIO.parse(fasta_path, "fasta"))
        test_seq = str(record.seq).upper()
        print(f"读入序列: {record.id}, 长度={len(test_seq)}")
    else:
        # 内置测试：一段模拟的蛛丝重复区序列
        unit = "GPGQQGPGGYGPGQQGPSGPGSAAAAAAAA"
        test_seq = unit * 20
        print(f"使用内置测试序列, 单元长度={len(unit)}, 总长={len(test_seq)}")

    result = kmer_period_discovery(test_seq)
    print("\n===== K-mer 周期发现结果 =====")
    print(json.dumps(result, indent=2, ensure_ascii=False))
