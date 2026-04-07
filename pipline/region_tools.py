#!/usr/bin/env python3
"""
region_tools — 序列特征打分与区域划分工具模块
================================================
从 spidroin_agent_mvp.py 提取并增强，供 LangGraph 节点调用。

提供功能：
- shannon_entropy : 氨基酸 Shannon 熵
- spidroin_enrichment : 蛛丝特征氨基酸富集度
- sliding_window_profile : 滑窗特征扫描
- parse_regions : NTD / RepeatRegion / CTD 区域划分
- detect_spidroin_motifs : 多 Motif 组合检测（poly-A, GGX, GPGXX 等）
"""

from __future__ import annotations

import math
from collections import Counter
from typing import Any

# ============================================================
# 常量
# ============================================================

SPIDROIN_AA_SET: frozenset[str] = frozenset("GAPSQY")
"""蛛丝蛋白特征氨基酸集合（Gly, Ala, Pro, Ser, Gln, Tyr）。"""

WINDOW_SIZE: int = 100
STEP: int = 10

# 典型蛛丝 Motif 模式（用于 Validator 综合判定）
SPIDROIN_MOTIF_PATTERNS: list[tuple[str, str]] = [
    ("poly_A",   "AAAA"),      # poly-Alanine β-sheet
    ("GGX",      "GGA"),       # 31-helix motif variant
    ("GGX_2",    "GGS"),
    ("GGX_3",    "GGL"),
    ("GPGXX",    "GPGQQ"),     # β-turn elastic motif
    ("GPGXX_2",  "GPGGY"),
    ("GPG",      "GPG"),       # 通用 glycine-proline 转角
    ("QQ",       "QQ"),        # 谷氨酰胺对
    ("GA_rich",  "GAGAG"),     # GA-rich 晶体区（蜘蛛 + 家蚕）
    ("GAGAGS",   "GAGAGS"),    # 家蚕 Fib-H 晶体六肽
]


# ============================================================
# 核心工具函数
# ============================================================

def shannon_entropy(seq: str) -> float:
    """
    计算氨基酸序列的 Shannon 熵（以 bit 为单位）。

    Parameters
    ----------
    seq : str
        氨基酸序列。

    Returns
    -------
    float
        Shannon 熵值。空序列返回 0.0。
    """
    if not seq:
        return 0.0
    counts = Counter(seq)
    total = len(seq)
    entropy = 0.0
    for count in counts.values():
        p = count / total
        if p > 0:
            entropy -= p * math.log2(p)
    return entropy


def spidroin_enrichment(seq: str, aa_set: frozenset[str] | None = None) -> float:
    """
    计算蛛丝特征氨基酸在序列中的富集度（占比）。

    Parameters
    ----------
    seq : str
        氨基酸序列。
    aa_set : frozenset[str] | None
        自定义特征氨基酸集合，默认使用 SPIDROIN_AA_SET。

    Returns
    -------
    float
        富集度 [0.0, 1.0]。
    """
    if not seq:
        return 0.0
    if aa_set is None:
        aa_set = SPIDROIN_AA_SET
    count = sum(1 for aa in seq if aa in aa_set)
    return count / len(seq)


def sliding_window_profile(
    seq: str,
    window_size: int = WINDOW_SIZE,
    step: int = STEP,
) -> list[tuple[int, float, float]]:
    """
    在序列上滑动窗口，返回每个窗口的特征。

    Parameters
    ----------
    seq : str
        氨基酸序列。
    window_size : int
        窗口大小（默认 100）。
    step : int
        步长（默认 10）。

    Returns
    -------
    list[tuple[int, float, float]]
        [(起始位置, Shannon 熵, 蛛丝富集度), ...]
    """
    profiles: list[tuple[int, float, float]] = []
    for i in range(0, len(seq) - window_size + 1, step):
        window = seq[i: i + window_size]
        ent = shannon_entropy(window)
        enrich = spidroin_enrichment(window)
        profiles.append((i, ent, enrich))
    return profiles


def parse_regions(
    seq: str,
    window_size: int = WINDOW_SIZE,
    step: int = STEP,
) -> dict[str, Any]:
    """
    基于滑动窗口的氨基酸组成复杂度分析，划分 NTD / RepeatRegion / CTD。

    策略：
    - 中央重复区特征：低 Shannon 熵 + 高蛛丝特征氨基酸富集度
    - NTD/CTD 特征：高 Shannon 熵 + 低蛛丝特征氨基酸富集度
    - 使用组合评分 = enrichment - normalized_entropy 判定

    对 Augustus 碎片化序列的鲁棒处理：
    - 如果序列过短（< window_size），整体视为 central_region
    - 如果滑窗后无法区分 NTD/CTD，整体视为 central_region

    Parameters
    ----------
    seq : str
        完整氨基酸序列。
    window_size : int
        滑动窗口大小。
    step : int
        滑动窗口步长。

    Returns
    -------
    dict
        {
            "NTD": [start, end],
            "RepeatRegion": [start, end],
            "CTD": [start, end],
            "method": str,  # "sliding_window" | "fallback_short" | "fallback_ratio"
        }
    """
    seq_len = len(seq)

    # 碎片序列退化处理：过短时整体视为 central_region
    if seq_len < window_size:
        return {
            "NTD": [0, 0],
            "RepeatRegion": [0, seq_len],
            "CTD": [seq_len, seq_len],
            "method": "fallback_short",
        }

    profiles = sliding_window_profile(seq, window_size, step)

    if not profiles:
        return {
            "NTD": [0, 0],
            "RepeatRegion": [0, seq_len],
            "CTD": [seq_len, seq_len],
            "method": "fallback_short",
        }

    # 计算组合评分: 蛛丝富集度高 & 熵低 → 得分高 → 重复区
    max_entropy = math.log2(20)  # 理论最大值 ≈ 4.32
    scores: list[tuple[int, float]] = []
    for pos, ent, enrich in profiles:
        norm_ent = ent / max_entropy
        score = enrich - norm_ent
        scores.append((pos, score))

    # 动态阈值：中位数与 0 的较大值
    all_scores = sorted(s for _, s in scores)
    median_score = all_scores[len(all_scores) // 2]
    threshold = max(median_score, 0.0)

    # 从 N 端扫描：第一个进入"重复区"的窗口
    ntd_end = 0
    for pos, score in scores:
        if score > threshold:
            ntd_end = pos
            break

    # 从 C 端扫描：最后一个处于"重复区"的窗口
    ctd_start = seq_len
    for pos, score in reversed(scores):
        if score > threshold:
            ctd_start = min(pos + window_size, seq_len)
            break

    # 边界修正
    ntd_end = max(0, ntd_end)
    ctd_start = min(seq_len, ctd_start)

    if ntd_end >= ctd_start:
        # 退化：整体视为 central_region（Augustus 碎片常见）
        return {
            "NTD": [0, 0],
            "RepeatRegion": [0, seq_len],
            "CTD": [seq_len, seq_len],
            "method": "fallback_ratio",
        }

    # 确保中央区至少占序列的 50%
    if (ctd_start - ntd_end) < seq_len * 0.5:
        # 退化保护：使用保守的 5%/90%/5%
        ntd_end = int(seq_len * 0.05)
        ctd_start = int(seq_len * 0.95)
        method = "fallback_ratio"
    else:
        method = "sliding_window"

    return {
        "NTD": [0, ntd_end],
        "RepeatRegion": [ntd_end, ctd_start],
        "CTD": [ctd_start, seq_len],
        "method": method,
    }


def detect_spidroin_motifs(
    seq: str,
    min_region_len: int = 200,
) -> dict[str, Any]:
    """
    多 Motif 组合检测：扫描序列中的典型蛛丝蛋白 Motif。

    用于 Validator 综合判定，不同于单纯的 GAPSQ 占比阈值。

    Parameters
    ----------
    seq : str
        氨基酸序列。
    min_region_len : int
        用于计算密度的最小区域长度。

    Returns
    -------
    dict
        {
            "motif_hits": {name: count, ...},
            "motif_types_found": int,       # 命中的 Motif 种类数
            "total_hits": int,              # 总命中次数
            "motif_density": float,         # 命中数 / 序列长度 * 1000
            "has_poly_A": bool,
            "has_gpg_family": bool,
            "has_ga_rich": bool,
        }
    """
    if not seq:
        return {
            "motif_hits": {},
            "motif_types_found": 0,
            "total_hits": 0,
            "motif_density": 0.0,
            "has_poly_A": False,
            "has_gpg_family": False,
            "has_ga_rich": False,
        }

    hits: dict[str, int] = {}
    for name, pattern in SPIDROIN_MOTIF_PATTERNS:
        count = 0
        start = 0
        while True:
            idx = seq.find(pattern, start)
            if idx == -1:
                break
            count += 1
            start = idx + 1
        if count > 0:
            hits[name] = count

    total_hits = sum(hits.values())
    density = total_hits / max(len(seq), 1) * 1000  # per 1000 aa

    has_poly_a = any(k.startswith("poly_A") for k in hits)
    has_gpg = any(k.startswith("GPG") or k.startswith("GPGXX") for k in hits)
    has_ga = any(k.startswith("GA_rich") or k.startswith("GAGAGS") for k in hits)

    return {
        "motif_hits": hits,
        "motif_types_found": len(hits),
        "total_hits": total_hits,
        "motif_density": round(density, 2),
        "has_poly_A": has_poly_a,
        "has_gpg_family": has_gpg,
        "has_ga_rich": has_ga,
    }


def has_low_entropy_region(
    seq: str,
    window_size: int = WINDOW_SIZE,
    step: int = STEP,
    entropy_threshold: float = 2.5,
    min_consecutive_windows: int = 3,
) -> tuple[bool, float]:
    """
    检测序列是否存在显著的低熵区域（重复区标志）。

    Parameters
    ----------
    seq : str
        氨基酸序列。
    window_size : int
        窗口大小。
    step : int
        步长。
    entropy_threshold : float
        低于此熵值视为低熵窗口。
    min_consecutive_windows : int
        连续低熵窗口数达到此值才认定存在低熵区。

    Returns
    -------
    tuple[bool, float]
        (是否存在低熵区, 最长连续低熵窗口数占总窗口数的比例)
    """
    if len(seq) < window_size:
        # 短序列：直接计算整体熵
        ent = shannon_entropy(seq)
        return ent < entropy_threshold, 1.0 if ent < entropy_threshold else 0.0

    profiles = sliding_window_profile(seq, window_size, step)
    if not profiles:
        return False, 0.0

    # 统计最长连续低熵窗口
    max_run = 0
    current_run = 0
    for _, ent, _ in profiles:
        if ent < entropy_threshold:
            current_run += 1
            max_run = max(max_run, current_run)
        else:
            current_run = 0

    ratio = max_run / len(profiles) if profiles else 0.0
    return max_run >= min_consecutive_windows, round(ratio, 4)
