#!/usr/bin/env python3
"""
SpidroinRepeatAgent — LangGraph 图定义
========================================
将蛛丝蛋白重复单元识别流程迁移至 LangGraph 框架。

当前已实现节点（10 个）：
- validator_node  : 蛛丝蛋白候选判定（多证据综合：富集度 + 低熵区 + Motif 组合）
- parser_node     : NTD / RepeatRegion / CTD 区域划分（滑窗扫描，Augustus 碎片鲁棒）
- kmer_discovery_node   : K-mer 周期发现器（路线 A）
- tandem_repeat_node    : 串联重复检测器（路线 B，自相关算法，与路线 A 并行）
- candidate_merge_node  : 候选合并引擎（双路 ±10% 匹配 + 分数叠加）
- rough_segmentation_node : 粗略切分节点（基于合并候选锚点的 Super-block 切分）
- boundary_refinement_node : 边界精修节点（局部滑动窗口 + Motif 评分微调边界）
- repeat_typing_node : 聚类分型节点（贪心聚类 → Subtype 共识序列 + 架构字符串）
- evidence_scoring_node : 证据评分节点（四维启发式打分 → 全局/单元级置信度）
- export_report_node : 导出节点（FASTA + JSON 资产输出，含置信度）

图本身只处理**单条序列**的执行逻辑。
批量处理请在图外部构建循环。
"""

from __future__ import annotations

import json
import logging
import operator
import os
import sys
from typing import Annotated, Any, NotRequired, TypedDict

import numpy as np

from langgraph.graph import END, StateGraph
from report_html import generate_html_report

# 本地模块
from kmer_tool import kmer_period_discovery, get_kmer_positions
from region_tools import (
    shannon_entropy,
    spidroin_enrichment,
    sliding_window_profile,
    parse_regions,
    detect_spidroin_motifs,
    has_low_entropy_region,
    SPIDROIN_AA_SET,
)

logger = logging.getLogger(__name__)

# ============================================================
# 0. 错误码常量
# ============================================================

class AgentError:
    """标准化错误/警告码，格式为 E/W + 三位数字 + 下划线 + 名称。"""
    VALIDATOR_REJECTED          = "E001_VALIDATOR_REJECTED"
    NO_PERIOD_DETECTED          = "E002_NO_PERIOD_DETECTED"
    CENTRAL_REGION_TOO_SHORT    = "E003_CENTRAL_REGION_TOO_SHORT"
    FALLBACK_RATIO_USED         = "W001_FALLBACK_RATIO_USED"
    HIGH_LENGTH_VARIABILITY     = "W002_HIGH_CV"
    HARMONIC_AMBIGUITY          = "W003_HARMONIC_AMBIGUITY"


# ============================================================
# 1. AgentState 定义
# ============================================================

class AgentState(TypedDict):
    """LangGraph 全局状态，流经所有节点。"""

    # 基本信息
    sequence_id: str
    full_sequence: str

    # Phase 1: Validator 输出
    is_spidroin: bool
    validation_evidence: dict  # {enrichment, entropy_mean, motif_summary, ...}

    # Phase 1: Parser 输出
    central_region: dict   # {"start": int, "end": int, "seq": str}
    ntd_region: dict       # {"start": int, "end": int}
    ctd_region: dict       # {"start": int, "end": int}
    region_confidence: dict  # {"method": str, "ntd": str, "ctd": str, "repeat": str}
    region_method: NotRequired[str]

    # Phase 2: K-mer 周期发现器输出
    kmer_candidates: list  # [{period, score, harmonic_support, ...}, ...]
    kmer_top_motifs: list  # [{kmer, count, k, n_positions}, ...] 高频 Motif 供锚点提取

    # Phase 2: 串联重复检测器输出
    tandem_candidates: list  # [{period, score, autocorrelation, source:["tandem"], ...}]

    # Phase 2: Dotplot 第三路发现输出
    dotplot_candidates: list  # [{period, score, source:["dotplot"], ...}]

    # Phase 2: 候选合并输出
    merged_candidates: list  # [{period, score, source:["kmer","tandem"], ...}]

    # Phase 2: 粗略切分输出
    rough_units: list  # [{start, end, type, seq}, ...] 初步候选重复单元
    anchor_motif_info: dict  # {"motif": str, "positions": [int, ...]} 锚点 Motif 及其位置
    refinement_window: NotRequired[int]

    # Phase 3: 边界精修输出
    refined_units: list  # [{start, end, type, seq}, ...] 精修后的重复单元

    # Phase 3: 聚类分型输出
    repeat_types: dict  # {"subtypes": {"A": "seq...", ...}, "architecture": "A-A-B-..."}
    typing_skipped: NotRequired[bool]

    # Phase 4: 证据评分输出
    unit_confidences: list   # [{unit_id, confidence, reason}, ...]
    global_confidence: dict  # {level, scores: {area, discovery, unit, biology}}
    routing_decisions: NotRequired[Annotated[list, operator.add]]

    # 跨节点追加的错误信息（Reducer: operator.add，防止覆盖）
    errors: Annotated[list, operator.add]


# ============================================================
# 2. 节点函数
# ============================================================

def validator_node(state: AgentState) -> dict[str, Any]:
    """
    Spidroin Validator（蛛丝蛋白候选判定）。

    综合三路证据进行布尔判定：
    1. 序列长度 ≥ 200 aa
    2. 蛛丝特征氨基酸 (GAPSQY) 富集度 ≥ 35%
    3. 滑窗低熵区存在性（连续 ≥ 3 个窗口 Shannon 熵 < 2.5）
    4. 多 Motif 组合检测（poly-A / GGX / GPGXX / GA-rich 至少命中 2 类）

    判定规则：
    - 长度不足 200 → 直接拦截
    - 富集度 ≥ 35% 且 (低熵区存在 或 motif_types ≥ 2) → is_spidroin = True
    - 否则 → is_spidroin = False
    """
    seq = state.get("full_sequence", "")
    seq_id = state.get("sequence_id", "unknown")

    logger.info("[Validator] 开始验证序列 %s (长度=%d)", seq_id, len(seq))

    # ---- 证据收集 ----
    evidence: dict[str, Any] = {
        "seq_length": len(seq),
        "enrichment": 0.0,
        "entropy_mean": 0.0,
        "has_low_entropy_region": False,
        "low_entropy_ratio": 0.0,
        "motif_summary": {},
        "verdict_reasons": [],
    }

    # 长度门槛（Augustus 碎片可能较短，放宽至 200）
    if not seq or len(seq) < 200:
        evidence["verdict_reasons"].append(f"长度不足 200 aa ({len(seq)})")
        logger.warning("[Validator] 序列 %s 长度 %d < 200 aa，拦截",
                        seq_id, len(seq))
        return {
            "is_spidroin": False,
            "validation_evidence": evidence,
            "errors": [f"{AgentError.VALIDATOR_REJECTED}: 序列 {seq_id} 长度 {len(seq)} < 200 aa，拦截"],
        }

    # 证据 1：蛛丝特征氨基酸富集度
    enrichment = spidroin_enrichment(seq)
    evidence["enrichment"] = round(enrichment, 4)

    # 证据 2：滑窗低熵区检测
    has_low_ent, low_ent_ratio = has_low_entropy_region(seq)
    evidence["has_low_entropy_region"] = has_low_ent
    evidence["low_entropy_ratio"] = low_ent_ratio

    # 证据 3：整体平均熵
    profiles = sliding_window_profile(seq)
    if profiles:
        mean_ent = sum(e for _, e, _ in profiles) / len(profiles)
        evidence["entropy_mean"] = round(mean_ent, 4)

    # 证据 4：多 Motif 组合检测
    motif_result = detect_spidroin_motifs(seq)
    evidence["motif_summary"] = motif_result

    # ---- 综合判定 ----
    reasons: list[str] = []

    # 条件 A：富集度门槛
    enrichment_pass = enrichment >= 0.35
    if not enrichment_pass:
        reasons.append(f"GAPSQY 富集度 {enrichment:.1%} < 35%")

    # 条件 B：低熵区 或 motif 多样性
    motif_types = motif_result["motif_types_found"]
    structural_pass = has_low_ent or motif_types >= 2
    if not structural_pass:
        reasons.append(f"无显著低熵区且 motif 种类 {motif_types} < 2")

    is_spidroin = enrichment_pass and structural_pass
    evidence["verdict_reasons"] = reasons if reasons else ["通过所有检查"]

    if is_spidroin:
        logger.info("[Validator] 序列 %s → 蛛丝蛋白候选 "
                     "(enrichment=%.1f%%, low_entropy=%s, motif_types=%d)",
                     seq_id, enrichment * 100, has_low_ent, motif_types)
    else:
        logger.info("[Validator] 序列 %s → 拦截: %s",
                     seq_id, "; ".join(reasons))

    return {
        "is_spidroin": is_spidroin,
        "validation_evidence": evidence,
        "errors": [],
    }


def parser_node(state: AgentState) -> dict[str, Any]:
    """
    Region Parser（区域划分）。

    调用 region_tools.parse_regions 执行真实的滑窗扫描，
    动态定位 NTD、中央区和 CTD 的边界。

    对 Augustus 碎片化序列的鲁棒处理：
    - 序列过短 / 无头无尾 → 整体识别为 central_region
    - parse_regions 内部已处理退化情况
    """
    seq = state.get("full_sequence", "")
    seq_id = state.get("sequence_id", "unknown")

    logger.info("[Parser] 开始区域划分：%s (长度=%d)", seq_id, len(seq))

    if not seq:
        return {
            "central_region": {"start": 0, "end": 0, "seq": ""},
            "ntd_region": {"start": 0, "end": 0},
            "ctd_region": {"start": 0, "end": 0},
            "region_confidence": {"method": "empty", "ntd": "none",
                                   "ctd": "none", "repeat": "none"},
            "errors": [f"Parser: 序列 {seq_id} 为空"],
        }

    # 调用真实的滑窗区域划分
    regions = parse_regions(seq)
    method = regions.get("method", "unknown")

    ntd_start, ntd_end = regions["NTD"]
    rep_start, rep_end = regions["RepeatRegion"]
    ctd_start, ctd_end = regions["CTD"]

    # 安全边界修正（防止 Augustus 碎片越界）
    seq_len = len(seq)
    rep_start = max(0, min(rep_start, seq_len))
    rep_end = max(rep_start, min(rep_end, seq_len))
    ntd_end = max(0, min(ntd_end, seq_len))
    ctd_start = max(0, min(ctd_start, seq_len))

    repeat_seq = seq[rep_start:rep_end]

    # 生成区域置信度
    is_fragment = (method != "sliding_window")
    ntd_len = ntd_end - ntd_start
    ctd_len = ctd_end - ctd_start

    region_confidence = {
        "method": method,
        "ntd": "none" if ntd_len == 0 else ("low" if is_fragment else "medium"),
        "ctd": "none" if ctd_len == 0 else ("low" if is_fragment else "medium"),
        "repeat": "high" if method == "sliding_window" else "medium",
        "is_fragment": is_fragment,
    }

    logger.info("[Parser] %s: NTD=[%d,%d] Repeat=[%d,%d](len=%d) CTD=[%d,%d] "
                 "method=%s fragment=%s",
                 seq_id, ntd_start, ntd_end, rep_start, rep_end,
                 len(repeat_seq), ctd_start, ctd_end, method, is_fragment)

    return {
        "central_region": {
            "start": rep_start,
            "end": rep_end,
            "seq": repeat_seq,
        },
        "ntd_region": {"start": ntd_start, "end": ntd_end},
        "ctd_region": {"start": ctd_start, "end": ctd_end},
        "region_confidence": region_confidence,
        "region_method": method,
        "errors": [],
    }


def parser_dispatch_node(state: AgentState) -> dict[str, Any]:
    """记录 parser 后正常并行路径的路由决策。"""
    central = state.get("central_region", {})
    seq_len = len(central.get("seq", ""))
    method = state.get("region_confidence", {}).get("method", "")
    return {
        "routing_decisions": [{
            "node": "route_after_parser",
            "decision": "full_path",
            "reason": f"len={seq_len}, method={method}",
        }],
        "errors": [],
    }


def shortcircuit_discovery_node(state: AgentState) -> dict[str, Any]:
    """为极短 fallback_ratio 片段预填充发现阶段空结果，并记录简化路径。"""
    central = state.get("central_region", {})
    seq_len = len(central.get("seq", ""))
    method = state.get("region_confidence", {}).get("method", "")
    return {
        "merged_candidates": [],
        "kmer_candidates": [],
        "tandem_candidates": [],
        "kmer_top_motifs": [],
        "routing_decisions": [{
            "node": "route_after_parser",
            "decision": "simplified_path",
            "reason": f"len={seq_len}, method={method}",
        }],
        "errors": [],
    }


def parser_unanalyzable_node(state: AgentState) -> dict[str, Any]:
    """记录 parser 后中央区过短、直接导出的决策。"""
    central = state.get("central_region", {})
    seq_len = len(central.get("seq", ""))
    method = state.get("region_confidence", {}).get("method", "")
    return {
        "routing_decisions": [{
            "node": "route_after_parser",
            "decision": "export_unanalyzable",
            "reason": f"len={seq_len}, method={method}",
        }],
        "errors": [f"{AgentError.CENTRAL_REGION_TOO_SHORT}: central region too short for analysis (len={seq_len})"],
        "refined_units": state.get("refined_units", []),
        "repeat_types": state.get("repeat_types", {}),
        "unit_confidences": state.get("unit_confidences", []),
        "global_confidence": state.get("global_confidence", {}),
    }


def kmer_discovery_node(state: AgentState) -> dict[str, Any]:
    """
    K-mer 周期发现器（路线 A 核心节点）。

    安全读取 state 中的 central_region['seq']，
    调用 kmer_tool.kmer_period_discovery 进行分析。
    """
    seq_id = state.get("sequence_id", "unknown")
    central_region = state.get("central_region", {})

    # 安全读取中央区序列
    if not central_region or not central_region.get("seq"):
        error_msg = f"KmerDiscovery: 序列 {seq_id} 的 central_region 为空，无法分析"
        logger.error("[KmerDiscovery] %s", error_msg)
        return {
            "kmer_candidates": [],
            "kmer_top_motifs": [],
            "errors": [error_msg],
        }

    repeat_seq = central_region["seq"]
    logger.info("[KmerDiscovery] 开始 K-mer 周期发现：%s (中央区长度=%d)",
                 seq_id, len(repeat_seq))

    try:
        result = kmer_period_discovery(repeat_seq)
    except Exception as e:
        error_msg = f"KmerDiscovery: 序列 {seq_id} K-mer 分析异常: {e}"
        logger.error("[KmerDiscovery] %s", error_msg)
        return {
            "kmer_candidates": [],
            "kmer_top_motifs": [],
            "errors": [error_msg],
        }

    # 将候选周期写入 state
    candidates = result.get("candidate_periods", [])
    best = result.get("best_period")

    if best:
        logger.info("[KmerDiscovery] 序列 %s 最佳候选周期: %d", seq_id, best)
    else:
        logger.warning("[KmerDiscovery] 序列 %s 未发现显著候选周期", seq_id)

    # 将完整结果附在 candidates 列表中，供下游节点使用
    kmer_candidates = []
    for cand in candidates:
        kmer_candidates.append({
            "period": cand["period"],
            "score": cand["score"],
            "harmonic_support": cand["harmonic_support"],
            "peak_count": cand["peak_count"],
        })

    errors = []
    if result.get("error"):
        errors.append(f"KmerDiscovery: {result['error']}")

    # 保存高频 Motif 信息供下游锚点提取使用
    top_motifs = result.get("high_freq_kmers", [])

    return {
        "kmer_candidates": kmer_candidates,
        "kmer_top_motifs": top_motifs,
        "errors": errors,
    }


# ---- 串联重复检测辅助函数 ----

def _tandem_autocorrelation(seq: str,
                            min_period: int = 20,
                            max_period: int = 500) -> list[dict]:
    """
    基于氨基酸字符自相关的轻量级串联重复检测。

    算法原理
    ─────────
    对于每个候选周期 p，计算位移自相关值：
        AC(p) = Σ [seq[i] == seq[i+p]] / (n - p)
    真正的串联重复会在正确周期处产生显著超出背景的自相关峰值。

    得分映射（目标区间 5.0 ~ 15.0）
    ──────────────────────────────
        excess = AC(p) - background    （超出背景的幅度）
        n_copies = len(seq) / p         （理论重复拷贝数）
        score = clamp(excess × n_copies, 0, 15)

    典型值示例：
        excess=0.10, copies=30 → score=3.0  （中偏弱）
        excess=0.20, copies=30 → score=6.0  （中偏强）
        excess=0.30, copies=30 → score=9.0  （强）
        excess=0.50, copies=30 → score=15.0 （极强，封顶）

    使用 numpy 向量化字符比较，10000 aa 序列 < 1 秒。
    """
    n = len(seq)
    max_period = min(max_period, n // 2)

    if n < min_period * 2:
        return []

    # 将序列转为 numpy 字节数组以加速向量化比较
    seq_arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)

    # 自适应步长：短序列用精细步长，长序列用粗步长
    if n <= 3000:
        period_step = 1
    elif n <= 8000:
        period_step = 2
    else:
        period_step = 3

    # Phase 1: 扫描所有候选周期的自相关值
    periods = list(range(min_period, max_period + 1, period_step))
    ac_values: dict[int, float] = {}

    for p in periods:
        total = n - p
        if total <= 0:
            break
        # numpy 向量化字符比较
        matches = int(np.sum(seq_arr[:total] == seq_arr[p:p + total]))
        ac_values[p] = matches / total

    if not ac_values:
        return []

    # Phase 2: 自适应背景估计
    # 蛛丝蛋白组成偏性高（GAPSQY 占 50%+），随机自相关背景约 0.10~0.20
    # 用全部自相关值的中位数作为鲁棒背景估计
    all_ac = sorted(ac_values.values())
    median_bg = all_ac[len(all_ac) // 2]

    # Phase 3: 峰值检测（局部极大值 & 显著高于背景）
    # 峰值阈值：至少超出背景 3 个百分点
    peak_threshold = median_bg + 0.03
    periods_sorted = sorted(ac_values.keys())

    candidates: list[dict] = []
    neighborhood = 3  # 局部极大值检查邻域半径

    for idx, p in enumerate(periods_sorted):
        val = ac_values[p]
        if val <= peak_threshold:
            continue

        # 局部极大值检查：在 ±neighborhood 步长范围内是最大值
        is_peak = True
        for j in range(max(0, idx - neighborhood),
                       min(len(periods_sorted), idx + neighborhood + 1)):
            if j != idx and ac_values[periods_sorted[j]] > val:
                is_peak = False
                break

        if not is_peak:
            continue

        n_copies = n / p
        excess = val - median_bg  # 超出背景的幅度

        # 得分映射：excess × n_copies，封顶 15.0
        raw_score = excess * n_copies
        score = min(15.0, max(0.0, raw_score))

        candidates.append({
            "period": p,
            "score": round(score, 4),
            "autocorrelation": round(val, 4),
            "background": round(median_bg, 4),
            "excess": round(excess, 4),
            "n_copies": round(n_copies, 1),
            "source": ["tandem"],
        })

    # Phase 4: 谐波标记
    # 如果候选 p2 ≈ k × p1（k 为整数）且 p1 得分更高，标记 p2 为谐波
    for c in candidates:
        c["is_harmonic"] = False
    for i, c in enumerate(candidates):
        for j, other in enumerate(candidates):
            if i == j or c["is_harmonic"]:
                continue
            if other["score"] > c["score"]:
                ratio = c["period"] / other["period"]
                rounded = round(ratio)
                if rounded >= 2 and abs(ratio - rounded) < 0.1:
                    c["is_harmonic"] = True
                    break

    # 按分数降序排列，返回 Top 10
    candidates.sort(key=lambda x: x["score"], reverse=True)
    return candidates[:10]


def tandem_repeat_node(state: AgentState) -> dict[str, Any]:
    """
    串联重复检测节点（路线 B）— 自相关周期发现器。

    与 kmer_discovery_node（路线 A）并行执行，提供独立的周期证据。
    基于氨基酸字符自相关算法，检测序列内部的串联重复模式。

    输入：central_region["seq"]
    输出：tandem_candidates（带 source=["tandem"] 标签）
    """
    seq_id = state.get("sequence_id", "unknown")
    central_region = state.get("central_region", {})

    repeat_seq = central_region.get("seq", "")

    logger.info("[TandemRepeat] 开始串联重复检测：%s (中央区长度=%d)",
                 seq_id, len(repeat_seq))

    if not repeat_seq or len(repeat_seq) < 40:
        logger.warning("[TandemRepeat] %s: 中央区过短 (%d aa)，跳过检测",
                        seq_id, len(repeat_seq))
        return {
            "tandem_candidates": [],
            "errors": [],
        }

    try:
        # 动态确定搜索范围：最小周期 20，最大周期为序列长度的 1/3（至少 3 拷贝）
        max_p = min(500, len(repeat_seq) // 3)
        candidates = _tandem_autocorrelation(repeat_seq, min_period=20,
                                             max_period=max(max_p, 30))
    except Exception as e:
        error_msg = f"TandemRepeat: 序列 {seq_id} 自相关分析异常: {e}"
        logger.error("[TandemRepeat] %s", error_msg)
        return {
            "tandem_candidates": [],
            "errors": [error_msg],
        }

    if candidates:
        best = candidates[0]
        logger.info("[TandemRepeat] %s: 最佳候选周期 %d (score=%.2f, "
                     "AC=%.3f, bg=%.3f, excess=%.3f, copies=%.0f)",
                     seq_id, best["period"], best["score"],
                     best["autocorrelation"], best["background"],
                     best["excess"], best["n_copies"])
    else:
        logger.warning("[TandemRepeat] %s: 未检测到显著串联重复", seq_id)

    return {
        "tandem_candidates": candidates,
        "errors": [],
    }


_MIN_PERIOD_NOISE_GATE = 25  # D-05: 低于此值的周期视为噪声，除非双路强支持

def _merge_harmonics(candidates: list[dict]) -> list[dict]:
    """整数倍谐波折叠（P1-4 修订版）：P_large = k × P_small 时，P_large 为谐波，降权它。

    - P_small 得分 ≥ P_large（P_small 拷贝更多，更可能是基频）:
        P_large 标为谐波，将其 50% 分数折叠到 P_small
    - P_large 得分更高（真实长周期候选）:
        P_small 标为子谐波，将其 50% 分数折叠到 P_large
    """
    for c in candidates:
        c.setdefault("is_harmonic", False)

    for i, c_small in enumerate(candidates):
        for j, c_large in enumerate(candidates):
            if i == j or c_small["is_harmonic"] or c_large["is_harmonic"]:
                continue
            p_s = c_small["period"]
            p_l = c_large["period"]
            if p_l <= p_s:
                continue
            ratio = p_l / p_s
            k = round(ratio)
            if k >= 2 and abs(ratio - k) / k < 0.10:
                if c_small["score"] >= c_large["score"]:
                    # P_small 是基频，P_large 是高阶谐波 → 降权 P_large
                    transfer = c_large["score"] * 0.50
                    c_small["score"] = round(min(30.0, c_small["score"] + transfer), 4)
                    c_large["score"] = round(c_large["score"] * 0.30, 4)
                    c_large["is_harmonic"] = True
                    logger.info("[CandidateMerge] 谐波折叠: P=%d(谐波)→P=%d(基频) (k=%d), 转移%.2f分",
                                p_l, p_s, k, transfer)
                else:
                    # P_large 得分更高，可能是真实长周期 → 降权 P_small
                    transfer = c_small["score"] * 0.50
                    c_large["score"] = round(min(30.0, c_large["score"] + transfer), 4)
                    c_small["score"] = round(c_small["score"] * 0.30, 4)
                    c_small["is_harmonic"] = True
                    logger.info("[CandidateMerge] 谐波折叠: P=%d(子谐波)→P=%d(长周期) (k=%d), 转移%.2f分",
                                p_s, p_l, k, transfer)
    return candidates

def _filter_noise_periods(candidates: list[dict], min_period: int = _MIN_PERIOD_NOISE_GATE) -> list[dict]:
    """短周期噪声过滤（D-05）"""
    filtered: list[dict] = []
    for c in candidates:
        if c["period"] >= min_period:
            filtered.append(c)
        elif set(c.get("source", [])) >= {"kmer", "tandem"} and c["score"] > 5.0:
            filtered.append(c)
            logger.debug("[CandidateMerge] 短周期 P=%d 保留", c["period"])
    return filtered

def _dotplot_period_discovery(seq: str,
                               min_period: int = 20,
                               max_period: int = 500,
                               k: int = 5) -> list[dict]:
    """
    基于 k-mer 匹配的对角线累积法发现周期（Dotplot 第三路）。

    算法：
    1. 构建序列所有 k-mer 的位置索引
    2. 对每个 k-mer 的所有位置对 (i, j)，计算 offset=j-i 并累积
    3. offset_counts 即为"对角线累积直方图"，峰值 = 候选周期
    4. 局部极大值检测（±5 邻域）+ 2σ 阈值过滤
    """
    from collections import defaultdict

    n = len(seq)
    if n < min_period * 3:
        return []
    max_period = min(max_period, n // 3)
    if max_period < min_period:
        return []

    kmer_positions: dict[str, list[int]] = defaultdict(list)
    for i in range(n - k + 1):
        kmer_positions[seq[i:i + k]].append(i)

    _MAX_PAIRS_PER_KMER = 150
    offset_counts = np.zeros(max_period + 1, dtype=np.float32)
    for positions in kmer_positions.values():
        if len(positions) < 2:
            continue
        pos_sample = positions if len(positions) <= _MAX_PAIRS_PER_KMER else positions[:_MAX_PAIRS_PER_KMER]
        for a in range(len(pos_sample)):
            for b in range(a + 1, len(pos_sample)):
                offset = pos_sample[b] - pos_sample[a]
                if min_period <= offset <= max_period:
                    offset_counts[offset] += 1

    total_kmers = max(n - k + 1, 1)
    offset_counts /= total_kmers

    region = offset_counts[min_period:max_period + 1]
    mean_val = float(np.mean(region))
    std_val = float(np.std(region))
    threshold = mean_val + 2.0 * std_val

    candidates: list[dict] = []
    for p in range(min_period, max_period + 1):
        if offset_counts[p] <= threshold:
            continue
        lo = max(min_period, p - 5)
        hi = min(max_period, p + 5)
        if float(offset_counts[p]) == float(np.max(offset_counts[lo:hi + 1])):
            score = min(float(offset_counts[p]) * 10.0, 15.0)
            candidates.append({"period": p, "score": round(score, 4), "source": ["dotplot"]})

    candidates.sort(key=lambda x: x["score"], reverse=True)
    return candidates[:10]


def dotplot_discovery_node(state: AgentState) -> dict[str, Any]:
    """第三路独立发现节点：基于对角线累积法的 Dotplot 周期检测。"""
    seq_id = state.get("sequence_id", "unknown")
    central = state.get("central_region", {}) or {}
    central_seq = central.get("seq", "") or ""

    logger.info("[Dotplot] 开始 Dotplot 周期发现：%s (中央区长度=%d)", seq_id, len(central_seq))

    if len(central_seq) < 60:
        return {
            "dotplot_candidates": [],
            "errors": [f"dotplot: central_seq too short ({len(central_seq)} aa)"],
        }

    seq_for_dotplot = (central_seq[:1500] + central_seq[-1500:]
                       if len(central_seq) > 3000 else central_seq)
    try:
        candidates = _dotplot_period_discovery(seq_for_dotplot)
    except Exception as e:
        return {"dotplot_candidates": [], "errors": [f"dotplot_discovery error: {e}"]}

    if candidates:
        logger.info("[Dotplot] %s: Top-1 period=%d, score=%.2f",
                    seq_id, candidates[0]["period"], candidates[0]["score"])
    else:
        logger.info("[Dotplot] %s: 未检测到显著对角线峰值", seq_id)

    return {"dotplot_candidates": candidates, "errors": []}


def candidate_merge_node(state: AgentState) -> dict[str, Any]:
    """
    候选合并引擎（Candidate Merge Engine）。
    """
    seq_id = state.get("sequence_id", "unknown")
    kmer_candidates = state.get("kmer_candidates", [])
    tandem_candidates = state.get("tandem_candidates", [])

    logger.info("[CandidateMerge] 开始合并：%s (kmer=%d, tandem=%d)",
                 seq_id, len(kmer_candidates), len(tandem_candidates))

    merged: list[dict] = []
    used_tandem: set[int] = set()

    for kc in kmer_candidates:
        p_kmer = kc["period"]
        matched = False
        for ti, tc in enumerate(tandem_candidates):
            if ti in used_tandem:
                continue
            p_tandem = tc["period"]
            max_p = max(p_kmer, p_tandem, 1)
            if abs(p_kmer - p_tandem) / max_p <= 0.10:
                combined_score = kc["score"] + tc["score"]
                merged.append({
                    "period": p_kmer,
                    "score": round(combined_score, 4),
                    "source": ["kmer", "tandem"],
                    "kmer_score": round(kc["score"], 4),
                    "tandem_score": round(tc["score"], 4),
                    "harmonic_support": kc.get("harmonic_support", 0),
                    "is_harmonic": False,
                })
                used_tandem.add(ti)
                matched = True
                break
        if not matched:
            merged.append({
                "period": p_kmer,
                "score": round(kc["score"], 4),
                "source": ["kmer"],
                "kmer_score": round(kc["score"], 4),
                "tandem_score": 0.0,
                "harmonic_support": kc.get("harmonic_support", 0),
                "is_harmonic": False,
            })

    for ti, tc in enumerate(tandem_candidates):
        if ti not in used_tandem:
            merged.append({
                "period": tc["period"],
                "score": round(tc["score"], 4),
                "source": ["tandem"],
                "kmer_score": 0.0,
                "tandem_score": round(tc["score"], 4),
                "harmonic_support": 0,
                "is_harmonic": False,
            })

    # P1-4 & D-05: 谐波合并与噪声过滤
    merged = _merge_harmonics(merged)
    merged = _filter_noise_periods(merged)

    merged.sort(key=lambda x: x["score"], reverse=True)
    merged = merged[:5]

    # ---- 第三路：Dotplot 候选合并 ----
    dotplot_candidates = state.get("dotplot_candidates", []) or []
    if dotplot_candidates:
        logger.info("[CandidateMerge] %s: 合并 dotplot 路候选 (%d 个)", seq_id, len(dotplot_candidates))
        used_dotplot: set[int] = set()
        for mc in merged:
            p_m = mc["period"]
            for di, dc in enumerate(dotplot_candidates):
                if di in used_dotplot:
                    continue
                p_d = dc["period"]
                max_p = max(p_m, p_d, 1)
                if abs(p_m - p_d) / max_p <= 0.10:
                    dot_score = dc.get("score", 0.0)
                    mc["dotplot_score"] = round(dot_score, 4)
                    three_way = set(mc.get("source", [])) >= {"kmer", "tandem"}
                    bonus = 1.2 if three_way else 1.0
                    mc["score"] = round(min(30.0, (mc["score"] + dot_score) * bonus), 4)
                    mc["source"] = sorted(set(mc.get("source", [])) | {"dotplot"})
                    used_dotplot.add(di)
                    break
        for di, dc in enumerate(dotplot_candidates):
            if di not in used_dotplot:
                merged.append({
                    "period": dc["period"],
                    "score": round(dc["score"], 4),
                    "source": ["dotplot"],
                    "kmer_score": 0.0,
                    "tandem_score": 0.0,
                    "dotplot_score": round(dc["score"], 4),
                    "harmonic_support": 0,
                    "is_harmonic": False,
                })
        merged.sort(key=lambda x: x["score"], reverse=True)
        merged = merged[:5]

    if merged:
        best = merged[0]
        logger.info("[CandidateMerge] %s: Top-1 period=%d, score=%.2f, source=%s, harmonic=%s",
                     seq_id, best["period"], best["score"], best["source"], best.get("is_harmonic", False))

    return {
        "merged_candidates": merged,
        "errors": [],
    }


# ---- 全局 Motif 特征库（单例配置）----
# 统一蜘蛛丝 + 家蚕丝素的 Motif 识别，供粗切分锚点选择与边界精修共用
GLOBAL_MOTIF_CONFIG: dict[str, list[tuple[str, float]]] = {
    # ── 蜘蛛丝：晶体区（Poly-A / Poly-GA）──
    "spider_crystal": [
        ("AAAAAA", 2.5),
        ("AAAA", 2.0),
        ("GAGAGA", 2.0),
        ("GAG", 1.5),
        ("AAG", 1.5),
        ("GAA", 1.5),
    ],
    # ── 蜘蛛丝：无定形区 ──
    "spider_amorphous": [
        ("GPGQQ", 2.0),
        ("GPG", 1.8),
        ("GPGXX", 1.5),
        ("QQGPG", 1.8),
        ("QQ", 1.3),
        ("GGX", 1.2),
    ],
    # ── 家蚕丝素重链 (Fib-H)：晶体区 ──
    "bombyx_crystal": [
        ("GAGAGS", 3.0),
        ("GAGAGY", 2.8),
        ("GAGSGAG", 2.8),
        ("GAGAG", 2.5),
        ("GAGYGA", 2.5),
        ("GAGAGV", 2.5),
        ("GAAGAS", 2.0),
    ],
    # ── 家蚕丝素：非晶区 ──
    "bombyx_amorphous": [
        ("TGSSGFGPY", 2.0),
        ("GAGAGVGAAS", 1.8),
        ("GAAS", 1.5),
        ("AAAAAAA", 1.5),
    ],
}

# 合并所有类别为扁平列表（供快速遍历）
_ALL_MOTIF_PATTERNS: list[tuple[str, float]] = []
for _cat_patterns in GLOBAL_MOTIF_CONFIG.values():
    _ALL_MOTIF_PATTERNS.extend(_cat_patterns)

# 典型丝蛋白重复区氨基酸集合（蜘蛛丝 + 家蚕共用）
_SILK_AA_SET = set("AGPQSY")


def _bio_weight(kmer: str) -> float:
    """
    计算一个 K-mer 的生物学权重。

    规则：
    1. 包含 GLOBAL_MOTIF_CONFIG 中任意典型 Motif 子串 → 加权（取最高匹配）
    2. 富含 poly-A 或 GA 交替 → 额外加权（晶体区边界标志）
    3. 全部由丝蛋白特征氨基酸组成 → 轻微加权
    """
    weight = 1.0

    # 规则 1：典型 Motif 子串匹配（遍历统一库，取最高 bonus）
    best_bonus = 0.0
    for pattern, bonus in _ALL_MOTIF_PATTERNS:
        if pattern in kmer:
            best_bonus = max(best_bonus, bonus)
    weight += best_bonus

    # 规则 2：poly-A 富集（连续 A 越长权重越高）
    max_a_run = 0
    current_a = 0
    for ch in kmer:
        if ch == "A":
            current_a += 1
            max_a_run = max(max_a_run, current_a)
        else:
            current_a = 0
    if max_a_run >= 3:
        weight += 0.5 * (max_a_run - 2)

    # 规则 3：全丝蛋白特征氨基酸
    if all(ch in _SILK_AA_SET for ch in kmer):
        weight += 0.3

    return weight


def _select_anchor_motif(sequence: str,
                         top_motifs: list[dict],
                         period: int) -> str:
    """
    从高频 Motif 列表中选择最适合做锚点的 Motif。

    综合评分 = 频次接近度 × 生物学权重

    策略：
    1. 生物学权重：富含 poly-A / GPG / QQ 等蛛丝特征的 K-mer 获得加权
    2. 频次接近度：出现次数接近 seq_len / P（约 1 次/单元）的得分更高
    3. k 值偏好：优先 k=4~8（特异性与鲁棒性平衡）

    目标：锚点对齐到晶体区/无定形区的自然物理边界。
    """
    if not top_motifs:
        return ""

    expected_count = len(sequence) / period if period > 0 else 1
    if expected_count < 1:
        expected_count = 1

    # 过滤 k=4~8
    candidates = [m for m in top_motifs if 4 <= m.get("k", 0) <= 8]
    if not candidates:
        candidates = [m for m in top_motifs if 3 <= m.get("k", 0) <= 10]
    if not candidates:
        candidates = top_motifs[:5]
    if not candidates:
        return ""

    # 综合评分
    scored = []
    for m in candidates:
        kmer = m["kmer"]
        count = m.get("count", 0)

        # 频次接近度：越接近 expected_count 越好，用高斯核衰减
        freq_score = 1.0 / (1.0 + abs(count - expected_count) / max(expected_count, 1))

        # 生物学权重
        bio_w = _bio_weight(kmer)

        # k 值偏好：k=5~7 最佳
        k = m.get("k", 4)
        k_bonus = 1.0 + 0.1 * max(0, 3 - abs(k - 6))

        final_score = freq_score * bio_w * k_bonus
        scored.append((m, final_score))

    scored.sort(key=lambda x: x[1], reverse=True)

    best = scored[0][0]
    logger.info("[AnchorSelect] 最佳锚点: '%s' (bio_w=%.2f, count=%d, expected=%.0f)",
                 best["kmer"], _bio_weight(best["kmer"]),
                 best.get("count", 0), expected_count)
    return best["kmer"]


def _check_gap_composition(seq_segment: str,
                           anchor_motif: str,
                           spidroin_threshold: float = 0.4) -> dict[str, Any]:
    """
    对一段间隙序列进行生物学成分审查，判定是"脱靶漏切"还是"自然 Spacer"。

    返回：
        {
            "has_motif": bool,        # 间隙内是否包含锚点 Motif
            "spidroin_ratio": float,  # AGPQSY 氨基酸占比
            "is_spacer": bool,        # 综合判定：是否为自然 Spacer
        }
    """
    if not seq_segment:
        return {"has_motif": False, "spidroin_ratio": 0.0, "is_spacer": True}

    has_motif = anchor_motif in seq_segment

    spidroin_count = sum(1 for ch in seq_segment if ch in _SILK_AA_SET)
    spidroin_ratio = spidroin_count / len(seq_segment) if seq_segment else 0.0

    # 判定逻辑：
    # - 包含锚点 Motif → 不是 Spacer（是脱靶漏切）
    # - 蛛丝氨基酸占比低于阈值 → 是 Spacer（成分偏离重复区）
    # - 蛛丝氨基酸占比高但无锚点 → 可能是变异重复区，保守地不切（标为 spacer）
    if has_motif:
        is_spacer = False
    elif spidroin_ratio < spidroin_threshold:
        is_spacer = True
    else:
        # 高蛛丝含量但无锚点：进一步检查是否有任何典型短 Motif
        crystal_patterns = (GLOBAL_MOTIF_CONFIG["spider_crystal"]
                           + GLOBAL_MOTIF_CONFIG["bombyx_crystal"])
        has_any_typical = any(
            pat in seq_segment
            for pat, _ in crystal_patterns
        )
        # 如果连典型短 Motif 都没有，判定为 Spacer
        is_spacer = not has_any_typical

    return {
        "has_motif": has_motif,
        "spidroin_ratio": round(spidroin_ratio, 4),
        "is_spacer": is_spacer,
    }


def _build_anchors_with_types(raw_positions: list[int],
                              period: int,
                              sequence: str,
                              anchor_motif: str,
                              tolerance: float = 0.2
                              ) -> list[dict[str, Any]]:
    """
    对原始锚点列表进行弹性插值与 Spacer 识别。

    替代旧版 _interpolate_anchors：废除刚性 "> 1.5P 必须插值" 规则，
    改为对大间隙进行生物学成分审查后再决定操作。

    返回：[{"start": int, "end": int, "type": str}, ...]
        type: "repeat_unit" 或 "spacer"
    """
    if not raw_positions:
        return []

    seq_length = len(sequence)
    sorted_pos = sorted(set(raw_positions))

    # ---- Phase A: 去重 & 去近邻（< 0.5P 的冗余锚点）----
    filtered: list[int] = [sorted_pos[0]]
    for i in range(1, len(sorted_pos)):
        if sorted_pos[i] - filtered[-1] >= period * 0.5:
            filtered.append(sorted_pos[i])
    sorted_pos = filtered

    # ---- Phase B: 处理序列开头（第一个锚点前的区域）----
    segments: list[dict[str, Any]] = []

    if sorted_pos[0] > period * 0.5:
        head_seq = sequence[:sorted_pos[0]]
        comp = _check_gap_composition(head_seq, anchor_motif)
        if comp["is_spacer"]:
            segments.append({
                "start": 0, "end": sorted_pos[0], "type": "spacer",
            })
        else:
            # 从 0 开始按 P 步长插值
            pos = 0
            while pos + period <= sorted_pos[0]:
                segments.append({
                    "start": pos, "end": pos + period, "type": "repeat_unit",
                })
                pos += period
            if pos < sorted_pos[0]:
                segments.append({
                    "start": pos, "end": sorted_pos[0], "type": "repeat_unit",
                })

    # ---- Phase C: 遍历相邻锚点对 ----
    p_low = period * (1 - tolerance)
    p_high = period * (1 + tolerance)

    for i in range(len(sorted_pos)):
        if i + 1 < len(sorted_pos):
            a_start = sorted_pos[i]
            a_end = sorted_pos[i + 1]
        else:
            a_start = sorted_pos[i]
            a_end = seq_length

        gap = a_end - a_start

        if gap <= 0:
            continue

        if gap <= p_high:
            # 正常范围或略短：直接作为一个 repeat_unit
            segments.append({
                "start": a_start, "end": a_end, "type": "repeat_unit",
            })

        elif gap > p_high:
            # 大间隙：进行生物学成分审查
            gap_seq = sequence[a_start:a_end]
            comp = _check_gap_composition(gap_seq, anchor_motif)

            if comp["is_spacer"]:
                # 自然 Spacer：严禁强行等分，整体保留
                segments.append({
                    "start": a_start, "end": a_end, "type": "spacer",
                })
                logger.info("[RoughSeg] Spacer 识别: [%d,%d] len=%d, "
                            "spidroin_ratio=%.2f, has_motif=%s",
                            a_start, a_end, gap,
                            comp["spidroin_ratio"], comp["has_motif"])
            else:
                # 脱靶漏切：按 P 步长插值
                pos = a_start
                while pos + period <= a_end:
                    seg_end = min(pos + period, a_end)
                    segments.append({
                        "start": pos, "end": seg_end, "type": "repeat_unit",
                    })
                    pos += period
                # 残余段
                if pos < a_end:
                    residual = a_end - pos
                    if residual < period * 0.3 and segments:
                        # 过短碎片并入前一段
                        segments[-1]["end"] = a_end
                    else:
                        segments.append({
                            "start": pos, "end": a_end, "type": "repeat_unit",
                        })

    return segments


def _biological_validity_check(rough_units: list[dict],
                               period: int,
                               seq_id: str) -> list[str]:
    """
    生物学漏洞审查：统计切分结果的异常指标，生成警告信息。
    """
    warnings: list[str] = []
    if not rough_units:
        return warnings

    n_repeat = sum(1 for u in rough_units if u["type"] == "repeat_unit")
    n_spacer = sum(1 for u in rough_units if u["type"] == "spacer")
    total = len(rough_units)

    spacer_ratio = n_spacer / total if total > 0 else 0
    repeat_lengths = [len(u["seq"]) for u in rough_units if u["type"] == "repeat_unit"]

    # 检查 1：Spacer 占比过高
    if spacer_ratio > 0.2:
        warnings.append(
            f"BioCheck [{seq_id}]: High spacer ratio detected "
            f"({n_spacer}/{total}={spacer_ratio:.0%}), "
            f"possible complex architecture or non-canonical spidroin"
        )

    # 检查 2：repeat_unit 长度变异系数过大
    if len(repeat_lengths) >= 3:
        mean_len = np.mean(repeat_lengths)
        std_len = np.std(repeat_lengths)
        cv = std_len / mean_len if mean_len > 0 else 0
        if cv > 0.3:
            warnings.append(
                f"BioCheck [{seq_id}]: High length variability in repeat units "
                f"(CV={cv:.2f}, mean={mean_len:.0f}±{std_len:.0f}), "
                f"possible heterogeneous repeat architecture"
            )

    # 检查 3：极端长度单元
    if repeat_lengths:
        outliers = [l for l in repeat_lengths if l > period * 2.0 or l < period * 0.3]
        if len(outliers) > len(repeat_lengths) * 0.15:
            warnings.append(
                f"BioCheck [{seq_id}]: {len(outliers)}/{len(repeat_lengths)} "
                f"repeat units have extreme lengths (>2P or <0.3P), "
                f"anchor motif may not align with true repeat boundary"
            )

    return warnings


def rough_segmentation_node(state: AgentState) -> dict[str, Any]:
    """
    粗略切分节点（Rough Segmentation）— v2 生物学先验版。

    核心改进（相比 v1）：
    1. 锚点选择引入生物学权重，优先对齐到晶体区/无定形区自然边界
    2. 废除刚性 ">1.5P 必须插值" 规则，改为成分审查决定插值或标记 Spacer
    3. rough_units 新增 type 字段（"repeat_unit" | "spacer"）
    4. 内置生物学漏洞审查机制
    """
    seq_id = state.get("sequence_id", "unknown")
    central_region = state.get("central_region", {})
    # 优先读取合并后的候选，回退到 kmer 单路候选（向后兼容）
    merged_candidates = state.get("merged_candidates", [])
    period_candidates = merged_candidates if merged_candidates else state.get("kmer_candidates", [])
    kmer_top_motifs = state.get("kmer_top_motifs", [])

    repeat_seq = central_region.get("seq", "")
    region_start = central_region.get("start", 0)

    logger.info("[RoughSeg] 开始粗略切分：%s", seq_id)

    if not repeat_seq:
        return {
            "rough_units": [],
            "errors": [f"RoughSegmentation: 序列 {seq_id} 中央区为空"],
        }

    # 状态检查：无候选周期 → 整段作为单一 unit
    if not period_candidates:
        logger.warning("[RoughSeg] %s: 无候选周期，整段回退", seq_id)
        return {
            "rough_units": [{
                "start": region_start,
                "end": region_start + len(repeat_seq),
                "type": "repeat_unit",
                "seq": repeat_seq,
            }],
            "errors": [f"RoughSegmentation: 序列 {seq_id} 无候选周期，回退为整段"],
        }

    # Step 1: 提取最佳周期 P（来自 merged 或 kmer 候选的首位）
    P = period_candidates[0]["period"]
    logger.info("[RoughSeg] 使用周期 P=%d", P)

    # Step 2: 选择锚点 Motif（生物学加权）
    anchor_motif = _select_anchor_motif(repeat_seq, kmer_top_motifs, P)

    if not anchor_motif:
        # 无法选择锚点，按等步长切分
        logger.warning("[RoughSeg] %s: 无合适锚点 Motif，使用等步长 P=%d 切分", seq_id, P)
        segments = []
        pos = 0
        while pos + P <= len(repeat_seq):
            segments.append({"start": pos, "end": pos + P, "type": "repeat_unit"})
            pos += P
        if pos < len(repeat_seq):
            segments.append({"start": pos, "end": len(repeat_seq), "type": "repeat_unit"})
    else:
        logger.info("[RoughSeg] 选定锚点 Motif: '%s'", anchor_motif)

        # Step 3: 定位硬锚点
        raw_positions = get_kmer_positions(repeat_seq, anchor_motif)
        logger.info("[RoughSeg] 找到 %d 个硬锚点位置", len(raw_positions))

        if len(raw_positions) < 2:
            logger.warning("[RoughSeg] %s: 锚点不足 (<2)，使用等步长切分", seq_id)
            segments = []
            pos = 0
            while pos + P <= len(repeat_seq):
                segments.append({"start": pos, "end": pos + P, "type": "repeat_unit"})
                pos += P
            if pos < len(repeat_seq):
                segments.append({"start": pos, "end": len(repeat_seq), "type": "repeat_unit"})
        else:
            # Step 4: 弹性插值 + Spacer 识别
            segments = _build_anchors_with_types(
                raw_positions, P, repeat_seq, anchor_motif
            )

    # Step 5: 坐标映射（局部坐标 → 全局坐标）+ 填充 seq + 合并碎片
    rough_units: list[dict[str, Any]] = []
    for seg in segments:
        s = seg["start"]
        e = seg["end"]
        unit_len = e - s
        if unit_len <= 0:
            continue

        # 过短的尾部碎片（< 0.3P）并入前一个 unit
        if (unit_len < P * 0.3
                and seg["type"] == "repeat_unit"
                and rough_units
                and rough_units[-1]["type"] == "repeat_unit"):
            prev = rough_units[-1]
            prev_s = prev["start"] - region_start
            prev["end"] = region_start + e
            prev["seq"] = repeat_seq[prev_s:e]
            continue

        rough_units.append({
            "start": region_start + s,
            "end": region_start + e,
            "type": seg["type"],
            "seq": repeat_seq[s:e],
        })

    # Step 6: 生物学漏洞审查
    bio_warnings = _biological_validity_check(rough_units, P, seq_id)
    for w in bio_warnings:
        logger.warning("[RoughSeg] %s", w)

    n_repeat = sum(1 for u in rough_units if u["type"] == "repeat_unit")
    n_spacer = sum(1 for u in rough_units if u["type"] == "spacer")
    logger.info("[RoughSeg] %s: repeat_unit=%d, spacer=%d (P=%d, anchor='%s')",
                 seq_id, n_repeat, n_spacer, P,
                 anchor_motif if anchor_motif else "equal-step")

    # 将锚点 Motif 信息存入状态，供下游 evidence_scoring_node 使用
    anchor_info: dict[str, Any] = {}
    if anchor_motif:
        anchor_info = {
            "motif": anchor_motif,
            "positions": [region_start + p for p in raw_positions],
        }

    return {
        "rough_units": rough_units,
        "anchor_motif_info": anchor_info,
        "errors": bio_warnings,
    }


# ---- 边界精修：Motif 边界特征库（从 GLOBAL_MOTIF_CONFIG 派生）----
# 基础 = GLOBAL_MOTIF_CONFIG 全部条目（权重提升 0.5 用于边界对齐偏好）
# 额外 = 精修专用短 pattern（子 motif 级别，仅在边界滑动窗口中生效）
_BOUNDARY_MOTIF_LIBRARY: list[tuple[str, float]] = [
    (pat, w + 0.5) for pat, w in _ALL_MOTIF_PATTERNS
] + [
    # 精修专用额外 pattern
    ("AAAAA", 2.5),
    ("GAGA", 2.0),
]

# 边界精修默认参数
_REFINE_WINDOW = 15       # 滑动窗口半径（氨基酸残基）
_REFINE_ALPHA = 1.0       # Motif 锚定权重
_REFINE_BETA = 0.5        # 长度惩罚权重
_REFINE_GAMMA = 0.3       # 一致性得分权重


def _motif_boundary_score(sequence: str, pos: int) -> float:
    """
    计算序列中某位置作为边界点的 Motif 锚定得分。

    检测 pos 左右是否紧邻已知 Motif 的首尾边缘：
    - pos 恰好是某 Motif 的结束位置（前一个 unit 以 Motif 结尾）
    - pos 恰好是某 Motif 的起始位置（后一个 unit 以 Motif 开头）
    """
    score = 0.0
    seq_len = len(sequence)

    for pattern, weight in _BOUNDARY_MOTIF_LIBRARY:
        plen = len(pattern)

        # 检查：pattern 结束于 pos（即 sequence[pos-plen:pos] == pattern）
        if pos >= plen:
            if sequence[pos - plen:pos] == pattern:
                score = max(score, weight)

        # 检查：pattern 起始于 pos（即 sequence[pos:pos+plen] == pattern）
        if pos + plen <= seq_len:
            if sequence[pos:pos + plen] == pattern:
                score = max(score, weight)

    return score


def _length_penalty_score(unit_len: int, period: int) -> float:
    """
    长度惩罚：新边界导致的单元长度距离最佳周期 P 有多远。
    返回 0~1，越接近 P 得分越高。
    """
    if period <= 0:
        return 0.5
    deviation = abs(unit_len - period) / period
    return max(0.0, 1.0 - deviation)


def _composition_similarity(seq_a: str, seq_b: str) -> float:
    """
    一致性得分：两段序列的氨基酸组成相似度（余弦相似度的简化版）。
    比较末尾/开头 20 个残基的氨基酸频率向量。
    """
    window = 20
    tail_a = seq_a[-window:] if len(seq_a) >= window else seq_a
    head_b = seq_b[:window] if len(seq_b) >= window else seq_b

    if not tail_a or not head_b:
        return 0.5

    # 统计氨基酸频率
    aa_set = set(tail_a + head_b)
    vec_a = {aa: tail_a.count(aa) / len(tail_a) for aa in aa_set}
    vec_b = {aa: head_b.count(aa) / len(head_b) for aa in aa_set}

    # 余弦相似度
    dot = sum(vec_a.get(aa, 0) * vec_b.get(aa, 0) for aa in aa_set)
    norm_a = sum(v ** 2 for v in vec_a.values()) ** 0.5
    norm_b = sum(v ** 2 for v in vec_b.values()) ** 0.5

    if norm_a == 0 or norm_b == 0:
        return 0.0
    return dot / (norm_a * norm_b)


def _refine_boundary(full_seq: str,
                     left_start: int,
                     current_boundary: int,
                     right_end: int,
                     period: int,
                     window: int = _REFINE_WINDOW) -> tuple[int, float]:
    """
    在 [current_boundary - window, current_boundary + window] 范围内
    滑动寻找最优边界点。

    返回：(best_pos, best_score)
    """
    seq_len = len(full_seq)
    search_lo = max(left_start + 1, current_boundary - window)
    search_hi = min(right_end - 1, current_boundary + window)

    if search_lo >= search_hi:
        return current_boundary, 0.0

    best_pos = current_boundary
    best_score = -float("inf")

    for pos in range(search_lo, search_hi + 1):
        # Motif 锚定得分
        m_score = _motif_boundary_score(full_seq, pos)

        # 长度惩罚（左侧单元）
        left_len = pos - left_start
        l_score = _length_penalty_score(left_len, period)

        # 长度惩罚（右侧单元）
        right_len = right_end - pos
        r_score = _length_penalty_score(right_len, period)

        # 一致性得分
        left_seq = full_seq[left_start:pos]
        right_seq = full_seq[pos:right_end]
        c_score = _composition_similarity(left_seq, right_seq)

        total = (_REFINE_ALPHA * m_score
                 + _REFINE_BETA * (l_score + r_score) / 2.0
                 + _REFINE_GAMMA * c_score)

        if total > best_score:
            best_score = total
            best_pos = pos

    return best_pos, best_score


def _dp_boundary_refinement(full_seq: str, units_local: list[dict], period: int) -> list[dict]:
    """DP 全局边界优化 (P1-1)."""
    repeat_idx = [i for i, u in enumerate(units_local) if u.get("type") == "repeat_unit"]
    if len(repeat_idx) < 2 or period <= 0: return units_local

    blk_s = units_local[repeat_idx[0]]["start_local"]
    blk_e = units_local[repeat_idx[-1]]["end_local"]
    L = blk_e - blk_s
    if L <= 0: return units_local

    min_u = max(int(period * 0.5), 5)
    max_u = int(period * 1.5) + 1
    NEG_INF = float("-inf")
    dp = [NEG_INF] * (L + 1)
    prev = [-1] * (L + 1)
    dp[0] = 0.0

    for ep in range(min_u, L + 1):
        for sp in range(max(0, ep - max_u), ep - min_u + 1):
            if dp[sp] == NEG_INF: continue
            m = _motif_boundary_score(full_seq, blk_s + sp)
            l = _length_penalty_score(ep - sp, period)
            ls = full_seq[max(0, blk_s + sp - 20):blk_s + sp]
            rs = full_seq[blk_s + ep:blk_s + ep + 20]
            c = _composition_similarity(ls, rs) if ls and rs else 0.5
            s = _REFINE_ALPHA * m + _REFINE_BETA * l + _REFINE_GAMMA * c
            if dp[sp] + s > dp[ep]:
                dp[ep] = dp[sp] + s
                prev[ep] = sp

    bds = []
    pos = L
    while pos > 0:
        if prev[pos] < 0: break
        bds.append(blk_s + prev[pos])
        pos = prev[pos]
    bds.reverse()
    bds.append(blk_e)

    if len(bds) < 2: return units_local
    segs = list(zip(bds[:-1], bds[1:]))
    si = iter(segs)
    res = []
    for u in units_local:
        if u.get("type") == "spacer": res.append(u)
        else:
            try: s_loc, e_loc = next(si); res.append({"start_local": s_loc, "end_local": e_loc, "type": "repeat_unit"})
            except StopIteration: res.append(u)
    return res

def boundary_refinement_node(state: AgentState) -> dict[str, Any]:
    """
    边界精修节点（Boundary Refinement）。

    在 rough_units 的坐标基础上，利用局部滑动窗口微调相邻
    repeat_unit 之间的边界，消除切分毛刺。
    若贪心调整比例 > 50%，切换 DP 全局优化 (P1-1)。
    """
    seq_id = state.get("sequence_id", "unknown")
    central_region = state.get("central_region", {})
    rough_units = state.get("rough_units", [])
    kmer_candidates = state.get("kmer_candidates", [])
    refine_window = state.get("refinement_window", _REFINE_WINDOW)

    full_seq = central_region.get("seq", "")
    region_start = central_region.get("start", 0)

    logger.info("[BoundaryRefine] 开始边界精修：%s (%d 个粗略单元, window=%d)",
                 seq_id, len(rough_units), refine_window)

    if not rough_units or not full_seq:
        return {
            "refined_units": rough_units[:],
            "errors": [],
        }

    # 获取最佳周期 P
    merged_candidates = state.get("merged_candidates", [])
    if merged_candidates:
        P = merged_candidates[0]["period"]
    elif kmer_candidates:
        P = kmer_candidates[0]["period"]
    else:
        P = 0

    # 转为局部坐标以便在 full_seq 上操作
    units = []
    for u in rough_units:
        units.append({
            "start_local": u["start"] - region_start,
            "end_local": u["end"] - region_start,
            "type": u.get("type", "repeat_unit"),
        })

    # 收集需要精修的边界（相邻 repeat_unit 对之间的交界点）
    n_adjusted = 0
    total_shift = 0

    for i in range(len(units) - 1):
        left = units[i]
        right = units[i + 1]

        # Spacer 保护：任一侧为 spacer 则跳过
        if left["type"] == "spacer" or right["type"] == "spacer":
            continue

        current_boundary = left["end_local"]  # == right["start_local"]

        # 安全检查：边界应重合
        if current_boundary != right["start_local"]:
            continue

        # 在窗口内寻找最优边界
        best_pos, best_score = _refine_boundary(
            full_seq,
            left["start_local"],
            current_boundary,
            right["end_local"],
            P,
            window=refine_window,
        )

        if best_pos != current_boundary:
            shift = best_pos - current_boundary
            left["end_local"] = best_pos
            right["start_local"] = best_pos
            n_adjusted += 1
            total_shift += abs(shift)
            logger.debug("[BoundaryRefine] 边界 %d→%d (shift=%+d, score=%.3f)",
                         current_boundary, best_pos, shift, best_score)

    # 转回全局坐标 + 填充 seq
    refined_units: list[dict[str, Any]] = []
    for u in units:
        s = u["start_local"]
        e = u["end_local"]
        refined_units.append({
            "start": region_start + s,
            "end": region_start + e,
            "type": u["type"],
            "seq": full_seq[s:e],
        })

    avg_shift = total_shift / n_adjusted if n_adjusted > 0 else 0.0

    # P1-1: 若贪心调整比例 > 50%，触发 DP 全局优化
    n_pairs = len(units) - 1
    greedy_ratio = n_adjusted / n_pairs if n_pairs > 0 else 0.0
    if greedy_ratio > 0.50 and n_pairs >= 3:
        logger.info("[BoundaryRefine] %s: 贪心调整比例 %.0f%% > 50%%，触发 DP 全局优化", seq_id, greedy_ratio * 100)
        dp_units = _dp_boundary_refinement(full_seq, units, P)
        refined_units = []
        for u in dp_units:
            refined_units.append({
                "start": region_start + u["start_local"],
                "end": region_start + u["end_local"],
                "type": u["type"],
                "seq": full_seq[u["start_local"]:u["end_local"]]
            })
        logger.info("[BoundaryRefine] %s: DP 全局优化完成，%d 个单元", seq_id, len(refined_units))
    else:
        logger.info("[BoundaryRefine] %s: 精修完成，调整 %d/%d 个边界，平均偏移 %.1f aa",
                     seq_id, n_adjusted, n_pairs, avg_shift)

    return {
        "refined_units": refined_units,
        "errors": [],
    }


def merge_to_rough_node(state: AgentState) -> dict[str, Any]:
    """记录 merge 后标准粗切路径。"""
    merged = state.get("merged_candidates", [])
    kmer = state.get("kmer_candidates", [])
    top = merged[0] if merged else (kmer[0] if kmer else {})
    return {
        "routing_decisions": [{
            "node": "route_after_merge",
            "decision": "rough_segmentation",
            "reason": f"top_score={top.get('score', 0)}, top_period={top.get('period', 0)}",
        }],
        "errors": [],
    }


def merge_to_wide_node(state: AgentState) -> dict[str, Any]:
    """记录 merge 后长周期宽窗口路径，并注入精修窗口覆盖。"""
    merged = state.get("merged_candidates", [])
    kmer = state.get("kmer_candidates", [])
    top = merged[0] if merged else (kmer[0] if kmer else {})
    return {
        "refinement_window": 30,
        "routing_decisions": [{
            "node": "route_after_merge",
            "decision": "rough_segmentation_wide",
            "reason": f"top_score={top.get('score', 0)}, top_period={top.get('period', 0)}",
        }],
        "errors": [],
    }


def no_period_fallback_node(state: AgentState) -> dict[str, Any]:
    """两路无显著周期时，将整个中央区回退为单一 repeat unit。"""
    central = state.get("central_region", {})
    repeat_seq = central.get("seq", "")
    region_start = central.get("start", 0)
    merged = state.get("merged_candidates", [])
    kmer = state.get("kmer_candidates", [])
    top = merged[0] if merged else (kmer[0] if kmer else {})
    rough_units = []
    if repeat_seq:
        rough_units = [{
            "start": region_start,
            "end": region_start + len(repeat_seq),
            "type": "repeat_unit",
            "seq": repeat_seq,
        }]
    return {
        "rough_units": rough_units,
        "routing_decisions": [{
            "node": "route_after_merge",
            "decision": "no_period_fallback",
            "reason": f"top_score={top.get('score', 0)}, top_period={top.get('period', 0)}",
        }],
        "errors": [f"{AgentError.NO_PERIOD_DETECTED}: merged_candidates empty after merge, fallback to single unit"],

    }


def pre_typing_check_node(state: AgentState) -> dict[str, Any]:
    """在 typing 前检查单元数量与异质性，并写入 typing_skipped / warnings。"""
    refined = state.get("refined_units", [])
    repeat_units = [u for u in refined if u.get("type") == "repeat_unit"]
    errors: list[str] = []
    typing_skipped = len(repeat_units) < 2

    if len(repeat_units) >= 2:
        lengths = [len(u.get("seq", "")) for u in repeat_units]
        mean_l = sum(lengths) / len(lengths) if lengths else 0
        if mean_l > 0 and len(lengths) >= 2:
            cv = (sum((l - mean_l) ** 2 for l in lengths) / len(lengths)) ** 0.5 / mean_l
        else:
            cv = 0.0
        if cv > 0.35:
            errors.append(f"{AgentError.HIGH_LENGTH_VARIABILITY}: heterogeneous repeat units (CV={cv:.2f})")
    return {
        "typing_skipped": typing_skipped,
        "errors": errors,
    }


# ---- 聚类分型辅助函数 ----

def _aa_freq_vector(seq: str) -> dict[str, float]:
    """计算序列的氨基酸频率向量。"""
    if not seq:
        return {}
    counts: dict[str, int] = {}
    for ch in seq:
        counts[ch] = counts.get(ch, 0) + 1
    total = len(seq)
    return {aa: c / total for aa, c in counts.items()}


def _cosine_similarity(vec_a: dict[str, float],
                       vec_b: dict[str, float]) -> float:
    """两个稀疏频率向量的余弦相似度。"""
    keys = set(vec_a) | set(vec_b)
    if not keys:
        return 0.0
    dot = sum(vec_a.get(k, 0) * vec_b.get(k, 0) for k in keys)
    norm_a = sum(v ** 2 for v in vec_a.values()) ** 0.5
    norm_b = sum(v ** 2 for v in vec_b.values()) ** 0.5
    if norm_a == 0 or norm_b == 0:
        return 0.0
    return dot / (norm_a * norm_b)


def _pairwise_dist(seqs: list[str], fvecs: list[dict]) -> list[list[float]]:
    """距离矩阵 = 0.7*(1-cosine) + 0.3*len_diff_ratio (P1-3)."""
    n = len(seqs)
    d = [[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            cd = 1.0 - _cosine_similarity(fvecs[i], fvecs[j])
            li, lj = len(seqs[i]), len(seqs[j])
            ld = abs(li-lj) / max(li, lj, 1)
            d[i][j] = d[j][i] = 0.7*cd + 0.3*ld
    return d

def _upgma(dist: list[list[float]], threshold: float = 0.15) -> list[int]:
    """纯 Python UPGMA 层次聚类，返回 label 列表 (P1-3)."""
    n = len(dist)
    if n <= 1: return list(range(n))
    cl = [[i] for i in range(n)]; ad = [r[:] for r in dist]; act = list(range(n))
    while len(act) > 1:
        bd, ma, mb = float("inf"), -1, -1
        for a in act:
            for b in act:
                if b > a and ad[a][b] < bd: bd, ma, mb = ad[a][b], a, b
        if bd > threshold: break
        sa, sb = len(cl[ma]), len(cl[mb])
        for c in act:
            if c in (ma, mb): continue
            nv = (ad[ma][c]*sa + ad[mb][c]*sb) / (sa+sb)
            ad[ma][c] = ad[c][ma] = nv
        cl[ma].extend(cl[mb]); act.remove(mb)
    res = [0]*n
    for ci, ai in enumerate(act):
        for m in cl[ai]: res[m] = ci
    return res

def _msa_cons(seqs: list[str]) -> str:
    """简易 profile-based MSA 共识（P1-3）."""
    if not seqs: return ""
    if len(seqs) == 1: return seqs[0]
    ls = [len(s) for s in seqs]; ml = sum(ls)/len(ls)
    rl = len(seqs[min(range(len(seqs)), key=lambda i: abs(ls[i]-ml))])
    al = [(s[:rl] if len(s)>=rl else s+"-"*(rl-len(s))) for s in seqs]
    c = []
    for p in range(rl):
        cn: dict[str, int] = {}
        for a in al: cn[a[p]] = cn.get(a[p],0)+1
        b = max(cn, key=lambda x: cn[x])
        if b != "-": c.append(b)
    return "".join(c)

def _hierarchical_cluster(units: list[dict[str, Any]], threshold: float = 0.15) -> tuple[dict[str, list[int]], dict[str, str]]:
    """层次聚类(UPGMA) + MSA 共识 (P1-3)."""
    ridx = [i for i, u in enumerate(units) if u.get("type") == "repeat_unit"]
    if not ridx: return {}, {}
    seqs = [units[i]["seq"] for i in ridx]
    fvecs = [_aa_freq_vector(s) for s in seqs]
    d = _pairwise_dist(seqs, fvecs); raw = _upgma(d, threshold)
    grp: dict[int, list[int]] = {}
    for li, lb in enumerate(raw): grp.setdefault(lb, []).append(li)
    sg = sorted(grp.items(), key=lambda kv: len(kv[1]), reverse=True)
    cl, cs = {}, {}
    for rk, (_, lis) in enumerate(sg):
        lb = chr(ord("A")+rk) if rk < 26 else f"T{rk}"
        cl[lb] = [ridx[l] for l in lis]
        cs[lb] = _msa_cons([seqs[l] for l in lis])
    return cl, cs

def _greedy_cluster(units: list[dict[str, Any]],
                    sim_threshold: float = 0.85,
                    len_ratio_threshold: float = 0.10,
                    ) -> tuple[dict[str, list[int]], dict[str, str]]:
    """
    贪心聚类：将 repeat_unit 按氨基酸组成相似度和长度差异归类。

    返回：
        clusters: {"A": [idx0, idx2, ...], "B": [idx1, ...], ...}
        consensus: {"A": "representative_seq", "B": "...", ...}
    """
    # 只对 repeat_unit 聚类
    repeat_indices = [i for i, u in enumerate(units)
                      if u.get("type") == "repeat_unit"]

    if not repeat_indices:
        return {}, {}

    # 预计算频率向量
    freq_vectors = {}
    for idx in repeat_indices:
        freq_vectors[idx] = _aa_freq_vector(units[idx]["seq"])

    # 贪心分配
    clusters: dict[str, list[int]] = {}
    cluster_reps: dict[str, int] = {}  # cluster_label → representative index
    label_counter = 0

    for idx in repeat_indices:
        seq_len = len(units[idx]["seq"])
        assigned = False

        for label, rep_idx in cluster_reps.items():
            rep_len = len(units[rep_idx]["seq"])
            # 长度差异检查
            if rep_len == 0:
                continue
            len_diff = abs(seq_len - rep_len) / max(seq_len, rep_len)
            if len_diff > len_ratio_threshold:
                continue
            # 组成相似度检查
            sim = _cosine_similarity(freq_vectors[idx], freq_vectors[rep_idx])
            if sim >= sim_threshold:
                clusters[label].append(idx)
                assigned = True
                break

        if not assigned:
            label = chr(ord("A") + label_counter) if label_counter < 26 else f"T{label_counter}"
            label_counter += 1
            clusters[label] = [idx]
            cluster_reps[label] = idx

    # 提取共识序列（取簇内最接近平均长度的序列作为代表）
    consensus: dict[str, str] = {}
    for label, indices in clusters.items():
        lengths = [len(units[i]["seq"]) for i in indices]
        mean_len = sum(lengths) / len(lengths)
        best_idx = min(indices, key=lambda i: abs(len(units[i]["seq"]) - mean_len))
        consensus[label] = units[best_idx]["seq"]

    return clusters, consensus


def _classify_architecture(arch_str: str, subtype_counts: dict) -> tuple[str, str]:
    """
    识别重复架构模式，返回 (arch_type, description)。

    类型：
      LINEAR               单一亚型全程
      ALTERNATING          两种亚型规律交替
      DOMINANT_WITH_VARIANT 一种亚型 > 70%，其余为少量变体
      REGIONAL             某亚型集中分布在序列前/后 1/3
      COMPLEX              不符合以上任何模式
    """
    tokens = [t.strip() for t in arch_str.split("-") if t.strip()]
    repeat_tokens = [t for t in tokens if t != "spacer"]

    if not repeat_tokens:
        return "COMPLEX", "No classifiable repeat pattern"

    unique_types = set(repeat_tokens)
    dominant = max(subtype_counts, key=lambda k: subtype_counts[k]) if subtype_counts else None
    dominant_ratio = subtype_counts.get(dominant, 0) / max(len(repeat_tokens), 1)

    if len(unique_types) == 1:
        return "LINEAR", f"Single repeat type ({dominant}) throughout"

    if dominant_ratio > 0.70:
        variants = unique_types - {dominant}
        return (
            "DOMINANT_WITH_VARIANT",
            f"Predominantly {dominant} ({dominant_ratio:.0%}) with minor variants: {', '.join(sorted(variants))}",
        )

    if len(unique_types) == 2:
        runs: list[tuple[str, int]] = []
        cur, cnt = repeat_tokens[0], 1
        for t in repeat_tokens[1:]:
            if t == cur:
                cnt += 1
            else:
                runs.append((cur, cnt))
                cur, cnt = t, 1
        runs.append((cur, cnt))
        run_lengths = [r[1] for r in runs]
        if len(run_lengths) >= 4:
            mean_rl = sum(run_lengths) / len(run_lengths)
            cv_rl = (sum((r - mean_rl) ** 2 for r in run_lengths) / len(run_lengths)) ** 0.5 / max(mean_rl, 1)
            if cv_rl < 0.3:
                a, b = sorted(unique_types)
                return (
                    "ALTERNATING",
                    f"Regular alternation between {a} and {b} (run CV={cv_rl:.2f})",
                )

    n = len(repeat_tokens)
    for stype in sorted(unique_types):
        positions = [i for i, t in enumerate(repeat_tokens) if t == stype]
        if not positions:
            continue
        mean_pos = sum(positions) / len(positions)
        if mean_pos < n * 0.35:
            return "REGIONAL", f"Type {stype} concentrated in the N-terminal repeat region"
        elif mean_pos > n * 0.65:
            return "REGIONAL", f"Type {stype} concentrated in the C-terminal repeat region"

    return "COMPLEX", f"Mixed architecture with {len(unique_types)} subtypes: {', '.join(sorted(unique_types))}"


def repeat_typing_node(state: AgentState) -> dict[str, Any]:
    """
    聚类分型节点（Repeat Typing）— MVP 贪心聚类。

    对 refined_units 中 type=="repeat_unit" 的序列进行贪心聚类：
    - 相似度 > 0.85 且长度差异 < 10% → 同一 Subtype
    - 提取各 Subtype 的代表序列作为 Consensus
    - 生成架构字符串 (Architecture)，如 "A-A-B-A-spacer-C"
    """
    seq_id = state.get("sequence_id", "unknown")
    refined_units = state.get("refined_units", [])

    logger.info("[RepeatTyping] 开始聚类分型：%s (%d 个精修单元)",
                 seq_id, len(refined_units))

    if not refined_units:
        return {
            "repeat_types": {"subtypes": {}, "architecture": ""},
            "errors": [],
        }

    # P1-3: UPGMA层次聚类 (n>=4) / 贪心fallback
    n_rep_cnt = sum(1 for u in refined_units if u.get("type") == "repeat_unit")
    if n_rep_cnt >= 4:
        clusters, consensus = _hierarchical_cluster(refined_units)
        logger.info("[RepeatTyping] %s: UPGMA 层次聚类, n_repeat=%d", seq_id, n_rep_cnt)
    else:
        clusters, consensus = _greedy_cluster(refined_units)
        logger.info("[RepeatTyping] %s: 贪心聚类 fallback, n_repeat=%d", seq_id, n_rep_cnt)

    # 构建 index → label 反查表
    idx_to_label: dict[int, str] = {}
    for label, indices in clusters.items():
        for idx in indices:
            idx_to_label[idx] = label

    # 生成架构字符串
    arch_parts = []
    for i, u in enumerate(refined_units):
        if u.get("type") == "spacer":
            arch_parts.append("spacer")
        else:
            arch_parts.append(idx_to_label.get(i, "?"))
    architecture = "-".join(arch_parts)

    # 统计各 subtype 数量
    subtype_counts = {label: len(indices) for label, indices in clusters.items()}

    logger.info("[RepeatTyping] %s: %d 个 Subtype 发现 %s, 架构长度=%d",
                 seq_id, len(clusters), dict(subtype_counts), len(arch_parts))

    arch_type, arch_desc = _classify_architecture(architecture, subtype_counts)
    logger.info("[RepeatTyping] %s: architecture_type=%s", seq_id, arch_type)

    return {
        "repeat_types": {
            "subtypes": consensus,
            "subtype_counts": subtype_counts,
            "architecture": architecture,
            "architecture_type": arch_type,
            "architecture_description": arch_desc,
        },
        "typing_skipped": False,
        "errors": [],
    }


def evidence_scoring_node(state: AgentState) -> dict[str, Any]:
    """
    Evidence Scoring（证据评分）节点 — 四维启发式打分。

    读取前序节点的计算结果，计算四维证据得分，生成：
    1. 全局置信度 (global_confidence)
    2. 单元级置信度 (unit_confidences)

    四维证据维度：
    ─────────────────────────────────────────────────────
    A. 区域层得分 (area)     : 基于 region_confidence 中 repeat 可靠性
    B. 重复发现得分 (discovery): 基于 kmer_candidates 最高周期得分
    C. 单元层得分 (unit)      : 基于 refined_units 长度变异系数 (CV)
    D. 生物学解释证据 (biology): poly-A 截断检测 + spacer 占比
    ─────────────────────────────────────────────────────

    加权综合规则：
    - 权重：A=0.2, B=0.3, C=0.3, D=0.2
    - 总分 >= 0.75 → "high"；0.5~0.75 → "medium"；< 0.5 → "low"

    纯 Python 启发式实现，不调用外部 API。
    """
    seq_id = state.get("sequence_id", "unknown")
    region_conf = state.get("region_confidence", {})
    # 优先读取合并后的候选（含双路叠加分数），回退到 kmer 单路
    merged_candidates = state.get("merged_candidates", [])
    discovery_candidates = merged_candidates if merged_candidates else state.get("kmer_candidates", [])
    refined_units = state.get("refined_units", [])
    central_region = state.get("central_region", {})
    anchor_motif_info = state.get("anchor_motif_info", {})

    logger.info("[EvidenceScoring] 开始证据评分：%s", seq_id)

    # ================================================================
    # A. 区域层得分 (Area Score)
    # ================================================================
    # repeat 可靠性：high → 1.0, medium → 0.5, 其他 → 0.2
    # fallback_ratio 惩罚：×0.5；其他 fragment：×0.8
    repeat_level = region_conf.get("repeat", "low")
    _area_map = {"high": 1.0, "medium": 0.5}
    area_score = _area_map.get(repeat_level, 0.2)
    method = region_conf.get("method", state.get("region_method", ""))
    region_penalty = 1.0
    if method == "fallback_ratio":
        area_score *= 0.5
        region_penalty = 0.5
    elif region_conf.get("is_fragment", False):
        area_score *= 0.8
        region_penalty = 0.8

    # ================================================================
    # B. 重复发现得分 (Discovery Score)
    # ================================================================
    # 取 merged_candidates（或 kmer_candidates）中最高 score
    # > 10.0 → 1.0（强周期）；5~10 → 0.6（中等）；< 5 → 0.2（弱）
    # 空列表 → 0.0
    if discovery_candidates:
        best_discovery_score = max(c.get("score", 0) for c in discovery_candidates)
        if best_discovery_score > 10.0:
            discovery_score = 1.0
        elif best_discovery_score >= 5.0:
            discovery_score = 0.6
        else:
            discovery_score = 0.2
    else:
        discovery_score = 0.0

    # ================================================================
    # C. 单元层得分 (Unit Score)
    # ================================================================
    # 提取 repeat_unit 类型的长度，计算变异系数 CV = std / mean
    # CV < 0.1 → 1.0；0.1~0.25 → 0.6；>= 0.25 或单元数 < 2 → 0.2
    rep_units = [u for u in refined_units if u.get("type") == "repeat_unit"]
    rep_lengths = [len(u.get("seq", "")) for u in rep_units]

    if len(rep_lengths) >= 2:
        mean_len = sum(rep_lengths) / len(rep_lengths)
        if mean_len > 0:
            variance = sum((l - mean_len) ** 2 for l in rep_lengths) / len(rep_lengths)
            std_len = variance ** 0.5
            cv = std_len / mean_len
        else:
            cv = 1.0  # 退化情况
        if cv < 0.1:
            unit_score = 1.0
        elif cv < 0.25:
            unit_score = 0.6
        else:
            unit_score = 0.2
    else:
        cv = 0.0
        unit_score = 0.2  # 单元数不足，无法评估一致性

    # ================================================================
    # D. 生物学解释证据 (Biology Score)
    # ================================================================
    # 满分 1.0，扣减项：
    #   1) poly-A 截断检测（含自然边界白名单豁免机制）
    #   2) spacer 占比检测
    biology_score = 1.0

    # ---- poly-A 截断检测（含白名单豁免）----
    anchor_positions = set(anchor_motif_info.get("positions", []))
    anchor_proximity = 5  # ±5 aa 范围视为锚点附近

    poly_a_total = 0       # 检出 poly-A 的单元总数
    poly_a_penalized = 0   # 扣分的单元数（排除白名单后）
    poly_a_exempted = 0    # 被白名单豁免的单元数

    for u in refined_units:
        seq = u.get("seq", "")
        if u.get("type") != "repeat_unit" or len(seq) < 4:
            continue
        has_head_poly_a = seq[:4] == "AAAA"
        has_tail_poly_a = seq[-4:] == "AAAA"
        if not (has_head_poly_a or has_tail_poly_a):
            continue

        poly_a_total += 1

        u_start = u.get("start", 0)
        u_end = u.get("end", 0)
        near_anchor = False
        for ap in anchor_positions:
            if has_head_poly_a and abs(u_start - ap) <= anchor_proximity:
                near_anchor = True
                break
            if has_tail_poly_a and abs(u_end - ap) <= anchor_proximity:
                near_anchor = True
                break

        if near_anchor:
            poly_a_exempted += 1
        else:
            poly_a_penalized += 1

    # 逻辑 B: 频率特征豁免 — 超过 50% 的 repeat_unit 都有 poly-A 末端
    poly_a_frequency_exempt = False
    if len(rep_units) > 0 and poly_a_total / len(rep_units) > 0.50:
        poly_a_frequency_exempt = True
        poly_a_penalized = 0  # 全部豁免
        poly_a_exempted = poly_a_total

    # poly-A 截断惩罚：每个扣 0.05，上限 0.3
    poly_a_penalty = min(poly_a_penalized * 0.05, 0.3)
    biology_score -= poly_a_penalty

    # spacer 占比惩罚
    central_seq_len = len(central_region.get("seq", ""))
    spacer_units = [u for u in refined_units if u.get("type") == "spacer"]
    spacer_total_len = sum(len(u.get("seq", "")) for u in spacer_units)

    if central_seq_len > 0:
        spacer_ratio = spacer_total_len / central_seq_len
    else:
        spacer_ratio = 0.0

    # spacer 占比 > 20% → 大量未解释区域，扣 0.3
    # spacer 占比 10%~20% → 轻微扣分 0.1
    if spacer_ratio > 0.20:
        biology_score -= 0.3
    elif spacer_ratio > 0.10:
        biology_score -= 0.1

    biology_score = max(biology_score, 0.0)  # 保底不低于 0

    # ================================================================
    # 综合加权得分 & 置信度等级
    # ================================================================
    # 权重：A=0.2, B=0.3, C=0.3, D=0.2
    weights = {"area": 0.2, "discovery": 0.3, "unit": 0.3, "biology": 0.2}
    weighted_total = (
        area_score * weights["area"]
        + discovery_score * weights["discovery"]
        + unit_score * weights["unit"]
        + biology_score * weights["biology"]
    )

    # 等级判定
    if weighted_total >= 0.75:
        level = "high"
    elif weighted_total >= 0.50:
        level = "medium"
    else:
        level = "low"

    global_confidence = {
        "level": level,
        "weighted_total": round(weighted_total, 4),
        "scores": {
            "area": round(area_score, 4),
            "discovery": round(discovery_score, 4),
            "unit": round(unit_score, 4),
            "biology": round(biology_score, 4),
        },
        "details": {
            "unit_cv": round(cv, 4) if len(rep_lengths) >= 2 else None,
            "poly_a_truncations": poly_a_penalized,
            "poly_a_total": poly_a_total,
            "poly_a_exempted": poly_a_exempted,
            "poly_a_exempt_reason": (
                f"frequency>50%: {poly_a_total}/{len(rep_units)} units have poly-A"
                if poly_a_frequency_exempt
                else (f"anchor_proximity: {poly_a_exempted} units"
                      if poly_a_exempted > 0 else "none")
            ),
            "spacer_ratio": round(spacer_ratio, 4),
            "is_fragment": region_conf.get("is_fragment", False),
            "region_method": method,
            "region_penalty": region_penalty,
            "typing_skipped": state.get("typing_skipped", False),
        },
    }

    # --- L-2 Fix: CV 硬约束 ---
    # weighted_total 不变；仅当 CV > 0.35 且当前 level=="high" 时强制降为 medium
    cv_capped = False
    if len(rep_lengths) >= 3 and cv > 0.35 and level == "high":
        level = "medium"
        cv_capped = True
        logger.info("[EvidenceScoring] %s: CV=%.3f > 0.35 → level capped to medium", seq_id, cv)
    global_confidence["cv_capped"] = cv_capped
    global_confidence["level"] = level

    # ================================================================
    # 单元级置信度分配
    # ================================================================
    # 对每个 refined_unit 独立评级：
    #   - 长度偏差：与平均长度的绝对偏差 < 10% → high, 10%~25% → medium, >25% → low
    #   - Motif 加分：包含典型蛛丝 Motif（poly-A, GPG, GGX, GAGAGS）→ 提升一级
    #   - Spacer 固定为 "low"

    _SPIDROIN_MOTIF_MARKERS = ["AAAA", "GPG", "GGA", "GGS", "GGL", "GAGAGS"]
    mean_rep_len = (sum(rep_lengths) / len(rep_lengths)) if rep_lengths else 0

    unit_confidences: list[dict] = []
    for idx, u in enumerate(refined_units):
        seq = u.get("seq", "")
        u_type = u.get("type", "unknown")

        if u_type == "spacer":
            unit_confidences.append({
                "unit_id": idx + 1,
                "confidence": "low",
                "reason": "spacer 区域，非重复单元",
            })
            continue

        # 长度偏差评估
        reasons_parts: list[str] = []
        if mean_rep_len > 0:
            deviation = abs(len(seq) - mean_rep_len) / mean_rep_len
        else:
            deviation = 1.0

        if deviation < 0.10:
            length_level = "high"
            reasons_parts.append(f"长度偏差 {deviation:.0%} < 10%")
        elif deviation < 0.25:
            length_level = "medium"
            reasons_parts.append(f"长度偏差 {deviation:.0%} (10%~25%)")
        else:
            length_level = "low"
            reasons_parts.append(f"长度偏差 {deviation:.0%} > 25%")

        # Motif 存在性检查 → 可提升一级
        has_motif = any(marker in seq for marker in _SPIDROIN_MOTIF_MARKERS)
        if has_motif:
            reasons_parts.append("含典型蛛丝 Motif")
            # 提升一级：low → medium, medium → high
            if length_level == "low":
                final_level = "medium"
            elif length_level == "medium":
                final_level = "high"
            else:
                final_level = "high"
        else:
            final_level = length_level
            reasons_parts.append("未检出典型 Motif")

        unit_confidences.append({
            "unit_id": idx + 1,
            "confidence": final_level,
            "reason": "; ".join(reasons_parts),
        })

    # 日志输出
    n_high = sum(1 for uc in unit_confidences if uc["confidence"] == "high")
    n_med = sum(1 for uc in unit_confidences if uc["confidence"] == "medium")
    n_low = sum(1 for uc in unit_confidences if uc["confidence"] == "low")
    logger.info(
        "[EvidenceScoring] %s: global=%s (%.2f), "
        "unit_conf: high=%d medium=%d low=%d, "
        "scores: area=%.2f discovery=%.2f unit=%.2f biology=%.2f",
        seq_id, level, weighted_total,
        n_high, n_med, n_low,
        area_score, discovery_score, unit_score, biology_score,
    )

    return {
        "unit_confidences": unit_confidences,
        "global_confidence": global_confidence,
        "errors": [],
    }


def _build_unit_subtype_map(state: AgentState) -> dict[int, str]:
    refined_units = state.get("refined_units", [])
    architecture = state.get("repeat_types", {}).get("architecture", "")
    tokens = architecture.split("-") if architecture else []
    subtype_map: dict[int, str] = {}
    for idx, unit in enumerate(refined_units):
        if unit.get("type") == "spacer":
            subtype_map[idx] = "spacer"
        elif idx < len(tokens) and tokens[idx]:
            subtype_map[idx] = tokens[idx]
        else:
            subtype_map[idx] = "A"
    return subtype_map


def _export_gff3(state: AgentState, output_dir: str) -> str:
    seq_id = state.get("sequence_id", "unknown")
    safe_id = seq_id.replace("/", "_").replace("\\", "_").replace(" ", "_")
    full_seq_len = len(state.get("full_sequence", ""))
    ntd_region = state.get("ntd_region", {})
    central_region = state.get("central_region", {})
    ctd_region = state.get("ctd_region", {})
    refined_units = state.get("refined_units", [])
    unit_confidences = state.get("unit_confidences", [])
    subtype_map = _build_unit_subtype_map(state)

    confidence_score_map = {"high": "1.0", "medium": "0.6", "low": "0.2"}
    lines = [
        "##gff-version 3",
        f"##sequence-region\t{seq_id}\t1\t{max(full_seq_len, 1)}",
    ]

    def _coords(start: int, end: int) -> tuple[int, int] | None:
        if end <= start:
            return None
        return start + 1, end

    def _add_feature(feature_type: str, start: int, end: int, score: str, attributes: dict[str, Any]) -> None:
        coord = _coords(start, end)
        if not coord:
            return
        gff_start, gff_end = coord
        attr_str = ";".join(
            f"{key}={str(value).replace(';', ',').replace('=', ':')}"
            for key, value in attributes.items()
            if value not in (None, "", [])
        )
        lines.append(
            f"{seq_id}\tSpidroinRepeatAgent\t{feature_type}\t{gff_start}\t{gff_end}\t{score}\t+\t.\t{attr_str}"
        )

    _add_feature(
        "spidroin_NTD",
        int(ntd_region.get("start", 0) or 0),
        int(ntd_region.get("end", 0) or 0),
        ".",
        {"ID": f"{safe_id}_ntd"},
    )
    _add_feature(
        "repeat_region",
        int(central_region.get("start", 0) or 0),
        int(central_region.get("end", 0) or 0),
        ".",
        {"ID": f"{safe_id}_central"},
    )

    for idx, unit in enumerate(refined_units):
        confidence_label = unit_confidences[idx].get("confidence", "") if idx < len(unit_confidences) else ""
        score = confidence_score_map.get(confidence_label, ".")
        unit_type = "direct_repeat" if unit.get("type") == "repeat_unit" else "gap"
        _add_feature(
            unit_type,
            int(unit.get("start", 0) or 0),
            int(unit.get("end", 0) or 0),
            score,
            {
                "ID": f"{safe_id}_unit_{idx}",
                "subtype": subtype_map.get(idx, "spacer" if unit.get("type") == "spacer" else "A"),
                "confidence": confidence_label or "n/a",
            },
        )

    _add_feature(
        "spidroin_CTD",
        int(ctd_region.get("start", 0) or 0),
        int(ctd_region.get("end", 0) or 0),
        ".",
        {"ID": f"{safe_id}_ctd"},
    )

    gff3_path = os.path.join(output_dir, f"{safe_id}.gff3")
    with open(gff3_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return gff3_path


def export_report_node(state: AgentState) -> dict[str, Any]:
    """
    导出节点（Export Report）。

    输出资产：
    1. FASTA：每个 refined_unit 一条记录
    2. JSON：宏观统计 + 单元详情 + 聚类分型 + 置信度
    文件输出至 output_results/ 目录。
    """
    seq_id = state.get("sequence_id", "unknown")
    refined_units = state.get("refined_units", [])
    repeat_types = state.get("repeat_types", {})
    kmer_candidates = state.get("kmer_candidates", [])
    global_confidence = state.get("global_confidence", {})
    unit_confidences = state.get("unit_confidences", [])
    errors = state.get("errors", [])
    routing_decisions = state.get("routing_decisions", [])

    logger.info("[ExportReport] 开始导出：%s", seq_id)

    # 确定输出目录
    output_dir = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "output_results"
    )
    os.makedirs(output_dir, exist_ok=True)

    # 安全文件名
    safe_id = seq_id.replace("/", "_").replace("\\", "_").replace(" ", "_")

    # ---- FASTA 导出 ----
    fasta_path = os.path.join(output_dir, f"{safe_id}_units.fasta")
    fasta_lines: list[str] = []
    for idx, u in enumerate(refined_units):
        defline = (f">{seq_id}_RU{idx+1}"
                   f"_start{u['start']}_end{u['end']}"
                   f"_type:{u.get('type', 'unknown')}")
        fasta_lines.append(defline)
        # 80 字符宽度换行
        seq = u.get("seq", "")
        for j in range(0, len(seq), 80):
            fasta_lines.append(seq[j:j+80])

    with open(fasta_path, "w", encoding="utf-8") as f:
        f.write("\n".join(fasta_lines) + "\n")

    logger.info("[ExportReport] FASTA 已写入: %s (%d 条记录)",
                 fasta_path, len(refined_units))

    # ---- JSON 导出 ----
    merged_candidates = state.get("merged_candidates", [])
    if merged_candidates:
        P = merged_candidates[0]["period"]
    elif kmer_candidates:
        P = kmer_candidates[0]["period"]
    else:
        P = 0
    rep_units = [u for u in refined_units if u.get("type") == "repeat_unit"]
    rep_lengths = [len(u["seq"]) for u in rep_units]

    json_report = {
        "sequence_id": seq_id,
        "period": P,
        "dotplot_candidates": state.get("dotplot_candidates", []),
        "total_units": len(refined_units),
        "repeat_unit_count": len(rep_units),
        "spacer_count": len(refined_units) - len(rep_units),
        "repeat_length_stats": {
            "min": min(rep_lengths) if rep_lengths else 0,
            "max": max(rep_lengths) if rep_lengths else 0,
            "mean": round(sum(rep_lengths) / len(rep_lengths), 1) if rep_lengths else 0,
        },
        "repeat_types": repeat_types,
        "global_confidence": global_confidence,
        "routing_log": routing_decisions,
        "units": [
            {
                "index": idx + 1,
                "start": u["start"],
                "end": u["end"],
                "type": u.get("type", "unknown"),
                "length": len(u.get("seq", "")),
                "confidence": (unit_confidences[idx]["confidence"]
                               if idx < len(unit_confidences) else "n/a"),
            }
            for idx, u in enumerate(refined_units)
        ],
        "errors": errors,
    }

    json_path = os.path.join(output_dir, f"{safe_id}_report.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(json_report, f, indent=2, ensure_ascii=False)

    logger.info("[ExportReport] JSON 已写入: %s", json_path)
    gff3_path = _export_gff3(state, output_dir)
    logger.info("[ExportReport] GFF3 已写入: %s", gff3_path)
    html_path = generate_html_report(state, output_dir)
    logger.info("[ExportReport] HTML 已写入: %s", html_path)

    # 节点不修改状态中的核心数据，仅追加导出信息
    return {
        "errors": [],
    }


# ============================================================
# 3. 条件路由（Controller 层）
# ============================================================

def route_after_validator(state: AgentState) -> str:
    """
    Conditional Edge：在 validator_node 之后决定流向。
    - is_spidroin == True  → parser_node
    - is_spidroin == False → END（跳过后续分析）
    """
    if state.get("is_spidroin", False):
        return "parser_node"
    else:
        logger.info("[Router] 非蛛丝蛋白，流程终止")
        return END


def route_after_parser(state: AgentState) -> str:
    """根据中央区长度和区域划分方法决定 parser 后路径。"""
    central = state.get("central_region", {})
    seq_len = len(central.get("seq", ""))
    method = state.get("region_confidence", {}).get("method", "")

    if seq_len < 150:
        return "parser_unanalyzable_node"
    if method == "fallback_ratio" and seq_len < 400:
        return "shortcircuit_discovery_node"
    return "parser_dispatch_node"


def route_after_merge(state: AgentState) -> str:
    """根据候选强度与周期决定 merge 后路径。"""
    merged = state.get("merged_candidates", [])
    kmer = state.get("kmer_candidates", [])

    if not merged and not kmer:
        return "no_period_fallback_node"

    top = merged[0] if merged else kmer[0]
    top_score = top.get("score", 0)
    top_period = top.get("period", 0)

    if top_score < 3.0:
        return "no_period_fallback_node"
    if top_period > 300:
        return "merge_to_wide_node"
    return "merge_to_rough_node"


def route_after_refinement(state: AgentState) -> str:
    """根据 pre_typing_check_node 的结论决定是否跳过 typing。"""
    if state.get("typing_skipped", False):
        return "evidence_scoring_node"
    return "repeat_typing_node"


# ============================================================
# 4. 图构建与编译
# ============================================================

def build_graph() -> Any:
    """
    构建并编译 SpidroinRepeatAgent 的 LangGraph 图。

    节点流转（含并行分支）：
        START → validator_node
                    ├─ (is_spidroin=True) → parser_node
                    │       ├─→ kmer_discovery_node  ─┐ (Fan-out: 并行)
                    │       └─→ tandem_repeat_node   ─┤
                    │                                  ↓ (Fan-in: 合并)
                    │            candidate_merge_node
                    │       → rough_segmentation_node → boundary_refinement_node
                    │       → repeat_typing_node → evidence_scoring_node
                    │       → export_report_node → END
                    └─ (is_spidroin=False) → END
    """
    graph = StateGraph(AgentState)

    # 注册节点
    graph.add_node("validator_node", validator_node)
    graph.add_node("parser_node", parser_node)
    graph.add_node("parser_dispatch_node", parser_dispatch_node)
    graph.add_node("shortcircuit_discovery_node", shortcircuit_discovery_node)
    graph.add_node("parser_unanalyzable_node", parser_unanalyzable_node)
    graph.add_node("kmer_discovery_node", kmer_discovery_node)
    graph.add_node("tandem_repeat_node", tandem_repeat_node)
    graph.add_node("dotplot_discovery_node", dotplot_discovery_node)
    graph.add_node("candidate_merge_node", candidate_merge_node)
    graph.add_node("merge_to_rough_node", merge_to_rough_node)
    graph.add_node("merge_to_wide_node", merge_to_wide_node)
    graph.add_node("no_period_fallback_node", no_period_fallback_node)
    graph.add_node("rough_segmentation_node", rough_segmentation_node)
    graph.add_node("boundary_refinement_node", boundary_refinement_node)
    graph.add_node("pre_typing_check_node", pre_typing_check_node)
    graph.add_node("repeat_typing_node", repeat_typing_node)
    graph.add_node("evidence_scoring_node", evidence_scoring_node)
    graph.add_node("export_report_node", export_report_node)

    # 入口边
    graph.set_entry_point("validator_node")

    # 条件路由：validator → parser 或 END
    graph.add_conditional_edges(
        "validator_node",
        route_after_validator,
        {
            "parser_node": "parser_node",
            END: END,
        },
    )

    graph.add_conditional_edges(
        "parser_node",
        route_after_parser,
        {
            "parser_dispatch_node": "parser_dispatch_node",
            "shortcircuit_discovery_node": "shortcircuit_discovery_node",
            "parser_unanalyzable_node": "parser_unanalyzable_node",
        },
    )

    # Fan-out: parser_dispatch → [kmer_discovery, tandem_repeat, dotplot]（三路并行）
    graph.add_edge("parser_dispatch_node", "kmer_discovery_node")
    graph.add_edge("parser_dispatch_node", "tandem_repeat_node")
    graph.add_edge("parser_dispatch_node", "dotplot_discovery_node")
    graph.add_edge("shortcircuit_discovery_node", "rough_segmentation_node")
    graph.add_edge("parser_unanalyzable_node", "export_report_node")

    # Fan-in: [kmer_discovery, tandem_repeat, dotplot] → candidate_merge（三路屏障合并）
    graph.add_edge("kmer_discovery_node", "candidate_merge_node")
    graph.add_edge("tandem_repeat_node", "candidate_merge_node")
    graph.add_edge("dotplot_discovery_node", "candidate_merge_node")

    graph.add_conditional_edges(
        "candidate_merge_node",
        route_after_merge,
        {
            "merge_to_rough_node": "merge_to_rough_node",
            "merge_to_wide_node": "merge_to_wide_node",
            "no_period_fallback_node": "no_period_fallback_node",
        },
    )
    graph.add_edge("merge_to_rough_node", "rough_segmentation_node")
    graph.add_edge("merge_to_wide_node", "rough_segmentation_node")
    graph.add_edge("no_period_fallback_node", "repeat_typing_node")
    graph.add_edge("rough_segmentation_node", "boundary_refinement_node")
    graph.add_edge("boundary_refinement_node", "pre_typing_check_node")
    graph.add_conditional_edges(
        "pre_typing_check_node",
        route_after_refinement,
        {
            "repeat_typing_node": "repeat_typing_node",
            "evidence_scoring_node": "evidence_scoring_node",
        },
    )
    graph.add_edge("repeat_typing_node", "evidence_scoring_node")
    graph.add_edge("evidence_scoring_node", "export_report_node")
    graph.add_edge("export_report_node", END)

    # 编译
    compiled = graph.compile()
    logger.info("[Graph] SpidroinRepeatAgent 图编译完成")
    return compiled


# ============================================================
# 5. 批处理辅助函数
# ============================================================

def run_single_sequence(compiled_graph: Any,
                        sequence_id: str,
                        full_sequence: str) -> dict:
    """
    对单条序列运行完整图流程，返回最终状态。
    """
    initial_state: AgentState = {
        "sequence_id": sequence_id,
        "full_sequence": full_sequence,
        "is_spidroin": False,
        "validation_evidence": {},
        "central_region": {},
        "ntd_region": {},
        "ctd_region": {},
        "region_confidence": {},
        "region_method": "",
        "kmer_candidates": [],
        "kmer_top_motifs": [],
        "tandem_candidates": [],
        "dotplot_candidates": [],
        "merged_candidates": [],
        "rough_units": [],
        "anchor_motif_info": {},
        "refinement_window": 15,
        "refined_units": [],
        "repeat_types": {},
        "typing_skipped": False,
        "unit_confidences": [],
        "global_confidence": {},
        "routing_decisions": [],
        "errors": [],
    }

    final_state = compiled_graph.invoke(initial_state)
    return final_state


def run_batch_from_json(json_path: str, compiled_graph: Any = None) -> list[dict]:
    """
    从 parsed_spidroins.json 批量执行图流程。
    图本身只处理单条序列逻辑，批处理循环在外部。
    """
    if compiled_graph is None:
        compiled_graph = build_graph()

    with open(json_path, "r", encoding="utf-8") as f:
        records = json.load(f)

    results = []
    for i, rec in enumerate(records):
        seq_id = rec.get("sequence_id", f"seq_{i}")
        # 使用原始完整序列（中央区划分由 parser_node 完成）
        # 如果 JSON 中有 repeat_sequence，可以直接用
        # 但按设计要求，输入应为完整序列
        full_seq = rec.get("repeat_sequence", "")
        if not full_seq:
            logger.warning("记录 %s 无 repeat_sequence 字段，跳过", seq_id)
            continue

        logger.info("========== [%d/%d] 处理 %s ==========", i + 1, len(records), seq_id)
        final = run_single_sequence(compiled_graph, seq_id, full_seq)
        results.append(final)

    return results


# ============================================================
# 6. FASTA 文件批量入口
# ============================================================

def run_from_fasta(fasta_path: str, output_dir: str = "output_results") -> list[dict]:
    """
    从 FASTA 文件批量运行 Agent，返回所有序列的结果列表。

    Args:
        fasta_path: 多序列或单序列 FASTA 文件路径
        output_dir: 输出目录（GFF3/HTML/JSON/FASTA 写入此处）

    Returns:
        list of final_state dicts，每条序列一个
    """
    from Bio import SeqIO
    os.makedirs(output_dir, exist_ok=True)

    graph = build_graph()
    results = []

    records = list(SeqIO.parse(fasta_path, "fasta"))
    logger.info("[run_from_fasta] 读取 %d 条序列 from %s", len(records), fasta_path)

    for i, record in enumerate(records):
        seq_id = record.id
        seq_str = str(record.seq).upper()
        logger.info("[run_from_fasta] [%d/%d] %s (len=%d)", i + 1, len(records), seq_id, len(seq_str))
        state = run_single_sequence(graph, seq_id, seq_str)
        results.append(state)

    return results


# ============================================================
# 7. 主入口（独立运行测试）
# ============================================================

if __name__ == "__main__":
    import sys

    _fasta_exts = (".fasta", ".fa", ".aa", ".faa")
    if len(sys.argv) >= 2 and sys.argv[1].endswith(_fasta_exts):
        logging.basicConfig(level=logging.WARNING,
                            format="%(asctime)s | %(levelname)s | %(message)s",
                            datefmt="%H:%M:%S")
        _fasta_path = sys.argv[1]
        _out_dir = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "output_results"
        )
        print(f"Processing FASTA: {_fasta_path} → {_out_dir}")
        _results = run_from_fasta(_fasta_path, _out_dir)
        print(f"Processed {len(_results)} sequences.")
        for _s in _results:
            _gc = _s.get("global_confidence", {})
            print(f"  {_s['sequence_id']}: is_spidroin={_s.get('is_spidroin')}, "
                  f"units={len([u for u in _s.get('refined_units',[]) if u.get('type')=='repeat_unit'])}, "
                  f"conf={_gc.get('level','n/a')}")
        import sys as _sys; _sys.exit(0)

    # --- 原有冒烟测试逻辑 ---
    else:
        logging.basicConfig(level=logging.INFO,
                            format="%(asctime)s | %(levelname)s | %(message)s",
                            datefmt="%H:%M:%S")
    # 编译图
    graph = build_graph()

    # 默认从 parsed_spidroins.json 读取前 3 条进行测试
    json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "parsed_spidroins.json")

    if os.path.exists(json_path):
        with open(json_path, "r", encoding="utf-8") as f:
            records = json.load(f)

        # 只测试前 3 条
        test_records = records[:3]
        print(f"\n从 {json_path} 读取 {len(records)} 条记录，测试前 {len(test_records)} 条\n")

        for i, rec in enumerate(test_records):
            seq_id = rec["sequence_id"]
            full_seq = rec.get("repeat_sequence", "")
            if not full_seq:
                print(f"[{i+1}] {seq_id}: 无 repeat_sequence，跳过")
                continue

            print(f"\n{'='*60}")
            print(f"[{i+1}] 序列: {seq_id}, 长度: {len(full_seq)}")
            print(f"{'='*60}")

            final_state = run_single_sequence(graph, seq_id, full_seq)

            # 打印结果摘要
            # Validator 证据
            is_sp = final_state.get('is_spidroin')
            ev = final_state.get('validation_evidence', {})
            print(f"  is_spidroin: {is_sp}")
            if ev:
                print(f"    enrichment={ev.get('enrichment', 0):.1%}, "
                      f"entropy_mean={ev.get('entropy_mean', 0):.2f}, "
                      f"low_entropy={ev.get('has_low_entropy_region', False)}, "
                      f"motif_types={ev.get('motif_summary', {}).get('motif_types_found', 0)}")
                reasons = ev.get('verdict_reasons', [])
                if reasons:
                    print(f"    verdict: {'; '.join(reasons)}")

            # Parser 区域
            cr = final_state.get("central_region", {})
            ntd = final_state.get("ntd_region", {})
            ctd = final_state.get("ctd_region", {})
            rc = final_state.get("region_confidence", {})
            if cr.get("seq"):
                print(f"  区域划分 (method={rc.get('method', '?')}, "
                      f"fragment={rc.get('is_fragment', '?')}):")
                print(f"    NTD=[{ntd.get('start',0)},{ntd.get('end',0)}] "
                      f"Repeat=[{cr['start']},{cr['end']}](len={len(cr['seq'])}) "
                      f"CTD=[{ctd.get('start',0)},{ctd.get('end',0)}]")

            # 双路候选 & 合并结果
            kmer_cands = final_state.get("kmer_candidates", [])
            tandem_cands = final_state.get("tandem_candidates", [])
            merged_cands = final_state.get("merged_candidates", [])
            print(f"  周期发现: kmer={len(kmer_cands)}路, tandem={len(tandem_cands)}路"
                  f" → merged={len(merged_cands)}个")
            for j, c in enumerate(merged_cands[:3]):
                src = "+".join(c.get("source", ["?"]))
                print(f"    [{j+1}] period={c['period']}, score={c['score']:.2f} "
                      f"({src}: kmer={c.get('kmer_score',0):.2f} "
                      f"+ tandem={c.get('tandem_score',0):.2f})")

            # 打印粗略切分结果
            rough_units = final_state.get("rough_units", [])
            if rough_units:
                n_repeat = sum(1 for u in rough_units if u.get("type") == "repeat_unit")
                n_spacer = sum(1 for u in rough_units if u.get("type") == "spacer")
                print(f"  粗略切分: repeat_unit={n_repeat}, spacer={n_spacer}")
                show_first = min(3, len(rough_units))
                for j in range(show_first):
                    u = rough_units[j]
                    print(f"    [{j+1}] [{u['start']},{u['end']}] "
                          f"长度={len(u['seq'])} type={u.get('type','?')}")
                if len(rough_units) > 3:
                    print(f"    ...")
                    u = rough_units[-1]
                    print(f"    [{len(rough_units)}] [{u['start']},{u['end']}] "
                          f"长度={len(u['seq'])} type={u.get('type','?')}")
                rep_lengths = [len(u['seq']) for u in rough_units
                               if u.get("type") == "repeat_unit"]
                if rep_lengths:
                    print(f"    repeat_unit 长度: min={min(rep_lengths)}, "
                          f"max={max(rep_lengths)}, "
                          f"mean={sum(rep_lengths)/len(rep_lengths):.0f}")
            else:
                print("  粗略切分: 无结果")

            # 打印边界精修结果
            refined_units = final_state.get("refined_units", [])
            if refined_units and rough_units:
                n_ref_repeat = sum(1 for u in refined_units if u.get("type") == "repeat_unit")
                n_ref_spacer = sum(1 for u in refined_units if u.get("type") == "spacer")
                rough_rep_lens = [len(u['seq']) for u in rough_units if u.get('type') == 'repeat_unit']
                ref_rep_lens = [len(u['seq']) for u in refined_units if u.get('type') == 'repeat_unit']
                rough_mean = sum(rough_rep_lens)/len(rough_rep_lens) if rough_rep_lens else 0
                ref_mean = sum(ref_rep_lens)/len(ref_rep_lens) if ref_rep_lens else 0
                # 计算调整了多少个边界
                n_shifted = sum(1 for r, o in zip(refined_units, rough_units)
                                if r['start'] != o['start'] or r['end'] != o['end'])
                print(f"  边界精修: repeat_unit={n_ref_repeat}, spacer={n_ref_spacer}")
                print(f"    调整边界数: {n_shifted}/{len(refined_units)}")
                print(f"    平均长度变化: {rough_mean:.0f} → {ref_mean:.0f} "
                      f"(Δ={ref_mean - rough_mean:+.1f})")
                if ref_rep_lens:
                    print(f"    精修后 repeat_unit 长度: min={min(ref_rep_lens)}, "
                          f"max={max(ref_rep_lens)}, mean={ref_mean:.0f}")

            # 聚类分型结果
            repeat_types = final_state.get("repeat_types", {})
            if repeat_types and repeat_types.get("subtypes"):
                subtypes = repeat_types["subtypes"]
                counts = repeat_types.get("subtype_counts", {})
                arch = repeat_types.get("architecture", "")
                print(f"  聚类分型: {len(subtypes)} 个 Subtype")
                for label in sorted(counts.keys()):
                    cons_len = len(subtypes.get(label, ""))
                    print(f"    {label}: {counts[label]} 个单元, "
                          f"consensus_len={cons_len}")
                # 截取架构字符串前 60 字符
                arch_display = arch if len(arch) <= 60 else arch[:57] + "..."
                print(f"    架构: {arch_display}")

            # 证据评分结果
            gc = final_state.get("global_confidence", {})
            if gc:
                scores = gc.get("scores", {})
                details = gc.get("details", {})
                print(f"  证据评分: global={gc.get('level','?')} "
                      f"(total={gc.get('weighted_total', 0):.2f})")
                print(f"    area={scores.get('area',0):.2f} "
                      f"discovery={scores.get('discovery',0):.2f} "
                      f"unit={scores.get('unit',0):.2f} "
                      f"biology={scores.get('biology',0):.2f}")
                if details.get("unit_cv") is not None:
                    print(f"    CV={details['unit_cv']:.3f}, "
                          f"poly_A_trunc={details.get('poly_a_truncations',0)}, "
                          f"spacer_ratio={details.get('spacer_ratio',0):.1%}")
                ucs = final_state.get("unit_confidences", [])
                if ucs:
                    uc_high = sum(1 for u in ucs if u["confidence"] == "high")
                    uc_med = sum(1 for u in ucs if u["confidence"] == "medium")
                    uc_low = sum(1 for u in ucs if u["confidence"] == "low")
                    print(f"    单元置信度: high={uc_high} medium={uc_med} low={uc_low}")

            # 导出路径
            output_dir = os.path.join(
                os.path.dirname(os.path.abspath(__file__)), "..", "output_results"
            )
            safe_id = seq_id.replace("/", "_").replace("\\", "_").replace(" ", "_")
            print(f"  导出: {os.path.join(output_dir, safe_id + '_units.fasta')}")
            print(f"        {os.path.join(output_dir, safe_id + '_report.json')}")

            # 生物学审查简报
            errors = final_state.get("errors", [])
            bio_warnings = [e for e in errors if e.startswith("BioCheck")]
            other_errors = [e for e in errors if not e.startswith("BioCheck")]
            if bio_warnings:
                print("  ── 生物学审查简报 ──")
                for bw in bio_warnings:
                    print(f"    ⚠ {bw}")
            else:
                print("  ── 生物学审查: PASS ──")
            if other_errors:
                print(f"  other errors: {other_errors}")
    else:
        # 使用内置测试序列
        print("未找到 parsed_spidroins.json，使用内置测试序列\n")
        unit = "GPGQQGPGGYGPGQQGPSGPGSAAAAAAAA"
        test_seq = unit * 25
        final_state = run_single_sequence(graph, "test_synthetic", test_seq)

        print(json.dumps({k: v for k, v in final_state.items()
                          if k != "full_sequence" and k != "central_region"},
                         indent=2, ensure_ascii=False))
        cr = final_state.get("central_region", {})
        if cr.get("seq"):
            print(f"\ncentral_region 长度: {len(cr['seq'])}")
