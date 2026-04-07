# SpidroinRepeatAgent 开发进度 — P0-2 Evidence Scoring 节点

> **日期**：2026-04-01  
> **任务编号**：P0-2  
> **目标**：实现 Evidence Scoring Layer（从 0 到 1）

---

## 一、本次变更概述

### 1.1 核心交付

在 LangGraph 图中新增 `evidence_scoring_node`，实现四维启发式证据打分，生成全局置信度与单元级置信度，填补蓝图中 **Evidence Scoring Layer 完全缺失** 的空白。

### 1.2 变更文件清单

| 文件 | 变更类型 | 说明 |
| --- | --- | --- |
| `pipline/agent_graph.py` | 修改 | 新增 `evidence_scoring_node` 函数（~240 行）；`AgentState` 新增 `unit_confidences`、`global_confidence`；图拓扑插入新节点；`export_report_node` 输出含置信度；控制台输出增加评分摘要 |
| `md/SpidroinRepeatAgent_进度_20260401_P02_EvidenceScoring.md` | 新建 | 本文档 |

---

## 二、AgentState 新增字段

```python
# Phase 4: 证据评分输出
unit_confidences: list   # [{unit_id, confidence, reason}, ...]
global_confidence: dict  # {level, weighted_total, scores: {area, discovery, unit, biology}, details: {...}}
```

### `global_confidence` 结构示例

```json
{
  "level": "medium",
  "weighted_total": 0.70,
  "scores": {
    "area": 1.0,
    "discovery": 0.2,
    "unit": 1.0,
    "biology": 0.7
  },
  "details": {
    "unit_cv": 0.088,
    "poly_a_truncations": 24,
    "spacer_ratio": 0.0,
    "is_fragment": false
  }
}
```

### `unit_confidences` 结构示例

```json
[
  {"unit_id": 1, "confidence": "high", "reason": "长度偏差 5% < 10%; 含典型蛛丝 Motif"},
  {"unit_id": 2, "confidence": "medium", "reason": "长度偏差 18% (10%~25%); 未检出典型 Motif"}
]
```

---

## 三、四维证据评分算法详解

### 3.1 维度定义与分值映射

| 维度 | 权重 | 数据来源 | 打分规则 |
| --- | --- | --- | --- |
| **A. 区域层 (area)** | 0.2 | `region_confidence.repeat` | high→1.0, medium→0.5, 其他→0.2；`is_fragment=True` 时 ×0.8 |
| **B. 重复发现 (discovery)** | 0.3 | `kmer_candidates[].score` | max_score > 10→1.0, 5~10→0.6, <5→0.2, 空列表→0.0 |
| **C. 单元层 (unit)** | 0.3 | `refined_units` 长度 CV | CV < 0.1→1.0, 0.1~0.25→0.6, ≥0.25→0.2, 单元数<2→0.2 |
| **D. 生物学解释 (biology)** | 0.2 | `refined_units` 序列内容 | 满分 1.0；poly-A 截断每个扣 0.05（上限 0.3）；spacer 占比 >20% 扣 0.3，10%~20% 扣 0.1 |

### 3.2 综合置信度等级

```text
weighted_total = A×0.2 + B×0.3 + C×0.3 + D×0.2

≥ 0.75 → "high"
0.50 ~ 0.75 → "medium"
< 0.50 → "low"
```

### 3.3 单元级置信度

每个 `refined_unit` 独立评级：

- **长度偏差**：与平均长度的绝对偏差 <10% → high, 10%~25% → medium, >25% → low
- **Motif 加分**：包含 poly-A / GPG / GGX / GAGAGS → 提升一级（low→medium, medium→high）
- **Spacer**：固定 "low"

---

## 四、图拓扑更新

```text
START
  → validator_node
      ├─ (is_spidroin=True) → parser_node
      │       → kmer_discovery_node
      │       → rough_segmentation_node
      │       → boundary_refinement_node
      │       → repeat_typing_node
      │       → evidence_scoring_node    ← 新增
      │       → export_report_node → END
      └─ (is_spidroin=False) → END
```

**当前节点总数**：8 个（含条件路由 `route_after_validator`）。

---

## 五、冒烟测试结果

对 `parsed_spidroins.json` 前 3 条序列运行完整流水线：

| 序列 | 长度 | global_level | total | area | discovery | unit | biology | unit_high | unit_med | unit_low |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CySp_1.g1.t1 | 4370 | medium | 0.70 | 1.00 | 0.20 | 1.00 | 0.70 | 24 | 1 | 0 |
| AgSp_1.g2.t1 | 10540 | medium | 0.52 | 0.40 | 0.20 | 0.60 | 1.00 | 38 | 2 | 0 |
| MaSp_1.g3.t1 | 3020 | medium | 0.58 | 1.00 | 0.20 | 0.60 | 0.70 | 36 | 4 | 0 |

### 结果解读

- **discovery 维度普遍偏低（0.20）**：当前仅有单路 K-mer 发现器，其 `score` 字段为归一化的周期显著性分数（典型值 1~3），远低于 10.0 阈值。这是设计预期——后续 P0-3 多路并行化会引入更强的周期证据。
- **biology 维度惩罚来自 poly-A 截断**：CySp 和 MaSp 有大量单元以 poly-A 结尾（丝蛋白的自然特征），触发了截断惩罚。后续可引入"已知 poly-A boundary motif 白名单"机制来区分真正截断 vs 自然边界。
- **area 维度在碎片序列上惩罚合理**：AgSp (fallback_ratio, fragment=True) 的 area 分 0.40 = 0.5 × 0.8。

---

## 六、JSON 报告输出增强

`export_report_node` 输出的 JSON 现已包含：

- `global_confidence`：完整的四维分数 + 等级 + 细节
- `units[].confidence`：每个单元的置信度等级（"high"/"medium"/"low"）

---

## 七、蓝图对照 — 当前节点状态总览

| # | 蓝图设计层 | LangGraph 节点 | 状态 |
| --- | --- | --- | --- |
| 1 | Precheck Layer | `validator_node` | ✅ Done |
| 2 | Region Parsing Layer | `parser_node` | ✅ Done |
| 3 | Repeat Discovery Layer | `kmer_discovery_node` + `rough_segmentation_node` | 🟠 单路 K-mer |
| 4 | Boundary Refinement Layer | `boundary_refinement_node` | 🟠 贪心滑窗（缺 DP） |
| 5 | Repeat Typing Layer | `repeat_typing_node` | 🟠 贪心聚类 MVP |
| 6 | **Evidence Scoring Layer** | **`evidence_scoring_node`** | **✅ Done（本次新增）** |
| 7 | Output & Report Layer | `export_report_node` | 🟠 基础 FASTA+JSON（缺 HTML/GFF3） |
| — | Controller Agent | `route_after_validator` | 🟡 最小化二元分支 |

---

## 八、下一步优先级

| 优先级 | 编号 | 任务 | 解决的核心缺口 |
| --- | --- | --- | --- |
| **P0** | 3 | 多路 Repeat Discovery 并行化 | 路线 B + Candidate Merge → discovery 分数提升 |
| **P1** | 4 | Boundary Refinement DP 升级 | 全局最优切分 → unit CV 改善 |
| **P1** | 5 | Biology Score 白名单优化 | 区分自然 poly-A 边界 vs 截断 → 减少假阳性惩罚 |
| **P1** | 6 | Repeat Typing 升级 | 层次聚类 + MSA 真实共识序列 |
| **P2** | 7 | Controller Agent 动态决策树 | 5 步条件路由 |
