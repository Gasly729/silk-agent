# SpidroinRepeatAgent — 全局项目交接与现状文档

> **文档用途**：供任何新开启的 AI 会话窗口或开发者无损接手本项目。  
> **生成日期**：2026-03-31  
> **设计蓝图**：`md/蛛丝蛋白重复单元识别agent.md`  
> **代码主入口**：`pipline/agent_graph.py`（LangGraph 图定义）

---

## 一、核心定位与绝对边界

### 1.1 项目本质

本项目是一个**基于 LangGraph 的层级式氨基酸序列理解系统**，专为蛛丝蛋白（spidroin）中央重复区设计。

核心任务定义（引自设计蓝图）：

> 从一条或多条候选蛛丝蛋白序列中，自动识别中央重复区，切分重复单元，生成共识单元、单元亚型、重复架构图，并给出可追溯的置信度与证据。

### 1.2 绝对边界

- **100% 聚焦于氨基酸序列特征分析。**
- **绝对排斥**：翻译效率（TE）、Ribo-seq、codon usage 等核酸层面内容。
- 输入：Augustus 从头预测的碎片化蛛丝蛋白序列（FASTA 格式）。
- 输出：结构化 JSON + FASTA 注释 + 置信度。

### 1.3 第一性原理

蛛丝蛋白重复单元识别本质上同时解决 4 个子问题：

1. **这条序列是不是蛛丝蛋白？**（Validator）
2. **中央重复区在哪里？**（Region Parser）
3. **重复单元的边界在哪里？**（Discovery + Refinement）
4. **这些单元如何分类？**（Typing + Scoring）

---

## 二、LangGraph 架构拓扑与节点状态对照表

### 2.1 当前图拓扑

```text
START
  → validator_node
      ├─ (is_spidroin=True) → parser_node
      │       → kmer_discovery_node
      │       → rough_segmentation_node
      │       → boundary_refinement_node
      │       → repeat_typing_node
      │       → export_report_node → END
      └─ (is_spidroin=False) → END
```

**特征**：线性链 + 1 个条件分支（`route_after_validator`）。

### 2.2 蓝图目标 vs 当前状态对照表

| # | 蓝图设计层 | LangGraph 节点 | 状态 | 说明 |
|---|---|---|---|---|
| 1 | **Precheck Layer** (Spidroin Validator) | `validator_node` | ✅ **Done** | 三路证据综合判定：GAPSQY 富集度 ≥35% + 滑窗低熵区检测 + Motif 组合（≥2 类）。输出 `validation_evidence`。已通过 130 条 Augustus 碎片压测。 |
| 2 | **Region Parsing Layer** (NTD/Repeat/CTD) | `parser_node` | ✅ **Done** | 调用 `region_tools.parse_regions()` 真实滑窗扫描。输出 `ntd_region`、`ctd_region`、`central_region`、`region_confidence`。Augustus 碎片自动退化为全 central_region，零越界异常。 |
| 3 | **Repeat Discovery Layer** (三路并行) | `kmer_discovery_node` + `rough_segmentation_node` | 🟠 **部分实现** | **仅路线 A（K-mer 周期发现器）已实现**。路线 B（串联重复检测器 T-REKS/XSTREAM 风格）缺失。路线 C（自相似矩阵/Dotplot）缺失。Candidate Merge Engine 缺失。当前 `rough_segmentation_node` 使用生物学加权锚点选择 + 弹性 Spacer 识别。 |
| 4 | **Boundary Refinement Layer** | `boundary_refinement_node` | 🟠 **核心已实现，缺 DP** | 已实现：滑动窗口 [-15,+15] + 三分量评分（Motif 锚定 + 长度惩罚 + 一致性）+ Spacer 保护。**缺失**：动态规划全局最优切分、inter-unit MSA 得分、多算法证据融合。 |
| 5 | **Repeat Typing Layer** | `repeat_typing_node` | 🟠 **MVP 已实现** | 贪心聚类（aa composition 余弦相似度 + 长度差异 <10%）。生成 Subtype 共识序列 + 架构字符串。**缺失**：hierarchical/HDBSCAN 聚类、k-mer embedding、pairwise alignment、MSA 真实共识序列。 |
| 6 | **Evidence Scoring Layer** | ❌ | 🔴 **完全缺失** | 蓝图要求四维证据评分（区域层 / 重复发现 / 单元层 / 生物学解释）+ `global_confidence` + per-unit confidence。当前系统无任何置信度评估。 |
| 7 | **Output & Report Layer** | `export_report_node` | 🟠 **基础已实现** | 有 FASTA + JSON 输出。**缺失**：HTML 可读报告、可视化（架构图、长度分布、dotplot heatmap、repeat logo）、GFF3 输出。 |
| — | **Controller / Planner Agent** (决策中枢) | `route_after_validator` | 🟡 **最小化** | 仅 `is_spidroin` 二元分支。蓝图要求 5 步动态决策树（中央区特征→分析路径→参数调整→回退→亚型判定）。 |

### 2.3 文件清单

| 文件 | 角色 | 状态 |
|---|---|---|
| `pipline/agent_graph.py` | **LangGraph 主图**（7 节点 + 条件路由 + 批处理） | 活跃开发 |
| `pipline/region_tools.py` | **独立工具模块**（Shannon 熵、富集度、滑窗、区域划分、Motif 检测） | ✅ 新建完成 |
| `pipline/kmer_tool.py` | K-mer 周期发现核心（纯计算，不依赖 LangGraph） | 稳定 |
| `pipline/spidroin_agent_mvp.py` | Phase 1 独立 MVP（已被 region_tools.py 取代核心功能） | 遗留，可归档 |
| `tests/batch_validate_augustus.py` | Augustus 碎片批量压测脚本 | ✅ 新建完成 |
| `output_results/*.fasta, *.json` | 导出资产（3 个测试序列的 FASTA + JSON） | 自动生成 |
| `pipline/parsed_spidroins.json` | 预处理的蛛丝蛋白测试数据（129 条） | 测试数据 |

---

## 三、最新突破与核心数据流 (AgentState)

### 3.1 最新突破（P0-1 任务完成）

**核心变更**：彻底消除 LangGraph 中的两个 Mock 节点。

| 变更项 | Before (Mock) | After (Real) |
|---|---|---|
| `validator_node` | GAPSQ > 40% 单阈值 | 三路证据综合：富集度(≥35%) + 滑窗低熵区(连续≥3窗口 Shannon<2.5) + Motif组合(≥2类) |
| `parser_node` | 5%/90%/5% 硬编码比例 | `region_tools.parse_regions()` 真实滑窗，动态定位 NTD/Repeat/CTD |
| Augustus 碎片处理 | 无（会越界崩溃） | 自动退化：短序列→全 central_region，无头无尾→fallback |
| 长度门槛 | 500 aa | 200 aa（适应 Augustus 碎片） |

**压测结果**：8 个物种，130 条 Augustus 序列，通过率 95.4%（124/130），0 崩溃。被拦截的 6 条均为非典型丝蛋白（AcSp 变体、Discordant 预测片段），原因一致："无显著低熵区且 motif 种类 < 2"。

### 3.2 AgentState 完整字段定义

```python
class AgentState(TypedDict):
    # 基本信息
    sequence_id: str
    full_sequence: str

    # Phase 1: Validator 输出
    is_spidroin: bool
    validation_evidence: dict
    # → {seq_length, enrichment, entropy_mean, has_low_entropy_region,
    #    low_entropy_ratio, motif_summary: {motif_hits, motif_types_found,
    #    total_hits, motif_density, has_poly_A, has_gpg_family, has_ga_rich},
    #    verdict_reasons: [str]}

    # Phase 1: Parser 输出
    central_region: dict    # {start, end, seq}
    ntd_region: dict        # {start, end}
    ctd_region: dict        # {start, end}
    region_confidence: dict
    # → {method: "sliding_window"|"fallback_ratio"|"fallback_short",
    #    ntd: "none"|"low"|"medium", ctd: "none"|"low"|"medium",
    #    repeat: "high"|"medium", is_fragment: bool}

    # Phase 2: K-mer 周期发现器输出
    kmer_candidates: list   # [{period, score, harmonic_support, peak_count}]
    kmer_top_motifs: list   # [{kmer, count, k, n_positions}]

    # Phase 2: 粗略切分输出
    rough_units: list       # [{start, end, type:"repeat_unit"|"spacer", seq}]

    # Phase 3: 边界精修输出
    refined_units: list     # [{start, end, type, seq}]

    # Phase 3: 聚类分型输出
    repeat_types: dict
    # → {subtypes: {A: consensus_seq, ...},
    #    subtype_counts: {A: n, ...}, architecture: "A-A-B-..."}

    # 跨节点错误追加（Reducer: operator.add）
    errors: Annotated[list, operator.add]
```

### 3.3 关键代码资产说明

**`region_tools.py` 公开函数**：

| 函数 | 用途 | 调用方 |
|---|---|---|
| `shannon_entropy(seq)` | 计算氨基酸 Shannon 熵 | `validator_node` |
| `spidroin_enrichment(seq)` | GAPSQY 富集度 | `validator_node` |
| `sliding_window_profile(seq)` | 滑窗特征扫描 | `validator_node` |
| `parse_regions(seq)` | NTD/Repeat/CTD 滑窗划分 | `parser_node` |
| `detect_spidroin_motifs(seq)` | 多 Motif 组合检测 | `validator_node` |
| `has_low_entropy_region(seq)` | 低熵区存在性检测 | `validator_node` |

**`GLOBAL_MOTIF_CONFIG`**（定义在 `agent_graph.py`）：统一的四分类 Motif 库，供 `rough_segmentation_node` 和 `boundary_refinement_node` 共用。

```python
GLOBAL_MOTIF_CONFIG = {
    "spider_crystal":   [(r"A{4,}", 3.0), ...],   # poly-A β-sheet
    "spider_amorphous": [(r"GPG.{2}", 2.5), ...],  # β-turn 弹性模块
    "bombyx_crystal":   [(r"GAGAGS", 2.0), ...],   # 家蚕 Fib-H 晶体六肽
    "bombyx_amorphous": [(r"[YF]GAG", 1.0), ...],  # 家蚕无定形区
}
```

### 3.4 鲁棒性处理（Augustus 脏数据）

| 场景 | 处理策略 | 涉及节点 |
|---|---|---|
| 序列 < 200 aa | Validator 直接拦截，输出拦截原因 | `validator_node` |
| 序列 < 100 aa (窗口不足) | `parse_regions` 整体视为 central_region | `parser_node` |
| 无头无尾碎片 | NTD/CTD 坐标归零，`region_confidence.is_fragment=True` | `parser_node` |
| 滑窗无法区分 NTD/CTD | fallback_ratio (5%/90%/5%) 保底 | `parser_node` |
| 中央区 < 50% 序列长 | 退化为 fallback_ratio | `parser_node` |

---

## 四、下一步核心攻坚任务 (Top 3)

### 🥇 P0-2：Evidence Scoring 节点 — 从 0 到 1

**现状**：完全缺失。这是蓝图中不可跳过的一层。
**目标**：为每条序列和每个单元生成可追溯的置信度。

**实施要点**：

1. AgentState 新增 `unit_confidences: list[dict]` 和 `global_confidence: dict`
2. 四维评分：
   - A. 区域层证据（中央区低复杂度显著性 + NTD/CTD 可靠性）
   - B. 重复发现证据（K-mer 峰值显著性 + 周期性强度）
   - C. 单元层证据（长度 CV + 相邻单元一致性 + motif 分布一致性）
   - D. 生物学解释证据（poly-A 截断检测 + spacer 比例合理性）
3. 图结构：插入在 `repeat_typing_node` 之后、`export_report_node` 之前
4. `export_report_node` JSON 输出自动包含 confidence 信息

**预估工作量**：1 天

### 🥈 P0-3：多路 Repeat Discovery 并行化

**现状**：仅有路线 A（K-mer），缺路线 B（串联重复检测器）和 Candidate Merge Engine。
**目标**：至少实现两路并行 + 候选合并，提高边界稳定性。

**实施要点**：

1. 新建 `tandem_repeat_node`（路线 B）：self-alignment 检测串联重复块
2. 新建 `candidate_merge_node`：多源支持→提升权重；单源强 motif→保留；冲突→标记延后
3. AgentState 新增 `tandem_candidates: list`、`merged_candidates: list`
4. 图结构更新为 fan-out/fan-in：`parser → [kmer, tandem] → merge → rough_seg`

**预估工作量**：2-3 天

### 🥉 P1-4：Boundary Refinement 动态规划升级

**现状**：贪心滑动窗口 + 三分量评分，无全局最优保证。
**目标**：可选的 DP 路径，当贪心调整比例过高时自动触发。

**实施要点**：

1. DP 状态：`dp[i]` = 在位置 i 设置边界的全局最优得分
2. 转移：复用现有三分量评分 + 新增 inter-unit MSA 得分
3. 条件路由 `route_after_refinement`：贪心调整 > 50% → DP 路径

**预估工作量**：2 天

### 完整优先级排序

| 优先级 | 编号 | 任务 | 预估 | 解决的核心缺口 |
|---|---|---|---|---|
| **P0** | 2 | Evidence Scoring 从 0 到 1 | 1 天 | 四维证据评分 + confidence |
| **P0** | 3 | 多路 Repeat Discovery 并行化 | 2-3 天 | 路线 B + Candidate Merge |
| **P1** | 4 | Boundary Refinement DP 升级 | 2 天 | 全局最优切分 |
| **P1** | 5 | Repeat Typing 升级 + 输出层完善 | 2-3 天 | 层次聚类 + MSA 共识 + HTML |
| **P2** | 6 | Controller Agent 动态决策树 | 1-2 天 | 5 步条件路由 |
| **P2** | 7 | 家蚕 Fib-H 端到端验证 | 0.5 天 | 跨物种兼容性 |

---

## 五、快速启动指南

### 运行现有流水线

```bash
# 冒烟测试（3 条序列）
cd pipline && python agent_graph.py

# Augustus 碎片全量压测（130 条，8 物种）
cd .. && python tests/batch_validate_augustus.py
```

### 数据位置

```text
data/
  ├── Araneus_ventricosus/augustus_output.aa   (36 条)
  ├── Evarcha_sp/augustus_output.aa            (17 条)
  ├── Heteropoda_venatoria/augustus_output.aa  (9 条)
  ├── Hippasa_lycosina/augustus_output.aa      (12 条)
  ├── Pandercetes_sp/augustus_output.aa        (17 条)
  ├── Pardosa_pseudoannulata/augustus_output.aa(13 条)
  ├── Songthela_sp/augustus_output.aa          (1 条)
  └── Trichonephila_clavata/augustus_output.aa (25 条)
```

### 依赖

- Python 3.10+
- `langgraph`, `biopython`, `numpy`
- 无外部生物信息工具依赖（纯 Python 实现）
