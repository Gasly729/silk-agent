# SpidroinRepeatAgent — 全局项目交接与现状文档 (V2)

> **文档用途**：供任何新开启的 AI 会话窗口或开发者**无损接手**本项目。本文档覆盖截至 2026-04-01 的全部代码状态、算法细节、已知缺陷与攻坚路线图。  
> **生成日期**：2026-04-01  
> **前版文档**：`md/SpidroinRepeatAgent_Context_Handover.md`（V1, 2026-03-31）  
> **设计蓝图**：`md/蛛丝蛋白重复单元识别agent.md`  
> **代码主入口**：`pipline/agent_graph.py`（LangGraph 图定义，2154 行，10 个节点）  
> **迭代日志**：`md/SpidroinRepeatAgent_进度_20260401_P02_EvidenceScoring.md`、`md/SpidroinRepeatAgent_进度_20260401_P03_ParallelDiscovery.md`

---

## 一、项目本质与绝对边界

### 1.1 项目本质

本项目是一个 **基于 LangGraph 的层级式氨基酸序列理解系统**（SpidroinRepeatAgent），专为蛛丝蛋白（spidroin）与家蚕丝素（bombyx fibroin）中央重复区设计。

核心任务定义（引自设计蓝图）：

> 从一条或多条候选蛛丝蛋白序列中，自动识别中央重复区，切分重复单元，生成共识单元、单元亚型、重复架构图，并给出可追溯的置信度与证据。

### 1.2 绝对边界（红线）

- **100% 聚焦于氨基酸序列特征分析。**
- **绝对排斥**：翻译效率（TE）、Ribo-seq、codon usage、密码子偏好性等一切核酸层面内容。
- **绝对排斥**：调用外部大模型 API（GPT/Claude/Gemini）进行序列分析。
- **绝对排斥**：依赖外部二进制程序（BLAST、T-REKS、XSTREAM、MAFFT 等）。
- 所有算法必须为**纯 Python + numpy** 实现。
- 输入：Augustus 从头预测的碎片化蛛丝蛋白序列（FASTA 格式）。
- 输出：结构化 JSON + FASTA 注释 + 置信度。

### 1.3 四步第一性原理

蛛丝蛋白重复单元识别本质上同时解决 4 个子问题：

| 步骤 | 问题 | 对应节点 |
| --- | --- | --- |
| **判定** | 这条序列是不是蛛丝蛋白？ | `validator_node` |
| **分区** | 中央重复区在哪里？ | `parser_node` |
| **切分** | 重复单元的边界在哪里？ | `kmer_discovery_node` + `tandem_repeat_node` + `candidate_merge_node` + `rough_segmentation_node` + `boundary_refinement_node` |
| **归类** | 这些单元如何分类？质量如何？ | `repeat_typing_node` + `evidence_scoring_node` + `export_report_node` |

---

## 二、LangGraph 架构拓扑图（最新：含 Fan-out/Fan-in 并行）

### 2.1 当前图拓扑（10 个节点 + 1 条件路由）

```text
START
  → validator_node
      ├─ (is_spidroin=True) → parser_node
      │       ├──→ kmer_discovery_node  ─┐  Fan-out（并行执行）
      │       └──→ tandem_repeat_node   ─┤
      │                                   ↓  Fan-in（等待两路完成）
      │              candidate_merge_node
      │       → rough_segmentation_node
      │       → boundary_refinement_node
      │       → repeat_typing_node
      │       → evidence_scoring_node
      │       → export_report_node → END
      └─ (is_spidroin=False) → END
```

### 2.2 图注册代码关键段落（`build_graph()`）

```python
# Fan-out: parser → [kmer_discovery, tandem_repeat]
graph.add_edge("parser_node", "kmer_discovery_node")
graph.add_edge("parser_node", "tandem_repeat_node")

# Fan-in: [kmer_discovery, tandem_repeat] → candidate_merge
graph.add_edge("kmer_discovery_node", "candidate_merge_node")
graph.add_edge("tandem_repeat_node", "candidate_merge_node")

# 后续线性链
graph.add_edge("candidate_merge_node", "rough_segmentation_node")
graph.add_edge("rough_segmentation_node", "boundary_refinement_node")
graph.add_edge("boundary_refinement_node", "repeat_typing_node")
graph.add_edge("repeat_typing_node", "evidence_scoring_node")
graph.add_edge("evidence_scoring_node", "export_report_node")
graph.add_edge("export_report_node", END)
```

**并行安全保障**：`kmer_discovery_node` 写 `kmer_candidates`/`kmer_top_motifs`，`tandem_repeat_node` 写 `tandem_candidates`，无字段冲突。唯一共享字段 `errors` 使用 `Annotated[list, operator.add]` 减缩器，支持并行追加。

---

## 三、核心数据流 — AgentState 完整字段定义

```python
class AgentState(TypedDict):
    """LangGraph 全局状态，流经所有节点。"""

    # ── 基本信息 ──
    sequence_id: str                        # 序列标识符
    full_sequence: str                      # 完整氨基酸序列

    # ── Phase 1: Validator 输出 ──
    is_spidroin: bool                       # 蛛丝蛋白候选判定结果
    validation_evidence: dict
    # → {seq_length: int, enrichment: float, entropy_mean: float,
    #    has_low_entropy_region: bool, low_entropy_ratio: float,
    #    motif_summary: {motif_hits: dict, motif_types_found: int,
    #                    total_hits: int, motif_density: float,
    #                    has_poly_A: bool, has_gpg_family: bool, has_ga_rich: bool},
    #    verdict_reasons: [str]}

    # ── Phase 1: Parser 输出 ──
    central_region: dict                    # {"start": int, "end": int, "seq": str}
    ntd_region: dict                        # {"start": int, "end": int}
    ctd_region: dict                        # {"start": int, "end": int}
    region_confidence: dict
    # → {"method": "sliding_window"|"fallback_ratio"|"fallback_short",
    #    "ntd": "none"|"low"|"medium", "ctd": "none"|"low"|"medium",
    #    "repeat": "high"|"medium", "is_fragment": bool}

    # ── Phase 2: K-mer 周期发现器输出（路线 A）──
    kmer_candidates: list
    # → [{"period": int, "score": float, "harmonic_support": int,
    #     "peak_count": int}, ...]  典型 score 范围 0.5~3.0
    kmer_top_motifs: list
    # → [{"kmer": str, "count": int, "k": int, "n_positions": int}, ...]

    # ── Phase 2: 串联重复检测器输出（路线 B，P0-3 新增）──
    tandem_candidates: list
    # → [{"period": int, "score": float, "autocorrelation": float,
    #     "background": float, "excess": float, "n_copies": float,
    #     "is_harmonic": bool, "source": ["tandem"]}, ...]
    #   典型 score 范围 5.0~15.0

    # ── Phase 2: 候选合并输出（P0-3 新增）──
    merged_candidates: list
    # → [{"period": int, "score": float,
    #     "source": ["kmer"]|["tandem"]|["kmer","tandem"],
    #     "kmer_score": float, "tandem_score": float,
    #     "harmonic_support": int}, ...]
    #   双路叠加后典型 score 12~17

    # ── Phase 2: 粗略切分输出 ──
    rough_units: list
    # → [{"start": int, "end": int, "type": "repeat_unit"|"spacer",
    #     "seq": str}, ...]

    # ── Phase 3: 边界精修输出 ──
    refined_units: list
    # → [{"start": int, "end": int, "type": "repeat_unit"|"spacer",
    #     "seq": str}, ...]

    # ── Phase 3: 聚类分型输出 ──
    repeat_types: dict
    # → {"subtypes": {"A": "consensus_seq", "B": "...", ...},
    #    "subtype_counts": {"A": n, "B": m, ...},
    #    "architecture": "A-A-B-spacer-A-C-..."}

    # ── Phase 4: 证据评分输出（P0-2 新增）──
    unit_confidences: list
    # → [{"unit_id": int, "confidence": "high"|"medium"|"low",
    #     "reason": str}, ...]
    global_confidence: dict
    # → {"level": "high"|"medium"|"low",
    #    "weighted_total": float,
    #    "scores": {"area": float, "discovery": float,
    #               "unit": float, "biology": float},
    #    "details": {"unit_cv": float|None, "poly_a_truncations": int,
    #                "spacer_ratio": float, "is_fragment": bool}}

    # ── 跨节点错误追加（Reducer: operator.add，支持并行节点安全追加）──
    errors: Annotated[list, operator.add]
```

**字段总数**：17 个（含 `errors` 减缩器字段）。

---

## 四、已攻克的节点 — 状态对照表与实现逻辑

### 4.1 节点总览

| # | 蓝图设计层 | LangGraph 节点 | 状态 | 核心算法 |
| --- | --- | --- | --- | --- |
| 1 | Precheck Layer | `validator_node` | ✅ Done | 三路证据综合判定 |
| 2 | Region Parsing Layer | `parser_node` | ✅ Done | 滑窗扫描定位 + Augustus 碎片鲁棒 |
| 3a | Repeat Discovery (路线 A) | `kmer_discovery_node` | ✅ Done | K-mer 频谱距离峰值检测 |
| 3b | Repeat Discovery (路线 B) | `tandem_repeat_node` | ✅ Done (P0-3) | 字符自相关周期检测 |
| 3c | Candidate Merge | `candidate_merge_node` | ✅ Done (P0-3) | ±10% 匹配 + 分数叠加 |
| 4 | Rough Segmentation | `rough_segmentation_node` | ✅ Done | 锚点选择 + Spacer 识别 |
| 5 | Boundary Refinement | `boundary_refinement_node` | 🟠 贪心滑窗 | 三分量评分微调（缺 DP） |
| 6 | Repeat Typing | `repeat_typing_node` | 🟠 贪心聚类 | aa 频率余弦相似度（缺 MSA） |
| 7 | Evidence Scoring | `evidence_scoring_node` | ✅ Done (P0-2) | 四维启发式打分 |
| 8 | Export Report | `export_report_node` | 🟠 基础版 | FASTA + JSON（缺 HTML/GFF3） |
| — | Controller | `route_after_validator` | 🟡 最小化 | `is_spidroin` 二元分支 |

### 4.2 各节点实现逻辑详解

#### Node 1: `validator_node` — 蛛丝蛋白候选判定

**位置**：`agent_graph.py` L102-192

| 证据 | 算法 | 阈值 |
| --- | --- | --- |
| 序列长度 | `len(seq)` | ≥ 200 aa（适应 Augustus 碎片） |
| GAPSQY 富集度 | `spidroin_enrichment(seq)` | ≥ 35% |
| 滑窗低熵区 | `has_low_entropy_region(seq)`：连续 ≥3 窗口 Shannon 熵 < 2.5 | 布尔 |
| Motif 组合 | `detect_spidroin_motifs(seq)`：poly-A / GGX / GPGXX / GA-rich | ≥ 2 类命中 |

**判定公式**：`is_spidroin = enrichment_pass AND (low_entropy_pass OR motif_types ≥ 2)`

**压测结果**：8 物种 130 条 Augustus 序列，通过率 95.4%（124/130），0 崩溃。

#### Node 2: `parser_node` — 区域划分

**位置**：`agent_graph.py` L195-266

- 调用 `region_tools.parse_regions(seq)`，执行真实滑窗扫描。
- 输出 NTD / central_region / CTD 坐标 + `region_confidence`。
- Augustus 碎片鲁棒：短序列 → 全 central_region；无头无尾 → `is_fragment=True`；滑窗失败 → `fallback_ratio`（5%/90%/5%）。

#### Node 3a: `kmer_discovery_node` — K-mer 周期发现（路线 A）

**位置**：`agent_graph.py` L269-332

- 调用 `kmer_tool.kmer_period_discovery(repeat_seq)`。
- 基于 K-mer 频谱在不同距离上的峰值检测候选周期。
- 输出 `kmer_candidates`（典型 score 0.5~3.0）和 `kmer_top_motifs`。
- **局限**：单路 K-mer 的 score 值普遍偏低（典型 1~3），远低于 evidence_scoring 的 10.0 阈值。

#### Node 3b: `tandem_repeat_node` — 串联重复自相关检测（路线 B，P0-3 新增）

**位置**：`agent_graph.py` L462-514

**核心辅助函数**：`_tandem_autocorrelation()` (L337-459)

**算法**：

$$AC(p) = \frac{1}{n-p} \sum_{i=0}^{n-p-1} \mathbb{1}[seq_i = seq_{i+p}]$$

| 步骤 | 说明 |
| --- | --- |
| **数据转换** | 序列 → `numpy.frombuffer(..., dtype=np.uint8)` 字节数组 |
| **自适应步长** | ≤3000 aa: step=1; ≤8000 aa: step=2; >8000 aa: step=3 |
| **搜索范围** | min_period=20, max_period=min(500, len(seq)//3) |
| **背景估计** | 全部 AC 值的中位数（蛛丝蛋白典型背景 0.10~0.20） |
| **峰值检测** | 局部极大值（±3 邻域）且 AC > background + 0.03 |
| **谐波标记** | 若 $p_2 \approx k \times p_1$（$k \geq 2$ 整数，误差 <10%）且 $p_1$ 得分更高 → 标记 |
| **得分映射** | `score = clamp(excess × n_copies, 0, 15)` |

**输出**：`tandem_candidates`（Top-10，典型 score 5~15）。

#### Node 3c: `candidate_merge_node` — 候选合并引擎（P0-3 新增）

**位置**：`agent_graph.py` L517-616

| 规则 | 说明 |
| --- | --- |
| **双路匹配** | 两路 period 差异 ≤ ±10% → 合并，`score = kmer_score + tandem_score` |
| **单路保留** | 无匹配的候选保留原始 score 和 source 标签 |
| **排序截取** | 按 score 降序排列，取 Top 5 |

**增益机制**：双路确认的候选天然获得分数叠加（kmer ~2 + tandem ~12 = ~14），使 evidence_scoring 的 discovery 维度从 0.20 跃升至 1.00。

#### Node 4: `rough_segmentation_node` — 粗略切分

**位置**：`agent_graph.py` L968-1091

- **候选来源**（P0-3 更新）：优先读取 `merged_candidates`，回退到 `kmer_candidates`。
- **锚点选择**：`_select_anchor_motif()` — 综合频次接近度 × 生物学权重（`_bio_weight()`），优先 k=4~8。
- **Motif 库**：`GLOBAL_MOTIF_CONFIG` 四分类（spider_crystal, spider_amorphous, bombyx_crystal, bombyx_amorphous），供锚点选择与边界精修共用。
- **锚点定位**：`get_kmer_positions()` → 硬锚点。
- **弹性插值**：`_build_anchors_with_types()` — 大间隙进行 `_check_gap_composition()` 生物学成分审查后决定插值或标记 Spacer。
- **碎片合并**：过短尾部碎片（<0.3P）并入前一单元。
- **生物学审查**：`_biological_validity_check()` — 检查 Spacer 占比、长度 CV、极端长度单元。

#### Node 5: `boundary_refinement_node` — 边界精修

**位置**：`agent_graph.py` L1227-1326

- 在 rough_units 相邻 repeat_unit 交界处，[-15,+15] 滑动窗口微调。
- **三分量评分**：`total = α·Motif锚定 + β·长度惩罚 + γ·一致性`
  - α=1.0：`_motif_boundary_score()` — 边界点是否紧邻已知 Motif 首尾
  - β=0.5：`_length_penalty_score()` — 左右单元长度接近周期 P
  - γ=0.3：`_composition_similarity()` — 余弦相似度（末尾/开头 20 aa 频率向量）
- **Spacer 保护**：任一侧为 spacer 则跳过，严禁滑动。
- **局限**：贪心逐对调整，无全局最优保证。

#### Node 6: `repeat_typing_node` — 聚类分型

**位置**：`agent_graph.py` L1420-1472

- `_greedy_cluster()`：贪心聚类，`cosine_similarity(aa_freq_vector) ≥ 0.85` 且长度差异 <10% → 同簇。
- 共识序列：取簇内最接近平均长度的序列作为代表（非真正 MSA 共识）。
- 架构字符串：如 `"A-A-B-spacer-A-C"`。
- **局限**：贪心分配顺序敏感；无层次聚类/HDBSCAN；共识序列为代表序列而非 MSA 真实共识。

#### Node 7: `evidence_scoring_node` — 四维证据评分（P0-2）

**位置**：`agent_graph.py` L1475-1718

| 维度 | 权重 | 数据来源 | 打分规则 |
| --- | --- | --- | --- |
| **A. area** | 0.2 | `region_confidence.repeat` | high→1.0, medium→0.5, 其他→0.2；`is_fragment` ×0.8 |
| **B. discovery** | 0.3 | `merged_candidates` (或 `kmer_candidates`) | max_score >10→1.0, 5~10→0.6, <5→0.2, 空→0.0 |
| **C. unit** | 0.3 | `refined_units` 长度 CV | CV <0.1→1.0, 0.1~0.25→0.6, ≥0.25→0.2, <2 单元→0.2 |
| **D. biology** | 0.2 | poly-A 截断 + spacer 占比 | 满分 1.0；poly-A(≥4)每个-0.05(上限-0.3)；spacer>20%-0.3, 10~20%-0.1 |

**综合等级**：`weighted_total = A×0.2 + B×0.3 + C×0.3 + D×0.2`；≥0.75→high, 0.5~0.75→medium, <0.5→low

**单元级置信度**：长度偏差 <10%→high, 10~25%→medium, >25%→low；含典型 Motif 提升一级。Spacer 固定 low。

#### Node 8: `export_report_node` — 导出

**位置**：`agent_graph.py` L1721-1810

- **FASTA**：每个 refined_unit 一条记录，defline 含坐标和类型。
- **JSON**：宏观统计 + 单元详情 + 聚类分型 + `global_confidence` + per-unit confidence + errors。
- **输出目录**：`output_results/`。

#### 条件路由: `route_after_validator`

**位置**：`agent_graph.py` L1817-1827

- `is_spidroin == True` → `parser_node`
- `is_spidroin == False` → `END`

---

## 五、文件清单与依赖

### 5.1 代码文件

| 文件 | 角色 | 行数 | 状态 |
| --- | --- | --- | --- |
| `pipline/agent_graph.py` | **LangGraph 主图**（10 节点 + 条件路由 + 批处理 + 测试） | ~2154 | 活跃开发 |
| `pipline/region_tools.py` | **独立工具模块**（Shannon 熵、富集度、滑窗、区域划分、Motif 检测） | ~300 | ✅ 稳定 |
| `pipline/kmer_tool.py` | **K-mer 周期发现核心**（纯计算，不依赖 LangGraph） | ~350 | ✅ 稳定 |
| `pipline/spidroin_agent_mvp.py` | Phase 1 独立 MVP（已被 region_tools.py 取代核心功能） | ~300 | 遗留，可归档 |
| `tests/batch_validate_augustus.py` | Augustus 碎片批量压测脚本 | — | ✅ 稳定 |

### 5.2 `region_tools.py` 公开函数

| 函数 | 用途 | 调用方 |
| --- | --- | --- |
| `shannon_entropy(seq)` | 计算氨基酸 Shannon 熵 | `validator_node` |
| `spidroin_enrichment(seq)` | GAPSQY 富集度 | `validator_node` |
| `sliding_window_profile(seq)` | 滑窗特征扫描 | `validator_node` |
| `parse_regions(seq)` | NTD/Repeat/CTD 滑窗划分 | `parser_node` |
| `detect_spidroin_motifs(seq)` | 多 Motif 组合检测 | `validator_node` |
| `has_low_entropy_region(seq)` | 低熵区存在性检测 | `validator_node` |
| `SPIDROIN_AA_SET` | 蛛丝特征氨基酸集合常量 | `validator_node` |

### 5.3 `kmer_tool.py` 公开函数

| 函数 | 用途 | 调用方 |
| --- | --- | --- |
| `kmer_period_discovery(seq)` | K-mer 频谱周期发现 | `kmer_discovery_node` |
| `get_kmer_positions(seq, kmer)` | 获取指定 K-mer 在序列中的所有位置 | `rough_segmentation_node` |

### 5.4 `agent_graph.py` 内部关键常量与辅助函数

| 名称 | 类型 | 位置 | 说明 |
| --- | --- | --- | --- |
| `GLOBAL_MOTIF_CONFIG` | dict | ~L619 | 四分类 Motif 库（spider_crystal, spider_amorphous, bombyx_crystal, bombyx_amorphous） |
| `_ALL_MOTIF_PATTERNS` | list | ~L656 | 扁平化 Motif 列表（从 GLOBAL_MOTIF_CONFIG 展开） |
| `_SILK_AA_SET` | set | ~L661 | 丝蛋白特征氨基酸集合 `{A,G,P,Q,S,Y}` |
| `_BOUNDARY_MOTIF_LIBRARY` | list | ~L1097 | 边界精修专用 Motif 库（权重提升 0.5） |
| `_bio_weight(kmer)` | func | ~L664 | K-mer 生物学权重（Motif 子串匹配 + poly-A 富集 + 全丝蛋白特征 aa） |
| `_select_anchor_motif(...)` | func | ~L701 | 锚点 Motif 选择（频次接近度 × 生物学权重 × k 值偏好） |
| `_check_gap_composition(...)` | func | ~L760 | 间隙序列生物学成分审查（判定 Spacer vs 漏切） |
| `_build_anchors_with_types(...)` | func | ~L807 | 弹性插值 + Spacer 识别 |
| `_biological_validity_check(...)` | func | ~L918 | 切分结果生物学漏洞审查 |
| `_tandem_autocorrelation(...)` | func | ~L337 | 自相关周期检测核心算法 |
| `_greedy_cluster(...)` | func | ~L1356 | 贪心聚类（aa 频率余弦相似度） |
| `_refine_boundary(...)` | func | ~L1177 | 单边界滑动窗口精修 |

### 5.5 数据与输出

| 路径 | 说明 |
| --- | --- |
| `pipline/parsed_spidroins.json` | 预处理测试数据（129 条序列，8 物种） |
| `output_results/*.fasta` | 每条序列的切分单元 FASTA |
| `output_results/*.json` | 每条序列的完整分析报告 JSON |
| `data/*/augustus_output.aa` | 原始 Augustus 预测数据（8 物种） |

### 5.6 依赖

- **Python 3.10+**
- `langgraph`（StateGraph 状态机框架）
- `numpy`（向量化运算，用于自相关检测和统计）
- `biopython`（序列 I/O）
- **无外部生物信息二进制工具依赖**

---

## 六、冒烟测试阶段性成果

### 6.1 最新测试结果（P0-3 后，2026-04-01）

测试数据：`parsed_spidroins.json` 前 3 条序列。

| 序列 | 长度 | 双路 merged Top-1 | discovery | global | total |
| --- | --- | --- | --- | --- | --- |
| CySp_1.g1.t1 | 4370 | P=178, score=16.80 (kmer=1.80+tandem=15.00) | **1.00** | **high** | **0.94** |
| AgSp_1.g2.t1 | 10540 | P=98, score=16.78 (kmer=1.78+tandem=15.00) | **1.00** | **medium** | **0.64** |
| MaSp_1.g3.t1 | 3020 | P=80, score=13.64 (kmer=1.80+tandem=11.84) | **1.00** | **high** | **0.82** |

### 6.2 P0-2 → P0-3 进步对比

| 指标 | P0-2 (单路 kmer) | P0-3 (双路并行) | 变化 |
| --- | --- | --- | --- |
| CySp_1 discovery 维度 | 0.20 (score=1.8) | **1.00** (score=16.80) | +0.80 |
| CySp_1 global_confidence | medium (0.70) | **high (0.94)** | +0.24 |
| MaSp_1 global_confidence | medium (0.58) | **high (0.82)** | +0.24 |
| AgSp_1 global_confidence | medium (0.52) | **medium (0.64)** | +0.12 |

---

## 七、当前已知缺陷（极重要 ⚠️）

### 7.1 【严重】AgSp_1 子周期过度切分 — 谐波折叠问题

**现象**：

- P0-2 时 AgSp_1 使用 P=414 切出 40 个单元（合理）。
- P0-3 后，tandem 自相关在 P=98 处产生最强信号（AC 值更高），合并后 P=98 排首位。
- 结果：101 个短单元（原来 40 个），CV 从 0.14 恶化至 0.275，Subtype 从 6 个膨胀至 9 个。

**根因**：

- $4 \times 98 = 392 \approx 414$，P=98 是真实周期 ~414 的约 1/4 分频。
- 自相关算法的数学性质：若 P 是真实周期，则 P/k 处也会出现峰值，且当 k 较小时（如 k=4），P/k 处的峰值可能因更多的位移匹配而更强。
- 当前谐波标记逻辑（`_tandem_autocorrelation` Phase 4）只标记**整数倍**关系，不检测**整数分频**关系。

**修复方向**（P1-4 任务）：

1. 在谐波标记阶段增加**向上折叠**：若 $p_1 \approx p_2 / k$（$k \geq 2$），且 $p_2$ 也是候选，则将 $p_1$ 的分数转移至 $p_2$。
2. 或在 `candidate_merge_node` 中引入**周期倍数合并**逻辑。
3. 或给短周期一个惩罚因子（如 period < 50 时 score ×0.5）。

### 7.2 【中等】Biology Score poly-A 假阳性惩罚

**现象**：

- CySp_1 和 MaSp_1 的 biology 维度为 0.70（满分 1.0 扣了 0.30）。
- 原因：大量 repeat_unit 以 `AAAA` 开头或结尾，触发了 poly-A 截断检测惩罚。
- 但对于 MaSp/CySp 类蛛丝蛋白，poly-A 晶体区是**自然的重复边界标志**，并非截断伪影。

**根因**：

- 当前规则无条件将 `seq[:4] == "AAAA"` 或 `seq[-4:] == "AAAA"` 视为截断证据。
- 缺乏区分"自然 poly-A 边界"与"Augustus 人为截断"的机制。

**修复方向**（P1-6 任务）：

1. 引入 **poly-A boundary motif 白名单**：如果 poly-A 出现在锚点 Motif 位置（与 rough_seg 的锚点一致），则豁免惩罚。
2. 或检查 poly-A 是否在**相邻单元中重复出现**（重复出现 = 自然边界而非截断）。

### 7.3 【轻微】短周期噪声进入 Top-5

**现象**：tandem 自相关在 period=20~23 处产生较高信号，进入 `merged_candidates` Top-5。

**根因**：蛛丝蛋白氨基酸组成偏性（GAPSQY 占 50%+）导致极短周期的随机自相关偏高。

**修复方向**：增加 `min_period` 阈值（如 30），或对 period < 40 的候选施加惩罚系数。

### 7.4 【轻微】boundary_refinement_node 仍读 kmer_candidates 而非 merged_candidates

**现象**：`boundary_refinement_node` 的 L1243 读取 `kmer_candidates` 来获取 P 值，而非 `merged_candidates`。

**影响**：当 merged_candidates 的 Top-1 周期与 kmer_candidates 的 Top-1 不同时，精修使用的 P 值可能不一致。

**修复**：改为 `merged_candidates[0]["period"]` 优先，回退 `kmer_candidates`。

---

## 八、鲁棒性处理（Augustus 脏数据）

| 场景 | 处理策略 | 涉及节点 |
| --- | --- | --- |
| 序列 < 200 aa | Validator 直接拦截，输出拦截原因 | `validator_node` |
| 序列 < 100 aa (窗口不足) | `parse_regions` 整体视为 central_region | `parser_node` |
| 无头无尾碎片 | NTD/CTD 坐标归零，`region_confidence.is_fragment=True` | `parser_node` |
| 滑窗无法区分 NTD/CTD | fallback_ratio (5%/90%/5%) 保底 | `parser_node` |
| 中央区为空 | 各下游节点 early-return 空结果 + 追加 error | 全链路 |
| K-mer 分析异常 | try-except 包裹，追加 error，返回空 candidates | `kmer_discovery_node` |
| 自相关分析异常 | try-except 包裹，追加 error，返回空 candidates | `tandem_repeat_node` |
| 无候选周期 | 整段作为单一 repeat_unit 回退 | `rough_segmentation_node` |
| 无合适锚点 Motif | 等步长 P 切分回退 | `rough_segmentation_node` |
| 锚点不足 (<2) | 等步长 P 切分回退 | `rough_segmentation_node` |
| 无 refined_units | 直接返回空结果 | `repeat_typing_node`, `evidence_scoring_node` |
| errors 并行写入 | `Annotated[list, operator.add]` 减缩器保证无覆盖 | 全链路 |

---

## 九、下一步核心攻坚路线图

### 9.1 优先级排序

| 优先级 | 编号 | 任务 | 预估 | 解决的核心缺口 |
| --- | --- | --- | --- | --- |
| **P1** | 4 | **谐波折叠 & 子周期抑制** | 0.5 天 | 防止子周期排首位导致过度切分（如 AgSp 98→414） |
| **P1** | 5 | **Boundary Refinement DP 升级** | 2 天 | 全局最优切分 → unit CV 改善 |
| **P1** | 6 | **Biology Score 白名单优化** | 0.5 天 | 区分自然 poly-A 边界 vs 截断 → 减少假阳性惩罚 |
| **P1** | 7 | **Repeat Typing 升级** | 2 天 | 层次聚类 + MSA 真实共识序列 |
| **P2** | 8 | **Controller Agent 动态决策树** | 1 天 | 5 步条件路由 |
| **P2** | 9 | **HTML/GFF3 导出** | 1 天 | 可视化报告 + 基因组浏览器兼容格式 |
| **P2** | 10 | **家蚕 Fib-H 端到端验证** | 0.5 天 | 跨物种兼容性 |
| **P3** | 11 | **boundary_refinement_node 读 merged_candidates** | 0.1 天 | 修复缺陷 7.4 |

### 9.2 P1-4 谐波折叠 — 实施要点

**目标**：让 AgSp_1 的 merged_candidates Top-1 从 P=98 恢复到 P≈414。

**方案 A**（推荐）：在 `_tandem_autocorrelation()` Phase 4 增加**向上折叠**：

```text
对于每对候选 (p_small, p_large):
  如果 p_large / p_small ≈ 整数 k (k≥2, 误差<10%):
    如果 p_small 得分 > p_large 得分:
      将 p_small 的分数贡献（部分或全部）叠加到 p_large
      降低 p_small 的分数（如 ×0.3）
```

**方案 B**：在 `candidate_merge_node` 中后处理：

```text
对于 merged 结果，检测整数倍关系：
  如果 p1 ≈ p2/k，且两者都在 Top-5 中：
    合并为 p2，分数取较高者
```

### 9.3 P1-5 DP 边界精修 — 实施要点

**目标**：替代贪心逐对调整，提供全局最优切分。

- DP 状态：`dp[i]` = 在位置 i 设置边界的全局最优得分
- 转移：复用现有三分量评分（Motif 锚定 + 长度惩罚 + 一致性）
- 条件触发：当贪心调整比例 > 50% 时自动切换到 DP 路径
- 新增 `route_after_refinement` 条件路由

### 9.4 P1-6 Biology 白名单 — 实施要点

**目标**：CySp_1 和 MaSp_1 的 biology 从 0.70 恢复到 ≥0.90。

- 收集 rough_segmentation_node 使用的 anchor_motif。
- 如果 poly-A 出现在锚点 Motif 附近（±5 aa），视为自然边界，豁免惩罚。
- 或统计 poly-A 在所有单元中的出现频率：>50% 单元都有 → 自然特征而非截断。

---

## 十、快速启动指南

### 10.1 运行命令

```bash
# 冒烟测试（3 条序列，含双路并行 + 证据评分）
cd pipline && python agent_graph.py

# Augustus 碎片全量压测（130 条，8 物种）
cd .. && python tests/batch_validate_augustus.py
```

### 10.2 数据位置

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

### 10.3 进度文档归档

| 文档 | 覆盖内容 |
| --- | --- |
| `md/SpidroinRepeatAgent_Context_Handover.md` | V1 交接文档（2026-03-31，7 节点时代） |
| `md/SpidroinRepeatAgent_Context_Handover_V2.md` | **本文档**（2026-04-01，10 节点时代） |
| `md/SpidroinRepeatAgent_进度_20260331_v3.md` | P0-1 实现记录 |
| `md/SpidroinRepeatAgent_进度_20260331_v4.md` | P0-1 补充记录 |
| `md/SpidroinRepeatAgent_进度_20260401_P02_EvidenceScoring.md` | P0-2 证据评分节点实现 |
| `md/SpidroinRepeatAgent_进度_20260401_P03_ParallelDiscovery.md` | P0-3 双路并行 + 合并引擎 |
