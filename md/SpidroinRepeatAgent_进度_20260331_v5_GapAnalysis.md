# SpidroinRepeatAgent — 全局差距分析与开发规划

> 基准文档：《蛛丝蛋白重复单元识别agent.md》  
> 审查日期：2026-03-31  
> 审查范围：`pipline/agent_graph.py`, `pipline/kmer_tool.py`, `pipline/spidroin_agent_mvp.py`, `output_results/*`

---

## 一、当前进度盘点

### 1.1 代码资产清单

| 文件 | 角色 | 行数 | 说明 |
| --- | --- | --- | --- |
| `pipline/agent_graph.py` | **LangGraph 主图** | ~1440 | 7 节点 + 条件路由 + 批处理 + 控制台输出 |
| `pipline/kmer_tool.py` | K-mer 周期发现器 | ~365 | 纯计算模块，不依赖 LangGraph |
| `pipline/spidroin_agent_mvp.py` | Phase 1 独立 MVP | ~282 | 滑窗区域划分 + 批处理 + CSV/FASTA 导出 |
| `pipline/parsed_spidroins.json` | 测试数据 | — | 预处理的蛛丝蛋白序列 JSON |
| `output_results/*.fasta` | 导出资产 | 3 文件 | 精修后的重复单元 FASTA |
| `output_results/*.json` | 导出资产 | 3 文件 | 结构化报告 JSON |

### 1.2 六层流水线逐层对比

| # | MD 文档设计层 | 对应 LangGraph 节点 | 状态 | 实现度 | 关键缺口 |
| --- | --- | --- | --- | --- | --- |
| 1 | **Precheck Layer** (Spidroin Validator) | `validator_node` | 🟡 **Mock** | 20% | 无 NTD/CTD HMM 检测；无 motif 组合检测；无 confidence/evidence 结构输出 |
| 2 | **Region Parsing Layer** (NTD/Repeat/CTD) | `parser_node` | 🟡 **Mock** | 30% | LangGraph 节点仅用 5%/90%/5% 比例切分；`spidroin_agent_mvp.py` 有滑窗实现但未集成；无 HMM profile 路线；无 region_confidence |
| 3 | **Repeat Discovery Layer** (三路并行) | `kmer_discovery_node` + `rough_segmentation_node` | 🟠 **部分实现** | 35% | 仅实现路线 A (K-mer)；缺路线 B (串联重复检测器 T-REKS/XSTREAM 风格)；缺路线 C (自相似矩阵/Dotplot)；缺 Candidate Merge Engine |
| 4 | **Boundary Refinement Layer** | `boundary_refinement_node` | 🟢 **核心已实现** | 60% | 已有滑动窗口 + 三分量评分；缺真正的 DP 全局最优切分；缺 inter-unit MSA 得分；缺多算法证据融合 |
| 5 | **Repeat Typing Layer** | `repeat_typing_node` | 🟠 **MVP 已实现** | 40% | 贪心聚类可用；缺 hierarchical/HDBSCAN 高级聚类；缺 k-mer embedding/PLM 表征；缺 MSA 真实共识序列；缺 motif grammar |
| 6 | **Evidence Scoring Layer** | ❌ **缺失** | 🔴 **未实现** | 0% | 完全缺失；无区域层/发现层/单元层/生物学解释四维证据评分；无 global_confidence；无 per-unit confidence |
| 7 | **Output & Report Layer** | `export_report_node` | 🟠 **基础已实现** | 35% | 有 FASTA + JSON；缺 HTML 可读报告；缺可视化（架构图、长度分布、dotplot heatmap、repeat logo）；缺 GFF-like 输出 |
| — | **Controller / Planner Agent** | `route_after_validator` (条件路由) | 🟡 **最小化** | 15% | 仅有 is_spidroin 二元分支；缺动态决策树（Step 2~5 的条件路由）；缺参数自适应；缺失败回退路径 |

### 1.3 AgentState 对比

| MD 文档要求的字段 | 当前 AgentState | 状态 |
| --- | --- | --- |
| 序列原始信息 (id, sequence) | `sequence_id`, `full_sequence` | ✅ 已有 |
| 蛛丝验证标志 + 置信度 + 证据 | `is_spidroin` (bool only) | 🟡 缺 confidence/evidence |
| NTD/CTD 坐标 + region_confidence | `central_region` (dict, 仅 start/end/seq) | 🟡 缺 NTD/CTD 分离坐标；缺 region_confidence |
| 候选单元列表 (multi-source) | `rough_units` (单源：K-mer) | 🟡 缺多路 source 标注 |
| 精修单元列表 | `refined_units` | ✅ 已有 |
| 分型结果 (architecture) | `repeat_types` | ✅ 已有 |
| 全局置信度 | ❌ | 🔴 缺失 |
| 单元级置信度 | ❌ | 🔴 缺失 |

---

## 二、LangGraph 架构拓扑设计

### 2.1 当前拓扑（v4 已实现）

```text
START → validator_node
            ├─ (is_spidroin=True) → parser_node → kmer_discovery_node
            │       → rough_segmentation_node → boundary_refinement_node
            │       → repeat_typing_node → export_report_node → END
            └─ (is_spidroin=False) → END
```

**特征：线性链，仅 1 个条件分支。**

### 2.2 MD 文档目标拓扑（终极版）

```text
START → validator_node
            ├─ (is_spidroin=True, confidence≥medium) → parser_node
            │       ├─ route_after_parser:
            │       │   ├─ (central_region 明显 & 长度足够) → discovery_parallel_node
            │       │   │       ┌─ kmer_discovery_node (路线A)
            │       │   │       ├─ tandem_repeat_node  (路线B) ← 新增
            │       │   │       └─ self_similarity_node (路线C) ← 新增
            │       │   │       → candidate_merge_node             ← 新增
            │       │   └─ (central_region 不典型) → self_similarity_node → candidate_merge_node
            │       │
            │       → rough_segmentation_node
            │       → boundary_refinement_node
            │       │   ├─ route_after_refinement:
            │       │   │   ├─ (多算法边界一致) → repeat_typing_node
            │       │   │   └─ (边界冲突) → dp_refinement_node → repeat_typing_node ← 新增
            │       │
            │       → repeat_typing_node
            │       → evidence_scoring_node                        ← 新增
            │       → export_report_node → END
            │
            ├─ (is_spidroin=True, confidence=low) → parser_node → ... (同上，但标记需人工复核)
            └─ (is_spidroin=False) → END
```

### 2.3 节点对 AgentState 的读写权限

| 节点 | 读取 | 写入 |
| --- | --- | --- |
| `validator_node` | `full_sequence`, `sequence_id` | `is_spidroin`, `validation_evidence`*, `errors` |
| `parser_node` | `full_sequence`, `is_spidroin` | `central_region`*, `ntd_region`*, `ctd_region`*, `errors` |
| `kmer_discovery_node` | `central_region` | `kmer_candidates`, `kmer_top_motifs`, `errors` |
| `tandem_repeat_node`* | `central_region` | `tandem_candidates`*, `errors` |
| `self_similarity_node`* | `central_region` | `similarity_candidates`*, `errors` |
| `candidate_merge_node`* | `kmer_candidates`, `tandem_candidates`*, `similarity_candidates`* | `merged_candidates`*, `errors` |
| `rough_segmentation_node` | `central_region`, `kmer_candidates`, `kmer_top_motifs` | `rough_units`, `errors` |
| `boundary_refinement_node` | `central_region`, `rough_units`, `kmer_candidates` | `refined_units`, `errors` |
| `repeat_typing_node` | `refined_units` | `repeat_types`, `errors` |
| `evidence_scoring_node`* | ALL | `confidence_scores`*, `global_confidence`*, `errors` |
| `export_report_node` | ALL | `errors` (+ 文件系统副作用) |

> 标注 `*` 的字段/节点为**尚未实现**的设计。

### 2.4 Reducer 逻辑

| 字段 | Reducer | 原因 |
| --- | --- | --- |
| `errors` | `operator.add` | 多节点追加错误，不覆盖 |
| 其余字段 | 默认覆盖 | 每个字段由唯一节点写入，无竞争 |

---

## 三、技术债识别

### 3.1 偏离设计文档的关键技术债

| # | 技术债 | 严重度 | 偏离描述 | MD 文档要求 |
| --- | --- | --- | --- | --- |
| **TD-1** | Repeat Discovery 单路 | 🔴 高 | 仅有 K-mer 路线 A | 三路并行（K-mer + 串联重复 + 自相似矩阵）+ Candidate Merge Engine |
| **TD-2** | Validator/Parser 为 Mock | 🔴 高 | 简单阈值/比例切分 | HMM profile 检测 NTD/CTD + 滑窗复杂度 + confidence/evidence 结构输出 |
| **TD-3** | Evidence Scoring 完全缺失 | 🔴 高 | 无任何置信度评估 | 四维证据（区域/发现/单元/生物学）+ global_confidence + per-unit confidence |
| **TD-4** | Boundary Refinement 无 DP | 🟠 中 | 局部滑动窗口（贪心），无全局最优保证 | 动态规划切分（全局最优化目标函数） |
| **TD-5** | Repeat Typing 聚类原始 | 🟠 中 | 贪心 + 余弦相似度 | hierarchical/HDBSCAN + 多维特征向量 + MSA 共识序列 |
| **TD-6** | Controller Agent 最小化 | 🟠 中 | 仅 is_spidroin 二元分支 | 5 步动态决策树（序列特征→分析路径→参数调整→回退） |
| **TD-7** | 输出层不完整 | 🟡 低 | 仅 FASTA + JSON | HTML 报告 + 可视化（架构图/dotplot/长度分布/repeat logo）+ GFF |
| **TD-8** | 家蚕端到端未验证 | 🟡 低 | GLOBAL_MOTIF_CONFIG 已扩展但无 Bombyx 测试数据 | 用 Fib-H (AF226688) 全流程验证 |

### 3.2 当前实现的亮点（不应丢弃）

| 组件 | 亮点 |
| --- | --- |
| `GLOBAL_MOTIF_CONFIG` | 统一的四分类 Motif 库（spider_crystal/spider_amorphous/bombyx_crystal/bombyx_amorphous），设计清晰 |
| `_bio_weight()` | 生物学加权锚点选择，优先对齐晶体区/无定形区自然边界 |
| `_build_anchors_with_types()` | 弹性插值 + Spacer 识别，避免强行切断自然间隔区 |
| `_biological_validity_check()` | 内置生物学漏洞审查（spacer 比例、长度 CV、极端长度） |
| `boundary_refinement_node` | 三分量评分（Motif 锚定 + 长度惩罚 + 一致性）+ Spacer 保护 |
| `export_report_node` | 规范的 FASTA Defline + 结构化 JSON，可直接被下游工具消费 |

---

## 四、关键开发步骤拆解（Top 5 核心攻坚任务）

### 🥇 P0-1：Validator & Parser 真实实现

**目标**：替换两个 Mock 节点，使系统具备真正的蛛丝蛋白判定与区域划分能力。

**具体步骤**：

1. **`validator_node` 升级**
   - 集成 `spidroin_agent_mvp.py` 的 `spidroin_enrichment()` + `shannon_entropy()` 逻辑
   - 新增 motif 组合检测（检查 poly-A, GGX, GPGXX, QQ 共现）
   - 输出结构扩展：`is_spidroin` → `{is_spidroin, confidence: "high"/"medium"/"low", evidence: {...}}`
   - AgentState 新增 `validation_evidence: dict`
   - 可选（进阶）：接入 pyhmmer 做 NTD/CTD HMM profile 扫描

2. **`parser_node` 升级**
   - 将 `spidroin_agent_mvp.parse_regions()` 的滑窗逻辑直接移植到 LangGraph 节点中（不再 try/except import）
   - AgentState 的 `central_region` 扩展为包含 `ntd`, `ctd`, `repeat_region` 三段坐标 + `region_confidence`
   - 添加条件路由：`route_after_parser` — 中央区长度足够 → 主路径；否则 → 备用路径（降低发现参数敏感度）

**预估工作量**：1-2 天  
**生物学合理性**：确保家蚕等非典型丝蛋白不被 GAPSQ > 40% 误杀；低熵+高蛛丝富集的组合评分比单一阈值更稳健。

---

### 🥈 P0-2：Evidence Scoring 节点 — 从 0 到 1

**目标**：实现 MD 文档第七层 Evidence Scoring Agent，为每条序列和每个单元生成可追溯的置信度。

**具体步骤**：

1. **AgentState 新增**
   - `unit_confidences: list[dict]` — 每个 refined_unit 的置信度 `{index, score_0_to_1, level: "high"/"medium"/"low", evidence: [...]}`
   - `global_confidence: dict` — `{level, score, unit_confidence_summary: {high: N, medium: N, low: N}}`

2. **四维评分实现**
   - **A. 区域层证据**：中央区低复杂度是否明显（Shannon 熵）+ NTD/CTD 可靠性
   - **B. 重复发现证据**：K-mer 周期峰值显著性（score > 1.5？）+ 是否存在明显周期性
   - **C. 单元层证据**：长度稳定性（CV < 0.3）+ 相邻单元组成一致性 + motif 分布一致性
   - **D. 生物学解释证据**：是否存在不合理切分（poly-A 被截断到两个单元）+ spacer 比例合理性

3. **打分逻辑**
   - 每维 0~1 分，加权汇总 → 全局 0~1 分 → 映射到 high/medium/low
   - per-unit: 长度偏差 + 与共识序列相似度 + motif 完整性 → 0~1 分

4. **图结构更新**
   - 在 `repeat_typing_node` 之后、`export_report_node` 之前插入
   - `export_report_node` 的 JSON 输出自动包含 confidence 信息

**预估工作量**：1 天  
**生物学合理性**：多维证据融合避免单一指标误判；per-unit confidence 可标记异常单元供人工复核。

---

### 🥉 P0-3：多路 Repeat Discovery（路线 B + Candidate Merge）

**目标**：实现 MD 文档核心设计——三路并行检测中的路线 B（串联重复检测器），并构建 Candidate Merge Engine。

**具体步骤**：

1. **`tandem_repeat_node` — 路线 B**
   - 实现 T-REKS/XSTREAM 风格的串联重复检测：
     - 对中央区序列做 self-alignment（局部比对子串 vs 偏移子串）
     - 构建 repeat block 候选列表
     - 输出：`tandem_candidates: list[{start, end, period_estimate, score}]`
   - AgentState 新增 `tandem_candidates: list`

2. **`self_similarity_node` — 路线 C（可选，优先级稍低）**
   - 对中央区构建 self-similarity matrix（k-mer 共享矩阵）
   - 检测对角线平行条纹 → 估计周期和块边界
   - 输出：`similarity_candidates: list`

3. **`candidate_merge_node` — 多路合并引擎**
   - 合并来自 K-mer、Tandem、Self-Similarity 三路的候选
   - 多源支持 → 提升权重；单源但 motif 规则强 → 保留；边界冲突 → 标记延后
   - 输出统一的 `merged_candidates` 供 `rough_segmentation_node` 消费

4. **图结构更新**
   - 并行分支：`parser_node` → `[kmer_discovery_node, tandem_repeat_node]` → `candidate_merge_node` → `rough_segmentation_node`
   - LangGraph 支持 fan-out/fan-in 模式

**预估工作量**：2-3 天  
**生物学合理性**：单一 K-mer 路线对高度漂移的单元（如 AgSp 的长周期变体）容易脱靶；多路交叉验证可显著提高边界稳定性。

---

### 🏅 P1-4：Boundary Refinement 升级 — 动态规划全局最优

**目标**：在当前贪心滑动窗口的基础上，增加可选的 DP 全局优化路径。

**具体步骤**：

1. **DP 切分算法**
   - 状态：`dp[i]` = 在位置 i 设置边界的全局最优得分
   - 转移：`dp[j] = max(dp[i] + score(unit[i:j]))` for all valid i
   - Score 函数复用现有三分量（Motif 锚定 + 长度惩罚 + 一致性），增加 inter-unit MSA 得分
   - 回溯路径 → 全局最优切分方案

2. **条件路由**
   - `route_after_refinement`：如果当前滑动窗口的调整比例 > 50%（边界不稳定），走 DP 路径
   - 否则沿用现有贪心结果

3. **MSA 得分**
   - 对相邻若干单元做简化 MSA（pairwise alignment score 的平均值）
   - 作为 DP 评分的第四分量

**预估工作量**：2 天  
**生物学合理性**：DP 保证全局最优，避免"局部看起来不错但全局不协调"的边界（MD 文档原文）。

---

### 🏅 P1-5：Repeat Typing 升级 + 输出层完善

**目标**：增强聚类质量，补全输出格式。

**具体步骤**：

1. **聚类升级**
   - 替换贪心为 scipy hierarchical clustering（`scipy.cluster.hierarchy`）
   - 特征向量：aa composition + 长度 + motif counts（poly-A/GPG/GGX/GAGAGS 各自计数）
   - 可选：引入 HDBSCAN 自动确定簇数

2. **MSA 共识序列**
   - 每个 Subtype 内部做 pairwise alignment（Bio.pairwise2 或简化版）
   - 生成真实 consensus（而非当前的代表序列选取）

3. **输出层完善**
   - HTML 报告：序列摘要 + 架构图 + 长度分布直方图 + 分型表
   - GFF3 输出：标准注释格式，可导入 genome browser
   - 可视化（matplotlib）：长度分布 + dotplot（利用 `kmer_tool` 的距离矩阵）

**预估工作量**：2-3 天  
**生物学合理性**：真实共识序列和多维特征聚类对后续跨物种比较研究至关重要。

---

## 五、开发优先级总排序

| 优先级 | 任务编号 | 任务 | 预估 | 解决的技术债 | Phase |
| --- | --- | --- | --- | --- | --- |
| **P0** | **1** | Validator & Parser 真实实现 | 1-2 天 | TD-2 | Phase 2 收官 |
| **P0** | **2** | Evidence Scoring 从 0 到 1 | 1 天 | TD-3 | Phase 3 |
| **P0** | **3** | 多路 Repeat Discovery (路线 B + Merge) | 2-3 天 | TD-1 | Phase 3 |
| **P1** | **4** | Boundary Refinement DP 升级 | 2 天 | TD-4 | Phase 3 |
| **P1** | **5** | Repeat Typing 升级 + 输出层完善 | 2-3 天 | TD-5, TD-7 | Phase 3 |
| **P2** | — | Controller Agent 动态决策树 | 1-2 天 | TD-6 | Phase 3+ |
| **P2** | — | 家蚕 Fib-H 端到端验证 | 0.5 天 | TD-8 | Phase 3 |
| **P2** | — | 自相似矩阵路线 C | 1-2 天 | TD-1 | Phase 3+ |

---

## 六、下一步可执行建议

### 立即可执行（P0-1）

```
建议从 Validator & Parser 真实实现 开始，原因：
1. 它是整个流水线的入口，Mock 状态意味着所有下游结果
   建立在未经验证的假设上。
2. spidroin_agent_mvp.py 中已有 parse_regions() 的完整实现，
   移植到 LangGraph 节点工作量最小（约 50 行）。
3. 一旦 Parser 可靠，Evidence Scoring 的"区域层证据"维度
   就有了真实数据源。
```

**代码重构建议**：
- 将 `spidroin_agent_mvp.py` 的 `shannon_entropy()`, `spidroin_enrichment()`, `sliding_window_profile()`, `parse_regions()` 提取为独立模块 `region_tools.py`
- `validator_node` 和 `parser_node` 调用该模块，消除 try/except import
- AgentState 扩展：`central_region` → `{ntd: {start, end}, repeat_region: {start, end, seq}, ctd: {start, end}, region_confidence: {...}}`

---

## 七、生物学合理性审查

### 7.1 当前实现的生物学风险

| 风险 | 影响 | 缓解现状 | 建议 |
| --- | --- | --- | --- |
| Validator 使用简单阈值 (GAPSQ>40%) | 非典型丝蛋白被拒，或非丝蛋白被放行 | 阈值保守 | 引入 motif 组合检测 + 多证据投票 |
| Parser 使用固定比例 (5%/90%/5%) | NTD/CTD 长度可变（50~200aa），固定比例会截断或包含过多 | MVP 有滑窗但未集成 | 移植 parse_regions 到 LangGraph |
| 单路 K-mer 发现 | 对高变异序列（AgSp）的周期检测不稳定 | 生物学加权锚点选择 | 多路并行 + 候选合并 |
| 贪心聚类阈值硬编码 (sim>0.85, len<10%) | 不同丝类型最优阈值不同 | — | 根据 P 和丝类型自适应调整 |
| 无 poly-A 截断检测 | poly-A β-sheet 被切断到两个单元 | Motif 边界锚定部分缓解 | Evidence Scoring 中专项检查 |

### 7.2 设计文档中的 Motif Grammar 概念

MD 文档提出了**超越单 motif 统计的"语法"**概念：

> "不是单纯统计 motif，而是建立语法：某类 gly-rich motif 常跟某类 poly-A block 共现；某些 motif 之间有固定顺序偏好。"

当前实现中 `GLOBAL_MOTIF_CONFIG` 只是一个平铺的 pattern-weight 列表，**尚未实现 motif 间的顺序/共现关系建模**。这是 Phase 3+ 的长期目标，可通过 bigram/trigram motif 转移概率矩阵实现。

---

## 八、总结

### 整体完成度评估

| 维度 | 完成度 | 说明 |
| --- | --- | --- |
| LangGraph 框架骨架 | **85%** | 7 节点已注册，图编译运行稳定 |
| 核心生物学算法 | **40%** | K-mer + 滑动窗口边界精修 + 贪心聚类 |
| MD 文档 6 层设计覆盖 | **35%** | 4/6 层有实现（其中 2 层为 Mock），2 层缺失 |
| 端到端可用性 | **60%** | 可对蜘蛛丝数据跑完全流程并导出 FASTA/JSON |
| 生产级可靠性 | **20%** | 无 Evidence Scoring，无多路验证，Validator/Parser 为 Mock |

### 一句话定位

> **当前系统是一个"可运行的 Phase 2 原型"——骨架完整、核心路径畅通，但距离 MD 文档描述的"分层注释系统"还缺少多路发现、证据评分和真实的入口判定三个关键环节。**
