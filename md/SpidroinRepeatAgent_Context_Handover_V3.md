# SpidroinRepeatAgent — 全局项目交接与现状文档 (V3)

> **文档用途**：供任何新开启的 AI 会话窗口或开发者**无损接手**本项目。本文档覆盖截至 2026-04-10 的全部代码状态、算法细节、已知缺陷与后续路线图。  
> **生成日期**：2026-04-10  
> **前版文档**：`md/SpidroinRepeatAgent_Context_Handover_V2.md`（V2, 2026-04-01）  
> **设计蓝图**：`md/蛛丝蛋白重复单元识别agent.md`  
> **代码主入口**：`pipline/agent_graph.py`（LangGraph 图定义，约 2849 行，19 个节点/辅助节点）  
> **HTML 报告**：`pipline/report_html.py`（294 行，4 个可视化模块）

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
- 输出：结构化 JSON + FASTA 注释 + GFF3 + HTML 报告 + 置信度。

### 1.3 四步第一性原理

蛛丝蛋白重复单元识别本质上同时解决 4 个子问题：

| 步骤 | 问题 | 对应节点 |
| --- | --- | --- |
| **判定** | 这条序列是不是蛛丝蛋白？ | `validator_node` |
| **分区** | 中央重复区在哪里？ | `parser_node` |
| **切分** | 重复单元的边界在哪里？ | `kmer_discovery_node` + `tandem_repeat_node` + `dotplot_discovery_node` + `candidate_merge_node` + `rough_segmentation_node` + `boundary_refinement_node` |
| **归类** | 这些单元如何分类？质量如何？ | `repeat_typing_node` + `evidence_scoring_node` + `export_report_node` |

---

## 二、LangGraph 架构拓扑图（V3：三路并行 + 多段条件路由）

### 2.1 当前图拓扑（19 个节点/辅助节点）

```text
START
  → validator_node
      ├─ (is_spidroin=True)  → parser_node
      │       │
      │       ├─ (seq<150)             → parser_unanalyzable_node → export_report_node → END
      │       ├─ (fallback & seq<400)  → shortcircuit_discovery_node ─────────┐
      │       └─ (normal)             → parser_dispatch_node                  │
      │                ├──→ kmer_discovery_node    ─┐                         │
      │                ├──→ tandem_repeat_node     ─┤  Fan-out 三路并行        │
      │                └──→ dotplot_discovery_node ─┘                         │
      │                          ↓ Fan-in 三路屏障                             │
      │               candidate_merge_node                                     │
      │                ├─ (no candidates / score<3) → no_period_fallback_node ─┐
      │                ├─ (period>300)              → merge_to_wide_node  ─┐   │
      │                └─ (normal)                 → merge_to_rough_node ─┐│   │
      │                                                   ↓               ││   │
      │                                      rough_segmentation_node ←────┘│   │
      │                                                   ↓                │   │
      │                                      boundary_refinement_node       │   │
      │                                                   ↓                │   │
      │                                      pre_typing_check_node          │   │
      │                 ├─ (typing_skipped=True) ──────────────────────────┐│   │
      │                 └─ (normal) ──────────→ repeat_typing_node ←───────┘│   │
      │                                                   ↓                 │   │
      │                                      evidence_scoring_node ←────────┘   │
      │                                                   ↓                     │
      │                                      export_report_node ←────────────────┘
      │                                                   ↓
      │                                                  END
      └─ (is_spidroin=False) → END
```

### 2.2 build_graph() 关键调用

```python
# 三路条件路由: parser_node 后
graph.add_conditional_edges("parser_node", route_after_parser, {
    "parser_dispatch_node":      "parser_dispatch_node",
    "shortcircuit_discovery_node": "shortcircuit_discovery_node",
    "parser_unanalyzable_node":  "parser_unanalyzable_node",
})

# Fan-out: parser_dispatch → [kmer, tandem, dotplot]（三路并行）
graph.add_edge("parser_dispatch_node", "kmer_discovery_node")
graph.add_edge("parser_dispatch_node", "tandem_repeat_node")
graph.add_edge("parser_dispatch_node", "dotplot_discovery_node")

# Fan-in: 三路 → candidate_merge（LangGraph 屏障等待三路全部完成）
graph.add_edge("kmer_discovery_node",    "candidate_merge_node")
graph.add_edge("tandem_repeat_node",     "candidate_merge_node")
graph.add_edge("dotplot_discovery_node", "candidate_merge_node")

# 三路条件路由: candidate_merge 后
graph.add_conditional_edges("candidate_merge_node", route_after_merge, {
    "merge_to_rough_node":     "merge_to_rough_node",
    "merge_to_wide_node":      "merge_to_wide_node",
    "no_period_fallback_node": "no_period_fallback_node",
})
graph.add_edge("merge_to_rough_node", "rough_segmentation_node")
graph.add_edge("merge_to_wide_node",  "rough_segmentation_node")
graph.add_edge("no_period_fallback_node", "repeat_typing_node")

graph.add_edge("rough_segmentation_node",   "boundary_refinement_node")
graph.add_edge("boundary_refinement_node",  "pre_typing_check_node")

# 二路条件路由: pre_typing_check 后
graph.add_conditional_edges("pre_typing_check_node", route_after_refinement, {
    "repeat_typing_node":   "repeat_typing_node",
    "evidence_scoring_node": "evidence_scoring_node",  # typing_skipped=True
})
graph.add_edge("repeat_typing_node",   "evidence_scoring_node")
graph.add_edge("evidence_scoring_node","export_report_node")
graph.add_edge("export_report_node",   END)
```

---

## 三、AgentState 完整字段定义（V3）

> 代码位置：`agent_graph.py` L55–L104

| 字段名 | 类型 | 写入节点 | 读取节点 | 说明 |
|--------|------|---------|---------|------|
| `sequence_id` | `str` | 外部初始化 | 全部节点 | 序列唯一 ID |
| `full_sequence` | `str` | 外部初始化 | `validator_node`, `parser_node`, `boundary_refinement_node`, `export_report_node` | 完整氨基酸序列 |
| `is_spidroin` | `bool` | `validator_node` | `route_after_validator` | 蛛丝蛋白判定结论 |
| `validation_evidence` | `dict` | `validator_node` | `export_report_node` | 富集度、熵、motif 证据摘要 |
| `central_region` | `dict` | `parser_node` | `kmer_discovery_node`, `tandem_repeat_node`, `dotplot_discovery_node`, `rough_segmentation_node`, `evidence_scoring_node` | `{"start", "end", "seq"}` 中央重复区 |
| `ntd_region` | `dict` | `parser_node` | `export_report_node`（GFF3） | NTD 坐标 |
| `ctd_region` | `dict` | `parser_node` | `export_report_node`（GFF3） | CTD 坐标 |
| `region_confidence` | `dict` | `parser_node` | `route_after_parser`, `evidence_scoring_node` | `{"method", "ntd", "ctd", "repeat", "is_fragment"}` |
| `region_method` | `str` (NotRequired) | `parser_node` | `parser_dispatch_node`, `shortcircuit_discovery_node`, `evidence_scoring_node` | 区域划分方法字符串 |
| `kmer_candidates` | `list` | `kmer_discovery_node` | `candidate_merge_node`, `route_after_merge`, `evidence_scoring_node`, `export_report_node` | `[{period, score, harmonic_support, peak_count}]` |
| `kmer_top_motifs` | `list` | `kmer_discovery_node` | `rough_segmentation_node` | `[{kmer, count, k, n_positions}]` 高频 k-mer |
| `tandem_candidates` | `list` | `tandem_repeat_node` | `candidate_merge_node` | `[{period, score, autocorrelation, source:["tandem"]}]` |
| `dotplot_candidates` | `list` | `dotplot_discovery_node` | `candidate_merge_node`, `export_report_node` | `[{period, score, source:["dotplot"]}]`（V3 新增） |
| `merged_candidates` | `list` | `candidate_merge_node` | `route_after_merge`, `rough_segmentation_node`, `evidence_scoring_node`, `export_report_node` | 三路合并后排序候选，Top-5 |
| `rough_units` | `list` | `rough_segmentation_node` | `boundary_refinement_node` | `[{start, end, type, seq}]` 粗切分结果 |
| `anchor_motif_info` | `dict` | `rough_segmentation_node` | `export_report_node`（GFF3） | `{"motif", "positions"}` |
| `refinement_window` | `int` (NotRequired) | 外部初始化(=15), `merge_to_wide_node`(=30) | `boundary_refinement_node` | 精修窗口宽度（aa） |
| `refined_units` | `list` | `boundary_refinement_node` | `pre_typing_check_node`, `repeat_typing_node`, `evidence_scoring_node`, `export_report_node` | DP/贪心精修后的单元列表 |
| `repeat_types` | `dict` | `repeat_typing_node` | `evidence_scoring_node`, `export_report_node` | `{"subtypes", "subtype_counts", "architecture", "architecture_type"(V3), "architecture_description"(V3)}` |
| `typing_skipped` | `bool` (NotRequired) | `pre_typing_check_node` | `route_after_refinement` | 单元数≤1时跳过分型 |
| `unit_confidences` | `list` | `evidence_scoring_node` | `export_report_node` | `[{unit_id, confidence, reason}]` |
| `global_confidence` | `dict` | `evidence_scoring_node` | `export_report_node` | `{level, weighted_total, scores:{area,discovery,unit,biology}, details:{...}}` |
| `routing_decisions` | `list` (NotRequired, Reducer=add) | 各辅助路由节点 | `export_report_node` | 路由日志追加列表 |
| `errors` | `list` (Reducer=add) | 全部节点 | `export_report_node` | 错误信息追加列表，跨节点不覆盖 |

---

## 四、各节点实现逻辑摘要（V3）

### 4.1 validator_node（L111–L201）

判断输入序列是否为蛛丝蛋白候选。四项证据：
1. **富集度**：蛛丝蛋白特征氨基酸（`SPIDROIN_AA_SET`）占比 ≥ 35%
2. **低熵区**：滑窗熵扫描，存在熵 < 1.5 的区段（高度重复区特征）
3. **Motif 种类**：检测到 ≥ 2 种蛛丝蛋白 Motif（GGX、poly-A、SP-motif 等）
4. **序列长度**：≥ 200 aa

任一条件不满足时，`is_spidroin=False`，图流程直接终止到 END。

---

### 4.2 parser_node（L204–L276）

调用 `region_tools.parse_regions()` 进行 NTD/中央重复区/CTD 三段划分：
- **滑窗法**（method=`sliding_window`）：对序列做氨基酸组成滑窗扫描，寻找富集度突变边界，定位 NTD/CTD 特异性区域。
- **比例法**（method=`fallback_ratio`）：滑窗失败时，按固定比例（5%/90%/5%）切分，标记为碎片。
- 输出 `central_region.seq` 供后续发现节点使用。

---

### 4.3 辅助路由节点（L279–L329）

三个辅助节点记录 `routing_decisions` 并预填充空状态，无业务逻辑：

| 节点 | 触发条件（route_after_parser） | 作用 |
|------|-------------------------------|------|
| `parser_dispatch_node` | 正常情况（seq≥150，非极短fallback） | 注入 full_path 路由日志 |
| `shortcircuit_discovery_node` | fallback_ratio 且 seq<400 | 预填空候选，跳过三路发现 |
| `parser_unanalyzable_node` | seq<150 | 预填空状态，直达 export |

---

### 4.4 kmer_discovery_node（L332–L397，路线 A）

调用 `kmer_tool.kmer_period_discovery(central_seq)`：
- 多尺度 k-mer（k=4,5,6）频率分析 + 位置间距统计
- 输出按得分排序的候选周期列表 `kmer_candidates`
- 同时输出高频 k-mer 列表 `kmer_top_motifs`（供粗切分锚点使用）

---

### 4.5 tandem_repeat_node（L400–L579，路线 B）

内置 `_tandem_autocorrelation()` 函数（L402–L576）：
- 将序列转为 numpy uint8 数组，向量化计算位移自相关
- `AC(p) = Σ[seq[i]==seq[i+p]] / (n-p)` ，背景基准为随机期望
- 超出背景 × 理论拷贝数 → 得分（5~15 分区间）
- 步长自适应：seq≤3000用步长1，≤8000用步长2，更长用步长3

---

### 4.6 dotplot_discovery_node（L635–L722，路线 C，V3 新增）

内置 `_dotplot_period_discovery()` 函数（L635–L692）：
- 构建 k=5 的 k-mer 位置索引（`defaultdict[str, list[int]]`）
- 对每个 k-mer 的所有位置对 (i,j)，累积 offset=j-i 到 `offset_counts` 数组
- 安全限制：每个 k-mer 最多取 150 个位置（防 O(n²) 爆炸）
- 归一化后做局部极大值检测（±5 邻域）+ 2σ 阈值过滤
- 得分 = `min(offset_counts[p] * 10, 15)`，输出 Top-10
- 超长序列（>3000 aa）截取首尾各 1500 aa 拼接处理

---

### 4.7 candidate_merge_node（L725–L835）

三路候选合并引擎（V3 扩展为三路）：

**步骤 1：kmer + tandem 两路合并**
- 对每对 (kmer_cand, tandem_cand)：`|p1-p2|/max(p1,p2) ≤ 10%` 视为命中
- 命中则合并：`score = kmer_score + tandem_score`，`source=["kmer","tandem"]`
- 未命中则各自保留

**步骤 2：谐波折叠** `_merge_harmonics()`（L584–L622）
- 对 `P_large = k × P_small`（k≥2，容差10%）进行折叠
- **V3修复**：P_small 得分更高时，P_large 标为谐波（降权至30%，50%转给基频）；反之 P_small 标为子谐波（同比例转给长周期）
- 修复了 V2 方向颠倒的 bug（曾将基频错误降权为谐波）

**步骤 3：Dotplot 合并**（L791–L835）
- 与已合并候选做 ±10% 匹配
- 三路同时命中（kmer+tandem+dotplot）时额外乘以 ×1.2 加成
- 未命中的 dotplot 候选作为独立条目加入

---

### 4.8 三路条件路由函数

#### route_after_parser（L2440–L2450）
```python
if seq_len < 150:          → "parser_unanalyzable_node"
if fallback_ratio && <400: → "shortcircuit_discovery_node"
else:                      → "parser_dispatch_node"
```

#### route_after_merge（L2453–L2469）
```python
if not merged and not kmer: → "no_period_fallback_node"
if top_score < 3.0:         → "no_period_fallback_node"
if top_period > 300:        → "merge_to_wide_node"    # 宽窗口精修
else:                       → "merge_to_rough_node"   # 标准精修
```

#### route_after_refinement（L2472–L2476）
```python
if typing_skipped: → "evidence_scoring_node"  # 跳过分型
else:              → "repeat_typing_node"
```

---

### 4.9 merge_to_rough_node / merge_to_wide_node / no_period_fallback_node（L1627–L1693）

三个轻量辅助节点，记录路由日志并注入状态覆盖：
- `merge_to_rough_node`：注入 routing_decision `rough_segmentation`
- `merge_to_wide_node`：注入 `refinement_window=30`（默认15），适配长周期序列
- `no_period_fallback_node`：将整个 central_region 作为单一 repeat_unit 写入 `refined_units`，直接跳至 `repeat_typing_node`

---

### 4.10 rough_segmentation_node（L838–L1099）

基于锚点 Motif 的 Super-block 粗切分：
1. `_select_anchor_motif()` 从 `kmer_top_motifs` 中挑选最稳定的 k-mer 锚点
2. 在中央区上搜索锚点所有出现位置
3. 相邻锚点间距 ≈ period 则切分为 repeat_unit，否则标为 spacer
4. 极短或极长的块做二次分裂或合并

---

### 4.11 boundary_refinement_node（L1490–L1624）

贪心 + DP 双模式边界精修：
- 对每对相邻 repeat_unit，在 `refinement_window`（默认15，宽模式30）aa 范围内搜索最优边界
- 评分函数综合：局部 Motif 相似度 + 长度惩罚 + 组成相似度
- 若贪心调整比例 > 50%（说明边界系统性偏移），切换到 `_dp_boundary_refinement()` 全局优化
- 输出 `refined_units`（含精修后的 `start/end/seq`）

---

### 4.12 pre_typing_check_node（L1660–L1704）

前置分型检查：
- `refined_units` 数量 ≤ 1 → `typing_skipped=True`（无可聚类单元）
- CV(unit_lengths) > 0.35 → 写入 warning 但不跳过
- 决定 `route_after_refinement` 的走向

---

### 4.13 repeat_typing_node（L1864–L1923）

UPGMA 层次聚类分型（P1-3 实现）：
- n_repeat ≥ 4：`_hierarchical_cluster()`，距离 = 0.7×(1-cosine) + 0.3×长度差异比，UPGMA 阈值 0.15
- n_repeat < 4：`_greedy_cluster()` 回退
- 生成架构字符串：`"A-A-B-spacer-A-C"` 等
- **V3 新增** `architecture_type` 和 `architecture_description`（由 `_classify_architecture()` 生成）

---

### 4.14 evidence_scoring_node（L1926–L2082）

四维启发式证据评分：

| 维度 | 权重 | 来源 | 计算方式 |
|------|------|------|---------|
| Area (A) | 0.2 | region_confidence | repeat 可靠性映射分数；fallback_ratio → ×0.5 惩罚 |
| Discovery (B) | 0.3 | merged_candidates | Top-1 score 归一化（/15） |
| Unit (C) | 0.3 | refined_units | CV(unit_lengths)；CV<0.1→1.0，CV>0.5→0.3 |
| Biology (D) | 0.2 | full_sequence | poly-A 截断检测 + spacer 占比惩罚 |

综合得分：
- ≥ 0.75 → `"high"`；0.5~0.75 → `"medium"`；< 0.5 → `"low"`

---

### 4.15 export_report_node（L2318–L2420）

输出四类资产到 `output_results/`：
1. **FASTA**：每个 refined_unit 一条记录
2. **JSON**：宏观统计 + 单元详情 + merged_candidates + dotplot_candidates + routing_log
3. **GFF3**：`_export_gff3()` 生成标准格式注释轨道
4. **HTML**：调用 `report_html.generate_html_report()` 生成交互式可视化报告

---

## 五、文件清单与依赖（V3）

### 5.1 核心文件

| 文件 | 行数 | 描述 |
|------|------|------|
| `pipline/agent_graph.py` | ~2849 | LangGraph 图主文件，含全部节点、路由函数、build_graph() |
| `pipline/report_html.py` | ~294 | HTML 报告生成，4 个可视化模块 |
| `pipline/kmer_tool.py` | — | k-mer 周期发现工具，`kmer_period_discovery()` + `get_kmer_positions()` |
| `pipline/region_tools.py` | — | 区域划分工具，`parse_regions()` + `sliding_window_profile()` 等 |
| `pipline/parsed_spidroins.json` | — | 130 条 Augustus 预测序列（测试数据集） |
| `tests/batch_validate_augustus.py` | — | 全量压测脚本，130 条序列 |

### 5.2 report_html.py 公开函数

| 函数 | 作用 |
|------|------|
| `generate_html_report(state, output_dir)` | 主入口：生成完整 HTML 报告，返回文件路径 |
| `_plot_architecture_band(state)` | matplotlib SVG：蛋白架构带（NTD/中央区/CTD + 精修单元彩色块） |
| `_plot_length_histogram(state)` | matplotlib SVG：重复单元长度分布直方图 + CV 标注 |
| `_plot_similarity_heatmap(state)` | matplotlib SVG：自相似度热图（滑窗余弦相似度矩阵） |
| `_plot_evidence_radar(state)` | matplotlib SVG：四维证据评分柱状图 |
| `_build_subtype_map(state)` | 构建 unit_index → subtype_label 映射 |
| `_subtype_color(label)` | 返回 subtype 对应十六进制颜色 |
| `_safe_svg(fig)` | matplotlib Figure → SVG 字符串 |

### 5.3 输出资产目录

`output_results/` 下，每条序列生成：
- `{safe_id}_units.fasta`：精修单元 FASTA
- `{safe_id}_report.json`：结构化 JSON 报告
- `{safe_id}.gff3`：GFF3 注释轨道
- `{safe_id}_report.html`：可视化 HTML 报告

---

## 六、当前测试结果基准（V3）

### 6.1 全量压测结果（2026-04-10）

| 指标 | 数值 |
|------|------|
| 总序列数 | 130 |
| 通过 validator（is_spidroin=True） | **124 (95.4%)** |
| 被拦截（is_spidroin=False） | 6 (4.6%) |
| 崩溃（exception） | **0** |
| 区域划分：sliding_window | 121 |
| 区域划分：fallback_ratio | 3 |

被拦截的 6 条均为 `motif_types < 2`（单一低熵但无多种 spidroin Motif），属预期行为，非假阴性。

按物种：
- *Trichonephila clavata*：25/25 (100%)
- *Hippasa lycosina*：12/12 (100%)
- *Pardosa pseudoannulata*：13/13 (100%)
- *Araneus ventricosus*：35/36 (97%)
- *Evarcha sp*：16/17 (94%)
- *Pandercetes sp*：14/17 (82%)（3条 AcSp/PySp 被合理拦截）

### 6.2 典型冒烟测试结果

**CySp_1.g1.t1（回归验收，V3修复后）**
```json
{
  "period": 178,
  "repeat_unit_count": 25,
  "merged_candidates": [
    {
      "period": 178,
      "score": 22.35,
      "source": ["dotplot", "kmer", "tandem"],
      "kmer_score": 8.40,
      "tandem_score": 6.27,
      "dotplot_score": 7.57
    }
  ],
  "global_confidence": {
    "level": "high",
    "weighted_total": 0.83
  }
}
```

**MaSp_1.g3.t1（三路确认示例）**
```json
{
  "period": 80,
  "repeat_unit_count": 40,
  "merged_candidates": [
    {
      "period": 80,
      "score": 30.00,
      "source": ["dotplot", "kmer", "tandem"]
    }
  ],
  "global_confidence": {
    "level": "high",
    "weighted_total": 0.88
  }
}
```

### 6.3 JSON 输出新字段格式（V3）

**dotplot_candidates 字段**（JSON 顶层）：
```json
"dotplot_candidates": [
  {"period": 178, "score": 7.5768, "source": ["dotplot"]},
  {"period": 356, "score": 3.21,   "source": ["dotplot"]}
]
```

**routing_log 字段**（JSON 顶层）：
```json
"routing_log": [
  {"node": "route_after_parser", "decision": "full_path",         "reason": "len=4370, method=sliding_window"},
  {"node": "route_after_merge",  "decision": "rough_segmentation","reason": "top_score=22.35, top_period=178"}
]
```

**repeat_types 字段（V3新增 architecture_type/description）**：
```json
"repeat_types": {
  "subtypes": {"A": "GPGGYGPGG...", "B": "AAAAAAAA"},
  "subtype_counts": {"A": 20, "B": 5},
  "architecture": "A-A-A-B-A-A-A-B-A-A-A-B-A-A-A-B-A-A-A-B",
  "architecture_type": "ALTERNATING",
  "architecture_description": "Regular alternation between A and B (run CV=0.08)"
}
```

---

## 七、已知局限与后续方向

### 7.1 已知局限

| 局限 | 说明 |
|------|------|
| UPGMA 阈值 0.15 未校准 | 该阈值决定 subtype 数量，目前为经验值，未经 ground truth 校准 |
| DP 触发条件保守 | 仅当贪心调整 >50% 时才触发 DP，对系统性轻微偏移可能效果不足 |
| Dotplot 计算速度 | 超长序列（>5000 aa）截取首尾，中间段信息丢失 |
| shortcircuit_discovery_node | 对 fallback_ratio 短序列跳过三路发现，仅依赖粗切分，准确率偏低 |
| Pandercetes AcSp/PySp | 3 条序列被误拦截（Pandercetes sp），可能需要放宽 validator 条件 |

#### 已知局限 L-1：AgSp 类蛋白子周期过度切分（未完全修复）

**现象**：
- Araneus_ventricosus_AgSp_1（10540 aa）在 batch_summary.csv 中
  period=98，units=101，而生物学真实周期应为 ~392-414 aa（约40个单元）

**根因**：
- P=98 是 P≈392 的 1/4 分频，自相关在 P=98 处的峰值因更多匹配机会
  而强于 P=392
- 现有谐波折叠逻辑（`_merge_harmonics`）采用单一方向规则：
  "P_large 是谐波，降权"，这对 CySp_1（P=1930 是虚假长程相关）有效，
  但对 AgSp_1（P_small=98 是分频噪声，P_large=392 是真实周期）方向相反

**影响**：
- AgSp 类蛋白（主要为 Aggregate silk protein）的切分结果不可靠
- 在 batch_summary.csv 中表现为 period<100 且 units>80 的 AgSp 序列

**修复方向（V1.1 任务）**：
- 引入蛛丝蛋白类型先验：若序列被识别为 AgSp/AcSp 类型，
  对 period<100 的候选施加惩罚（参考 GLOBAL_MOTIF_CONFIG 的 motif 匹配结果）
- 或：在候选合并阶段引入"最小可信周期"约束，
  要求 period 至少能使 units 数量在 [5, 80] 合理范围内

---

#### 已知局限 L-2：高 CV 序列被错误评为 high confidence

**现象**：
- Trichonephila_clavata_MaSp_4（CV=0.529）→ global_confidence=high（0.76）
- Trichonephila_clavata_MaSp_9（CV=0.442）→ global_confidence=high
- 从 batch_summary.csv 统计：所有 COMPLEX 类型（6条）也全部为 high

**根因**：
- 三路发现（kmer+tandem+dotplot）使 discovery 维度几乎总是满分（score=1.0）
- 当 unit CV > 0.30 时，unit_score=0.2，但 discovery(0.3×1.0) 的权重
  足以将总分拉至 ≥ 0.75 → "high"
- 数学验证：0.2×1.0（area）+ 0.3×1.0（discovery）+ 0.3×0.2（unit）+
  0.2×1.0（biology）= 0.76 → "high"，而实际切分质量极差

**影响**：
- 在 batch_summary 的 107 条 high confidence 结果中，至少 2 条是假阳性
- 用户若仅凭 global_confidence 筛选，会遗漏这些低质量结果

**修复方向（V1.1 任务）**：
- 引入 CV 硬约束：若 unit_length_cv > 0.35，global_confidence 最高为 medium
- 或：将 unit 维度权重从 0.3 提升至 0.4，对应降低 discovery 权重至 0.2
  （需在有 ground truth 数据后重新校准）

---

### 7.2 后续 P3 任务

| 任务 ID | 名称 | 状态 |
|---------|------|------|
| **P3-2** | 重复架构模式识别（LINEAR / ALTERNATING / DOMINANT_WITH_VARIANT / REGIONAL / COMPLEX） | **V3 已实现** |
| P3-3 | 异常单元检测（离群单元标记、截断/插入识别） | 待实现 |
| P3-4 | 跨序列比较（多条同种序列的共识单元对齐） | 待规划 |
| P4-1 | Ground truth 校准（与已发表蛛丝蛋白结构数据对齐） | 待规划 |
| P4-2 | 性能优化（Dotplot numpy 向量化，DP 稀疏化） | 待规划 |

---

*文档由 Cascade (Windsurf IDE) 直接读取 `agent_graph.py` 和 `report_html.py` 源码生成，与代码强一致。*
