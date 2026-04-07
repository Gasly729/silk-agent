# SpidroinRepeatAgent 开发进度 — 2026-03-31 v4

> 本次迭代：Phase 2 收官 + Phase 3 开启（统一 Motif 库 / 聚类分型 / 资产导出）

---

## 一、本次变更摘要

### 1.1 架构重构：统一全局 Motif 库

将原先散落在代码各处的 Motif 列表整合为 `GLOBAL_MOTIF_CONFIG` 单例配置：

```python
GLOBAL_MOTIF_CONFIG = {
    "spider_crystal":   [...],  # 6 条 — Poly-A, GA-rich
    "spider_amorphous": [...],  # 6 条 — GPG, QQ, GGX
    "bombyx_crystal":   [...],  # 5 条 — GAGAGS, GAGAGY, GAGSGAG
    "bombyx_amorphous": [...],  # 2 条 — TGSSGFGPY, GAAS
}
```

**受影响的消费者：**

| 消费者 | 旧数据源 | 新数据源 |
| --- | --- | --- |
| `_bio_weight()` 锚点选择 | `_SPIDROIN_BOUNDARY_PATTERNS` (12 条蜘蛛丝) | `_ALL_MOTIF_PATTERNS` (19 条统一库) |
| `_check_gap_composition()` Spacer 判定 | `_SPIDROIN_BOUNDARY_PATTERNS[:6]` | `GLOBAL_MOTIF_CONFIG["spider_crystal"] + ["bombyx_crystal"]` |
| `_motif_boundary_score()` 边界精修 | `_BOUNDARY_MOTIF_LIBRARY` (独立 19 条) | 从 `_ALL_MOTIF_PATTERNS` 派生 (权重 +0.5) + 2 条精修专用 |
| `_SILK_AA_SET` 氨基酸集合 | `_SPIDROIN_AA_SET = set("AGPQSY")` | `_SILK_AA_SET = set("AGPQSY")` (名称统一，含义不变) |

### 1.2 新增节点：`repeat_typing_node`

MVP 贪心聚类算法：
- 对 `refined_units` 中 `type=="repeat_unit"` 的序列两两比较
- 氨基酸组成余弦相似度 ≥ 0.85 **且** 长度差异 < 10% → 归入同一 Subtype
- 每个 Subtype 提取最接近平均长度的序列作为 Consensus
- 生成架构字符串（Architecture），如 `A-A-B-A-spacer-C`

输出至 `AgentState.repeat_types`：
```python
{
    "subtypes": {"A": "consensus_seq...", "B": "..."},
    "subtype_counts": {"A": 24, "B": 14},
    "architecture": "A-A-B-C-D-C-C-D-..."
}
```

### 1.3 新增节点：`export_report_node`

- **FASTA 导出**：每个 refined_unit 一条记录
  - Defline: `>{seq_id}_RU{idx}_start{start}_end{end}_type:{type}`
  - 序列 80 字符宽度换行
- **JSON 导出**：宏观统计 + 单元详情 + 聚类分型信息
- 输出目录：`output_results/`

### 1.4 AgentState 扩展

新增字段 `repeat_types: dict`。

---

## 二、全局 Motif 库与家蚕兼容性报告

### 2.1 GLOBAL_MOTIF_CONFIG 完整内容

| 类别 | 模式 | 权重 | 生物学依据 |
| --- | --- | --- | --- |
| **spider_crystal** | `AAAAAA` | 2.5 | MaSp/MiSp poly-A β-sheet 晶体核心 |
| spider_crystal | `AAAA` | 2.0 | 短 poly-A 晶体片段 |
| spider_crystal | `GAGAGA` | 2.0 | AcSp/TuSp GA-rich 晶体模式 |
| spider_crystal | `GAG` | 1.5 | GA 转角短 motif |
| spider_crystal | `AAG` | 1.5 | poly-A 晶体区末端 |
| spider_crystal | `GAA` | 1.5 | GA 晶体区起始 |
| **spider_amorphous** | `GPGQQ` | 2.0 | MaSp β-turn 无定形区核心 |
| spider_amorphous | `GPG` | 1.8 | 通用 glycine-proline 转角 |
| spider_amorphous | `GPGXX` | 1.5 | GPG 变体通配 |
| spider_amorphous | `QQGPG` | 1.8 | QQ-GPG 联合 motif |
| spider_amorphous | `QQ` | 1.3 | 谷氨酰胺二联体 |
| spider_amorphous | `GGX` | 1.2 | 甘氨酸二联体通配 |
| **bombyx_crystal** | `GAGAGS` | 3.0 | Fib-H β-sheet 晶体六肽（最高权重） |
| bombyx_crystal | `GAGAGY` | 2.8 | 晶体区酪氨酸变体 |
| bombyx_crystal | `GAGSGAG` | 2.8 | 晶体-非晶交界七肽 |
| bombyx_crystal | `GAGAG` | 2.5 | 晶体区核心五肽 |
| bombyx_crystal | `GAGYGA` | 2.5 | Y-G-A 变体 |
| **bombyx_amorphous** | `TGSSGFGPY` | 2.0 | 非晶区典型 spacer 序列 |
| bombyx_amorphous | `GAAS` | 1.5 | 非晶区短 motif |

### 2.2 家蚕兼容性评估

**当前状态**：家蚕 GAGAGS/GAGAGY 模式已在以下环节生效——

| 环节 | 是否生效 | 说明 |
| --- | --- | --- |
| `_bio_weight()` 锚点选择 | ✅ 是 | `GAGAGS` 权重 3.0，在家蚕序列中将被优先选为锚点 |
| `_check_gap_composition()` Spacer 判定 | ✅ 是 | 晶体区 pattern 检查包含 bombyx_crystal |
| `_motif_boundary_score()` 边界精修 | ✅ 是 | 从统一库派生，GAGAGS 权重 3.5 (3.0+0.5) |
| Validator 蛛丝判定 | ⚠️ 部分 | GAPSQ 占比检查对家蚕也适用（G+A+S 富集），但阈值可能需调整 |

**待验证项**：

1. 家蚕 Fib-H 完整序列（GenBank AF226688）端到端测试尚未执行
2. 家蚕重复单元极长（~2500 aa），K-mer 周期发现器的周期上限需确认是否覆盖
3. Validator 的 GAPSQ > 40% 阈值对家蚕可能偏低（家蚕 G+A+S 占比通常 > 70%），但不影响通过

---

## 三、初步聚类分型结果分析

### 3.1 三条测试序列的分型结果

#### CySp_1 (P=178, 管状腺丝)

| Subtype | 数量 | Consensus 长度 | 说明 |
| --- | --- | --- | --- |
| A | 24 | 175 | 主体重复单元，高度均质 |
| B | 1 | 104 | 末端截断残余 |

- **架构**：`A-A-A-A-...-A-B` (24A + 1B)
- **解读**：CySp 重复区高度规则，仅末端有一个截短单元。单一 Subtype 主导，符合管状腺丝的已知特征。

#### AgSp_1 (P=414, 聚合腺丝)

| Subtype | 数量 | Consensus 长度 | 说明 |
| --- | --- | --- | --- |
| A | 2 | 413 | 长周期主体单元 |
| B | 1 | 295 | 中间长度变体 |
| C | 24 | 245 | 最多的亚型 |
| D | 14 | 207 | 第二多的亚型 |
| E | 1 | 417 | 长变体 |
| F | 1 | 137 | 末端截断 |

- **架构**：`A-A-B-C-D-C-C-D-C-C-C-C-C-D-C-C-C-C-C-C-C-C-C-D-D-D-D-D-D...`
- **解读**：AgSp 呈现**多 Subtype 交替架构**，C (24个) 和 D (14个) 为主导亚型。这与聚合腺丝的已知特征一致：AgSp 通常包含多个长度和组成不同的 sub-repeat 模块。6 个 Subtype 反映了真实的序列异质性，而非算法噪声。

#### MaSp_1 (P=80, 大壶状腺丝)

| Subtype | 数量 | Consensus 长度 | 说明 |
| --- | --- | --- | --- |
| A | 3 | 41 | 短变体（首/尾截断） |
| B | 36 | 79 | 主体重复单元 |
| C | 1 | 46 | 中间截断 |

- **架构**：`A-B-B-B-...-B-C-A-B-B-...-B-A`
- **解读**：MaSp 高度规则，B (36/40) 绝对主导。3 个 A 和 1 个 C 均为边界截断碎片。单一 Subtype 主导，符合 MaSp1 的经典特征。

### 3.2 聚类质量评估

| 指标 | CySp_1 | AgSp_1 | MaSp_1 | 评估 |
| --- | --- | --- | --- | --- |
| Subtype 数 | 2 | 6 | 3 | AgSp 多态性符合预期 |
| 主导 Subtype 占比 | 96% (A) | 56% (C) | 90% (B) | MaSp/CySp 高纯度，AgSp 异质 |
| 孤立单元 (n=1) 占比 | 4% | 7% | 2.5% | 均较低，聚类未过度碎片化 |
| 架构复杂度 | 低 | 高 | 低 | 与丝蛋白类型一致 |

### 3.3 贪心聚类 MVP 的已知局限

| 局限 | 影响 | 缓解方案 |
| --- | --- | --- |
| 贪心分配顺序依赖 | 第一个遇到的单元成为 cluster 代表，可能非最佳 | 后续可引入 centroid 更新机制 |
| 仅比较氨基酸组成 | 无法区分序列顺序不同但组成相同的变体 | 后续可加入编辑距离或 k-mer profile 比较 |
| 硬阈值 (sim>0.85, len_diff<10%) | 对某些丝蛋白可能过严或过松 | 后续可根据 P 和丝类型自适应调整 |
| 无真正的共识序列 | 当前只取代表序列，非 MSA 共识 | 后续可引入 MUSCLE/MAFFT 生成真实共识 |

---

## 四、当前图节点流转

```text
START → validator_node
            ├─ (is_spidroin=True)  → parser_node → kmer_discovery_node
            │       → rough_segmentation_node → boundary_refinement_node
            │       → repeat_typing_node → export_report_node → END
            └─ (is_spidroin=False) → END
```

| 节点 | 版本 | 阶段 | 说明 |
| --- | --- | --- | --- |
| `validator_node` | Mock | P1 | 长度 ≥ 500 + GAPSQ > 40% |
| `parser_node` | Mock | P1 | parse_regions 或 5%/90%/5% |
| `kmer_discovery_node` | v1 | P2 | K-mer 周期发现 |
| `rough_segmentation_node` | v2 | P2 | 生物学先验锚点 + Spacer 识别 |
| `boundary_refinement_node` | v1 | P2 | 滑动窗口边界精修 |
| `repeat_typing_node` | **v1 (NEW)** | **P3** | 贪心聚类分型 |
| `export_report_node` | **v1 (NEW)** | **P3** | FASTA + JSON 导出 |

---

## 五、导出资产清单

测试运行后在 `output_results/` 目录生成：

| 文件 | 大小 | 内容 |
| --- | --- | --- |
| `*_CySp_1.g1.t1_units.fasta` | 6.1 KB | 25 条 FASTA 记录 |
| `*_CySp_1.g1.t1_report.json` | 3.8 KB | 宏观统计 + 25 单元详情 + 分型 |
| `*_AgSp_1.g2.t1_units.fasta` | 13.5 KB | 43 条 FASTA 记录 |
| `*_AgSp_1.g2.t1_report.json` | 7.3 KB | 宏观统计 + 43 单元详情 + 6 Subtype |
| `*_MaSp_1.g3.t1_units.fasta` | 5.8 KB | 40 条 FASTA 记录 |
| `*_MaSp_1.g3.t1_report.json` | 5.3 KB | 宏观统计 + 40 单元详情 + 3 Subtype |

FASTA Defline 格式：`>{seq_id}_RU{idx}_start{start}_end{end}_type:{type}`

---

## 六、修改的文件

| 文件 | 变更 |
| --- | --- |
| `pipline/agent_graph.py` | 新增 `GLOBAL_MOTIF_CONFIG` 统一库；重构 `_bio_weight` / `_check_gap_composition` 引用统一库；`_BOUNDARY_MOTIF_LIBRARY` 改为从统一库派生；新增 `repeat_types` 至 AgentState；新增 `_aa_freq_vector` / `_cosine_similarity` / `_greedy_cluster` / `repeat_typing_node` / `export_report_node`；更新图结构（7 节点链）；更新控制台输出 |
| `md/SpidroinRepeatAgent_进度_20260331_v4.md` | 本文档 |
| `output_results/*.fasta` | 导出的重复单元 FASTA |
| `output_results/*.json` | 导出的结构化报告 JSON |

---

## 七、下一步计划

| 优先级 | 任务 | 备注 |
| --- | --- | --- |
| P0 | 家蚕 Fib-H 端到端验证 | 用 Bombyx mori Fib-H (AF226688) 测试全流程 |
| P0 | Validator/Parser 真实实现 | 替换 Mock，接入 HMM profile |
| P1 | 真实 MSA 共识序列 | 替换贪心代表序列，引入 MUSCLE/MAFFT |
| P1 | Evidence Scoring 节点 | 多证据融合打分 |
| P2 | 多路 Discovery 并行（路线 B/C） | 串联重复检测 + 自相似矩阵 |
| P2 | 自适应聚类阈值 | 根据 P 和丝类型动态调整 sim/len 阈值 |
