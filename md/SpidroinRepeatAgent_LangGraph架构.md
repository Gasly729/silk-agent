# SpidroinRepeatAgent — LangGraph 架构设计

---

## 一、架构概述

本文档描述将 SpidroinRepeatAgent 从线性流水线迁移至 **LangGraph** 框架后的系统架构。LangGraph 以 **有向图** 管理执行流程，核心概念包括：

| LangGraph 概念 | 在本项目中的对应 |
|---|---|
| **State** | `AgentState`（TypedDict），全局共享状态，流经每个节点 |
| **Node** | 每个处理步骤（Validator / Parser / KmerDiscovery 等） |
| **Edge** | 节点间的固定连接 |
| **Conditional Edge** | 条件路由，根据状态字段动态选择下一个节点 |
| **Reducer** | `Annotated[list, operator.add]`，防止列表字段被覆盖，改为追加 |

---

## 二、AgentState 定义

```python
class AgentState(TypedDict):
    sequence_id: str                              # 序列 ID
    full_sequence: str                            # 完整氨基酸序列
    is_spidroin: bool                             # 是否为蛛丝蛋白候选
    central_region: dict                          # {"start", "end", "seq"}
    kmer_candidates: list                         # [{period, score, ...}, ...]
    errors: Annotated[list, operator.add]          # 跨节点追加的错误信息
```

**设计要点：**
- `errors` 字段使用 `operator.add` 作为 Reducer，确保多个节点的错误信息追加而非覆盖。
- `central_region` 可能为空字典，下游节点必须做空值检查。
- 图处理**单条序列**，批量循环在图外部完成。

---

## 三、节点流转图

```
                    ┌─────────────────────────────────────────────┐
                    │           SpidroinRepeatAgent Graph         │
                    │                                             │
                    │   ┌───────────────────┐                     │
                    │   │   START (入口)     │                     │
                    │   └────────┬──────────┘                     │
                    │            │                                 │
                    │            ▼                                 │
                    │   ┌───────────────────┐                     │
                    │   │  validator_node    │ ← 蛛丝蛋白候选判定  │
                    │   │  (Phase 1 Mock)   │                     │
                    │   └────────┬──────────┘                     │
                    │            │                                 │
                    │    ┌───────┴────────┐                       │
                    │    │ Conditional     │                       │
                    │    │ Edge            │                       │
                    │    │ (is_spidroin?)  │                       │
                    │    └───┬────────┬───┘                       │
                    │        │        │                            │
                    │   True │        │ False                     │
                    │        ▼        ▼                            │
                    │   ┌─────────┐  ┌─────┐                      │
                    │   │ parser  │  │ END │ ← 非蛛丝，直接结束   │
                    │   │ _node   │  └─────┘                      │
                    │   │(Mock)   │                                │
                    │   └────┬────┘                                │
                    │        │                                     │
                    │        ▼                                     │
                    │   ┌───────────────────┐                     │
                    │   │ kmer_discovery    │ ← K-mer 周期发现器   │
                    │   │ _node            │   (路线 A 核心实现)   │
                    │   └────────┬──────────┘                     │
                    │            │                                 │
                    │            ▼                                 │
                    │       ┌─────────┐                            │
                    │       │   END   │                            │
                    │       └─────────┘                            │
                    └─────────────────────────────────────────────┘
```

---

## 四、各节点详细说明

### 4.1 validator_node（蛛丝蛋白候选判定）

| 项目 | 说明 |
|---|---|
| **状态** | 桩函数 / Mock |
| **输入** | `full_sequence` |
| **输出** | `is_spidroin: bool`, `errors: list` |
| **当前逻辑** | 检查序列长度 ≥ 500 且 GAPSQ 氨基酸占比 > 40% |
| **后续计划** | 接入 NTD/CTD HMM profile、典型 motif 组合检测、低复杂度 QC |

### 4.2 parser_node（区域划分）

| 项目 | 说明 |
|---|---|
| **状态** | 桩函数 / Mock（可选调用 Phase 1 的 `parse_regions`） |
| **输入** | `full_sequence` |
| **输出** | `central_region: {"start", "end", "seq"}`, `errors: list` |
| **当前逻辑** | 优先尝试调用 `spidroin_agent_mvp.parse_regions`，失败则按 5%/90%/5% 比例切分 |
| **后续计划** | 滑窗 Shannon 熵 + GAPSQ 富集度组合评分 |

### 4.3 kmer_discovery_node（K-mer 周期发现器 — 核心）

| 项目 | 说明 |
|---|---|
| **状态** | **已完整实现** |
| **输入** | `central_region["seq"]` |
| **输出** | `kmer_candidates: list`, `errors: list` |
| **算法** | 见下方第五节 |

---

## 五、K-mer 周期发现器算法（路线 A）

### 5.1 算法流程

```
中央重复区序列
      │
      ▼
  ┌──────────────────────┐
  │ Step 1: 提取 K-mer   │  k = 3 ~ 15 滑动窗口
  │ extract_kmers()      │  → {k: Counter}
  └──────────┬───────────┘
             │
             ▼
  ┌──────────────────────────────┐
  │ Step 2: 筛选高频 K-mer       │  每个 k 独立取 top 5%
  │ filter_high_frequency_kmers()│  且 count ≥ min_occurrences
  └──────────┬───────────────────┘
             │
             ▼
  ┌──────────────────────────────┐
  │ Step 3: 成对距离计算          │  对每个高频 K-mer：
  │ compute_pairwise_distances() │    → 获取所有出现位置
  │                              │    → 计算 C(n,2) 两两距离
  │                              │    (非仅相邻距离)
  └──────────┬───────────────────┘
             │
             ▼
  ┌──────────────────────────────┐
  │ Step 4: 距离峰值检测          │  频数统计 → 局部极大值
  │ find_distance_peaks()        │  → 显著峰值列表
  └──────────┬───────────────────┘
             │
             ▼
  ┌──────────────────────────────┐
  │ Step 5: 候选周期提取          │  谐波验证 (2P, 3P, 4P)
  │ find_candidate_periods()     │  → 合并 → 排序
  └──────────┬───────────────────┘
             │
             ▼
      候选重复单元长度列表
      [{period, score, harmonic_support}, ...]
```

### 5.2 关键设计决策

- **成对距离而非相邻距离**：蛛丝蛋白中央区的 motif 可能在单个重复单元内多次出现。仅计算相邻 K-mer 的间距会被"单元内重复"干扰。使用所有两两距离可以直接在距离分布中"看到"真实的重复周期峰值。
- **降采样策略**：位置数 > 500 时均匀降采样，避免 $O(n^2)$ 组合爆炸。
- **谐波验证**：如果 P 是真实周期，则 2P、3P 处也应有峰值。利用谐波一致性提升候选得分。
- **K-mer 范围 3~15**：短 K-mer 能够精确匹配，避免过长 K-mer 因变异导致无法命中。

---

## 六、文件结构

```
joker/silk/pipline/
├── agent_graph.py          # LangGraph 图定义（State / Nodes / Edges / Compile）
├── kmer_tool.py            # 纯 K-mer 计算模块（解耦，可独立测试）
├── spidroin_agent_mvp.py   # Phase 1 MVP（已完成，供 parser_node 调用）
├── parsed_spidroins.json   # Phase 1 输出数据
├── repeat_sequences/       # 各序列中央重复区 FASTA
├── generate_dotplots.R     # Dotplot 可视化（已完成）
└── output_plots/           # Dotplot 输出目录
```

---

## 七、运行方式

### 单条测试

```bash
cd joker/silk/pipline
python agent_graph.py
```

自动读取 `parsed_spidroins.json` 前 3 条记录运行。

### K-mer 工具独立测试

```bash
# 内置测试序列
python kmer_tool.py

# 指定 FASTA 文件
python kmer_tool.py repeat_sequences/Araneus_ventricosus_MaSp_1.g3.t1_repeat.fasta
```

### 批量处理（Python API）

```python
from agent_graph import build_graph, run_batch_from_json

graph = build_graph()
results = run_batch_from_json("parsed_spidroins.json", graph)
```

---

## 八、开发进度与路线图

| 阶段 | 模块 | 状态 |
|---|---|---|
| Phase 1 | Spidroin Validator | ✅ Mock 已接入 |
| Phase 1 | Region Parser | ✅ Mock 已接入（可调用 MVP） |
| Phase 1 | Dotplot (Visual) | ✅ 已完成 (R 脚本) |
| **Phase 2** | **K-mer 周期发现器（路线 A）** | **✅ 核心已实现** |
| Phase 2 | 串联重复检测器（路线 B） | ⬜ TODO |
| Phase 2 | 自相似矩阵（路线 C） | ⬜ TODO |
| Phase 2 | 多算法候选合并 (Integration) | ⬜ TODO |
| Phase 3 | Boundary Refinement (DP) | 🟥 CRITICAL TODO |
| Phase 3 | Repeat Typing (HDBSCAN) | ⬜ TODO |
| Phase 3 | Evidence Scoring | ⬜ TODO |

### 下一步优先级

1. **验证 K-mer 发现器**：用已知重复单元长度的蛛丝蛋白（如 MaSp）验证输出准确性
2. **实现 validator_node 真实逻辑**：接入 GAPSQ 富集度 + 典型 motif profile
3. **实现 parser_node 真实逻辑**：滑窗 Shannon 熵组合评分
4. **扩展图结构**：添加 tandem_repeat_node、dotplot_analysis_node（路线 B/C 并行）
5. **Boundary Refinement**：动态规划 + Motif 锚定（系统最关键的难点）

---

## 九、与总体架构的映射

| 总开发思路（6层 + 1中枢） | LangGraph 节点 | 当前状态 |
|---|---|---|
| Controller Agent | `route_after_validator` (Conditional Edge) | ✅ 基础路由 |
| Spidroin Validator | `validator_node` | ✅ Mock |
| Region Parser | `parser_node` | ✅ Mock |
| Repeat Discovery (路线A) | `kmer_discovery_node` | ✅ 已实现 |
| Repeat Discovery (路线B) | 待添加 `tandem_repeat_node` | ⬜ |
| Repeat Discovery (路线C) | 待添加 `dotplot_analysis_node` | ⬜ |
| Boundary Refinement | 待添加 `boundary_refinement_node` | 🟥 |
| Repeat Typing | 待添加 `repeat_typing_node` | ⬜ |
| Evidence Scoring | 待添加 `evidence_scoring_node` | ⬜ |
