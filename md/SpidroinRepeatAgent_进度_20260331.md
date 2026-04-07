# SpidroinRepeatAgent 开发进度 — 2026-03-31

---

## 一、本次完成的工作

### 1. LangGraph 框架搭建（已完成）

将原有线性流水线迁移至 LangGraph 有向图架构：

- **AgentState**：定义全局 TypedDict 状态，包含 `sequence_id`, `full_sequence`, `is_spidroin`, `central_region`, `kmer_candidates`, `kmer_top_motifs`, `rough_units`, `errors`
- **Reducer 机制**：`errors` 字段使用 `Annotated[list, operator.add]` 防止跨节点覆盖
- **图编译**：`build_graph()` → `graph.compile()`

### 2. K-mer 周期发现器 — 路线 A（已完成）

文件：`pipline/kmer_tool.py`（纯计算模块，解耦可独立测试）

- 滑窗提取 k=3~15 全部 K-mer
- 百分位筛选高频 Motif（top 5%，最少 5 次出现）
- **成对距离计算**（Pairwise，非仅相邻）+ 降采样防组合爆炸
- 距离分布峰值检测 → 谐波验证 → 候选周期排序

### 3. 粗略切分节点 `rough_segmentation_node`（已完成）

文件：`pipline/agent_graph.py`

核心算法：
1. 从 `kmer_candidates` 取最佳周期 P
2. 从 `kmer_top_motifs` 选择锚点 Motif（k=4~8，出现次数最接近 seq_len/P）
3. 定位硬锚点 → 步长插值与防脱靶处理：
   - 间距 ∈ [0.8P, 1.2P]：正常保留
   - 间距 > 1.5P：以 P 为步长线性插值填补虚拟锚点
   - 间距 < 0.5P：忽略过近的次级锚点（同一单元内重复）
4. 尾部碎片（< 0.3P）并入前一个单元
5. 输出 `rough_units: [{start, end, seq}, ...]`

---

## 二、当前图节点流转

```
START → validator_node
            ├─ (is_spidroin=True)  → parser_node → kmer_discovery_node → rough_segmentation_node → END
            └─ (is_spidroin=False) → END
```

| 节点 | 状态 | 说明 |
|---|---|---|
| `validator_node` | Mock | 长度 ≥ 500 + GAPSQ > 40% |
| `parser_node` | Mock | 调用 Phase 1 `parse_regions` 或 5%/90%/5% 比例切分 |
| `kmer_discovery_node` | **已实现** | 路线 A 核心，输出候选周期 + 高频 Motif |
| `rough_segmentation_node` | **已实现** | 基于锚点的粗略切分 |

---

## 三、测试验证结果（3 条真实序列）

| 序列 | 丝类型 | 周期 P | 锚点 Motif | 切分单元数 | 长度 min/max/mean |
|---|---|---|---|---|---|
| CySp_1.g1.t1 | 管状腺丝 | 178 | `ASQSA` | 25 | 77 / 178 / 172 |
| AgSp_1.g2.t1 | 聚合腺丝 | 414 | `PAGP` | 42 | 207 / 547 / 251 |
| MaSp_1.g3.t1 | 大壶状腺丝 | 80 | `AAAAAG` | 40 | 42 / 88 / 75 |

**评估**：
- CySp：mean=172 ≈ P=178，切分均匀，符合预期
- MaSp：mean=75 ≈ P=80，典型 MaSp 重复单元范围
- AgSp：mean=251 偏离 P=414，说明该序列内部存在子结构变异，后续 Boundary Refinement 需要处理

---

## 四、与总体设计的对应关系

对照 `蛛丝蛋白重复单元识别agent.md` 中的总体架构：

| 总架构（6层 + 1中枢） | LangGraph 实现 | 进度 |
|---|---|---|
| Controller Agent | Conditional Edge (`route_after_validator`) | ✅ 基础路由 |
| Spidroin Validator | `validator_node` | ✅ Mock |
| Region Parser | `parser_node` | ✅ Mock |
| Repeat Discovery 路线1（K-mer） | `kmer_discovery_node` | ✅ 已实现 |
| Repeat Discovery 路线2（串联检测） | 待添加 `tandem_repeat_node` | ⬜ TODO |
| Repeat Discovery 路线3（自相似矩阵） | 待添加 `dotplot_node` | ⬜ TODO |
| **粗略切分（新增）** | **`rough_segmentation_node`** | **✅ 已实现** |
| Boundary Refinement | 待添加 `boundary_refinement_node` | 🟥 CRITICAL |
| Repeat Typing | 待添加 `repeat_typing_node` | ⬜ TODO |
| Evidence Scoring | 待添加 `evidence_scoring_node` | ⬜ TODO |

---

## 五、文件清单

```
joker/silk/pipline/
├── agent_graph.py            # LangGraph 图定义（4 节点 + 条件路由）
├── kmer_tool.py              # 纯 K-mer 计算模块
├── spidroin_agent_mvp.py     # Phase 1 MVP
├── parsed_spidroins.json     # Phase 1 输出（129 条序列）
├── repeat_sequences/         # 各序列中央重复区 FASTA
├── generate_dotplots.R       # Dotplot 可视化
└── output_plots/             # Dotplot 输出

joker/silk/md/
├── 蛛丝蛋白重复单元识别agent.md           # 总开发思路
├── SpidroinRepeatAgent_架构与进度.md       # 初始架构图
├── SpidroinRepeatAgent_LangGraph架构.md    # LangGraph 架构文档
└── SpidroinRepeatAgent_进度_20260331.md    # 本文档
```

---

## 六、下一步计划

**优先级从高到低：**

1. **Boundary Refinement（边界精修）** — 系统最核心难点
   - 基于 `rough_units` 做动态规划切分
   - Score = α·MSA_score + β·Motif_anchor − γ·Length_penalty
   - poly-A linker 规则、GPGXX spacer 规则

2. **Validator / Parser 真实实现**
   - 替换 Mock，接入滑窗 Shannon 熵 + GAPSQ 富集度组合评分

3. **多路并行 Discovery**
   - 添加串联重复检测器（路线 B）和自相似矩阵分析（路线 C）
   - 多算法候选合并与投票

4. **Repeat Typing（聚类分型）**
   - HDBSCAN 聚类 → A/B/C 亚型 → 共识序列 → 架构模式

5. **Evidence Scoring + 输出报告**
