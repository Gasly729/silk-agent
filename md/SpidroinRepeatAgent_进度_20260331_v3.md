# SpidroinRepeatAgent 开发进度 — 2026-03-31 v3

> 本次迭代：新增 `boundary_refinement_node`（边界精修节点），扩展 Motif 库兼容家蚕丝素

---

## 一、本次变更摘要

### 1.1 新增节点：`boundary_refinement_node`

在 `rough_segmentation_node` 之后、`END` 之前插入边界精修节点。该节点对相邻 `repeat_unit` 之间的交界点进行局部微调，消除粗略切分产生的边界毛刺。

### 1.2 Motif 边界特征库扩充

新增 `_BOUNDARY_MOTIF_LIBRARY`，统一蜘蛛丝与家蚕丝素的边界 Motif 识别：

```python
_BOUNDARY_MOTIF_LIBRARY = [
    # ── 蜘蛛丝：晶体区（Poly-A / Poly-GA）──
    ("AAAAAA", 3.0),  ("AAAAA", 2.5),  ("AAAA", 2.0),
    ("GAGAGA", 2.5),   ("GAGA", 2.0),   ("GAG", 1.5),
    # ── 蜘蛛丝：无定形区特征 ──
    ("GPGQQ", 2.5),   ("GPGXX", 2.0),  ("GPG", 1.8),
    ("QQGPG", 2.0),   ("QQ", 1.2),     ("GGX", 1.0),
    # ── 家蚕丝素重链 (Fib-H)：GAGAGS 晶体区 ──
    ("GAGAGS", 3.0),   ("GAGAGY", 2.8), ("GAGAG", 2.5),
    ("GAGYGA", 2.5),   ("GAGSGAG", 2.8),
    # ── 家蚕丝素：非晶区典型 ──
    ("TGSSGFGPY", 2.0), ("GAAS", 1.5),
]
```

### 1.3 AgentState 扩展

新增字段 `refined_units: list`，结构与 `rough_units` 一致（`{start, end, type, seq}`）。

---

## 二、边界精修算法评估

### 2.1 算法设计

对每对相邻 `repeat_unit` 的交界点，在 `[-15, +15]` 氨基酸残基的局部窗口内逐位滑动，计算综合评分：

$$\text{Score}(p) = \alpha \cdot M(p) + \beta \cdot \frac{L_{\text{left}}(p) + L_{\text{right}}(p)}{2} + \gamma \cdot C(p)$$

| 分量 | 符号 | 权重 | 含义 |
|---|---|---|---|
| Motif 锚定得分 | $M(p)$ | α=1.0 | 边界点 $p$ 是否紧邻 `_BOUNDARY_MOTIF_LIBRARY` 中某 Motif 的首/尾边缘 |
| 长度惩罚得分 | $L(p)$ | β=0.5 | 新边界导致的左/右单元长度与全局最佳周期 P 的偏差（越近越好） |
| 一致性得分 | $C(p)$ | γ=0.3 | 左单元末尾 20aa 与右单元开头 20aa 的氨基酸组成余弦相似度 |

**Spacer 保护**：任一侧为 `spacer` 的交界点严禁滑动，直接保留原始坐标。

### 2.2 辅助函数实现

| 函数 | 作用 |
|---|---|
| `_motif_boundary_score(seq, pos)` | 遍历 `_BOUNDARY_MOTIF_LIBRARY`，检查 pos 左右是否有 Motif 的首/尾恰好对齐，取最高权重 |
| `_length_penalty_score(unit_len, P)` | 返回 $\max(0, 1 - |l-P|/P)$，长度越接近 P 得分越高 |
| `_composition_similarity(seq_a, seq_b)` | 末尾/开头各 20aa 的氨基酸频率余弦相似度 |
| `_refine_boundary(full_seq, left_start, boundary, right_end, P)` | 核心：在窗口内逐位评分，返回最优 pos 和 score |

### 2.3 测试结果量化

| 序列 | 丝类型 | 粗略单元 | 精修调整边界数 | 调整比例 | 平均偏移 | 长度Δ |
|---|---|---|---|---|---|---|
| CySp_1 (P=178) | 管状腺丝 | 25 | 22/24 | 92% | 2.0 aa | 0 |
| AgSp_1 (P=414) | 聚合腺丝 | 43 | 16/42 | 38% | 6.1 aa | 0 |
| MaSp_1 (P=80) | 大壶状腺丝 | 40 | 39/39 | 100% | 1.2 aa | 0 |

**关键发现**：

- **CySp_1**：92% 的边界被微调，平均偏移仅 2.0 aa。说明粗略切分已经相当接近真实边界，精修仅做小幅校正。
- **AgSp_1**：仅 38% 被调整，平均偏移 6.1 aa（最大）。这反映了 AgSp 内部子结构的高变异性——很多边界已无明显 Motif 对齐信号，精修保守地选择不移动。
- **MaSp_1**：100% 被调整，平均偏移 1.2 aa（最小）。MaSp 的重复结构高度规则，几乎每个边界都能找到更优的 Motif 对齐点。
- **长度Δ均为 0**：精修是局部微调，不改变全局平均长度，只是在保持总覆盖长度不变的前提下优化个别边界位置。

### 2.4 精修后长度分布变化

| 序列 | 粗略 min/max/mean | 精修后 min/max/mean | 变化 |
|---|---|---|---|
| CySp_1 | 104/182/174 | 104/182/174 | min/max 不变，内部边界微调 |
| AgSp_1 | 131/414/245 | 137/428/245 | min ↑6, max ↑14（边界滑向 Motif 对齐点） |
| MaSp_1 | 42/88/75 | 38/85/75 | min ↓4, max ↓3（更精准地对齐到 poly-A 边界） |

---

## 三、当前图节点流转

```
START → validator_node
            ├─ (is_spidroin=True)  → parser_node → kmer_discovery_node
            │       → rough_segmentation_node → boundary_refinement_node → END
            └─ (is_spidroin=False) → END
```

| 节点 | 版本 | 说明 |
|---|---|---|
| `validator_node` | Mock | 长度 ≥ 500 + GAPSQ > 40% |
| `parser_node` | Mock | 调用 Phase 1 `parse_regions` 或 5%/90%/5% |
| `kmer_discovery_node` | v1 | 路线 A：K-mer 周期发现 |
| `rough_segmentation_node` | v2 | 生物学先验锚点 + 弹性 Spacer 识别 |
| `boundary_refinement_node` | **v1 (NEW)** | 局部滑动窗口 [-15,+15] + 三分量评分 |

---

## 四、Motif 库代码实现细节

系统现包含两套 Motif 库，各有不同用途：

### 4.1 粗略切分用：`_SPIDROIN_BOUNDARY_PATTERNS`

用于 `_bio_weight()` 计算锚点选择的生物学权重。仅包含蜘蛛丝模式（12 条）。

### 4.2 边界精修用：`_BOUNDARY_MOTIF_LIBRARY`

用于 `_motif_boundary_score()` 计算边界点的 Motif 锚定得分。包含**蜘蛛丝 + 家蚕丝素**共 19 条模式。

| 来源 | 模式 | 权重 | 生物学依据 |
|---|---|---|---|
| 蜘蛛丝·晶体区 | `AAAAAA` | 3.0 | MaSp/MiSp poly-A β-sheet 晶体核心 |
| 蜘蛛丝·晶体区 | `GAGAGA` | 2.5 | AcSp/TuSp GA-rich 晶体模式 |
| 蜘蛛丝·无定形区 | `GPGQQ` | 2.5 | MaSp β-turn 无定形区核心 motif |
| 蜘蛛丝·无定形区 | `GPG` | 1.8 | 通用 glycine-proline 转角 |
| **家蚕 Fib-H·晶体区** | `GAGAGS` | 3.0 | 家蚕重丝素 H-chain β-sheet 晶体六肽 |
| **家蚕 Fib-H·晶体区** | `GAGAGY` | 2.8 | 家蚕晶体区变体（酪氨酸终止） |
| **家蚕 Fib-H·晶体区** | `GAGSGAG` | 2.8 | 家蚕晶体-非晶交界七肽 |
| **家蚕 Fib-H·非晶区** | `TGSSGFGPY` | 2.0 | 家蚕非晶区典型 spacer 序列 |
| **家蚕 Fib-H·非晶区** | `GAAS` | 1.5 | 家蚕非晶区短 motif |

> **注意**：家蚕 motif 目前仅在**边界精修**阶段生效。粗略切分的锚点选择 (`_bio_weight`) 仍仅使用蜘蛛丝模式。如需完整支持家蚕数据，锚点选择阶段也需要扩展。

---

## 五、修改的文件

| 文件 | 变更 |
|---|---|
| `pipline/agent_graph.py` | 新增 `refined_units` 至 AgentState；新增 `_BOUNDARY_MOTIF_LIBRARY`（19 条蜘蛛丝+家蚕 Motif）；新增 `_motif_boundary_score` / `_length_penalty_score` / `_composition_similarity` / `_refine_boundary` / `boundary_refinement_node`；更新图结构（5 节点链）；更新控制台输出 |
| `md/SpidroinRepeatAgent_进度_20260331_v3.md` | 本文档 |

---

## 六、下一步计划

| 优先级 | 任务 | 备注 |
|---|---|---|
| P0 | Repeat Typing（聚类分型） | 对 refined_units 做 HDBSCAN 聚类 → A/B/C 亚型 → 共识序列 |
| P0 | 家蚕数据端到端验证 | 用 Bombyx mori Fib-H (GenBank AF226688) 测试全流程 |
| P1 | Validator/Parser 真实实现 | 替换 Mock |
| P1 | 多路 Discovery 并行（路线 B/C） | 串联重复检测 + 自相似矩阵 |
| P2 | Evidence Scoring + 最终报告输出 | 多证据融合打分 |
