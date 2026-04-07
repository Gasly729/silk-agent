# SpidroinRepeatAgent 开发进度 — P0-3 多路 Repeat Discovery 并行化

> **日期**：2026-04-01  
> **任务编号**：P0-3  
> **目标**：实现双路并行周期发现（路线 A: K-mer + 路线 B: 串联重复自相关）+ 候选合并引擎

---

## 一、本次变更概述

### 1.1 核心交付

1. **`tandem_repeat_node`**（路线 B）：基于氨基酸字符自相关的轻量级串联重复检测器，与 `kmer_discovery_node` 并行执行。
2. **`candidate_merge_node`**：双路候选合并引擎，实现 ±10% 周期匹配 + 分数叠加。
3. **图拓扑重构**：从线性链升级为 Fan-out / Fan-in 并行结构。
4. **下游联动**：`rough_segmentation_node` 和 `evidence_scoring_node` 自动切换读取 `merged_candidates`。

### 1.2 变更文件清单

| 文件 | 变更类型 | 说明 |
| --- | --- | --- |
| `pipline/agent_graph.py` | 修改 | 新增 `_tandem_autocorrelation` 辅助函数 + `tandem_repeat_node` + `candidate_merge_node`（共约 300 行）；`AgentState` 新增 `tandem_candidates`、`merged_candidates`；图拓扑重构为并行分支；`rough_segmentation_node` 和 `evidence_scoring_node` 改读 `merged_candidates`；控制台输出增加双路摘要 |
| `md/SpidroinRepeatAgent_进度_20260401_P03_ParallelDiscovery.md` | 新建 | 本文档 |

---

## 二、AgentState 新增字段

```python
# Phase 2: 串联重复检测器输出
tandem_candidates: list  # [{period, score, autocorrelation, source:["tandem"], ...}]

# Phase 2: 候选合并输出
merged_candidates: list  # [{period, score, source:["kmer","tandem"], ...}]
```

### `merged_candidates` 结构示例

```json
{
  "period": 178,
  "score": 16.80,
  "source": ["kmer", "tandem"],
  "kmer_score": 1.80,
  "tandem_score": 15.00,
  "harmonic_support": 17
}
```

---

## 三、双路打分算法详解

### 3.1 路线 A — K-mer 周期发现器（已有）

基于 K-mer 频谱距离峰值检测，输出 `kmer_candidates`。典型 score 范围 0.5 ~ 3.0。

### 3.2 路线 B — 串联重复自相关检测器（新增）

#### 算法原理

对于每个候选周期 $p$，计算位移自相关值：

$$AC(p) = \frac{1}{n-p} \sum_{i=0}^{n-p-1} \mathbb{1}[seq_i = seq_{i+p}]$$

真正的串联重复会在正确周期处产生显著超出背景的峰值。

#### 实现细节

| 步骤 | 说明 |
| --- | --- |
| **数据转换** | 序列 → numpy uint8 字节数组（向量化比较加速） |
| **自适应步长** | ≤3000 aa: step=1; ≤8000 aa: step=2; >8000 aa: step=3 |
| **背景估计** | 全部 AC 值的中位数（蛛丝蛋白背景约 0.10~0.20） |
| **峰值检测** | 局部极大值（±3 邻域）且 AC > background + 0.03 |
| **谐波标记** | 若 $p_2 \approx k \times p_1$（k≥2 整数）且 $p_1$ 得分更高，标记为谐波 |

#### 得分映射（目标区间 5.0 ~ 15.0）

```text
excess = AC(p) - background
n_copies = len(seq) / p
score = clamp(excess × n_copies, 0, 15)
```

| excess | copies | score | 判定 |
| --- | --- | --- | --- |
| 0.10 | 30 | 3.0 | 中偏弱 |
| 0.20 | 30 | 6.0 | 中偏强 |
| 0.30 | 30 | 9.0 | 强 |
| 0.50 | 30 | 15.0 | 极强（封顶） |

### 3.3 候选合并引擎

| 规则 | 说明 |
| --- | --- |
| **双路匹配** | 两路 period 差异 ≤ ±10% → 合并，score = kmer_score + tandem_score |
| **单路保留** | 无匹配的候选保留原始 score 和 source 标签 |
| **排序截取** | 按 score 降序排列，取 Top 5 |
| **增益机制** | 双路确认的候选天然获得分数叠加优势（kmer ~2 + tandem ~10 = ~12，突破 10.0 阈值） |

---

## 四、图拓扑更新

```text
START
  → validator_node
      ├─ (is_spidroin=True) → parser_node
      │       ├──→ kmer_discovery_node  ─┐  Fan-out（并行）
      │       └──→ tandem_repeat_node   ─┤
      │                                   ↓  Fan-in（合并）
      │              candidate_merge_node
      │       → rough_segmentation_node
      │       → boundary_refinement_node
      │       → repeat_typing_node
      │       → evidence_scoring_node
      │       → export_report_node → END
      └─ (is_spidroin=False) → END
```

**当前节点总数**：10 个（含条件路由 `route_after_validator`）。

---

## 五、冒烟测试结果

### 5.1 Discovery Score 对比（P0-2 → P0-3）

| 序列 | 长度 | P0-2 discovery | P0-3 merged_score | P0-3 discovery | 提升 |
| --- | --- | --- | --- | --- | --- |
| CySp_1.g1.t1 | 4370 | 0.20 (score=1.8) | **16.80** (kmer=1.80+tandem=15.00) | **1.00** | 0.20→1.00 |
| AgSp_1.g2.t1 | 10540 | 0.20 (score=1.8) | **16.78** (kmer=1.78+tandem=15.00) | **1.00** | 0.20→1.00 |
| MaSp_1.g3.t1 | 3020 | 0.20 (score=1.8) | **13.64** (kmer=1.80+tandem=11.84) | **1.00** | 0.20→1.00 |

✅ **全部序列 Discovery 分数突破 10.0 阈值**，discovery 维度从 0.20 跃升至 1.00。

### 5.2 Global Confidence 对比

| 序列 | P0-2 global | P0-2 total | P0-3 global | P0-3 total | Δtotal |
| --- | --- | --- | --- | --- | --- |
| CySp_1.g1.t1 | medium | 0.70 | **high** | **0.94** | +0.24 |
| AgSp_1.g2.t1 | medium | 0.52 | **medium** | **0.64** | +0.12 |
| MaSp_1.g3.t1 | medium | 0.58 | **high** | **0.82** | +0.24 |

### 5.3 已知影响 & 后续优化项

| 现象 | 原因 | 优先级 |
| --- | --- | --- |
| AgSp_1 从 40 单元 (P=414) 变为 101 单元 (P=98) | 自相关在子周期 98 处产生更强信号（4×98≈392≈414），合并后 P=98 排首位 | **P1**: 引入谐波折叠机制，检测到 $p$ 为基频的整数分频时向上合并至 $k \times p$ |
| AgSp_1 CV 从 0.14→0.275 | 子周期切分导致长度变异增大 | 同上 |
| 短周期噪声（如 period=20~23）进入 Top-5 | 蛛丝蛋白氨基酸偏性导致短周期自相关偏高 | **P1**: 增加最小周期阈值或短周期惩罚项 |

---

## 六、蓝图对照 — 当前节点状态总览

| # | 蓝图设计层 | LangGraph 节点 | 状态 |
| --- | --- | --- | --- |
| 1 | Precheck Layer | `validator_node` | ✅ Done |
| 2 | Region Parsing Layer | `parser_node` | ✅ Done |
| 3 | Repeat Discovery Layer | `kmer_discovery_node` + `tandem_repeat_node` + `candidate_merge_node` | **✅ 双路并行（本次完成）** |
| 4 | Rough Segmentation | `rough_segmentation_node` | ✅ 读取 merged_candidates |
| 5 | Boundary Refinement Layer | `boundary_refinement_node` | 🟠 贪心滑窗（缺 DP） |
| 6 | Repeat Typing Layer | `repeat_typing_node` | 🟠 贪心聚类 MVP |
| 7 | Evidence Scoring Layer | `evidence_scoring_node` | ✅ 读取 merged_candidates |
| 8 | Output & Report Layer | `export_report_node` | 🟠 基础 FASTA+JSON（缺 HTML/GFF3） |
| — | Controller Agent | `route_after_validator` | 🟡 最小化二元分支 |

---

## 七、下一步优先级

| 优先级 | 编号 | 任务 | 解决的核心缺口 |
| --- | --- | --- | --- |
| **P1** | 4 | 谐波折叠 & 子周期抑制 | 防止子周期排首位导致过度切分（如 AgSp 98→414） |
| **P1** | 5 | Boundary Refinement DP 升级 | 全局最优切分 → unit CV 改善 |
| **P1** | 6 | Biology Score 白名单优化 | 区分自然 poly-A 边界 vs 截断 → 减少假阳性惩罚 |
| **P1** | 7 | Repeat Typing 升级 | 层次聚类 + MSA 真实共识序列 |
| **P2** | 8 | Controller Agent 动态决策树 | 5 步条件路由 |
| **P2** | 9 | HTML/GFF3 导出 | 可视化报告 + 基因组浏览器兼容格式 |
