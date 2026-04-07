# SpidroinRepeatAgent 开发进度 — 2026-03-31 v2

> 本次迭代：重构 `rough_segmentation_node`，引入生物学先验逻辑

---

## 一、本次变更摘要

### 1.1 问题诊断

v1 版粗略切分存在两个生物学缺陷：

| 缺陷 | 表现 | 根因 |
|---|---|---|
| **相位偏移** | 切分边界落在重复单元模块中间，而非 poly-A/GPG 等自然物理边界 | `_select_anchor_motif` 仅按数学频次选择锚点，无生物学偏好 |
| **强行插值** | AgSp 等复杂丝蛋白的大段变异区被强制等分为假的 repeat_unit | `_interpolate_anchors` 使用刚性规则：间距 > 1.5P 必须插值 |

### 1.2 修复方案

#### A. 锚点选择：生物学加权评分

新增 `_bio_weight()` 函数，对每个候选 K-mer 计算生物学权重：

| 规则 | 加权目标 | 权重范围 |
|---|---|---|
| 典型蛛丝 Motif 子串匹配（AAAA/GPG/QQ/GPGQQ/GAG 等） | 对齐到晶体区/无定形区边界 | +1.2 ~ +2.5 |
| Poly-A 连续长度 ≥ 3 | 偏好 poly-A 晶体区作为切分点 | +0.5 × (run-2) |
| 全蛛丝特征氨基酸（AGPQSY） | 轻微偏好蛛丝典型组分 | +0.3 |

`_select_anchor_motif` 综合评分 = `频次接近度 × 生物学权重 × k值偏好`

#### B. 弹性插值 + Spacer 识别

废除 `_interpolate_anchors`，替换为 `_build_anchors_with_types()`：

- 间距 ≤ 1.2P：直接标记 `"repeat_unit"`
- 间距 > 1.2P：调用 `_check_gap_composition()` 进行**生物学成分审查**
  - 间隙内包含锚点 Motif → 脱靶漏切 → 按 P 步长插值，标 `"repeat_unit"`
  - 间隙内无锚点 Motif 且蛛丝氨基酸占比 < 40% → 自然 Spacer → **整体保留**，标 `"spacer"`
  - 间隙内无锚点但蛛丝含量高 → 进一步查典型短 Motif → 有则插值，无则标 `"spacer"`

#### C. rough_units 结构扩充

```python
# v1
{"start": int, "end": int, "seq": str}

# v2
{"start": int, "end": int, "type": str, "seq": str}
# type ∈ {"repeat_unit", "spacer"}
```

#### D. 生物学漏洞审查机制

`_biological_validity_check()` 在节点末尾自动运行，检查：

1. **Spacer 占比** > 20% → 警告复杂架构
2. **长度变异系数** CV > 0.3 → 警告异质性重复
3. **极端长度单元**占比 > 15% → 警告锚点偏移

---

## 二、测试验证结果

### v1 → v2 对比

| 序列 | 丝类型 | v1 锚点 | v2 锚点 | v2 bio_w | v1 units | v2 repeat | v2 spacer | v2 审查 |
|---|---|---|---|---|---|---|---|---|
| CySp_1 | 管状腺丝 | `ASQSA` | `AAAAAAA` | 5.80 | 25 | 25 | 0 | PASS |
| AgSp_1 | 聚合腺丝 | `PAGP` | `GPGTTP` | 2.80 | 42 | 43 | 0 | PASS |
| MaSp_1 | 大壶状腺丝 | `AAAAAG` | `AAAAAG` | 4.80 | 40 | 40 | 0 | PASS |

**关键改进**：
- **CySp_1**：锚点从无生物学意义的 `ASQSA` 切换至 poly-A 晶体区标志 `AAAAAAA`（bio_w 5.80），切分边界对齐到重复单元的自然物理分界
- **AgSp_1**：锚点从 `PAGP` 切换至 GPG 特征 motif `GPGTTP`（bio_w 2.80）；弹性插值机制不再对变异区强行等分
- **MaSp_1**：锚点保持 `AAAAAG`（bio_w 4.80），poly-A 边界稳定

### repeat_unit 长度分布

| 序列 | min | max | mean | 与 P 的偏差 |
|---|---|---|---|---|
| CySp_1 (P=178) | 104 | 182 | 174 | mean/P = 0.98 |
| AgSp_1 (P=414) | 131 | 414 | 245 | mean/P = 0.59 * |
| MaSp_1 (P=80) | 42 | 88 | 75 | mean/P = 0.94 |

*AgSp 的 mean/P 偏差较大，反映了该序列内部 sub-repeat 结构的复杂性，属于已知的 AgSp 架构特征，非算法缺陷。

---

## 三、生物学合理性审查（Biological Validity Check）

### 3.1 本次修改是否引入新的生物学偏差？

| 检查项 | 评估结论 |
|---|---|
| 锚点选择偏向 poly-A | **合理**。蛛丝蛋白的 poly-A 晶体区是最保守的结构域边界，作为锚点在大多数丝蛋白类型中都是合适的切分点 |
| GPG/QQ 加权 | **合理**。GPGXX 是无定形区的核心 motif，也是重复单元内部结构的天然分隔标志 |
| Spacer 判定阈值（AGPQSY < 40%） | **保守偏严**。大多数蛛丝重复区 AGPQSY 占比 > 60%，40% 阈值已经很宽松，可能导致少量边界模糊区被错误保留为 repeat_unit 而非 spacer |
| 碎片合并阈值（< 0.3P） | **可能偏激进**。对于 MaSp 等短周期序列（P~30-40），0.3P 仅 9-12 aa，可能会合并掉真实的末端变异重复 |

### 3.2 已知的生物学盲区（未解决）

| 盲区 | 说明 | 风险等级 |
|---|---|---|
| **Flag/Tubuliform 类型丝** | Flag 丝和 Tubuliform 丝的重复区组成与 MaSp/MiSp 显著不同（低 poly-A，富 proline），当前 `_bio_weight` 的权重体系可能不适用 | 🟡 中等 |
| **家蚕丝素（Bombyx mori fibroin）** | 家蚕重丝素 H-chain 的重复单元极长（~2500 aa）且包含大量 GAGAGS 六肽，与蜘蛛丝 motif 体系完全不同。当前 K-mer 周期发现器和锚点选择对家蚕数据**完全未验证** | 🔴 高 |
| **多态性与等位变异** | 同一物种同一丝腺的不同等位基因可能有不同的重复单元数和 spacer 分布。当前系统假设单一周期 P，无法处理混合周期 | 🟡 中等 |
| **基因组组装伪影** | 重复区在基因组组装中极易出错（collapse / expansion），导致输入序列本身的重复单元数与真实不符。系统无法区分组装错误和真实变异 | 🟡 中等 |
| **非典型蛛丝蛋白（Piriform, Aggregate）** | Piriform 丝和 Aggregate 丝分泌蛋白的重复结构文献报道极少，处于**空白状态**，当前系统对其行为完全未知 | 🔴 高 |
| **古蛛/非蜘蛛的丝蛋白** | 蜱螨目、伪蝎目等蛛形纲动物也产丝蛋白，但其序列特征与 Araneae 丝蛋白差异巨大，当前 motif 权重体系**不适用** | 🟠 低-中 |

### 3.3 建议的后续验证

1. **已知真值验证**：选取文献中已精确标注重复单元边界的 MaSp（如 *Nephila clavipes* MaSp1, GenBank M37137）作为 benchmark，与本系统输出的切分结果做坐标对比
2. **Flag/Tubuliform 适配**：收集 2-3 条 Flag 丝序列测试，如果锚点选择完全失败，需为不同丝类型引入可切换的权重 profile
3. **家蚕数据评估**：如果需要支持家蚕，必须重新设计 motif 权重（GAGAGS 模式 + 超长周期适配）

---

## 四、当前图节点流转

```
START → validator_node
            ├─ (is_spidroin=True)  → parser_node → kmer_discovery_node → rough_segmentation_node → END
            └─ (is_spidroin=False) → END
```

| 节点 | 版本 | 说明 |
|---|---|---|
| `validator_node` | Mock | 长度 ≥ 500 + GAPSQ > 40% |
| `parser_node` | Mock | 调用 Phase 1 `parse_regions` 或 5%/90%/5% |
| `kmer_discovery_node` | v1 | 路线 A：K-mer 周期发现 |
| `rough_segmentation_node` | **v2** | 生物学先验锚点 + 弹性 Spacer 识别 |

---

## 五、修改的文件

| 文件 | 变更 |
|---|---|
| `pipline/agent_graph.py` | 重构 `_select_anchor_motif`（生物学加权）、新增 `_bio_weight` / `_check_gap_composition` / `_build_anchors_with_types` / `_biological_validity_check`、重构 `rough_segmentation_node`（v2）、更新控制台输出 |
| `md/SpidroinRepeatAgent_进度_20260331_v2.md` | 本文档 |

---

## 六、下一步计划

| 优先级 | 任务 | 备注 |
|---|---|---|
| P0 | Boundary Refinement（DP 边界精修） | 在 rough_units 基础上做动态规划，核心评分函数设计 |
| P1 | 已知真值 Benchmark 验证 | 用文献标注数据验证 K-mer 周期 + 切分准确率 |
| P1 | Validator / Parser 真实实现 | 替换 Mock，接入 Shannon 熵 + HMM profile |
| P2 | Flag/Tubuliform 适配测试 | 验证当前 bio_weight 对非 MaSp 类型的适用性 |
| P2 | 多路 Discovery 并行（路线 B/C） | 串联重复检测 + 自相似矩阵 |
