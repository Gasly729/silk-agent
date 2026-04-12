# SpidroinRepeatAgent JSON Output Schema v1.0

> **版本**：v1.0（对应代码版本 V3）  
> **生效日期**：2026-04-10  
> **文件位置**：`output_results/{safe_id}_report.json`

---

## 一、稳定字段（Stable Fields）

以下字段在所有序列的 JSON 输出中**保证存在**（即使值为空/默认）。
下游解析代码可直接访问，无需 `.get()` 防御。

| 字段 | 类型 | 说明 | is_spidroin=False 时的值 |
|------|------|------|--------------------------|
| `sequence_id` | `str` | 输入序列 ID | 原值保留 |
| `period` | `int` | 最优周期（merged_candidates[0].period） | `0` |
| `total_units` | `int` | refined_units 总数（含 spacer） | `0` |
| `repeat_unit_count` | `int` | type=repeat_unit 的数量 | `0` |
| `spacer_count` | `int` | type=spacer 的数量 | `0` |
| `repeat_length_stats` | `dict` | `{min, max, mean}` 单元长度统计 | `{min:0, max:0, mean:0}` |
| `repeat_types` | `dict` | 分型结果（见下节） | `{}` |
| `global_confidence` | `dict` | `{level, weighted_total, scores}` | `{}` |
| `routing_log` | `list` | 路由决策记录列表 | `[]` |
| `errors` | `list` | 错误/警告列表（标准化错误码格式） | `[]` |
| `units` | `list` | 每个 refined_unit 的详情列表 | `[]` |
| `dotplot_candidates` | `list` | Dotplot 第三路发现的候选周期 | `[]` |

---

## 二、repeat_types 子结构

```json
"repeat_types": {
  "subtypes": {
    "A": "GPGGYGPGQQGPSGPGSAAAAAA...",
    "B": "GPGQQGPGGYGPGQQGPSGPGS..."
  },
  "subtype_counts": {"A": 20, "B": 5},
  "architecture": "A-A-A-B-A-A-A-B-A-A-A-B",
  "architecture_type": "ALTERNATING",
  "architecture_description": "Regular alternation between A and B (run CV=0.08)"
}
```

| 子字段 | 类型 | 说明 |
|--------|------|------|
| `subtypes` | `dict[str, str]` | Subtype 标签 → 代表性共识序列 |
| `subtype_counts` | `dict[str, int]` | 各 subtype 的单元数量 |
| `architecture` | `str` | 架构字符串，如 `"A-A-B-spacer-A"` |
| `architecture_type` | `str` | 枚举：`LINEAR` / `ALTERNATING` / `DOMINANT_WITH_VARIANT` / `REGIONAL` / `COMPLEX` / `NA` |
| `architecture_description` | `str` | 自然语言描述 |

---

## 三、global_confidence 子结构

```json
"global_confidence": {
  "level": "high",
  "weighted_total": 0.83,
  "scores": {
    "area": 1.0,
    "discovery": 1.0,
    "unit": 0.6,
    "biology": 1.0
  },
  "details": {
    "unit_cv": 0.145,
    "poly_a_truncations": 0,
    "spacer_ratio": 0.0
  }
}
```

置信度映射：`weighted_total ≥ 0.75 → "high"` | `0.5–0.75 → "medium"` | `< 0.5 → "low"`

> **`cv_capped`** (`bool`)：L-2 Fix 硬约束标志。当 `unit_length_cv > 0.35` 且原始 level 为 `"high"` 时，level 被强制下调为 `"medium"`，该字段置为 `true`；否则为 `false`。`weighted_total` 数值保持不变。

---

## 四、units 列表元素结构

```json
{
  "index": 1,
  "start": 120,
  "end": 298,
  "type": "repeat_unit",
  "length": 178,
  "confidence": "high"
}
```

`type` 枚举：`"repeat_unit"` | `"spacer"`  
`confidence` 枚举：`"high"` | `"medium"` | `"low"` | `"n/a"`

---

## 五、错误码标准（AgentError）

`errors` 列表中的每条消息格式为：`{错误码}: {详细说明}`

| 错误码 | 级别 | 触发节点 | 含义 |
|--------|------|---------|------|
| `E001_VALIDATOR_REJECTED` | Error | `validator_node` | 序列长度 < 200 aa 被拦截 |
| `E002_NO_PERIOD_DETECTED` | Error | `no_period_fallback_node` | 三路发现均无显著周期，回退为整段单元 |
| `E003_CENTRAL_REGION_TOO_SHORT` | Error | `parser_unanalyzable_node` | 中央区 < 150 aa，无法分析 |
| `W001_FALLBACK_RATIO_USED` | Warning | — | 预留：区域划分使用比例法 |
| `W002_HIGH_CV` | Warning | `pre_typing_check_node` | 重复单元长度变异系数 > 0.35 |
| `W003_HARMONIC_AMBIGUITY` | Warning | — | 预留：谐波方向不确定 |

---

## 六、V3 扩展字段（需 .get() 防御）

以下字段为 V3 新增，在早期版本输出文件中可能不存在：

```python
# 安全读取示例
arch_type = report.get("repeat_types", {}).get("architecture_type", "NA")
arch_desc = report.get("repeat_types", {}).get("architecture_description", "")
dotplot   = report.get("dotplot_candidates", [])
unit_conf = report.get("unit_confidences", [])
```

---

## 七、完整示例（is_spidroin=True）

```json
{
  "sequence_id": "Araneus_ventricosus_CySp_1.g1.t1",
  "period": 178,
  "dotplot_candidates": [
    {"period": 178, "score": 7.58, "source": ["dotplot"]}
  ],
  "total_units": 25,
  "repeat_unit_count": 25,
  "spacer_count": 0,
  "repeat_length_stats": {"min": 156, "max": 198, "mean": 178.0},
  "repeat_types": {
    "subtypes": {"A": "GPSGPGSAAAAAAAA..."},
    "subtype_counts": {"A": 25},
    "architecture": "A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A-A",
    "architecture_type": "LINEAR",
    "architecture_description": "Single repeat type (A) throughout"
  },
  "global_confidence": {
    "level": "high",
    "weighted_total": 0.83,
    "scores": {"area": 1.0, "discovery": 1.0, "unit": 0.6, "biology": 1.0}
  },
  "routing_log": [
    {"node": "route_after_parser", "decision": "full_path", "reason": "len=4370, method=sliding_window"},
    {"node": "route_after_merge", "decision": "rough_segmentation", "reason": "top_score=22.35, top_period=178"}
  ],
  "units": [
    {"index": 1, "start": 12, "end": 190, "type": "repeat_unit", "length": 178, "confidence": "high"}
  ],
  "errors": []
}
```

---

*本文档由 Cascade (Windsurf IDE) 生成，与 `agent_graph.py` export_report_node 的实际输出结构一致。*
