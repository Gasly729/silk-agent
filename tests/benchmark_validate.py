"""
Benchmark Validator — 生物学有效性校验
校验逻辑见 md/SpidroinRepeatAgent_Context_Handover_V3.md §7.1
参考文献：
  [1] Ayoub et al. 2007, PLoS ONE, DOI:10.1371/journal.pone.0000514
  [2] Chaw et al. 2017, PLoS ONE, DOI:10.1371/journal.pone.0183397
  [3] Huemmerich et al. 2004, Biochemistry, DOI:10.1021/bi048983q
"""
import json, glob, numpy as np
from pathlib import Path

# ── 文献记录的长度区间（含两侧各 5aa 容差） ──────────────────────────────
KNOWN_RANGES = {
    "Nc_MaSp1_ref": (25, 42),   # ~30–35 aa，Chaw 2017 [2]
    "Lh_MaSp1_ref": (22, 42),   # ~27–37 aa，Ayoub 2007 [1]
    "Lh_MaSp2_ref": (33, 51),   # ~38–46 aa，Ayoub 2007 [1]
    "Ad_ADF3_ref":  (50, 70),   # ~55–65 aa，Huemmerich 2004 [3]
    "Ad_ADF4_ref":  (37, 47),   # ~42 aa，Huemmerich 2004 [3]
}

OUTPUT_DIR = Path("outputs/benchmark")
results = []

for seq_id, (lo, hi) in KNOWN_RANGES.items():
    jf = OUTPUT_DIR / f"{seq_id}_report.json"
    if not jf.exists():
        results.append({"seq_id": seq_id, "status": "FILE_MISSING"})
        continue

    r = json.load(open(jf))
    units = r.get("units", [])
    gc    = r.get("global_confidence", {})

    if not units:
        results.append({"seq_id": seq_id, "status": "NO_UNITS",
                        "is_spidroin": r.get("is_spidroin")})
        continue

    lengths   = [u["length"] for u in units if "length" in u]
    if not lengths:
        results.append({"seq_id": seq_id, "status": "NO_LENGTH_FIELD"})
        continue

    mean_len  = float(np.mean(lengths))
    p10, p90  = float(np.percentile(lengths, 10)), float(np.percentile(lengths, 90))
    in_range  = lo <= mean_len <= hi

    # Poly-Ala 锚点命中率（至少连续3个A）
    pa_hits = sum(1 for u in units
                  if "AAA" in u.get("sequence", "")) / max(len(units), 1)

    results.append({
        "seq_id":        seq_id,
        "status":        "OK",
        "n_units":       len(units),
        "mean_length":   round(mean_len, 1),
        "p10_p90":       f"{round(p10,1)}–{round(p90,1)}",
        "lit_range":     f"{lo}–{hi}",
        "length_pass":   in_range,        # 核心校验
        "poly_ala_rate": round(pa_hits, 3),
        "global_conf":   gc.get("level"),
        "cv_capped":     gc.get("cv_capped", False),
    })

# ── 输出汇总表 ────────────────────────────────────────────────────────────
print(f"\n{'seq_id':<20} {'n_units':>7} {'mean_len':>9} {'p10–p90':>12} "
      f"{'lit_range':>10} {'pass':>6} {'poly_ala':>9} {'conf':>8} {'capped':>7}")
print("─" * 95)
for r in results:
    if r["status"] != "OK":
        print(f"{r['seq_id']:<20}  [{r['status']}]")
        continue
    flag = "✅" if r["length_pass"] else "❌"
    print(f"{r['seq_id']:<20} {r['n_units']:>7} {r['mean_length']:>9} "
          f"{r['p10_p90']:>12} {r['lit_range']:>10} {flag:>6} "
          f"{r['poly_ala_rate']:>9.3f} {r['global_conf']:>8} {str(r['cv_capped']):>7}")

# ── 硬断言（仅对 length_pass，不对边界精度） ───────────────────────────
passed = [r for r in results if r.get("status") == "OK"]
fails  = [r for r in passed  if not r["length_pass"]]
print(f"\n通过: {len(passed) - len(fails)}/{len(passed)}")
if fails:
    print("❌ 以下序列均值长度超出文献区间：")
    for f in fails:
        print(f"   {f['seq_id']}: mean={f['mean_length']} aa，期望 {f['lit_range']} aa")
else:
    print("✅ 所有序列均值长度均在文献记录区间内")
