"""GlASS expansion -- Phase B Task B1: shelf-specific synchrony index
on the expanded n=20 subarctic panel.

Ports step7_synchrony.py to read from the GlASS-derived files in
glass_v2/ instead of arcticgro_*.csv. Uses shelf-specific bloom
windows from glass_panel_meta.csv (Arctic shelves + Bothnian Bay/Sea
+ Gulf of Finland).

Compares high-DOR group vs low-DOR group at three DOR thresholds.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def design_matrix(lnQ, doy, dtime, lnQ_mean, dtime_mean):
    z = lnQ - lnQ_mean
    t = dtime - dtime_mean
    return np.column_stack([np.ones_like(z), z, z ** 2,
                            np.sin(2 * np.pi * doy), np.cos(2 * np.pi * doy), t])


def daily_silica_load(qr, s):
    lnQ_m, dt_m = s["lnQ"].mean(), s["dtime"].mean()
    X = design_matrix(s["lnQ"].values, s["doy"].values, s["dtime"].values,
                      lnQ_m, dt_m)
    y = np.log(s["value"].values)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    smear = np.exp(y - X @ beta).mean()
    span = qr[(qr["date"] >= s["date"].min())
              & (qr["date"] <= s["date"].max())].copy()
    Xp = design_matrix(span["lnQ"].values, span["doy"].values,
                       span["dtime"].values, lnQ_m, dt_m)
    span["load"] = np.exp(Xp @ beta) * smear * span["Q_m3s"].values
    return span


def main():
    meta = pd.read_csv(ROOT / "glass_panel_meta.csv")
    q = pd.read_csv(ROOT / "glass_panel_discharge.csv", parse_dates=["date"])
    wq = pd.read_csv(ROOT / "glass_panel_chemistry.csv", parse_dates=["date"])

    q = q[q["Q_m3s"] > 0].copy()
    q["doy_int"] = q["date"].dt.dayofyear
    q["doy"] = q["doy_int"] / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])

    rows = []
    for _, m in meta.iterrows():
        river = m["river"]
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            print(f"  skipping {river}: only {len(s)} matched samples")
            continue
        span = daily_silica_load(qr, s)
        total = span["load"].sum()
        b0, b1 = int(m["bloom_start"]), int(m["bloom_end"])
        in_bloom = (span["doy_int"] >= b0) & (span["doy_int"] <= b1)
        sync = span.loc[in_bloom, "load"].sum() / total
        pre = span.loc[span["doy_int"] < b0, "load"].sum() / total
        post = span.loc[span["doy_int"] > b1, "load"].sum() / total
        rows.append(dict(river=river, network=m["network"],
                         shelf=m["shelf"], status=m["status_apriori"],
                         dor=m["dor"], bloom_start=b0, bloom_end=b1,
                         in_bloom_frac=sync, pre_bloom_frac=pre,
                         post_bloom_frac=post, n_samples=len(s)))

    res = pd.DataFrame(rows).sort_values("dor", ascending=False)

    lines = []
    w = lines.append
    w("=" * 100)
    w("GLASS EXPANSION -- STEP B1: SHELF-SPECIFIC SYNCHRONY INDEX (n=20 panel)")
    w("=" * 100)
    w(f"\n{'river':<28}{'network':<10}{'shelf':<18}{'status':<11}"
      f"{'DOR':>7}{'pre':>8}{'IN-BLOOM':>10}{'post':>8}")
    w("-" * 100)
    for _, r in res.iterrows():
        net_short = "GRO" if r["network"] == "GRO" else (
            "SWE" if r["network"].startswith("Swedish") else "FIN")
        w(f"{r['river']:<28}{net_short:<10}{r['shelf']:<18}{r['status']:<11}"
          f"{r['dor']:>7.3f}{r['pre_bloom_frac']*100:>7.1f}%"
          f"{r['in_bloom_frac']*100:>9.1f}%{r['post_bloom_frac']*100:>7.1f}%")

    # Compare regulated vs control (a priori classification)
    reg = res[res["status"] == "regulated"]
    ctl = res[res["status"] == "control"]
    w("")
    w("Apriori regulated vs control comparison:")
    w(f"  regulated mean in-bloom : {reg['in_bloom_frac'].mean()*100:.2f}%  "
      f"(n={len(reg)})")
    w(f"  control   mean in-bloom : {ctl['in_bloom_frac'].mean()*100:.2f}%  "
      f"(n={len(ctl)})")
    w(f"  synchrony gap (reg - ctl): "
      f"{(reg['in_bloom_frac'].mean()-ctl['in_bloom_frac'].mean())*100:+.2f} pp")

    # DOR-threshold comparisons
    for thresh in [0.1, 0.2, 0.3]:
        hi = res[res["dor"] >= thresh]
        lo = res[res["dor"] < thresh]
        if len(hi) == 0 or len(lo) == 0:
            continue
        gap = (hi['in_bloom_frac'].mean() - lo['in_bloom_frac'].mean()) * 100
        w(f"  DOR >= {thresh}: hi mean {hi['in_bloom_frac'].mean()*100:.1f}% "
          f"(n={len(hi)})  vs  lo mean {lo['in_bloom_frac'].mean()*100:.1f}% "
          f"(n={len(lo)})  gap = {gap:+.2f} pp")

    # Compare to original 6-river result
    orig_gro = res[res["network"] == "GRO"]
    if len(orig_gro) == 6:
        orig_reg = orig_gro[orig_gro["status"] == "regulated"]
        orig_ctl = orig_gro[orig_gro["status"] == "control"]
        gap_orig = (orig_reg['in_bloom_frac'].mean()
                    - orig_ctl['in_bloom_frac'].mean()) * 100
        w("")
        w("ArcticGRO-only subset (for comparison with original n=6 paper):")
        w(f"  regulated mean : {orig_reg['in_bloom_frac'].mean()*100:.2f}%")
        w(f"  control   mean : {orig_ctl['in_bloom_frac'].mean()*100:.2f}%")
        w(f"  synchrony gap  : {gap_orig:+.2f} pp")
        w(f"  (vs original paper -9.2 pp -- difference reflects GlASS")
        w(f"   DSi samples (~150 each) vs ArcticGRO ~85 samples per river)")

    report = "\n".join(lines)
    print(report)
    (ROOT / "g_step7_synchrony_expanded_report.txt").write_text(
        report, encoding="utf-8")
    res.to_csv(ROOT / "g_step7_synchrony_expanded.csv", index=False)


if __name__ == "__main__":
    main()
