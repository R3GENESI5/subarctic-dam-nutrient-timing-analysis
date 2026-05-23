"""Re-run step 18 (synchrony) and step 19 (DOR dose-response) with
GDW-refined DOR values to confirm the result holds.

Reads glass_panel_meta_refined.csv (which has dor_final + status_final)
instead of glass_panel_meta.csv. Re-runs the DOR regression and LOO-CV.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent


def main():
    s7 = pd.read_csv(ROOT / "g_step7_synchrony_expanded.csv")
    refined = pd.read_csv(ROOT / "glass_panel_meta_refined.csv")
    df = s7.merge(refined[["river", "dor_final", "status_final"]],
                  on="river")

    lines = []
    w = lines.append
    w("=" * 80)
    w("STEP 19-REFINED: DOR DOSE-RESPONSE WITH GDW-CANONICAL DOR")
    w("=" * 80)

    # Status comparison
    reg_a = df[df["status"] == "regulated"]
    ctl_a = df[df["status"] == "control"]
    reg_f = df[df["status_final"] == "regulated"]
    ctl_f = df[df["status_final"] == "control"]
    w(f"\nA priori classification ({len(reg_a)} reg, {len(ctl_a)} ctl):")
    w(f"  regulated mean in-bloom : {reg_a['in_bloom_frac'].mean()*100:.2f}%")
    w(f"  control   mean in-bloom : {ctl_a['in_bloom_frac'].mean()*100:.2f}%")
    w(f"  synchrony gap           : "
      f"{(reg_a['in_bloom_frac'].mean()-ctl_a['in_bloom_frac'].mean())*100:+.2f} pp")
    w(f"\nRefined classification ({len(reg_f)} reg, {len(ctl_f)} ctl) "
      f"using DOR threshold 0.10 on GDW-canonical:")
    w(f"  regulated mean in-bloom : {reg_f['in_bloom_frac'].mean()*100:.2f}%")
    w(f"  control   mean in-bloom : {ctl_f['in_bloom_frac'].mean()*100:.2f}%")
    w(f"  synchrony gap           : "
      f"{(reg_f['in_bloom_frac'].mean()-ctl_f['in_bloom_frac'].mean())*100:+.2f} pp")

    # DOR regression (with refined DOR)
    x = df["dor_final"].values
    y = df["in_bloom_frac"].values
    n = len(x)
    slope, intercept, r, p, se = stats.linregress(x, y)
    rho, _ = stats.spearmanr(x, y)
    t_stat = slope / se
    p_t = 2 * stats.t.sf(abs(t_stat), df=n - 2)

    w(f"\n--- DOR dose-response with GDW-refined DOR ---")
    w(f"  n = {n}")
    w(f"  OLS slope     : {slope:+.3f} per unit DOR  (SE {se:.3f})")
    w(f"  R^2           : {r**2:.3f}")
    w(f"  t             : {t_stat:+.2f}    df = {n-2}")
    w(f"  p (Student-t, 2-sided): {p_t:.5f}")
    w(f"  Spearman rho  : {rho:+.3f}")

    w(f"\n  For reference (first-pass DOR result):")
    x_fp = df["dor"].values
    slope_fp, _, r_fp, _, se_fp = stats.linregress(x_fp, y)
    rho_fp, _ = stats.spearmanr(x_fp, y)
    t_fp = slope_fp / se_fp
    p_fp = 2 * stats.t.sf(abs(t_fp), df=n - 2)
    w(f"    slope {slope_fp:+.3f}, R^2 {r_fp**2:.3f}, "
      f"p {p_fp:.5f}, rho {rho_fp:+.3f}")

    # LOO-CV with refined DOR
    w("\n--- LOO-CV with refined DOR ---")
    w(f"{'dropped':<28}{'slope':>10}{'R^2':>8}{'p':>10}{'rho':>9}")
    w("-" * 70)
    loo_rows = []
    for drop_river in df["river"]:
        sub = df[df["river"] != drop_river]
        sl, _, r2v, _, sev = stats.linregress(sub["dor_final"],
                                              sub["in_bloom_frac"])
        rhov, _ = stats.spearmanr(sub["dor_final"], sub["in_bloom_frac"])
        tv = sl / sev
        pv = 2 * stats.t.sf(abs(tv), df=n - 3)
        loo_rows.append(dict(dropped=drop_river, slope=sl, r2=r2v**2,
                             p=pv, rho=rhov))
        w(f"{drop_river:<28}{sl:>+10.3f}{r2v**2:>8.3f}"
          f"{pv:>10.5f}{rhov:>+9.3f}")
    loo = pd.DataFrame(loo_rows)
    w(f"\n  slope range: [{loo['slope'].min():+.3f}, {loo['slope'].max():+.3f}]")
    w(f"  R^2 range  : [{loo['r2'].min():.3f}, {loo['r2'].max():.3f}]")
    w(f"  rho range  : [{loo['rho'].min():+.3f}, {loo['rho'].max():+.3f}]")
    w(f"  slope negative in {(loo['slope'] < 0).sum()}/{n} fits")
    w(f"  p < 0.001 in {(loo['p'] < 0.001).sum()}/{n} fits")
    w(f"  p < 0.01  in {(loo['p'] < 0.01).sum()}/{n} fits")

    report = "\n".join(lines)
    print(report)
    (ROOT / "g_step19_refined_report.txt").write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
