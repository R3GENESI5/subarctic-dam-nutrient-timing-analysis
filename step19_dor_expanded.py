"""GlASS expansion -- Phase B Task B2: DOR dose-response regression
on the n=20 subarctic panel.

Ports step11_dor.py to the expanded panel. With n=20 (df=18), the
small-sample Student-t critical values relax substantially and the
result becomes much more statistically robust.

Also runs LOO-CV to test that no single river drives the result.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent


def spearman_rho(x, y):
    rx, ry = pd.Series(x).rank().values, pd.Series(y).rank().values
    rxm, rym = rx.mean(), ry.mean()
    num = ((rx - rxm) * (ry - rym)).sum()
    den = np.sqrt(((rx - rxm) ** 2).sum() * ((ry - rym) ** 2).sum())
    return num / den


def ols_with_stats(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = ((x - xm) * (y - ym)).sum() / sxx
    intercept = ym - slope * xm
    yhat = intercept + slope * x
    ss_res = ((y - yhat) ** 2).sum()
    ss_tot = ((y - ym) ** 2).sum()
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    se = np.sqrt(ss_res / (n - 2) / sxx)
    t = slope / se
    p = 2 * stats.t.sf(abs(t), df=n - 2)
    return slope, intercept, r2, se, t, p


def main():
    s = pd.read_csv(ROOT / "g_step7_synchrony_expanded.csv")
    s = s.sort_values("dor")

    lines = []
    w = lines.append
    w("=" * 80)
    w("GLASS EXPANSION -- STEP B2: DOR DOSE-RESPONSE on n=20 panel")
    w("=" * 80)
    w(f"\n{'river':<28}{'DOR':>8}{'in-bloom':>11}")
    w("-" * 50)
    for _, r in s.iterrows():
        w(f"{r['river']:<28}{r['dor']:>8.3f}"
          f"{r['in_bloom_frac']*100:>10.1f}%")

    n = len(s)
    slope, b, r2, se, t, p = ols_with_stats(s["dor"], s["in_bloom_frac"])
    rho = spearman_rho(s["dor"], s["in_bloom_frac"])
    rho_p_two_sided = 2 * stats.t.sf(
        abs(rho) * np.sqrt(n - 2) / np.sqrt(1 - rho ** 2 + 1e-12), df=n - 2)

    w("")
    w("--- Main regression: in-bloom SiO2 fraction vs DOR ---")
    w(f"  n = {n}")
    w(f"  OLS slope     : {slope:+.3f} per unit DOR  (SE {se:.3f})")
    w(f"  R²            : {r2:.3f}")
    w(f"  t             : {t:+.2f}    df = {n-2}")
    w(f"  p (Student-t, 2-sided) : {p:.5f}")
    w(f"  Spearman ρ    : {rho:+.3f}    p (approx, 2-sided) : {rho_p_two_sided:.4f}")

    # Compare to original n=6 result
    w("")
    w("  ORIGINAL n=6 result for reference:")
    w("    slope -0.23, R² 0.67, t -2.85, p 0.046, ρ -0.89")

    # LOO-CV
    w("\n--- LOO-CV (drop one river at a time) ---")
    w(f"{'dropped':<28}{'slope':>10}{'R²':>8}{'p':>10}{'ρ':>9}")
    w("-" * 70)
    loo_rows = []
    for drop_river in s["river"]:
        sub = s[s["river"] != drop_river]
        sl, b2, r22, se2, t2, p2 = ols_with_stats(sub["dor"], sub["in_bloom_frac"])
        rho2 = spearman_rho(sub["dor"], sub["in_bloom_frac"])
        loo_rows.append(dict(dropped=drop_river, slope=sl, r2=r22, p=p2, rho=rho2))
        w(f"{drop_river:<28}{sl:>+10.3f}{r22:>8.3f}{p2:>10.5f}{rho2:>+9.3f}")
    loo = pd.DataFrame(loo_rows)
    w(f"\n  slope range across {n} LOO fits: [{loo['slope'].min():+.3f}, {loo['slope'].max():+.3f}]")
    w(f"  R²    range: [{loo['r2'].min():.3f}, {loo['r2'].max():.3f}]")
    w(f"  ρ     range: [{loo['rho'].min():+.3f}, {loo['rho'].max():+.3f}]")
    w(f"  p     range: [{loo['p'].min():.5f}, {loo['p'].max():.5f}]")
    w(f"  slope negative in {(loo['slope'] < 0).sum()}/{n} LOO fits")

    # DOR-based group test (non-parametric)
    hi = s[s["dor"] >= 0.2]["in_bloom_frac"].values
    lo = s[s["dor"] < 0.2]["in_bloom_frac"].values
    u_stat, u_p = stats.mannwhitneyu(hi, lo, alternative="less")
    w("")
    w(f"--- Mann-Whitney U test, DOR>=0.2 vs DOR<0.2 ---")
    w(f"  high-DOR (n={len(hi)}) median in-bloom : {np.median(hi)*100:.1f}%")
    w(f"  low-DOR  (n={len(lo)}) median in-bloom : {np.median(lo)*100:.1f}%")
    w(f"  U = {u_stat:.1f}, one-sided p (hi < lo) = {u_p:.5f}")

    report = "\n".join(lines)
    print(report)
    (ROOT / "g_step11_dor_expanded_report.txt").write_text(
        report, encoding="utf-8")
    loo.to_csv(ROOT / "g_step11_dor_expanded_loo.csv", index=False)


if __name__ == "__main__":
    main()
