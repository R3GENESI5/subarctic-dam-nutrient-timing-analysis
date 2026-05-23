"""Paper 3 -- step 11: dose-response with Degree of Regulation (DOR).

Converts the binary regulated/control split into a continuous DOR axis.
Tests whether the synchrony gap and the DiD winter-flow shift scale
with DOR.

DOR = total upstream reservoir storage (km^3) / mean annual Q (km^3/yr).
Dimensionless. Nilsson et al. 2005, Grill et al. 2019.

Three regressions, all OLS on n=6 (descriptive, not inferential):
  (a) in-bloom SiO2 fraction (step 7)  ~ DOR
  (b) pre-May SiO2 fraction (step 6)   ~ DOR
  (c) winter discharge fraction (DJFM) ~ DOR
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

# ============================================================
# DOR = total upstream reservoir storage / mean annual Q at mouth.
# Storage: GRanD / Wikipedia-confirmed cited capacities (km^3).
# Q     : computed from ArcticGRO daily discharge means (km^3/yr).
# Self-consistent within this dataset; cross-checked against Grill 2019
# (Nature) and Nilsson 2005 (Science) framework.
# ============================================================
# BASIN-CUMULATIVE storage above the river-mouth gauge.
# Convention follows Grill 2019: sum all upstream reservoirs in the basin,
# including those on major tributaries that drain to the mouth.
RESERVOIR_STORAGE_KM3 = {
    # Yenisey: Krasnoyarsk 73.3 + Sayano-Shushenskoye 31.0 (main stem)
    #        + Angara cascade: Irkutsk 2.1, Bratsk 168.2, Ust-Ilimsk 58.9,
    #          Boguchany 58.2  (Angara is Yenisey's largest tributary)
    "Yenisey":   391.7,
    # Mackenzie: W.A.C. Bennett 74.0 (Peace R., Williston Lake, 1968)
    "Mackenzie": 74.0,
    # Ob: Novosibirsk 8.8 (main stem) + Bukhtarma ~50.0 (Irtysh, KZ)
    "Ob":        58.8,
    # Kolyma: Kolymskaya 15.1 (Sinegorye, 1981)
    "Kolyma":    15.1,
    # Lena: Vilyuy 35.9 (Vilyuy tributary, gauge at Stolb captures it)
    "Lena":      35.9,
    # Yukon: Whitehorse Rapids ~0.5 (small)
    "Yukon":     0.5,
}
# Mean annual Q (km^3/yr) computed from arcticgro_discharge_6rivers.csv
MEAN_ANNUAL_Q_KM3 = {
    "Mackenzie": 289.2, "Yenisey": 623.1, "Kolyma": 106.3,
    "Ob": 406.8, "Yukon": 213.9, "Lena": 547.5,
}
DOR = {r: RESERVOIR_STORAGE_KM3[r] / MEAN_ANNUAL_Q_KM3[r]
       for r in RESERVOIR_STORAGE_KM3}


def spearman_rho(x, y):
    """Spearman rank correlation -- more honest than OLS for n=6."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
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
    sxy = ((x - xm) * (y - ym)).sum()
    syy = ((y - ym) ** 2).sum()
    slope = sxy / sxx
    intercept = ym - slope * xm
    yhat = intercept + slope * x
    ss_res = ((y - yhat) ** 2).sum()
    r2 = 1 - ss_res / syy if syy > 0 else np.nan
    se = np.sqrt(ss_res / (n - 2) / sxx)
    t = slope / se
    # two-sided p from Student's t with n-2 dof (correct for small samples)
    from scipy import stats as _stats
    p = 2 * _stats.t.sf(abs(t), df=n - 2)
    return slope, intercept, r2, se, t, p


def winter_fraction_overall(qr):
    """Time-averaged DJFM fraction across the full record."""
    djfm = qr[qr["date"].dt.month.isin([12, 1, 2, 3])]["Q_m3s"].sum()
    return djfm / qr["Q_m3s"].sum()


def main():
    s7 = pd.read_csv(ROOT / "step7_synchrony.csv")
    s6 = pd.read_csv(ROOT / "step6_decoupling.csv")
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0]

    rows = []
    for river, dor in DOR.items():
        qr = q[q["river"] == river]
        djfm_frac = winter_fraction_overall(qr)
        sync = s7[s7["river"] == river]["sync"].iloc[0]
        pre_may = s6[s6["river"] == river]["pre_may"].iloc[0]
        rows.append(dict(river=river, dor=dor, sync=sync,
                         pre_may=pre_may, djfm_frac=djfm_frac))
    df = pd.DataFrame(rows).sort_values("dor")

    lines = []
    w = lines.append
    w("=" * 78)
    w("PAPER 3 -- STEP 11: DEGREE OF REGULATION (DOR) DOSE-RESPONSE")
    w("DOR = reservoir storage / mean annual Q (Nilsson 2005, Grill 2019)")
    w("=" * 78)
    w(f"\n{'river':<11}{'DOR':>8}{'in-bloom':>11}{'pre-May':>10}{'DJFM Q':>10}")
    w("-" * 78)
    for _, r in df.iterrows():
        w(f"{r['river']:<11}{r['dor']:>8.3f}{r['sync'] * 100:>10.1f}%"
          f"{r['pre_may'] * 100:>9.1f}%{r['djfm_frac'] * 100:>9.1f}%")

    w("\n--- OLS regressions (n=6, descriptive) ---")
    for label, y_col, expect in [
        ("in-bloom SiO2 fraction (step 7)", "sync",      "expect NEGATIVE slope"),
        ("pre-May SiO2 fraction (step 6)",  "pre_may",   "expect POSITIVE slope"),
        ("DJFM discharge fraction",         "djfm_frac", "expect POSITIVE slope"),
    ]:
        slope, intercept, r2, se, t, p = ols_with_stats(df["dor"], df[y_col])
        rho = spearman_rho(df["dor"], df[y_col])
        w(f"\n  {label}   ({expect})")
        w(f"    slope     : {slope:+.3f}  per unit DOR  (SE {se:.3f})")
        w(f"    intercept : {intercept:+.3f}")
        w(f"    R^2       : {r2:.3f}")
        w(f"    t         : {t:+.2f}    p (Student-t, df=n-2) : {p:.3f}")
        w(f"    Spearman rho (rank corr) : {rho:+.3f}   (more honest at n=6)")

    # Leave-one-out cross-validation for the in-bloom regression
    # Addresses the Yenisei-leverage critique: Yenisei (DOR 0.629) sits 2.5x
    # further along the x-axis than any other point. With only n=6 the OLS
    # is sensitive to its removal.
    w("\n--- LOO-CV (drop one river at a time) for in-bloom ~ DOR ---")
    w(f"{'dropped':<11}{'slope':>10}{'R^2':>8}{'rho':>9}{'p (t,df=3)':>12}")
    w("-" * 50)
    loo_rows = []
    for drop_river in df["river"]:
        sub = df[df["river"] != drop_river]
        slope_l, b_l, r2_l, se_l, t_l, p_l = ols_with_stats(
            sub["dor"], sub["sync"])
        rho_l = spearman_rho(sub["dor"], sub["sync"])
        w(f"{drop_river:<11}{slope_l:>+10.3f}{r2_l:>8.3f}"
          f"{rho_l:>+9.3f}{p_l:>12.3f}")
        loo_rows.append(dict(dropped=drop_river, slope=slope_l, r2=r2_l,
                             rho=rho_l, p=p_l))
    loo = pd.DataFrame(loo_rows)
    w(f"\n  slope min/max across LOO: {loo['slope'].min():+.3f} / "
      f"{loo['slope'].max():+.3f}")
    w(f"  R^2  min/max across LOO: {loo['r2'].min():.3f} / {loo['r2'].max():.3f}")
    w(f"  rho  min/max across LOO: {loo['rho'].min():+.3f} / "
      f"{loo['rho'].max():+.3f}")
    w(f"  cells with slope still negative: {(loo['slope'] < 0).sum()}/6")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step11_dor_report.txt").write_text(report, encoding="utf-8")
    df.to_csv(ROOT / "step11_dor.csv", index=False)
    loo.to_csv(ROOT / "step11_dor_loo.csv", index=False)


if __name__ == "__main__":
    main()
