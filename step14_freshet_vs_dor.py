"""Paper 3 -- step 14: freshet compression metrics vs DOR.

Quantifies the SUMMER side of the regulation-driven hydrograph
redistribution that step 8 quantified on the winter side. Establishes
the upstream hydrological mechanism for the nutrient timing shifts
in steps 6-12. Cites paper 2 (Shahid 2026) for the basin-aggregated
consequence; here we keep the analysis river-level and nutrient-focused.

Freshet metrics, per river, computed per water-year then averaged:
  - peak_doy       : DOY of max 7-day-smoothed daily Q
  - peakedness     : max 7-day-smoothed daily Q / mean annual Q (unitless)
  - jjas_frac      : Jun-Sep Q / annual Q
  - duration_2x    : days with Q > 2 * mean annual Q (freshet width)
  - cv             : std(daily Q) / mean(daily Q) -- overall variability

Hypothesis: regulation flattens the hydrograph, so peakedness, jjas_frac,
duration_2x, and cv all DECREASE with DOR; peak_doy may shift but the
direction is not predicted a priori.

Restrict to post-1980 (all major Arctic dams online) to avoid mixing
pre/post-regulation flow regimes.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

DOR = {
    "Yenisey": 391.7 / 623.1, "Mackenzie": 74.0 / 289.2,
    "Ob":      58.8  / 406.8, "Kolyma":    15.1 / 106.3,
    "Lena":    35.9  / 547.5, "Yukon":      0.5 / 213.9,
}


def spearman_rho(x, y):
    rx, ry = pd.Series(x).rank().values, pd.Series(y).rank().values
    rxm, rym = rx.mean(), ry.mean()
    num = ((rx - rxm) * (ry - rym)).sum()
    den = np.sqrt(((rx - rxm) ** 2).sum() * ((ry - rym) ** 2).sum())
    return num / den


def ols(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = ((x - xm) * (y - ym)).sum() / sxx
    intercept = ym - slope * xm
    yhat = intercept + slope * x
    ss_res = ((y - yhat) ** 2).sum()
    ss_tot = ((y - ym) ** 2).sum()
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    se = np.sqrt(ss_res / max(len(x) - 2, 1) / sxx)
    from math import erf, sqrt
    t = slope / se
    p = 2 * (1 - 0.5 * (1 + erf(abs(t) / sqrt(2))))
    return slope, intercept, r2, se, t, p


def freshet_metrics(qr):
    """Per water-year freshet metrics, returned as a DataFrame indexed by wy."""
    qr = qr.sort_values("date").copy()
    qr["wy"] = qr["date"].dt.year + (qr["date"].dt.month >= 10).astype(int)
    qr["doy"] = qr["date"].dt.dayofyear
    # 7-day rolling mean
    qr["Q_smooth"] = qr["Q_m3s"].rolling(7, min_periods=4, center=True).mean()
    rows = []
    for wy, g in qr.groupby("wy"):
        if len(g) < 350:
            continue
        mean_Q = g["Q_m3s"].mean()
        if mean_Q <= 0 or not np.isfinite(mean_Q):
            continue
        peak_idx = g["Q_smooth"].idxmax()
        if pd.isna(peak_idx):
            continue
        peak_row = g.loc[peak_idx]
        peak_doy = int(peak_row["date"].timetuple().tm_yday)
        peak_Q = peak_row["Q_smooth"]
        jjas = g[g["date"].dt.month.isin([6, 7, 8, 9])]["Q_m3s"].sum()
        ann = g["Q_m3s"].sum()
        rows.append(dict(
            wy=wy,
            peak_doy=peak_doy,
            peakedness=peak_Q / mean_Q,
            jjas_frac=jjas / ann,
            duration_2x=(g["Q_m3s"] > 2 * mean_Q).sum(),
            cv=g["Q_m3s"].std() / mean_Q,
        ))
    return pd.DataFrame(rows).set_index("wy")


def main():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[(q["Q_m3s"] > 0) & (q["date"].dt.year >= 1980)]

    rows = []
    for river in DOR:
        fm = freshet_metrics(q[q["river"] == river])
        if len(fm) == 0:
            continue
        rows.append(dict(
            river=river,
            dor=DOR[river],
            peak_doy=fm["peak_doy"].mean(),
            peakedness=fm["peakedness"].mean(),
            jjas_frac=fm["jjas_frac"].mean(),
            duration_2x=fm["duration_2x"].mean(),
            cv=fm["cv"].mean(),
            n_years=len(fm),
        ))
    res = pd.DataFrame(rows).sort_values("dor")

    lines = []
    w = lines.append
    w("=" * 88)
    w("PAPER 3 -- STEP 14: FRESHET COMPRESSION METRICS vs DOR (post-1980)")
    w("Hydrograph signature of regulation -- the SUMMER mirror of step 8.")
    w("=" * 88)
    w(f"\n{'river':<11}{'DOR':>7}{'peak DOY':>10}{'peakedness':>13}"
      f"{'JJAS frac':>12}{'dur>2x (d)':>12}{'CV':>8}{'n_yr':>6}")
    w("-" * 88)
    for _, r in res.iterrows():
        w(f"{r['river']:<11}{r['dor']:>7.3f}{r['peak_doy']:>10.1f}"
          f"{r['peakedness']:>13.2f}{r['jjas_frac'] * 100:>11.1f}%"
          f"{r['duration_2x']:>12.1f}{r['cv']:>8.2f}{int(r['n_years']):>6d}")

    w("\n--- OLS regressions vs DOR (n=6, descriptive) ---")
    for metric, expect in [
        ("peakedness", "expect NEGATIVE (regulation flattens peak)"),
        ("jjas_frac",  "expect NEGATIVE (water moved out of summer)"),
        ("duration_2x", "expect NEGATIVE (peakedness reduced)"),
        ("cv",         "expect NEGATIVE (smoother hydrograph)"),
        ("peak_doy",   "no a priori sign (timing may shift)"),
    ]:
        slope, b, r2, se, t_stat, p = ols(res["dor"], res[metric])
        rho = spearman_rho(res["dor"], res[metric])
        w(f"\n  {metric:<12} ~ DOR   ({expect})")
        w(f"    slope {slope:+.3f} (SE {se:.3f})  R^2 {r2:.3f}  "
          f"t {t_stat:+.2f}  p {p:.3f}  rho {rho:+.3f}")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step14_freshet_vs_dor_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step14_freshet_vs_dor.csv", index=False)


if __name__ == "__main__":
    main()
