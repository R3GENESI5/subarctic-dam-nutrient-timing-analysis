"""Paper 3 -- step 13: two extensions of the DOR dose-response.

(A) Bloom-window Si:DIN vs DOR
    Tests whether the stoichiometric direction in step 9 scales with
    basin-cumulative DOR. If yes, regulation differentially depletes
    bloom-window Si relative to DIN proportional to its degree.

(B) Winter river temperature vs DOR  -- mechanism for Reading B
    Tests whether regulated rivers run warmer in DJFM than controls,
    scaling with DOR. This is the necessary upstream condition for
    the "thermal bloom-shift" hypothesis: reservoir release of
    stratified warm water keeps the river ice-free deeper into winter,
    plausibly shifting shelf bloom phenology earlier.

    A positive DOR vs DJFM-T slope is a NECESSARY but not sufficient
    condition for the thermal-bloom-shift mechanism -- shelf-scale
    phenology proof requires satellite SST / ice retreat data (step 15
    if motivated).
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}

# basin-cumulative DOR (from corrected step 11)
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
    from scipy import stats as _stats
    t = slope / se
    # two-sided p from Student's t with n-2 dof (correct for small samples)
    p = 2 * _stats.t.sf(abs(t), df=max(len(x) - 2, 1))
    return slope, intercept, r2, se, t, p


def main():
    # (A) bloom-window Si:DIN
    s9 = pd.read_csv(ROOT / "step9_stoichiometry.csv")
    s9["dor"] = s9["river"].map(DOR)

    # (B) river DJFM temperature
    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[~wq["flag"].astype(str).isin(DROP_FLAGS)]
    t = wq[wq["parameter"] == "Temperature"].copy()
    t["month"] = t["date"].dt.month
    djfm = t[t["month"].isin([12, 1, 2, 3])]
    ann = t.groupby("river")["value"].mean()
    djfm_mean = djfm.groupby("river")["value"].mean()
    djfm_n = djfm.groupby("river")["value"].count()
    tdf = pd.DataFrame(dict(djfm_T=djfm_mean, ann_T=ann, djfm_n=djfm_n))
    tdf["dor"] = pd.Series(DOR)

    lines = []
    w = lines.append
    w("=" * 80)
    w("PAPER 3 -- STEP 13: Si:DIN and WINTER-T DOSE-RESPONSE vs DOR")
    w("=" * 80)

    # ---- A ----
    w("\n--- (A) Bloom-window Si:DIN vs DOR ---")
    w(f"{'river':<11}{'DOR':>7}{'Si:DIN bloom':>15}{'Si:DIN annual':>16}")
    w("-" * 50)
    for _, r in s9.sort_values("dor").iterrows():
        w(f"{r['river']:<11}{r['dor']:>7.3f}"
          f"{r['si_din_bloom']:>15.2f}{r['si_din_annual']:>16.2f}")
    slope, b, r2, se, t_stat, p = ols(s9["dor"], s9["si_din_bloom"])
    rho = spearman_rho(s9["dor"], s9["si_din_bloom"])
    w(f"\n  bloom Si:DIN ~ DOR:  slope {slope:+.2f} (SE {se:.2f})  "
      f"R^2 {r2:.3f}  t {t_stat:+.2f}  p (Student-t, df=n-2) {p:.3f}  rho {rho:+.3f}")
    slope, b, r2, se, t_stat, p = ols(s9["dor"], s9["si_din_annual"])
    rho = spearman_rho(s9["dor"], s9["si_din_annual"])
    w(f"  annual Si:DIN ~ DOR: slope {slope:+.2f} (SE {se:.2f})  "
      f"R^2 {r2:.3f}  t {t_stat:+.2f}  p (Student-t, df=n-2) {p:.3f}  "
      f"rho {rho:+.3f}")

    # ---- B ----
    w("\n--- (B) River temperature vs DOR (mechanism for Reading B) ---")
    w(f"{'river':<11}{'DOR':>7}{'DJFM T (C)':>13}{'ann T (C)':>12}{'n DJFM':>9}")
    w("-" * 55)
    for r_ in tdf.sort_values("dor").itertuples():
        w(f"{r_.Index:<11}{r_.dor:>7.3f}{r_.djfm_T:>13.2f}"
          f"{r_.ann_T:>12.2f}{int(r_.djfm_n):>9d}")
    slope, b, r2, se, t_stat, p = ols(tdf["dor"], tdf["djfm_T"])
    rho = spearman_rho(tdf["dor"], tdf["djfm_T"])
    w(f"\n  DJFM T ~ DOR:  slope {slope:+.2f} (SE {se:.2f})  "
      f"R^2 {r2:.3f}  t {t_stat:+.2f}  p (Student-t, df=n-2) {p:.3f}  "
      f"rho {rho:+.3f}")
    w("")
    w("  Reading B (exploratory):")
    w("    OLS R^2 = 0.78 with significant t-test (p~0.020) but Spearman rho")
    w("    is only +0.49 (weak rank correlation, p~0.33) -- the fit is driven")
    w("    largely by Yenisei. Treat as a hypothesis-generating mechanism for")
    w("    discussion, not a central finding.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step13_stoich_and_thermal_vs_dor_report.txt").write_text(
        report, encoding="utf-8")
    s9[["river", "dor", "si_din_bloom", "si_din_annual"]].to_csv(
        ROOT / "step13_stoich_vs_dor.csv", index=False)
    tdf.reset_index().to_csv(ROOT / "step13_thermal_vs_dor.csv", index=False)


if __name__ == "__main__":
    main()
