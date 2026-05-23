"""Paper 3 -- step 16: C-Q rating stationarity test.

The LOADEST rating is fit on 2003-2024 samples and projected over the
full discharge record. If the C-Q relationship has drifted, every silica
fraction is biased. We test by splitting samples into early (2003-2013)
and late (2014-2024) halves, fitting separate ratings, and comparing the
predicted winter SiO2 load fraction for each river under each rating.

A large divergence between the two ratings' predictions would indicate
non-stationarity. We report the absolute difference in winter load
fraction (pp) per river, plus a paired t-test across the six rivers.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}
RIVERS = ["Yukon", "Lena", "Kolyma", "Ob", "Mackenzie", "Yenisey"]


def design_matrix(lnQ, doy, dtime, lnQ_mean, dtime_mean):
    z = lnQ - lnQ_mean
    t = dtime - dtime_mean
    return np.column_stack([np.ones_like(z), z, z ** 2,
                            np.sin(2 * np.pi * doy), np.cos(2 * np.pi * doy), t])


def fit_and_predict_winter_frac(qr, samples):
    """Fit C-Q on samples, project onto full qr span, return DJFM/annual."""
    lnQ_m, dt_m = samples["lnQ"].mean(), samples["dtime"].mean()
    X = design_matrix(samples["lnQ"].values, samples["doy"].values,
                      samples["dtime"].values, lnQ_m, dt_m)
    y = np.log(samples["value"].values)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    smear = np.exp(y - X @ beta).mean()
    span = qr[(qr["date"] >= samples["date"].min())
              & (qr["date"] <= samples["date"].max())].copy()
    Xp = design_matrix(span["lnQ"].values, span["doy"].values,
                       span["dtime"].values, lnQ_m, dt_m)
    span["load"] = np.exp(Xp @ beta) * smear * span["Q_m3s"].values
    djfm = span[span["date"].dt.month.isin([12, 1, 2, 3])]["load"].sum()
    return djfm / span["load"].sum()


def main():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0].copy()
    q["doy"] = q["date"].dt.dayofyear / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])

    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"] == "SiO2"]

    rows = []
    for river in RIVERS:
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            continue
        early = s[s["date"].dt.year < 2014]
        late = s[s["date"].dt.year >= 2014]
        if len(early) < 12 or len(late) < 12:
            continue
        frac_early = fit_and_predict_winter_frac(qr, early)
        frac_late = fit_and_predict_winter_frac(qr, late)
        rows.append(dict(river=river, n_early=len(early), n_late=len(late),
                         winter_frac_early=frac_early,
                         winter_frac_late=frac_late,
                         diff_pp=(frac_late - frac_early) * 100))

    res = pd.DataFrame(rows)
    lines = []
    w = lines.append
    w("=" * 76)
    w("PAPER 3 -- STEP 16: C-Q RATING STATIONARITY TEST")
    w("Split SiO2 samples into 2003-2013 and 2014-2024, fit separate")
    w("C-Q ratings, compare predicted DJFM/annual SiO2 load fraction.")
    w("=" * 76)
    w(f"\n{'river':<11}{'n_early':>9}{'n_late':>9}"
      f"{'early frac':>14}{'late frac':>13}{'diff (pp)':>13}")
    w("-" * 76)
    for _, r in res.iterrows():
        w(f"{r['river']:<11}{int(r['n_early']):>9}{int(r['n_late']):>9}"
          f"{r['winter_frac_early']*100:>13.1f}%{r['winter_frac_late']*100:>12.1f}%"
          f"{r['diff_pp']:>+13.2f}")
    diffs = res["diff_pp"].values
    w(f"\n  mean absolute drift : {np.mean(np.abs(diffs)):.2f} pp")
    w(f"  mean signed drift   : {np.mean(diffs):+.2f} pp")
    t_stat, p_val = stats.ttest_1samp(diffs, 0.0)
    w(f"  paired t-test vs 0  : t = {t_stat:+.2f}  p = {p_val:.3f}  (n={len(diffs)})")
    w("")
    w("  Interpretation:")
    w("    |diff| < 2 pp per river and p > 0.05 -> stationarity defensible.")
    w("    |diff| > 5 pp or significant p        -> material non-stationarity;")
    w("                                              silica fractions need")
    w("                                              an uncertainty band.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step16_cq_stationarity_report.txt").write_text(
        report, encoding="utf-8")
    res.to_csv(ROOT / "step16_cq_stationarity.csv", index=False)


if __name__ == "__main__":
    main()
