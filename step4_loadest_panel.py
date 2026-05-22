"""Paper 3 v2 -- LOADEST-style concentration-discharge rating.

Replaces the step-3 mean-conc x seasonal-Q flux estimate with a proper
concentration-discharge (C-Q) rating, following the LOADEST regression
core (Runkel et al. 2004):

    ln(C) = b0 + b1*z + b2*z^2 + b3*sin(2pi*doy) + b4*cos(2pi*doy) + b5*t
    z   = ln(Q) - mean(ln(Q))         (centred log discharge)
    doy = day-of-year / 365.25        (annual harmonic)
    t   = decimal year - mean         (slow trend)

The rating is fitted on paired (sample concentration, same-day discharge)
points, then used to predict concentration for every day of the daily
discharge record within the sampled span. Daily load = predicted C x daily
Q; seasonal fractions follow. Retransformation bias is removed with the
Duan (1983) smearing estimator.

Purpose: test whether the elevated Yukon winter nutrient fractions seen in
step3 survive a proper flux method, or were an artefact of mean-conc x Q.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DISCHARGE = ROOT / "arcticgro_discharge_6rivers.csv"
WQ = ROOT / "arcticgro_water_quality.csv"
STEP3 = ROOT / "step3_multiriver_panel.csv"

SEASONS = {"winter": [12, 1, 2, 3], "spring": [4, 5, 6],
           "summer": [7, 8, 9], "fall": [10, 11]}
SEASON_LOOKUP = {m: s for s, ms in SEASONS.items() for m in ms}
KEY_PARAMS = ["NO3", "NH4", "TDN", "SiO2", "DOC"]
DROP_FLAGS = {"BD"}     # below-detection: censored, excluded from the OLS rating
MIN_SAMPLES = 25        # minimum paired points for a stable 6-term rating


def design_matrix(lnQ, doy, dtime, lnQ_mean, dtime_mean):
    """LOADEST-style rating predictors. The model specification lives here.

    Standard 6-term model: intercept, centred lnQ, lnQ^2, annual sine and
    cosine, slow time trend. Editing the columns of this matrix is the one
    scientific knob in the analysis -- e.g. add a semi-annual harmonic
    sin/cos(4pi*doy) for rivers with a strong sub-annual cycle, or drop the
    trend term for short records.
    """
    z = lnQ - lnQ_mean
    t = dtime - dtime_mean
    return np.column_stack([
        np.ones_like(z),
        z,
        z ** 2,
        np.sin(2 * np.pi * doy),
        np.cos(2 * np.pi * doy),
        t,
    ])


def fit_rating(s):
    """OLS rating on paired (lnC, lnQ, doy, dtime); Duan smearing factor."""
    lnQ_mean = s["lnQ"].mean()
    dtime_mean = s["dtime"].mean()
    X = design_matrix(s["lnQ"].values, s["doy"].values, s["dtime"].values,
                      lnQ_mean, dtime_mean)
    y = s["lnC"].values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    ss_tot = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (resid ** 2).sum() / ss_tot if ss_tot > 0 else np.nan
    return dict(beta=beta, lnQ_mean=lnQ_mean, dtime_mean=dtime_mean,
                smear=np.exp(resid).mean(), r2=r2,
                lnQ_min=s["lnQ"].min(), lnQ_max=s["lnQ"].max())


def main():
    q = pd.read_csv(DISCHARGE, parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0].copy()
    q["doy"] = q["date"].dt.dayofyear / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])
    q["season"] = q["date"].dt.month.map(SEASON_LOOKUP)

    wq = pd.read_csv(WQ)
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"].isin(KEY_PARAMS)]

    old = pd.read_csv(STEP3)

    rivers = sorted(set(wq["river"]) & set(q["river"]))
    rows = []
    for river in rivers:
        qr = q[q["river"] == river].copy()
        for p in KEY_PARAMS:
            s = wq[(wq["river"] == river) & (wq["parameter"] == p)][["date", "value"]]
            s = s.merge(qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
            if len(s) < MIN_SAMPLES:
                continue
            s = s.assign(lnC=np.log(s["value"].values))
            fit = fit_rating(s)

            # Predict over the daily record within the sampled date span.
            span = qr[(qr["date"] >= s["date"].min())
                      & (qr["date"] <= s["date"].max())].copy()
            X = design_matrix(span["lnQ"].values, span["doy"].values,
                              span["dtime"].values, fit["lnQ_mean"],
                              fit["dtime_mean"])
            span["C_pred"] = np.exp(X @ fit["beta"]) * fit["smear"]
            span["load"] = span["C_pred"] * span["Q_m3s"]

            by_season = span.groupby("season")["load"].sum()
            total = by_season.sum()
            winter_frac = by_season.get("winter", 0.0) / total

            wd = span[span["season"] == "winter"]
            extrap = float(((wd["lnQ"] < fit["lnQ_min"])
                            | (wd["lnQ"] > fit["lnQ_max"])).mean())
            o = old[(old["river"] == river) & (old["parameter"] == p)]
            old_w = float(o["winter"].iloc[0]) if len(o) else np.nan
            rows.append(dict(river=river, parameter=p, n=len(s),
                             r2=fit["r2"], old_winter=old_w,
                             loadest_winter=winter_frac,
                             delta=winter_frac - old_w,
                             winter_extrap=extrap))

    res = pd.DataFrame(rows)

    lines = []
    w = lines.append
    w("=" * 84)
    w("PAPER 3 -- LOADEST-STYLE C-Q RATING vs step3 mean-conc x Q")
    w("ArcticGRO 2003-2021 | winter = Dec-Mar | Duan-smeared rating")
    w("=" * 84)
    w("")
    w(f"{'river':<11}{'param':<7}{'n':>4}{'R2':>7}"
      f"{'old win%':>10}{'LOADEST%':>10}{'delta pp':>10}{'win extrap':>12}")
    w("-" * 84)
    for _, r in res.sort_values(["parameter", "river"]).iterrows():
        w(f"{r['river']:<11}{r['parameter']:<7}{r['n']:>4.0f}{r['r2']:>7.2f}"
          f"{r['old_winter'] * 100:>9.1f}%{r['loadest_winter'] * 100:>9.1f}%"
          f"{r['delta'] * 100:>+9.1f} {r['winter_extrap'] * 100:>10.0f}%")

    w("")
    w("-" * 84)
    w("LOADEST winter nutrient-flux fraction by river (ranked high to low):")
    for p in KEY_PARAMS:
        sub = res[res["parameter"] == p].sort_values("loadest_winter",
                                                     ascending=False)
        if sub.empty:
            continue
        w(f"\n  {p}:")
        for _, r in sub.iterrows():
            w(f"    {r['river']:<12}{r['loadest_winter'] * 100:5.1f}%"
              f"   (was {r['old_winter'] * 100:.1f}%)")

    w("")
    w("-" * 84)
    w("YUKON CHECK -- did the elevated winter fractions survive the rating?")
    yk = res[res["river"] == "Yukon"].sort_values("parameter")
    for _, r in yk.iterrows():
        verdict = ("dropped toward control" if r["delta"] < -0.03
                   else "held elevated" if r["loadest_winter"] >= 0.15
                   else "modest")
        w(f"    {r['parameter']:<6} {r['old_winter'] * 100:5.1f}%  ->"
          f" {r['loadest_winter'] * 100:5.1f}%   ({verdict})")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step4_loadest_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step4_loadest_panel.csv", index=False)
    print("\nOutputs: step4_loadest_report.txt, step4_loadest_panel.csv")


if __name__ == "__main__":
    main()
