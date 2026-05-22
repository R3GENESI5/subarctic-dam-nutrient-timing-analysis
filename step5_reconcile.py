"""Paper 3 v2 -- step 5: reconcile the NO3 / NH4 winter-load estimate.

step3 (mean-conc x seasonal Q) and step4 (LOADEST 6-term C-Q rating)
disagree by 15-30 pp on winter NO3/NH4 fractions. This script estimates
the winter-load fraction four ways to pin down which to trust:

  A  mean-conc x Q     season-mean concentration x seasonal Q   (= step3)
  B  flow-weighted     season SUM(C*Q)/SUM(Q) x seasonal Q      (model-free)
  C  rating quadratic  LOADEST 6-term  1,z,z^2,sin,cos,t        (= step4)
  D  rating linear     LOADEST 5-term  1,z,sin,cos,t  (drops z^2)

A and B use observed concentrations only -- no curve, no extrapolation.
C and D are rating curves; D isolates whether the z^2 curvature is what
inflates the winter prediction at the lowest (winter) flows.

Reading: if A, B and D cluster and C is the lone outlier, the quadratic
curvature inflated the winter NO3 estimate and the model-free value
stands. If C and D agree, the rating method as a class is the issue.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SEASONS = {"winter": [12, 1, 2, 3], "spring": [4, 5, 6],
           "summer": [7, 8, 9], "fall": [10, 11]}
SEASON_LOOKUP = {m: s for s, ms in SEASONS.items() for m in ms}
KEY_PARAMS = ["NO3", "NH4", "TDN", "SiO2", "DOC"]
DROP_FLAGS = {"BD"}
MIN_SAMPLES = 25


def load_data():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0].copy()
    q["doy"] = q["date"].dt.dayofyear / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])
    q["season"] = q["date"].dt.month.map(SEASON_LOOKUP)

    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"].isin(KEY_PARAMS)]
    return q, wq


def winter_frac_from_loads(season_load):
    total = season_load.sum()
    return season_load.get("winter", 0.0) / total if total > 0 else np.nan


def rating_winter_frac(s, span, cols):
    """Fit ln(C) ~ cols, Duan-smear, predict over span, winter load fraction."""
    zc = (s["lnQ"] - s["lnQ"].mean()).values
    tc = (s["dtime"] - s["dtime"].mean()).values
    feat = {"1": np.ones(len(s)), "z": zc, "z2": zc ** 2,
            "sin": np.sin(2 * np.pi * s["doy"].values),
            "cos": np.cos(2 * np.pi * s["doy"].values), "t": tc}
    X = np.column_stack([feat[c] for c in cols])
    y = np.log(s["value"].values)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    smear = np.exp(y - X @ beta).mean()

    zc2 = (span["lnQ"] - s["lnQ"].mean()).values
    tc2 = (span["dtime"] - s["dtime"].mean()).values
    f2 = {"1": np.ones(len(span)), "z": zc2, "z2": zc2 ** 2,
          "sin": np.sin(2 * np.pi * span["doy"].values),
          "cos": np.cos(2 * np.pi * span["doy"].values), "t": tc2}
    Xp = np.column_stack([f2[c] for c in cols])
    load = np.exp(Xp @ beta) * smear * span["Q_m3s"].values
    return winter_frac_from_loads(
        pd.Series(load).groupby(span["season"].values).sum())


def main():
    q, wq = load_data()
    rivers = sorted(set(wq["river"]) & set(q["river"]))
    quad = ["1", "z", "z2", "sin", "cos", "t"]
    lin = ["1", "z", "sin", "cos", "t"]

    rows = []
    for river in rivers:
        qr = q[q["river"] == river]
        for p in KEY_PARAMS:
            s = wq[(wq["river"] == river) & (wq["parameter"] == p)][["date", "value"]]
            s = s.merge(qr[["date", "lnQ", "doy", "dtime", "season"]],
                        on="date", how="inner")
            if len(s) < MIN_SAMPLES:
                continue
            s = s.assign(Qs=np.exp(s["lnQ"].values))
            span = qr[(qr["date"] >= s["date"].min())
                      & (qr["date"] <= s["date"].max())]
            qtot = span.groupby("season")["Q_m3s"].sum()

            # A -- mean concentration x seasonal Q
            mean_c = s.groupby("season")["value"].mean()
            load_a = (mean_c * qtot).dropna()
            # B -- flow-weighted concentration x seasonal Q
            fw = s.groupby("season").apply(
                lambda d: np.average(d["value"], weights=d["Qs"]))
            load_b = (fw * qtot).dropna()

            rows.append(dict(
                river=river, parameter=p, n=len(s),
                A_meanC=winter_frac_from_loads(load_a),
                B_flowwt=winter_frac_from_loads(load_b),
                C_quad=rating_winter_frac(s, span, quad),
                D_linear=rating_winter_frac(s, span, lin),
            ))

    res = pd.DataFrame(rows)
    for c in ["A_meanC", "B_flowwt", "C_quad", "D_linear"]:
        res[c] = (res[c] * 100).round(1)
    res["model_free_spread"] = (res["B_flowwt"] - res["A_meanC"]).abs()

    lines = []
    w = lines.append
    w("=" * 80)
    w("PAPER 3 -- STEP 5: WINTER-LOAD FRACTION RECONCILED FOUR WAYS (%)")
    w("A mean-conc xQ | B flow-weighted | C rating+z^2 | D rating linear")
    w("=" * 80)
    for p in KEY_PARAMS:
        sub = res[res["parameter"] == p]
        if sub.empty:
            continue
        w(f"\n  {p}")
        w(f"    {'river':<11}{'A':>8}{'B':>8}{'C':>8}{'D':>8}")
        for _, r in sub.sort_values("river").iterrows():
            w(f"    {r['river']:<11}{r['A_meanC']:>8.1f}{r['B_flowwt']:>8.1f}"
              f"{r['C_quad']:>8.1f}{r['D_linear']:>8.1f}")

    res.to_csv(ROOT / "step5_reconcile.csv", index=False)
    report = "\n".join(lines)
    print(report)
    (ROOT / "step5_reconcile_report.txt").write_text(report, encoding="utf-8")
    print("\nOutputs: step5_reconcile_report.txt, step5_reconcile.csv")


if __name__ == "__main__":
    main()
