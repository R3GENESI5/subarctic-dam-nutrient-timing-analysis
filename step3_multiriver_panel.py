"""Paper 3 v2 — Week 1: multi-river seasonal nutrient panel.

Extends the Yenisey-vs-Lena gate test (step2_seasonal_gate.py) to every
river present in the ArcticGRO record. Produces the multi-river seasonal
nutrient flux panel on which the circum-subarctic synthesis is built.

Method (unchanged from step 2, for consistency with the passed gate):
    flux_season = mean_conc_season  x  total_discharge_season
    fraction    = flux_season / sum_over_seasons(flux_season)

NOTE: the README paper plan replaces this mean-conc x seasonal-Q estimate
with a proper concentration-discharge rating (LOADEST / LOADFLEX) in
Week 3. This Week-1 panel uses the cheap method only, to extend coverage
and keep the numbers directly comparable to the step-2 gate.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DISCHARGE = ROOT / "arcticgro_discharge_6rivers.csv"
WQ = ROOT / "arcticgro_water_quality.csv"

SEASONS = {
    "winter": [12, 1, 2, 3],
    "spring": [4, 5, 6],
    "summer": [7, 8, 9],
    "fall":   [10, 11],
}
KEY_PARAMS = ["NO3", "NH4", "TDN", "SiO2", "DOC"]
GRO_ERA = 2003


def assign_wy_season(df):
    """Add water-year (Sept-Aug) and season label using the SEASONS map."""
    df = df.copy()
    df["month"] = df["date"].dt.month
    df["cal_year"] = df["date"].dt.year
    df["wy"] = np.where(df["month"] >= 9, df["cal_year"] + 1, df["cal_year"])
    season_lookup = {m: s for s, months in SEASONS.items() for m in months}
    df["season"] = df["month"].map(season_lookup)
    return df


def main():
    q = pd.read_csv(DISCHARGE, parse_dates=["date"])
    wq = pd.read_csv(WQ)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[wq["parameter"].isin(KEY_PARAMS)]

    # The ArcticGRO water-quality export transliterates the Ob as "Ob'";
    # the discharge export uses "Ob". Strip apostrophes so the two join.
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    q["river"] = q["river"].str.replace("'", "", regex=False)

    rivers = sorted(set(wq["river"]) & set(q["river"]))

    wq = assign_wy_season(wq)
    q = assign_wy_season(q)
    q = q[q["wy"] >= GRO_ERA]

    # Mean seasonal concentration, per river x parameter x season.
    conc = (wq.groupby(["river", "parameter", "season"])["value"]
            .mean()
            .reset_index(name="mean_conc"))

    # Total seasonal discharge volume across 2003+ water years.
    q_season = (q.groupby(["river", "season"])["Q_m3s"]
                .sum()
                .reset_index(name="total_Q_m3s"))

    # Flux fraction = (mean conc x seasonal Q) / annual sum.
    flux = conc.merge(q_season, on=["river", "season"])
    flux["flux_rel"] = flux["mean_conc"] * flux["total_Q_m3s"]
    annual = (flux.groupby(["river", "parameter"])["flux_rel"]
              .sum()
              .reset_index(name="annual_rel"))
    flux = flux.merge(annual, on=["river", "parameter"])
    flux["fraction"] = flux["flux_rel"] / flux["annual_rel"]

    panel = (flux.pivot_table(index=["parameter", "river"],
                              columns="season", values="fraction")
             .reindex(columns=list(SEASONS.keys()))
             .round(3))

    lines = []
    w = lines.append
    w("=" * 78)
    w("PAPER 3 — WEEK 1 MULTI-RIVER SEASONAL NUTRIENT PANEL")
    w("ArcticGRO 2003-present | winter = Dec-Mar | mean conc x seasonal Q")
    w("=" * 78)
    w(f"\nRivers with both water-quality and discharge data: {', '.join(rivers)}")
    w("")
    w(panel.to_string())
    w("")
    w("-" * 78)
    w("Winter nutrient-flux fraction by river (ranked high to low):")
    for p in KEY_PARAMS:
        if p not in panel.index.get_level_values("parameter"):
            continue
        sub = panel.xs(p, level="parameter")["winter"].sort_values(ascending=False)
        w(f"\n  {p}:")
        for river, val in sub.items():
            w(f"    {river:<12} {val * 100:5.1f}%")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step3_panel_report.txt").write_text(report, encoding="utf-8")
    panel.to_csv(ROOT / "step3_multiriver_panel.csv")
    print("\nOutputs: step3_panel_report.txt, step3_multiriver_panel.csv")


if __name__ == "__main__":
    main()
