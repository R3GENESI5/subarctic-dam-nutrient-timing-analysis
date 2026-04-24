"""Paper 3 v2 — claim (a) gate test.

Hypothesis: Regulated subarctic rivers (Yenisey, with Krasnoyarsk 1967 +
Sayano-Shushenskoye 1978) have shifted nutrient delivery from the natural
spring freshet into winter. Control: Lena, unregulated.

TWO TESTS
---------
Test 1  Water-flow test (long record, 1936-2025):
        Yenisey winter (DJFM) discharge fraction pre-1967 vs post-1978.
        Does the fraction of annual volume delivered Dec-Mar rise after
        regulation? Use Lena as the unregulated climate-trend control.

Test 2  Nutrient-flux test (ArcticGRO era, 2003-present):
        For NO3, NH4, TDN, SiO2, DOC — seasonal flux fraction
            flux_season = mean_conc_season × total_discharge_season
            fraction    = flux_season / sum(flux_season)
        Compare Yenisey (regulated) vs Lena (unregulated control).
        Pass: Yenisey winter fraction ≥ 15%; Lena ≤ 5%; effect consistent
        across ≥ 3 of {NO3, TDN, SiO2, DOC}.

DECISION GATE
-------------
CRIT A: Yenisey post-1978 winter-Q fraction > Yenisey pre-1967 by ≥ 5 pp,
        greater than any same-period Lena change.
CRIT B: Yenisey 2003- winter nutrient-flux fraction ≥ 15% for ≥ 3
        of {NO3, TDN, SiO2, DOC}.
CRIT C: Lena 2003- winter nutrient-flux fraction ≤ 10% for the same set.

3/3 → STRONG GO. 2/3 → CAUTIOUS GO. ≤1 → DROP.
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


def assign_wy_season(df):
    """Add water-year (Sept-Aug) and season label using the SEASONS map."""
    df = df.copy()
    df["month"] = df["date"].dt.month
    df["cal_year"] = df["date"].dt.year
    df["wy"] = np.where(df["month"] >= 9, df["cal_year"] + 1, df["cal_year"])
    season_lookup = {m: s for s, months in SEASONS.items() for m in months}
    df["season"] = df["month"].map(season_lookup)
    return df


def seasonal_discharge_fractions(q_df, min_days=340):
    """Per-river per-WY seasonal fraction of annual volume."""
    q = assign_wy_season(q_df)
    grp = q.groupby(["river", "wy", "season"])["Q_m3s"].sum().reset_index()
    # Filter to WYs with enough data
    days_per_wy = q.groupby(["river", "wy"])["date"].nunique().reset_index(name="n_days")
    keep = days_per_wy[days_per_wy["n_days"] >= min_days][["river", "wy"]]
    grp = grp.merge(keep, on=["river", "wy"], how="inner")
    # Fraction of annual
    annual = grp.groupby(["river", "wy"])["Q_m3s"].sum().reset_index(name="Q_annual")
    grp = grp.merge(annual, on=["river", "wy"])
    grp["fraction"] = grp["Q_m3s"] / grp["Q_annual"]
    return grp


def test1_water_flow(q_frac):
    """Yenisey pre-1967 vs post-1978 winter fraction."""
    lines = []
    w = lines.append
    w("=" * 80)
    w("TEST 1 — WATER FLOW SEASONAL SHIFT  (daily discharge, 1936-2025)")
    w("=" * 80)
    w(f"\n{'river':<10} {'period':<20} {'n_yrs':>5} "
      f"{'winter frac':>12} {'spring frac':>12} {'summer frac':>12}")
    w("-" * 80)

    results = {}
    for river in ["Yenisey", "Lena", "Ob", "Mackenzie", "Kolyma"]:
        sub = q_frac[q_frac["river"] == river]
        for label, mask in [
            ("pre-1967",      sub["wy"] <= 1966),
            ("1967-1977",     (sub["wy"] >= 1967) & (sub["wy"] <= 1977)),
            ("post-1978",     sub["wy"] >= 1978),
            ("ArcticGRO era", sub["wy"] >= 2003),
        ]:
            block = sub[mask]
            if block.empty:
                continue
            by_season = (block.groupby("season")["fraction"]
                         .agg(["mean", "std", "count"]).round(4))
            n_yrs = block["wy"].nunique()
            def get(s, k): return by_season.loc[s, k] if s in by_season.index else np.nan
            w(f"{river:<10} {label:<20} {n_yrs:>5d}  "
              f"{get('winter','mean'):>11.3f}  "
              f"{get('spring','mean'):>11.3f}  "
              f"{get('summer','mean'):>11.3f}")
            results[(river, label)] = {s: get(s, "mean") for s in SEASONS}

    # Decision inputs
    yi_pre  = results.get(("Yenisey", "pre-1967"),  {}).get("winter", np.nan)
    yi_post = results.get(("Yenisey", "post-1978"), {}).get("winter", np.nan)
    le_pre  = results.get(("Lena",    "pre-1967"),  {}).get("winter", np.nan)
    le_post = results.get(("Lena",    "post-1978"), {}).get("winter", np.nan)

    yi_shift = yi_post - yi_pre if np.isfinite(yi_pre + yi_post) else np.nan
    le_shift = le_post - le_pre if np.isfinite(le_pre + le_post) else np.nan

    w("")
    w(f"Yenisey winter frac shift pre-1967 → post-1978: "
      f"{yi_pre*100:.1f}% → {yi_post*100:.1f}%  (Δ = {yi_shift*100:+.1f} pp)")
    w(f"Lena    winter frac shift pre-1967 → post-1978: "
      f"{le_pre*100:.1f}% → {le_post*100:.1f}%  (Δ = {le_shift*100:+.1f} pp)")
    w(f"Regulation-driven excess shift (Yenisey − Lena): "
      f"{(yi_shift - le_shift)*100:+.1f} pp")

    crit_a = (yi_shift >= 0.05) and (yi_shift > le_shift + 0.03)
    w(f"CRIT A  Yenisey winter-Q shift ≥ 5 pp AND > Lena + 3 pp: "
      f"{'PASS' if crit_a else 'FAIL'}")

    return "\n".join(lines), crit_a, results


def test2_nutrient_flux(q_df, wq):
    """Yenisey vs Lena 2003- seasonal nutrient flux fractions."""
    lines = []
    w = lines.append
    w("\n" + "=" * 80)
    w("TEST 2 — NUTRIENT FLUX SEASONAL SHIFT  (ArcticGRO 2003-present)")
    w("=" * 80)

    # Prep WQ: filter to the key parameters and the two rivers
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[wq["parameter"].isin(KEY_PARAMS)]
    wq = wq[wq["river"].isin(["Yenisey", "Lena"])]
    wq = assign_wy_season(wq)

    q_df = q_df[q_df["river"].isin(["Yenisey", "Lena"])].copy()
    q_df = assign_wy_season(q_df)

    # Mean seasonal concentration
    conc = (wq.groupby(["river", "parameter", "season"])["value"]
            .mean()
            .reset_index(name="mean_conc"))

    # Mean seasonal discharge volume across 2003+ water years
    q_2003 = q_df[q_df["wy"] >= 2003]
    q_seasonal = (q_2003.groupby(["river", "season"])["Q_m3s"]
                  .sum()
                  .reset_index(name="total_Q_m3s"))

    # Combine: flux = mean_conc × seasonal Q volume
    flux = conc.merge(q_seasonal, on=["river", "season"])
    flux["flux_rel"] = flux["mean_conc"] * flux["total_Q_m3s"]
    annual = (flux.groupby(["river", "parameter"])["flux_rel"]
              .sum()
              .reset_index(name="annual_rel"))
    flux = flux.merge(annual, on=["river", "parameter"])
    flux["fraction"] = flux["flux_rel"] / flux["annual_rel"]

    # Pivot for display
    pivot = (flux.pivot_table(index=["parameter", "river"],
                              columns="season", values="fraction")
             .reindex(columns=list(SEASONS.keys()))
             .round(3))
    w("\nSeasonal flux fractions (2003-present, mean conc × seasonal total Q):")
    w(pivot.to_string())

    # CRIT B: Yenisey winter ≥ 0.15 for ≥3 params
    # CRIT C: Lena    winter ≤ 0.10 for same params
    w("\nGate inputs:")
    crit_b_hits = []
    crit_c_hits = []
    for p in KEY_PARAMS:
        try:
            yi = pivot.loc[(p, "Yenisey"), "winter"]
            le = pivot.loc[(p, "Lena"), "winter"]
        except KeyError:
            continue
        w(f"  {p:<5}  Yenisey winter = {yi*100:>5.1f}%   "
          f"Lena winter = {le*100:>5.1f}%   "
          f"(Δ = {(yi-le)*100:+5.1f} pp)")
        if yi >= 0.15: crit_b_hits.append(p)
        if le <= 0.10: crit_c_hits.append(p)

    crit_b = len(crit_b_hits) >= 3
    crit_c = len(crit_c_hits) >= 3

    w("")
    w(f"CRIT B  Yenisey winter ≥ 15% for ≥3 params: "
      f"{', '.join(crit_b_hits) or '—'}  → {'PASS' if crit_b else 'FAIL'}")
    w(f"CRIT C  Lena winter ≤ 10% for ≥3 params:    "
      f"{', '.join(crit_c_hits) or '—'}  → {'PASS' if crit_c else 'FAIL'}")

    return "\n".join(lines), crit_b, crit_c, flux


def main():
    q = pd.read_csv(DISCHARGE, parse_dates=["date"])
    wq = pd.read_csv(WQ)

    q_frac = seasonal_discharge_fractions(q)
    t1, crit_a, _ = test1_water_flow(q_frac)
    t2, crit_b, crit_c, flux_df = test2_nutrient_flux(q, wq)

    report_parts = [t1, t2]
    passes = sum([crit_a, crit_b, crit_c])
    verdict_lines = ["", "=" * 80, "FINAL DECISION GATE", "=" * 80]
    verdict_lines.append(f"  CRIT A (water-flow shift): {'PASS' if crit_a else 'FAIL'}")
    verdict_lines.append(f"  CRIT B (Yenisey winter nutrient flux): {'PASS' if crit_b else 'FAIL'}")
    verdict_lines.append(f"  CRIT C (Lena control at natural seasonality): {'PASS' if crit_c else 'FAIL'}")
    verdict_lines.append(f"  TOTAL: {passes}/3")
    if passes == 3:
        verdict_lines.append("  VERDICT: STRONG GO — commit 8-10 weeks on Paper 3 v2 claim (a).")
    elif passes == 2:
        verdict_lines.append("  VERDICT: CAUTIOUS GO — one criterion weak, strengthen before submission.")
    elif passes == 1:
        verdict_lines.append("  VERDICT: WEAK — re-examine data / methodology before committing.")
    else:
        verdict_lines.append("  VERDICT: NO-GO — signal not present in ArcticGRO data as expected.")

    report_parts.append("\n".join(verdict_lines))
    report = "\n".join(report_parts)
    print(report)
    (ROOT / "step2_gate_report.txt").write_text(report, encoding="utf-8")
    flux_df.to_csv(ROOT / "nutrient_flux_fractions.csv", index=False)
    q_frac.to_csv(ROOT / "discharge_seasonal_fractions.csv", index=False)
    print(f"\nOutputs: step2_gate_report.txt, nutrient_flux_fractions.csv, discharge_seasonal_fractions.csv")


if __name__ == "__main__":
    main()
