"""Paper 3 -- step 15: time-resolved within-river causal evidence.

Converts the step-8 DiD (binary pre/post-dam comparison) into a
continuous trajectory: as basin reservoir storage filled year by year,
did the winter discharge fraction grow in step?

For each regulated river:
  1. Reconstruct cumulative basin-storage curve from commissioning dates.
  2. Compute annual time series of DJFM/annual discharge fraction.
  3. Difference vs unregulated paired control (climate-correction).
  4. Test whether the differential tracks the storage curve.

If the differential winter-Q fraction (regulated - control) trends UP
with cumulative storage and stabilizes when storage plateaus, that is
within-river continuous-dose-response causal evidence -- the strongest
single design available for n=1 within-river.

Pairing:
  Yenisey   <- vs Lena    (step-8 placebo)
  Ob        <- vs Lena    (step-8 placebo; Lena's own Vilyuy noted)
  Mackenzie <- vs Yukon   (geographic + climatic match)
  Kolyma    <- vs Yukon   (no clean placebo; report as descriptive)

Storage timeline (km^3, by completion year; step function -- conservative
underestimate of correlation since true filling is gradual over 3-5 yr):

Yenisey basin
  Irkutsk 1959 +2.1; Bratsk 1967 +168.2; Krasnoyarsk 1967 +73.3
  Ust-Ilimsk 1977 +58.9; Sayano-Shushenskoye 1985 +31.0
  Boguchany 2014 +58.2

Ob basin
  Novosibirsk 1957 +8.8; Bukhtarma 1960 +50.0

Mackenzie basin
  Bennett/Williston 1968 +74.0

Kolyma basin
  Kolymskaya 1981 +15.1

Lena basin (control; carries Vilyuy 1967 +35.9)

Yukon basin (control; Whitehorse 1958 +0.5 -- negligible)
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

# (commissioning_year, storage_km3)
COMMISSIONING = {
    "Yenisey": [(1959, 2.1), (1967, 168.2), (1967, 73.3),
                (1977, 58.9), (1985, 31.0), (2014, 58.2)],
    "Ob":      [(1957, 8.8), (1960, 50.0)],
    "Mackenzie": [(1968, 74.0)],
    "Kolyma":  [(1981, 15.1)],
    "Lena":    [(1967, 35.9)],            # Vilyuy, on tributary
    "Yukon":   [(1958, 0.5)],             # negligible
}


def cumulative_storage(river, year):
    return sum(s for y, s in COMMISSIONING.get(river, []) if y <= year)


def winter_fraction_per_wy(qr):
    qr = qr.copy()
    qr["wy"] = qr["date"].dt.year + (qr["date"].dt.month >= 10).astype(int)
    qr["is_djfm"] = qr["date"].dt.month.isin([12, 1, 2, 3])
    g = qr.groupby("wy")
    ann = g["Q_m3s"].sum()
    djfm = qr[qr["is_djfm"]].groupby("wy")["Q_m3s"].sum()
    counts = g["Q_m3s"].count()
    out = pd.DataFrame({"djfm": djfm, "ann": ann, "n": counts}).dropna()
    out = out[(out["ann"] > 0) & (out["n"] >= 350)]
    out["frac"] = out["djfm"] / out["ann"]
    return out["frac"]


def pearson(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    xm, ym = x.mean(), y.mean()
    num = ((x - xm) * (y - ym)).sum()
    den = np.sqrt(((x - xm) ** 2).sum() * ((y - ym) ** 2).sum())
    return num / den, len(x)


def main():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv",
                    parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0]

    series = {r: winter_fraction_per_wy(q[q["river"] == r])
              for r in COMMISSIONING}

    PAIRS = [
        ("Yenisey",   "Lena",  "Vilyuy on Lena adds 36 km^3, much smaller"),
        ("Ob",        "Lena",  "same Lena placebo; Vilyuy effect noted"),
        ("Mackenzie", "Yukon", "geographic match; weak DOR contrast"),
        ("Kolyma",    "Yukon", "descriptive only; Kolyma record starts 1978"),
    ]

    lines = []
    w = lines.append
    w("=" * 84)
    w("PAPER 3 -- STEP 15: TIME-RESOLVED RESERVOIR-FILLING vs WINTER Q")
    w("Does differential winter-Q fraction (regulated - control) track")
    w("cumulative basin-storage curve year by year?")
    w("=" * 84)

    trajectory_rows = []
    summary_rows = []
    for reg, ctl, note in PAIRS:
        rf, cf = series[reg], series[ctl]
        years_common = sorted(set(rf.index) & set(cf.index))
        diff = pd.Series([rf.loc[y] - cf.loc[y] for y in years_common],
                         index=years_common)
        # add control's own cumulative storage (Lena has Vilyuy)
        storage_reg = pd.Series([cumulative_storage(reg, y)
                                 for y in years_common], index=years_common)
        storage_ctl = pd.Series([cumulative_storage(ctl, y)
                                 for y in years_common], index=years_common)
        storage_diff = storage_reg - storage_ctl

        r_raw, n_raw = pearson(storage_reg.values, rf.loc[years_common].values)
        r_diff, n_diff = pearson(storage_diff.values, diff.values)

        # Detrended correlation: remove linear time trend from both series
        # before correlating. Addresses the "two monotone series correlate"
        # critique by isolating year-to-year variability shared between
        # storage curve and winter Q response.
        def _detrend(x, t):
            t = np.asarray(t, float)
            x = np.asarray(x, float)
            mask = np.isfinite(x) & np.isfinite(t)
            if mask.sum() < 3:
                return x
            slope_t, intercept_t = np.polyfit(t[mask], x[mask], 1)
            return x - (slope_t * t + intercept_t)

        years_arr = np.array(years_common, float)
        diff_dt = _detrend(diff.values, years_arr)
        storage_diff_dt = _detrend(storage_diff.values, years_arr)
        r_diff_dt, _ = pearson(storage_diff_dt, diff_dt)
        rf_dt = _detrend(rf.loc[years_common].values, years_arr)
        storage_reg_dt = _detrend(storage_reg.values, years_arr)
        r_raw_dt, _ = pearson(storage_reg_dt, rf_dt)

        # decadal means to make the pattern visible
        decades = sorted(set((y // 10) * 10 for y in years_common))
        dec_storage = [storage_diff[(storage_diff.index >= d)
                                    & (storage_diff.index < d + 10)].mean()
                       for d in decades]
        dec_diff = [diff[(diff.index >= d) & (diff.index < d + 10)].mean() * 100
                    for d in decades]
        dec_reg = [rf[(rf.index >= d) & (rf.index < d + 10)].mean() * 100
                   for d in decades if d in [x // 10 * 10 for x in rf.index]]

        w(f"\n--- {reg} (regulated)  vs  {ctl} (control) ---")
        w(f"  note: {note}")
        w(f"  years compared: {years_common[0]} - {years_common[-1]}  (n={n_diff})")
        w(f"\n  Pearson r:")
        w(f"    {reg} winter-Q frac     ~ {reg} cumulative storage  : "
          f"r = {r_raw:+.3f}  (n={n_raw})")
        w(f"    ({reg} - {ctl}) winter-Q ~ ({reg} - {ctl}) storage  : "
          f"r = {r_diff:+.3f}  (n={n_diff})  <-- climate-corrected")
        w(f"  Detrended Pearson r (linear time trend removed from both series):")
        w(f"    {reg} winter-Q frac     ~ {reg} cumulative storage  : "
          f"r = {r_raw_dt:+.3f}")
        w(f"    ({reg} - {ctl}) winter-Q ~ ({reg} - {ctl}) storage  : "
          f"r = {r_diff_dt:+.3f}  <-- detrended climate-corrected")

        w(f"\n  Decadal means (climate-corrected):")
        w(f"  {'decade':>8}{'storage diff (km3)':>22}{'winter Q diff (pp)':>22}")
        for d, s, dd in zip(decades, dec_storage, dec_diff):
            w(f"  {d:>5}s {s:>22.1f}{dd:>22.2f}")

        summary_rows.append(dict(
            regulated=reg, control=ctl,
            years_start=years_common[0], years_end=years_common[-1], n=n_diff,
            r_raw=r_raw, r_climate_corrected=r_diff,
            r_raw_detrended=r_raw_dt,
            r_climate_corrected_detrended=r_diff_dt,
        ))
        for y in years_common:
            trajectory_rows.append(dict(
                regulated=reg, control=ctl, year=y,
                reg_winter_frac=rf.loc[y], ctl_winter_frac=cf.loc[y],
                diff_pp=(rf.loc[y] - cf.loc[y]) * 100,
                reg_cum_storage=storage_reg.loc[y],
                ctl_cum_storage=storage_ctl.loc[y],
                storage_diff_km3=storage_diff.loc[y],
            ))

    w("\n" + "=" * 84)
    w("  Pearson r interpretation:")
    w("    r > 0.5  : differential winter Q fraction tracks the storage curve")
    w("               -- continuous-dose-response causal evidence within-river.")
    w("    r ~ 0    : winter Q changes are independent of reservoir filling")
    w("               -- DiD signal at the breakpoint not sustained over time.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step15_storage_filling_report.txt").write_text(
        report, encoding="utf-8")
    pd.DataFrame(summary_rows).to_csv(
        ROOT / "step15_storage_filling_summary.csv", index=False)
    pd.DataFrame(trajectory_rows).to_csv(
        ROOT / "step15_storage_filling.csv", index=False)


if __name__ == "__main__":
    main()
