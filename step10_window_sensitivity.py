"""Paper 3 -- step 10: bloom-window sensitivity sweep for step 7.

Reviewer ask: defend the literature bloom-window choice by showing
the regulated-control synchrony gap is robust to reasonable
perturbations of the (start_doy, end_doy) windows.

Sweep: for every river, perturb start_doy by ds and end_doy by de,
each in {-15, -10, -5, 0, +5, +10, +15} days. That gives 49 window
combinations per river. For each, compute the river's in-bloom
fraction. Then for each (ds, de) pair, compute the regulated mean
minus the control mean across rivers. Report:

  - the 0,0 (literature) gap (the step-7 headline)
  - min / median / max of the gap across all 49 perturbations
  - fraction of perturbations preserving a negative gap
  - heatmap of the gap on the (ds, de) grid

A robust result is: all 49 cells negative, range narrow.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}

RIVER_SHELF = {
    "Yukon":     ("Bering/Chukchi",    130, 200),
    "Mackenzie": ("Beaufort Sea",      170, 230),
    "Ob":        ("Kara Sea",          175, 230),
    "Yenisey":   ("Kara Sea",          175, 230),
    "Lena":      ("Laptev Sea",        165, 225),
    "Kolyma":    ("East Siberian Sea", 185, 240),
}
REGULATED = {"Ob", "Yenisey", "Mackenzie"}
SHIFTS = [-15, -10, -5, 0, 5, 10, 15]


def design_matrix(lnQ, doy, dtime, lnQ_mean, dtime_mean):
    z = lnQ - lnQ_mean
    t = dtime - dtime_mean
    return np.column_stack([np.ones_like(z), z, z ** 2,
                            np.sin(2 * np.pi * doy), np.cos(2 * np.pi * doy), t])


def daily_silica_load(qr, s):
    lnQ_m, dt_m = s["lnQ"].mean(), s["dtime"].mean()
    X = design_matrix(s["lnQ"].values, s["doy"].values, s["dtime"].values,
                      lnQ_m, dt_m)
    y = np.log(s["value"].values)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    smear = np.exp(y - X @ beta).mean()
    span = qr[(qr["date"] >= s["date"].min())
              & (qr["date"] <= s["date"].max())].copy()
    Xp = design_matrix(span["lnQ"].values, span["doy"].values,
                       span["dtime"].values, lnQ_m, dt_m)
    span["load"] = np.exp(Xp @ beta) * smear * span["Q_m3s"].values
    return span


def main():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0].copy()
    q["doy_int"] = q["date"].dt.dayofyear
    q["doy"] = q["doy_int"] / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])

    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"] == "SiO2"]

    # Fit one daily-load span per river (independent of window)
    spans = {}
    totals = {}
    for river in RIVER_SHELF:
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            continue
        span = daily_silica_load(qr, s)
        spans[river] = span
        totals[river] = span["load"].sum()

    # 2-D sweep
    gap_grid = np.full((len(SHIFTS), len(SHIFTS)), np.nan)
    sync_rows = []
    for i, ds in enumerate(SHIFTS):
        for j, de in enumerate(SHIFTS):
            reg_syncs, ctl_syncs = [], []
            for river, (shelf, b0, b1) in RIVER_SHELF.items():
                if river not in spans:
                    continue
                b0p, b1p = b0 + ds, b1 + de
                if b1p <= b0p:
                    continue
                mask = ((spans[river]["doy_int"] >= b0p)
                        & (spans[river]["doy_int"] <= b1p))
                sync = spans[river].loc[mask, "load"].sum() / totals[river]
                if river in REGULATED:
                    reg_syncs.append(sync)
                else:
                    ctl_syncs.append(sync)
                sync_rows.append(dict(river=river, ds=ds, de=de,
                                      start=b0p, end=b1p, sync=sync))
            gap_grid[i, j] = np.mean(reg_syncs) - np.mean(ctl_syncs)

    flat = gap_grid.flatten()
    n_total = flat.size
    n_neg = (flat < 0).sum()
    headline = gap_grid[SHIFTS.index(0), SHIFTS.index(0)]

    lines = []
    w = lines.append
    w("=" * 80)
    w("PAPER 3 -- STEP 10: BLOOM-WINDOW SENSITIVITY SWEEP")
    w("Synchrony gap (regulated mean - control mean), in percentage points,")
    w("across +/- 15-day perturbations of shelf bloom start and end DOY.")
    w("Rows: start_doy shift (ds). Cols: end_doy shift (de).")
    w("=" * 80)
    w(f"\n{'ds\\de':>8} " + " ".join(f"{de:>+5d}" for de in SHIFTS))
    w("-" * 80)
    for i, ds in enumerate(SHIFTS):
        row = " ".join(f"{gap_grid[i, j] * 100:>+5.1f}" for j in range(len(SHIFTS)))
        marker = "  <- literature" if ds == 0 else ""
        w(f"{ds:>+5d}    {row}{marker}")
    w("")
    w(f"  literature (ds=0, de=0) gap : {headline * 100:+.2f} pp")
    w(f"  min  across {n_total} perturbations : {flat.min() * 100:+.2f} pp")
    w(f"  median                              : {np.median(flat) * 100:+.2f} pp")
    w(f"  max                                 : {flat.max() * 100:+.2f} pp")
    w(f"  fraction of cells with negative gap : "
      f"{n_neg}/{n_total} = {100 * n_neg / n_total:.1f}%")
    w("")
    if n_neg == n_total:
        w("  Verdict: gap remains negative under EVERY +/-15-day perturbation.")
        w("  Step 7's synchrony result is robust to bloom-window choice.")
    elif n_neg >= 0.9 * n_total:
        w(f"  Verdict: gap negative in {100*n_neg/n_total:.0f}% of cells.")
        w("  Robust except at extreme window perturbations -- list exceptions:")
        for i, ds in enumerate(SHIFTS):
            for j, de in enumerate(SHIFTS):
                if gap_grid[i, j] >= 0:
                    w(f"    ds={ds:+d}, de={de:+d}: gap = "
                      f"{gap_grid[i, j] * 100:+.2f} pp")
    else:
        w("  Verdict: result is NOT robust -- gap flips sign in "
          f"{n_total - n_neg}/{n_total} cells. Reframe step 7.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step10_window_sensitivity_report.txt").write_text(report,
                                                               encoding="utf-8")
    pd.DataFrame(sync_rows).to_csv(ROOT / "step10_window_sensitivity.csv",
                                   index=False)


if __name__ == "__main__":
    main()
