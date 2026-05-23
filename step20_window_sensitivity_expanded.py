"""GlASS expansion -- Phase B Task B4: bloom-window sensitivity sweep
on the expanded n=20 panel.

For each (delta_start, delta_end) in {-15,-10,-5,0,5,10,15} x {-15,...,15}
(49 combinations), perturb every river's shelf bloom window by (ds, de)
days, recompute the regulated-minus-control synchrony gap and the
DOR dose-response OLS slope. Reports the 49-cell grid.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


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


SHIFTS = [-15, -10, -5, 0, 5, 10, 15]


def main():
    meta = pd.read_csv(ROOT / "glass_panel_meta.csv")
    q = pd.read_csv(ROOT / "glass_panel_discharge.csv", parse_dates=["date"])
    wq = pd.read_csv(ROOT / "glass_panel_chemistry.csv", parse_dates=["date"])

    q = q[q["Q_m3s"] > 0].copy()
    q["doy_int"] = q["date"].dt.dayofyear
    q["doy"] = q["doy_int"] / 365.25
    q["dtime"] = q["date"].dt.year + (q["date"].dt.dayofyear - 1) / 365.25
    q["lnQ"] = np.log(q["Q_m3s"])

    # Fit daily load span per river once (independent of window)
    print("Fitting per-river loads...")
    spans = {}
    totals = {}
    for _, m in meta.iterrows():
        river = m["river"]
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            continue
        span = daily_silica_load(qr, s)
        spans[river] = span
        totals[river] = span["load"].sum()

    # Sweep
    gap_grid = np.full((len(SHIFTS), len(SHIFTS)), np.nan)
    slope_grid = np.full((len(SHIFTS), len(SHIFTS)), np.nan)

    for i, ds in enumerate(SHIFTS):
        for j, de in enumerate(SHIFTS):
            reg_sync, ctl_sync, dor_list, sync_list = [], [], [], []
            for _, m in meta.iterrows():
                river = m["river"]
                if river not in spans:
                    continue
                b0 = int(m["bloom_start"]) + ds
                b1 = int(m["bloom_end"]) + de
                if b1 <= b0:
                    continue
                mask = ((spans[river]["doy_int"] >= b0)
                        & (spans[river]["doy_int"] <= b1))
                sync = spans[river].loc[mask, "load"].sum() / totals[river]
                if m["status_apriori"] == "regulated":
                    reg_sync.append(sync)
                else:
                    ctl_sync.append(sync)
                dor_list.append(m["dor"])
                sync_list.append(sync)
            gap_grid[i, j] = np.mean(reg_sync) - np.mean(ctl_sync)
            # OLS slope DOR vs sync
            dor_arr = np.array(dor_list)
            sync_arr = np.array(sync_list)
            dorm, syncm = dor_arr.mean(), sync_arr.mean()
            slope_grid[i, j] = (((dor_arr - dorm) * (sync_arr - syncm)).sum()
                                / ((dor_arr - dorm) ** 2).sum())

    lines = []
    w = lines.append
    w("=" * 78)
    w("GLASS EXPANSION -- STEP B4: BLOOM-WINDOW SENSITIVITY (n=20)")
    w("Synchrony gap (regulated - control, pp) and DOR-slope grid")
    w("=" * 78)

    w("\n--- Regulated-minus-control synchrony gap (pp) ---")
    w(f"{'ds\\de':>8} " + " ".join(f"{de:>+5d}" for de in SHIFTS))
    w("-" * 78)
    for i, ds in enumerate(SHIFTS):
        row = " ".join(f"{gap_grid[i,j]*100:>+5.1f}" for j in range(len(SHIFTS)))
        marker = "  <- literature" if ds == 0 else ""
        w(f"{ds:>+5d}    {row}{marker}")
    w(f"\n  Cells with negative gap: {(gap_grid < 0).sum()}/{gap_grid.size}")
    w(f"  Gap range: [{gap_grid.min()*100:+.2f}, {gap_grid.max()*100:+.2f}] pp")
    w(f"  Median gap: {np.median(gap_grid)*100:+.2f} pp")

    w("\n--- DOR-slope grid (per unit DOR) ---")
    w(f"{'ds\\de':>8} " + " ".join(f"{de:>+6d}" for de in SHIFTS))
    w("-" * 78)
    for i, ds in enumerate(SHIFTS):
        row = " ".join(f"{slope_grid[i,j]:>+6.3f}" for j in range(len(SHIFTS)))
        w(f"{ds:>+5d}    {row}")
    w(f"\n  Cells with negative slope: {(slope_grid < 0).sum()}/{slope_grid.size}")
    w(f"  Slope range: [{slope_grid.min():+.3f}, {slope_grid.max():+.3f}]")

    report = "\n".join(lines)
    print(report)
    (ROOT / "g_step10_window_sensitivity_expanded_report.txt").write_text(
        report, encoding="utf-8")


if __name__ == "__main__":
    main()
