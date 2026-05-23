"""Paper 3 -- step 12: joint robustness of DOR dose-response x bloom window.

Combines step 10 (bloom-window sensitivity) with step 11 (DOR regression).

For each of the 49 (ds, de) bloom-window perturbations from step 10,
recompute the DOR dose-response on in-bloom SiO2 fraction across the
6 rivers. Report the distribution of slope, R^2, and Spearman rho.

Robust result: slope stays negative and rank-correlation stays strong
across the entire +/-15-day window sweep.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

DOR = {
    "Yenisey": 391.7 / 623.1, "Mackenzie": 74.0 / 289.2,
    "Ob": 58.8 / 406.8, "Kolyma": 15.1 / 106.3,
    "Lena": 35.9 / 547.5, "Yukon": 0.5 / 213.9,
}


def spearman_rho(x, y):
    rx = pd.Series(x).rank().values
    ry = pd.Series(y).rank().values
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
    se = np.sqrt(ss_res / (len(x) - 2) / sxx)
    return slope, r2, se


def main():
    sw = pd.read_csv(ROOT / "step10_window_sensitivity.csv")
    sw["dor"] = sw["river"].map(DOR)

    rows = []
    for (ds, de), g in sw.groupby(["ds", "de"]):
        if len(g) < 6:
            continue
        slope, r2, se = ols(g["dor"], g["sync"])
        rho = spearman_rho(g["dor"], g["sync"])
        rows.append(dict(ds=ds, de=de, slope=slope, r2=r2, se=se, rho=rho))
    res = pd.DataFrame(rows)

    slope_grid = res.pivot(index="ds", columns="de", values="slope")
    r2_grid = res.pivot(index="ds", columns="de", values="r2")
    rho_grid = res.pivot(index="ds", columns="de", values="rho")

    lines = []
    w = lines.append
    w("=" * 78)
    w("PAPER 3 -- STEP 12: DOR DOSE-RESPONSE x BLOOM-WINDOW JOINT SENSITIVITY")
    w("For each (ds, de) bloom-window perturbation, regress in-bloom SiO2")
    w("fraction on basin-cumulative DOR across 6 rivers. Report slope, R^2,")
    w("and Spearman rho on the 7x7 window-shift grid.")
    w("=" * 78)

    shifts = sorted(res["ds"].unique())
    fmt_hdr = " ".join(f"{de:>+6d}" for de in shifts)

    for name, grid, scale in [
        ("OLS slope (per unit DOR)", slope_grid, 1.0),
        ("R^2",                       r2_grid,    1.0),
        ("Spearman rho (rank)",       rho_grid,   1.0),
    ]:
        w(f"\n--- {name} ---")
        w(f"{'ds\\de':>8} {fmt_hdr}")
        w("-" * 70)
        for ds in shifts:
            row = " ".join(f"{grid.loc[ds, de] * scale:>+6.3f}" for de in shifts)
            w(f"{ds:>+5d}    {row}")

    w("\n--- summary across 49 perturbations ---")
    w(f"  slope    min/median/max : {res['slope'].min():+.3f} / "
      f"{res['slope'].median():+.3f} / {res['slope'].max():+.3f}")
    w(f"  R^2      min/median/max : {res['r2'].min():.3f} / "
      f"{res['r2'].median():.3f} / {res['r2'].max():.3f}")
    w(f"  rho      min/median/max : {res['rho'].min():+.3f} / "
      f"{res['rho'].median():+.3f} / {res['rho'].max():+.3f}")
    w(f"  cells with negative slope : "
      f"{(res['slope'] < 0).sum()}/{len(res)}")
    w(f"  cells with rho <= -0.7    : "
      f"{(res['rho'] <= -0.7).sum()}/{len(res)}")
    w(f"  cells with R^2 >= 0.5     : "
      f"{(res['r2'] >= 0.5).sum()}/{len(res)}")

    if (res["slope"] < 0).all() and (res["rho"] <= -0.7).all():
        w("\n  Verdict: DOR dose-response is robust to bloom-window choice.")
        w("  Slope stays negative and rank correlation stays strong (rho<=-0.7)")
        w("  across every +/-15-day perturbation. The combined finding ")
        w("  -- in-bloom silica fraction declines monotonically with DOR --")
        w("  does not depend on either the DOR sum or the window definition.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step12_dor_x_window_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step12_dor_x_window.csv", index=False)


if __name__ == "__main__":
    main()
