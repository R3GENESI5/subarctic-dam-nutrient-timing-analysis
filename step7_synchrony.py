"""Paper 3 -- step 7: shelf-specific SiO2-bloom synchrony index.

For each river-shelf pair, compute:
    SYNC = fraction of annual SiO2 load delivered during the shelf
           open-water diatom bloom window.

Compares regulated vs control rivers. Sharper novelty claim than the
existing pre-May metric (step 6): it asks not "how much arrives early"
but "how much arrives when diatoms can actually use it."

Bloom window per shelf -- climatological, from Arctic bloom phenology
literature (Ardyna et al. 2014/2017; Tremblay et al.; Hill et al. for
Bering/Chukchi). Edit BLOOM_WINDOW below to re-run with different
assumptions; the synchrony metric is deliberately sensitive to this
choice and the sensitivity is itself a robustness check.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}

# (shelf, bloom_start_doy, bloom_end_doy)
RIVER_SHELF = {
    "Yukon":     ("Bering/Chukchi",    130, 200),
    "Mackenzie": ("Beaufort Sea",      170, 230),
    "Ob":        ("Kara Sea",          175, 230),
    "Yenisey":   ("Kara Sea",          175, 230),
    "Lena":      ("Laptev Sea",        165, 225),
    "Kolyma":    ("East Siberian Sea", 185, 240),
}
REGULATED = {"Ob", "Yenisey", "Mackenzie"}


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

    rows = []
    for river, (shelf, b0, b1) in RIVER_SHELF.items():
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            continue
        span = daily_silica_load(qr, s)
        total = span["load"].sum()
        in_bloom = (span["doy_int"] >= b0) & (span["doy_int"] <= b1)
        sync = span.loc[in_bloom, "load"].sum() / total
        pre_bloom = span.loc[span["doy_int"] < b0, "load"].sum() / total
        post_bloom = span.loc[span["doy_int"] > b1, "load"].sum() / total
        rows.append(dict(river=river, shelf=shelf, bloom_start=b0, bloom_end=b1,
                         status="regulated" if river in REGULATED else "control",
                         sync=sync, pre_bloom=pre_bloom, post_bloom=post_bloom))

    res = pd.DataFrame(rows)
    reg = res[res["status"] == "regulated"]
    ctl = res[res["status"] == "control"]

    lines = []
    w = lines.append
    w("=" * 80)
    w("PAPER 3 -- STEP 7: SHELF-SPECIFIC SiO2-BLOOM SYNCHRONY INDEX")
    w("SYNC = fraction of annual SiO2 delivered during shelf open-water")
    w("       diatom bloom window (start_doy .. end_doy)")
    w("=" * 80)
    w(f"\n{'river':<11}{'shelf':<20}{'window':<14}{'status':<11}"
      f"{'pre':>8}{'SYNC':>8}{'post':>8}")
    w("-" * 80)
    for _, r in res.sort_values(["status", "river"]).iterrows():
        win = f"{int(r['bloom_start'])}-{int(r['bloom_end'])}"
        w(f"{r['river']:<11}{r['shelf']:<20}{win:<14}{r['status']:<11}"
          f"{r['pre_bloom'] * 100:>7.1f}%{r['sync'] * 100:>7.1f}%"
          f"{r['post_bloom'] * 100:>7.1f}%")
    w("")
    w(f"  regulated mean in-bloom SYNC : {reg['sync'].mean() * 100:.1f}%")
    w(f"  control   mean in-bloom SYNC : {ctl['sync'].mean() * 100:.1f}%")
    w(f"  synchrony gap (regulated - control): "
      f"{(reg['sync'].mean() - ctl['sync'].mean()) * 100:+.1f} pp")
    w("")
    w("  Interpretation: a negative gap means regulated rivers deliver a")
    w("  SMALLER share of annual silica during the bloom-accessible window")
    w("  -- a measurable supply-demand timing mismatch.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step7_synchrony_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step7_synchrony.csv", index=False)


if __name__ == "__main__":
    main()
