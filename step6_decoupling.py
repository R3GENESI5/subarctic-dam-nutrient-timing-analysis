"""Paper 3 v2 -- step 6: silica delivery vs the Arctic diatom bloom window.

Builds the decoupling metric for claim (b): how much of each river's
dissolved silica is delivered before the spring diatom bloom can use it.

Silica delivery: daily SiO2 load from the step4 LOADEST-style C-Q rating
(6-term quadratic; step5 showed SiO2 is method-robust across estimators).

Bloom window per receiving shelf (layers 2+3, climatological first-pass
from the sea-ice and bloom-phenology literature):
  under-ice diatom bloom can begin  ~1 May  (basin-wide)
  open-water bloom at break-up      shelf-specific day-of-year below

Decoupling metric, reported under two thresholds:
  A  pre-May    fraction of annual SiO2 delivered Dec-Apr (ice-covered)
  B  pre-break  fraction delivered before the shelf break-up date
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SEASONS = {"winter": [12, 1, 2, 3], "spring": [4, 5, 6],
           "summer": [7, 8, 9], "fall": [10, 11]}
SEASON_LOOKUP = {m: s for s, ms in SEASONS.items() for m in ms}
DROP_FLAGS = {"BD"}

# Receiving shelf and climatological break-up day-of-year (layer 2).
RIVER_SHELF = {
    "Ob":        ("Kara Sea",          177),
    "Yenisey":   ("Kara Sea",          177),
    "Lena":      ("Laptev Sea",        166),
    "Kolyma":    ("East Siberian Sea", 182),
    "Mackenzie": ("Beaufort Sea",      176),
    "Yukon":     ("Bering/Chukchi",    170),
}
# Regulation status -- the scientific classification (editable knob).
# Ob: Novosibirsk. Yenisey: Krasnoyarsk + Sayano-Shushenskoye.
# Mackenzie: W.A.C. Bennett (Peace R.). Others: unregulated / minimal.
REGULATED = {"Ob", "Yenisey", "Mackenzie"}
PRE_BLOOM_MONTHS = [12, 1, 2, 3, 4]      # ice-covered, dark, pre-bloom
BLOOM_MONTHS = [5, 6, 7]                  # under-ice -> marginal-ice-zone bloom


def design_matrix(lnQ, doy, dtime, lnQ_mean, dtime_mean):
    z = lnQ - lnQ_mean
    t = dtime - dtime_mean
    return np.column_stack([np.ones_like(z), z, z ** 2,
                            np.sin(2 * np.pi * doy), np.cos(2 * np.pi * doy), t])


def daily_silica_load(qr, s):
    """Fit the SiO2 C-Q rating on s, predict daily load over the sampled span."""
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
    q["month"] = q["date"].dt.month

    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"] == "SiO2"]

    rows, monthly = [], {}
    for river, (shelf, breakup) in RIVER_SHELF.items():
        qr = q[q["river"] == river]
        s = wq[wq["river"] == river][["date", "value"]].merge(
            qr[["date", "lnQ", "doy", "dtime"]], on="date", how="inner")
        if len(s) < 25:
            continue
        span = daily_silica_load(qr, s)
        total = span["load"].sum()
        m = span["month"]
        djfm = span.loc[m.isin([12, 1, 2, 3]), "load"].sum() / total
        pre_may = span.loc[m.isin(PRE_BLOOM_MONTHS), "load"].sum() / total
        pre_break = span.loc[m.isin(PRE_BLOOM_MONTHS)
                             | (m.isin([5, 6]) & (span["doy_int"] < breakup)),
                             "load"].sum() / total
        rows.append(dict(river=river, shelf=shelf, breakup_doy=breakup,
                         status="regulated" if river in REGULATED else "control",
                         djfm=djfm, pre_may=pre_may, pre_break=pre_break))
        monthly[river] = span.groupby("month")["load"].sum() / total

    res = pd.DataFrame(rows)

    lines = []
    w = lines.append
    w("=" * 78)
    w("PAPER 3 -- STEP 6: SILICA DELIVERY vs DIATOM BLOOM WINDOW")
    w("Decoupling metric -- fraction of annual SiO2 delivered pre-bloom")
    w("=" * 78)
    w(f"\n{'river':<11}{'shelf':<20}{'status':<11}"
      f"{'DJFM':>8}{'pre-May':>9}{'pre-break':>11}")
    w("-" * 78)
    for _, r in res.sort_values(["status", "river"]).iterrows():
        w(f"{r['river']:<11}{r['shelf']:<20}{r['status']:<11}"
          f"{r['djfm'] * 100:>7.1f}%{r['pre_may'] * 100:>8.1f}%"
          f"{r['pre_break'] * 100:>10.1f}%")
    reg = res[res["status"] == "regulated"]
    ctl = res[res["status"] == "control"]
    w("")
    w(f"  regulated mean pre-May delivery : {reg['pre_may'].mean() * 100:.1f}%")
    w(f"  control   mean pre-May delivery : {ctl['pre_may'].mean() * 100:.1f}%")
    w(f"  decoupling gap (regulated - control): "
      f"{(reg['pre_may'].mean() - ctl['pre_may'].mean()) * 100:+.1f} pp")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step6_decoupling_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step6_decoupling.csv", index=False)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        order = (list(reg.sort_values("river")["river"])
                 + list(ctl.sort_values("river")["river"]))
        fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharey=True)
        for ax, river in zip(axes.flat, order):
            mf = monthly[river].reindex(range(1, 13), fill_value=0.0)
            colors = ["#4a7fb5" if mo in PRE_BLOOM_MONTHS
                      else "#3f9b54" if mo in BLOOM_MONTHS
                      else "#cfcfcf" for mo in range(1, 13)]
            ax.bar(range(1, 13), mf.values * 100, color=colors)
            r = res[res["river"] == river].iloc[0]
            ax.set_title(f"{river}  ({r['status']}) -> {r['shelf']}\n"
                         f"pre-May {r['pre_may'] * 100:.0f}%  |  "
                         f"pre-break {r['pre_break'] * 100:.0f}%", fontsize=9)
            ax.set_xticks(range(1, 13))
            ax.set_xticklabels(list("JFMAMJJASOND"), fontsize=8)
            ax.set_xlabel("month", fontsize=8)
        axes.flat[0].set_ylabel("SiO2 load delivered (% of annual)")
        axes.flat[3].set_ylabel("SiO2 load delivered (% of annual)")
        fig.suptitle("Silica delivery vs the Arctic diatom bloom window  "
                     "(blue = ice-covered pre-bloom, green = May-Jul bloom)",
                     fontsize=11)
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        fig.savefig(ROOT / "step6_decoupling.png", dpi=150)
        print("\nOutputs: step6_decoupling_report.txt, step6_decoupling.csv, "
              "step6_decoupling.png")
    except ImportError:
        print("\nmatplotlib not available -- numeric outputs written, plot skipped")


if __name__ == "__main__":
    main()
