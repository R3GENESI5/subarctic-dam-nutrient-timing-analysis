"""Paper 3 -- step 9: bloom-window stoichiometry (Si:DIN).

Converts the timing-mismatch claim into a community-shift mechanism.

Diatoms require Si:DIN ~ 1 (Brzezinski 1985). When the ratio falls
below ~1, silica becomes the limiting nutrient and the community
shifts toward non-siliceous flagellates (e.g. Phaeocystis pouchetii
on Arctic shelves -- a well-documented Si-depletion outcome).

For each river:
  - Fit 6-term LOADEST-style C-Q rating for SiO2, NO3, NH4.
  - Compute daily molar load (mol Si/day, mol N/day).
  - Integrate over the shelf-specific bloom window (step 7).
  - Si:DIN_bloom = integrated Si flux / integrated (NO3+NH4) flux.

Compare regulated vs control. Also report annual Si:DIN as a baseline.

Units:
  SiO2 mg/L  ->  Si  mmol/L  = value / 60.08
  NO3/NH4 ug/L as N  ->  N  mmol/L  = value / (14 * 1000)
  Daily molar load = mmol/L * m3/s * 86.4 = mol/day
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}
MW_SIO2 = 60.08
MW_N = 14.0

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


def daily_load_molar(qr, s, factor):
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
    conc_mmol_per_L = np.exp(Xp @ beta) * smear * factor
    span["load_mol"] = conc_mmol_per_L * span["Q_m3s"].values * 86.4
    return span


def fit_river(river, qr, wq):
    factors = {"SiO2": 1.0 / MW_SIO2,
               "NO3":  1.0 / (MW_N * 1000.0),
               "NH4":  1.0 / (MW_N * 1000.0)}
    out = {}
    for param, factor in factors.items():
        s = wq[(wq["river"] == river) & (wq["parameter"] == param)][
            ["date", "value"]].merge(qr[["date", "lnQ", "doy", "dtime"]],
                                     on="date", how="inner")
        if len(s) < 25:
            return None
        out[param] = daily_load_molar(qr, s, factor)
    return out


def window_sum(span, b0, b1):
    return span.loc[(span["doy_int"] >= b0) & (span["doy_int"] <= b1),
                    "load_mol"].sum()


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

    rows = []
    for river, (shelf, b0, b1) in RIVER_SHELF.items():
        qr = q[q["river"] == river]
        loads = fit_river(river, qr, wq)
        if loads is None:
            continue
        si_ann = loads["SiO2"]["load_mol"].sum()
        din_ann = (loads["NO3"]["load_mol"].sum()
                   + loads["NH4"]["load_mol"].sum())
        si_bloom = window_sum(loads["SiO2"], b0, b1)
        din_bloom = (window_sum(loads["NO3"], b0, b1)
                     + window_sum(loads["NH4"], b0, b1))
        rows.append(dict(river=river, shelf=shelf,
                         status="regulated" if river in REGULATED else "control",
                         bloom_start=b0, bloom_end=b1,
                         si_din_annual=si_ann / din_ann,
                         si_din_bloom=si_bloom / din_bloom,
                         si_bloom_Gmol=si_bloom / 1e9,
                         din_bloom_Gmol=din_bloom / 1e9))

    res = pd.DataFrame(rows)
    reg = res[res["status"] == "regulated"]
    ctl = res[res["status"] == "control"]

    lines = []
    w = lines.append
    w("=" * 80)
    w("PAPER 3 -- STEP 9: BLOOM-WINDOW STOICHIOMETRY (Si:DIN)")
    w("Diatom requirement Si:DIN ~ 1 (Brzezinski 1985).")
    w("Below 1 -> silica-limiting -> community shifts to flagellates.")
    w("=" * 80)
    w(f"\n{'river':<11}{'shelf':<20}{'status':<11}"
      f"{'Si:DIN ann':>12}{'Si:DIN bloom':>14}{'delta':>9}")
    w("-" * 80)
    for _, r in res.sort_values(["status", "river"]).iterrows():
        delta = r["si_din_bloom"] - r["si_din_annual"]
        w(f"{r['river']:<11}{r['shelf']:<20}{r['status']:<11}"
          f"{r['si_din_annual']:>12.2f}{r['si_din_bloom']:>14.2f}"
          f"{delta:>+9.2f}")
    w("")
    w(f"  regulated mean Si:DIN_bloom : {reg['si_din_bloom'].mean():.2f}")
    w(f"  control   mean Si:DIN_bloom : {ctl['si_din_bloom'].mean():.2f}")
    w(f"  stoichiometric gap (regulated - control): "
      f"{reg['si_din_bloom'].mean() - ctl['si_din_bloom'].mean():+.2f}")
    w("")
    w(f"  regulated mean Si:DIN_annual: {reg['si_din_annual'].mean():.2f}")
    w(f"  control   mean Si:DIN_annual: {ctl['si_din_annual'].mean():.2f}")
    w(f"  annual gap (regulated - control): "
      f"{reg['si_din_annual'].mean() - ctl['si_din_annual'].mean():+.2f}")
    w("")
    w("  Reading: if Si:DIN_bloom < Si:DIN_annual in regulated rivers more")
    w("  than in controls, regulation DIFFERENTIALLY depletes silica in the")
    w("  bloom-accessible window -- the ratio mismatch, not just timing.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step9_stoichiometry_report.txt").write_text(report, encoding="utf-8")
    res.to_csv(ROOT / "step9_stoichiometry.csv", index=False)


if __name__ == "__main__":
    main()
