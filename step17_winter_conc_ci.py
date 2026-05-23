"""Paper 3 -- step 17: bootstrap CI on the winter SiO2 concentration.

Addresses the sparse-winter-sampling critique: ~1 winter SiO2 sample
per river per year over 21 years. We bootstrap the winter mean SiO2
concentration per river (1000 iterations resampling winter samples
with replacement) and report the 95% CI as a percentage of the
point-estimate winter mean.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DROP_FLAGS = {"BD"}
RNG = np.random.default_rng(20260523)
N_BOOT = 1000


def main():
    wq = pd.read_csv(ROOT / "arcticgro_water_quality.csv")
    wq["river"] = wq["river"].str.replace("'", "", regex=False)
    wq["date"] = pd.to_datetime(wq["date"], errors="coerce")
    wq = wq.dropna(subset=["date", "value"])
    wq = wq[(wq["value"] > 0) & (~wq["flag"].astype(str).isin(DROP_FLAGS))]
    wq = wq[wq["parameter"] == "SiO2"]
    wq["month"] = wq["date"].dt.month
    winter = wq[wq["month"].isin([12, 1, 2, 3])]

    rows = []
    for river, g in winter.groupby("river"):
        vals = g["value"].values
        n = len(vals)
        mean = vals.mean()
        boot_means = np.array([RNG.choice(vals, n, replace=True).mean()
                               for _ in range(N_BOOT)])
        lo, hi = np.percentile(boot_means, [2.5, 97.5])
        rows.append(dict(river=river, n_winter=n, mean=mean,
                         ci_lo=lo, ci_hi=hi,
                         ci_width_rel=(hi - lo) / mean))

    res = pd.DataFrame(rows).sort_values("river")
    lines = []
    w = lines.append
    w("=" * 70)
    w("PAPER 3 -- STEP 17: WINTER SIO2 CONCENTRATION BOOTSTRAP CI")
    w("Resampling winter (DJFM) SiO2 samples with replacement, 1000 iter.")
    w("=" * 70)
    w(f"\n{'river':<11}{'n_winter':>9}{'mean':>10}{'CI low':>10}"
      f"{'CI high':>10}{'CI width %':>13}")
    w("-" * 70)
    for _, r in res.iterrows():
        w(f"{r['river']:<11}{int(r['n_winter']):>9}{r['mean']:>10.2f}"
          f"{r['ci_lo']:>10.2f}{r['ci_hi']:>10.2f}"
          f"{r['ci_width_rel']*100:>12.1f}%")
    w(f"\n  mean CI width (% of mean): {res['ci_width_rel'].mean()*100:.1f}%")
    w(f"  range: {res['ci_width_rel'].min()*100:.1f}% to "
      f"{res['ci_width_rel'].max()*100:.1f}%")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step17_winter_conc_ci_report.txt").write_text(
        report, encoding="utf-8")
    res.to_csv(ROOT / "step17_winter_conc_ci.csv", index=False)


if __name__ == "__main__":
    main()
