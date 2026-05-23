"""Paper 3 -- step 8: placebo difference-in-differences attribution test.

The step-6/7 timing shift could be background climate change (Arctic
hydrological intensification, earlier snowmelt) rather than regulation.
This step tests that:

    DiD = [winter Q-fraction post-dam - pre-dam, REGULATED river]
        - [winter Q-fraction post-dam - pre-dam, CONTROL  river]

If DiD > 0, the regulated river shifted MORE flow into winter than the
control over the same calendar period -- the shift is not just climate.

We DiD on winter discharge fraction (DJFM Q / annual Q), not SiO2,
because:
  (i)   SiO2 record starts 2003, post-dating every dam by decades
  (ii)  discharge is the upstream mechanism; the SiO2 timing shift in
        step 6/7 is a downstream consequence via the C-Q rating
  (iii) discharge isolates the HYDROLOGICAL perturbation cleanly

Pairs:
  Ob (Novosibirsk 1957)       vs Lena
  Yenisey (Krasnoyarsk 1967)  vs Lena
  Mackenzie (Bennett 1968) -- DROPPED from main test (record starts 1972,
                              ~4 yr pre-dam baseline only); reported as
                              descriptive only.

Block-bootstrap CI: resample water-years (Oct-Sep) within each
(river x period) block, 5000 iterations.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20260523)
N_BOOT = 5000

# (regulated_river, control_river, breakpoint_year, label)
PAIRS = [
    ("Ob",      "Lena", 1957, "Novosibirsk 1957"),
    ("Yenisey", "Lena", 1967, "Krasnoyarsk 1967"),
]


def water_year(date):
    """Oct-Sep water year. Oct 1980 -> WY 1981."""
    return date.dt.year + (date.dt.month >= 10).astype(int)


def winter_fraction_by_wy(qr):
    """For each water-year, compute DJFM Q / annual Q (water-year totals)."""
    qr = qr.copy()
    qr["wy"] = water_year(qr["date"])
    qr["is_djfm"] = qr["date"].dt.month.isin([12, 1, 2, 3])
    g = qr.groupby("wy")
    annual = g["Q_m3s"].sum()
    djfm = qr[qr["is_djfm"]].groupby("wy")["Q_m3s"].sum()
    out = pd.DataFrame({"annual": annual, "djfm": djfm}).dropna()
    out = out[out["annual"] > 0]
    # require at least 350 daily obs for a valid wy
    counts = g["Q_m3s"].count()
    out = out[counts.reindex(out.index) >= 350]
    out["frac"] = out["djfm"] / out["annual"]
    return out["frac"]


def block_means(series, n_iter):
    """Bootstrap mean of a series by resampling its index with replacement."""
    arr = series.values
    n = len(arr)
    idx = RNG.integers(0, n, size=(n_iter, n))
    return arr[idx].mean(axis=1)


def did_with_ci(reg_pre, reg_post, ctl_pre, ctl_post, n_iter=N_BOOT):
    boot_reg = block_means(reg_post, n_iter) - block_means(reg_pre, n_iter)
    boot_ctl = block_means(ctl_post, n_iter) - block_means(ctl_pre, n_iter)
    boot_did = boot_reg - boot_ctl
    point = ((reg_post.mean() - reg_pre.mean())
             - (ctl_post.mean() - ctl_pre.mean()))
    lo, hi = np.percentile(boot_did, [2.5, 97.5])
    p_one_sided = (boot_did <= 0).mean()  # H1: DiD > 0
    return point, lo, hi, p_one_sided


def main():
    q = pd.read_csv(ROOT / "arcticgro_discharge_6rivers.csv", parse_dates=["date"])
    q["river"] = q["river"].str.replace("'", "", regex=False)
    q = q[q["Q_m3s"] > 0]

    by_river_frac = {}
    for r in q["river"].unique():
        by_river_frac[r] = winter_fraction_by_wy(q[q["river"] == r])

    lines = []
    w = lines.append
    w("=" * 78)
    w("PAPER 3 -- STEP 8: PLACEBO DIFFERENCE-IN-DIFFERENCES")
    w("Test: did regulated rivers shift more flow into DJFM than the")
    w("      unregulated control over the same calendar period?")
    w("Metric: winter discharge fraction = DJFM Q / annual Q (water-year)")
    w(f"Bootstrap: {N_BOOT} iterations, 95% CI, 1-sided p (H1: DiD > 0)")
    w("=" * 78)

    rows = []
    for reg, ctl, year, label in PAIRS:
        w(f"\n--- {reg} (regulated) vs {ctl} (control)   break: {label} ---")
        rf, cf = by_river_frac[reg], by_river_frac[ctl]
        reg_pre = rf[rf.index < year]
        reg_post = rf[rf.index >= year]
        ctl_pre = cf[cf.index < year]
        ctl_post = cf[cf.index >= year]
        w(f"  {reg:<10} pre  n={len(reg_pre):3d} ({reg_pre.index.min()}-"
          f"{reg_pre.index.max()})  mean DJFM frac = {reg_pre.mean() * 100:5.2f}%")
        w(f"  {reg:<10} post n={len(reg_post):3d} ({reg_post.index.min()}-"
          f"{reg_post.index.max()})  mean DJFM frac = {reg_post.mean() * 100:5.2f}%")
        w(f"  {ctl:<10} pre  n={len(ctl_pre):3d} ({ctl_pre.index.min()}-"
          f"{ctl_pre.index.max()})  mean DJFM frac = {ctl_pre.mean() * 100:5.2f}%")
        w(f"  {ctl:<10} post n={len(ctl_post):3d} ({ctl_post.index.min()}-"
          f"{ctl_post.index.max()})  mean DJFM frac = {ctl_post.mean() * 100:5.2f}%")
        d_reg = (reg_post.mean() - reg_pre.mean()) * 100
        d_ctl = (ctl_post.mean() - ctl_pre.mean()) * 100
        point, lo, hi, p = did_with_ci(reg_pre, reg_post, ctl_pre, ctl_post)
        w(f"\n  Delta {reg} (post-pre)  : {d_reg:+5.2f} pp")
        w(f"  Delta {ctl} (post-pre)  : {d_ctl:+5.2f} pp  (placebo)")
        w(f"  DiD = ({reg} delta) - ({ctl} delta) : {point * 100:+5.2f} pp")
        w(f"  95% CI: [{lo * 100:+5.2f}, {hi * 100:+5.2f}] pp")
        w(f"  one-sided p (DiD <= 0): {p:.4f}")
        rows.append(dict(regulated=reg, control=ctl, breakpoint_year=year,
                         label=label, delta_reg_pp=d_reg, delta_ctl_pp=d_ctl,
                         did_pp=point * 100, ci_lo_pp=lo * 100,
                         ci_hi_pp=hi * 100, p_one_sided=p,
                         n_reg_pre=len(reg_pre), n_reg_post=len(reg_post),
                         n_ctl_pre=len(ctl_pre), n_ctl_post=len(ctl_post)))

    # Descriptive Mackenzie context (no DiD)
    w("\n--- Mackenzie descriptive (Bennett 1968; record starts 1972) ---")
    mf = by_river_frac["Mackenzie"]
    w(f"  Mackenzie post-dam DJFM frac (1972-): {mf.mean() * 100:.2f}%  "
      f"(n={len(mf)})")
    yf = by_river_frac["Yukon"]
    yf_match = yf[(yf.index >= mf.index.min()) & (yf.index <= mf.index.max())]
    w(f"  Yukon  same period   DJFM frac      : {yf_match.mean() * 100:.2f}%  "
      f"(n={len(yf_match)})")
    w(f"  level gap (Mackenzie - Yukon): "
      f"{(mf.mean() - yf_match.mean()) * 100:+.2f} pp  "
      f"(descriptive only -- no pre-dam baseline)")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step8_did_report.txt").write_text(report, encoding="utf-8")
    pd.DataFrame(rows).to_csv(ROOT / "step8_did.csv", index=False)


if __name__ == "__main__":
    main()
