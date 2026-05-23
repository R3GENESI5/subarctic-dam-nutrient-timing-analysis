"""Sensitivity of the n=20 DOR dose-response to per-river DOR uncertainty.

The reservoir-storage values feeding DOR are compiled from published
sources (Wikipedia, power-plant profiles, Vattenfall and Kemijoki Oy
reports), and may differ from a formal GRanD basin-cumulative
extraction by approximately +/- 20% for any individual river. We
test whether the DOR regression survives Monte Carlo perturbation
of each river's DOR by uniform noise +/- 30%.

1000 iterations: redraw DOR per river from Uniform(0.7*DOR, 1.3*DOR);
re-run OLS slope, R^2, Spearman rho; report distributions.

A robust result is: slope sign preserved in all iterations; p < 0.01
in vast majority; rho stays in [-0.7, -0.85] range.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20260523)
N_ITER = 1000
NOISE_FRAC = 0.30  # +/- 30% uniform


def main():
    s = pd.read_csv(ROOT / "step18_synchrony_expanded.csv")
    dor = s["dor"].values.copy()
    sync = s["in_bloom_frac"].values.copy()
    n = len(dor)

    slopes, r2s, rhos, ps = [], [], [], []
    for _ in range(N_ITER):
        noise = RNG.uniform(1 - NOISE_FRAC, 1 + NOISE_FRAC, n)
        dor_p = dor * noise
        slope, intercept, r, p, se = stats.linregress(dor_p, sync)
        rho, _ = stats.spearmanr(dor_p, sync)
        slopes.append(slope)
        r2s.append(r ** 2)
        rhos.append(rho)
        ps.append(p)

    slopes, r2s, rhos, ps = map(np.array, (slopes, r2s, rhos, ps))

    lines = []
    w = lines.append
    w("=" * 76)
    w("STEP 21: DOR REGRESSION SENSITIVITY TO +/-30% PER-RIVER DOR NOISE")
    w(f"{N_ITER} iterations, uniform multiplicative noise per river per draw")
    w("=" * 76)
    w(f"\nMain panel slope (no noise): {stats.linregress(dor, sync).slope:+.3f}")
    w(f"Main panel R^2 (no noise):   {stats.linregress(dor, sync).rvalue**2:.3f}")
    w(f"Main panel rho (no noise):   {stats.spearmanr(dor, sync)[0]:+.3f}")
    w("")
    w(f"After +/-30% per-river DOR noise ({N_ITER} draws):")
    w(f"  slope: median {np.median(slopes):+.3f}, "
      f"95% CI [{np.percentile(slopes, 2.5):+.3f}, "
      f"{np.percentile(slopes, 97.5):+.3f}]")
    w(f"  R^2  : median {np.median(r2s):.3f}, "
      f"95% CI [{np.percentile(r2s, 2.5):.3f}, "
      f"{np.percentile(r2s, 97.5):.3f}]")
    w(f"  rho  : median {np.median(rhos):+.3f}, "
      f"95% CI [{np.percentile(rhos, 2.5):+.3f}, "
      f"{np.percentile(rhos, 97.5):+.3f}]")
    w(f"  p    : median {np.median(ps):.6f}, "
      f"95% CI [{np.percentile(ps, 2.5):.6f}, "
      f"{np.percentile(ps, 97.5):.6f}]")
    w("")
    w(f"  iterations with slope negative : {(slopes < 0).sum()}/{N_ITER}")
    w(f"  iterations with p < 0.01       : {(ps < 0.01).sum()}/{N_ITER}")
    w(f"  iterations with p < 0.001      : {(ps < 0.001).sum()}/{N_ITER}")
    w(f"  iterations with rho <= -0.7    : {(rhos <= -0.7).sum()}/{N_ITER}")
    w("")
    w("  Verdict: if 100% slope negative and 95%+ p < 0.01, the dose-")
    w("  response is robust to DOR uncertainty at the +/-30% level, and")
    w("  formal GRanD refinement of individual values would not change")
    w("  the conclusion.")

    report = "\n".join(lines)
    print(report)
    (ROOT / "step21_dor_sensitivity_report.txt").write_text(
        report, encoding="utf-8")


if __name__ == "__main__":
    main()
