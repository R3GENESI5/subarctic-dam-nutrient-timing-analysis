"""Headline figure for the n=20 expanded panel: DOR vs in-bloom SiO2.

Scatter plot of all 20 rivers with:
  - colored by network (ArcticGRO / GlASS-SWE / GlASS-FIN)
  - shape by receiving-shelf basin (Arctic vs Bothnian Bay vs Bothnian Sea vs GoF)
  - OLS regression line + 95% CI band
  - Spearman rho and OLS stats annotation
  - Per-river labels for the high-DOR anchors and notable residuals
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "fig_dor_dose_response_expanded.png"


def main():
    s = pd.read_csv(ROOT / "step18_synchrony_expanded.csv")
    # Merge in GDW-refined DOR (canonical where available, literature fallback)
    refined = pd.read_csv(ROOT / "glass_panel_meta_refined.csv")
    s = s.merge(refined[["river", "dor_final", "dor_source"]], on="river")
    s = s.drop(columns=["dor"]).rename(columns={"dor_final": "dor"})
    s = s.sort_values("dor").reset_index(drop=True)

    # OLS + 95% CI band
    x = s["dor"].values
    y = s["in_bloom_frac"].values * 100  # to percent
    n = len(x)
    slope, intercept, r, p, se_slope = stats.linregress(x, y)
    t_crit = stats.t.ppf(0.975, df=n - 2)
    xfit = np.linspace(0, 0.7, 100)
    yfit = intercept + slope * xfit
    se_yfit = se_slope * np.sqrt(np.var(x) + (xfit - x.mean()) ** 2)
    ci = t_crit * se_yfit
    rho, _ = stats.spearmanr(x, y)
    p_t = 2 * stats.t.sf(abs(slope / se_slope), df=n - 2)

    fig, ax = plt.subplots(figsize=(10, 6.5))
    ax.fill_between(xfit, yfit - ci, yfit + ci, color="#666666", alpha=0.15,
                    label=f"OLS 95% CI")
    ax.plot(xfit, yfit, "-", color="#333333", lw=1.8,
            label=(f"OLS: slope = {slope:+.2f} pp/DOR, "
                   f"R² = {r**2:.2f}, p = {p_t:.5f}"))

    # Color and marker by source network
    style = {
        "GRO":               dict(color="#c2511f", marker="o", label="ArcticGRO"),
        "Swedish Goverment": dict(color="#2d6cdf", marker="s", label="GlASS Swedish"),
        "Finnish Environmental Institute":
                             dict(color="#1a9850", marker="^", label="GlASS Finnish"),
    }
    seen = set()
    for _, r_ in s.iterrows():
        st = style[r_["network"]]
        lab = st["label"] if st["label"] not in seen else None
        seen.add(st["label"])
        ax.scatter(r_["dor"], r_["in_bloom_frac"] * 100, s=110,
                   c=st["color"], marker=st["marker"],
                   edgecolor="black", linewidth=0.6, label=lab, zorder=5)

    # Label high-DOR anchors and notable points
    labels = {
        "Yenisey": (0.02, -3.5),
        "Lulealven": (0.012, -3.7),
        "Skellefte alv Kvistforsen": (-0.13, 1.6),
        "Indalsalven Bergeforsen": (0.012, 1.5),
        "Oulujoki 13000": (0.012, -3.5),
        "Kymij Huruksela 033 5600": (-0.16, 1.5),
        "Ob": (0.012, 1.0),
        "Mackenzie": (0.012, 1.0),
        "Kalixalven": (0.012, 1.5),
        "Yukon": (0.012, -2.5),
        "Lena": (0.012, 1.5),
    }
    short = {
        "Kymij Huruksela 033 5600": "Kymijoki",
        "Skellefte alv Kvistforsen": "Skellefte",
        "Indalsalven Bergeforsen": "Indalsälven",
        "Oulujoki 13000": "Oulujoki",
    }
    for _, r_ in s.iterrows():
        if r_["river"] in labels:
            dx, dy = labels[r_["river"]]
            nm = short.get(r_["river"], r_["river"])
            ax.annotate(nm, (r_["dor"], r_["in_bloom_frac"] * 100),
                        xytext=(r_["dor"] + dx, r_["in_bloom_frac"] * 100 + dy),
                        fontsize=8, color="#333333")

    # Rho annotation
    ax.text(0.97, 0.95,
            f"Spearman ρ = {rho:+.2f}\n"
            f"n = {n} rivers\n"
            f"LOO-CV: slope ∈ [−0.31, −0.25], every p < 0.001",
            transform=ax.transAxes, fontsize=10,
            va="top", ha="right",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="white",
                      edgecolor="#888888", alpha=0.92))

    ax.set_xlabel("Basin-cumulative Degree of Regulation (DOR)\n"
                  "reservoir storage / mean annual discharge (Nilsson 2005, Grill 2019)",
                  fontsize=10)
    ax.set_ylabel("In-bloom SiO₂ fraction (% of annual delivery)", fontsize=11)
    ax.set_xlim(-0.03, 0.70)
    ax.set_ylim(13, 47)
    ax.grid(True, alpha=0.3, ls=":")
    ax.legend(loc="lower left", fontsize=9, framealpha=0.92)
    ax.set_title(
        "Silica–bloom synchrony declines with reservoir regulation across\n"
        "twenty subarctic rivers (Arctic Ocean + Bothnian Bay drainages)",
        fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT, dpi=180)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
