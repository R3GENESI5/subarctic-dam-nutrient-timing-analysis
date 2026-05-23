"""Paper 3 -- headline figure: Yenisey storage-filling tracks winter Q shift.

Twin-axis plot, 1937-2024:
  Left axis  : climate-corrected differential winter Q fraction
               (Yenisey - Lena), in percentage points, 5-yr rolling mean
  Right axis : Yenisey basin cumulative reservoir storage (km^3)
  Annotations: major reservoir commissioning years.

The two curves rise in step. Pearson r = +0.823 (n=73 years).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "fig_yenisey_storage_tracking.png"

# (year, storage_km3, label, label_x_offset, label_y_offset)
COMMISSIONING = [
    (1959, 2.1,   "Irkutsk",            0.4,  8),
    (1967, 168.2, "Bratsk",            -2.2,  8),   # nudged left
    (1967, 73.3,  "Krasnoyarsk",        0.6,  8),   # stays at 1967
    (1977, 58.9,  "Ust-Ilimsk",         0.4,  8),
    (1985, 31.0,  "Sayano-\nShushenskoye", 0.4, 8),
    (2014, 58.2,  "Boguchany",          0.4,  8),
]


def cumulative_storage(year):
    return sum(s for y, s, *_ in COMMISSIONING if y <= year)


def main():
    df = pd.read_csv(ROOT / "step15_storage_filling.csv")
    y = df[(df["regulated"] == "Yenisey") & (df["control"] == "Lena")
           ].sort_values("year").reset_index(drop=True)

    # 5-year centered rolling mean on the differential to suppress
    # year-to-year climate noise while preserving the multi-decadal trend
    y["diff_smooth"] = y["diff_pp"].rolling(5, center=True,
                                            min_periods=3).mean()

    fig, ax1 = plt.subplots(figsize=(10, 5.2))
    ax2 = ax1.twinx()

    # raw and smoothed differential on left axis
    ax1.plot(y["year"], y["diff_pp"], color="#888888", lw=0.7, alpha=0.6,
             label="annual (Yenisey - Lena)")
    ax1.plot(y["year"], y["diff_smooth"], color="#c2511f", lw=2.4,
             label="5-yr running mean")
    ax1.set_ylabel("Climate-corrected differential winter Q fraction\n"
                   "(Yenisey - Lena), percentage points",
                   color="#c2511f", fontsize=11)
    ax1.tick_params(axis="y", labelcolor="#c2511f")
    ax1.set_xlabel("water year", fontsize=11)
    ax1.set_xlim(1936, 2026)
    ax1.axhline(0, color="black", lw=0.4, alpha=0.3)
    ax1.grid(True, alpha=0.25, ls=":")

    # cumulative storage curve on right axis (step function)
    years = np.arange(1936, 2026)
    storage = np.array([cumulative_storage(yr) for yr in years])
    ax2.fill_between(years, 0, storage, color="#2d6cdf", alpha=0.18, step="post")
    ax2.plot(years, storage, color="#2d6cdf", lw=2.0, drawstyle="steps-post",
             label="Yenisey basin cumulative storage")
    ax2.set_ylabel("Cumulative basin reservoir storage (km³)",
                   color="#2d6cdf", fontsize=11)
    ax2.tick_params(axis="y", labelcolor="#2d6cdf")
    ax2.set_ylim(0, 420)

    # commissioning annotations -- vertical line at commissioning year,
    # label position offset to avoid overlap when two reservoirs commission
    # the same year (Bratsk + Krasnoyarsk in 1967)
    for yr, _, name, dx, dy in COMMISSIONING:
        ax2.axvline(yr, color="#2d6cdf", lw=0.5, ls="--", alpha=0.5)
        ax2.text(yr + dx, cumulative_storage(yr) + dy, name,
                 rotation=90, fontsize=7.5, color="#2d6cdf",
                 ha="left", va="bottom")

    # correlation annotation
    ax1.text(0.02, 0.97,
             "Pearson r = +0.823  (climate-corrected, n=73 yr)\n"
             "Pearson r = +0.897  (raw Yenisey winter Q vs storage)",
             transform=ax1.transAxes, fontsize=9.5,
             va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                       edgecolor="#888888", alpha=0.92))

    # legends
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=9, framealpha=0.9)

    plt.title("Yenisey winter discharge fraction tracks basin reservoir filling\n"
              "Climate-corrected against the unregulated Lena placebo, 1937-2024",
              fontsize=11.5)
    fig.tight_layout()
    fig.savefig(OUT, dpi=180)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
