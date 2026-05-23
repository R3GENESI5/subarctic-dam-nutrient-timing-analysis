"""GlASS expansion -- Phase A Task A1: define candidate panel.

Filters GlASS rivers to subarctic snowmelt-driven candidates:
  - DSi samples per river: minimum 25
  - daily Q records per river: minimum 1500 (~4 years)
  - Networks restricted to subarctic: GRO (ArcticGRO 6),
    Swedish Government (Scandinavian), Finnish Environmental
    Institute (Finnish)
  - Outputs a per-river summary with the variables we need to
    compute DOR and run the synchrony / dose-response pipeline.

Output: glass_v2/panel_definition.csv with one row per candidate river.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

CANDIDATE_NETWORKS = {
    "GRO",                              # ArcticGRO 6 rivers
    "Swedish Goverment",                # Swedish (note typo in GlASS)
    "Finnish Environmental Institute",  # Finnish
}
MIN_DSI = 25
MIN_DAILY_Q = 1500


def main():
    print("Loading Chemistry and Discharge...")
    chem = pd.read_csv(ROOT / "Chemistry_dat_v2.csv", low_memory=False)
    chem["Date"] = pd.to_datetime(chem["Date"], errors="coerce")
    chem = chem.dropna(subset=["Date"])
    chem["year"] = chem["Date"].dt.year
    chem["month"] = chem["Date"].dt.month
    dsi = chem[chem["variable"] == "DSi"].copy()

    disc = pd.read_csv(ROOT / "Discharge_dat_v2.csv", low_memory=False)
    disc["Date"] = pd.to_datetime(disc["Date"], errors="coerce")
    disc = disc.dropna(subset=["Date", "Discharge"])

    # Restrict to candidate networks
    dsi = dsi[dsi["Research_Network"].isin(CANDIDATE_NETWORKS)]
    disc = disc[disc["Research_Network"].isin(CANDIDATE_NETWORKS)]

    # Per-river summary
    rows = []
    for river in sorted(dsi["Stream_Name"].unique()):
        s = dsi[dsi["Stream_Name"] == river]
        n_dsi = len(s)
        if n_dsi < MIN_DSI:
            continue
        n_winter_dsi = int((s["month"].isin([12, 1, 2, 3])).sum())
        d = disc[disc["Stream_Name"] == river]
        n_q = len(d)
        if n_q < MIN_DAILY_Q:
            continue
        # mean annual Q in km^3/yr (m^3/s * 86400 * 365.25 / 1e9)
        mean_Q_m3s = d["Discharge"].mean()
        mean_annual_Q_km3 = mean_Q_m3s * 86400 * 365.25 / 1e9
        network = s["Research_Network"].iloc[0]
        rows.append(dict(
            river=river,
            network=network,
            n_dsi=n_dsi,
            n_winter_dsi=n_winter_dsi,
            dsi_year_min=int(s["year"].min()),
            dsi_year_max=int(s["year"].max()),
            n_daily_Q=n_q,
            Q_year_min=int(d["Date"].dt.year.min()),
            Q_year_max=int(d["Date"].dt.year.max()),
            mean_Q_m3s=round(mean_Q_m3s, 1),
            mean_annual_Q_km3=round(mean_annual_Q_km3, 2),
            mean_DSi_mgL=round(s["value_mgL"].mean(), 2),
        ))

    panel = pd.DataFrame(rows).sort_values(
        ["network", "mean_annual_Q_km3"], ascending=[True, False])

    print(f"\nCandidate panel: {len(panel)} rivers passing both DSi >= "
          f"{MIN_DSI} and daily Q >= {MIN_DAILY_Q} filters.\n")
    print(f"By network:")
    print(panel.groupby("network").size().to_string())
    print(f"\nFull panel sorted by network then mean Q:")
    pd.set_option("display.max_rows", None)
    pd.set_option("display.width", 200)
    print(panel.to_string(index=False))

    panel.to_csv(ROOT / "panel_definition.csv", index=False)
    print(f"\nWrote {ROOT / 'panel_definition.csv'}")


if __name__ == "__main__":
    main()
