"""GlASS expansion -- Phase A Tasks A3 + A4: build panel data.

Combines the subarctic candidate panel (panel_subarctic.csv) with the
reservoir storage lookup (reservoir_storage_lookup.csv) and assigns
shelf-specific bloom windows.

Outputs:
  glass_panel_discharge.csv  -- daily Q for all 20 rivers, long format
  glass_panel_chemistry.csv  -- DSi samples for all 20 rivers
  glass_panel_meta.csv       -- river -> shelf, DOR, status, bloom_start,
                                 bloom_end (for the synchrony analysis)

Bloom windows:
  Arctic shelves (from existing step7_synchrony):
    Bering/Chukchi (Yukon)     DOY 130-200
    Beaufort (Mackenzie)       DOY 170-230
    Kara (Ob, Yenisei)         DOY 175-230
    Laptev (Lena)              DOY 165-225
    East Siberian (Kolyma)     DOY 185-240

  Bothnian Bay (northern Baltic; Lule, Kalix, Torne, Pite, Skellefte,
    Kemijoki, Oulujoki, Iijoki):  DOY 110-180
    (Wassmann et al. literature: Bothnian Bay spring bloom in May-June,
     earlier than Arctic shelves due to lower latitude and brackish water;
     ice retreat typically late April; bloom onset mid-May)

  Bothnian Sea (central Baltic; Angermanalven, Ume, Indalsalven, Dalalven,
    Ljusnan):  DOY 100-170
    (slightly earlier and longer than Bothnian Bay; less ice cover)

  Gulf of Finland (Kymijoki):  DOY 95-160
    (earliest of the Baltic shelves; bloom mid-April to mid-June)
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent

BLOOM_WINDOWS = {
    "Kara":            (175, 230),
    "Laptev":          (165, 225),
    "East Siberian":   (185, 240),
    "Beaufort":        (170, 230),
    "Bering":          (130, 200),
    "Bothnian Bay":    (110, 180),
    "Bothnian Sea":    (100, 170),
    "Gulf of Finland": (95,  160),
}


def main():
    panel = pd.read_csv(ROOT / "panel_subarctic.csv")
    storage = pd.read_csv(ROOT / "reservoir_storage_lookup.csv")

    meta = panel.merge(storage[["river", "storage_km3", "dor"]],
                       on="river", how="left")
    meta["bloom_start"] = meta["shelf"].map(lambda s: BLOOM_WINDOWS[s][0])
    meta["bloom_end"] = meta["shelf"].map(lambda s: BLOOM_WINDOWS[s][1])
    meta = meta.sort_values("dor", ascending=False)

    print("=== PANEL META (sorted by DOR) ===\n")
    print(meta[["river", "network", "shelf", "status_apriori", "dor",
                "bloom_start", "bloom_end", "n_dsi", "n_winter_dsi",
                "mean_annual_Q_km3"]].to_string(index=False))
    meta.to_csv(ROOT / "glass_panel_meta.csv", index=False)
    print(f"\nWrote {ROOT / 'glass_panel_meta.csv'}")

    # Build chemistry and discharge files restricted to panel
    print("\nLoading and filtering GlASS chemistry...")
    chem = pd.read_csv(ROOT / "Chemistry_dat_v2.csv", low_memory=False)
    chem = chem[chem["Stream_Name"].isin(meta["river"])
                & (chem["variable"] == "DSi")].copy()
    chem["date"] = pd.to_datetime(chem["Date"], errors="coerce")
    chem = chem.dropna(subset=["date", "value_mgL"])
    chem = chem[chem["value_mgL"] > 0]
    chem = chem.rename(columns={"Stream_Name": "river",
                                "value_mgL": "value"})
    chem["parameter"] = "SiO2"  # match existing ArcticGRO naming
    chem["flag"] = ""
    chem_out = chem[["river", "date", "parameter", "value", "flag"]].copy()
    chem_out.to_csv(ROOT / "glass_panel_chemistry.csv", index=False)
    print(f"  {len(chem_out)} chemistry records across {chem_out['river'].nunique()} rivers")

    print("\nLoading and filtering GlASS discharge...")
    disc = pd.read_csv(ROOT / "Discharge_dat_v2.csv", low_memory=False)
    disc = disc[disc["Stream_Name"].isin(meta["river"])].copy()
    disc["date"] = pd.to_datetime(disc["Date"], errors="coerce")
    disc = disc.dropna(subset=["date", "Discharge"])
    disc = disc[disc["Discharge"] > 0]
    disc = disc.rename(columns={"Stream_Name": "river",
                                "Discharge": "Q_m3s"})
    disc_out = disc[["river", "date", "Q_m3s"]].copy()
    disc_out.to_csv(ROOT / "glass_panel_discharge.csv", index=False)
    print(f"  {len(disc_out)} discharge records across {disc_out['river'].nunique()} rivers")


if __name__ == "__main__":
    main()
