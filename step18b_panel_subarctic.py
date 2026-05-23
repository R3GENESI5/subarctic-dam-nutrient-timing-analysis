"""GlASS expansion -- Phase A Task A1 (refined): subarctic panel filter.

Refines the raw 61-river panel from g_panel_define.py to ~15-18 subarctic
candidates by applying:
  (i)  Geographic: Bothnian Bay / Bothnian Sea / Gulf of Finland / Arctic
       Ocean drainage only (drops southern Baltic, Kattegat, Skagerrak)
  (ii) Size: mean annual Q >= 2 km^3/yr (drops tiny coastal streams)
  (iii) De-duplication: one gauge per river (Tornio has both Swedish
        and Finnish gauges; Kymijoki has three Finnish gauges)
  (iv) A priori regulation classification based on published literature
       (Humborg, Bryhn, Kemijoki Oy, Vattenfall reports)

Outputs the final candidate panel CSV used downstream.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent

# --- Subarctic geographic classification per river ---
# Drains to: Arctic Ocean (Arctic) / Bothnian Bay (BB) / Bothnian Sea (BS)
#          / Gulf of Finland (GoF). Anything else is southern Baltic etc.
# Also de-duplicates river-with-multiple-gauges to one canonical gauge.
PANEL = {
    # --- ArcticGRO 6 (Arctic Ocean drainage) ---
    "Yenisey":                    dict(shelf="Kara",         status="regulated",   keep=True),
    "Lena":                       dict(shelf="Laptev",       status="control",     keep=True),
    "Ob":                         dict(shelf="Kara",         status="regulated",   keep=True),
    "Mackenzie":                  dict(shelf="Beaufort",     status="regulated",   keep=True),
    "Yukon":                      dict(shelf="Bering",       status="control",     keep=True),
    "Kolyma":                     dict(shelf="East Siberian",status="control",     keep=True),

    # --- Swedish Bothnian Bay (north, lat > ~64N), Q >= 2 km3/yr ---
    "Lulealven":                  dict(shelf="Bothnian Bay", status="regulated",   keep=True),  # Vattenfall cascade
    "Kalixalven":                 dict(shelf="Bothnian Bay", status="control",     keep=True),  # canonical pristine
    "Pite alv Bolebyn":           dict(shelf="Bothnian Bay", status="control",     keep=True),  # mostly free-flowing
    "Skellefte alv Kvistforsen":  dict(shelf="Bothnian Bay", status="regulated",   keep=True),  # Vattenfall

    # --- Swedish Bothnian Sea (central, lat ~60-64N), Q >= 2 km3/yr ---
    "Angermanalven Solleftea":    dict(shelf="Bothnian Sea", status="regulated",   keep=True),
    "Indalsalven Bergeforsen":    dict(shelf="Bothnian Sea", status="regulated",   keep=True),  # heavily regulated
    "Ume alv Stornorrfors":       dict(shelf="Bothnian Sea", status="regulated",   keep=True),  # Vattenfall
    "Dalalven Alvkarleby":        dict(shelf="Bothnian Sea", status="regulated",   keep=True),  # Fortum
    "Ljusnan Ljusne Strommar":    dict(shelf="Bothnian Sea", status="regulated",   keep=True),

    # --- Tornio: one river two gauges; pick Finnish-side (mouth) ---
    "TORNIONJ KUKKOLA 14310":     dict(shelf="Bothnian Bay", status="control",     keep=True),
    "Torne alv Mattila":          dict(shelf="Bothnian Bay", status="control",     keep=False, note="duplicate of TORNIONJ KUKKOLA, Sweden-side gauge"),

    # --- Finnish Bothnian Bay (north), Q >= 2 km3/yr ---
    "KEMIJOKI ISOHAARA 14000":    dict(shelf="Bothnian Bay", status="regulated",   keep=True),  # Kemijoki Oy cascade
    "Oulujoki 13000":             dict(shelf="Bothnian Bay", status="regulated",   keep=True),  # Pohjolan Voima
    "Iijoki Raasakan voimal":     dict(shelf="Bothnian Bay", status="regulated",   keep=True),

    # --- Kymijoki: one river three gauges; pick most downstream ---
    "Kymij Huruksela 033 5600":   dict(shelf="Gulf of Finland", status="regulated", keep=True),  # mouth
    "Kymijoki Ahvenkoski 001":    dict(shelf="Gulf of Finland", status="regulated", keep=False, note="dup, upstream branch"),
    "Kymijoki Kokonkoski 014":    dict(shelf="Gulf of Finland", status="regulated", keep=False, note="dup, upstream branch"),
}


def main():
    raw = pd.read_csv(ROOT / "panel_definition.csv")
    out_rows = []
    for _, r in raw.iterrows():
        if r["river"] not in PANEL:
            continue
        meta = PANEL[r["river"]]
        if not meta["keep"]:
            continue
        out_rows.append(dict(
            river=r["river"],
            network=r["network"],
            shelf=meta["shelf"],
            status_apriori=meta["status"],
            n_dsi=r["n_dsi"],
            n_winter_dsi=r["n_winter_dsi"],
            n_daily_Q=r["n_daily_Q"],
            mean_annual_Q_km3=r["mean_annual_Q_km3"],
            dsi_year_min=r["dsi_year_min"],
            dsi_year_max=r["dsi_year_max"],
            Q_year_min=r["Q_year_min"],
            Q_year_max=r["Q_year_max"],
        ))

    panel = pd.DataFrame(out_rows)
    panel = panel.sort_values(["shelf", "status_apriori", "mean_annual_Q_km3"],
                              ascending=[True, False, False])

    print(f"\n=== FINAL SUBARCTIC PANEL: {len(panel)} rivers ===\n")
    print(f"Breakdown by shelf:")
    print(panel.groupby("shelf").size().to_string())
    print(f"\nBreakdown by a priori status:")
    print(panel.groupby("status_apriori").size().to_string())
    print()
    pd.set_option("display.width", 200)
    pd.set_option("display.max_rows", None)
    print(panel[["river", "shelf", "status_apriori", "n_dsi",
                 "n_winter_dsi", "mean_annual_Q_km3",
                 "dsi_year_min", "dsi_year_max"]].to_string(index=False))

    panel.to_csv(ROOT / "panel_subarctic.csv", index=False)
    print(f"\nWrote {ROOT / 'panel_subarctic.csv'}")


if __name__ == "__main__":
    main()
