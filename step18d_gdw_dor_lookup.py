"""Refine DOR for the n=20 panel using GDW v1.0 (GRanD-class).

GDW v1.0's MAIN_BASIN column is largely empty; reservoirs are indexed
by RIVER name only. We therefore match by river-name AND by known
major tributaries for each panel basin.

For each panel river, sum CAP_MCM across all GDW dams on the main
stem and the known regulated tributaries, convert to km^3, divide
by mean annual Q (from glass_panel_meta.csv), and report the
GDW-derived basin-cumulative DOR alongside the first-pass values.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent

# Each panel river: list of GDW RIVER names (mainstem + major
# regulated tributaries) AND set of countries the basin spans
PANEL_BASINS = {
    "Yenisey":                   {"rivers": ["Yenisei", "Yenisey", "Angara",
                                              "Tunguska", "Khantaika"],
                                   "countries": ["Russia"]},
    "Lena":                      {"rivers": ["Lena", "Vilyui", "Vilyuy",
                                              "Aldan", "Vitim"],
                                   "countries": ["Russia"]},
    "Ob":                        {"rivers": ["Ob", "Irtysh", "Tobol",
                                              "Biya", "Katun"],
                                   "countries": ["Russia", "Kazakhstan", "China"]},
    "Mackenzie":                 {"rivers": ["Mackenzie", "Peace", "Athabasca",
                                              "Liard", "Slave", "Finlay",
                                              "Parsnip"],
                                   "countries": ["Canada", "United States"]},
    "Yukon":                     {"rivers": ["Yukon", "Pelly", "Stewart",
                                              "Lewes"],
                                   "countries": ["Canada", "United States"]},
    "Kolyma":                    {"rivers": ["Kolyma", "Omolon"],
                                   "countries": ["Russia"]},
    # Scandinavian: each main stem only (smaller basins)
    "Lulealven":                 {"rivers": ["Lule"], "countries": ["Sweden"]},
    "Kalixalven":                {"rivers": ["Kalix"], "countries": ["Sweden"]},
    "Pite alv Bolebyn":          {"rivers": ["Pite"], "countries": ["Sweden"]},
    "Skellefte alv Kvistforsen": {"rivers": ["Skellefte"], "countries": ["Sweden"]},
    "Angermanalven Solleftea":   {"rivers": ["Angerman", "Faxalven"],
                                   "countries": ["Sweden"]},
    "Indalsalven Bergeforsen":   {"rivers": ["Indals", "Are alv", "Are aelv"],
                                   "countries": ["Sweden"]},
    "Ume alv Stornorrfors":      {"rivers": ["Ume", "Vindel"], "countries": ["Sweden"]},
    "Dalalven Alvkarleby":       {"rivers": ["Dal"], "countries": ["Sweden"]},
    "Ljusnan Ljusne Strommar":   {"rivers": ["Ljusnan", "Ljusne"],
                                   "countries": ["Sweden"]},
    # Finnish
    "TORNIONJ KUKKOLA 14310":    {"rivers": ["Torne", "Tornio", "Muonio"],
                                   "countries": ["Finland", "Sweden"]},
    "KEMIJOKI ISOHAARA 14000":   {"rivers": ["Kemi", "Kitinen", "Ounas",
                                              "Luiro"],
                                   "countries": ["Finland"]},
    "Oulujoki 13000":            {"rivers": ["Oulu", "Hyrynsalmi", "Sotkamo"],
                                   "countries": ["Finland"]},
    "Iijoki Raasakan voimal":    {"rivers": ["Iijoki", "Ii"], "countries": ["Finland"]},
    "Kymij Huruksela 033 5600":  {"rivers": ["Kymi", "Paijanne", "Paeijaenne"],
                                   "countries": ["Finland"]},
}


def main():
    gdw = pd.read_csv(ROOT / "GDW_v1_0_shp/GDW_barriers_v1_0.txt",
                      low_memory=False)
    meta = pd.read_csv(ROOT / "glass_panel_meta.csv")

    rows = []
    for _, m in meta.iterrows():
        river = m["river"]
        cfg = PANEL_BASINS.get(river)
        if cfg is None:
            continue
        # exact-match river-name set
        river_set = set(r.lower() for r in cfg["rivers"])
        country_set = set(c.lower() for c in cfg["countries"])
        # match: country in panel countries AND RIVER name STARTS WITH or
        # MATCHES one of the basin's river names (case-insensitive)
        def match_river(s):
            if not isinstance(s, str):
                return False
            sl = s.lower()
            for r in river_set:
                if sl == r or sl.startswith(r + " ") or sl.startswith(r + "-"):
                    return True
                # also allow partial substring for short names (Ob, Ii)
                if len(r) <= 3 and r in sl.split():
                    return True
                if r in sl and len(r) >= 4:
                    return True
            return False
        mask_country = gdw["COUNTRY"].astype(str).str.lower().isin(country_set)
        mask_river = gdw["RIVER"].apply(match_river)
        sub = gdw[mask_country & mask_river].copy()
        # exclude removed dams
        sub = sub[(sub["REM_YEAR"].fillna(-99) <= 0)]
        cap = sub["CAP_MCM"].apply(lambda x: max(x, 0) if pd.notna(x) else 0)
        total_mcm = cap.sum()
        total_km3 = total_mcm / 1000
        mean_Q = m["mean_annual_Q_km3"]
        dor_gdw = total_km3 / mean_Q if mean_Q > 0 else 0
        # list top reservoirs for diagnostic
        top = sub.sort_values("CAP_MCM", ascending=False).head(5)
        top_names = "; ".join(
            f"{r.RES_NAME if pd.notna(r.RES_NAME) else 'noname'}"
            f"({r.CAP_MCM:.0f} on {r.RIVER})"
            for _, r in top.iterrows())
        rows.append(dict(
            river=river,
            n_dams_gdw=len(sub),
            storage_km3_gdw=round(total_km3, 3),
            mean_annual_Q_km3=mean_Q,
            dor_gdw=round(dor_gdw, 3),
            dor_first_pass=m["dor"],
            dor_diff=round(dor_gdw - m["dor"], 3),
            top_reservoirs=top_names[:160],
        ))

    res = pd.DataFrame(rows).sort_values("dor_gdw", ascending=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", None)
    pd.set_option("display.max_colwidth", 200)
    print(res[["river", "n_dams_gdw", "storage_km3_gdw", "mean_annual_Q_km3",
               "dor_gdw", "dor_first_pass", "dor_diff"]].to_string(index=False))
    print()
    print("Top reservoirs per river:")
    for _, r in res.iterrows():
        if r["n_dams_gdw"] > 0:
            print(f"  {r['river']:<28} -> {r['top_reservoirs']}")
    res.to_csv(ROOT / "gdw_dor_refined.csv", index=False)
    print()
    print("Refinement summary:")
    print(f"  mean abs change: {res['dor_diff'].abs().mean():.3f}")
    print(f"  max abs change : {res['dor_diff'].abs().max():.3f}")


if __name__ == "__main__":
    main()
