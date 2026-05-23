"""Build the refined panel meta with GDW-canonical DOR where available.

For each panel river:
  - If GDW returned >= 1 dam: use GDW basin-cumulative DOR (canonical)
  - If GDW returned 0 dams: keep first-pass literature-derived DOR as
    fallback, flag in source column

Writes glass_panel_meta_refined.csv used by the re-run pipeline.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent


def main():
    meta = pd.read_csv(ROOT / "glass_panel_meta.csv")
    gdw = pd.read_csv(ROOT / "gdw_dor_refined.csv")
    m = meta.merge(gdw[["river", "n_dams_gdw", "storage_km3_gdw", "dor_gdw"]],
                   on="river", how="left")
    # Decision rule: GDW-canonical if n_dams_gdw >= 1, otherwise first-pass
    m["dor_final"] = m.apply(
        lambda r: r["dor_gdw"] if r["n_dams_gdw"] >= 1 else r["dor"], axis=1)
    m["dor_source"] = m["n_dams_gdw"].apply(
        lambda n: "GDW v1.0 basin-cumulative" if n >= 1
        else "literature first-pass (GDW absent)")
    # Reclassify status by final DOR
    m["status_final"] = m["dor_final"].apply(
        lambda d: "regulated" if d >= 0.10 else "control")
    pd.set_option("display.width", 250)
    cols = ["river", "shelf", "status_apriori", "status_final",
            "dor", "dor_gdw", "dor_final", "n_dams_gdw", "dor_source"]
    print(m[cols].sort_values("dor_final", ascending=False).to_string(index=False))
    m.to_csv(ROOT / "glass_panel_meta_refined.csv", index=False)
    print()
    print(f"Status changes due to refined DOR:")
    chg = m[m["status_apriori"] != m["status_final"]]
    if len(chg):
        print(chg[["river", "status_apriori", "status_final", "dor", "dor_final"]].to_string(index=False))
    else:
        print("  None.")


if __name__ == "__main__":
    main()
