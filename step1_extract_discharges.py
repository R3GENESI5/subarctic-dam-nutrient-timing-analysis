"""Extract daily discharge time series for the 6 ArcticGRO rivers."""
from pathlib import Path
import re, json
import pandas as pd

ROOT = Path(__file__).resolve().parent
html = (ROOT / "agro_discharge.html").read_text(encoding="utf-8", errors="ignore")
matches = list(re.finditer(
    r'<script[^>]*type="application/json"[^>]*>(.*?)</script>',
    html, re.DOTALL))

# Indices identified by mean-discharge magnitude matching
river_map = {0: "Ob", 1: "Yenisey", 2: "Lena", 3: "Kolyma", 5: "Yukon", 6: "Mackenzie"}

all_rows = []
for idx, river in river_map.items():
    j = json.loads(matches[idx].group(1))
    d = j["x"]["data"]
    df = pd.DataFrame({
        "date": pd.to_datetime(d[1]),
        "Q_m3s": pd.to_numeric(pd.Series(d[2]).astype(str).str.strip(),
                               errors="coerce"),
    })
    df["river"] = river
    df = df.dropna(subset=["Q_m3s"])
    print(f"  {river:<10} n={len(df):>6} "
          f"{df['date'].min():%Y-%m-%d} → {df['date'].max():%Y-%m-%d} "
          f"mean Q = {df['Q_m3s'].mean():.0f} m³/s")
    all_rows.append(df)

out = pd.concat(all_rows)[["river", "date", "Q_m3s"]]
out_path = ROOT / "arcticgro_discharge_6rivers.csv"
out.to_csv(out_path, index=False)
print(f"\nSaved {len(out)} daily records → {out_path}")
