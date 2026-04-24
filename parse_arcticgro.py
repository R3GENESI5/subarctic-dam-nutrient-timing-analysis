"""Extract ArcticGRO water-quality dataset from embedded HTMLWidgets JSON."""
from pathlib import Path
import re, json, pandas as pd

ROOT = Path(__file__).resolve().parent
HTML = ROOT / "agro_water.html"

html = HTML.read_text(encoding="utf-8", errors="ignore")
m = re.search(r'<script[^>]*type="application/json"[^>]*>(.*?)</script>',
              html, re.DOTALL)
if not m:
    raise SystemExit("no application/json script found")

blob = json.loads(m.group(1))
x = blob["x"]

# Column names and parallel data arrays
colnames = x.get("colnames") or x.get("container")
data = x["data"]            # list of parallel arrays (one per column)
n_cols = len(data)
n_rows = len(data[0]) if n_cols else 0
print(f"n_cols={n_cols}  n_rows={n_rows}")

# colnames often stored elsewhere; fallback: parse from container HTML
container = x.get("container", "")
if container:
    col_hdrs = re.findall(r"<th[^>]*>(.*?)</th>", container, re.DOTALL)
    col_hdrs = [re.sub(r"<[^>]+>", "", h).strip() for h in col_hdrs]
    print("Column headers:", col_hdrs)
else:
    col_hdrs = [f"col{i}" for i in range(n_cols)]

# Build DataFrame
df = pd.DataFrame({col_hdrs[i]: data[i] for i in range(n_cols)})
print("\nShape:", df.shape)
print("Dtypes:\n", df.dtypes)
print("\nHead:")
print(df.head(3).to_string())

# Coerce numeric columns where possible (leave text cols as-is)
for c in df.columns:
    if c.lower() in {"campaign", "river", "sample_code", "units"}:
        continue
    df[c] = pd.to_numeric(df[c], errors="ignore")

# Save
out = ROOT / "arcticgro_water_quality.csv"
df.to_csv(out, index=False)
print(f"\nSaved: {out}")
print(f"Rivers: {df['River'].value_counts().to_dict() if 'River' in df.columns else 'no River col'}")
