#!/usr/bin/env bash
# Re-fetch ArcticGRO source HTML. Run from repo root.
# The raw pages contain embedded HTMLWidgets JSON payloads that parse_*.py
# scripts extract into the cleaned CSVs tracked in the repo.
set -euo pipefail

UA="Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"

curl -sSL -A "$UA" "https://arcticgreatrivers.org/water_data/" -o agro_water.html
curl -sSL -A "$UA" "https://arcticgreatrivers.org/discharge/"   -o agro_discharge.html

echo "Fetched:"
ls -la agro_water.html agro_discharge.html
