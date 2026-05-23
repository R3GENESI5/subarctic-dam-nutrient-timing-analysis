# subarctic-dam-nutrient-timing-analysis

[![DOI](https://zenodo.org/badge/1247562696.svg)](https://doi.org/10.5281/zenodo.20356090)

Analysis pipeline reproducing the numerical results and figures of *Shahid (2026), "Hydroelectric Regulation Reduces Silica–Diatom Bloom Synchrony Across Twenty Subarctic River–Shelf Systems"* (EarthArXiv DOI: pending; this repository archived on Zenodo, concept DOI [10.5281/zenodo.20356090](https://doi.org/10.5281/zenodo.20356090), v1.0.0 version DOI [10.5281/zenodo.20356091](https://doi.org/10.5281/zenodo.20356091)).

The repository reproduces every numerical result, table, and figure cited in the paper from two public data sources: the Arctic Great Rivers Observatory (ArcticGRO) and the Global Aggregation of Stream Silica (GlASS; Lehner et al. 2024 / Jankowski et al. 2025). A clone plus `pip install numpy pandas matplotlib scipy` and the script invocations listed below rebuilds the analysis end-to-end. **The manuscript prose lives separately on EarthArXiv; this repository contains only code, data, and figures.**

The visible commit history retains the full iteration sequence — audit cycles, statistical corrections (z-approximation → Student-t for n=6), the expert-review hardening, the GlASS expansion from n=6 to n=20, and the Global Dam Watch DOR refinement — as a transparent record of how the analysis evolved. Commits that touched only the manuscript text were removed during the public-release filtering.

**Twenty-river panel** spans Arctic Ocean drainage (6 rivers, ArcticGRO) and Bothnian Bay / Bothnian Sea / Gulf of Finland drainage (14 rivers, GlASS), with basin-cumulative Degree of Regulation ranging 0 to 0.63. The expanded panel resolves the leverage and small-sample concerns of an earlier six-river-only version of the analysis (preserved in the repo as steps 1–17).

---

## Quick start

```bash
git clone https://github.com/R3GENESI5/subarctic-dam-nutrient-timing
cd subarctic-dam-nutrient-timing

# Reproduce all analyses (committed CSVs are sufficient -- no refetch needed)
python step1_extract_discharges.py
python step2_seasonal_gate.py
python step3_multiriver_panel.py
python step4_loadest_panel.py
python step5_reconcile.py
python step6_decoupling.py
python step7_synchrony.py
python step8_did.py
python step9_stoichiometry.py
python step10_window_sensitivity.py
python step11_dor.py
python step12_dor_x_window.py
python step13_stoich_and_thermal_vs_dor.py
python step14_freshet_vs_dor.py
python step15_storage_filling.py
python fig_yenisey_storage_tracking.py

# Rebuild the manuscript artifacts
cd submission
pandoc manuscript_pandoc.md -o Shahid_2026_subarctic_dam_nutrient_timing.docx
pandoc manuscript_pandoc.md -o Shahid_2026_subarctic_dam_nutrient_timing.pdf --pdf-engine=xelatex
```

**Dependencies:** `numpy`, `pandas`, `matplotlib`. Tested on Python 3.12. PDF build needs pandoc 3+ with xelatex (e.g., MiKTeX or TeX Live).

To refetch the raw ArcticGRO HTML and reparse to CSVs from scratch:

```bash
bash scripts/fetch_arcticgro.sh
python parse_arcticgro.py
```

---

## Pipeline

15 numbered steps. Each produces a `stepN_<short>_report.txt` (human-readable) and `stepN_<short>.csv` (machine-readable). Steps 1–6 are the foundational analysis; steps 7–15 add the evidence pyramid (synchrony index, DOR dose-response, bootstrap causal attribution, time-resolved storage trajectory, complementary thermal signature).

| Step | Script | Purpose | Manuscript |
|---|---|---|---|
| 1 | `step1_extract_discharges.py` | Extract daily Q records for the six rivers | §2.2 |
| 2 | `step2_seasonal_gate.py` | Seasonal gate test (Yenisei vs Lena) | §3.1 |
| 3 | `step3_multiriver_panel.py` | Multi-river seasonal panel | §3.2 |
| 4 | `step4_loadest_panel.py` | LOADEST 6-term concentration–discharge rating | §2.4 |
| 5 | `step5_reconcile.py` | Four-way flux reconciliation | §3.3 |
| 6 | `step6_decoupling.py` | Pre-May decoupling metric + Figure 1 | §3.5 |
| 7 | `step7_synchrony.py` | Shelf-specific silica–bloom synchrony index | §3.6 |
| 8 | `step8_did.py` | Bootstrap placebo difference-in-differences | §3.1 (CI) |
| 9 | `step9_stoichiometry.py` | Bloom-window Si:DIN stoichiometry | not in manuscript |
| 10 | `step10_window_sensitivity.py` | Bloom-window perturbation sweep (49 cells) | §3.7 |
| 11 | `step11_dor.py` | DOR dose-response regression | §3.8 |
| 12 | `step12_dor_x_window.py` | Joint DOR × window robustness | §3.9 |
| 13 | `step13_stoich_and_thermal_vs_dor.py` | Stoichiometry (A) and winter T (B) vs DOR | §4.3a (B only) |
| 14 | `step14_freshet_vs_dor.py` | Freshet compression metrics vs DOR | not in manuscript |
| 15 | `step15_storage_filling.py` | Yenisei storage-filling time trajectory + detrended r | §3.10 |
| 16 | `step16_cq_stationarity.py` | C-Q rating stationarity split-period test | §3.3a |
| 17 | `step17_winter_conc_ci.py` | Winter SiO2 concentration bootstrap CI | §3.3 (paragraph) |
| — | `fig_yenisey_storage_tracking.py` | Headline figure 2 generator | §3.10 |
| 18a | `step18a_panel_define.py` | GlASS expansion: candidate panel definition (raw filter) | §2.1 |
| 18b | `step18b_panel_subarctic.py` | GlASS expansion: subarctic + size + de-duplication filter | §2.1 |
| 18c | `step18c_build_panel_data.py` | GlASS expansion: build clean per-river chemistry + discharge | §2.1, §2.2 |
| 18 | `step18_synchrony_expanded.py` | Synchrony index on n=20 panel | §3.6 |
| 19 | `step19_dor_expanded.py` | DOR dose-response on n=20 panel + LOO-CV + Mann-Whitney | §3.8 |
| 20 | `step20_window_sensitivity_expanded.py` | Bloom-window sensitivity sweep on n=20 panel | §3.7, §3.9 |

Steps 9 and 14 were run for completeness but excluded from the manuscript per stated reasons in their report files; their outputs remain for transparency. Step 11 additionally produces `step11_dor_loo.csv` with leave-one-out cross-validation diagnostics. The expanded steps 18-20 require the filtered panel files (`glass_panel_meta.csv`, `glass_panel_chemistry.csv`, `glass_panel_discharge.csv`) which are tracked in the repo; the upstream GlASS source CSVs (`Chemistry_dat_v2.csv`, `Discharge_dat_v2.csv`) are gitignored due to size and can be regenerated by downloading from USGS ScienceBase (https://www.sciencebase.gov/catalog/item/66eaf6a0d34e0606a9dbaa19) and re-running steps 18a–18c.

A one-page reference card with the data, method, and headline output of every step is at [`docs/analysis_summary.md`](docs/analysis_summary.md).

---

## Datasets

| File | Variable | Coverage | Source |
|---|---|---|---|
| `arcticgro_discharge_6rivers.csv` | Daily Q (m³/s) | 1936–2025, six rivers | ArcticGRO (Roshydromet + WSC + USGS compiled) |
| `arcticgro_water_quality.csv` | SiO2, NO3, NH4, TDN, DOC, water T, etc. | 2003–2024, six rivers | ArcticGRO grab-sample programme |
| Reservoir storage timeline | Per-dam capacity (km³) and commissioning year | 1957–2014, 13 dams across 6 basins | GRanD (Lehner et al. 2011), cross-checked vs ICOLD. Encoded directly in `step11_dor.py` and `step15_storage_filling.py`. |

Six rivers ordered by basin-cumulative Degree of Regulation (DOR = upstream reservoir storage / mean annual Q): Yukon (0.002), Lena (0.066), Kolyma (0.142), Ob (0.145), Mackenzie (0.256), Yenisei (0.629). Receiving shelves: Bering/Chukchi, Laptev, East Siberian, Kara, Beaufort.

Raw HTML sources are not tracked; re-fetch via `scripts/fetch_arcticgro.sh`.

---

## Outputs

Running the pipeline produces:

- 17 per-step CSVs (`step3_*.csv` through `step17_*.csv`, plus `step11_dor_loo.csv` for the leave-one-out diagnostics and `step15_storage_filling_summary.csv`)
- 17 per-step text reports (`step*_report.txt`)
- 2 figures (`step6_decoupling.png`, `fig_yenisey_storage_tracking.png`)
- 1 rebuilt manuscript PDF and DOCX in `submission/`

The numbers that appear in the manuscript Tables 1–5 and in the inline text are read out of these files.

---

## Manuscript

The paper source is maintained in this repository because the PDF is built from it. Two files:

- `manuscript.md` — working markdown source
- `submission/manuscript_pandoc.md` — pandoc-flavored copy with LaTeX scaffolding (title page, geometry, preprint disclosure, license, figure syntax)

The submitted artifacts:

- `submission/Shahid_2026_subarctic_dam_nutrient_timing.pdf` — 20 pages, ~413 KB, CC-BY 4.0
- `submission/Shahid_2026_subarctic_dam_nutrient_timing.docx` — companion DOCX
- `submission/step6_decoupling.png` — Figure 1 (in-submission copy)

The May 2026 update plan that brought the manuscript from the "cheap-gate" submission package to its current evidence-pyramid form is in `plans/2026-05-23-manuscript-update.md`.

---

## Repository layout

```
subarctic-dam-nutrient-timing/
├── README.md                              # this file
├── arcticgro_discharge_6rivers.csv        # daily Q, 6 rivers, 1936-2025
├── arcticgro_water_quality.csv            # WQ samples, 6 rivers, 2003-2024
├── parse_arcticgro.py                     # raw HTML -> CSV
├── step1_extract_discharges.py            # foundational pipeline
├── step2_seasonal_gate.py
├── step3_multiriver_panel.py
├── step4_loadest_panel.py
├── step5_reconcile.py
├── step6_decoupling.py
├── step7_synchrony.py                     # evidence-pyramid pipeline
├── step8_did.py
├── step9_stoichiometry.py
├── step10_window_sensitivity.py
├── step11_dor.py
├── step12_dor_x_window.py
├── step13_stoich_and_thermal_vs_dor.py
├── step14_freshet_vs_dor.py
├── step15_storage_filling.py
├── fig_yenisey_storage_tracking.py        # headline figure generator
├── *.png                                  # generated figures
├── step*_report.txt                       # per-step reports
├── step*.csv                              # per-step result CSVs
├── manuscript.md                          # working manuscript source
├── docs/
│   └── analysis_summary.md                # one-page data/analysis/results card
├── plans/
│   └── 2026-05-23-manuscript-update.md    # manuscript update plan
├── scripts/
│   └── fetch_arcticgro.sh                 # raw data fetcher
└── submission/
    ├── manuscript_pandoc.md
    ├── Shahid_2026_subarctic_dam_nutrient_timing.pdf
    ├── Shahid_2026_subarctic_dam_nutrient_timing.docx
    └── step6_decoupling.png
```

---

## Data source and citation

Primary data from the Arctic Great Rivers Observatory:

> The Arctic Great Rivers Observatory. 2024. Water Quality Dataset. https://www.arcticgreatrivers.org/data
>
> The Arctic Great Rivers Observatory. 2024. Discharge Dataset. https://www.arcticgreatrivers.org/data

Discharge combines gauge records from Roshydromet (Eurasian rivers), Water Survey of Canada (Mackenzie), and USGS (Yukon). Reservoir storage from the GRanD database (Lehner et al. 2011), cross-checked against ICOLD entries.

Data license: ArcticGRO terms, free use with attribution.

To cite the analysis, cite the paper (DOI to be added on EarthArXiv release).

---

## License

- **Code** (Python scripts, figure generators): MIT.
- **Manuscript and submitted artifacts** (`manuscript.md`, `submission/*.md`, `submission/*.pdf`, `submission/*.docx`): CC-BY 4.0.
- **Data**: ArcticGRO terms (attribution required).

## AI disclosure

Generative AI tools assisted with literature triage, code scaffolding, and drafting. All scientific hypotheses, design choices, interpretations, and conclusions are the author's. All quantitative results were generated by executable code in this repository and are reproducible from the raw ArcticGRO data.

## Author

Ali Bin Shahid — PSKL Water for All, Islamabad, Pakistan
ORCID: 0009-0003-9709-4241
Correspondence: ab.itzhaq@gmail.com
