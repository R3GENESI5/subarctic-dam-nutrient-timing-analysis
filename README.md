# Subarctic Dam Nutrient Timing

Observational study of how hydroelectric regulation reshapes the seasonal delivery of dissolved silica from six major pan-Arctic rivers to their receiving Arctic shelves. The manuscript builds an evidence pyramid — cross-sectional dose-response on basin-cumulative Degree of Regulation (DOR), within-river causal attribution against a climate placebo, and a 73-year time-resolved trajectory tracking reservoir filling — to show that regulation reduces silica–diatom bloom synchrony on the receiving shelves.

> **Manuscript:** `submission/Shahid_2026_subarctic_dam_nutrient_timing.pdf` (CC-BY 4.0, EarthArXiv-ready)
> **Working source:** `manuscript.md`
> **Analysis reference card:** `docs/analysis_summary.md` (one-page summary of every dataset, analysis, and result)

---

## Headline results

| Claim | Result | Evidence step |
|---|---|---|
| Regulated rivers deliver less silica during the open-water bloom window | Regulated 22.7% vs control 31.9% (−9.2 pp) | Step 7 |
| The synchrony gap survives bloom-window perturbations | 49/49 cells negative across ±15-day sweep | Step 10 |
| The synchrony gap scales with basin-cumulative DOR | R² = 0.67, Spearman ρ = −0.89, p = 0.004 (n = 6) | Step 11 |
| The DOR dose-response is robust to window choice | 49/49 negative slopes on joint window × DOR grid | Step 12 |
| The winter discharge shift is causally attributable to regulation | Yenisei DiD = +4.96 pp [+4.21, +5.72], p < 0.0001 vs Lena placebo | Step 8 |
| Within Yenisei, the winter Q shift tracks reservoir filling year-by-year | Pearson r = +0.82 across 73 water years (climate-corrected) | Step 15 |
| Regulated rivers exhibit a complementary winter thermal signature | DJFM water T vs DOR: R² = 0.78, p < 0.001 | Step 13B |

**Headline figure:** `fig_yenisey_storage_tracking.png` — Yenisei winter discharge fraction tracking basin reservoir filling, 1937–2024.

![Figure 2: Yenisei storage tracking](fig_yenisey_storage_tracking.png)

---

## Datasets

| File | Variable | Coverage | Source |
|---|---|---|---|
| `arcticgro_discharge_6rivers.csv` | Daily discharge Q (m³/s) | 1936–2025, 6 rivers | ArcticGRO (Roshydromet, WSC, USGS compiled) |
| `arcticgro_water_quality.csv` | SiO2, NO3, NH4, TDN, DOC, Temperature, etc. | 2003–2024, 6 rivers | ArcticGRO grab-sample programme |
| Reservoir storage timeline | Per-dam capacity (km³) + commissioning year | 1957–2014, 13 dams in 6 basins | GRanD (Lehner et al. 2011), cross-checked vs ICOLD; encoded in `step11_dor.py` and `step15_storage_filling.py` |
| Mean annual Q (derived) | km³/yr per river | full record | Computed from discharge CSV |

**The six rivers, ordered by basin-cumulative DOR:** Yukon (0.002) → Lena (0.066) → Kolyma (0.142) → Ob (0.145) → Mackenzie (0.256) → Yenisei (0.629). Receiving shelves: Bering/Chukchi (Yukon), Laptev (Lena), East Siberian (Kolyma), Kara (Ob + Yenisei), Beaufort (Mackenzie).

Raw HTML sources (ArcticGRO download pages) are not tracked; re-fetch via `scripts/fetch_arcticgro.sh` and re-parse with `parse_arcticgro.py` if you want to regenerate the CSVs from scratch.

---

## Analysis

Numbered steps each produce one Python script + a text report + a CSV (where applicable). All results in the manuscript are reproducible by running steps 1–15 in order on the committed CSVs.

| Step | Script | Purpose | Headline output |
|---|---|---|---|
| 1 | `step1_extract_discharges.py` | Extract daily Q records | 6 rivers, 1936–2025 baseline |
| 2 | `step2_seasonal_gate.py` | Seasonal gate test (Yenisei vs Lena) | 3/3 PASS |
| 3 | `step3_multiriver_panel.py` | Multi-river seasonal panel | Winter Q% + winter SiO2% per river |
| 4 | `step4_loadest_panel.py` | LOADEST 6-term C-Q rating | Daily SiO2 load per river |
| 5 | `step5_reconcile.py` | Four-way flux reconciliation | SiO2/TDN/DOC method-robust |
| 6 | `step6_decoupling.py` | Pre-May decoupling metric | Regulated 25% vs control 11% pre-May SiO2 |
| **7** | `step7_synchrony.py` | Shelf-specific synchrony index | −9.2 pp gap (regulated 22.7% vs control 31.9% in-bloom) |
| **8** | `step8_did.py` | Bootstrap placebo DiD | Yenisei +4.96 pp [+4.21, +5.72] p < 0.0001 |
| 9 | `step9_stoichiometry.py` | Bloom-window Si:DIN | Direction-consistent; dropped (no DOR dose-response) |
| **10** | `step10_window_sensitivity.py` | Bloom-window sweep (49 cells) | 49/49 negative; range −12.2 to −5.6 pp |
| **11** | `step11_dor.py` | DOR dose-response regression | R² = 0.67, ρ = −0.89, p = 0.004 |
| **12** | `step12_dor_x_window.py` | Joint DOR × window robustness | 49/49 negative slopes, median R² = 0.65 |
| 13A | `step13_stoich_and_thermal_vs_dor.py` | Si:DIN vs DOR | NULL — confirms step 9 drop |
| **13B** | `step13_stoich_and_thermal_vs_dor.py` | Winter T vs DOR (thermal mechanism) | R² = 0.78, p < 0.001 |
| 14 | `step14_freshet_vs_dor.py` | Freshet compression vs DOR | Timing metrics work; magnitude null; **dropped from manuscript** |
| **15** | `step15_storage_filling.py` | Yenisei storage-filling trajectory | r = +0.82 across 73 years |

Bold rows are in the manuscript. Steps 9 and 14 were run for completeness but excluded per stated reasons; their scripts and outputs remain in the repo for transparency. See `docs/analysis_summary.md` for the one-page reference table.

---

## Figures

| Figure | Generator | File | In manuscript |
|---|---|---|---|
| 1 | `step6_decoupling.py` | `step6_decoupling.png` | §3.5 |
| 2 | `fig_yenisey_storage_tracking.py` | `fig_yenisey_storage_tracking.png` | §3.10 |

---

## Results outputs

Per-step CSVs and text reports:

```
step3_multiriver_panel.csv             step10_window_sensitivity.csv
step4_loadest_panel.csv                step11_dor.csv
step5_reconcile.csv                    step12_dor_x_window.csv
step6_decoupling.csv                   step13_stoich_vs_dor.csv
step7_synchrony.csv                    step13_thermal_vs_dor.csv
step8_did.csv                          step14_freshet_vs_dor.csv
step9_stoichiometry.csv                step15_storage_filling.csv
                                       step15_storage_filling_summary.csv
```

Plus paired `stepN_<short>_report.txt` files for human-readable summaries of every step.

---

## Manuscript and submission

| File | Content |
|---|---|
| `manuscript.md` | Working source, clean markdown |
| `submission/manuscript_pandoc.md` | Pandoc-flavored copy with LaTeX scaffolding |
| `submission/Shahid_2026_subarctic_dam_nutrient_timing.pdf` | EarthArXiv-ready PDF (20 pages, ~413 KB, CC-BY 4.0) |
| `submission/Shahid_2026_subarctic_dam_nutrient_timing.docx` | Companion DOCX |
| `submission/step6_decoupling.png` | Figure 1 (in-submission copy) |
| `plans/2026-05-23-manuscript-update.md` | Implementation plan for the May 2026 evidence-pyramid update |

To rebuild the PDF and DOCX from source:

```bash
cd submission
pandoc manuscript_pandoc.md -o Shahid_2026_subarctic_dam_nutrient_timing.docx
pandoc manuscript_pandoc.md -o Shahid_2026_subarctic_dam_nutrient_timing.pdf --pdf-engine=xelatex
```

---

## Repository layout

```
paper3_nutrients/
├── README.md                              # this file
├── manuscript.md                          # working markdown source
├── arcticgro_discharge_6rivers.csv        # daily Q, 6 rivers, 1936-2025
├── arcticgro_water_quality.csv            # WQ samples, 6 rivers, 2003-2024
├── parse_arcticgro.py                     # raw HTML → CSV
├── step1_extract_discharges.py            # foundational steps 1-6
├── step2_seasonal_gate.py
├── step3_multiriver_panel.py
├── step4_loadest_panel.py
├── step5_reconcile.py
├── step6_decoupling.py
├── step7_synchrony.py                     # evidence-pyramid steps 7-15
├── step8_did.py
├── step9_stoichiometry.py                 #   (dropped from manuscript)
├── step10_window_sensitivity.py
├── step11_dor.py
├── step12_dor_x_window.py
├── step13_stoich_and_thermal_vs_dor.py
├── step14_freshet_vs_dor.py               #   (dropped from manuscript)
├── step15_storage_filling.py
├── fig_yenisey_storage_tracking.py        # headline figure generator
├── fig_yenisey_storage_tracking.png       # Figure 2
├── step6_decoupling.png                   # Figure 1
├── step*_report.txt                       # human-readable step reports
├── step*.csv                              # per-step result CSVs
├── docs/
│   └── analysis_summary.md                # one-page reference card
├── plans/
│   └── 2026-05-23-manuscript-update.md    # May 2026 update implementation plan
├── scripts/
│   └── fetch_arcticgro.sh                 # raw data fetcher
└── submission/
    ├── manuscript_pandoc.md               # pandoc-flavored manuscript
    ├── Shahid_2026_subarctic_dam_nutrient_timing.pdf
    ├── Shahid_2026_subarctic_dam_nutrient_timing.docx
    └── step6_decoupling.png               # Figure 1 (submission copy)
```

---

## Reproducing all results

```bash
# (Optional) refetch raw ArcticGRO HTML and reparse to CSVs.
# Skip if the committed CSVs are sufficient.
bash scripts/fetch_arcticgro.sh
python parse_arcticgro.py
python step1_extract_discharges.py

# Foundational analyses (steps 2-6) -- produces the baseline silica panel.
python step2_seasonal_gate.py
python step3_multiriver_panel.py
python step4_loadest_panel.py
python step5_reconcile.py
python step6_decoupling.py

# Evidence-pyramid analyses (steps 7-15) -- adds synchrony, DOR
# dose-response, robustness, causal attribution, and the headline figure.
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
```

**Dependencies:** `numpy`, `pandas`, `matplotlib`. Tested on Python 3.12.

Every numerical result and table cell in the manuscript is reproducible from these scripts on the committed CSVs.

---

## Prior art the paper engages

- **Humborg et al. 2006** (*Biogeochemistry*) — Lule vs Kalix, Sweden. Foundational regulated-vs-pristine winter-nutrient comparison.
- **Humborg et al. 1997** (*Nature*) — Iron Gates / Danube Si retention; Black Sea diatom collapse.
- **Guzzi / Nozais et al. 2024** (*Elementa*) — La Grande, James Bay; near-direct single-river precedent.
- **Lee et al. 2023** (*Elementa*) — Hudson Bay synthesis; identifies the regulation-vs-climate attribution as open.
- **Grill et al. 2019** (*Nature*) — Global free-flowing rivers; the DOR framework this paper uses.
- **Nilsson et al. 2005** (*Science*) — Global river fragmentation; introduced DOR.
- **Lehner et al. 2011** (*Frontiers Ecol. Env.*) — GRanD reservoir database.
- **Maavara et al. 2015, 2017, 2020** — Global reservoir N, P, Si, DOC retention.
- **Holmes et al. 2012** (*Estuaries and Coasts*) — Pan-Arctic natural seasonal flux baseline.
- **Ardyna et al. 2014; Tremblay et al. 2015; Hill et al. 2018** — Arctic bloom phenology; basis for the shelf-specific bloom windows.

Full reference list in the manuscript.

---

## Novelty position

The paper does not claim first observation of regulated-river winter-nutrient enhancement — that is Humborg 2006 and Guzzi 2024. The contribution is:

1. **A circum-Arctic synthesis** in a single consistent framework (six rivers spanning Siberia + northern Canada + Alaska).
2. **A continuous dose-response on basin-cumulative DOR**, replacing the binary regulated/control framing of prior work.
3. **A within-river continuous-dose causal trajectory** showing the 73-year Yenisei winter discharge response tracking reservoir-filling year by year — the strongest single causal design available without a synthetic counterfactual.
4. **A complementary thermal signature** (DJFM water T scaling with DOR) pointing to a testable shelf bloom-phenology mechanism.

---

## What this study does not claim

- No teleconnection to the Great Atlantic Sargassum Belt. NADW transit is 500–1000 yr; a post-1970 dam signal cannot reach a 2011 bloom event.
- No direct AMOC consequence is argued here. That is a separate line of work.
- No causal attribution to any specific dam operating regime beyond the regulated-vs-unregulated contrast and the DOR dose-response.
- The shelf-scale bloom-phenology shift implied by the thermal signature (step 13B) is flagged as a hypothesis testable with satellite ice-retreat data, not demonstrated here.

---

## Data source and citation

Primary data are from the Arctic Great Rivers Observatory (ArcticGRO):

> The Arctic Great Rivers Observatory. 2024. Water Quality Dataset. https://www.arcticgreatrivers.org/data
>
> The Arctic Great Rivers Observatory. 2024. Discharge Dataset. https://www.arcticgreatrivers.org/data

Discharge combines gauge records from Roshydromet (Eurasian rivers), Water Survey of Canada (Mackenzie), and USGS (Yukon). Data license: free to use with attribution per ArcticGRO terms.

Reservoir storage values from the GRanD database (Lehner et al. 2011) cross-checked against ICOLD entries.

---

## AI use disclosure

Generative AI tools assisted with literature triage, code scaffolding, and drafting. All scientific hypotheses, design choices, interpretations, and conclusions are the author's. All quantitative results were generated by executable code in this repository and are reproducible from the raw ArcticGRO data.

## License

- **Manuscript** (`manuscript.md`, `submission/manuscript_pandoc.md`, `submission/*.pdf`, `submission/*.docx`): CC-BY 4.0.
- **Code** (Python scripts, figure generators): MIT.
- **Data**: ArcticGRO terms (attribution required).

## Author

Ali Bin Shahid — PSKL Water for All, Islamabad, Pakistan
ORCID: 0009-0003-9709-4241
Correspondence: ab.itzhaq@gmail.com
