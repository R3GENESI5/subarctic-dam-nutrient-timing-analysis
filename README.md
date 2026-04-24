# Subarctic Dam Nutrient Timing

**Working hypothesis.** Hydroelectric regulation of subarctic rivers has shifted the
seasonal delivery of dissolved nutrients (NO₃, NH₄, TDN, SiO₂, DOC) from the natural
spring freshet into winter, when receiving shelf seas are ice-covered, the mixed layer
is deep, light is absent, and biological uptake is suppressed. The consequence is a
seasonal decoupling of nutrient supply from biological demand across the circum-Arctic.

This repository holds the observational test of that hypothesis using the
Arctic Great Rivers Observatory (ArcticGRO) record.

## What we are testing

| Claim | Target paper | Status |
|---|---|---|
| **(a)** Regulated subarctic rivers deliver a materially larger fraction of annual nutrient load in winter than unregulated controls | This paper | **Gated: 3/3 PASS** on Yenisey vs Lena (see `step2_gate_report.txt`) |
| (b) The winter-delivered nutrient fraction is lost to or uncoupled from the spring bloom via under-ice stratification and advection | Subsequent paper | Scoped, not tested here |
| (c) Downstream productivity and community-composition consequences on subpolar shelves | Subsequent paper | Scoped, not tested here |

The current repository covers claim (a) only. Claims (b) and (c) are retained as
motivation in the discussion but are explicitly out of scope for quantitative testing.

## Headline result from the cheap-gate

**Natural experiment: Yenisey (regulated; Krasnoyarsk 1967, Sayano-Shushenskoye 1978)
vs Lena (unregulated control).**

Water-flow test (1936–2025 daily discharge):

| River | Pre-1967 winter Q fraction | Post-1978 winter Q fraction | Shift |
|---|---|---|---|
| Yenisey | 8.4% | 15.2% | **+6.8 pp** |
| Lena (control) | 4.3% | 6.2% | +1.9 pp |

The 4.9 pp regulation-driven excess — Yenisey shift minus the climate-driven baseline
change seen on Lena — is 3.5× larger than the natural trend.

Nutrient flux test (ArcticGRO 2003–2021; mean seasonal concentration × seasonal
discharge volume):

| Parameter | Yenisey winter fraction | Lena winter fraction | Δ |
|---|---|---|---|
| NO₃ | 39.3% | 18.7% | +20.6 pp |
| NH₄ | 19.2% | 8.5% | +10.7 pp |
| TDN | 17.3% | 7.1% | +10.2 pp |
| SiO₂ | 18.9% | 8.9% | +10.0 pp |
| DOC | 8.3% | 4.9% | +3.4 pp |

Four of five parameters clear the 15% winter-delivery threshold on the Yenisey; DOC
alone is weaker, consistent with in-reservoir DOC processing documented globally in
Maavara et al. 2017.

## Proposed paper plan

**Target:** a concise, observational synthesis paper. 4500–5500 words, 4–5 figures.

**Timeline:** 10–12 weeks from commit to submission.

| Week | Phase | Deliverable |
|---|---|---|
| 1 | Extend treated-river panel: Ob, Mackenzie, Nelson, La Grande. ECCC LT monitoring + BaySys | Multi-river clean dataset |
| 2 | Extend controls: Kolyma (lightly regulated), Yukon (partial). Evaluate as secondary controls | Control-panel justification |
| 3 | Replace seasonal-mean concentration × seasonal-Q with concentration–discharge rating via LOADEST/LOADFLEX (Runkel 2004; Holmes 2012) | Proper annual flux estimates |
| 4 | Pre-regulation baseline for Yenisey (Gordeev compilations, Russian literature) and La Grande (Messier 1986, Ingram & Larouche 1987) | Historical-baseline figure |
| 5 | Quantify under-ice mixed-layer depth and light-availability windows from PANGAEA/World Ocean Atlas for each receiving shelf. Compute winter-delivered N accessibility to the subsequent spring bloom | Biological-loss figure |
| 6 | Draft manuscript (introduction, methods, results) | Internal draft |
| 7 | Draft discussion + limitations. Engage Guzzi/Nozais 2024, Humborg 2006, Lee 2023 as directly adjacent prior work | Clean draft |
| 8 | Internal review + revisions | Reviewed draft |
| 9 | External read (candidate: Stadnyk or Tank lab) | Revisions |
| 10–12 | Preprint to ESSOAr; submit to *Elementa* or *Global Biogeochemical Cycles* | Submission |

### Prior art we must engage

- **Humborg et al. 2006** (*Biogeochemistry*) — Lule vs Kalix, Sweden. Winter fraction 2–3× higher in the regulated Lule. Foundational.
- **Humborg et al. 1997** (*Nature*) — Iron Gates / Danube Si retention; Black Sea diatom collapse.
- **Guzzi / Nozais et al. 2024** (*Elementa*) — La Grande, James Bay. 82% annual NOx, 71% PO₄, 68% Si delivered in winter. Near-direct single-river precedent for claim (a).
- **Lee et al. 2023** (*Elementa*) — Hudson Bay synthesis; explicitly identifies the regulation-vs-climate attribution as open.
- **Maavara et al. 2015, 2017, 2020** — Global reservoir N, P, Si, DOC retention.
- **Holmes et al. 2012** (*Estuaries and Coasts*) — Pan-Arctic natural seasonal flux baseline.
- **Randelhoff et al. 2020** (*Phil. Trans. R. Soc. A*) — Atlantic-Arctic nitrate seasonal cycle under light limitation.

### Novelty position

This is not the first observation of regulated-river winter-nutrient enhancement —
Humborg 2006 did it for Sweden, Guzzi 2024 did it for La Grande. The paper's claim
is the **circum-subarctic synthesis** (Siberia + Fennoscandia + northern Canada in a
single panel) plus a **rigorous quantification of the biological-loss argument** that
prior single-system papers have only gestured at.

### What the paper explicitly does not claim

- No teleconnection to the Great Atlantic Sargassum Belt. NADW transit is 500–1000 yr;
  a post-1970 dam signal cannot reach a 2011 bloom event. The Jung et al. 2025
  (*Nature Geoscience*) reframing of GASB as equatorially-sourced eliminates the need
  for any remote high-latitude pathway.
- No direct AMOC consequence is argued here. That is a separate line of work
  (see Shahid 2026 on the haline channel).
- No causal attribution to any specific dam operational regime beyond the
  regulated-vs-unregulated contrast.

## Repository contents

| File | Purpose |
|---|---|
| `parse_arcticgro.py` | Extract water-quality dataset from the ArcticGRO HTMLWidgets JSON |
| `step1_extract_discharges.py` | Extract the six primary-river daily discharge time series |
| `step2_seasonal_gate.py` | Compute seasonal discharge and flux fractions; run the decision gate |
| `arcticgro_water_quality.csv` | Cleaned water-quality data, 19,617 rows, 6 rivers, 28 parameters, 2003–2021 |
| `arcticgro_discharge_6rivers.csv` | Daily discharge, 6 rivers, 1936–2026 |
| `discharge_seasonal_fractions.csv` | Seasonal-fraction breakdown per river × water year |
| `nutrient_flux_fractions.csv` | Yenisey vs Lena seasonal nutrient flux fractions |
| `step2_gate_report.txt` | Full decision-gate output |
| `scripts/fetch_arcticgro.sh` | Re-fetch the source HTML pages (required before running `parse_arcticgro.py` and `step1_extract_discharges.py`) |

## Reproducing the result

```bash
# Raw source HTML (ignored by git; re-fetched on demand)
bash scripts/fetch_arcticgro.sh

# Parse → tracked CSVs
python parse_arcticgro.py
python step1_extract_discharges.py

# Run the gate
python step2_seasonal_gate.py
```

Python dependencies: `pandas`, `numpy`. Tested on Python 3.12.

## Data source and citation

The primary data source is the Arctic Great Rivers Observatory (ArcticGRO).

> The Arctic Great Rivers Observatory. 2024. Water Quality Dataset.
> https://www.arcticgreatrivers.org/data
>
> The Arctic Great Rivers Observatory. 2024. Discharge Dataset.
> https://www.arcticgreatrivers.org/data

Discharge data in the ArcticGRO portal combines gauge records from the Russian
Federal Service for Hydrometeorology and Environmental Monitoring (Roshydromet) for
the Eurasian rivers, Water Survey of Canada for the Mackenzie, and USGS for the Yukon.

Data license: free to use with attribution, per ArcticGRO terms.

## AI use disclosure

Generative AI tools were used to assist with literature triage, code scaffolding, and
preliminary data exploration during the development of this work. All scientific
hypotheses, design choices, interpretations, and conclusions are the author's. All
results were generated by executable code contained in this repository and are fully
reproducible from the raw ArcticGRO data.

## License

Code: MIT. Data: see ArcticGRO terms (attribution required).

## Author

Ali Bin Shahid — PSKL Water for All.
