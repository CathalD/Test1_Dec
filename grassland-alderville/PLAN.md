# Alderville grassland — analysis plan (draft, 2026-12-16)

Repeats the Chemainus estuary workflow (`../Carbon_ChemainusEstuary`), with the
McMaster/WWF-Canada 250 m soil carbon map (v3.0) as the prior in place of the
AlphaEarth + reference-core prior of Part 2.5.

> Field SOC/BD values are TEST data (simulated, `data_status = "TEST - simulated"`) until lab data arrive.

## Analytical state

| | |
|---|---|
| **Question** | How much soil organic carbon do the Alderville prairies hold, and how does it change with years since restoration? |
| **Estimand** | SOC stock (kg C/m²) for 0–30 and 0–100 cm: (a) the mean for each area x age bin, (b) a map over the restoration polygons |
| **Spatial unit** | Sites: cores (point) and composites (20 x 20 m plot). Prior: 250 m cells in lon/lat. Model grid: UTM 17N (EPSG:32617), cell size to decide |
| **Data & roles** | Field cores and composites = observed response. McMaster 0–30 / 0–100 cm = prior mean. McMaster uncertainty = prior spread. Polygons = strata and the area to map. NPDB profiles within 50 km = optional independent check of the prior (not training) |
| **Method** | As the estuary: Part 1 summaries, then inlabru / sdmTMB with log(stock) = prior term + age-bin effect + spatial field + noise |
| **Output** | Per-bin table with intervals, stock map, model comparison table |
| **Uncertainty** | Posterior / standard error from the spatial model, with prior uncertainty carried in |
| **Not in scope yet** | New covariates (AlphaEarth, terrain), ML models, the Pemadash vs BOS contrast as a separate question |

## What the prior looks like here (from `scripts/03_extract_mcmaster_prior.R`)

- 34 McMaster cells touch the polygons; the 48 sites fall in only **18 cells**.
  One cell (279) holds sites from both the 0–5 and 5–10 yr bins.
- Area-weighted prior 0–100 cm: BOS 10.7–15.8 kg C/m², Pemadash 21.5 kg C/m².
- The prior is **lowest in Remnant** (10.7) of all BOS bins. The map has no
  restoration history in it, so the age trend has to come from the field data.
- Two Pemadash cells at the west edge (sites PEM-COMP_U_000 and _003) have very high
  prior and uncertainty (34–39 kg C/m², SD 52–67), probably wet or shoreline
  cells. Check them on imagery.

## Steps, mapped to the estuary scripts

| Estuary | Alderville | Change |
|---|---|---|
| Part 1 aspatial | Same: harmonise to 0–15/15–30/30–60/60–100 cm, stock per bin | Cores (5 cm layers) are harmonised; composites are already at those depths. Report cores and composites side by side first |
| Part 1 CompareReferenceData | Optional: McMaster vs 43 NPDB profiles within 50 km | Tests the prior locally before we trust it |
| Part 2.1 grid | UTM 17N grid over the polygons | Cell size to decide (10 m or 20 m to match composites) |
| Part 2.2 covariates | Skip for now | The prior and age bin stand in |
| Part 2.4 inlabru / sdmTMB | Same model, plus an age-bin fixed effect | |
| Part 2.5 prior | McMaster replaces Stage 1 (no reference-core model needed) | Stage 2 the same: update with our sites |
| Part 2.6 comparison | Compare no prior / prior as offset / prior as covariate, each with and without age bin | Same scores: AICc, WAIC, held-out RMSE |
| run_analysis.R | Per depth | McMaster has 0–30 and 0–100 cm only (see decision 1) |

The Part names above are the estuary's old ones. As built, Alderville runs `Part1_Stocks.R`, `Part2A_Grid.R`,
`Part2B_PriorComparison.R` (the comparison) and `Part2C_PriorUpdate.R` (the update and maps). See the README.

## Decisions needed

1. **Depth.** The estuary modelled each interval and summed. McMaster only gives
   0–30 and 0–100 cm. Recommend: model 0–30 and 0–100 cm stocks directly, so the
   prior and the data describe the same quantity.
2. **How the prior enters.** (A) Offset: trust McMaster's level and only model the
   difference. (B) Covariate: estimate a slope, so the data can scale it. With 18
   distinct prior values the slope in (B) will be poorly constrained. Recommend
   fitting both in Part 2.6 and letting the scores decide.
3. **Cores vs composites.** A composite averages 400 m², so it should scatter less
   than a single core. Simplest: a separate noise term per sample type. Or pool
   them for now and compare the paired P sites first.
4. **Grid cell size** for the output map.
