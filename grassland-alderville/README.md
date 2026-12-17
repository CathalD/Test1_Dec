# Alderville grassland soil carbon (restoration chronosequence)

Alderville First Nation, Ontario: Black Oak Savanna (BOS) and Pemadash (PEM)
prairie restoration. Strata are years since restoration (0_5, 5_10, 10_15, 15_20)
plus never-tilled Remnant prairie.

> **This is TEST data.** The sampling design is real (from the field KML), but every
> SOC and bulk density value is simulated. Every row of the field sheets says so in its
> `data_status` column (`TEST - simulated`), and every map, table and plot title carries
> that label. Do not report these numbers.

1. Open `grassland-alderville.Rproj` in RStudio
2. Run `renv::restore()` once, to install the same packages we used (R 4.6.0)
3. Open `run_analysis.R` and run Step 1, then work through the Parts in order

## Where the test data comes from

| File | Source |
|---|---|
| `data/field/source/Alderville_CarbonProject_SamplingSites.kml` | **Real** field sampling design: 14 cores and 24 composite plots |
| `data/field/source/core_locations_kml_original.csv` | **Real** site positions read from the KML |
| `data/field/source/core_samples_kml_TEST_simulated.csv` | **Simulated** SOC and bulk density for the KML sites (`scripts/build_field_data_from_kml.py`, seed 42) |
| `data/field/alderville_TEST_site_locations.csv` | All 48 sites: the KML sites plus 10 **added** sites so every area x age bin has 3 cores and 2 composites (`site_source = added_fill`) |
| `data/field/alderville_TEST_simulated_samples.csv` | Depth profiles for all 48 sites: the simulated KML rows plus **simulated** rows for the added sites (seed 2027) |
| `data/field/composite_corners.csv` | The 4 corner sub-samples bulked into each 20 x 20 m composite plot |
| `data/field/sampling_design.geojson` | Cores as points, composites as plot squares |
| `data/boundary/Alderville_Restoration.geojson` | **Real** restoration polygons (`Title` = unit, `Restoratio` = age bin) |
| `data/prior/mcmaster_soc_alderville_250m.tif` | **Real** McMaster/WWF-Canada v3.0 soil carbon, cropped (0-100 cm, its uncertainty, 0-30 cm; kg C/m²) |
| `data/prior/site_prior_mcmaster.csv` | McMaster values at each site |

`scripts/01_build_sampling_design.py` writes the two `alderville_TEST_*` sheets and the label.
When real lab results arrive, put them in new sheets with `data_status` set to what they are
(e.g. `lab results 2027`), and point `field_samples_file` and `site_locations_file` in Step 1 of
`run_analysis.R` at them. Part 1 stops if one dataset mixes two labels.

## The analysis

| Script | What it does | Outputs |
|---|---|---|
| `Part1_Stocks.R` | Stock 0-30 and 0-100 cm at each site; summary by area x age; paired core vs composite | `outputs/part1_stocks/` |
| `Part2A_Grid.R` | 20 m grid over the polygons (UTM 17N), McMaster value on every cell and site | `outputs/part2a_grid/` |
| `Part2B_PriorComparison.R` | 12 models (prior none / offset / covariate x age x spatial field): AICc and leave-one-location-out RMSE | `outputs/part2b_prior_comparison/` |
| `Part2C_PriorUpdate.R` | Picks a model (`choose_model()`), fits it in inlabru and sdmTMB, maps it, totals per area x age with intervals | `outputs/part2c_prior_update/`, `outputs/maps/` |

Unlike the estuary, the 0-30 and 0-100 cm totals are modelled directly (not 0-15, 15-30, ...),
because the McMaster prior is only made for those two depths. Each depth chooses its own model;
Step 4 of `run_analysis.R` puts the totals side by side and checks that 0-30 cm never holds more than 0-100 cm.

Run a Part on its own only for its default depth (100 cm). For 0-30 cm, go through
`run_analysis.R`, or set `use_run_settings <- TRUE` and every setting first.

### The maps, ready for ArcGIS or QGIS

| File | Model |
|---|---|
| `outputs/maps/mcmaster_prior/mcmaster_prior_stock.gpkg` | The McMaster map on our 20 m grid (the starting point) |
| `outputs/maps/inlabru_with_prior/inlabru_with_prior_stock.gpkg` | inlabru: McMaster updated with our sites |
| `outputs/maps/sdmTMB_with_prior/sdmTMB_with_prior_stock.gpkg` | sdmTMB: the same model, as a check |

Each geopackage has a layer for each depth, `stock_0_30` and `stock_0_100`.
Every cell has `stock_pred` (median for inlabru, mean for sdmTMB) and `stock_lower` / `stock_upper`
(the 95% range), in kg C/m², plus `data_status`. A cell with no McMaster value gets no prediction.
The maps are in WGS 84 / UTM zone 17N (EPSG:32617). In ArcGIS Pro, drag the `.gpkg` into the map and pick the layer.

## Rebuild the data

```bash
python3 scripts/01_build_sampling_design.py
/usr/local/bin/Rscript scripts/02_map_sampling_design.R
/usr/local/bin/Rscript scripts/03_extract_mcmaster_prior.R   # reads ~/Desktop/Carbon_Resources
```

Design rule: at least 3 cores and 2 composites in every area x age bin. Bins below
that get sites added at random inside the bin's polygons, at least 30 m from every other
site (`site_source = added_fill`, IDs `*-RAnn` and `*-COMP_A_nnn`).

The Homebrew R (`/opt/homebrew/bin/Rscript`) cannot load `sf` right now: its `s2` package
was built against an older `abseil`. The CRAN R at `/usr/local/bin/Rscript` works.

`PLAN.md` holds the analysis plan and the decisions behind it.
