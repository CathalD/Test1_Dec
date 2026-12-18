# Chemainus Estuary

The real analysis: 12 sediment cores from four sites in the Chemainus Estuary, British Columbia.
The steps are the same as in the [test folder](../test/), which the [main README](../README.md) walks through.

1. Open `chemainus.Rproj` in RStudio
2. Run `renv::restore()` once, to install the same packages we used
3. Open `run_analysis.R` and run Step 1, then work through the Parts in order

The carbon maps for ArcGIS or QGIS are saved in `outputs/maps`, one geopackage for each model.

`docs/math_lesson.html` is a longer lesson on the maths behind every Part, with the Chemainus numbers.

## Part 3 - The sediment record, dating and carbon accumulation

- `Part3A_SedimentStructure.R` - bulk density, carbon, nitrogen and C:N down every core: the 3-D record (x, y, depth)
- `Part3B_Chronology.R` - Pb-210 ages with the CRS model, uncertainty by Monte Carlo, Cs-137 as a check
- `Part3C_CarbonAccumulation.R` - carbon accumulation rates since 1980, over the last 100 years and over the whole dated record

**The radionuclide data is SIMULATED for now** (`data/dating/SIMULATED_*`, made by `make_fake_dating_data.R`).
Replace it with the lab results, in the same columns, and change `dating_file` in `run_analysis.R`.

## Part 4 - Figures for technical and community reports

- `Part4A_TechnicalFigures.R` -> `outputs/part4a_technical_figures`: stock by zone and depth (ANOVA, Tukey groups), profiles, stock maps (0-30 cm and the four layers), the core panel, accumulation by zone and period, how accumulation builds the stock, the interactive 3-D block (`12_carbon_3d_block.html`) and the ArcGIS Pro voxel file (`13_carbon_voxel_arcgis_SIMULATED.nc`)
- `Part4B_CommunityFigures.R` -> `outputs/part4b_community_figures`: carbon in 1 m of mud, heavy vs light mud, the carbon map, and the mud history book. The headline numbers for the text are in `carbon_numbers_for_text.csv`

The figures have no titles or captions: the file names say what they are.
File names ending in `_SIMULATED` use the simulated dating data: re-run Part 4 when the lab results arrive.
The maps cover the whole study boundary for now, upland included, until a habitat mask is added.

Extra packages: `install.packages(c("plotly", "htmlwidgets", "ncdf4"))`, then `renv::snapshot()`.

ArcGIS Pro (3.x): open a Local Scene in WGS 84 / UTM zone 10N, then Map > Add Data > Add Multidimensional Voxel Layer, and pick the .nc file. Set the vertical exaggeration to about 200-500.

