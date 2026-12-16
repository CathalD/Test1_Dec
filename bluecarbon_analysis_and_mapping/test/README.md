# Test data - start here

This folder runs the whole analysis on **simulated** data, so you can learn every step
before you use your own cores. The full walkthrough is in the [main README](../README.md).

1. Open `test.Rproj` in RStudio
2. Run `renv::restore()` once, to install the same packages we used
3. Open `run_analysis.R` and run Step 1, then work through the Parts in order

The carbon maps for ArcGIS or QGIS are saved in `outputs/maps`, one geopackage for each model.

## Where the test data comes from

| File | Source |
|---|---|
| `data/field/carbondata.xlsx` | 12 simulated cores in two zones (the zones are the "sites"), from the [workshop dataset](https://github.com/CathalD/BlueCarbon_Community_Carbon_Analysis_Mapping) |
| `data/boundary/aoi.geojson` | The workshop study area |
| `data/covariates/alphaearth_*` | Real AlphaEarth layers for the study area, in six tiles read together through the `.vrt` file |
| `data/covariates/elevation_m.tif`, `ndvi.tif`, `sentinel1_vh_db.tif` | **Fake** layers with realistic values. They have no real link to the carbon |
| `data/reference/` | The Janousek et al. (2025) tables, the same as in the Chemainus folder |

`make_test_data.R` shows exactly how each file was made.

## Settings that differ from Chemainus

The test area is about 14 x 11 km, much bigger than Chemainus, so `run_analysis.R` uses
250 m map cells and a coarser mesh (triangles of 500 m inside and 2000 m outside).
