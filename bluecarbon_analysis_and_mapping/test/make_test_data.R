# Make the test data

# The test data lets anyone run the whole analysis without the Chemainus data
# Run this from the test folder. It writes the files in test/data

# Where the test data comes from:
# - Cores, boundary and AlphaEarth: the simulated workshop dataset
#   https://github.com/CathalD/BlueCarbon_Community_Carbon_Analysis_Mapping
#   12 cores in two zones, with bulk density and carbon simulated with seed 42
# - Elevation, NDVI and Sentinel-1 VH: FAKE layers made below, with reasonable values
#   for a tidal marsh. They are smooth made-up surfaces and have no link to the carbon

# You only need to run this once. The files it makes are already in the project

library(readxl)
library(writexl)
library(dplyr)
library(terra)

# Where the workshop folder is on your computer (a copy of the GitHub repository above)
workshop_folder <- "~/Desktop/Community_BlueCarbon_Analysis_Mapping_Workshop"
workshop_workbook <- file.path(workshop_folder, "data/field/blue_carbon_field_cores.xlsm")



# Step 1 - The field workbook, in the same layout as the Chemainus workbook ------

core_log <- read_excel(workshop_workbook, sheet = "2. Core Log", skip = 3, col_types = "text") |>
  filter(!is.na(`Core ID`))

sediment <- read_excel(workshop_workbook, sheet = "3. Sediment Data", skip = 3, col_types = "text") |>
  filter(!is.na(`Core ID`))

# The workshop cores all share one site, so we use the two zones as the two sites
core_log$site <- paste0("TEST_", gsub("Zone ", "Z", core_log$`Sampling zone`))

# Core Log
# Part 1 works out compaction as (inserted - inner corer depth) / adjusted core length
# The workshop records inserted and recovered length, so:
#   inner corer depth = recovered length, and adjusted core length = inserted length
# which gives compaction = (inserted - recovered) / inserted, the workshop's own definition
test_cores <- data.frame(
  `Core ID` = core_log$`Core ID`,
  `Site ID` = core_log$site,
  Latitude = as.numeric(core_log$Latitude),
  Longitude = as.numeric(core_log$Longitude),
  `Sampling zone` = core_log$`Sampling zone`,
  `Inserted length (cm)` = as.numeric(core_log$`Inserted length (cm)`),
  `Inner corer depth (cm)` = as.numeric(core_log$`Recovered length (cm)`),
  `Adjusted Core length` = as.numeric(core_log$`Inserted length (cm)`),
  check.names = FALSE
)

# Sample Data
# Part 1 corrects the depths for compaction itself, so we give it the recovered (squashed) depths
# The workshop bulk density is measured on the recovered slice, like the Chemainus data
test_sections <- data.frame(
  `Section ID` = sediment$`Section ID`,
  `Core ID` = sediment$`Core ID`,
  `Site ID` = core_log$site[match(sediment$`Core ID`, core_log$`Core ID`)],
  `Top depth (cm)` = as.numeric(sediment$`Recovered top (cm)`),
  `Bottom depth (cm)` = as.numeric(sediment$`Recovered bottom (cm)`),
  `Bulk density (g/cm³)` = as.numeric(sediment$`Bulk density (g/cm³)`),
  `Total carbon (%)` = as.numeric(sediment$`Organic carbon used (%)`),
  check.names = FALSE
)

# Field Data - one row per site, at the middle of its cores
test_sites <- test_cores |>
  group_by(`Site ID`) |>
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude), Strata = first(`Sampling zone`))

# Part 1 skips the first two rows of each sheet, so we put a title and a blank row on top
add_title <- function(table, title) {
  top <- as.data.frame(matrix(NA, nrow = 2, ncol = ncol(table)))
  top[1, 1] <- title
  names(top) <- names(table)
  header <- as.data.frame(t(names(table)))
  names(header) <- names(table)
  rbind(top, header, mutate(table, across(everything(), as.character)))
}

write_xlsx(
  list(
    `Field Data` = add_title(test_sites, "Test sites (simulated workshop data)"),
    `Core Log` = add_title(test_cores, "Test cores (simulated workshop data)"),
    `Sample Data` = add_title(test_sections, "Test sections (simulated workshop data)")
  ),
  "data/field/carbondata.xlsx",
  col_names = FALSE
)



# Step 2 - The boundary ------

file.copy(file.path(workshop_folder, "data/boundary/aoi.geojson"), "data/boundary/aoi.geojson", overwrite = TRUE)



# Step 3 - AlphaEarth ------

# Earth Engine split the AlphaEarth export into six tiles. Together they are too big for one
# GitHub file, so we keep the six tiles and add a small .vrt file that reads them as one raster
tiles <- list.files(file.path(workshop_folder, "data/covariate_transfer"), pattern = "alphaearth_2024_aoi-r.*tif$", full.names = TRUE)
test_tiles <- file.path("data/covariates", basename(tiles))
file.copy(tiles, test_tiles, overwrite = TRUE)

alphaearth <- vrt(test_tiles, "data/covariates/alphaearth_2024_aoi.vrt", overwrite = TRUE)

file.copy(file.path(workshop_folder, "data/covariate_transfer/alphaearth_2024_local_cores.csv"),
          "data/covariates/alphaearth_2024_local_cores.csv", overwrite = TRUE)



# Step 4 - FAKE elevation, NDVI and VH layers ------

# On the same 10 m grid as AlphaEarth, and blank wherever AlphaEarth is blank
set.seed(42)
template <- alphaearth[[1]]
x <- init(template, "x")
y <- init(template, "y")
x01 <- (x - xmin(template)) / (xmax(template) - xmin(template))
y01 <- (y - ymin(template)) / (ymax(template) - ymin(template))
phase <- runif(6)

# Elevation (m): low near the water, rising inland, with gentle bumps. Mostly 0 to 3 m
elevation_m <- 0.3 + 2.2 * y01 + 0.4 * sin(2 * pi * (1.5 * x01 + phase[1])) * cos(2 * pi * (1.2 * y01 + phase[2]))
elevation_m <- clamp(elevation_m, -0.5, 5)

# NDVI: bare mud on low ground, greener marsh higher up. Mostly 0.15 to 0.8
ndvi <- 0.15 + 0.6 / (1 + exp(-2 * (elevation_m - 1.2))) + 0.08 * sin(2 * pi * (2 * x01 + phase[3]))
ndvi <- clamp(ndvi, -0.2, 0.95)

# Sentinel-1 VH (dB): more plants scatter more radar back. Mostly -24 to -14 dB
sentinel1_vh_db <- -24 + 9 * ndvi + 1.5 * sin(2 * pi * (1.3 * y01 + phase[4])) * sin(2 * pi * (1.7 * x01 + phase[5]))
sentinel1_vh_db <- clamp(sentinel1_vh_db, -35, -8)

fake_layers <- list(elevation_m = elevation_m, ndvi = ndvi, sentinel1_vh_db = sentinel1_vh_db)

for (name in names(fake_layers)) {
  layer <- mask(fake_layers[[name]], template)
  names(layer) <- name
  writeRaster(layer, paste0("data/covariates/", name, ".tif"), overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
}

# The covariate values at the test cores, in the same columns as the Chemainus file
core_points <- vect(test_cores, geom = c("Longitude", "Latitude"), crs = "EPSG:4326") |>
  project(crs(template))

test_predictors <- data.frame(
  `Core ID` = test_cores$`Core ID`,
  Latitude = test_cores$Latitude,
  Longitude = test_cores$Longitude,
  elevation_m = extract(rast("data/covariates/elevation_m.tif"), core_points, ID = FALSE)[, 1],
  elevation_source = 0, # 0 = fake
  ndvi = extract(rast("data/covariates/ndvi.tif"), core_points, ID = FALSE)[, 1],
  sentinel1_vh_db = extract(rast("data/covariates/sentinel1_vh_db.tif"), core_points, ID = FALSE)[, 1],
  check.names = FALSE
)

print(test_predictors)
write.csv(test_predictors, "data/covariates/coastal_predictors_2024_fieldpoints.csv", row.names = FALSE)
