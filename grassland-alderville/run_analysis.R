# Run the Alderville grassland carbon analysis

# Step 1 - Set everything up here
# Step 2 - Choose which scripts to run
# Step 3 - Run them, one reporting depth at a time (0-30 cm, then 0-100 cm)
# Step 4 - Put the depths together, and check them

# Unlike the estuary, we model the 0-30 and 0-100 cm totals directly,
# because the McMaster prior is only made for those two depths

# Each Part script still works on its own. When it is run from here,
# it uses these settings instead of the ones written at its top

# THE DATA ARE TEST DATA FOR NOW: the soil values are simulated (see the README)
# Every map and table carries the data_status label from the field sheet

# The Parts, in order
# Part 1  - Carbon stocks at each site, 0-30 and 0-100 cm
# Part 2A - The prediction grid, with the McMaster prior on every cell and site
# Part 2B - How should the McMaster map enter the model? Scores for every model
# Part 2C - Update the McMaster prior with our sites, and map it



# Step 1 - Settings ------------------------------

use_run_settings <- TRUE

# Our data. To use real lab results, point field_samples_file and site_locations_file
# at the new sheets, with data_status set to say what they are
field_samples_file <- "data/field/alderville_TEST_simulated_samples.csv"
site_locations_file <- "data/field/alderville_TEST_site_locations.csv"
boundary_file <- "data/boundary/Alderville_Restoration.geojson"     # restoration polygons
prior_file <- "data/prior/mcmaster_soc_alderville_250m.tif"         # McMaster/WWF-Canada v3.0, cropped

# Projection - WGS 84 / UTM zone 17N, in metres
analysis_crs <- 32617

# Size of each map cell (metres). 20 m matches the composite plots
cell_size_m <- 20

# The reporting depths (cm from the surface)
depth_bottoms <- c(30, 100)

# The mesh for sdmTMB and inlabru (metres)
aoi_buffer_m <- 200
mesh_max_edge <- c(100, 400)
mesh_offset <- c(100, 500)
mesh_cutoff <- 20

# The priors for the spatial field (used in Part 2C)
prior_range_m <- 200             # 5% chance the range is under this
prior_sigma <- 1                 # 5% chance the field SD is over this (log scale)
prior_probability <- 0.05

# Prediction draws for inlabru, and the random seed so results repeat
n_samples <- 500
seed <- 42L



# Step 2 - Choose which scripts to run ------------------------------

run_part1 <- TRUE        # stocks at each site
run_part2a <- TRUE       # prediction grid, with the McMaster prior attached
run_part2b <- TRUE       # how the prior should enter: scores for every model (a few minutes per depth)
run_part2c <- TRUE       # update the prior with our sites and map it



# Step 3 - Run ------------------------------

if (run_part1) source("Part1_Stocks.R")
if (run_part2a) source("Part2A_Grid.R")

for (depth_bottom in depth_bottoms) {
  print(paste0("Running 0-", depth_bottom, " cm"))
  if (run_part2b) source("Part2B_PriorComparison.R")
  if (run_part2c) source("Part2C_PriorUpdate.R")
}



# Step 4 - Put the depths together ------------------------------

# Each depth picks its own model in Part 2C, so the two depths can use different models
# The maps are already in outputs/maps, one geopackage per model with a layer for each depth
# Here we put the totals side by side in one table, and check that the two depths agree

library(sf)
library(dplyr)
library(readr)

# The table: every area x restoration age, both depths, and the model behind each
bin_tables <- lapply(depth_bottoms, function(bottom) {
  read.csv(paste0("outputs/part2c_prior_update/bin_totals_0_", bottom, ".csv")) |>
    mutate(depth = paste0("0-", bottom, " cm"))
})
combined_table <- bind_rows(bin_tables) |>
  select(depth, model, area, stratum, area_ha, mean_stock_kg_m2, mean_lower, mean_upper,
         total_t_C, total_lower, total_upper, data_status)
print(as.data.frame(combined_table), digits = 3)
write_csv(combined_table, "outputs/part2c_prior_update/bin_totals_all_depths.csv")

# The check: 0-30 cm is part of 0-100 cm, so it can never hold more carbon
# The two depths were fitted apart, so this is not built in. Any cell that breaks it needs a look
# The cells are in the same order in every layer, so we can compare them row by row
inlabru_file <- "outputs/maps/inlabru_with_prior/inlabru_with_prior_stock.gpkg"
top_30 <- st_read(inlabru_file, layer = "stock_0_30", quiet = TRUE)
top_100 <- st_read(inlabru_file, layer = "stock_0_100", quiet = TRUE)
stopifnot(identical(top_30$cell_id, top_100$cell_id))

too_high <- top_30$stock_pred > top_100$stock_pred
print(paste(sum(too_high, na.rm = TRUE), "of", nrow(top_30), "cells have more carbon in 0-30 cm than in 0-100 cm"))
print(paste("Share of the 0-100 cm stock that is in the top 30 cm:",
            round(median(top_30$stock_pred / top_100$stock_pred, na.rm = TRUE), 2)))
