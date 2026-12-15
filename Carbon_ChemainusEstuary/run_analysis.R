# Run the Chemainus carbon analysis

# Step 1 - Set everything up here
# Step 2 - Choose which scripts to run
# Step 3 - Run them, one depth interval at a time
# Step 4 - Add the intervals together to get 0-30, 0-50 and 0-100 cm

# Each Part script still works on its own. When it is run from here,
# it uses these settings instead of the ones written at its top



# Step 1 - Settings ------------------------------

# This tells each script to use the settings below
use_run_settings <- TRUE

# Projection - WGS 84 / UTM zone 10N, in metres
analysis_crs <- 32610

# Size of each map cell (metres). Part 2.1 builds the grid, so run it after changing this
cell_size_m <- 100

# The depth intervals to model (cm). Part 1 calculates all four
# Each interval is modelled on its own, then Step 4 adds them together
depth_tops <- c(0, 15, 30, 50)
depth_bottoms <- c(15, 30, 50, 100)

# The mesh for inlabru and sdmTMB (metres)
aoi_buffer_m <- 400              # how far the mesh reaches past the boundary
mesh_max_edge <- c(100, 500)     # longest triangle side, inside and outside our area
mesh_offset <- c(100, 500)       # how far the inner and outer parts extend
mesh_cutoff <- 20                # points closer than this share one corner

# The priors for the spatial field
prior_range_m <- 300             # 5% chance the range is under this
prior_sigma <- 2                 # 5% chance the field SD is over this (log scale)
prior_probability <- 0.05

# Prediction draws for inlabru, and the random seed so results repeat
n_samples <- 500
seed <- 42L

# Reference cores for the AlphaEarth prior: EM is emergent (tidal) marsh
reference_ecosystem <- "EM"



# Step 2 - Choose which scripts to run ------------------------------

# TRUE runs the script, FALSE skips it
run_part1 <- TRUE                  # stocks from the field data (all depths at once)
run_part2.1 <- TRUE                # IDW, kriging and the prediction grid
run_part2.2 <- TRUE                # covariates, PCA and random forest
run_part2.4 <- TRUE                # inlabru and sdmTMB with a spatial field
run_part2.5 <- TRUE                # AlphaEarth prior from the reference cores
run_part2.6 <- FALSE               # model comparison, slow (about 10 minutes for each depth)



# Step 3 - Run ------------------------------

if (run_part1) {
  print("Running Part 1")
  source("Part1_aspatial.R")
}

for (i in seq_along(depth_tops)) {

  depth_top <- depth_tops[i]
  depth_bottom <- depth_bottoms[i]
  print(paste0("Running ", depth_top, "-", depth_bottom, " cm"))

  if (run_part2.1) source("Part2.1_Spatial_local.R")
  if (run_part2.2) source("Part2.2_Spatial_Covariates.R")
  if (run_part2.4) source("Part2.4_inlabru.R")
  if (run_part2.5) source("Part2.5_AlphaEarthPrior.R")
  if (run_part2.6) source("Part2.6_ModelComparison.R")
}



# Step 4 - Add the intervals together ------------------------------

# Each map is saved in a geopackage with one layer for each interval, e.g. stock_15_30
# Here we add them cell by cell: 0-30 = 0-15 + 15-30, and so on
# The cells are in the same order in every layer, so we can add them row by row

# The middle value (stock_pred) adds up directly
# Adding the lower and upper limits gives a cautious range. It assumes every interval
# is too high (or too low) at the same time, so it is wider than the true range

library(sf)

map_files <- c(
  "outputs/script2_local/stock_maps.gpkg",
  "outputs/script2.2_covariates/covariate_maps.gpkg",
  "outputs/script2.4_inlabru/inlabru_stock.gpkg",
  "outputs/script2.4_inlabru/sdmTMB_stock.gpkg",
  "outputs/script2.5_alphaearth_prior/maps.gpkg"
)

for (map_file in map_files) {

  # Skip a file if its script has not been run yet
  if (!file.exists(map_file)) next

  total <- st_read(map_file, layer = paste0("stock_", depth_tops[1], "_", depth_bottoms[1]), quiet = TRUE)

  for (i in 2:length(depth_tops)) {
    layer_i <- st_read(map_file, layer = paste0("stock_", depth_tops[i], "_", depth_bottoms[i]), quiet = TRUE)

    for (column in c("stock_pred", "stock_lower", "stock_upper")) {
      if (column %in% names(total)) {
        total[[column]] <- total[[column]] + layer_i[[column]]
      }
    }

    st_write(total, map_file, layer = paste0("stock_0_", depth_bottoms[i]), delete_layer = TRUE, quiet = TRUE)
  }

  print(paste("Added the intervals in", map_file))
}

# A note on each interval: how many cores were measured all the way down,
# and how many were extended below their bottom by Part 1
cores <- read.csv("outputs/script1/stock_increments.csv")

interval_notes <- data.frame(
  interval_cm = paste0(depth_tops, "-", depth_bottoms),
  cores_measured = sapply(depth_bottoms, function(bottom) sum(cores$maxd >= bottom)),
  cores_extrapolated = sapply(depth_bottoms, function(bottom) sum(cores$maxd < bottom))
)
print(interval_notes)
write.csv(interval_notes, "outputs/interval_notes.csv", row.names = FALSE)

print("Done. Outputs are named by interval, e.g. _15_30, and each geopackage has a layer for every interval and total")
