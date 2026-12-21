# Run the Chemainus carbon analysis

# How to use this file
# 1. Run Step 1 to load the settings. Every Part script uses them
# 2. Then either open each Part script and run it line by line (recommended the first time),
#    or run Steps 2 to 4 here to run everything for all of the depth intervals

# The Parts, in order
# Part 0  - Bring in the Janousek dataset (run once)
# Part 1  - From the field sheet to carbon stocks
# Part 2A - What is the spatial relationship between the data and within the AOI?
# Part 2B - How about other things we can measure? Covariates
# Part 2C - Bayesian models: how can prior information help us make better predictions?
# Part 2D - Can prior data help us make better predictions?
# Part 2E - Given our analysis, which model is best?
# Part 3A - The sediment record: what is the marsh made of, down each core?
# Part 3B - How old is the sediment? Pb-210 dating with the CRS model
# Part 3C - How fast is carbon building up? Carbon accumulation rates
# Part 4A - Technical figures, the interactive 3-D block and the ArcGIS voxel file
# Part 4B - Community figures



# Step 1 - Settings ------------------------------

# Our data
field_workbook <- "data/field/Chem_carbondata.xlsx"
boundary_file <- "data/boundary/Chem1.geojson"
covariate_file <- "data/covariates/coastal_predictors_2024_fieldpoints.csv"
alphaearth_file <- "data/covariates/alphaearth_2024_aoi.tif"

# Projection - WGS 84 / UTM zone 10N, in metres
analysis_crs <- 32610

# Size of each map cell (metres)
cell_size_m <- 100

# The depth interval to work through, step by step (cm)
depth_top <- 0
depth_bottom <- 15

# All of the depth intervals, for running everything in Step 3
depth_tops <- c(0, 15, 30, 50)
depth_bottoms <- c(15, 30, 50, 100)

# The mesh for the Bayesian models in Parts 2C to 2E (metres)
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

# Reference cores for the prior in Part 2D: EM is emergent (tidal) marsh
reference_ecosystem <- "EM"

# Part 3 - dating and accumulation rates
# The lab results are not back yet, so this is a SIMULATED sheet (make_fake_dating_data.R).
# Swap in the real file when it arrives, with the same columns
dating_file <- "data/dating/SIMULATED_radionuclides.csv"
coring_year <- 2024              # CHECK: the coring dates are blank in the workbook
pb210_half_life <- 22.23         # years
n_dating_draws <- 1000           # Monte Carlo draws for the CRS uncertainty
window_start_years <- c(1980, 1924) # accumulation rates since these years (1980 = imagery baseline)



# Step 2 - Choose which Parts to run ------------------------------

# TRUE runs the Part, FALSE skips it
run_part0 <- TRUE     # Janousek dataset, once
run_part1 <- TRUE     # carbon stocks, once
run_part2A <- TRUE    # spatial relationships
run_part2B <- TRUE    # covariates
run_part2C <- TRUE    # Bayesian models
run_part2D <- TRUE    # prior data
run_part2E <- FALSE   # which model is best, slow (about 10 minutes for each interval)
run_part3 <- TRUE     # sediment record, dating and accumulation rates, once (after Part 1)
run_part4 <- TRUE     # technical and community figures, at the end (needs Parts 1, 2C and 3)



# Step 3 - Run ------------------------------

if (run_part0) source("Part0_JanousekData.R")
if (run_part1) source("Part1_CoreStocks.R")

if (run_part3) {
  source("Part3A_SedimentStructure.R")
  source("Part3B_Chronology.R")
  source("Part3C_CarbonAccumulation.R")
}

for (i in 1:length(depth_tops)) {

  depth_top <- depth_tops[i]
  depth_bottom <- depth_bottoms[i]
  print(paste0("Running ", depth_top, "-", depth_bottom, " cm"))

  if (run_part2A) source("Part2A_SpatialRelationships.R")
  if (run_part2B) source("Part2B_Covariates.R")
  if (run_part2C) source("Part2C_BayesianModels.R")
  if (run_part2D) source("Part2D_PriorData.R")
  if (run_part2E) source("Part2E_BestModel.R")
}



# Step 4 - Add the intervals together ------------------------------

# Each map is saved in outputs/maps, in a geopackage with one layer for each interval, e.g. stock_15_30
# Here we add them cell by cell: 0-30 = 0-15 + 15-30, and so on
# The cells are in the same order in every layer, so we can add them row by row

# The middle value (stock_pred) adds up directly
# Adding the lower and upper limits gives a cautious range. It assumes every interval
# is too high (or too low) at the same time, so it is wider than the true range

library(sf)

map_files <- c(
  "outputs/maps/inlabru/inlabru_stock.gpkg",
  "outputs/maps/sdmTMB/sdmTMB_stock.gpkg",
  "outputs/maps/inlabru_with_prior/inlabru_with_prior_stock.gpkg",
  "outputs/maps/sdmTMB_with_prior/sdmTMB_with_prior_stock.gpkg",
  "outputs/maps/inlabru_equal_prior/inlabru_equal_prior_stock.gpkg",
  "outputs/maps/sdmTMB_equal_prior/sdmTMB_equal_prior_stock.gpkg"
)

for (map_file in map_files) {

  # Skip a file if its Part has not been run yet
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
cores <- read.csv("outputs/part1_stocks/stock_increments.csv")

interval_notes <- data.frame()

for (i in 1:length(depth_tops)) {
  interval_notes <- rbind(
    interval_notes,
    data.frame(
      interval_cm = paste0(depth_tops[i], "-", depth_bottoms[i]),
      cores_measured = sum(cores$maxd >= depth_bottoms[i]),
      cores_extrapolated = sum(cores$maxd < depth_bottoms[i])
    )
  )
}

print(interval_notes)
write.csv(interval_notes, "outputs/interval_notes.csv", row.names = FALSE)

# Put the depth back to the first interval, ready for working step by step
depth_top <- depth_tops[1]
depth_bottom <- depth_bottoms[1]



# Step 5 - Figures ------------------------------

# After the intervals are added together, as the figures use the 0-30 and 0-100 cm maps
# Extra packages: plotly, htmlwidgets and ncdf4 (Part 4A)
if (run_part4) {
  source("Part4A_TechnicalFigures.R")
  source("Part4B_CommunityFigures.R")
}
