# ---------------------------------------

# Part 0 - Bring in the Janousek dataset

# ----------------------------------------


# Janousek et al. (2025) measured carbon in hundreds of tidal marsh cores along the Pacific coast
# This script turns their three tables into one clean table, one row for each tidal marsh core,
# with its carbon stock in each depth interval and its 64 AlphaEarth embeddings values:

# Note: Beofre running this script - set-up and configure run_analysis.R file
# You only need to run this once

library(dplyr)
library(readr)

# First lets bring in the reference data:

locations_file <- "data/reference/janousek_core_locations.csv.gz"
profiles_file <- "data/reference/janousek_profiles_v1.csv.gz"
layers_file <- "data/reference/janousek_layers_v1.csv.gz"
reference_alphaearth_file <- "data/covariates/alphaearth_2024_janousek_cores.csv"
output_folder <- "outputs/part0_reference"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)


# ===========================================================

# Step 1 - Read the three data tables for teh reference data

# ===========================================================

# Locations - Data for each full Core sample
locations <- read.csv(locations_file)

# Profiles - Data for each sample - Core ID matches 1 CoreID in Locations
profiles <- read.csv(profiles_file)

# Layers - Data for each sample matching profiles and location with Carbon data
layers <- read.csv(layers_file)

head(locations)
head(profiles)
head(layers)

# ====================================

# Step 2 - Filter out Tidal Marshes


# ======================================

locations <- locations |>
  filter(ecosystem != "Ecosystem") |>
  mutate(
    latitude = as.numeric(latitude),
    longitude = as.numeric(longitude),
    xy = paste(round(latitude, 4), round(longitude, 4), ecosystem),
    core_key = paste0(study_id, "/", core_id)
  )

profiles <- profiles |>
  filter(source_ecosystem_code == reference_ecosystem) |>
  mutate(xy = paste(round(latitude, 4), round(longitude, 4), source_ecosystem_code))

# Match on the coordinates and the ecosystem
profiles$core_key <- locations$core_key[match(profiles$xy, locations$xy)]
profiles$estuary <- locations$estuary_id[match(profiles$core_key, locations$core_key)]


# =====================================================

# Step 3 - Carbon stock in each depth interval ------

# =================================================

# Sort each core's layers from the top down
layers <- layers |>
  filter(!is.na(OrgC_Stock_kgm2)) |>
  arrange(profile_uid, upper_depth)

# For each core: how deep does it go, and are there any gaps between layers?
core_depths <- layers |>
  group_by(profile_uid) |>
  summarise(
    top = min(upper_depth),
    bottom = max(lower_depth),
    gaps = sum(upper_depth[-1] != lower_depth[-n()])
  )

reference_cores <- profiles |>
  select(profile_uid, core_key, estuary) |>
  inner_join(core_depths, by = "profile_uid")

# Add up the layers inside each interval
# A layer that crosses the top or bottom only counts the part inside the interval
for (i in 1:length(depth_tops)) {

  top_i <- depth_tops[i]
  bottom_i <- depth_bottoms[i]

  stock_i <- layers |>
    mutate(inside_cm = pmax(0, pmin(lower_depth, bottom_i) - pmax(upper_depth, top_i))) |>
    group_by(profile_uid) |>
    summarise(stock = sum(OrgC_Stock_kgm2 * inside_cm / layer_thickness_cm))

  column_name <- paste0("stock_", top_i, "_", bottom_i)
  reference_cores[[column_name]] <- stock_i$stock[match(reference_cores$profile_uid, stock_i$profile_uid)]

  # Only keep the stock if the core covers the whole interval with no gaps
  covered <- reference_cores$top <= top_i & reference_cores$bottom >= bottom_i & reference_cores$gaps == 0
  reference_cores[[column_name]][!covered | reference_cores[[column_name]] <= 0] <- NA
}



# ============================================

# Step 4 - Add the AlphaEarth values ------

# ==============================================

alphaearth <- read.csv(reference_alphaearth_file, check.names = FALSE)
embedding_columns <- paste0("var", 1:64)

# Keep the cores we could link, and add their 64 AlphaEarth numbers
reference_cores <- reference_cores |>
  filter(!is.na(core_key), core_key %in% alphaearth$`Core ID`)

reference_cores <- cbind(
  reference_cores,
  alphaearth[match(reference_cores$core_key, alphaearth$`Core ID`), embedding_columns]
)

# How many cores have a stock in each interval?
for (i in 1:length(depth_tops)) {
  column_name <- paste0("stock_", depth_tops[i], "_", depth_bottoms[i])
  print(paste(column_name, ":", sum(!is.na(reference_cores[[column_name]])), "cores"))
}


# ============================================

# Step 5 - Save the new dataframe

# =================================

write_csv(reference_cores, file.path(output_folder, "reference_cores.csv"))

