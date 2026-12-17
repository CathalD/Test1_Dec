# Part 2A - The prediction grid, with the McMaster prior on every cell and site

# The grid covers the restoration polygons in UTM zone 17N (metres)
# Each cell gets its area (BOS / PEM), restoration age, unit,
# and the McMaster value of the 250 m cell its centre falls in
# The sites get the same McMaster values, and X / Y in metres

library(dplyr)
library(readr)
library(sf)
library(terra)

stocks_file <- "outputs/part1_stocks/site_stocks.csv"
output_folder <- "outputs/part2a_grid"

# These settings can also be set in run_analysis.R
if (!exists("use_run_settings")) {
  boundary_file <- "data/boundary/Alderville_Restoration.geojson"
  prior_file <- "data/prior/mcmaster_soc_alderville_250m.tif"   # made by scripts/03_extract_mcmaster_prior.R
  analysis_crs <- 32617     # WGS 84 / UTM zone 17N
  cell_size_m <- 20         # matches the 20 x 20 m composite plots
}

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
sf_use_s2(FALSE)



# Step 1 - Polygons in metres ------

polygons <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid() |>
  transmute(unit = Title, stratum = Restoratio, area = ifelse(Title == "Pemadash", "PEM", "BOS"))

# Step 2 - A square grid, keeping cells whose centre is inside a polygon ------

cells <- st_make_grid(polygons, cellsize = cell_size_m, square = TRUE) |>
  st_sf(geometry = _)
centres <- st_centroid(cells)
inside <- st_join(centres, polygons, join = st_within, left = FALSE)
cells <- cells[as.integer(rownames(inside)), ]
cells <- bind_cols(cells, st_drop_geometry(inside))
cells$cell_id <- seq_len(nrow(cells))
centres <- st_centroid(cells)

print(paste(nrow(cells), "cells of", cell_size_m, "m"))
print(table(cells$area, cells$stratum))

# Step 3 - McMaster values at each cell centre and each site ------

# The prior raster stays in its own lon/lat grid. We move the points to it, not the raster to us
prior <- rast(prior_file)

add_prior <- function(points) {
  values <- terra::extract(prior, vect(st_transform(points, 4326)), ID = FALSE)
  points$prior_0_30 <- values$soc_0_30_kg_m2
  points$prior_0_100 <- values$soc_0_100_kg_m2
  points$prior_0_100_unc <- values$soc_0_100_unc_kg_m2
  points$prior_cell <- cells(prior, vect(st_transform(points, 4326)))[, "cell"]
  points
}

centres <- add_prior(centres)
cells <- bind_cols(cells, st_drop_geometry(centres)[, c("prior_0_30", "prior_0_100", "prior_0_100_unc", "prior_cell")])

sites <- read.csv(stocks_file) |>
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) |>
  st_transform(analysis_crs) |>
  add_prior()
site_xy <- st_coordinates(sites)
sites$X <- site_xy[, 1]
sites$Y <- site_xy[, 2]

# Step 4 - Checks ------

# Every cell and site should have a prior value
print(colSums(is.na(st_drop_geometry(cells)[, c("prior_0_30", "prior_0_100")])))
print(colSums(is.na(st_drop_geometry(sites)[, c("prior_0_30", "prior_0_100")])))

# How many distinct McMaster cells sit under our sites? Sites in one cell share one prior value
print(paste(nrow(sites), "sites in", length(unique(sites$prior_cell)), "McMaster cells"))

st_write(cells, file.path(output_folder, "prediction_grid.gpkg"), delete_dsn = TRUE, quiet = TRUE)
write_csv(st_drop_geometry(sites), file.path(output_folder, "sites_with_prior.csv"))
