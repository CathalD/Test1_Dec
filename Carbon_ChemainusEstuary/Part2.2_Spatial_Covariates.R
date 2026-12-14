# Part 2.2 - Explore covariates 


# Same settings as in 2.1
mapping_file <- "outputs/script1/mapping_data.csv"
boundary_file <- "data/boundary/Chem2.geojson"
output_folder <- "outputs/script2_local"
input_data_crs <- 4326 # WSG 84
analysis_crs <- 32610      # WGS 84 / UTM zone 10N covering British Columbia coastline
cell_size_m <- 100
analysis_depth = 15


library

library(dplyr)
library(ggplot2)
library(sf)
library(tidyterra)
library(terra)



# Step 1 read in the data and examine

cores <- read.csv("outputs/script1/mapping_data.csv")

core_covariates <- read.csv(
  "data/covariates/coastal_predictors_2024_fieldpoints.csv", 
  na.strings = c("", "-9999")
) |>
  mutate(
    `Core ID` = "Core.ID"
  )

head(cores)
head(core_covariates)

core_data <- cores |>
  left_join(
    select(core_covariates, `Core.ID`, elevation_m, ndvi, sentinel1_vh_db),
    by = "Core.ID")|>
  mutate(
    "site" = Site.ID,
    log_stock = log(stock_0_15)
  )

head(core_data)


# Read in the AOI
boundary <- st_read(boundary_file) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_union(boundary)|>
  st_buffer(dist = 400)

# Read in Covariance Fields

aoi_elevation <- terra::rast("data/covariates/elevation_m.tif")
aoi_ndvi <- terra::rast("data/covariates/ndvi.tif")
aoi_VH <- terra::rast("data/covariates/sentinel1_vh_db.tif")
aoi_embed <- terra::rast("data/covariates/alphaearth_2024_aoi.tif")

# Visualize the data 
#library(mapview)
#mapview(aoi_elevation) + mapview(aoi_VH) + mapview(aoi_ndvi) + mapview(field_points) + mapview(aoi)




# Step 2 Start the analysis:

# look at a simple model (log_stock ~ elevation)
#Convert point data into a spatial vector 
core_data_sf = vect(core_data,
                    geom = c("Latitude", "Longitude"),
                    crs = "EPSG:4326"
)

# reproject both elevation and core_data to UTM zone 10
# 1. Define UTM Zone 10N (WGS84 = EPSG:32610, or NAD83 = EPSG:26910)
analysis_crs <- "EPSG:32610"
# 2. Ensure core_data_sf starts with its source CRS (WGS84) and X, Y order
core_data_sf <- vect(core_data, 
                     geom = c("Longitude", "Latitude"), 
                     crs = "EPSG:4326")
core_data_sf <- project(core_data_sf, analysis_crs)
aoi_elevation <- project(aoi_elevation, analysis_crs)


plot1 <- ggplot() +
          geom_spatraster(data = aoi_elevation) +
          geom_spatvector(data = core_data_sf, aes(colour = log_stock))+
          scale_fill_viridis_c() +
          scale_colour_viridis_c()+
          theme_minimal()


plot(plot1)



# Look at stock and VH by site, and compare core distances# Look at stock and VH by site, and caoiompare core distances
site_summary <- core_data |>
  group_by(site) |>
  summarise(
    cores = n(), mean_stock = mean(stock_0_15),
    mean_elev = mean(elevation_m), .groups = "drop"
  )
print(site_summary)

core_points <- st_as_sf(core_data, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(32610)
distance_m <- as.matrix(dist(st_coordinates(core_points)))
same_site <- outer(core_data$site, core_data$site, FUN = "==")
pairs <- upper.tri(distance_m)

print(
  tibble(
    relationship = if_else(same_site[pairs], "Within site", "Between sites"),
    distance_m = distance_m[pairs]
  ) |>
    group_by(relationship) |>
    summarise(minimum_m = min(distance_m), median_m = median(distance_m),
              maximum_m = max(distance_m), .groups = "drop")
)








# 3. Compare models on held-out log stock
models <- list(
  "Pooled mean" = NULL,
  "VH" = log_stock ~ sentinel1_vh_db,
  "NDVI" = log_stock ~ ndvi,
  "Elevation" = log_stock ~ elevation_m,
  "Site ID" = log_stock ~ site,
  "Site ID + VH" = log_stock ~ site + sentinel1_vh_db
)

score_models <- function(candidates, folds) {
  scores <- vapply(candidates, function(model) {
    errors <- lapply(folds, function(held_out) {
      train <- core_data[-held_out, ]
      test <- core_data[held_out, ]
      
      if (is.null(model)) {
        site_means <- tapply(train$stock_0_15, train$site, mean)
        predicted <- log(mean(site_means, na.rm = TRUE))
      } else {
        predicted <- predict(lm(model, data = train), newdata = test)
      }
      
      predicted - test$log_stock
    })
    sqrt(mean(unlist(errors)^2))
  }, numeric(1))
  
  tibble(model = names(scores), log_rmse = unname(scores)) |>
    arrange(log_rmse)
}

core_folds <- as.list(seq_len(nrow(core_data)))
site_folds <- split(seq_len(nrow(core_data)), core_data$site)
core_scores <- score_models(models, core_folds)
# Site effects are estimated for sites represented in the training data.
site_scores <- score_models(models[c("Pooled mean", "VH", "NDVI", "Elevation")], site_folds)
print(left_join(core_scores, site_scores, by = "model", suffix = c("_core", "_site")))

# 4. Show differences among sites and the VH relationship within sites
print(
  ggplot(core_data, aes(site, stock_0_15, colour = site)) +
    geom_point(size = 2.5) +
    geom_point(data = site_summary, aes(y = mean_stock), shape = 95, size = 7) +
    labs(x = "Site", y = "0-15 cm stock (kg C/m²)", title = "Stock by site") +
    theme_minimal() +
    theme(legend.position = "none")
)

within_site <- core_data |>
  group_by(site) |>
  mutate(vh_within = sentinel1_vh_db - mean(sentinel1_vh_db),
         stock_within = log_stock - mean(log_stock)) |>
  ungroup()

print(
  ggplot(within_site, aes(vh_within, stock_within)) +
    geom_point(aes(colour = site), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
    labs(x = "VH minus site mean (dB)", y = "Log stock minus site mean",
         colour = "Site", title = "VH relationship within sites") +
    theme_minimal()
)

# 5. Map the VH-only model on the Part 2.1 grid
vh_fit <- lm(models[["VH"]], data = core_data)
print(coef(vh_fit))

cells <- st_read("outputs/script2_local/prediction_grid.gpkg", quiet = TRUE)
vh_raster <- terra::rast("data/covariates/sentinel1_vh_db.tif")
prediction_points <- st_sf(geometry = st_point_on_surface(st_geometry(cells)))

cells$sentinel1_vh_db <- terra::extract(
  vh_raster, terra::vect(prediction_points), ID = FALSE
)$sentinel1_vh_db

sampled_vh <- range(core_data$sentinel1_vh_db)
cells$stock_pred <- exp(predict(vh_fit, newdata = st_drop_geometry(cells)))
outside_range <- cells$sentinel1_vh_db < sampled_vh[1] |
  cells$sentinel1_vh_db > sampled_vh[2]
cells$stock_pred[which(outside_range)] <- NA_real_

print(
  ggplot(cells) +
    geom_sf(aes(fill = stock_pred), colour = NA) +
    geom_sf(data = core_points, aes(colour = site), size = 2) +
    scale_fill_viridis_c(name = "kg C/m²", na.value = "grey85") +
    labs(title = "VH-based stock prediction, 0-15 cm", colour = "Site",
         caption = "Grey cells have VH outside the sampled range or missing VH.") +
    theme_minimal()
)


