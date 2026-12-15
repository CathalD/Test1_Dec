# Part 2.2 - Explore covariates 


# Same settings as in 2.1
mapping_file <- "outputs/script1/stock_increments.csv"
covariate_file <- "data/covariates/coastal_predictors_2024_fieldpoints.csv"
grid_file <- "outputs/script2_local/prediction_grid.gpkg"
output_folder <- "outputs/script2.2_covariates"
input_data_crs <- 4326 # WSG 84

# These settings can also be set in run_analysis.R
# If you run this script on its own, the values below are used
if (!exists("use_run_settings")) {
  analysis_crs <- 32610      # WGS 84 / UTM zone 10N covering British Columbia coastline

  # Choose the depth interval: 0-15, 15-30, 30-50 or 50-100 (cm)
  depth_top <- 0
  depth_bottom <- 15

  # The random seed, so the PCA sample and random forest repeat
  seed <- 42L
}
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)


library(dplyr)
library(readr)
library(ggplot2)
library(sf)
library(tidyterra)
library(terra)
library(randomForest)

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)


# Step 1 - read in the data and examine ------

cores <- read.csv(mapping_file)

core_covariates <- read.csv(covariate_file, na.strings = c("", "-9999"))

head(cores)
head(core_covariates)

# Add the covariates to the cores, and keep the stock for our chosen depth
core_data <- cores |>
  left_join(
    select(core_covariates, Core.ID, elevation_m, ndvi, sentinel1_vh_db),
    by = "Core.ID") |>
  mutate(site = Site.ID)

core_data$stock <- core_data[[stock_column]]
core_data$log_stock <- log(core_data$stock)

head(core_data)

core_points <- st_as_sf(core_data, coords = c("Longitude", "Latitude"), crs = input_data_crs) |>
  st_transform(analysis_crs)

# The prediction grid from Part 2.1, with one point inside each cell
cells <- st_read(grid_file, quiet = TRUE)
cell_points <- st_point_on_surface(st_geometry(cells))



# Step 2 - Full analysis for one covariate, elevation ------

# 2a. Map the covariate with our cores on top
elevation <- terra::rast("data/covariates/elevation_m.tif")

print(
  ggplot() +
    geom_spatraster(data = elevation) +
    geom_sf(data = core_points, colour = "red", size = 2) +
    scale_fill_viridis_c(name = "Elevation (m)", na.value = NA) +
    labs(title = "Elevation and core locations") +
    theme_minimal()
)

# 2b. Plot the covariate against the stock
print(
  ggplot(core_data, aes(elevation_m, log_stock)) +
    geom_point(aes(colour = site), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x) +
    labs(x = "Elevation (m)", y = "Log stock", title = paste("Elevation and stock,", depth_label)) +
    theme_minimal()
)

# 2c. Fit a simple linear model
elevation_fit <- lm(log_stock ~ elevation_m, data = core_data)
print(summary(elevation_fit))

# 2d. Leave one core out at a time and predict it from the others
elevation_error <- c()

for (i in 1:nrow(core_data)) {
  train <- core_data[-i, ]
  test <- core_data[i, ]

  fit_i <- lm(log_stock ~ elevation_m, data = train)
  elevation_error[i] <- predict(fit_i, newdata = test) - test$log_stock
}

elevation_rmse <- sqrt(mean(elevation_error^2))
print(elevation_rmse)

# 2e. Predict over the grid from Part 2.1
elevation_map <- cells
elevation_map$elevation_m <- terra::extract(elevation, vect(cell_points), ID = FALSE)$elevation_m
elevation_map$stock_pred <- exp(predict(elevation_fit, newdata = st_drop_geometry(elevation_map)))

# Leave out cells that are outside of the range we sampled
sampled_range <- range(core_data$elevation_m)
outside_range <- elevation_map$elevation_m < sampled_range[1] | elevation_map$elevation_m > sampled_range[2]
elevation_map$stock_pred[which(outside_range)] <- NA

print(
  ggplot(elevation_map) +
    geom_sf(aes(fill = stock_pred), colour = NA) +
    geom_sf(data = core_points, size = 1.5) +
    scale_fill_viridis_c(name = "kg C/m²", na.value = "grey85") +
    labs(title = paste("Stock predicted from elevation,", depth_label),
         caption = "Grey cells are outside of the range we sampled.") +
    theme_minimal()
)



# Step 3 - Loop through all of the covariates with the same steps ------

covariates <- c("elevation_m", "ndvi", "sentinel1_vh_db")

covariate_results <- data.frame()
covariate_maps <- data.frame()

for (covariate in covariates) {

  # Use the same name, x, for whichever covariate we are on
  core_data$x <- core_data[[covariate]]

  # Plot the covariate against the stock
  print(
    ggplot(core_data, aes(x, log_stock)) +
      geom_point(aes(colour = site), size = 2.5) +
      geom_smooth(method = "lm", formula = y ~ x) +
      labs(x = covariate, y = "Log stock", title = paste(covariate, "and stock,", depth_label)) +
      theme_minimal()
  )

  # Fit the linear model
  fit <- lm(log_stock ~ x, data = core_data)

  # Leave one core out at a time
  error <- c()
  for (i in 1:nrow(core_data)) {
    fit_i <- lm(log_stock ~ x, data = core_data[-i, ])
    error[i] <- predict(fit_i, newdata = core_data[i, ]) - core_data$log_stock[i]
  }

  # Add a row to the results
  covariate_results <- bind_rows(
    covariate_results,
    data.frame(
      covariate = covariate,
      slope = coef(fit)[["x"]],
      r_squared = summary(fit)$r.squared,
      p_value = summary(fit)$coefficients["x", "Pr(>|t|)"],
      log_rmse = sqrt(mean(error^2))
    )
  )

  # Predict over the grid, leaving out cells outside of the range we sampled
  covariate_raster <- terra::rast(paste0("data/covariates/", covariate, ".tif"))
  map_i <- cells
  map_i$covariate <- covariate
  map_i$x <- terra::extract(covariate_raster, vect(cell_points), ID = FALSE)[[1]]
  map_i$stock_pred <- exp(predict(fit, newdata = st_drop_geometry(map_i)))
  map_i$stock_pred[which(map_i$x < min(core_data$x) | map_i$x > max(core_data$x))] <- NA

  covariate_maps <- bind_rows(covariate_maps, map_i)
}

print(covariate_results)

# All of the covariate maps on the same colour scale
covariate_maps <- st_as_sf(covariate_maps)

covariate_map_plot <- ggplot(covariate_maps) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_points, size = 1) +
  facet_wrap(~ covariate, nrow = 1) +
  scale_fill_viridis_c(name = "kg C/m²", na.value = "grey85") +
  coord_sf(datum = NA) +
  labs(title = paste("Stock predicted from each covariate,", depth_label),
       caption = "Grey cells are outside of the range we sampled, or have no covariate data.") +
  theme_minimal()

print(covariate_map_plot)



# Step 4 - Compare with the pooled mean and site ------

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
        site_means <- tapply(train$stock, train$site, mean)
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

# Leave one core out, then leave one whole site out
core_folds <- as.list(seq_len(nrow(core_data)))
site_folds <- split(seq_len(nrow(core_data)), core_data$site)
core_scores <- score_models(models, core_folds)
# Site effects are estimated for sites represented in the training data.
site_scores <- score_models(models[c("Pooled mean", "VH", "NDVI", "Elevation")], site_folds)

model_scores <- left_join(core_scores, site_scores, by = "model", suffix = c("_core", "_site"))
print(model_scores)



# Step 5 - Looking for patterns that are not straight lines ------

# So far every model draws a straight line. Here we try two new tools:
# PCA - squeezes many related layers into a few new ones
# Random forest - can fit curves and steps, not just straight lines

# 5a. PCA on the AlphaEarth layers
# AlphaEarth has 64 layers, and we only have 12 cores. That is too many to use directly
alphaearth <- terra::rast("data/covariates/alphaearth_2024_aoi.tif")

# Build the PCA from the whole landscape, not from our cores
set.seed(seed)
landscape <- spatSample(alphaearth, size = 5000, na.rm = TRUE)
pca <- prcomp(landscape, center = TRUE, scale. = TRUE)

# How much of the variation does each component hold?
pca_variance <- data.frame(
  component = 1:10,
  percent = 100 * (pca$sdev^2 / sum(pca$sdev^2))[1:10]
)
print(pca_variance)

print(
  ggplot(pca_variance, aes(component, percent)) +
    geom_col(fill = "#66c2a4") +
    scale_x_continuous(breaks = 1:10) +
    labs(x = "Principal component", y = "Variation held (%)", title = "PCA of the AlphaEarth layers") +
    theme_minimal()
)

# Find the component values at our cores
core_embeddings <- terra::extract(alphaearth, vect(core_points), ID = FALSE)
core_pca <- predict(pca, newdata = core_embeddings)
core_data$PC1 <- core_pca[, 1]
core_data$PC2 <- core_pca[, 2]

# A straight line and a smooth curve on the same plot
# If they look very different, the relationship may not be linear
pca_plot <- ggplot(core_data, aes(PC1, log_stock)) +
  geom_point(aes(colour = site), size = 2.5) +
  geom_smooth(aes(linetype = "Straight line"), method = "lm", formula = y ~ x, se = FALSE, colour = "grey30") +
  geom_smooth(aes(linetype = "Curve"), method = "loess", formula = y ~ x, span = 1, se = FALSE, colour = "grey30") +
  labs(x = "PC1", y = "Log stock", linetype = NULL, title = paste("First AlphaEarth component and stock,", depth_label)) +
  theme_minimal()

print(pca_plot)

# 5b. Random forest compared to a linear model, using the same covariates
predictor_sets <- list(
  "Elevation + NDVI + VH" = log_stock ~ elevation_m + ndvi + sentinel1_vh_db,
  "PC1 + PC2" = log_stock ~ PC1 + PC2
)

nonlinear_scores <- data.frame()

for (set_name in names(predictor_sets)) {

  model <- predictor_sets[[set_name]]
  linear_error <- c()
  forest_error <- c()

  for (i in 1:nrow(core_data)) {
    train <- core_data[-i, ]
    test <- core_data[i, ]

    linear_fit <- lm(model, data = train)
    linear_error[i] <- predict(linear_fit, newdata = test) - test$log_stock

    set.seed(seed)
    forest_fit <- randomForest(model, data = train, ntree = 500)
    forest_error[i] <- predict(forest_fit, newdata = test) - test$log_stock
  }

  nonlinear_scores <- bind_rows(
    nonlinear_scores,
    data.frame(
      predictors = set_name,
      linear_rmse = sqrt(mean(linear_error^2)),
      forest_rmse = sqrt(mean(forest_error^2))
    )
  )
}

# If the random forest has a clearly lower RMSE, there may be a non-linear relationship
print(nonlinear_scores)



# Save the results ------

write_csv(covariate_results, file.path(output_folder, paste0("covariate_results_", depth_name, ".csv")))
write_csv(model_scores, file.path(output_folder, paste0("model_scores_", depth_name, ".csv")))
write_csv(nonlinear_scores, file.path(output_folder, paste0("nonlinear_scores_", depth_name, ".csv")))
st_write(covariate_maps, file.path(output_folder, "covariate_maps.gpkg"), layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("covariate_maps_", depth_name, ".png")),
       covariate_map_plot, width = 10, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("pca_stock_", depth_name, ".png")),
       pca_plot, width = 7, height = 5, dpi = 200)
