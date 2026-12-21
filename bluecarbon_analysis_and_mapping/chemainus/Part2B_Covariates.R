# ========================================================================

# Part 2B - How about other things we can measure? 

# ======================================================================


# In this script:
# 1. Read the cores and their covariates
# 2. Linear relationships - one covariate all the way through (elevation)
# 3. Linear relationships - the same steps for every covariate
# 4. Which one predicts hidden cores (and hidden sites) best?
# 5. Non-linear relationships - curves, PCA and random forest


# Setting up the analysis

library(dplyr)
library(readr)
library(ggplot2)
library(sf)
library(tidyterra)
library(terra)
library(randomForest)

stocks_file <- "outputs/part1_stocks/stock_increments.csv"
grid_file <- "outputs/part2a_spatial/prediction_grid.gpkg"
output_folder <- "outputs/part2b_covariates"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# From the configuration fo the "run_analysis.R file"
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)



# ====================================================================

# Step 1 - Read in the core data and the covariate data ------

# ========================================================================

cores <- read.csv(stocks_file)

core_covariates <- read.csv(covariate_file)

head(cores)
head(core_covariates)


# Join the core field data with the covariate data

core_data <- cores |>
  left_join(
    select(core_covariates, Core.ID, elevation_m, ndvi, sentinel1_vh_db),
    by = "Core.ID") |>
  mutate(site = Site.ID)

core_data$stock <- core_data[[stock_column]]
core_data$log_stock <- log(core_data$stock)

head(core_data)

core_points <- st_as_sf(core_data, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

# Import the prediction grid from Part 2
cells <- st_read(grid_file, quiet = TRUE)
cell_points <- st_point_on_surface(st_geometry(cells))


# ===============================================================================

# Step 2 - Assessing teh linear relationship between carbon thw covariance data -

# ===============================================================================

# Start with 1 Covariate - elevation

# Map the covariate with our cores on top
elevation <- terra::rast("data/covariates/elevation_m.tif")

print(
  ggplot() +
    geom_spatraster(data = elevation) +
    geom_sf(data = core_points, colour = "red", size = 2) +
    scale_fill_viridis_c(name = "Elevation (m)", na.value = NA) +
    labs(title = "Elevation and core locations") +
    theme_minimal()
)

#  Plot the covariate against the stock
print(
  ggplot(core_data, aes(elevation_m, log_stock)) +
    geom_point(aes(colour = site), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x) +
    labs(x = "Elevation (m)", y = "Log stock", title = paste("Elevation and stock,", depth_label)) +
    theme_minimal()
)

# Fit a simple linear model
elevation_fit <- lm(log_stock ~ elevation_m, data = core_data)
print(summary(elevation_fit))

# Leave one  out  cross validation 
elevation_error <- c()

for (i in 1:nrow(core_data)) {
  train <- core_data[-i, ]
  test <- core_data[i, ]

  fit_i <- lm(log_stock ~ elevation_m, data = train)
  elevation_error[i] <- predict(fit_i, newdata = test) - test$log_stock
}

elevation_rmse <- sqrt(mean(elevation_error^2))
print(elevation_rmse)

# Predict over the prediction grid
elevation_map <- cells
elevation_map$elevation_m <- terra::extract(elevation, vect(cell_points), ID = FALSE)$elevation_m
# Convert back from Log units
elevation_map$stock_pred <- exp(predict(elevation_fit, newdata = st_drop_geometry(elevation_map)) + sigma(elevation_fit)^2 / 2)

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


#==========================================================================

# Step 3 - Loop for the rest of the covariates of interest ------

# =================================================================

covariates <- c("elevation_m", "ndvi", "sentinel1_vh_db")

covariate_results <- data.frame()
covariate_maps <- data.frame()

# AI helped write this for-loop

for (covariate in covariates) {

  core_data$x <- core_data[[covariate]]

  print(
    ggplot(core_data, aes(x, log_stock)) +
      geom_point(aes(colour = site), size = 2.5) +
      geom_smooth(method = "lm", formula = y ~ x) +
      labs(x = covariate, y = "Log stock", title = paste(covariate, "and stock,", depth_label)) +
      theme_minimal()
  )

  fit <- lm(log_stock ~ x, data = core_data)

 
  error <- c()
  for (i in 1:nrow(core_data)) {
    fit_i <- lm(log_stock ~ x, data = core_data[-i, ])
    error[i] <- predict(fit_i, newdata = core_data[i, ]) - core_data$log_stock[i]
  }

  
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

  covariate_raster <- terra::rast(paste0("data/covariates/", covariate, ".tif"))
  map_i <- cells
  map_i$covariate <- covariate
  map_i$x <- terra::extract(covariate_raster, vect(cell_points), ID = FALSE)[[1]]
  map_i$stock_pred <- exp(predict(fit, newdata = st_drop_geometry(map_i)) + sigma(fit)^2 / 2)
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
  labs(title = paste("Stock predicted from each covariate")) +
  theme_minimal()

print(covariate_map_plot)



# ==================================================================

# Step 4 - Use Leave One Out CV to assess model fit of linear relationships

# =============================================================================


model_scores <- data.frame(
  model = c("Pooled mean", "VH", "NDVI", "Elevation", "Site ID", "Site ID + VH"),
  formula = c(NA, "log_stock ~ sentinel1_vh_db", "log_stock ~ ndvi", "log_stock ~ elevation_m",
              "log_stock ~ site", "log_stock ~ site + sentinel1_vh_db")
)
model_scores$log_rmse_core <- NA
model_scores$log_rmse_site <- NA

# AI helped to write this for loop

for (j in 1:nrow(model_scores)) {

  error <- c()

  for (i in 1:nrow(core_data)) {
    train <- core_data[-i, ]
    test <- core_data[i, ]

    if (model_scores$model[j] == "Pooled mean") {
      predicted <- log(mean(tapply(train$stock, train$site, mean)))
    } else {
      fit_i <- lm(as.formula(model_scores$formula[j]), data = train)
      predicted <- predict(fit_i, newdata = test)
    }

    error[i] <- predicted - test$log_stock
  }

  model_scores$log_rmse_core[j] <- sqrt(mean(error^2))
}

# AI helped to write this for loop
for (j in 1:4) {

  error <- c()

  for (hidden_site in unique(core_data$site)) {
    train <- core_data[core_data$site != hidden_site, ]
    test <- core_data[core_data$site == hidden_site, ]

    if (model_scores$model[j] == "Pooled mean") {
      predicted <- log(mean(tapply(train$stock, train$site, mean)))
    } else {
      fit_i <- lm(as.formula(model_scores$formula[j]), data = train)
      predicted <- predict(fit_i, newdata = test)
    }

    error <- c(error, predicted - test$log_stock)
  }

  model_scores$log_rmse_site[j] <- sqrt(mean(error^2))
}

model_scores <- arrange(select(model_scores, -formula), log_rmse_core)
print(model_scores)


# =====================================================================

# Step 5 - Assessing Non-linear relationships ------

# ==================================================================


# We will assess if AlphaEarth Embeddings data (64 dimetnsional) can provide some insight

#First import the emebddings file
alphaearth <- terra::rast(alphaearth_file)

# We will apply a PCA analysis on the 64 dimensional data across the entire AOI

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


# Plot the relationship between the PCA 1 and Carbon stock at each core location

pca_plot <- ggplot(core_data, aes(PC1, log_stock)) +
  geom_point(aes(colour = site), size = 2.5) +
  geom_smooth(aes(linetype = "Straight line"), method = "lm", formula = y ~ x, se = FALSE, colour = "grey30") +
  geom_smooth(aes(linetype = "Curve"), method = "loess", formula = y ~ x, span = 1, se = FALSE, colour = "grey30") +
  labs(x = "PC1", y = "Log stock", linetype = NULL, title = paste("First AlphaEarth component and stock,", depth_label)) +
  theme_minimal()

print(pca_plot)



# Next we can apply a ML alogorithm to assess out covaraites for non-linearity

predictor_sets <- list(
  "Elevation + NDVI + VH" = log_stock ~ elevation_m + ndvi + sentinel1_vh_db,
  "PC1 + PC2" = log_stock ~ PC1 + PC2
)

nonlinear_scores <- data.frame()

# Note AI helped with writing this for loop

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



# =========================

# Step 6 - Build a model ----

# -------------------------------


# This section is moved to part 2c where we can use the INLABRU and sdmTMD function to incorporate spatial, covariate, and non-linearity altogther
# and assess the models systematically in an AIC score criteria (most parsimonious wins)



# =============================

# Step 7 - Save ------

# ==============================

write_csv(covariate_results, file.path(output_folder, paste0("covariate_results_", depth_name, ".csv")))
write_csv(model_scores, file.path(output_folder, paste0("model_scores_", depth_name, ".csv")))
write_csv(nonlinear_scores, file.path(output_folder, paste0("nonlinear_scores_", depth_name, ".csv")))
ggsave(file.path(output_folder, paste0("covariate_maps_", depth_name, ".png")),
       covariate_map_plot, width = 10, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("pca_stock_", depth_name, ".png")),
       pca_plot, width = 7, height = 5, dpi = 200)


