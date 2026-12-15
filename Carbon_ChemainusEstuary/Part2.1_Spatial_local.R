# Blue Carbon Analysis and Mapping

# Part 2.1 - Spatial Analysis with Local data only

#setwd("C:/Users/cdoherty/Documents/Carbon Analysis and Mapping/BlueCarbon/Chemainus_Estuary/Carbon_ChemainusEstuary")



mapping_file <- "outputs/script1/stock_increments.csv"
boundary_file <- "data/boundary/Chem1.geojson"
output_folder <- "outputs/script2_local"
input_data_crs <- 4326 # WSG 84

# These settings can also be set in run_analysis.R
# If you run this script on its own, the values below are used
if (!exists("use_run_settings")) {
  analysis_crs <- 32610      # WGS 84 / UTM zone 10N covering British Columbia coastline
  cell_size_m <- 100

  # Choose the depth interval: 0-15, 15-30, 30-50 or 50-100 (cm)
  # This picks the matching column from Part 1, e.g. 15-30 uses stock_15_30
  depth_top <- 0
  depth_bottom <- 15
}

stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)




# These are the packages we will be using

library(sf)
library(terra)
library(gstat)
library(dplyr)
library(readr)
library(ggplot2)
library(mapview)

# --------------------------------------

mapping_data <- read.csv(mapping_file)

# Keep the stock for our chosen depth
mapping_data$stock <- mapping_data[[stock_column]]

core_data <- st_as_sf(mapping_data, 
                      coords = c("Longitude", "Latitude"),
                      crs = input_data_crs) |>
  st_transform(analysis_crs) |>
  mutate(
    log_stock = log(stock)
  )

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# Field points

field_points <- st_sf(Core.ID = core_data$Core.ID, geometry = st_geometry(core_data))|>
  st_transform(analysis_crs)


st_write(
  field_points,
  "outputs/script2_local/fieldpoints.shp",
  delete_layer = TRUE
)


# AOI
boundary <- st_read(boundary_file) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_union(boundary)|>
  st_buffer(dist = 400)

# Convert to an sf object for writing
aoi_sf <- st_as_sf(
  data.frame(id = 1),
  geometry = st_sfc(aoi, crs = analysis_crs)
)

st_write(
  aoi_sf,
  "outputs/script2_local/aoi_buffered.shp",
  delete_layer = TRUE
)


# Create grid
grid <- st_make_grid(
  aoi,
  cellsize = cell_size_m,
  square = TRUE
)

# Convert to sf and assign IDs
cells <- st_sf(
  geometry = st_make_grid(
    aoi,
    cellsize = cell_size_m,
    square = TRUE
  )
) |>
  st_filter(aoi) |>
  mutate(cell_id = row_number())

pred_points <- st_point_on_surface(cells)

# Export to outputs folder for rest of the analysis:
st_write(cells, file.path(output_folder, "prediction_grid.gpkg"),
         delete_layer = TRUE, quiet = TRUE)

# Options to visualize
mapview(st_as_sf(aoi)) + mapview(st_as_sf(field_points))


ggplot() +
  geom_sf(data = cells, fill = NA, colour = "grey70") +
  geom_sf(data = pred_points, colour = "blue", size = 0.5) +
  geom_sf(data = st_as_sf(aoi), fill = NA, colour = "red") +
  geom_sf(data = field_points, colour = "black", size = 2)+
  theme_bw()



# Now we are going to run 3 analysis for predicting the carbon stock at the points
# Then we will convert these predicted points back to cells

idw_settings <- list(power = 2, neighbours = 4)
matern_settings <- list(scale_m = 1000, smoothness = 1.5)
nugget_fraction <- 0.05 # assume 5%


# Equal weight by making idp power = 1 

f_stock_EW <- gstat::gstat(formula = log_stock ~ 1,
                           data = core_data,
                           nmax = 12,
                           set = list(idp = 0))

p_stock_EW <- predict(f_stock_EW, newdata = pred_points)  

# Convert predictions back from log transformation:

p_stock_EW <- predict(f_stock_EW, newdata = pred_points) |>
  mutate(stock_pred = exp(var1.pred))

# Extract X and Y for geom_raster

plot_df_EW <- cbind(
  st_coordinates(p_stock_EW),
  z = p_stock_EW$stock_pred
)

ggplot(plot_df_EW, aes(X, Y)) +
  geom_raster(aes(fill = z)) +
  geom_sf(
    data = field_points,
    colour = "red",
    size = 2,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = depth_label) +
  coord_sf() +
  theme_minimal()



# Inverse Distance weighted (Change Power to 2)

f_stock_IDW <- gstat::gstat(formula = log_stock ~ 1,
                            data = core_data,
                            nmax = 12,
                            set = list(idp = 2))

p_stock_IDW <- predict(f_stock_IDW, newdata = pred_points) 

p_stock_IDW <- predict(f_stock_IDW, newdata = pred_points) |>
  mutate(stock_pred = exp(var1.pred))

plot_df_IDW <- cbind(
  st_coordinates(p_stock_IDW),
  z = p_stock_IDW$stock_pred
)

ggplot(plot_df_IDW, aes(X, Y)) +
  geom_raster(aes(fill = z)) +
  geom_sf(
    data = field_points,
    colour = "red",
    size = 2,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = depth_label) +
  coord_sf() +
  theme_minimal()

# Apply a Matern Covariance to conisder directional attributes..

# First fit the variogram...
v_emp <- variogram(log_stock ~ 1, 
                   data = core_data, 
                   alpha = c(0, 45, 90, 135))

v_init <- vgm(psill = var(core_data$log_stock, na.rm = TRUE), 
              model = "Mat", 
              range = 100,    # Replace with approximate major range in your map units
              nugget = 0.00,  # Replace with initial nugget estimate
              kappa = 0.5)
v_fit <- fit.variogram(v_emp, model = v_init)
plot(v_emp, v_fit)

p_stock_Mat <- gstat::krige(formula = log_stock ~ 1,
                            locations = core_data,
                            newdata = pred_points,
                            model = v_fit,
                            nmax = 12)

p_stock_Mat$stock_pred <- exp(p_stock_Mat$var1.pred + (p_stock_Mat$var1.var / 2))


plot_df_Mat <- cbind(
  st_coordinates(p_stock_Mat),
  z = p_stock_Mat$stock_pred
)

ggplot(plot_df_Mat, aes(X, Y)) +
  geom_raster(aes(fill = z)) +
  geom_sf(
    data = field_points,
    colour = "red",
    size = 2,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = depth_label) +
  coord_sf() +
  theme_minimal()




# Now here we can redo everything - Setting the depth interval and optimizing the hyperparameters

# Tune IDW power using all available training cores
idw_powers <- c(0, 1, 2, 3)

# Leave one core out at a time and use all remaining cores
score_idw <- function(power) {
  bind_rows(lapply(seq_len(nrow(core_data)), function(i) {
    train <- core_data[-i, ]
    test <- core_data[i, ]
    
    predicted <- gstat::idw(
      log_stock ~ 1,
      locations = train,
      newdata = test,
      idp = power,
      nmax = Inf,
      debug.level = 0
    )$var1.pred
    
    site_means <- tapply(train$stock, train$Site.ID, mean)
    
    data.frame(
      power = power,
      site = test$Site.ID,
      core = test$Core.ID,
      log_error = predicted - test$log_stock,
      pooled_log_error = log(mean(site_means)) - test$log_stock
    )
  }))
}

idw_cv <- bind_rows(lapply(idw_powers, score_idw))

idw_scores <- idw_cv |>
  group_by(power) |>
  summarise(log_rmse = sqrt(mean(log_error^2)), .groups = "drop") |>
  arrange(log_rmse)

pooled_score <- idw_cv |>
  distinct(site, core, pooled_log_error) |>
  summarise(log_rmse = sqrt(mean(pooled_log_error^2)))

print(idw_scores)
print(pooled_score)

# Refit the best distance-weighted setting on all cores
best_spatial_idw <- idw_scores |>
  filter(power > 0) |>
  slice(1)

idw_prediction <- gstat::idw(
  log_stock ~ 1,
  locations = core_data,
  newdata = pred_points,
  idp = best_spatial_idw$power,
  nmax = Inf,
  debug.level = 0
)

idw_map <- cells
idw_map$stock_pred <- exp(idw_prediction$var1.pred)

print(
  ggplot(idw_map) +
    geom_sf(aes(fill = stock_pred), colour = NA) +
    geom_sf(data = core_data, colour = "black", size = 1.5) +
    scale_fill_viridis_c(name = "kg C/m²") +
    labs(title = paste("Tuned IDW stock prediction,", depth_label)) +
    theme_minimal()
)





# Krig parameter settings (distance and smoothness)

# Build an empirical variogram from all cores
emp_variogram <- gstat::variogram(
  log_stock ~ 1,
  locations = core_data,
  cutoff = 1500,
  width = 250
)

matern_grid <- expand.grid(
  scale_m = c(250, 500, 1000, 2000),
  smoothness = c(0.5, 1.5, 2.5)
)
matern_nugget_fraction <- 0.05

fit_matern_candidate <- function(scale_m, smoothness) {
  unit_model <- gstat::vgm(
    psill = 1 - matern_nugget_fraction,
    model = "Mat",
    range = scale_m,
    nugget = matern_nugget_fraction,
    kappa = smoothness
  )
  
  unit_gamma <- gstat::variogramLine(
    unit_model, dist_vector = emp_variogram$dist
  )$gamma
  
  # Fit the total sill, weighting bins by their number of core pairs
  weights <- emp_variogram$np
  observed <- emp_variogram$gamma
  sill <- sum(weights * unit_gamma * observed) /
    sum(weights * unit_gamma^2)
  
  model <- gstat::vgm(
    psill = (1 - matern_nugget_fraction) * sill,
    model = "Mat",
    range = scale_m,
    nugget = matern_nugget_fraction * sill,
    kappa = smoothness
  )
  
  list(
    model = model,
    fit_error = sqrt(weighted.mean((observed - sill * unit_gamma)^2, weights))
  )
}

matern_fits <- Map(
  fit_matern_candidate, matern_grid$scale_m, matern_grid$smoothness
)
matern_grid$fit_error <- vapply(matern_fits, function(fit) fit$fit_error, numeric(1))

print(arrange(matern_grid, fit_error))

best_matern <- which.min(matern_grid$fit_error)
matern_model <- matern_fits[[best_matern]]$model


# Heatmap of the Matérn parameter combinations
print(
  ggplot(matern_grid, aes(factor(scale_m), factor(smoothness), fill = fit_error)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.4f", fit_error))) +
    scale_fill_gradient(low = "#66c2a4", high = "#f7fbff") +
    labs(
      x = "Matérn distance scale (m)",
      y = "Matérn smoothness",
      fill = "Variogram RMSE"
    ) +
    theme_minimal()
)


matern_score_table <- matern_grid |>
  arrange(smoothness, scale_m) |>
  transmute(
    smoothness,
    distance = paste0(scale_m, " m"),
    variogram_rmse = round(fit_error, 4)
  ) |>
  tidyr::pivot_wider(
    names_from = distance,
    values_from = variogram_rmse
  )

View(matern_score_table)

# Compare the empirical points with the selected Matérn curve
print(plot(emp_variogram, matern_model))


matern_prediction <- gstat::krige(
  log_stock ~ 1,
  locations = core_data,
  newdata = pred_points,
  model = matern_model,
  nmax = Inf,
  debug.level = 0
)

matern_map <- cells
matern_map$stock_pred <- exp(matern_prediction$var1.pred)
matern_map$log_prediction_variance <- matern_prediction$var1.var

print(
  ggplot(matern_map) +
    geom_sf(aes(fill = stock_pred), colour = NA) +
    geom_sf(data = core_data, colour = "black", size = 1.5) +
    scale_fill_viridis_c(name = "kg C/m²") +
    labs(title = paste("Matérn kriging,", depth_label)) +
    theme_minimal()
)





# Model evaluation ------

# Compare all three methods on the same held-out cores
matern_core_pred <- vapply(seq_len(nrow(core_data)), function(i) {
  train <- core_data[-i, ]
  test <- core_data[i, ]
  
  # Refit the sill while keeping the selected scale and smoothness fixed
  fold_variogram <- gstat::variogram(
    log_stock ~ 1, locations = train, cutoff = 1500, width = 250
  )
  fitted <- gstat::variogramLine(
    matern_model, dist_vector = fold_variogram$dist
  )$gamma
  weights <- fold_variogram$np
  sill_multiplier <- sum(weights * fitted * fold_variogram$gamma) /
    sum(weights * fitted^2)
  
  fold_model <- matern_model
  fold_model$psill <- fold_model$psill * sill_multiplier
  
  gstat::krige(
    log_stock ~ 1, train, test, model = fold_model,
    nmax = Inf, debug.level = 0
  )$var1.pred
}, numeric(1))

methods <- c("Pooled mean", "IDW", "Matérn")
core_results <- data.frame(
  core = core_data$Core.ID,
  observed = core_data$stock,
  matern = exp(matern_core_pred)
)

comparison <- idw_cv |>
  filter(power == best_spatial_idw$power) |>
  left_join(core_results, by = "core") |>
  transmute(
    core, site, observed,
    `Pooled mean` = observed * exp(pooled_log_error),
    IDW = observed * exp(log_error),
    `Matérn` = matern
  ) |>
  tidyr::pivot_longer(all_of(methods), names_to = "method", values_to = "predicted") |>
  mutate(method = factor(method, levels = methods))

comparison_scores <- comparison |>
  group_by(method) |>
  summarise(
    log_rmse = sqrt(mean((log(predicted) - log(observed))^2)),
    mae_kg_m2 = mean(abs(predicted - observed)),
    bias_kg_m2 = mean(predicted - observed),
    .groups = "drop"
  )

print(comparison_scores)

# Plot the predictions at the held-out core locations
stock_limits <- range(c(comparison$observed, comparison$predicted))
comparison_scatter <- ggplot(comparison, aes(observed, predicted, colour = site)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(size = 2.6) +
  facet_wrap(~ method, nrow = 1) +
  coord_equal(xlim = stock_limits, ylim = stock_limits) +
  scale_colour_brewer(palette = "Dark2", name = "Site") +
  labs(
    title = "Held-out core predictions",
    x = "Observed stock (kg C/m²)",
    y = "Predicted stock (kg C/m²)"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(comparison_scatter)

# Put the all-core maps on the same colour scale
pooled_stock <- mean(tapply(core_data$stock, core_data$Site.ID, mean))
map_panels <- bind_rows(
  mutate(cells, method = "Pooled mean", stock_pred = pooled_stock),
  mutate(idw_map, method = "IDW"),
  mutate(matern_map, method = "Matérn")
) |>
  mutate(method = factor(method, levels = methods))

comparison_map <- ggplot(map_panels) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = boundary, fill = NA, colour = "grey20",
          linetype = "dashed", linewidth = 0.3) +
  geom_sf(data = core_data, shape = 21, fill = "white", size = 1.8) +
  facet_wrap(~ method, nrow = 1) +
  scale_fill_viridis_c(name = "Stock (kg C/m²)") +
  coord_sf(datum = NA) +
  labs(
    title = paste("Chemainus sediment carbon stock,", depth_label),
    caption = "Dots show cores. The dashed line marks the Chemainus boundary."
  ) +
  theme_void() +
  theme(legend.position = "bottom", panel.spacing = grid::unit(0.8, "lines"))

print(comparison_map)


# Select the best model ------

# The best model has the lowest RMSE on the held-out cores
best_method <- comparison_scores |>
  arrange(log_rmse) |>
  slice(1)

print(best_method)

# Keep the map from that method
best_map <- map_panels |>
  filter(method == best_method$method)

best_plot <- ggplot(best_map) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste0("Best model: ", best_method$method, ", ", depth_label)) +
  theme_minimal()

print(best_plot)


# Save the results, with the depth in the file name
write_csv(comparison_scores, file.path(output_folder, paste0("model_rmse_", depth_name, ".csv")))
st_write(map_panels, file.path(output_folder, "stock_maps.gpkg"), layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")),
       comparison_map, width = 10, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("best_model_", depth_name, ".png")),
       best_plot, width = 7, height = 6, dpi = 200)
