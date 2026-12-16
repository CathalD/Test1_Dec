# Part 2A - What is the spatial relationship between the data and within the AOI?

# Are cores that are close together more alike than cores far apart?
# If they are, we can use that to fill in the map between our cores
# If they are not, the best guess anywhere is just the average

# In this script:
# 1. Read the cores
# 2. Test it - is there a spatial relationship, and what does it look like? (the variogram)
# 3. Calculating covariance three ways: none (the average), IDW and kriging
# 4. Which one predicts hidden cores best?
# 5. Introducing the prediction grid, and making the maps

# Before you start: run Step 1 of run_analysis.R

library(sf)
library(gstat)
library(dplyr)
library(readr)
library(ggplot2)

stocks_file <- "outputs/part1_stocks/stock_increments.csv"
output_folder <- "outputs/part2a_spatial"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# The stock column for our depth interval, e.g. stock_0_15
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)



# Step 1 - Read the cores ------

# Turn the cores into points, in metres (UTM)
core_data <- read.csv(stocks_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

core_data$stock <- core_data[[stock_column]]

# Carbon stocks are skewed (a few high values), so we work with the log of the stock
core_data$log_stock <- log(core_data$stock)

# Our study area (the AOI), with a buffer around it
boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_buffer(st_union(boundary), dist = aoi_buffer_m)

print(
  ggplot() +
    geom_sf(data = aoi, fill = "grey95", colour = "grey60") +
    geom_sf(data = boundary, fill = NA, colour = "grey30", linetype = "dashed") +
    geom_sf(data = core_data, aes(colour = Site.ID, size = stock)) +
    labs(title = paste("Our cores in the AOI,", depth_label), colour = "Site", size = "kg C/m²") +
    theme_minimal()
)

print(summary(core_data$stock))



# Step 2 - Is there a spatial relationship? What does it look like? ------

# 2a. The variogram
# For every pair of cores: half of the squared difference in log stock
# Then group the pairs by how far apart they are, and average each group
# If close cores are more alike, the points start low and rise with distance
variogram_data <- variogram(log_stock ~ 1, locations = core_data, cutoff = 1500, width = 250)
print(variogram_data)

# 2b. Fit a Matérn curve to the variogram
# The curve has a range (how far until cores stop being alike) and a smoothness
# We try 12 combinations and keep the one closest to the points
# The nugget, the jump at distance 0, is fixed at 5% of the total
candidates <- expand.grid(range_m = c(250, 500, 1000, 2000), smoothness = c(0.5, 1.5, 2.5))
candidates$sill <- NA
candidates$fit_error <- NA

for (j in 1:nrow(candidates)) {

  # The shape of the curve, with a total height (sill) of 1
  shape <- vgm(psill = 0.95, model = "Mat", range = candidates$range_m[j], nugget = 0.05, kappa = candidates$smoothness[j])
  curve <- variogramLine(shape, dist_vector = variogram_data$dist)$gamma

  # Stretch the curve up or down to best match the points. Distances with more pairs count more
  pairs <- variogram_data$np
  sill <- sum(pairs * curve * variogram_data$gamma) / sum(pairs * curve^2)

  candidates$sill[j] <- sill
  candidates$fit_error[j] <- sqrt(weighted.mean((variogram_data$gamma - sill * curve)^2, pairs))
}

print(arrange(candidates, fit_error))

best <- which.min(candidates$fit_error)
matern_model <- vgm(
  psill = 0.95 * candidates$sill[best],
  model = "Mat",
  range = candidates$range_m[best],
  nugget = 0.05 * candidates$sill[best],
  kappa = candidates$smoothness[best]
)

# The points and the chosen curve. A flat line means no spatial relationship
print(plot(variogram_data, matern_model, main = paste("Variogram,", depth_label)))



# Step 3 - Calculating covariance three ways ------

# How much should each core count when we predict a new place?
# None   - every core counts the same (the average)
# IDW    - closer cores count more:   weight = 1 / distance ^ power
# Kriging - the variogram from Step 2 decides the weights

# We test each one the same way: hide one core, predict it from the other 11,
# and see how far off we are. We work on the log scale, so the error is a ratio (0.1 = about 10% off)

# 3a. None - the average
# We average the four site averages, so a site with more cores does not count more
pooled_error <- c()

for (i in 1:nrow(core_data)) {
  train <- core_data[-i, ]
  test <- core_data[i, ]

  site_means_i <- tapply(train$stock, train$Site.ID, mean)
  pooled_error[i] <- log(mean(site_means_i)) - test$log_stock
}

# 3b. IDW - a bigger power gives the nearest core more of the say. We try three powers
idw_powers <- c(1, 2, 3)
idw_scores <- data.frame(power = idw_powers, log_rmse = NA)

for (j in 1:length(idw_powers)) {

  idw_error <- c()

  for (i in 1:nrow(core_data)) {
    train <- core_data[-i, ]
    test <- core_data[i, ]

    predicted <- idw(log_stock ~ 1, locations = train, newdata = test, idp = idw_powers[j], debug.level = 0)
    idw_error[i] <- predicted$var1.pred - test$log_stock
  }

  idw_scores$log_rmse[j] <- sqrt(mean(idw_error^2))
}

print(idw_scores)

# Keep the power with the smallest error, and run the test once more to keep its errors
best_power <- idw_scores$power[which.min(idw_scores$log_rmse)]
idw_error <- c()

for (i in 1:nrow(core_data)) {
  train <- core_data[-i, ]
  test <- core_data[i, ]

  predicted <- idw(log_stock ~ 1, locations = train, newdata = test, idp = best_power, debug.level = 0)
  idw_error[i] <- predicted$var1.pred - test$log_stock
}

# 3c. Kriging - each time we refit the height of the curve with the 11 cores we can see
kriging_error <- c()

for (i in 1:nrow(core_data)) {
  train <- core_data[-i, ]
  test <- core_data[i, ]

  variogram_i <- variogram(log_stock ~ 1, locations = train, cutoff = 1500, width = 250)
  curve_i <- variogramLine(matern_model, dist_vector = variogram_i$dist)$gamma
  stretch_i <- sum(variogram_i$np * curve_i * variogram_i$gamma) / sum(variogram_i$np * curve_i^2)

  model_i <- matern_model
  model_i$psill <- model_i$psill * stretch_i

  predicted <- krige(log_stock ~ 1, locations = train, newdata = test, model = model_i, debug.level = 0)
  kriging_error[i] <- predicted$var1.pred - test$log_stock
}



# Step 4 - Which one predicts hidden cores best? ------

# RMSE on the log scale: 0.37 means a typical error of about 37% (exp(0.37) = 1.45 times)
comparison_scores <- data.frame(
  method = c("Pooled mean", "IDW", "Matérn"),
  log_rmse = c(sqrt(mean(pooled_error^2)), sqrt(mean(idw_error^2)), sqrt(mean(kriging_error^2))),
  mae_kg_m2 = c(
    mean(abs(core_data$stock * exp(pooled_error) - core_data$stock)),
    mean(abs(core_data$stock * exp(idw_error) - core_data$stock)),
    mean(abs(core_data$stock * exp(kriging_error) - core_data$stock))
  )
)

print(comparison_scores)

# Predicted against measured, for each hidden core
hidden_cores <- rbind(
  data.frame(method = "Pooled mean", site = core_data$Site.ID, observed = core_data$stock, predicted = core_data$stock * exp(pooled_error)),
  data.frame(method = "IDW", site = core_data$Site.ID, observed = core_data$stock, predicted = core_data$stock * exp(idw_error)),
  data.frame(method = "Matérn", site = core_data$Site.ID, observed = core_data$stock, predicted = core_data$stock * exp(kriging_error))
)

print(
  ggplot(hidden_cores, aes(observed, predicted, colour = site)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
    geom_point(size = 2.6) +
    facet_wrap(~ method, nrow = 1) +
    labs(title = "Hidden core predictions", x = "Measured (kg C/m²)", y = "Predicted (kg C/m²)", colour = "Site") +
    theme_minimal()
)



# Step 5 - Introducing the prediction grid, and making the maps ------

# A grid of square cells over the AOI. Each cell gets one prediction
cells <- st_sf(geometry = st_make_grid(aoi, cellsize = cell_size_m, square = TRUE)) |>
  st_filter(aoi) |>
  mutate(cell_id = row_number())

# The middle of each cell is where we predict
pred_points <- st_point_on_surface(cells)

print(
  ggplot() +
    geom_sf(data = cells, fill = NA, colour = "grey80") +
    geom_sf(data = core_data, colour = "red", size = 2) +
    labs(title = paste0("The prediction grid, ", nrow(cells), " cells of ", cell_size_m, " m")) +
    theme_minimal()
)

# Save the grid. Parts 2B to 2D use it too
st_write(cells, file.path(output_folder, "prediction_grid.gpkg"), delete_layer = TRUE, quiet = TRUE)

# The models predict the log of the stock. exp() alone gives the median (the typical value)
# For the mean, which we can add up over area and depth: exp(log prediction + variance / 2)

# None - the average is already a mean of the stocks, so it needs no back-transform
pooled_map <- cells
pooled_map$stock_pred <- mean(tapply(core_data$stock, core_data$Site.ID, mean))

# IDW - with all of the cores. IDW has no variance of its own, so we use the squared error on hidden cores
idw_prediction <- idw(log_stock ~ 1, locations = core_data, newdata = pred_points, idp = best_power, debug.level = 0)
idw_variance <- mean(idw_error^2)

idw_map <- cells
idw_map$stock_pred <- exp(idw_prediction$var1.pred + idw_variance / 2)

# Kriging - with all of the cores. Kriging gives a variance for every cell (var1.var)
kriging_prediction <- krige(log_stock ~ 1, locations = core_data, newdata = pred_points, model = matern_model, debug.level = 0)

kriging_map <- cells
kriging_map$stock_pred <- exp(kriging_prediction$var1.pred + kriging_prediction$var1.var / 2)

# The three maps side by side, on the same colour scale
map_panels <- bind_rows(
  mutate(pooled_map, method = "Pooled mean"),
  mutate(idw_map, method = "IDW"),
  mutate(kriging_map, method = "Matérn")
)

comparison_map <- ggplot(map_panels) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = boundary, fill = NA, colour = "grey20", linetype = "dashed", linewidth = 0.3) +
  geom_sf(data = core_data, shape = 21, fill = "white", size = 1.8) +
  facet_wrap(~ method, nrow = 1) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) +
  labs(title = paste("Three maps from our cores,", depth_label)) +
  theme_void()

print(comparison_map)

# The best method has the smallest error on hidden cores
best_method <- comparison_scores$method[which.min(comparison_scores$log_rmse)]
print(best_method)

best_plot <- ggplot(filter(map_panels, method == best_method)) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste0("Best method: ", best_method, ", ", depth_label)) +
  theme_minimal()

print(best_plot)



# Step 6 - Save ------

write_csv(comparison_scores, file.path(output_folder, paste0("model_rmse_", depth_name, ".csv")))
st_write(map_panels, file.path(output_folder, "stock_maps.gpkg"), layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")), comparison_map, width = 10, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("best_model_", depth_name, ".png")), best_plot, width = 7, height = 6, dpi = 200)

# Save the variogram too, it is the answer to Step 2
png(file.path(output_folder, paste0("variogram_", depth_name, ".png")), width = 1400, height = 1000, res = 200)
print(plot(variogram_data, matern_model, main = paste("Variogram,", depth_label)))
dev.off()

# What we found (0-15 cm):
# The variogram is close to flat - nearby cores are not much more alike than far apart ones
# So the average beats IDW and kriging on hidden cores (0.37 against 0.41 and 0.42)
