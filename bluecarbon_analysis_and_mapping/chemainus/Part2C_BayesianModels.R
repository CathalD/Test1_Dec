# =========================================================================================

# Part 2C - Bayesian models: how can prior information help us make better predictions?

# =========================================================================================



# In this script:
# 1. The prediction grid as a mesh
# 2. Assessign spatial erlationships with a Matérn covariance kernel
# 3. Incorporating prior information, and fitting the model (inlabru)
# 4. Testing prior assumptions - does the answer change if we change the prior?
# 5. Making the map
# 6. The same model using the sdmTMB package
# 7. (optional) Comparing the outputs

# Why both packages?
# inlabru runs seperately out of R, and it can crash because of this
# sdmTMB is slower and does not apply the INLA methodlogy that allows iterations of the analysis, but its fine.

# inlabru - averages over all of the likely settings for the field (Bayesian)

# sdmTMB  - finds the single best setting for the field (maximum likelihood)

# Set up the scripts:

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)

stocks_file <- "outputs/part1_stocks/stock_increments.csv"
grid_file <- "outputs/part2a_spatial/prediction_grid.gpkg"
output_folder <- "outputs/part2c_bayesian"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# The stock column for our depth interval, e.g. stock_0_15
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)


# ==============================================================

# Step 1 - Turn the prediction grid into a triangulation mesh

# ==============================================================


# Import the same core data and prediction grid used in Part 2A
core_data <- read.csv(stocks_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

core_data$stock <- core_data[[stock_column]]

cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)

pred_points <- st_sf(
  cell_id = cells$cell_id,
  geometry = st_point_on_surface(st_geometry(cells))
)

boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()

# Added a buffer to the AOi because I made it too small
aoi <- st_buffer(st_union(st_geometry(boundary)), dist = aoi_buffer_m)


# Here the continuations spatial field (carbon stock), is estimated at the corners of a net of trianglular features (the mesh),
# Predictions are then filled in across each triangle

mesh <- fm_mesh_2d(
  loc = core_data,
  boundary = aoi,
  max.edge = mesh_max_edge,
  offset = mesh_offset,
  cutoff = mesh_cutoff,
  crs = st_crs(core_data)
)

mesh_plot <- ggplot() +
  geom_fm(data = mesh) +
  geom_sf(data = core_data, colour = "red", size = 2) +
  labs(title = paste("The mesh,", mesh$n, "corners")) +
  theme_minimal()

print(mesh_plot)



# ==================================================================================

# Step 2 - Assess spatial relationships using the Matern Covariance Model ------

# ===================================================================================


# two assumptions we are going to test to see which makes the most sense for our dataL

# 1 is the Range - which is the distance where two places are only about 13% alike (correlation 0.13)
# 2 is called Sigma - which is how much the field goes up and down

# Here is the curve for a range of 100m, 300 m 500, 1000 m
distance_m <- seq(0, 2000, by = 10)
matern_curves <- rbind(
  data.frame(distance_m = distance_m, range = "300 m", correlation = (sqrt(8) * distance_m / 300) * besselK(pmax(sqrt(8) * distance_m / 300, 1e-10), 1)),
  data.frame(distance_m = distance_m, range = "1000 m", correlation = (sqrt(8) * distance_m / 1000) * besselK(pmax(sqrt(8) * distance_m / 1000, 1e-10), 1)),
  data.frame(distance_m = distance_m, range = "500 m", correlation = (sqrt(8) * distance_m / 500) * besselK(pmax(sqrt(8) * distance_m / 500, 1e-10), 1)),
  data.frame(distance_m = distance_m, range = "100 m", correlation = (sqrt(8) * distance_m / 100) * besselK(pmax(sqrt(8) * distance_m / 100, 1e-10), 1))
)

print(
  ggplot(matern_curves, aes(distance_m, correlation, colour = range)) +
    geom_line(linewidth = 1) +
    labs(x = "Distance between two places (m)", y = "Correlation", colour = "Range") +
    theme_minimal()
)


# ========================================================================================

# Step 3 - Incorporating prior information, and fitting the model ------

# =======================================================================================

# Now we solve the matern kernel using stochastic partial differential equations form the inalbru package over our mesh

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)

# Then we define the model components
components <- ~ Intercept(1) + field(geometry, model = spde)

observations <- bru_obs(
  stock ~ Intercept + field,
  family = "lognormal",
  data = core_data
)



# This function will crash if you cannot get INLA running


inlabru_fit <- bru(components, observations, options = list(num.threads = "1:1"))
print(summary(inlabru_fit))



# If this function crashed, please go to step 6 to try the other package that implements this step

# ===================================================

# Step 4 - Testing prior assumptions ------

# ===================================================

range_m <- seq(10, 3000, by = 10)
lambda <- -log(prior_probability) * prior_range_m

range_prior <- data.frame(range_m = range_m, density = lambda / range_m^2 * exp(-lambda / range_m), belief = "Prior")

range_posterior <- as.data.frame(inlabru_fit$marginals.hyperpar$`Range for field`)
range_posterior <- data.frame(range_m = range_posterior$x, density = range_posterior$y, belief = "Posterior")
range_posterior <- filter(range_posterior, range_m <= 3000)

# If the two curves look the same, our 12 cores did not tell us much about the range
prior_plot <- ggplot(rbind(range_prior, range_posterior), aes(range_m, density, colour = belief)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c(Prior = "grey55", Posterior = "#1b7837")) +
  labs(x = "Range (m)", y = "Density", colour = NULL,
       title = paste("What we believed about the range, before and after the cores,", depth_label)) +
  theme_minimal()

print(prior_plot)

# Adjust the prior and fit again
# If the map changes a lot, the answer comes from our prior, not from our cores
prior_test <- data.frame(prior_range_m = c(100, 300, 1000))
prior_test$range_m <- NA
prior_test$field_sigma <- NA
prior_test$noise_sd <- NA
prior_test$middle_stock <- NA

# AI helped write this for loop
for (j in 1:nrow(prior_test)) {

  spde_j <- inla.spde2.pcmatern(
    mesh = mesh,
    prior.range = c(prior_test$prior_range_m[j], prior_probability),
    prior.sigma = c(prior_sigma, prior_probability)
  )

  fit_j <- bru(
    ~ Intercept(1) + field(geometry, model = spde_j),
    bru_obs(stock ~ Intercept + field, family = "lognormal", data = core_data),
    options = list(num.threads = "1:1")
  )

  pred_j <- predict(
    fit_j,
    newdata = pred_points,
    formula = ~ exp(Intercept + field + 1 / (2 * Precision_for_the_lognormal_observations)),
    n.samples = n_samples,
    seed = seed
  )

  prior_test$range_m[j] <- fit_j$summary.hyperpar["Range for field", "0.5quant"]
  prior_test$field_sigma[j] <- fit_j$summary.hyperpar["Stdev for field", "0.5quant"]
  prior_test$noise_sd[j] <- 1 / sqrt(fit_j$summary.hyperpar[1, "0.5quant"])
  prior_test$middle_stock[j] <- median(pred_j$mean)
}

print(prior_test)


# ================================================

# Step 5 - Use the predictions to make a new map --

# =====================================================

inlabru_pred <- predict(
  inlabru_fit,
  newdata = pred_points,
  formula = ~ exp(Intercept + field + 1 / (2 * Precision_for_the_lognormal_observations)),
  n.samples = n_samples,
  seed = seed
)

inlabru_map <- cells |>
  mutate(
    method = "inlabru",
    stock_pred = inlabru_pred$mean,
    stock_lower = inlabru_pred$q0.025,
    stock_upper = inlabru_pred$q0.975
  )

inlabru_plot <- ggplot(inlabru_map) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste("inlabru stock prediction,", depth_label)) +
  theme_minimal()

print(inlabru_plot)



# ========================================================================

# Step 6 - The steps above but with the sdmTMB package

# ===========================================================================

# Put the data in the sdmTMB format: Data frame with X and Y in kilometres
core_xy <- st_coordinates(core_data) / 1000
pred_xy <- st_coordinates(pred_points) / 1000

sdmtmb_data <- core_data |>
  st_drop_geometry() |>
  mutate(X = core_xy[, 1], Y = core_xy[, 2])

sdmtmb_grid <- data.frame(cell_id = pred_points$cell_id, X = pred_xy[, 1], Y = pred_xy[, 2])

# The same mesh that inlabru used, with its corners changed to kilometres, and the same priors
mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL
sdmtmb_mesh <- make_mesh(sdmtmb_data, xy_cols = c("X", "Y"), mesh = mesh_km)
plot(sdmtmb_mesh)

sdmtmb_priors <- sdmTMBpriors(
  matern_s = pc_matern(
    range_gt = prior_range_m / 1000, # in kilometres
    range_prob = prior_probability,
    sigma_lt = prior_sigma,
    sigma_prob = prior_probability
  )
)


# Fit the model. spatial = "on" adds the field, so we only write the intercept (1)
sdmtmb_fit <- sdmTMB(
  stock ~ 1,
  data = sdmtmb_data,
  mesh = sdmtmb_mesh,
  family = lognormal(link = "log"),
  spatial = "on",
  priors = sdmtmb_priors
)
print(sdmtmb_fit)
sanity(sdmtmb_fit)

# Look at the field settings. sigma_O is how much the field goes up and down
sdmtmb_settings <- tidy(sdmtmb_fit, effects = "ran_pars")
print(sdmtmb_settings)
field_sd <- sdmtmb_settings$estimate[sdmtmb_settings$term == "sigma_O"]

sdmtmb_final <- sdmtmb_fit

final_settings <- tidy(sdmtmb_final, effects = "ran_pars")
noise_sd <- final_settings$estimate[final_settings$term == "phi"]

# ----
# Use the model parameters to predict across mesh ===
# ---

sdmtmb_pred <- predict(sdmtmb_final, newdata = sdmtmb_grid, se_fit = TRUE)

sdmtmb_map <- cells |>
  mutate(
    method = "sdmTMB",
    stock_pred = exp(sdmtmb_pred$est),
    stock_lower = exp(sdmtmb_pred$est - 1.96 * sdmtmb_pred$est_se),
    stock_upper = exp(sdmtmb_pred$est + 1.96 * sdmtmb_pred$est_se)
  )

sdmtmb_plot <- ggplot(sdmtmb_map) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste("sdmTMB stock prediction,", depth_label)) +
  theme_minimal()

print(sdmtmb_plot)

# ==========================================

# ====== (Optional) -Step 7 - Compare outputs

# ================================================

both_maps <- bind_rows(inlabru_map, sdmtmb_map)

comparison_table <- both_maps |>
  st_drop_geometry() |>
  group_by(method) |>
  summarise(
    lowest_stock = min(stock_pred),
    middle_stock = median(stock_pred),
    highest_stock = max(stock_pred),
    mean_interval_width = mean(stock_upper - stock_lower)
  )

# The noise and the field settings from each package
inlabru_settings <- inlabru_fit$summary.hyperpar
comparison_table$noise_sd <- c(1 / sqrt(inlabru_settings[1, "0.5quant"]), noise_sd)
comparison_table$field_range_m <- c(
  inlabru_settings["Range for field", "0.5quant"],
  sdmtmb_settings$estimate[sdmtmb_settings$term == "range"] * 1000 # back to metres
)
comparison_table$field_sigma <- c(
  inlabru_settings["Stdev for field", "0.5quant"],
  field_sd
)

print(as.data.frame(comparison_table))

comparison_plot <- ggplot(both_maps) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, shape = 21, fill = "white", size = 1.8) +
  facet_wrap(~ method, nrow = 1) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) +
  labs(title = paste("Same model, two packages,", depth_label)) +
  theme_minimal()

print(comparison_plot)



# Step 7 - Save ------

# The maps go in outputs/maps, one folder and one geopackage for each model, ready for ArcGIS or QGIS
# Each geopackage has one layer for each depth interval, e.g. stock_0_15
dir.create("outputs/maps/inlabru", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/maps/sdmTMB", recursive = TRUE, showWarnings = FALSE)
st_write(inlabru_map, "outputs/maps/inlabru/inlabru_stock.gpkg", layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
st_write(sdmtmb_map, "outputs/maps/sdmTMB/sdmTMB_stock.gpkg", layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
write_csv(comparison_table, file.path(output_folder, paste0("model_comparison_", depth_name, ".csv")))
write_csv(prior_test, file.path(output_folder, paste0("prior_test_", depth_name, ".csv")))

ggsave(file.path(output_folder, "mesh.png"), mesh_plot, width = 7, height = 6, dpi = 200)
ggsave(file.path(output_folder, paste0("range_prior_posterior_", depth_name, ".png")), prior_plot, width = 8, height = 4.5, dpi = 200)
ggsave(file.path(output_folder, paste0("inlabru_stock_", depth_name, ".png")), inlabru_plot, width = 7, height = 6, dpi = 200)
ggsave(file.path(output_folder, paste0("sdmTMB_stock_", depth_name, ".png")), sdmtmb_plot, width = 7, height = 6, dpi = 200)
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")), comparison_plot, width = 9, height = 5, dpi = 200)

