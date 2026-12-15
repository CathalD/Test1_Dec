# Part 2.4 - Bayesian spatial model for one depth, with two packages

# Both packages fit the same model:
#   log(stock) at a place = intercept + spatial field + noise
# The spatial field is a smooth surface. Places close together get similar values

# inlabru - averages over all of the likely settings for the field (Bayesian)
# sdmTMB  - finds the single best setting for the field (maximum likelihood)

# First we set up what they share, then we run the same 5 steps for each one

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)


mapping_file <- "outputs/script1/stock_increments.csv"
grid_file <- "outputs/script2_local/prediction_grid.gpkg"
boundary_file <- "data/boundary/Chem1.geojson"
output_folder <- "outputs/script2.4_inlabru"

# These settings can also be set in run_analysis.R
# If you run this script on its own, the values below are used
if (!exists("use_run_settings")) {
  analysis_crs <- 32610

  # Choose the depth interval: 0-15, 15-30, 30-50 or 50-100 (cm)
  depth_top <- 0
  depth_bottom <- 15

  # The mesh - small triangles in our area, bigger ones outside of it (metres)
  aoi_buffer_m <- 400
  mesh_max_edge <- c(100, 500)
  mesh_offset <- c(100, 500)
  mesh_cutoff <- 20

  # The priors for the spatial field
  # Range - 5% chance it is under 300 m. Sigma - 5% chance it is over 2 (log scale)
  prior_range_m <- 300
  prior_sigma <- 2
  prior_probability <- 0.05

  # Prediction draws for inlabru, and the random seed so results repeat
  n_samples <- 500
  seed <- 42L
}
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)


# Shared set up ------

# Load the same cores and prediction grid used in Part 2.1
core_data <- read.csv(mapping_file) |>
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

aoi <- st_buffer(st_union(st_geometry(boundary)), dist = aoi_buffer_m)

# The mesh is a net of triangles. The spatial field is estimated at the corners
# Small triangles in our area, and bigger ones outside of it
mesh <- fm_mesh_2d(
  loc = core_data,
  boundary = aoi,
  max.edge = mesh_max_edge,
  offset = mesh_offset,
  cutoff = mesh_cutoff,
  crs = st_crs(core_data)
)

print(
  ggplot() +
    geom_fm(data = mesh) +
    geom_sf(data = core_data, colour = "red", size = 2) +
    labs(title = "Mesh used by both packages") +
    theme_minimal()
)

# The priors, what we believe before we see the data. Both packages use these
# Range - the distance where places stop being similar
# Sigma - how much the field goes up and down (log scale)
# The values are set at the top: prior_range_m, prior_sigma and prior_probability



# PART A - inlabru ------------------------------

# Step 1 - Put the data in the format the package wants
# inlabru reads the locations right from the sf geometry
inlabru_data <- core_data

# Step 2 - Define the spatial field with the mesh and priors
spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)

# Step 3 - Fit the model
# First name the pieces of the model, then say how they add up
components <- ~ Intercept(1) + field(geometry, model = spde)

observations <- bru_obs(
  stock ~ Intercept + field,
  family = "lognormal",
  data = inlabru_data
)

inlabru_fit <- bru(components, observations, options = list(num.threads = "1:1"))
print(summary(inlabru_fit))

# Step 4 - Predict over the grid
# Take 500 draws from the model, and turn each one back to stock units
inlabru_pred <- predict(
  inlabru_fit,
  newdata = pred_points,
  formula = ~ exp(Intercept + field),
  n.samples = n_samples,
  seed = seed
)

inlabru_map <- cells |>
  mutate(
    method = "inlabru",
    stock_pred = inlabru_pred$median,
    stock_lower = inlabru_pred$q0.025,
    stock_upper = inlabru_pred$q0.975
  )

# Step 5 - Draw and save the stock surface
inlabru_plot <- ggplot(inlabru_map) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste("inlabru stock prediction,", depth_label)) +
  theme_minimal()

print(inlabru_plot)

st_write(inlabru_map, file.path(output_folder, "inlabru_stock.gpkg"), layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("inlabru_stock_", depth_name, ".png")),
       inlabru_plot, width = 7, height = 6, dpi = 200)



# PART B - sdmTMB ------------------------------

# Step 1 - Put the data in the format the package wants
# sdmTMB wants a plain data frame with X and Y columns, in kilometres
core_xy <- st_coordinates(core_data) / 1000
pred_xy <- st_coordinates(pred_points) / 1000

sdmtmb_data <- core_data |>
  st_drop_geometry() |>
  mutate(X = core_xy[, 1], Y = core_xy[, 2])

sdmtmb_grid <- data.frame(cell_id = pred_points$cell_id, X = pred_xy[, 1], Y = pred_xy[, 2])

# Step 2 - Define the spatial field with the mesh and priors
# We give it the same mesh that inlabru used, with its corners changed to kilometres
mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL
sdmtmb_mesh <- make_mesh(sdmtmb_data, xy_cols = c("X", "Y"), mesh = mesh_km)

sdmtmb_priors <- sdmTMBpriors(
  matern_s = pc_matern(
    range_gt = prior_range_m / 1000, # in kilometres
    range_prob = prior_probability,
    sigma_lt = prior_sigma,
    sigma_prob = prior_probability
  )
)

# Step 3 - Fit the model
# spatial = "on" adds the field, so we only write the intercept (1)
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

# If sigma_O is zero, the best fit is a flat field. The sanity check says to leave it out
# So we fit again with only the intercept, which gives the same map with a working error
sdmtmb_final <- sdmtmb_fit

if (field_sd < 0.01) {
  print("The spatial field is zero, fitting again without it")
  sdmtmb_final <- sdmTMB(
    stock ~ 1,
    data = sdmtmb_data,
    family = lognormal(link = "log"),
    spatial = "off"
  )
}

# Step 4 - Predict over the grid
# sdmTMB predicts the mean of a lognormal, but inlabru above gives the median
# Taking away half of the noise variance turns the mean into the median
final_settings <- tidy(sdmtmb_final, effects = "ran_pars")
noise_sd <- final_settings$estimate[final_settings$term == "phi"]
mean_to_median <- noise_sd^2 / 2

# est is the prediction on the log scale, and est_se is its standard error
sdmtmb_pred <- predict(sdmtmb_final, newdata = sdmtmb_grid, se_fit = TRUE)

sdmtmb_map <- cells |>
  mutate(
    method = "sdmTMB",
    stock_pred = exp(sdmtmb_pred$est - mean_to_median),
    stock_lower = exp(sdmtmb_pred$est - mean_to_median - 1.96 * sdmtmb_pred$est_se),
    stock_upper = exp(sdmtmb_pred$est - mean_to_median + 1.96 * sdmtmb_pred$est_se)
  )

# Step 5 - Draw and save the stock surface
sdmtmb_plot <- ggplot(sdmtmb_map) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, colour = "black", size = 1.5) +
  scale_fill_viridis_c(name = "kg C/m²") +
  labs(title = paste("sdmTMB stock prediction,", depth_label)) +
  theme_minimal()

print(sdmtmb_plot)

st_write(sdmtmb_map, file.path(output_folder, "sdmTMB_stock.gpkg"), layer = paste0("stock_", depth_name),
         delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("sdmTMB_stock_", depth_name, ".png")),
       sdmtmb_plot, width = 7, height = 6, dpi = 200)



# PART C - Compare the two ------------------------------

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

write_csv(comparison_table, file.path(output_folder, paste0("model_comparison_", depth_name, ".csv")))
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")),
       comparison_plot, width = 9, height = 5, dpi = 200)
