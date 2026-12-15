# Part 2.5 - An AlphaEarth prior from reference cores, updated with our cores

# The idea in two stages:
# Stage 1 - Learn from the tidal marsh cores (Janousek et al.) what places that LOOK like
#           ours (in AlphaEarth) usually hold. This gives a prior map, our first guess
# Stage 2 - Update that first guess with our 12 cores, using inlabru and then sdmTMB

# Everything is on the log scale, where we assume normal (Gaussian) distributions

library(dplyr)
library(readr)
library(sf)
library(terra)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)


mapping_file <- "outputs/script1/stock_increments.csv"
grid_file <- "outputs/script2_local/prediction_grid.gpkg"
boundary_file <- "data/boundary/Chem1.geojson"
reference_locations_file <- "data/reference/janousek_core_locations.csv.gz"
reference_profiles_file <- "data/reference/janousek_profiles_v1.csv.gz"
reference_layers_file <- "data/reference/janousek_layers_v1.csv.gz"
reference_alphaearth_file <- "data/covariates/alphaearth_2024_janousek_cores.csv"
local_alphaearth_raster <- "data/covariates/alphaearth_2024_aoi.tif"
output_folder <- "outputs/script2.5_alphaearth_prior"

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

  # Only use reference cores from the same ecosystem: EM is emergent (tidal) marsh
  reference_ecosystem <- "EM"
}
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)



# STAGE 1 - THE PRIOR ------------------------------

# Step 1 - Reference stocks for our depth interval ------

# The layers table has the carbon stock of every sample layer in every core
layers <- read.csv(reference_layers_file)

# Add up the layers inside our interval, e.g. 15-30 cm
# A layer that crosses the top or bottom only counts the part inside the interval
reference_stocks <- layers |>
  filter(!is.na(OrgC_Stock_kgm2)) |>
  arrange(profile_uid, upper_depth) |>
  group_by(profile_uid) |>
  summarise(
    top = min(upper_depth),
    bottom = max(lower_depth),
    gaps = sum(upper_depth[-1] != lower_depth[-n()]),
    stock = sum(OrgC_Stock_kgm2 * pmax(0, pmin(lower_depth, depth_bottom) - pmax(upper_depth, depth_top)) / layer_thickness_cm)
  ) |>
  # Keep cores that cover the whole interval with no gaps
  filter(top <= depth_top, bottom >= depth_bottom, gaps == 0, stock > 0)

# Step 2 - Link each reference core to its estuary and its AlphaEarth values ------

# The tables do not share an ID, but they share coordinates
locations <- read.csv(reference_locations_file)
locations <- locations |>
  filter(ecosystem != "Ecosystem") |> # the file repeats its header at the bottom
  mutate(
    latitude = as.numeric(latitude),
    longitude = as.numeric(longitude),
    xy = paste(round(latitude, 4), round(longitude, 4)),
    key = paste0(study_id, "/", core_id)
  )

profiles <- read.csv(reference_profiles_file) |>
  mutate(xy = paste(round(latitude, 4), round(longitude, 4))) |>
  filter(source_ecosystem_code == reference_ecosystem)

# Match on the coordinates and the ecosystem
profiles$key <- locations$key[match(paste(profiles$xy, profiles$source_ecosystem_code),
                                    paste(locations$xy, locations$ecosystem))]
profiles$estuary <- locations$estuary_id[match(profiles$key, locations$key)]

reference_alphaearth <- read.csv(reference_alphaearth_file, check.names = FALSE)
embedding_columns <- paste0("var", 1:64)

reference <- profiles |>
  inner_join(reference_stocks, by = "profile_uid") |>
  filter(!is.na(key), key %in% reference_alphaearth$`Core ID`)

reference_embedding <- as.matrix(reference_alphaearth[match(reference$key, reference_alphaearth$`Core ID`), embedding_columns])

reference$log_stock <- log(reference$stock)

print(nrow(reference))
print(length(unique(reference$estuary)))
print(summary(reference$stock))

# Step 3 - How similar does each core look in AlphaEarth? ------

# Each AlphaEarth pixel is a list of 64 numbers. We scale each list to a length of 1
# Then the similarity of two places is just the sum of their 64 numbers multiplied together
# 1 means they look the same, 0 means they have nothing in common
reference_embedding <- reference_embedding / sqrt(rowSums(reference_embedding^2))
similarity <- reference_embedding %*% t(reference_embedding)
similarity[similarity > 1] <- 1

# Do two cores come from the same estuary? 1 for yes, 0 for no
same_estuary <- outer(reference$estuary, reference$estuary, "==") * 1

# Step 4 - Fit a Gaussian process in AlphaEarth space ------

# Our model for the log stock of reference core i:
#   log stock = average + AlphaEarth effect + estuary effect + noise
# The AlphaEarth effect is a smooth surface over "looks like" space:
#   covariance = embedding_sd^2 * exp(-(1 - similarity) / lengthscale)
# Cores that look alike get similar AlphaEarth effects

# This function scores one set of settings. Lower is a better fit (it is the negative log likelihood)
gp_score <- function(settings) {
  embedding_sd <- exp(settings[1])
  lengthscale <- exp(settings[2])
  estuary_sd <- exp(settings[3])
  noise_sd <- exp(settings[4])
  average <- settings[5]

  covariance <- embedding_sd^2 * exp(-(1 - similarity) / lengthscale) +
    estuary_sd^2 * same_estuary +
    diag(noise_sd^2, nrow(reference))

  # A Cholesky factor is a fast and stable way to work with a big covariance matrix
  L <- chol(covariance)
  scaled <- backsolve(L, reference$log_stock - average, transpose = TRUE)

  sum(log(diag(L))) + 0.5 * sum(scaled^2)
}

# Find the settings with the best score. We start from rough guesses
# The sd and lengthscale are fitted on the log scale, so they stay positive
start <- c(log(0.3), log(0.1), log(0.3), log(0.3), mean(reference$log_stock))
gp_fit <- optim(start, gp_score, method = "Nelder-Mead", control = list(maxit = 3000))

gp_settings <- data.frame(
  setting = c("embedding_sd", "lengthscale", "estuary_sd", "noise_sd", "average"),
  value = c(exp(gp_fit$par[1:4]), gp_fit$par[5])
)
print(gp_settings)

embedding_sd <- exp(gp_fit$par[1])
lengthscale <- exp(gp_fit$par[2])
estuary_sd <- exp(gp_fit$par[3])
noise_sd <- exp(gp_fit$par[4])
average <- gp_fit$par[5]

# How much of the variation does each part explain?
variance_share <- c(embedding = embedding_sd^2, estuary = estuary_sd^2, noise = noise_sd^2)
print(round(variance_share / sum(variance_share), 2))

# Step 5 - Predict the prior at our cores and over the grid ------

# The usual Gaussian process prediction:
#   mean = average + k' K^-1 (y - average)
#   variance = what we expect before data - what the reference cores explain
covariance <- embedding_sd^2 * exp(-(1 - similarity) / lengthscale) +
  estuary_sd^2 * same_estuary +
  diag(noise_sd^2, nrow(reference))
covariance_inverse <- solve(covariance)
weights <- covariance_inverse %*% (reference$log_stock - average)

predict_prior <- function(points) {
  embedding <- as.matrix(terra::extract(alphaearth, vect(points), ID = FALSE))
  embedding <- embedding / sqrt(rowSums(embedding^2))
  similarity_new <- embedding %*% t(reference_embedding)

  # k is the covariance between each new place and each reference core
  k <- embedding_sd^2 * exp(-(1 - similarity_new) / lengthscale)

  prior_mean <- average + as.vector(k %*% weights)
  # A new estuary brings its own estuary effect and noise, so we add those back in
  prior_variance <- embedding_sd^2 - rowSums((k %*% covariance_inverse) * k) + estuary_sd^2 + noise_sd^2

  data.frame(
    prior_mean = prior_mean,
    prior_sd = sqrt(prior_variance),
    best_similarity = apply(similarity_new, 1, max)
  )
}

alphaearth <- terra::rast(local_alphaearth_raster)
names(alphaearth) <- embedding_columns

core_data <- read.csv(mapping_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)
core_data$stock <- core_data[[stock_column]]
core_data$log_stock <- log(core_data$stock)

cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)
pred_points <- st_sf(cell_id = cells$cell_id, geometry = st_point_on_surface(st_geometry(cells)))

core_prior <- predict_prior(core_data)
grid_prior <- predict_prior(pred_points)

core_data <- bind_cols(core_data, core_prior)
pred_points <- bind_cols(pred_points, grid_prior)

# Step 6 - Check the prior against our cores ------

# The prior never saw our cores. How close is it?
print(cor(core_data$prior_mean, core_data$log_stock))
print(mean(core_data$log_stock - core_data$prior_mean))

prior_check_plot <- ggplot(core_data, aes(prior_mean, log_stock)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(aes(colour = Site.ID), size = 2.5) +
  labs(x = "Prior from reference cores (log stock)", y = "Measured (log stock)", colour = "Site",
       title = paste("AlphaEarth prior at our cores,", depth_label)) +
  theme_minimal()

print(prior_check_plot)

# How far might Chemainus sit from the prior? We use the typical prior SD at our cores
level_sd <- mean(core_data$prior_sd)
print(level_sd)



# STAGE 2 - UPDATE THE PRIOR WITH OUR CORES ------------------------------

# Both packages fit:
#   log stock = prior map + level shift + spatial field + noise
# The prior map is fixed (an offset). The level shift is how far Chemainus sits from it
# The spatial field picks up local patches that the prior map misses

# The same mesh and field priors as Part 2.4
boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_buffer(st_union(st_geometry(boundary)), dist = aoi_buffer_m)

mesh <- fm_mesh_2d(
  loc = core_data,
  boundary = aoi,
  max.edge = mesh_max_edge,
  offset = mesh_offset,
  cutoff = mesh_cutoff,
  crs = st_crs(core_data)
)

# The field priors (prior_range_m, prior_sigma, prior_probability) are set at the top



# PART A - inlabru ------

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)

# The noise also gets a prior from the reference cores. Their noise SD was about 0.32
# Without it, inlabru can explain every core with the field and leave almost no noise
# INLA works with precision = 1 / SD^2. A gamma prior with this shape and rate centres on our noise
noise_precision <- 1 / noise_sd^2
noise_shape <- 10
noise_rate <- noise_shape / noise_precision

# The level shift has a normal prior: mean 0, SD level_sd
components <- ~ Intercept(1, prec.linear = 1 / level_sd^2) +
  prior_map(prior_mean, model = "offset") +
  field(geometry, model = spde)

inlabru_fit <- bru(
  components,
  bru_obs(
    stock ~ Intercept + prior_map + field,
    family = "lognormal",
    data = core_data,
    control.family = list(hyper = list(prec = list(prior = "loggamma", param = c(noise_shape, noise_rate))))
  ),
  options = list(num.threads = "1:1")
)
print(summary(inlabru_fit))

inlabru_pred <- predict(
  inlabru_fit,
  newdata = pred_points,
  formula = ~ exp(Intercept + prior_map + field),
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



# PART B - sdmTMB ------

# sdmTMB wants X and Y in kilometres
core_xy <- st_coordinates(core_data) / 1000
pred_xy <- st_coordinates(pred_points) / 1000

sdmtmb_data <- core_data |>
  st_drop_geometry() |>
  mutate(X = core_xy[, 1], Y = core_xy[, 2])

sdmtmb_grid <- data.frame(X = pred_xy[, 1], Y = pred_xy[, 2])

# The same mesh as inlabru, with its corners changed to kilometres
mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL
sdmtmb_mesh <- make_mesh(sdmtmb_data, xy_cols = c("X", "Y"), mesh = mesh_km)

# Here we model log(stock) directly with a normal distribution
# This is the same model inlabru fits, and its baseline is already the median
# sdmTMB priors must be centred on zero, which is why the prior map goes in as an offset
sdmtmb_fit <- sdmTMB(
  log_stock ~ 1,
  data = sdmtmb_data,
  mesh = sdmtmb_mesh,
  family = gaussian(),
  spatial = "on",
  offset = sdmtmb_data$prior_mean,
  priors = sdmTMBpriors(
    b = normal(0, level_sd),
    matern_s = pc_matern(
      range_gt = prior_range_m / 1000,
      range_prob = prior_probability,
      sigma_lt = prior_sigma,
      sigma_prob = prior_probability
    )
  )
)
print(sdmtmb_fit)
sanity(sdmtmb_fit)

# Like Part 2.4, if the field goes to zero we fit again without it
sdmtmb_settings <- tidy(sdmtmb_fit, effects = "ran_pars")
field_sd <- sdmtmb_settings$estimate[sdmtmb_settings$term == "sigma_O"]

sdmtmb_final <- sdmtmb_fit

if (field_sd < 0.01) {
  print("The spatial field is zero, fitting again without it")
  sdmtmb_final <- sdmTMB(
    log_stock ~ 1,
    data = sdmtmb_data,
    family = gaussian(),
    spatial = "off",
    offset = sdmtmb_data$prior_mean,
    priors = sdmTMBpriors(b = normal(0, level_sd))
  )
}

sdmtmb_pred <- predict(sdmtmb_final, newdata = sdmtmb_grid, offset = pred_points$prior_mean, se_fit = TRUE)

sdmtmb_map <- cells |>
  mutate(
    method = "sdmTMB",
    stock_pred = exp(sdmtmb_pred$est),
    stock_lower = exp(sdmtmb_pred$est - 1.96 * sdmtmb_pred$est_se),
    stock_upper = exp(sdmtmb_pred$est + 1.96 * sdmtmb_pred$est_se)
  )



# PART C - Compare the prior and the two updates ------

prior_map <- cells |>
  mutate(
    method = "Prior (reference cores)",
    stock_pred = exp(pred_points$prior_mean),
    stock_lower = exp(pred_points$prior_mean - 1.96 * pred_points$prior_sd),
    stock_upper = exp(pred_points$prior_mean + 1.96 * pred_points$prior_sd)
  )

all_maps <- bind_rows(prior_map, inlabru_map, sdmtmb_map) |>
  mutate(method = factor(method, levels = c("Prior (reference cores)", "inlabru", "sdmTMB")))

level_shift <- c(
  inlabru_fit$summary.fixed["Intercept", "0.5quant"],
  tidy(sdmtmb_final)$estimate
)

summary_table <- all_maps |>
  st_drop_geometry() |>
  group_by(method) |>
  summarise(
    lowest_stock = min(stock_pred),
    middle_stock = median(stock_pred),
    highest_stock = max(stock_pred),
    mean_interval_width = mean(stock_upper - stock_lower)
  )
summary_table$level_shift <- c(NA, level_shift)

print(as.data.frame(summary_table))

comparison_plot <- ggplot(all_maps) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, shape = 21, fill = "white", size = 1.8) +
  facet_wrap(~ method, nrow = 1) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) +
  labs(title = paste("AlphaEarth prior and the update with our cores,", depth_label)) +
  theme_minimal()

print(comparison_plot)

write_csv(gp_settings, file.path(output_folder, paste0("gp_settings_", depth_name, ".csv")))
write_csv(st_drop_geometry(core_data), file.path(output_folder, paste0("core_priors_", depth_name, ".csv")))
write_csv(summary_table, file.path(output_folder, paste0("summary_", depth_name, ".csv")))
st_write(all_maps, file.path(output_folder, "maps.gpkg"), layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("prior_check_", depth_name, ".png")), prior_check_plot, width = 7, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("maps_", depth_name, ".png")), comparison_plot, width = 11, height = 5, dpi = 200)
