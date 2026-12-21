# ===========================================================

# Part 2D - Can prior data help us make better predictions?

# =============================================================



# In this script:
# 1. Bring in the Janousek data (made in Part 0)
# 2. How much should each core influence a prediction? Equally? Proportional to similarity?
# 3. Similarity: Filters, embedding space - give more weight to cores that score higher similarity
# 4. Which prior is closer to our core data?
# 5. Combining embedding space with geographic space: update the prior with our cores and a Matérn field
# 6. Compare the prior and the updated maps


# Setting up the script:

library(dplyr)
library(readr)
library(sf)
library(terra)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)

stocks_file <- "outputs/part1_stocks/stock_increments.csv"
grid_file <- "outputs/part2a_spatial/prediction_grid.gpkg"
reference_file <- "outputs/part0_reference/reference_cores.csv"
local_alphaearth_raster <- alphaearth_file
output_folder <- "outputs/part2d_prior_data"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# The stock column for our depth interval, e.g. stock_0_15
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)



# =============================================================================

# Step 1 - Bring in the External Blue Carbon Data set (Janousek et al (2025))

# ============================================================================

# Bring in the dataframe from Part 0
reference <- read.csv(reference_file)

# Keep only the cores that have a stock for our depth interval
reference$stock <- reference[[stock_column]]
reference <- filter(reference, !is.na(stock))
reference$log_stock <- log(reference$stock)

# Bring in the embeddings data for the reference data
embedding_columns <- paste0("var", 1:64)
reference_embedding <- as.matrix(reference[, embedding_columns])

print(nrow(reference))
print(length(unique(reference$estuary)))
print(summary(reference$stock))

# Bring in the field cores and the prediction grid
core_data <- read.csv(stocks_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)
core_data$stock <- core_data[[stock_column]]
core_data$log_stock <- log(core_data$stock)

cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)
pred_points <- st_sf(cell_id = cells$cell_id, geometry = st_point_on_surface(st_geometry(cells)))



# ===========================================================================

# Step 2 - Calculate average carbon stock and sd for filtered data in the Janousek dataset ------

# ============================================================================


habitat_mean <- mean(reference$log_stock)
habitat_sd <- sd(reference$log_stock)

print(exp(habitat_mean)) # in kg C/m²
print(habitat_sd)

# Every place in the AOI gets the same prior, so it cannot say which parts hold more carbon
core_data$equal_prior <- habitat_mean
pred_points$equal_prior <- habitat_mean


# ==========================================================

# Step 3 - Calculate similarity in embedding data ------

# ==============================================================


# We will use the dot-product to calculate similarity on normalized embeddings data

reference_embedding <- reference_embedding / sqrt(rowSums(reference_embedding^2)) # Normalize the data
similarity <- reference_embedding %*% t(reference_embedding) # calculate dot products

# 3b. Fit a Gaussian process in AlphaEarth space

# Our model for the log stock of reference core i:
#   log stock = average + AlphaEarth effect + noise
# The AlphaEarth effect is a smooth surface over "looks like" space:
#   covariance = embedding_sd^2 * exp(-(1 - similarity) / lengthscale)
# Cores that look alike get similar AlphaEarth effects

# How much of the variation does each part explain?
# MY SETTINGS
similarity_share <- 0.6   # how much of the variation in carbon similarity explains (0 to 1). The rest is noise
lengthscale <- 0.15       # how fast the weight drops as marshes look less alike. Smaller = only close matches count

# The rest comes from the prior data (Step 2)
average <- habitat_mean
embedding_sd <- sqrt(similarity_share) * habitat_sd
noise_sd <- sqrt(1 - similarity_share) * habitat_sd

gp_settings <- data.frame(
  setting = c("similarity_share", "lengthscale", "embedding_sd", "noise_sd", "average"),
  value = c(similarity_share, lengthscale, embedding_sd, noise_sd, average)
)
print(gp_settings)

# 3c. Predict the prior at our cores and over the grid

# The usual Gaussian process prediction:
#   mean = average + k' K^-1 (y - average)
#   variance = what we expect before data - what the reference cores explain
covariance <- embedding_sd^2 * exp(-(1 - similarity) / lengthscale) +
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
  # A new place brings its own noise, so we add that back in
  prior_variance <- embedding_sd^2 - rowSums((k %*% covariance_inverse) * k) + noise_sd^2

  data.frame(
    prior_mean = prior_mean,
    prior_sd = sqrt(prior_variance),
    best_similarity = apply(similarity_new, 1, max)
  )
}

alphaearth <- terra::rast(local_alphaearth_raster)
names(alphaearth) <- embedding_columns

core_prior <- predict_prior(core_data)
grid_prior <- predict_prior(pred_points)

core_data <- bind_cols(core_data, core_prior)
pred_points <- bind_cols(pred_points, grid_prior)

# Step 4 - Which prior is closer to our cores? ------

# Neither prior has seen our cores. We ask two questions:
# Level   - is the prior too high or too low overall? (the average difference)
# Pattern - after fixing the level, how far off is it? (the spread of what is left)
# The equal prior has no pattern, so what is left is just how much our cores vary
equal_difference <- core_data$log_stock - core_data$equal_prior
embedding_difference <- core_data$log_stock - core_data$prior_mean

prior_scores <- data.frame(
  prior = c("Equal weights (habitat mean)", "AlphaEarth similarity"),
  level = c(mean(equal_difference), mean(embedding_difference)),
  log_rmse = c(sqrt(mean(equal_difference^2)), sqrt(mean(embedding_difference^2))),
  log_rmse_after_level = c(sd(equal_difference), sd(embedding_difference))
)

print(prior_scores)

prior_check_plot <- ggplot(core_data, aes(prior_mean, log_stock)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(aes(colour = Site.ID), size = 2.5) +
  labs(x = "Prior from reference cores (log stock)", y = "Measured (log stock)", colour = "Site",
       title = paste("AlphaEarth prior at our cores,", depth_label)) +
  theme_minimal()

print(prior_check_plot)

# How far might Chemainus sit from the prior? We use the typical prior SD at our cores
level_sd_A <- habitat_sd                # Model A: the spread of the Janousek cores
level_sd_B <- mean(core_data$prior_sd)  # Model B: the similarity prior
print(level_sd_A)
print(level_sd_B)



# Step 5 - Combining embedding space with geographic space ------

# Both packages fit:
#   log stock = prior map + level shift + spatial field + noise
# The prior map is fixed (an offset). The level shift is how far Chemainus sits from it
# The spatial field picks up local patches that the prior map misses

# Model A: prior map = equal weights (Step 2)
# Model B: prior map = weights from similarity (Step 3)

# The same mesh and field priors as Part 2C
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



# 5a. inlabru

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)

# The noise also gets a prior from the reference cores. Their noise SD was about 0.29
# Without it, inlabru can explain every core with the field and leave almost no noise
# INLA works with precision = 1 / SD^2. A gamma prior with this shape and rate centres on our noise
noise_precision <- 1 / noise_sd^2
noise_shape <- 10
noise_rate <- noise_shape / noise_precision
noise_prior <- list(hyper = list(prec = list(prior = "loggamma", param = c(noise_shape, noise_rate))))

# The level shift has a normal prior: mean 0, SD level_sd

# Model A
components_A <- ~ Intercept(1, prec.linear = 1 / level_sd_A^2) +
  prior_map(equal_prior, model = "offset") +
  field(geometry, model = spde)

inlabru_fit_A <- bru(
  components_A,
  bru_obs(stock ~ Intercept + prior_map + field, family = "lognormal", data = core_data, control.family = noise_prior),
  options = list(num.threads = "1:1")
)
print(summary(inlabru_fit_A))

# Model B
components_B <- ~ Intercept(1, prec.linear = 1 / level_sd_B^2) +
  prior_map(prior_mean, model = "offset") +
  field(geometry, model = spde)

inlabru_fit_B <- bru(
  components_B,
  bru_obs(stock ~ Intercept + prior_map + field, family = "lognormal", data = core_data, control.family = noise_prior),
  options = list(num.threads = "1:1")
)
print(summary(inlabru_fit_B))

# Adding half of the noise variance turns the median into the mean, as in Part 2C
mean_formula <- ~ exp(Intercept + prior_map + field + 1 / (2 * Precision_for_the_lognormal_observations))

inlabru_pred_A <- predict(inlabru_fit_A, newdata = pred_points, formula = mean_formula, n.samples = n_samples, seed = seed)
inlabru_pred_B <- predict(inlabru_fit_B, newdata = pred_points, formula = mean_formula, n.samples = n_samples, seed = seed)

inlabru_map_A <- cells |>
  mutate(
    model = "A: equal weights",
    method = "inlabru",
    stock_pred = inlabru_pred_A$mean,
    stock_lower = inlabru_pred_A$q0.025,
    stock_upper = inlabru_pred_A$q0.975
  )

inlabru_map_B <- cells |>
  mutate(
    model = "B: similarity weights",
    method = "inlabru",
    stock_pred = inlabru_pred_B$mean,
    stock_lower = inlabru_pred_B$q0.025,
    stock_upper = inlabru_pred_B$q0.975
  )

# Cells with no AlphaEarth values (e.g. open water) have no prior, so they get no prediction
no_prior <- is.na(pred_points$prior_mean)
inlabru_map_B$stock_pred[no_prior] <- NA
inlabru_map_B$stock_lower[no_prior] <- NA
inlabru_map_B$stock_upper[no_prior] <- NA



# 5b. sdmTMB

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

field_prior <- pc_matern(
  range_gt = prior_range_m / 1000,
  range_prob = prior_probability,
  sigma_lt = prior_sigma,
  sigma_prob = prior_probability
)

# Here we model log(stock) directly with a normal distribution
# This is the same model inlabru fits
# sdmTMB priors must be centred on zero, which is why the prior map goes in as an offset

# Model A
sdmtmb_fit_A <- sdmTMB(
  log_stock ~ 1,
  data = sdmtmb_data,
  mesh = sdmtmb_mesh,
  family = gaussian(),
  spatial = "on",
  offset = sdmtmb_data$equal_prior,
  priors = sdmTMBpriors(b = normal(0, level_sd_A), matern_s = field_prior)
)
print(sdmtmb_fit_A)
sanity(sdmtmb_fit_A)

# Model B
sdmtmb_fit_B <- sdmTMB(
  log_stock ~ 1,
  data = sdmtmb_data,
  mesh = sdmtmb_mesh,
  family = gaussian(),
  spatial = "on",
  offset = sdmtmb_data$prior_mean,
  priors = sdmTMBpriors(b = normal(0, level_sd_B), matern_s = field_prior)
)
print(sdmtmb_fit_B)
sanity(sdmtmb_fit_B)

# Like Part 2C, if the field goes to zero we fit again without it
settings_A <- tidy(sdmtmb_fit_A, effects = "ran_pars")
settings_B <- tidy(sdmtmb_fit_B, effects = "ran_pars")
field_sd_A <- settings_A$estimate[settings_A$term == "sigma_O"]
field_sd_B <- settings_B$estimate[settings_B$term == "sigma_O"]

if (field_sd_A < 0.01) {
  print("Model A: the spatial field is zero, fitting again without it")
  sdmtmb_fit_A <- sdmTMB(
    log_stock ~ 1,
    data = sdmtmb_data,
    family = gaussian(),
    spatial = "off",
    offset = sdmtmb_data$equal_prior,
    priors = sdmTMBpriors(b = normal(0, level_sd_A))
  )
}

if (field_sd_B < 0.01) {
  print("Model B: the spatial field is zero, fitting again without it")
  sdmtmb_fit_B <- sdmTMB(
    log_stock ~ 1,
    data = sdmtmb_data,
    family = gaussian(),
    spatial = "off",
    offset = sdmtmb_data$prior_mean,
    priors = sdmTMBpriors(b = normal(0, level_sd_B))
  )
}

sdmtmb_pred_A <- predict(sdmtmb_fit_A, newdata = sdmtmb_grid, offset = pred_points$equal_prior, se_fit = TRUE)
sdmtmb_pred_B <- predict(sdmtmb_fit_B, newdata = sdmtmb_grid, offset = pred_points$prior_mean, se_fit = TRUE)

# est is on the log scale, so exp(est) is the median. Adding half of the noise variance gives the mean
final_A <- tidy(sdmtmb_fit_A, effects = "ran_pars")
final_B <- tidy(sdmtmb_fit_B, effects = "ran_pars")
median_to_mean_A <- final_A$estimate[final_A$term == "phi"]^2 / 2
median_to_mean_B <- final_B$estimate[final_B$term == "phi"]^2 / 2

sdmtmb_map_A <- cells |>
  mutate(
    model = "A: equal weights",
    method = "sdmTMB",
    stock_pred = exp(sdmtmb_pred_A$est + median_to_mean_A),
    stock_lower = exp(sdmtmb_pred_A$est + median_to_mean_A - 1.96 * sdmtmb_pred_A$est_se),
    stock_upper = exp(sdmtmb_pred_A$est + median_to_mean_A + 1.96 * sdmtmb_pred_A$est_se)
  )

sdmtmb_map_B <- cells |>
  mutate(
    model = "B: similarity weights",
    method = "sdmTMB",
    stock_pred = exp(sdmtmb_pred_B$est + median_to_mean_B),
    stock_lower = exp(sdmtmb_pred_B$est + median_to_mean_B - 1.96 * sdmtmb_pred_B$est_se),
    stock_upper = exp(sdmtmb_pred_B$est + median_to_mean_B + 1.96 * sdmtmb_pred_B$est_se)
  )



# Step 6 - Compare the prior and the two updates ------

prior_map_A <- cells |>
  mutate(
    model = "A: equal weights",
    method = "Prior (reference cores)",
    stock_pred = exp(habitat_mean + habitat_sd^2 / 2), # the mean
    stock_lower = exp(habitat_mean - 1.96 * habitat_sd),
    stock_upper = exp(habitat_mean + 1.96 * habitat_sd)
  )

prior_map_B <- cells |>
  mutate(
    model = "B: similarity weights",
    method = "Prior (reference cores)",
    stock_pred = exp(pred_points$prior_mean + pred_points$prior_sd^2 / 2), # the mean
    stock_lower = exp(pred_points$prior_mean - 1.96 * pred_points$prior_sd),
    stock_upper = exp(pred_points$prior_mean + 1.96 * pred_points$prior_sd)
  )

all_maps <- bind_rows(prior_map_A, inlabru_map_A, sdmtmb_map_A, prior_map_B, inlabru_map_B, sdmtmb_map_B) |>
  mutate(method = factor(method, levels = c("Prior (reference cores)", "inlabru", "sdmTMB")))

# In the same order as the rows of the summary table
level_shift <- c(
  NA, inlabru_fit_A$summary.fixed["Intercept", "0.5quant"], tidy(sdmtmb_fit_A)$estimate,
  NA, inlabru_fit_B$summary.fixed["Intercept", "0.5quant"], tidy(sdmtmb_fit_B)$estimate
)

summary_table <- all_maps |>
  st_drop_geometry() |>
  group_by(model, method) |>
  summarise(
    lowest_stock = min(stock_pred, na.rm = TRUE),
    middle_stock = median(stock_pred, na.rm = TRUE),
    highest_stock = max(stock_pred, na.rm = TRUE),
    mean_interval_width = mean(stock_upper - stock_lower, na.rm = TRUE),
    .groups = "drop"
  )
summary_table$level_shift <- level_shift

print(as.data.frame(summary_table))

comparison_plot <- ggplot(all_maps) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = core_data, shape = 21, fill = "white", size = 1.8) +
  facet_grid(model ~ method) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) +
  labs(title = paste("Two priors and the update with our cores,", depth_label)) +
  theme_minimal()

print(comparison_plot)

write_csv(gp_settings, file.path(output_folder, paste0("gp_settings_", depth_name, ".csv")))
write_csv(st_drop_geometry(core_data), file.path(output_folder, paste0("core_priors_", depth_name, ".csv")))
write_csv(prior_scores, file.path(output_folder, paste0("prior_scores_", depth_name, ".csv")))
write_csv(summary_table, file.path(output_folder, paste0("summary_", depth_name, ".csv")))
# The maps with the prior go in outputs/maps, next to the Part 2C maps without it
# Model A goes in the equal_prior folders, Model B in the with_prior folders
dir.create("outputs/maps/inlabru_equal_prior", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/maps/sdmTMB_equal_prior", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/maps/inlabru_with_prior", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/maps/sdmTMB_with_prior", recursive = TRUE, showWarnings = FALSE)
st_write(inlabru_map_A, "outputs/maps/inlabru_equal_prior/inlabru_equal_prior_stock.gpkg",
         layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
st_write(sdmtmb_map_A, "outputs/maps/sdmTMB_equal_prior/sdmTMB_equal_prior_stock.gpkg",
         layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
st_write(inlabru_map_B, "outputs/maps/inlabru_with_prior/inlabru_with_prior_stock.gpkg",
         layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
st_write(sdmtmb_map_B, "outputs/maps/sdmTMB_with_prior/sdmTMB_with_prior_stock.gpkg",
         layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
ggsave(file.path(output_folder, paste0("prior_check_", depth_name, ".png")), prior_check_plot, width = 7, height = 5, dpi = 200)
ggsave(file.path(output_folder, paste0("maps_", depth_name, ".png")), comparison_plot, width = 11, height = 8, dpi = 200)

# What we found (0-15 cm):
# Both priors are too high for Chemainus. After fixing the level, the AlphaEarth prior is closer
# to our cores than the equal-weight prior (0.34 against 0.37), so the embeddings help a little
# The prior from 680 similar marshes expects more carbon than we measured, but gets the pattern right
# (the MF cores are expected to be lowest). Chemainus sits about 30% lower overall
# Both packages estimate that shift at about -0.37 on the log scale, and keep the prior's pattern
