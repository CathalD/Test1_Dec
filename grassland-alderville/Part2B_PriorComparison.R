# Part 2B - How should the McMaster map enter the model?

# Every model is on the log scale:
#   log stock = [prior term] + [restoration age] + [spatial field] + noise
#
# The prior term can be:
#   none      - no McMaster at all, our sites only
#   offset    - log McMaster is added as it is. We only estimate how far Alderville sits from it
#   covariate - log McMaster gets a slope, so our sites can stretch or shrink it
# Restoration age is a factor (0_5 is the baseline), in or out
# The spatial field is on or off
#
# Scores, as in the estuary model comparison (lower is better for all of them):
#   AICc - fit with a penalty for every estimate, stronger for small datasets
#   RMSE - error on sites the model has not seen (log scale)
# For RMSE we hide one LOCATION at a time. A paired core and composite share a location,
# so they are hidden together. Otherwise one would give the answer for the other

# The data are TEST data for now: the soil values are simulated (data_status column)

library(dplyr)
library(readr)
library(sf)
library(fmesher)
library(sdmTMB)

sites_file <- "outputs/part2a_grid/sites_with_prior.csv"
output_folder <- "outputs/part2b_prior_comparison"

# These settings can also be set in run_analysis.R
if (!exists("use_run_settings")) {
  boundary_file <- "data/boundary/Alderville_Restoration.geojson"
  analysis_crs <- 32617
  depth_bottom <- 100                # 30 or 100: the model uses stock_0_<depth_bottom>
  aoi_buffer_m <- 200
  # About 670 corners. A 30 m mesh had 7000 corners and one fit took 20 minutes
  mesh_max_edge <- c(100, 400)       # longest triangle side, inside and outside our area
  mesh_offset <- c(100, 500)
  mesh_cutoff <- 20                  # points closer than this share one corner
}
depth_name <- paste0("0_", depth_bottom)
depth_label <- paste0("0-", depth_bottom, " cm")
strata_levels <- c("0_5", "5_10", "10_15", "15_20", "Remnant")

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
sf_use_s2(FALSE)



# Step 1 - The sites, their stock and their prior ------

site_data <- read.csv(sites_file) |>
  mutate(
    stock = .data[[paste0("stock_", depth_name)]],
    log_stock = log(stock),
    log_prior = log(.data[[paste0("prior_", depth_name)]]),
    age = factor(stratum, levels = strata_levels),
    location = paste(round(longitude, 6), round(latitude, 6)),
    # sdmTMB works best in kilometres
    X = X / 1000,
    Y = Y / 1000
  )

print(paste(nrow(site_data), "sites at", length(unique(site_data$location)), "locations"))

# How well does McMaster alone match our sites?
print(cor(site_data$log_prior, site_data$log_stock))
print(paste("Mean log(site / McMaster):", round(mean(site_data$log_stock - site_data$log_prior), 3)))

# Step 2 - The mesh ------

polygons <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()
# Simplified to straight 50 m runs. The detailed edge of the polygons adds hundreds of corners
aoi <- st_buffer(st_union(st_geometry(polygons)), dist = aoi_buffer_m) |>
  st_simplify(dTolerance = 50)

site_points <- st_as_sf(site_data, coords = c("longitude", "latitude"), crs = 4326) |>
  st_transform(analysis_crs)

mesh <- fm_mesh_2d(
  loc = site_points,
  boundary = aoi,
  max.edge = mesh_max_edge,
  offset = mesh_offset,
  cutoff = mesh_cutoff,
  crs = st_crs(site_points)
)
print(paste("Mesh has", mesh$n, "corners"))

# The same mesh in kilometres for sdmTMB
mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL

# Step 3 - The models ------

models <- expand.grid(
  prior = c("none", "offset", "covariate"),
  age = c("out", "in"),
  field = c("off", "on"),
  stringsAsFactors = FALSE
)
models$name <- paste0("prior ", models$prior, ", age ", models$age, ", field ", models$field)

model_formula <- function(prior, age) {
  right_side <- c(if (prior == "covariate") "log_prior", if (age == "in") "age")
  if (length(right_side) == 0) right_side <- "1"
  as.formula(paste("log_stock ~", paste(right_side, collapse = " + ")))
}

# Fit one model to some of the sites
# No priors here. AICc needs the plain best fit to the data
fit_model <- function(prior, age, field, data) {
  sdmTMB(
    model_formula(prior, age),
    data = data,
    mesh = make_mesh(data, xy_cols = c("X", "Y"), mesh = mesh_km),
    family = gaussian(),
    spatial = field,
    offset = if (prior == "offset") data$log_prior else NULL,
    silent = TRUE
  )
}

# Step 4 - AICc for every model ------

n_sites <- nrow(site_data)
scores <- data.frame()

for (j in seq_len(nrow(models))) {
  fit <- fit_model(models$prior[j], models$age[j], models$field[j], site_data)

  # Every slope and intercept, plus the noise, plus range and sigma if the field is on
  n_estimated <- nrow(tidy(fit)) + 1
  if (models$field[j] == "on") n_estimated <- n_estimated + 2
  aic <- -2 * as.numeric(logLik(fit)) + 2 * n_estimated

  field_sd <- NA
  if (models$field[j] == "on") {
    field_settings <- tidy(fit, effects = "ran_pars")
    field_sd <- field_settings$estimate[field_settings$term == "sigma_O"]
  }

  scores <- bind_rows(scores, data.frame(
    model = models$name[j], prior = models$prior[j], age = models$age[j], field = models$field[j],
    n_estimated = n_estimated,
    AICc = aic + (2 * n_estimated * (n_estimated + 1)) / (n_sites - n_estimated - 1),
    field_sd = field_sd,
    converged = isTRUE(all(unlist(sanity(fit, silent = TRUE))))
  ))
}

# Step 5 - Hide each location and predict it ------

locations <- unique(site_data$location)
scores$log_rmse <- NA

for (j in seq_len(nrow(models))) {
  error <- c()
  for (held_out in locations) {
    train <- site_data[site_data$location != held_out, ]
    test <- site_data[site_data$location == held_out, ]
    fit <- fit_model(models$prior[j], models$age[j], models$field[j], train)
    predicted <- predict(fit, newdata = test, offset = if (models$prior[j] == "offset") test$log_prior else NULL)$est
    error <- c(error, test$log_stock - predicted)
  }
  scores$log_rmse[j] <- sqrt(mean(error^2))
}

# McMaster on its own, with no fitting at all
mcmaster_only_rmse <- sqrt(mean((site_data$log_stock - site_data$log_prior)^2))

scores <- scores |>
  mutate(delta_AICc = AICc - min(AICc)) |>
  arrange(AICc)

print(paste("McMaster alone, log RMSE:", round(mcmaster_only_rmse, 3)))
print(as.data.frame(select(scores, model, n_estimated, delta_AICc, log_rmse, field_sd, converged)), digits = 3)

write_csv(scores, file.path(output_folder, paste0("model_scores_", depth_name, ".csv")))
write_csv(data.frame(depth = depth_label, mcmaster_only_log_rmse = mcmaster_only_rmse,
                     correlation = cor(site_data$log_prior, site_data$log_stock)),
          file.path(output_folder, paste0("mcmaster_alone_", depth_name, ".csv")))
saveRDS(mesh, file.path(output_folder, "mesh.rds"))
