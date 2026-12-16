# Part 2E - Given our analysis, which model is best?

# We have built a lot of models. Which one should we trust to make the map?
# Here we build the model up one piece at a time, and ask if each piece is worth it

# In this script:
# 1. Read the cores and covariates
# 2. Build the same mesh and priors as Part 2C
# 3. AIC worked through for one model
# 4. AIC and AICc for every model (sdmTMB)
# 5. WAIC, the Bayesian version (inlabru)
# 6. The fair test - hide each core and predict it
# 7. Put it all together

# AIC  = fit + a penalty of 2 for each thing the model estimates (sdmTMB)
# AICc = the same, with a bigger penalty for small datasets like ours
# WAIC = the Bayesian version (inlabru)
# RMSE = how far off we are on cores the model has not seen
# For all of these lower is better. A gap under 2 for AIC, AICc and WAIC is a tie
# Only compare scores for the same cores and the same depth

# Before you start: run Step 1 of run_analysis.R

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)

stocks_file <- "outputs/part1_stocks/stock_increments.csv"
output_folder <- "outputs/part2e_best_model"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

# The stock column for our depth interval, e.g. stock_0_15
stock_column <- paste0("stock_", depth_top, "_", depth_bottom)
depth_label <- paste0(depth_top, "-", depth_bottom, " cm")
depth_name <- paste0(depth_top, "_", depth_bottom)


# Step 1 - Read in the cores and covariates ------

core_covariates <- read.csv(covariate_file, na.strings = c("", "-9999"))

core_data <- read.csv(stocks_file) |>
  left_join(
    select(core_covariates, Core.ID, elevation_m, ndvi, sentinel1_vh_db),
    by = "Core.ID")

core_data$stock <- core_data[[stock_column]]

# Put the covariates on the same scale (mean of 0, standard deviation of 1)
core_data <- core_data |>
  mutate(
    site = Site.ID,
    elevation = (elevation_m - mean(elevation_m)) / sd(elevation_m),
    ndvi = (ndvi - mean(ndvi)) / sd(ndvi),
    vh = (sentinel1_vh_db - mean(sentinel1_vh_db)) / sd(sentinel1_vh_db),
    vh_squared = vh^2
  )

# inlabru wants an sf object, and sdmTMB wants X and Y columns
core_points <- st_as_sf(core_data, coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

# sdmTMB works best with X and Y in kilometres
core_xy <- st_coordinates(core_points) / 1000
core_data$X <- core_xy[, 1]
core_data$Y <- core_xy[, 2]


# Step 2 - Build the same mesh and priors as Part 2C ------

boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_buffer(st_union(st_geometry(boundary)), dist = aoi_buffer_m)

mesh <- fm_mesh_2d(
  loc = core_points,
  boundary = aoi,
  max.edge = mesh_max_edge,
  offset = mesh_offset,
  cutoff = mesh_cutoff,
  crs = st_crs(core_points)
)

# The same mesh for sdmTMB, with its corners changed to kilometres
mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL
sdmtmb_mesh <- make_mesh(core_data, xy_cols = c("X", "Y"), mesh = mesh_km)

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)


# Step 3 - Work through the AIC for one model, VH ------

# No priors here. AIC needs the plain best fit to the data
vh_fit <- sdmTMB(
  stock ~ vh,
  data = core_data,
  family = lognormal(link = "log"),
  spatial = "off"
)

# The log likelihood is how well the model fits. Higher is better
vh_fit_score <- as.numeric(logLik(vh_fit))

# Count what we estimated: the intercept, the VH slope and the noise
n_estimated <- 3
n_cores <- nrow(core_data)

vh_aic <- -2 * vh_fit_score + 2 * n_estimated

# AICc adds an extra penalty because we only have 12 cores
vh_aicc <- vh_aic + (2 * n_estimated * (n_estimated + 1)) / (n_cores - n_estimated - 1)

print(vh_aic)
print(AIC(vh_fit)) # the same answer from R
print(vh_aicc)


# Step 4 - Loop through all of the models with sdmTMB ------

sdmtmb_models <- list(
  "Average only" = stock ~ 1,
  "Elevation" = stock ~ elevation,
  "NDVI" = stock ~ ndvi,
  "VH" = stock ~ vh,
  "VH + VH squared" = stock ~ vh + vh_squared,
  "Site" = stock ~ site
)

aic_table <- data.frame()

for (model_name in names(sdmtmb_models)) {
  for (field in c("off", "on")) {

    fit <- sdmTMB(
      sdmtmb_models[[model_name]],
      data = core_data,
      mesh = sdmtmb_mesh,
      family = lognormal(link = "log"),
      spatial = field
    )

    # Every slope and intercept, plus the noise
    n_estimated <- nrow(tidy(fit)) + 1
    # The field adds two more, its range and its sigma
    if (field == "on") n_estimated <- n_estimated + 2

    aic <- -2 * as.numeric(logLik(fit)) + 2 * n_estimated

    aic_table <- bind_rows(
      aic_table,
      data.frame(
        model = model_name,
        field = field,
        n_estimated = n_estimated,
        AIC = aic,
        AICc = aic + (2 * n_estimated * (n_estimated + 1)) / (n_cores - n_estimated - 1)
      )
    )
  }
}

# sdmTMB will warn us when the field is on. This is because the field goes to zero, like in Part 2C
print(arrange(aic_table, AICc))


# Step 5 - WAIC from inlabru, for two of the models ------

# These are the same models, written for inlabru. Step 6 uses all of them

inlabru_models <- list(
  "Average only" = ~ Intercept(1),
  "Elevation" = ~ Intercept(1) + elevation(elevation, model = "linear"),
  "NDVI" = ~ Intercept(1) + ndvi(ndvi, model = "linear"),
  "VH" = ~ Intercept(1) + vh(vh, model = "linear"),
  "VH + VH squared" = ~ Intercept(1) + vh(vh, model = "linear") + vh_squared(vh_squared, model = "linear"),
  "Site" = ~ Intercept(1) + site(site, model = "factor_contrast")
)

waic_table <- data.frame()

# WAIC for the average and VH, with and without the field, is enough to see the problem below
for (model_name in c("Average only", "VH")) {
  for (field in c("off", "on")) {

    components <- inlabru_models[[model_name]]
    if (field == "on") components <- update(components, ~ . + field(geometry, model = spde))

    # The dot means add up all of the pieces
    fit <- bru(
      components,
      bru_obs(stock ~ ., family = "lognormal", data = core_points),
      options = list(num.threads = "1:1", control.compute = list(waic = TRUE))
    )

    waic_table <- bind_rows(
      waic_table,
      data.frame(
        model = model_name,
        field = field,
        WAIC = fit$waic$waic,
        noise_sd = 1 / sqrt(fit$summary.hyperpar[1, "0.5quant"])
      )
    )
  }
}

# Be careful here! Look for models with a very low WAIC and almost no noise
# The field has bent to pass through every core. It has memorized them, not learned from them
print(arrange(waic_table, WAIC))


# Step 6 - The fair test, hide each core and predict it ------

# All of the models without the field, then two of them with the field
# The field is slow, so we only test it on the average and VH
tests <- data.frame(
  model = c(names(inlabru_models), "Average only", "VH"),
  field = c(rep("off", 6), "on", "on")
)
tests$log_rmse <- NA

# Which pieces to add up to predict a core, for each model
prediction_pieces <- c(
  "Average only" = "Intercept",
  "Elevation" = "Intercept + elevation",
  "NDVI" = "Intercept + ndvi",
  "VH" = "Intercept + vh",
  "VH + VH squared" = "Intercept + vh + vh_squared",
  "Site" = "Intercept + site"
)

for (j in 1:nrow(tests)) {

  components <- inlabru_models[[tests$model[j]]]
  if (tests$field[j] == "on") components <- update(components, ~ . + field(geometry, model = spde))

  # Which pieces to add up to predict a core
  pieces <- prediction_pieces[[tests$model[j]]]
  if (tests$field[j] == "on") pieces <- paste(pieces, "+ field")

  error <- c()

  for (i in 1:n_cores) {
    fit_i <- bru(
      components,
      bru_obs(stock ~ ., family = "lognormal", data = core_points[-i, ]),
      options = list(num.threads = "1:1")
    )

    pred_i <- predict(
      fit_i,
      newdata = core_points[i, ],
      formula = as.formula(paste("~", pieces)),
      n.samples = n_samples,
      seed = seed
    )
    error[i] <- pred_i$median - log(core_points$stock[i])
  }

  tests$log_rmse[j] <- sqrt(mean(error^2))
}

print(arrange(tests, log_rmse))


# Step 7 - Put it all together ------

model_comparison <- aic_table |>
  left_join(waic_table, by = c("model", "field")) |>
  left_join(tests, by = c("model", "field")) |>
  arrange(log_rmse)

print(model_comparison)

# The best model has the lowest RMSE on the hidden cores
best_model <- model_comparison |>
  slice(1)

print(best_model)

comparison_plot <- ggplot(tests, aes(log_rmse, reorder(paste(model, ifelse(field == "on", "+ field", "")), -log_rmse), fill = field)) +
  geom_col() +
  geom_text(aes(label = round(log_rmse, 2)), hjust = -0.2) +
  scale_fill_manual(values = c(off = "#66c2a4", on = "grey70"), name = "Spatial field") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Log RMSE on hidden cores (lower is better)", y = NULL,
       title = paste("Which model predicts hidden cores best?", depth_label)) +
  theme_minimal()

print(comparison_plot)

write_csv(model_comparison, file.path(output_folder, paste0("model_comparison_", depth_name, ".csv")))
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")),
       comparison_plot, width = 8, height = 4.5, dpi = 200)

# What we found (test data, 0-15 cm):
# Zone (the "site") wins on AICc and on hidden cores (0.26)
# WAIC is about -62 for the models with a field: the noise drops to almost 0 and the field
# passes through every core. AICc does not reward the field, but the hidden cores do:
# the average with a field (0.32) beats the average without (0.41), as Part 2A suggested
