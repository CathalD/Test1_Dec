# Part 2E - Given our analysis, which model is best?

# We have built a lot of models. Which one should we trust to make the map?
# Here we build the model up one piece at a time, and ask if each piece is worth it

# In this script:
# 1. Read the cores and covariates
# 2. Build the same mesh and priors as Part 2C
# 3. AIC worked through for one model
# 4. AIC and AICc for every model (sdmTMB)
# 5. WAIC, the Bayesian version (inlabru)
# 6. The fair test - hide each site and predict it
# 7. The combined model - prior + covariate + field + noise, and how much weight each piece gets
# 8. Put it all together

# AIC  = fit + a penalty of 2 for each thing the model estimates (sdmTMB)
# AICc = the same, with a bigger penalty for small datasets like ours
# WAIC = the Bayesian version (inlabru)
# RMSE = how far off we are on the cores of a site the model has not seen
# For all of these lower is better. A gap under 2 for AIC, AICc and WAIC is a tie
# Only compare scores for the same cores and the same depth
# The hidden site RMSE decides. AICc backs it up, but only without the field (see Step 4)

# Before you start: run Step 1 of run_analysis.R, and Part 2D for this depth (the prior map)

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

# MY SETTINGS
combined_covariate <- "vh"   # the covariate that goes in the combined model (Step 7): elevation, ndvi or vh
prior_weight_sd <- 0.5       # how far the prior weight may move from 1 (Step 7). Smaller = trust the prior map more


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

# The prior map from Part 2D (Model B, the AlphaEarth similarity prior) at each core
# It is on the log scale, like the log stock, so a weight of 1 means use the prior map as it is
core_priors <- read.csv(file.path("outputs/part2d_prior_data", paste0("core_priors_", depth_name, ".csv")))
core_data$prior <- core_priors$prior_mean[match(core_data$Core.ID, core_priors$Core.ID)]

# How far might Chemainus sit from the prior? The typical prior SD at our cores, as in Part 2D (Model B)
level_sd <- mean(core_priors$prior_sd[match(core_data$Core.ID, core_priors$Core.ID)])

# The prior map was made from AlphaEarth, which already sees things like elevation and wetness
# So the prior and our covariate can carry the same information (collinearity)
# If they do, the model cannot tell which one deserves the credit
prior_covariate_correlation <- cor(core_data$prior, core_data[[combined_covariate]])
print(prior_covariate_correlation)

# The prior comes first. The covariate only gets to explain what the prior does not:
#   covariate left over = covariate - (a + b x prior)
# So anything the two share goes to the prior, and the covariate weight
# is only what the covariate adds beyond it
core_data$covariate_resid <- residuals(lm(core_data[[combined_covariate]] ~ core_data$prior))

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
  "Prior + covariate" = stock ~ prior + covariate_resid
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
  "VH + VH squared" = ~ Intercept(1) + vh(vh, model = "linear") + vh_squared(vh_squared, model = "linear")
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


# Step 6 - The fair test, hide each site and predict it ------

# Hiding one core at a time lets the model cheat: the other two cores from the same site
# are still in, and cores from one site look alike
# To test how well we would map new ground, we hide a whole site (its 3 cores),
# fit the model to the other sites, and predict the hidden cores
sites <- unique(core_data$site)

# All of the models without the field, then two of them with the field
# The field is slow, so we only test it on the average and VH
tests <- data.frame(
  model = c(names(inlabru_models), "Average only", "VH"),
  field = c(rep("off", length(inlabru_models)), "on", "on")
)
tests$log_rmse <- NA

# Which pieces to add up to predict a core, for each model
prediction_pieces <- c(
  "Average only" = "Intercept",
  "Elevation" = "Intercept + elevation",
  "NDVI" = "Intercept + ndvi",
  "VH" = "Intercept + vh",
  "VH + VH squared" = "Intercept + vh + vh_squared"
)

for (j in 1:nrow(tests)) {

  components <- inlabru_models[[tests$model[j]]]
  if (tests$field[j] == "on") components <- update(components, ~ . + field(geometry, model = spde))

  # Which pieces to add up to predict a core
  pieces <- prediction_pieces[[tests$model[j]]]
  if (tests$field[j] == "on") pieces <- paste(pieces, "+ field")

  error <- rep(NA, n_cores)

  for (s in sites) {
    hidden <- core_points$site == s

    fit_s <- bru(
      components,
      bru_obs(stock ~ ., family = "lognormal", data = core_points[!hidden, ]),
      options = list(num.threads = "1:1")
    )

    pred_s <- predict(
      fit_s,
      newdata = core_points[hidden, ],
      formula = as.formula(paste("~", pieces)),
      n.samples = n_samples,
      seed = seed
    )
    error[hidden] <- pred_s$median - log(core_points$stock[hidden])
  }

  tests$log_rmse[j] <- sqrt(mean(error^2))
}

print(arrange(tests, log_rmse))


# Step 7 - The combined model: prior first, then covariate, field and noise ------

# This works like a hierarchical model. Each level only explains what the level above it did not:
#   1. Prior map  - what the similar reference marshes tell us to expect here (Part 2D)
#   2. Level      - how far Chemainus sits above or below the prior overall
#   3. Covariate  - what is left, that the covariate can explain (the left over part from Step 1)
#   4. Field      - what is left, that sits in local patches (the Matérn field from Part 2C)
#   5. Noise      - whatever is left after that
#
#   log stock = level + prior weight x prior + covariate weight x covariate left over + field + noise
#
# The prior weight starts at 1: before we see our cores, we trust the prior map as it is
# Our cores can move it up or down, but only as far as the data really ask for (prior_weight_sd)
# The level starts at 0 with the same SD as Part 2D, so the prior map is the starting point
# The covariate weight starts at 0, so the covariate has to earn its place

# The noise gets the same prior from the reference cores as Part 2D
# Without it the field bends to pass through every core and the noise goes to almost 0 (Step 5)
gp_settings <- read.csv(file.path("outputs/part2d_prior_data", paste0("gp_settings_", depth_name, ".csv")))
noise_sd_reference <- gp_settings$value[gp_settings$setting == "noise_sd"]
noise_shape <- 10
noise_rate <- noise_shape * noise_sd_reference^2   # INLA works with precision = 1 / SD^2
noise_prior <- list(hyper = list(prec = list(prior = "loggamma", param = c(noise_shape, noise_rate))))

# 7a. Fit the combined model to all of our cores

combined_components <- ~ Intercept(1, prec.linear = 1 / level_sd^2) +
  prior(prior, model = "linear", mean.linear = 1, prec.linear = 1 / prior_weight_sd^2) +
  covariate(covariate_resid, model = "linear") +
  field(geometry, model = spde)

combined_fit <- bru(
  combined_components,
  bru_obs(stock ~ ., family = "lognormal", data = core_points, control.family = noise_prior),
  options = list(num.threads = "1:1")
)
print(summary(combined_fit))

# 7b. How much weight does each piece get?

# The middle value and the 95% interval for each weight
fixed <- combined_fit$summary.fixed
hyper <- combined_fit$summary.hyperpar
noise_row <- "Precision for the lognormal observations"

combined_weights <- data.frame(
  piece = c("Level", "Prior weight", "Covariate weight", "Field SD", "Field range (m)", "Noise SD"),
  median = c(fixed["Intercept", "0.5quant"], fixed["prior", "0.5quant"], fixed["covariate", "0.5quant"],
             hyper["Stdev for field", "0.5quant"], hyper["Range for field", "0.5quant"], 1 / sqrt(hyper[noise_row, "0.5quant"])),
  lower = c(fixed["Intercept", "0.025quant"], fixed["prior", "0.025quant"], fixed["covariate", "0.025quant"],
            hyper["Stdev for field", "0.025quant"], hyper["Range for field", "0.025quant"], 1 / sqrt(hyper[noise_row, "0.975quant"])),
  upper = c(fixed["Intercept", "0.975quant"], fixed["prior", "0.975quant"], fixed["covariate", "0.975quant"],
            hyper["Stdev for field", "0.975quant"], hyper["Range for field", "0.975quant"], 1 / sqrt(hyper[noise_row, "0.025quant"]))
)

print(combined_weights)

# How much of the up and down in log stock does each piece explain, at our cores?
#   prior and covariate: how much their weight x their values vary across our cores
#   field and noise: their SD squared
# This uses the middle values, so it is a rough split, not an exact one
variance_parts <- c(
  prior = var(fixed["prior", "0.5quant"] * core_data$prior),
  covariate = var(fixed["covariate", "0.5quant"] * core_data$covariate_resid),
  field = hyper["Stdev for field", "0.5quant"]^2,
  noise = 1 / hyper[noise_row, "0.5quant"]
)
variance_share <- variance_parts / sum(variance_parts)
print(round(variance_share, 2))

# 7c. Is each piece worth keeping?

# Fit the combined model again without each piece, and hide each site as in Step 6
combined_versions <- list(
  "All pieces" = c("prior", "covariate", "field"),
  "Without the prior" = c("covariate", "field"),
  "Without the covariate" = c("prior", "field"),
  "Without the field" = c("prior", "covariate")
)

piece_code <- c(
  prior = 'prior(prior, model = "linear", mean.linear = 1, prec.linear = 1 / prior_weight_sd^2)',
  covariate = 'covariate(covariate_resid, model = "linear")',
  field = "field(geometry, model = spde)"
)

combined_errors <- list()

for (version in names(combined_versions)) {

  pieces <- combined_versions[[version]]
  # With the prior, the level starts at 0 (a shift from the prior). Without it, the level is the whole average
  intercept_code <- ifelse("prior" %in% pieces, "Intercept(1, prec.linear = 1 / level_sd^2)", "Intercept(1)")
  components <- as.formula(paste("~", intercept_code, "+", paste(piece_code[pieces], collapse = " + ")))

  error <- rep(NA, n_cores)

  for (s in sites) {
    hidden <- core_points$site == s

    fit_s <- bru(
      components,
      bru_obs(stock ~ ., family = "lognormal", data = core_points[!hidden, ], control.family = noise_prior),
      options = list(num.threads = "1:1")
    )

    pred_s <- predict(
      fit_s,
      newdata = core_points[hidden, ],
      formula = as.formula(paste("~ Intercept +", paste(pieces, collapse = " + "))),
      n.samples = n_samples,
      seed = seed
    )
    error[hidden] <- pred_s$median - log(core_points$stock[hidden])
  }

  combined_errors[[version]] <- error
}

combined_rmse <- sapply(combined_errors, function(error) sqrt(mean(error^2)))
print(combined_rmse)

# The prior is the first level, so it always stays in. We still report two things about it:
#   does its weight stay near 1 (our cores agree with the prior map)?
#   does the hidden site error get worse without it?
# The covariate and the field below it earn their place if both are true:
#   1. Its weight's 95% interval does not include 0 (the model is sure it does something)
#   2. Taking it out makes the hidden site error worse by more than 1 standard error
# The field SD can never be 0, so the field is judged on the hidden site test alone
# The error is compared core by core: squared error without the piece - squared error with all pieces
keep_table <- data.frame()

for (piece in c("prior", "covariate", "field")) {

  difference <- combined_errors[[paste("Without the", piece)]]^2 - combined_errors[["All pieces"]]^2
  worse_by <- mean(difference)
  one_se <- sd(difference) / sqrt(n_cores)

  if (piece == "prior") {
    weight_row <- combined_weights[combined_weights$piece == "Prior weight", ]
    interval_excludes_0 <- weight_row$lower > 0 | weight_row$upper < 0
    keep <- TRUE   # the first level, always kept
  } else if (piece == "field") {
    interval_excludes_0 <- NA
    keep <- worse_by > one_se
  } else {
    weight_row <- combined_weights[combined_weights$piece == "Covariate weight", ]
    interval_excludes_0 <- weight_row$lower > 0 | weight_row$upper < 0
    keep <- interval_excludes_0 & worse_by > one_se
  }

  keep_table <- bind_rows(
    keep_table,
    data.frame(
      piece = piece,
      interval_excludes_0 = interval_excludes_0,
      rmse_with = combined_rmse[["All pieces"]],
      rmse_without = combined_rmse[[paste("Without the", piece)]],
      worse_by = worse_by,
      one_se = one_se,
      variance_share = variance_share[[piece]],
      keep = keep
    )
  )
}

print(keep_table)

# The combined model goes into the comparison with the others in Step 8
# Note: it has the noise prior and the models in Step 6 do not, so it is not quite a like for like test
tests <- bind_rows(
  tests,
  data.frame(model = "Prior + covariate", field = c("on", "off"),
             log_rmse = c(combined_rmse[["All pieces"]], combined_rmse[["Without the field"]]))
)

weights_plot <- ggplot(filter(combined_weights, piece %in% c("Prior weight", "Covariate weight")),
                       aes(median, piece)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_vline(xintercept = 1, linetype = "dotted", colour = "grey55") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.15) +
  geom_point(size = 3) +
  labs(x = "Weight (middle value and 95% interval)", y = NULL,
       title = paste("How much weight does each piece get?", depth_label),
       subtitle = paste0("Covariate: ", combined_covariate, ". 0 = no effect. For the prior, 1 = use the prior map as it is")) +
  theme_minimal()

print(weights_plot)


# Step 8 - Put it all together ------

model_comparison <- aic_table |>
  left_join(waic_table, by = c("model", "field")) |>
  left_join(tests, by = c("model", "field")) |>
  arrange(log_rmse)

print(model_comparison)

# The best model has the lowest RMSE on the hidden sites
best_model <- model_comparison |>
  slice(1)

print(best_model)

comparison_plot <- ggplot(tests, aes(log_rmse, reorder(paste(model, ifelse(field == "on", "+ field", "")), -log_rmse), fill = field)) +
  geom_col() +
  geom_text(aes(label = round(log_rmse, 2)), hjust = -0.2) +
  scale_fill_manual(values = c(off = "#66c2a4", on = "grey70"), name = "Spatial field") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Log RMSE on hidden sites (lower is better)", y = NULL,
       title = paste("Which model predicts hidden sites best?", depth_label)) +
  theme_minimal()

print(comparison_plot)

write_csv(model_comparison, file.path(output_folder, paste0("model_comparison_", depth_name, ".csv")))
write_csv(combined_weights, file.path(output_folder, paste0("combined_weights_", depth_name, ".csv")))
write_csv(keep_table, file.path(output_folder, paste0("combined_keep_", depth_name, ".csv")))
ggsave(file.path(output_folder, paste0("model_comparison_", depth_name, ".png")),
       comparison_plot, width = 8, height = 4.5, dpi = 200)
ggsave(file.path(output_folder, paste0("combined_weights_", depth_name, ".png")),
       weights_plot, width = 7, height = 3.5, dpi = 200)

# What we found (0-15 cm):
# WAIC is about -42 for VH with the field: the noise drops to almost 0 and the field
# passes through every core. Hidden sites show it actually predicts worse
