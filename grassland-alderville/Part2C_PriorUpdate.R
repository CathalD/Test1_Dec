# Part 2C - Update the McMaster prior with our sites, and map it

# Part 2B scored every way the prior could enter. Here we:
# Step 1 - Choose one model from those scores
# Step 2 - Fit it with inlabru (Bayesian), giving the level shift a prior from McMaster's uncertainty
# Step 3 - Fit it with sdmTMB (best single fit) as a check
# Step 4 - Map the stock on the 20 m grid
# Step 5 - Add up each area x restoration age: mean stock and total carbon, with intervals

# The data are TEST data for now: the soil values are simulated (data_status column)

library(dplyr)
library(readr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)
library(sdmTMB)

sites_file <- "outputs/part2a_grid/sites_with_prior.csv"
grid_file <- "outputs/part2a_grid/prediction_grid.gpkg"
scores_folder <- "outputs/part2b_prior_comparison"
output_folder <- "outputs/part2c_prior_update"
maps_folder <- "outputs/maps"

# These settings can also be set in run_analysis.R
if (!exists("use_run_settings")) {
  analysis_crs <- 32617
  depth_bottom <- 100
  cell_size_m <- 20
  prior_range_m <- 200
  prior_sigma <- 1
  prior_probability <- 0.05
  n_samples <- 500
  seed <- 42L
}
depth_name <- paste0("0_", depth_bottom)
depth_label <- paste0("0-", depth_bottom, " cm")
strata_levels <- c("0_5", "5_10", "10_15", "15_20", "Remnant")

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
sf_use_s2(FALSE)



# Step 1 - Choose the model ------

scores <- read.csv(file.path(scores_folder, paste0("model_scores_", depth_name, ".csv")))

# scores has one row per model, with columns:
#   model, prior ("none" / "offset" / "covariate"), age ("in" / "out"), field ("on" / "off"),
#   n_estimated, AICc, delta_AICc, log_rmse, field_sd, converged (TRUE / FALSE)
# Return ONE row of scores: the model to map
# The rule:
#   1. Drop fits that failed sdmTMB's checks. Their scores cannot be trusted
#   2. Keep the models within 2 AICc of the best of what is left. Those are a tie
#   3. Of the tie, take the simplest (fewest estimates), then the lowest error on unseen sites
choose_model <- function(scores) {
  scores |>
    filter(converged) |>
    filter(AICc - min(AICc) < 2) |>
    arrange(n_estimated, log_rmse) |>
    slice(1)
}

chosen <- choose_model(scores)
if (!is.data.frame(chosen) || nrow(chosen) != 1) {
  stop("choose_model() must return exactly one row of scores. Fill it in at the top of Part2C_PriorUpdate.R")
}
print(paste("Mapping:", chosen$model))

# Step 2 - Sites and grid ------

site_data <- read.csv(sites_file) |>
  mutate(
    log_stock = log(.data[[paste0("stock_", depth_name)]]),
    log_prior = log(.data[[paste0("prior_", depth_name)]]),
    age = factor(stratum, levels = strata_levels)
  ) |>
  st_as_sf(coords = c("X", "Y"), crs = analysis_crs, remove = FALSE)

# TEST or real data? Part 1 checked there is one label. It goes on every map and table
data_label <- unique(site_data$data_status)

cells <- st_read(grid_file, quiet = TRUE)
grid_points <- st_centroid(cells) |>
  mutate(
    log_prior = log(.data[[paste0("prior_", depth_name)]]),
    age = factor(stratum, levels = strata_levels)
  )

# How sure is McMaster? We read its uncertainty layer as one standard deviation (kg C/m2)
# and turn it into an SD on the log scale. McMaster has no uncertainty layer for 0-30 cm,
# so there we use the 0-100 cm uncertainty as a share of the 0-100 cm stock
relative_sd <- site_data$prior_0_100_unc / site_data$prior_0_100
level_sd <- median(sqrt(log(1 + relative_sd^2)))
print(paste("Prior SD for the level shift (log scale):", round(level_sd, 2)))

# The mesh from Part 2B, so both parts use the same one
mesh <- readRDS(file.path(scores_folder, "mesh.rds"))

# Step 3 - inlabru ------

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(prior_range_m, prior_probability),
  prior.sigma = c(prior_sigma, prior_probability)
)

# Build the model from its pieces
# With the prior as an offset, the intercept IS the level shift, so it gets McMaster's SD as its prior
pieces <- "Intercept"
components <- if (chosen$prior == "offset") {
  ~ Intercept(1, prec.linear = 1 / level_sd^2) + prior_map(log_prior, model = "offset")
} else {
  ~ Intercept(1)
}
if (chosen$prior == "offset") pieces <- c(pieces, "prior_map")
if (chosen$prior == "covariate") {
  components <- update(components, ~ . + prior_slope(log_prior, model = "linear"))
  pieces <- c(pieces, "prior_slope")
}
if (chosen$age == "in") {
  components <- update(components, ~ . + age(age, model = "factor_contrast"))
  pieces <- c(pieces, "age")
}
if (chosen$field == "on") {
  components <- update(components, ~ . + field(geometry, model = spde))
  pieces <- c(pieces, "field")
}
linear_predictor <- paste(pieces, collapse = " + ")

inlabru_fit <- bru(
  components,
  bru_obs(log_stock ~ ., family = "gaussian", data = site_data),
  options = list(num.threads = "1:1")
)
print(summary(inlabru_fit))

inlabru_pred <- predict(
  inlabru_fit,
  newdata = grid_points,
  formula = as.formula(paste("~ exp(", linear_predictor, ")")),
  n.samples = n_samples,
  seed = seed
)

inlabru_map <- cells |>
  mutate(method = "inlabru", stock_pred = inlabru_pred$median,
         stock_lower = inlabru_pred$q0.025, stock_upper = inlabru_pred$q0.975)

# Step 4 - sdmTMB ------

sdmtmb_data <- st_drop_geometry(site_data) |> mutate(X = X / 1000, Y = Y / 1000)
grid_xy <- st_coordinates(grid_points) / 1000
sdmtmb_grid <- st_drop_geometry(grid_points) |> mutate(X = grid_xy[, 1], Y = grid_xy[, 2])

mesh_km <- mesh
mesh_km$loc <- mesh$loc / 1000
mesh_km$crs <- NULL

sdmtmb_formula <- as.formula(paste("log_stock ~",
  paste(c("1", if (chosen$prior == "covariate") "log_prior", if (chosen$age == "in") "age"), collapse = " + ")))

sdmtmb_fit <- sdmTMB(
  sdmtmb_formula,
  data = sdmtmb_data,
  mesh = make_mesh(sdmtmb_data, xy_cols = c("X", "Y"), mesh = mesh_km),
  family = gaussian(),
  spatial = chosen$field,
  offset = if (chosen$prior == "offset") sdmtmb_data$log_prior else NULL,
  priors = sdmTMBpriors(matern_s = pc_matern(
    range_gt = prior_range_m / 1000, range_prob = prior_probability,
    sigma_lt = prior_sigma, sigma_prob = prior_probability))
)
print(sdmtmb_fit)
sanity(sdmtmb_fit)

sdmtmb_pred <- predict(sdmtmb_fit, newdata = sdmtmb_grid,
                       offset = if (chosen$prior == "offset") sdmtmb_grid$log_prior else NULL,
                       se_fit = TRUE)

sdmtmb_map <- cells |>
  mutate(method = "sdmTMB", stock_pred = exp(sdmtmb_pred$est),
         stock_lower = exp(sdmtmb_pred$est - 1.96 * sdmtmb_pred$est_se),
         stock_upper = exp(sdmtmb_pred$est + 1.96 * sdmtmb_pred$est_se))

prior_map <- cells |>
  mutate(method = "McMaster prior", stock_pred = exp(grid_points$log_prior),
         stock_lower = NA_real_, stock_upper = NA_real_)

all_maps <- bind_rows(prior_map, inlabru_map, sdmtmb_map) |>
  mutate(method = factor(method, levels = c("McMaster prior", "inlabru", "sdmTMB")))

# A cell with no McMaster value has no prior, so it gets no prediction
# (every Alderville cell has one today; this keeps it safe if the boundary or the prior changes)
no_prior <- rep(is.na(grid_points$log_prior), 3)
all_maps$stock_pred[no_prior] <- NA
all_maps$stock_lower[no_prior] <- NA
all_maps$stock_upper[no_prior] <- NA
all_maps$data_status <- data_label

# Step 5 - Totals for each area and restoration age (inlabru draws) ------

# Each draw is one possible map. Adding up the cells in a draw gives one possible total,
# so the spread of totals across draws carries the uncertainty through, cells and all
cell_area_m2 <- cell_size_m^2
bin <- paste(grid_points$area, grid_points$stratum)

draws <- generate(inlabru_fit, newdata = grid_points,
                  formula = as.formula(paste("~ exp(", linear_predictor, ")")),
                  n.samples = n_samples, seed = seed)

bin_totals <- do.call(rbind, lapply(split(seq_len(nrow(grid_points)), bin), function(rows) {
  rows <- rows[!is.na(grid_points$log_prior[rows])]                       # cells with a prior only
  total_t <- colSums(draws[rows, , drop = FALSE]) * cell_area_m2 / 1000   # kg -> tonnes C
  mean_kg <- colMeans(draws[rows, , drop = FALSE])
  data.frame(
    area = grid_points$area[rows[1]], stratum = grid_points$stratum[rows[1]],
    area_ha = length(rows) * cell_area_m2 / 1e4,
    mean_stock_kg_m2 = median(mean_kg),
    mean_lower = quantile(mean_kg, 0.025), mean_upper = quantile(mean_kg, 0.975),
    total_t_C = median(total_t),
    total_lower = quantile(total_t, 0.025), total_upper = quantile(total_t, 0.975)
  )
}))
bin_totals <- bin_totals[order(bin_totals$area, match(bin_totals$stratum, strata_levels)), ]
bin_totals$model <- chosen$model
bin_totals$data_status <- data_label
print(bin_totals, row.names = FALSE, digits = 3)

# Step 6 - Plot and save ------

map_plot <- ggplot(all_maps) +
  geom_sf(aes(fill = stock_pred), colour = NA) +
  geom_sf(data = site_data, shape = 21, fill = "white", size = 1.2) +
  facet_wrap(~ method, nrow = 1) +
  scale_fill_viridis_c(name = "kg C/m²") +
  coord_sf(datum = NA) +
  labs(title = paste0("McMaster prior and the update with our sites, ", depth_label, " (", data_label, ")"),
       subtitle = chosen$model) +
  theme_minimal()

print(map_plot)

# The maps go in outputs/maps, one folder and one geopackage for each model, ready for ArcGIS or QGIS
# Each geopackage has one layer for each depth: stock_0_30 and stock_0_100
map_files <- c(
  "McMaster prior" = "mcmaster_prior",
  "inlabru" = "inlabru_with_prior",
  "sdmTMB" = "sdmTMB_with_prior"
)
for (method_name in names(map_files)) {
  model_folder <- file.path(maps_folder, map_files[[method_name]])
  dir.create(model_folder, recursive = TRUE, showWarnings = FALSE)
  st_write(filter(all_maps, method == method_name),
           file.path(model_folder, paste0(map_files[[method_name]], "_stock.gpkg")),
           layer = paste0("stock_", depth_name), delete_layer = TRUE, quiet = TRUE)
}
write_csv(bin_totals, file.path(output_folder, paste0("bin_totals_", depth_name, ".csv")))
ggsave(file.path(output_folder, paste0("maps_", depth_name, ".png")), map_plot,
       width = 13, height = 6, dpi = 200, bg = "white")
