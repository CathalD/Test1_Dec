# Part 2.4 - Bayesian spatial model for 0–15 cm stock

library(dplyr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)

mapping_file <- "outputs/script1/mapping_data.csv"
grid_file <- "outputs/script2_local/prediction_grid.gpkg"
boundary_file <- "data/boundary/Chem1.geojson"
output_folder <- "outputs/script2.4_inlabru"
analysis_crs <- 32610

# 1. Load the same cores and prediction grid used in Part 2.1
core_data <- read.csv(mapping_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)

pred_points <- st_sf(
  cell_id = cells$cell_id,
  geometry = st_point_on_surface(st_geometry(cells))
)

boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_buffer(st_union(st_geometry(boundary)), dist = 400)

# 2. Build the mesh and define the Matérn spatial field
mesh <- fm_mesh_2d(
  loc = core_data,
  boundary = aoi,
  max.edge = c(100, 500),
  offset = c(100, 500),
  cutoff = 20,
  crs = st_crs(core_data)
)

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  prior.range = c(300, 0.05),
  prior.sigma = c(2, 0.05)
)

# 3. Fit the lognormal model using the original stock column
components <- ~ Intercept(1) + field(geometry, model = spde)

observations <- bru_obs(
  stock_0_15 ~ Intercept + field,
  family = "lognormal",
  data = core_data
)

fit <- bru(components, observations, options = list(num.threads = "1:1"))
print(summary(fit))

# 4. Transform posterior draws to stock units before summarizing
pred <- predict(
  fit,
  newdata = pred_points,
  formula = ~ exp(Intercept + field),
  n.samples = 500,
  seed = 42L
)

inlabru_map <- cells |>
  left_join(
    st_drop_geometry(pred) |>
      transmute(
        cell_id,
        stock_pred = median,
        stock_lower = q0.025,
        stock_upper = q0.975
      ),
    by = "cell_id"
  )

# 5. Draw and save the stock surface
print(
  ggplot(inlabru_map) +
    geom_sf(aes(fill = stock_pred), colour = NA) +
    geom_sf(data = core_data, colour = "black", size = 1.5) +
    scale_fill_viridis_c(name = "kg C/m²") +
    labs(title = "Bayesian Matérn stock prediction, 0–15 cm") +
    theme_minimal()
)

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
st_write(
  inlabru_map,
  file.path(output_folder, "inlabru_stock_0_15.gpkg"),
  delete_layer = TRUE,
  quiet = TRUE
)



