# Part 2.4 - Bayesian spatial model for 0–15 cm stock

library(dplyr)
library(sf)
library(ggplot2)
library(INLA)
library(inlabru)
library(fmesher)


# Alternative Mesh and Analysis::::

# install.packages("pak")

library(sdmTMB)
library(INLA)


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


INLA::inla(y ~ 1,
           family = "gaussian",
           data = data.frame(y = 1:5),
           num.threads = "1:1",
           verbose = TRUE)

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




# Testign with sdmTMB

# First we have our data...

# 1. Load the same cores and prediction grid used in Part 2.1
core_data <- read.csv(mapping_file) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

coords <- st_coordinates(core_data)

core_data <- core_data |>
  mutate(
    X = coords[,1],
    Y = coords[,2]
  )
head(core_data)
plot(st_geometry(core_data))

cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)
pred_points <- st_sf(
  cell_id = cells$cell_id,
  geometry = st_point_on_surface(st_geometry(cells))
)

pred_coords = st_coordinates(pred_points$geometry)

pred_points <- pred_points|>
  mutate(
    X = pred_coords[,1],
    Y = pred_coords[,2]
  ) |>
  as_tibble()


boundary <- st_read(boundary_file, quiet = TRUE) |>
  st_transform(analysis_crs) |>
  st_make_valid()
aoi <- st_buffer(st_union(st_geometry(boundary)), dist = 400)
head(mapping_data)

head(sdm_data)
head(pred_points)

# Make a mesh

sdm_data <- read.csv(mapping_file) |>
  as_tibble()

sdm_sf <- sdm_data |>
  st_as_sf(
    coords = c("Longitude", "Latitude"),
    crs = 4326
  ) |>
  st_transform(analysis_crs)

coords <- st_coordinates(sdm_sf)

sdm_data <- sdm_data |>
  mutate(
    X = coords[,1],
    Y = coords[,2]
  )

mesh <- make_mesh(
  sdm_data,
  xy_cols = c("X", "Y"),
  cutoff = 10
)


mesh2 <- make_mesh(
  pred_points,
  xy_cols = c("X", "Y"),
  cutoff = 10
)



names(sdm_data)
head(sdm_data)

plot(mesh)
plot(mesh2)

fit <- sdmTMB(
  stock_0_15 ~ 1,
  data = sdm_data,
  mesh = mesh,
  family = tweedie(link = "log"),
  spatial = "on"
)
fit

set.seed(1)
r <- residuals(fit, type = "mle-mvn")
qqnorm(r)
abline(0, 1)
library(ggeffects)
ggeffects::ggpredict(fit, "stock_0_15 [0:30, by = 1]") |> plot()


cells <- st_read(grid_file, quiet = TRUE) |>
  st_transform(analysis_crs)

pred_points <- st_sf(
  cell_id = cells$cell_id,
  geometry = st_point_on_surface(st_geometry(cells))
)

coords <- st_coordinates(pred_points)

pred_points <- pred_points |>
  mutate(
    X = coords[,1],
    Y = coords[,2]
  )

p = predict(fit, newdata = pred_points)





# -==-=-=-=-==-=-=-=-

# LEts redooo this section please...












