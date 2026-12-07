# Part 2.4 - Using INLABRU package




library(dplyr)
library(INLA)
library(inlabru)
library(ggplot2)
library(sf)
library(terra)
library(fmesher)



# Config
# Set the input crs to match and convert to UTM
input_data_crs <- 4326 # WSG
analysis_crs <- 32610      #


mapping_file <- "outputs/script1/mapping_data.csv"
boundary_file <- "data/boundary/Chem1.geojson"
output_folder <- "outputs/script2.4_inlabru"



# This starts the exact same way as Part2.1_Local

mapping_data <- read.csv(mapping_file)

core_data <- st_as_sf(mapping_data, 
                      coords = c("Longitude", "Latitude"),
                      crs = input_data_crs) |>
  st_transform(analysis_crs) |>
  mutate(
    log_stock_0_15 = log(stock_0_15)
  )

# Field points

field_points <- st_sf(Core.ID = core_data$Core.ID, geometry = st_geometry(core_data))|>
  st_transform(analysis_crs)
# AOI
boundary <- st_read(boundary_file) |>
  st_transform(analysis_crs) |>
  st_make_valid()
aoi <- st_union(boundary)|>
  st_buffer(dist = 400)

# Create grid
grid <- st_make_grid(
  aoi,
  cellsize = cell_size_m,
  square = TRUE
)

# Convert to sf and assign IDs
cells <- st_sf(
  geometry = st_make_grid(
    aoi,
    cellsize = cell_size_m,
    square = TRUE
  )
) |>
  st_filter(aoi) |>
  mutate(cell_id = row_number())

pred_points <- st_point_on_surface(cells)

# Export to outputs folder for rest of the analysis:
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
st_write(cells, file.path(output_folder, "prediction_grid.gpkg"),
         delete_layer = TRUE, quiet = TRUE)

# Options to visualize
#mapview(st_as_sf(aoi)) + mapview(st_as_sf(field_points))


ggplot() +
  geom_sf(data = cells, fill = NA, colour = "grey70") +
  geom_sf(data = pred_points, colour = "blue", size = 0.5) +
  geom_sf(data = st_as_sf(aoi), fill = NA, colour = "red") +
  geom_sf(data = field_points, colour = "black", size = 2)+
  theme_bw()

# Now we are going to apply the INLABRU package for our sample
# Building complexity as we go...

# Step 1 - create a 2-d mesh with buffer


mesh <- fm_mesh_2d(
  loc = field_points,
  boundary = aoi,
  max.edge = c(100,500),
  offset = c(100,500),
  cutoff = 20
)

st_crs(field_points) <- fm_crs(mesh)

ggplot() + 
  geom_fm(data = mesh) + 
  geom_sf(data = field_points, color = "red", size = 1)

# Step 2 - Define the SPDE (Matern covariance)

spde <- inla.spde2.pcmatern(
  mesh = mesh,
  # P(spatial range < 300) = 0.05 (set based on domain knowledge & map units)
  prior.range = c(300, 0.05),
  # P(spatial standard deviation > 2) = 0.05
  prior.sigma = c(2, 0.05)
)

# Step 3 - Fit the model
# 1. Define model components
cmp <- ~ Intercept(1) + field(geometry, model = spde)
# 2. Define the observation likelihood (use "gaussian" for continuous data, 
#    or "gamma" / "lognormal" if strictly positive and skewed)
lik <- bru_obs(
  formula = core_data$stock_0_15 ~ Intercept + field,
  family = "lognormal",
  data = field_points
)
# 3. Run INLA inference
fit <- bru(cmp, lik)
summary(fit)


# Predict the latent surface (mean, sd, 0.025quant, 0.975quant)
pred <- predict(
  object = fit,
  newdata = pred_points,
  formula = ~ Intercept + field
)

# Plot predicted mean across your grid
ggplot() +
  geom_sf(data = pred, aes(color = mean)) +
  scale_color_viridis_c() +
  theme_minimal()



