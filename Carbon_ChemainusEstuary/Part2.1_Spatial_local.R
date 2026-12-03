# Blue Carbon Analysis and Mapping

# Part 2.1 - Spatial Analysis with Local data only

setwd("C:/Users/cdoherty/Documents/Carbon Analysis and Mapping/BlueCarbon/Chemainus_Estuary/Carbon_ChemainusEstuary")



mapping_file <- "outputs/script1/mapping_data.csv"
boundary_file <- "data/boundary/Chem1.geojson"
output_folder <- "outputs/script2_local"
analysis_crs <- 32610      # WGS 84 / UTM zone 10N covering British Columbia coastline
cell_size_m <- 100
analysis_depth = 100


idw_settings <- list(power = 2, neighbours = 4)
matern_settings <- list(scale_m = 1000, smoothness = 1.5)
nugget_fraction <- 0.05 # assume 5%


# These are the packages we will be using

library(sf)
library(terra)
library(gstat)
library(dplyr)
library(readr)
library(ggplot2)
library(mapview)




mapping_data <- read.csv(mapping_file)

core_data <- st_as_sf(mapping_data, 
            coords = c("Longitude", "Latitude"),
            crs = analysis_crs) |>
  mutate(
    log_stock = log(stock_max)
  )

# Field points

field_points <- st_sf(Core.ID = core_data$Core.ID, geometry = st_geometry(core_data))|>
  st_transform(analysis_crs)


# AOI
boundary <- st_read(boundary_file) |>
  st_transform(analysis_crs) |>
  st_make_valid()

aoi <- st_union(boundary)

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
mapview(st_as_sf(aoi)) + mapview(st_as_sf(field_points))


ggplot() +
 geom_sf(data = cells, fill = NA, colour = "grey70") +
  geom_sf(data = pred_points, colour = "blue", size = 0.5) +
  geom_sf(data = st_as_sf(aoi), fill = NA, colour = "red") +
  geom_sf(data = field_points, colour = "black", size = 2)+
  theme_bw()

# Now we are going to run 3 analysis for predicting the carbon stock at the points
# Then we will convert these predicted points back to cells



f_stock_EW <- gstat::gstat(formula = stock_0_15 ~ 1,
                                 data = core_data,
                                 nmax = 12,
                                 set = list(idp = 0.5))
     
p_stock_EW <- predict(f_stock_EW, newdata = pred_points)                         

# Extract X and Y for geom_raster
plot_df <- cbind(
  st_coordinates(p_stock_EW),
  z = p_stock_EW$var1.pred
)

ggplot(plot_df, aes(X, Y)) +
  geom_raster(aes(fill = z)) +
  geom_sf(
    data = field_points,
    colour = "red",
    size = 2,
    inherit.aes = FALSE
  ) +
  scale_fill_viridis_c(name = "Stock (0-15)") +
  coord_sf() +
  theme_minimal()


f_stock_idw <- gstat::gstat(formula = stock_0_15 ~ 1,
                            data = core_data,
                            nmax = 12,
                            set = list(idp = 2))

p_stock_IDW <- predict(f_stock_idw, newdata = pred_points) 


f_stock_Mat <- gstat::krige() 








