# 03_extract_mcmaster_prior.R — McMaster / WWF-Canada soil carbon as the prior
#
# Source: McMaster_WWFCanada_soil_carbon_250m_kg-m2_version3.0 (Sothe et al. 2022)
#   soil_carbon1m             = SOC stock 0-100 cm, kg C/m2, 250 m
#   soil_carbon1m_uncertainty = its uncertainty, kg C/m2
#   soil_carbon30cm           = SOC stock 0-30 cm, kg C/m2
#
# What this does (no modelling yet):
#   1. Crops the three national rasters to Alderville + 1 km, in their native
#      lon/lat 250 m grid (no resampling), and saves them to data/prior/.
#   2. Reads the prior at every sampling site (the 250 m cell it falls in).
#   3. Summarises the prior per restoration polygon and per area x age bin,
#      weighting each cell by how much of it lies inside the polygon.
#
# Run from the grassland-alderville folder:  Rscript scripts/03_extract_mcmaster_prior.R

suppressPackageStartupMessages({ library(terra); library(sf); library(ggplot2); library(patchwork) })
sf_use_s2(FALSE)

SRC <- "/Users/cathaldoherty/Desktop/Carbon_Resources/McMaster_WWFCanada_soil_carbon_250m_kg-m2_version3.0"
OUT_DIR <- "data/prior"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

layers <- c(
  soc_0_100_kg_m2    = "McMaster_WWFCanada_soil_carbon1m_250m_kg-m2_version3.0.tif",
  soc_0_100_unc_kg_m2 = "McMaster_WWFCanada_soil_carbon1m_uncertainty_250m_kg-m2_version3.0.tif",
  soc_0_30_kg_m2     = "McMaster_WWFCanada_soil_carbon30cm_250m_kg-m2_version3.0.tif"
)

polys <- st_read("data/boundary/Alderville_Restoration.geojson", quiet = TRUE)
polys$area <- ifelse(polys$Title == "Pemadash", "PEM", "BOS")
sites <- read.csv("data/field/alderville_TEST_site_locations.csv")

# 1. Crop (about 1 km buffer, ~0.012 deg) — native grid kept
aoi_ext <- ext(vect(polys)) + 0.012
prior <- rast(lapply(names(layers), function(n) {
  r <- crop(rast(file.path(SRC, layers[[n]])), aoi_ext, snap = "out")
  names(r) <- n
  r
}))
writeRaster(prior, file.path(OUT_DIR, "mcmaster_soc_alderville_250m.tif"), overwrite = TRUE)

# 2. Prior at each site
site_v <- vect(sites, geom = c("longitude", "latitude"), crs = "EPSG:4326")
site_prior <- cbind(sites[, c("core_id", "area", "stratum", "sample_type", "unit")],
                    extract(prior, site_v, ID = FALSE),
                    cell = cells(prior, site_v)[, "cell"])
write.csv(site_prior, "data/prior/site_prior_mcmaster.csv", row.names = FALSE)

# 3. Area-weighted prior per polygon, then per area x age bin
ex <- extract(prior, vect(polys), exact = TRUE, cells = TRUE)        # one row per cell x polygon, with fraction
ex$Title <- polys$Title[ex$ID]; ex$area <- polys$area[ex$ID]; ex$stratum <- polys$Restoratio[ex$ID]
wmean <- function(x, w) sum(x * w, na.rm = TRUE) / sum(w[!is.na(x)])

by_unit <- do.call(rbind, lapply(split(ex, ex$ID), function(d) data.frame(
  area = d$area[1], stratum = d$stratum[1], unit = d$Title[1],
  n_cells_touched = nrow(d), cell_equivalents = round(sum(d$fraction), 2),
  prior_0_30  = wmean(d$soc_0_30_kg_m2, d$fraction),
  prior_0_100 = wmean(d$soc_0_100_kg_m2, d$fraction),
  prior_0_100_unc = wmean(d$soc_0_100_unc_kg_m2, d$fraction))))

strata_levels <- c("0_5", "5_10", "10_15", "15_20", "Remnant")
by_bin <- do.call(rbind, lapply(split(ex, list(ex$area, ex$stratum), drop = TRUE), function(d) data.frame(
  area = d$area[1], stratum = d$stratum[1],
  n_distinct_cells = length(unique(d$cell)), cell_equivalents = round(sum(d$fraction), 2),
  prior_0_30  = wmean(d$soc_0_30_kg_m2, d$fraction),
  prior_0_100 = wmean(d$soc_0_100_kg_m2, d$fraction),
  prior_0_100_unc = wmean(d$soc_0_100_unc_kg_m2, d$fraction))))
by_bin <- by_bin[order(by_bin$area, match(by_bin$stratum, strata_levels)), ]

num <- function(d) { i <- sapply(d, is.double); d[i] <- round(d[i], 2); d }
write.csv(num(by_unit), "outputs/prior_by_unit.csv", row.names = FALSE)
write.csv(num(by_bin), "outputs/prior_by_area_stratum.csv", row.names = FALSE)
print(num(by_bin), row.names = FALSE)
cat("\nDistinct 250 m cells under all polygons:", length(unique(ex$cell)), "\n")
cat("Distinct cells holding a sampling site:", length(unique(site_prior$cell)), "\n")

# Map: 0-100 cm prior and its uncertainty, with polygons and sites
polys_v <- st_as_sf(vect(polys))
sites_sf <- st_as_sf(sites, coords = c("longitude", "latitude"), crs = 4326)
map_layer <- function(lyr, title) {
  df <- as.data.frame(prior[[lyr]], xy = TRUE, na.rm = FALSE); names(df)[3] <- "v"
  ggplot() +
    geom_raster(data = df, aes(x, y, fill = v)) +
    geom_sf(data = polys_v, fill = NA, colour = "white", linewidth = 0.4) +
    geom_sf(data = sites_sf, aes(shape = sample_type), colour = "black", size = 1.4) +
    scale_fill_viridis_c(name = "kg C/m²", na.value = "grey85") +
    scale_shape_manual(values = c(core = 16, composite = 0), name = "Sample type") +
    labs(title = title, x = NULL, y = NULL) + theme_minimal(base_size = 9)
}
p <- (map_layer("soc_0_100_kg_m2", "McMaster SOC 0–100 cm") |
      map_layer("soc_0_100_unc_kg_m2", "McMaster uncertainty 0–100 cm")) +
  plot_annotation(title = "Prior: McMaster/WWF-Canada soil carbon v3.0 (250 m) over Alderville",
                  subtitle = "White outlines = restoration polygons. Each coloured square is one 250 m map cell")
ggsave("outputs/figures/prior_mcmaster_map.png", p, width = 13, height = 6.5, dpi = 200, bg = "white")
message("Wrote data/prior/, data/prior/site_prior_mcmaster.csv, outputs/prior_*.csv, outputs/figures/prior_mcmaster_map.png")
