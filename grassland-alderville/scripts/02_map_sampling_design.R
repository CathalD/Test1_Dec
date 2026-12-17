# 02_map_sampling_design.R — map of the Alderville sampling design
# Restoration polygons by age bin, labelled by unit; cores (points) and
# composite plots (20 m squares, shown enlarged as squares) by origin.
# Run from the grassland-alderville folder:  Rscript scripts/02_map_sampling_design.R

suppressPackageStartupMessages({ library(sf); library(ggplot2); library(patchwork); library(ggrepel) })
sf_use_s2(FALSE)

polys  <- st_read("data/boundary/Alderville_Restoration.geojson", quiet = TRUE)
design <- st_read("data/field/sampling_design.geojson", quiet = TRUE)

strata_levels <- c("0_5", "5_10", "10_15", "15_20", "Remnant")
strata_cols <- c("0_5" = "#d4edda", "5_10" = "#92d6a8", "10_15" = "#41a06b",
                 "15_20" = "#1a5e3a", "Remnant" = "#8c6d31")

polys$Restoratio <- factor(polys$Restoratio, levels = strata_levels)
polys$area <- ifelse(polys$Title == "Pemadash", "Pemadash (PEM)", "Black Oak Savanna (BOS)")

# Plot every site at its centre so 20 m composite squares stay visible at map scale
pts <- suppressWarnings(st_centroid(design))
pts$origin <- ifelse(pts$site_source == "added_fill", "Added to fill bin", "KML design")

# Cores drawn last so paired cores show on top of their composite square
pts <- pts[order(pts$sample_type == "core"), ]
lab_pts <- st_point_on_surface(polys)

panel <- function(area_name) {
  pl <- polys[polys$area == area_name, ]
  bb <- st_bbox(pl)
  ggplot() +
    geom_sf(data = pl, aes(fill = Restoratio), colour = "grey30", linewidth = 0.3) +
    geom_sf(data = pts, aes(shape = sample_type, colour = origin), size = 2.6, stroke = 1) +
    geom_text_repel(data = lab_pts[lab_pts$area == area_name, ],
                    aes(label = Title, geometry = geometry), stat = "sf_coordinates",
                    size = 2.6, colour = "grey15", min.segment.length = 0) +
    coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
    scale_fill_manual(values = strata_cols, name = "Years since\nrestoration", drop = FALSE) +
    scale_shape_manual(values = c(core = 16, composite = 0), name = "Sample type") +
    scale_colour_manual(values = c("KML design" = "black", "Added to fill bin" = "#d7301f"),
                        name = "Site origin") +
    labs(title = area_name, x = NULL, y = NULL) +
    theme_minimal(base_size = 9)
}

# BOS holds all five age bins, so its fill legend is the one kept
p <- (panel("Black Oak Savanna (BOS)") | (panel("Pemadash (PEM)") + guides(fill = "none"))) +
  plot_layout(guides = "collect", widths = c(1.3, 1)) +
  plot_annotation(
    title = "Alderville grassland sampling design",
    subtitle = "Core = single soil core; composite = 4 corners of a 20 x 20 m plot bulked; a dot inside a square = core paired with that composite.\nTEST data: the soil values are simulated")

ggsave("outputs/figures/sampling_design_map.png", p, width = 13, height = 7, dpi = 200, bg = "white")
message("Wrote outputs/figures/sampling_design_map.png")
