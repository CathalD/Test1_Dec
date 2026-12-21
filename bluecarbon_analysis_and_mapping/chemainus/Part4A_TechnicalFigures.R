# Part 4A - Technical figures

# The figures, the interactive 3-D block and the ArcGIS voxel file for technical reports.
# Everything is saved in outputs/part4a_technical_figures.
# File names ending in _SIMULATED use the fake Pb-210 data (make_fake_dating_data.R):
# their layout is final, their patterns are not results. Re-run this Part when the lab results arrive.

# In this script:
# 1. Carbon stock by zone and depth interval, to 100 cm
# 2. Profiles of %C, bulk density and carbon density by zone
# 3. Maps: the 0-30 cm stock, and the four depth layers
# 4. Core panel: carbon density down every core
# 5. Carbon accumulation by zone and period, and carbon built up over time
# 6. Accumulation across the estuary by period, and the stock building up since 1980
# 7. How accumulation builds the stock
# 8. Interactive 3-D block (html)
# 9. ArcGIS Pro voxel file (netCDF)

# Before you start: run Step 1 of run_analysis.R, and Parts 1 to 3 (and 2C for the maps)
# Packages not used elsewhere: plotly, htmlwidgets (3-D block) and ncdf4 (voxel file)

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(sf)
library(terra)

output_folder <- "outputs/part4a_technical_figures"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

map_file <- "outputs/maps/inlabru/inlabru_stock.gpkg"   # the model the maps come from

zone_labels <- c(MF = "Mudflat", IM = "Intact marsh", NM = "New marsh", RM = "Recessed marsh")
zone_cols <- c("Mudflat" = "#B08850", "Intact marsh" = "#2E7D32", "New marsh" = "#7CB342", "Recessed marsh" = "#5C6BC0")
lab_zone <- function(z) factor(zone_labels[z], levels = zone_labels)
theme_set(theme_bw(base_size = 11))

record <- read_csv("outputs/part3a_sediment/sediment_record.csv", show_col_types = FALSE)
incr <- read_csv("outputs/part1_stocks/stock_increments.csv", show_col_types = FALSE)
cumu <- read_csv("outputs/part1_stocks/stock_cumulative.csv", show_col_types = FALSE)
dated <- read_csv("outputs/part3c_accumulation/sediment_record_dated.csv", show_col_types = FALSE)
layers <- data.frame(top = depth_tops, bottom = depth_bottoms)
layers$name <- paste0(layers$top, "-", layers$bottom, " cm")

cores_sf <- cumu |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs) |>
  mutate(zone = lab_zone(zone))



# Step 1 - Carbon stock by zone and depth interval, to 100 cm ------

# Below the bottom of each core the stock is extended by the BlueCarbon package (Part 1),
# so each point is marked measured, partly extrapolated or extrapolated
box <- bind_rows(
  lapply(1:nrow(layers), function(i) {
    incr |> transmute(
      `Core ID`, zone, maxd, interval = layers$name[i],
      stock = .data[[paste0("stock_", layers$top[i], "_", layers$bottom[i])]],
      status = case_when(maxd >= layers$bottom[i] ~ "Measured",
                         maxd > layers$top[i] ~ "Partly extrapolated",
                         TRUE ~ "Extrapolated"))
  }),
  cumu |> transmute(`Core ID`, zone, maxd, interval = "0-100 cm (total)", stock = stock_0_100,
                    status = ifelse(maxd >= 100, "Measured", "Partly extrapolated"))
) |>
  mutate(zone = lab_zone(zone),
         interval = factor(interval, levels = c(layers$name, "0-100 cm (total)")),
         status = factor(status, levels = c("Measured", "Partly extrapolated", "Extrapolated")))

# One-way ANOVA on log stock in each interval, and Tukey groups as letters
# (zones that share a letter are not different at p < 0.05)
tukey_letters <- function(d) {
  fit <- aov(log(stock) ~ zone, data = d)
  tk <- TukeyHSD(fit)$zone
  means <- tapply(log(d$stock), d$zone, mean)
  zones <- names(sort(-means[!is.na(means)]))
  differ <- function(a, b) {
    k <- c(paste(a, b, sep = "-"), paste(b, a, sep = "-"))
    tk[k[k %in% rownames(tk)], "p adj"] < 0.05
  }
  groups <- list()
  for (z in zones) {
    placed <- FALSE
    for (g in seq_along(groups)) {
      if (!any(sapply(groups[[g]], function(o) differ(z, o)))) {
        groups[[g]] <- c(groups[[g]], z)
        placed <- TRUE
      }
    }
    if (!placed) groups[[length(groups) + 1]] <- z
  }
  lett <- setNames(rep("", length(zones)), zones)
  for (g in seq_along(groups)) for (z in groups[[g]]) lett[z] <- paste0(lett[z], letters[g])
  list(letters = data.frame(zone = names(lett), lab = lett),
       p = summary(fit)[[1]][["Pr(>F)"]][1])
}

lett <- list()
stats <- list()
for (iv in levels(box$interval)) {
  d <- filter(box, interval == iv)
  tl <- tukey_letters(d)
  lett[[iv]] <- tl$letters |> mutate(interval = iv, y = tapply(d$stock, d$zone, max)[zone] * 1.07)
  stats[[iv]] <- data.frame(
    interval = iv,
    lab = paste0(ifelse(tl$p < 0.001, "ANOVA p < 0.001", sprintf("ANOVA p = %.3f", tl$p)),
                 "\n", sum(d$status == "Measured"), " of 12 cores measured"))
}
lett <- bind_rows(lett) |> mutate(zone = factor(zone, levels = zone_labels), interval = factor(interval, levels = levels(box$interval)))
stats <- bind_rows(stats) |> mutate(interval = factor(interval, levels = levels(box$interval)))

stock_plot <- ggplot(box, aes(zone, stock)) +
  geom_boxplot(aes(fill = zone), alpha = 0.45, outlier.shape = NA, width = 0.6) +
  geom_point(aes(shape = status), size = 2.2, position = position_jitter(width = 0.08, seed = 1)) +
  geom_text(data = lett, aes(y = y, label = lab), fontface = "bold") +
  geom_text(data = stats, aes(x = 0.55, y = Inf, label = lab), hjust = 0, vjust = 1.2, size = 2.9, lineheight = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ interval, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  scale_fill_manual(values = zone_cols, guide = "none") +
  scale_shape_manual(values = c("Measured" = 16, "Partly extrapolated" = 1, "Extrapolated" = 4), name = NULL, drop = FALSE) +
  labs(x = NULL, y = "Carbon stock (kg C/m²)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "bottom")

ggsave(file.path(output_folder, "01_stock_by_zone_and_depth.png"), stock_plot, width = 14, height = 5.2, dpi = 200, bg = "white")



# Step 2 - Profiles by zone ------

# Zone mean +/- SD of the core means in 5 cm bins; bins with fewer than 2 cores are dropped
profiles <- record |>
  mutate(bin = floor(mid_corrected_cm / 5) * 5 + 2.5, zone = lab_zone(zone)) |>
  select(`Core ID`, zone, bin,
         `Total carbon (%)` = total_carbon_pct,
         `Bulk density (g/cm³)` = dbd_corrected,
         `Carbon density (mg C/cm³)` = carbon_density_g_cm3) |>
  mutate(`Carbon density (mg C/cm³)` = `Carbon density (mg C/cm³)` * 1000) |>
  pivot_longer(-c(`Core ID`, zone, bin)) |>
  group_by(`Core ID`, zone, bin, name) |> summarise(value = mean(value), .groups = "drop") |>
  group_by(zone, bin, name) |> summarise(n = n(), mean = mean(value), sd = sd(value), .groups = "drop") |>
  filter(n >= 2)

profile_plot <- ggplot(profiles, aes(mean, bin, colour = zone, fill = zone)) +
  geom_ribbon(aes(xmin = mean - sd, xmax = mean + sd), alpha = 0.15, colour = NA, orientation = "y") +
  geom_path() +
  geom_point(size = 1.2) +
  scale_y_reverse() +
  facet_wrap(~ name, scales = "free_x") +
  scale_colour_manual(values = zone_cols) +
  scale_fill_manual(values = zone_cols) +
  labs(x = NULL, y = "Depth (cm, compaction-corrected)", colour = NULL, fill = NULL) +
  theme(legend.position = "bottom")

ggsave(file.path(output_folder, "02_profiles_by_zone.png"), profile_plot, width = 11, height = 5, dpi = 200, bg = "white")



# Step 3 - Maps ------

# 3a. The 0-30 cm stock, with the cores
map_0_30 <- st_read(map_file, layer = "stock_0_30", quiet = TRUE)

map_plot <- ggplot() +
  geom_sf(data = map_0_30, aes(fill = stock_pred), colour = NA) +
  geom_sf(data = cores_sf, aes(shape = zone), size = 2.4) +
  scale_fill_viridis_c(name = "kg C/m²\n0-30 cm") +
  labs(shape = NULL) +
  coord_sf(datum = analysis_crs) +
  theme(axis.text = element_text(size = 7))

ggsave(file.path(output_folder, "03_stock_map_0_30cm.png"), map_plot, width = 7, height = 6, dpi = 200, bg = "white")

# 3b. The four depth layers in a 2 x 2 grid. Coloured by carbon density (stock / thickness),
# so layers of different thickness compare fairly; each strip gives the layer stock and how
# many cores reach the bottom of the layer
layer_maps <- list()
for (i in 1:nrow(layers)) {
  m <- st_read(map_file, layer = paste0("stock_", layers$top[i], "_", layers$bottom[i]), quiet = TRUE)
  m$mg_cm3 <- m$stock_pred / (layers$bottom[i] - layers$top[i]) * 100 # kg C/m² per cm x 100 = mg C/cm³
  m$layer <- sprintf("%s  (%d of 12 cores measured)\nmean %.1f kg C/m² in the layer",
                     layers$name[i], sum(incr$maxd >= layers$bottom[i]), mean(m$stock_pred))
  layer_maps[[i]] <- m
}
layer_maps <- bind_rows(layer_maps)
layer_maps$layer <- factor(layer_maps$layer, levels = unique(layer_maps$layer))

layers_plot <- ggplot() +
  geom_sf(data = layer_maps, aes(fill = mg_cm3), colour = NA) +
  geom_sf(data = cores_sf, size = 0.7, colour = "white") +
  facet_wrap(~ layer, ncol = 2) +
  scale_fill_viridis_c(name = "Carbon density\n(mg C/cm³)") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

ggsave(file.path(output_folder, "04_stock_layers_2x2.png"), layers_plot, width = 10, height = 10, dpi = 200, bg = "white")



# Step 4 - Core panel ------

# Every core side by side, in order along the long axis of the estuary, coloured slice by slice.
# Below the bottom of each core (black tick) the Part 1 extension is shown faded
xy <- st_coordinates(cores_sf)
long_axis <- prcomp(xy)$rotation[, 1]
core_order <- st_drop_geometry(cores_sf) |>
  mutate(along = as.vector(scale(xy, scale = FALSE) %*% long_axis)) |>
  arrange(along) |>
  mutate(pos = row_number())

measured <- record |>
  transmute(`Core ID`, top = top_corrected_cm, bottom = bottom_corrected_cm,
            cd = carbon_density_g_cm3 * 1000, measured = TRUE)
extended <- incr |>
  pivot_longer(starts_with("stock_"), names_to = "iv", values_to = "stock") |>
  mutate(top = as.numeric(sub("stock_(\\d+)_.*", "\\1", iv)),
         bottom = as.numeric(sub(".*_(\\d+)$", "\\1", iv))) |>
  filter(bottom > maxd) |>
  mutate(cd = stock / (bottom - top) * 100) |>
  transmute(`Core ID`, top = pmax(top, maxd), bottom, cd, measured = FALSE)
panel <- bind_rows(measured, extended) |> left_join(select(core_order, `Core ID`, pos), by = "Core ID")

panel_plot <- ggplot(panel) +
  geom_rect(aes(xmin = pos - 0.38, xmax = pos + 0.38, ymin = top, ymax = bottom, fill = cd, alpha = measured), colour = NA) +
  geom_segment(data = core_order, aes(x = pos - 0.45, xend = pos + 0.45, y = maxd, yend = maxd), linewidth = 0.4) +
  geom_label(data = core_order, aes(pos, -4, label = sub("CHE_", "", `Core ID`), colour = zone),
             label.size = 0.3, size = 3.2, show.legend = FALSE) +
  scale_colour_manual(values = zone_cols) +
  scale_fill_viridis_c(option = "inferno", direction = -1, name = "mg C/cm³") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), labels = c(`TRUE` = "measured", `FALSE` = "extended (Part 1)"), name = NULL) +
  scale_y_reverse(breaks = seq(0, 100, 20)) +
  scale_x_continuous(breaks = NULL) +
  labs(x = "Cores in order along the estuary (north-west to south-east)", y = "Depth (cm, corrected)") +
  theme(panel.grid.major.x = element_blank())

ggsave(file.path(output_folder, "05_core_panel.png"), panel_plot, width = 13, height = 6, dpi = 200, bg = "white")



# Step 5 - Carbon accumulation by zone and period ------

periods <- data.frame(from = c(1940, 1963, 1980, 2000), to = c(1963, 1980, 2000, coring_year))
periods$period <- paste0(periods$from, "-", periods$to)

# Carbon above the middle of each dated section, against its CRS year (the surface is year of coring, 0 carbon)
core_curves <- dated |>
  filter(!is.na(year)) |>
  group_by(`Core ID`, zone) |>
  reframe(year = c(coring_year, year),
          carbon_above = c(0, cumulative_carbon_kg_m2 - section_carbon_kg_m2 / 2),
          depth = c(0, mid_corrected_cm))

# Carbon laid down since a year (NA if the core's dated record does not reach it)
carbon_since <- function(core, yr) {
  d <- filter(core_curves, `Core ID` == core)
  if (min(d$year) > yr) return(NA)
  approx(rev(d$year), rev(d$carbon_above), xout = yr, ties = mean)$y
}

# A core counts in a period only if its dated record spans the whole period
car_periods <- expand.grid(`Core ID` = unique(core_curves$`Core ID`), p = 1:nrow(periods), stringsAsFactors = FALSE) |>
  rowwise() |>
  mutate(c_from = carbon_since(`Core ID`, periods$from[p]), c_to = carbon_since(`Core ID`, periods$to[p])) |>
  ungroup() |>
  mutate(period = factor(periods$period[p], levels = periods$period),
         car = (c_from - c_to) * 1000 / (periods$to[p] - periods$from[p])) |>
  filter(!is.na(car)) |>
  left_join(distinct(core_curves, `Core ID`, zone), by = "Core ID") |>
  mutate(zone = lab_zone(zone))

# For the statistics: a zone x period mixed model with core as a random effect, e.g.
# lme4::lmer(log(car) ~ zone * period + (1 | `Core ID`), data = car_periods)
car_plot <- ggplot(car_periods, aes(zone, car, fill = zone)) +
  geom_boxplot(alpha = 0.45, outlier.shape = NA, width = 0.65) +
  geom_point(aes(colour = zone), size = 2, position = position_jitter(width = 0.08, seed = 2), show.legend = FALSE) +
  facet_wrap(~ period, nrow = 1) +
  scale_x_discrete(drop = FALSE) +
  scale_fill_manual(values = zone_cols, drop = FALSE) +
  scale_colour_manual(values = zone_cols) +
  labs(x = NULL, y = "Carbon accumulation rate (g C/m²/yr)", fill = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom", panel.spacing = unit(1.2, "lines"))

ggsave(file.path(output_folder, "06_accumulation_by_zone_and_period_SIMULATED.png"), car_plot, width = 12, height = 5, dpi = 200, bg = "white")

# Carbon laid down since each year. The slope is the accumulation rate. The zone line adds up the
# mean carbon added in each 2-year step over the cores that reach it (at least 2), so it does not
# jump when a core runs out of dated record
curves <- expand.grid(`Core ID` = unique(core_curves$`Core ID`), year = seq(1930, coring_year, by = 2), stringsAsFactors = FALSE) |>
  rowwise() |> mutate(carbon = carbon_since(`Core ID`, year)) |> ungroup() |>
  filter(!is.na(carbon)) |>
  left_join(distinct(core_curves, `Core ID`, zone), by = "Core ID") |>
  mutate(zone = lab_zone(zone))

zone_curves <- curves |>
  arrange(`Core ID`, desc(year)) |>
  group_by(`Core ID`) |> mutate(step = carbon - lag(carbon, default = 0)) |> ungroup() |>
  group_by(zone, year) |> filter(n() >= 2) |> summarise(step = mean(step), .groups = "drop") |>
  arrange(zone, desc(year)) |>
  group_by(zone) |> mutate(carbon = cumsum(step)) |> ungroup()

built_plot <- ggplot(curves, aes(year, carbon, colour = zone)) +
  geom_line(aes(group = `Core ID`), alpha = 0.3) +
  geom_line(data = zone_curves, linewidth = 1.4) +
  geom_vline(xintercept = 1980, linetype = "dotted") +
  scale_x_reverse() +
  scale_colour_manual(values = zone_cols, name = NULL) +
  labs(x = "Year (going back in time)", y = "Carbon laid down since that year (kg C/m²)") +
  theme(legend.position = "bottom")

ggsave(file.path(output_folder, "07_carbon_built_over_time_SIMULATED.png"), built_plot, width = 10, height = 6, dpi = 200, bg = "white")



# Step 6 - Accumulation across the estuary ------

# MOCK: the core values are spread across the map by inverse-distance weighting (IDW).
# The real build should use the Part 2C models with the accumulation rates as the response
grid_points <- st_coordinates(st_centroid(st_geometry(map_0_30)))
core_xy <- st_drop_geometry(cores_sf) |>
  mutate(x = xy[, 1], y = xy[, 2]) |>
  select(`Core ID`, x, y)

idw <- function(px, py, v, power = 2) {
  d <- sqrt(outer(grid_points[, 1], px, "-")^2 + outer(grid_points[, 2], py, "-")^2)
  w <- 1 / pmax(d, 1)^power
  as.vector(w %*% v / rowSums(w))
}

# 6a. The accumulation rate in each period (periods with at least 3 dated cores)
period_maps <- list()
for (pp in levels(car_periods$period)) {
  d <- car_periods |> filter(period == pp) |> left_join(core_xy, by = "Core ID")
  if (nrow(d) < 3) next
  m <- map_0_30[, "cell_id"]
  m$car <- idw(d$x, d$y, d$car)
  m$period <- paste0(pp, "  (n = ", nrow(d), " cores)")
  period_maps[[pp]] <- m
}
period_maps <- bind_rows(period_maps)

period_plot <- ggplot() +
  geom_sf(data = period_maps, aes(fill = car), colour = NA) +
  geom_sf(data = cores_sf, size = 0.8, colour = "white") +
  facet_wrap(~ period, nrow = 1) +
  scale_fill_viridis_c(option = "magma", name = "g C/m²/yr") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

ggsave(file.path(output_folder, "08_accumulation_maps_by_period_SIMULATED.png"), period_plot, width = 13, height = 4.5, dpi = 200, bg = "white")

# 6b. The stock building up: carbon added since 1980, as it stood in 1990, 2000, 2010 and at coring
snapshots <- expand.grid(`Core ID` = unique(core_curves$`Core ID`), at = c(1990, 2000, 2010, coring_year), stringsAsFactors = FALSE) |>
  rowwise() |> mutate(added = carbon_since(`Core ID`, 1980) - carbon_since(`Core ID`, at)) |> ungroup() |>
  filter(!is.na(added)) |>
  left_join(core_xy, by = "Core ID")

growth_maps <- bind_rows(lapply(split(snapshots, snapshots$at), function(d) {
  m <- map_0_30[, "cell_id"]
  m$added <- idw(d$x, d$y, d$added)
  m$at <- paste("By", d$at[1])
  m
}))

growth_plot <- ggplot() +
  geom_sf(data = growth_maps, aes(fill = added), colour = NA) +
  geom_sf(data = filter(cores_sf, `Core ID` %in% snapshots$`Core ID`), size = 0.8, colour = "white") +
  facet_wrap(~ at, nrow = 1) +
  scale_fill_viridis_c(option = "magma", name = "kg C/m²\nadded\nsince 1980") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

ggsave(file.path(output_folder, "09_stock_building_since_1980_SIMULATED.png"), growth_plot, width = 14, height = 4.5, dpi = 200, bg = "white")



# Step 7 - How accumulation builds the stock ------

# 7a. The 0-30 cm stock split by when it was laid down
stock_30 <- record |>
  group_by(`Core ID`, zone) |>
  summarise(c30 = approx(c(0, bottom_corrected_cm), c(0, cumulative_carbon_kg_m2), xout = 30)$y, .groups = "drop") |>
  filter(!is.na(c30)) # cores shorter than 30 cm have no measured 0-30 cm stock

by_period <- stock_30 |>
  rowwise() |>
  mutate(c2000 = min(carbon_since(`Core ID`, 2000), c30),
         c1980 = min(carbon_since(`Core ID`, 1980), c30),
         c1963 = min(carbon_since(`Core ID`, 1963), c30)) |>
  ungroup() |>
  mutate(`2000-2024` = c2000, `1980-2000` = c1980 - c2000, `1963-1980` = c1963 - c1980,
         across(c(`2000-2024`, `1980-2000`, `1963-1980`), ~ replace_na(.x, 0)),
         `Older than 1963, or beyond the dating` = c30 - `2000-2024` - `1980-2000` - `1963-1980`) |>
  group_by(zone) |>
  summarise(across(`2000-2024`:`Older than 1963, or beyond the dating`, mean)) |>
  pivot_longer(-zone, names_to = "period", values_to = "carbon") |>
  mutate(zone = lab_zone(zone),
         period = factor(period, levels = c("Older than 1963, or beyond the dating", "1963-1980", "1980-2000", "2000-2024")))

by_period_plot <- ggplot(by_period, aes(zone, carbon, fill = period)) +
  geom_col(width = 0.6, colour = "white") +
  scale_fill_manual(values = c("2000-2024" = "#7FB77E", "1980-2000" = "#4E8D5C", "1963-1980" = "#2B5B3A",
                               "Older than 1963, or beyond the dating" = "grey75"), name = NULL) +
  labs(x = NULL, y = "Carbon stock, 0-30 cm (kg C/m²)")

ggsave(file.path(output_folder, "10_stock_by_deposition_period_SIMULATED.png"), by_period_plot, width = 10, height = 6, dpi = 200, bg = "white")

# 7b. Burial speed x carbon content. Carbon accumulation = mass accumulation x %C (dashed lines);
# point size is the 0-30 cm stock that results
rates <- read_csv("outputs/part3c_accumulation/core_accumulation_rates.csv", show_col_types = FALSE) |>
  filter(window == "dated_record") |>
  left_join(stock_30, by = c("Core ID", "zone"))
carbon_pct <- record |>
  filter(mid_corrected_cm < 30) |>
  group_by(`Core ID`) |>
  summarise(c_pct_top = sum(section_mass_g_cm2 * total_carbon_pct) / sum(section_mass_g_cm2))
rates <- left_join(rates, carbon_pct, by = "Core ID") |> mutate(zone = lab_zone(zone))

car_lines <- expand.grid(mar = seq(0.05, 0.9, length.out = 200), car = c(50, 100, 200)) |>
  mutate(c_pct = car / (mar * 1e4) * 100) |>
  filter(c_pct < 6.5)

rate_plot <- ggplot(filter(rates, !is.na(c30)), aes(mar_g_cm2_yr_median, c_pct_top)) +
  geom_line(data = car_lines, aes(mar, c_pct, group = car), linetype = "dashed", colour = "grey55") +
  geom_text(data = car_lines |> group_by(car) |> slice_max(mar, n = 1), aes(mar, c_pct, label = paste(car, "g C/m²/yr")),
            hjust = 1, vjust = -0.5, size = 3, colour = "grey40") +
  geom_errorbar(aes(xmin = mar_g_cm2_yr_lower, xmax = mar_g_cm2_yr_upper, colour = zone), width = 0, orientation = "y", alpha = 0.6) +
  geom_point(aes(colour = zone, size = c30)) +
  scale_colour_manual(values = zone_cols, name = NULL) +
  scale_size_continuous(name = "0-30 cm stock\n(kg C/m²)", range = c(2, 7)) +
  labs(x = "Mass accumulation rate (g/cm²/yr)", y = "Total carbon, 0-30 cm (%)")

ggsave(file.path(output_folder, "11_burial_rate_x_carbon_content_SIMULATED.png"), rate_plot, width = 10.5, height = 7, dpi = 200, bg = "white")



# Step 8 - Interactive 3-D block ------

# The four depth layers as stacked slabs (each 100 m cell a block), coloured by carbon density,
# with the cores as columns of measured slices. Buttons peel the layers away.
# The deep layers are faded: they rest on 2 and 0 measured cores. Depth is stretched a lot
library(plotly)
library(htmlwidgets)

gap_cm <- 1.5 # a small gap between the slabs
opacity <- c(1, 1, 0.6, 0.45)
zone_text_cols <- c(MF = "#B08850", IM = "#2E7D32", NM = "#7CB342", RM = "#5C6BC0")

# Each cell as a slab: top and bottom faces, and a side wall only at the edge of the block
slab_mesh <- function(d, ztop, zbottom, cell_size) {
  col <- round((d$xmin - min(d$xmin)) / cell_size)
  row <- round((d$ymin - min(d$ymin)) / cell_size)
  key <- paste(col, row)
  has <- function(dc, dr) paste(col + dc, row + dr) %in% key
  south <- has(0, -1); north <- has(0, 1); west <- has(-1, 0); east <- has(1, 0)
  faces <- list()
  for (c in seq_len(nrow(d))) {
    x0 <- d$xmin[c]; x1 <- d$xmax[c]; y0 <- d$ymin[c]; y1 <- d$ymax[c]
    f <- list(
      list(c(x0, x1, x1, x0), c(y0, y0, y1, y1), rep(ztop, 4)),
      list(c(x0, x1, x1, x0), c(y0, y0, y1, y1), rep(zbottom, 4)))
    walls <- c(ztop, ztop, zbottom, zbottom)
    if (!south[c]) f[[length(f) + 1]] <- list(c(x0, x1, x1, x0), rep(y0, 4), walls)
    if (!north[c]) f[[length(f) + 1]] <- list(c(x0, x1, x1, x0), rep(y1, 4), walls)
    if (!west[c])  f[[length(f) + 1]] <- list(rep(x0, 4), c(y0, y1, y1, y0), walls)
    if (!east[c])  f[[length(f) + 1]] <- list(rep(x1, 4), c(y0, y1, y1, y0), walls)
    faces[[c]] <- data.frame(x = unlist(lapply(f, `[[`, 1)), y = unlist(lapply(f, `[[`, 2)),
                             z = unlist(lapply(f, `[[`, 3)), value = d$density[c])
  }
  corners <- bind_rows(faces)
  offset <- (seq_len(nrow(corners) / 4) - 1) * 4
  list(corners = corners, i = c(offset, offset), j = c(offset + 1, offset + 2), k = c(offset + 2, offset + 3))
}

cells <- list()
for (i in 1:nrow(layers)) {
  m <- st_read(map_file, layer = paste0("stock_", layers$top[i], "_", layers$bottom[i]), quiet = TRUE)
  bb <- t(sapply(st_geometry(m), st_bbox))
  cells[[i]] <- data.frame(xmin = bb[, "xmin"], xmax = bb[, "xmax"], ymin = bb[, "ymin"], ymax = bb[, "ymax"],
                           density = m$stock_pred / (layers$bottom[i] - layers$top[i]) * 100)
}
c_range <- range(unlist(lapply(cells, `[[`, "density"))) # core slices outside this take the end colours

block <- plot_ly()
for (i in 1:nrow(layers)) {
  mesh <- slab_mesh(cells[[i]], ztop = -layers$top[i] - (i > 1) * gap_cm / 2,
                    zbottom = -layers$bottom[i] + gap_cm / 2, cell_size = cell_size_m)
  label <- paste0(layers$name[i], " (", sum(incr$maxd >= layers$bottom[i]), " of 12 cores measured)")
  block <- block |> add_trace(
    type = "mesh3d",
    x = round(mesh$corners$x, 1), y = round(mesh$corners$y, 1), z = mesh$corners$z,
    i = mesh$i, j = mesh$j, k = mesh$k,
    intensity = round(mesh$corners$value, 2), intensitymode = "vertex",
    colorscale = "Viridis", cmin = c_range[1], cmax = c_range[2],
    showscale = (i == 1), colorbar = list(title = "Carbon density<br>(mg C/cm³)"),
    opacity = opacity[i], flatshading = TRUE,
    name = label, showlegend = TRUE,
    hovertemplate = paste0(label, "<br>%{intensity:.1f} mg C/cm³<extra></extra>"))
}

core_labels <- record |> distinct(`Core ID`, zone, x, y)
block <- block |>
  add_trace(type = "scatter3d", mode = "markers",
            x = record$x, y = record$y, z = -record$mid_corrected_cm,
            marker = list(size = 5, symbol = "square", color = record$carbon_density_g_cm3 * 1000,
                          colorscale = "Viridis", cmin = c_range[1], cmax = c_range[2], showscale = FALSE),
            name = "Cores (measured slices)",
            text = sprintf("%s, %.0f cm<br>%.1f mg C/cm³<br>%.1f %% C, %.2f g/cm³", record$`Core ID`,
                           record$mid_corrected_cm, record$carbon_density_g_cm3 * 1000,
                           record$total_carbon_pct, record$dbd_corrected),
            hoverinfo = "text") |>
  add_trace(type = "scatter3d", mode = "text",
            x = core_labels$x, y = core_labels$y, z = rep(12, nrow(core_labels)),
            text = sub("CHE_", "", core_labels$`Core ID`),
            textfont = list(color = zone_text_cols[core_labels$zone], size = 12),
            name = "Core labels (colour = zone)", hoverinfo = "none")

show_layers <- function(on) list(list(visible = c(1:4 %in% on, TRUE, TRUE)))
x_span <- diff(range(unlist(lapply(cells, `[[`, "xmin"))))
y_span <- diff(range(unlist(lapply(cells, `[[`, "ymin"))))

block <- block |> layout(
  scene = list(
    xaxis = list(title = "Easting (m)", showticklabels = FALSE),
    yaxis = list(title = "Northing (m)", showticklabels = FALSE),
    zaxis = list(title = "Depth (cm)", tickvals = c(0, -15, -30, -50, -100), ticktext = c("0", "15", "30", "50", "100")),
    aspectmode = "manual", aspectratio = list(x = 1, y = y_span / x_span, z = 0.45),
    camera = list(eye = list(x = 1.4, y = -1.5, z = 0.9))),
  updatemenus = list(list(type = "buttons", direction = "down", x = 0, y = 0.9, xanchor = "left", buttons = list(
    list(label = "All layers", method = "restyle", args = show_layers(1:4)),
    list(label = "Peel 0-15 cm", method = "restyle", args = show_layers(2:4)),
    list(label = "Peel to 30 cm", method = "restyle", args = show_layers(3:4)),
    list(label = "Measured layers only", method = "restyle", args = show_layers(1:2)),
    list(label = "Cores only", method = "restyle", args = show_layers(integer(0)))))),
  legend = list(x = 0, y = 0.05))

block_file <- file.path(output_folder, "12_carbon_3d_block.html")
saveWidget(block, normalizePath(block_file, mustWork = FALSE), selfcontained = TRUE, title = "Chemainus carbon 3-D block")
unlink(sub("\\.html$", "_files", block_file), recursive = TRUE)



# Step 9 - ArcGIS Pro voxel file ------

# A netCDF cube: 100 m cells x 5 cm slices to 1 m. Variables:
#   carbon_density (+ lower/upper 95%)  mg C/cm³ = layer stock / layer thickness
#   cores_measured                      cores (of 12) reaching the bottom of each slice
#   deposition_year                     CRS year of each slice, spread between cores by IDW (MOCK, SIMULATED dating)
# In ArcGIS Pro (3.x): open a Local Scene in WGS 84 / UTM zone 10N > Map > Add Data >
# Add Multidimensional Voxel Layer > pick the file. Set the vertical exaggeration to about 200-500.
# Try Sections, and an Isosurface at deposition_year = 1980
library(ncdf4)

slice_cm <- 5
grid <- rast(ext(vect(map_file, layer = "stock_0_15")), resolution = cell_size_m, crs = paste0("EPSG:", analysis_crs))
gx <- xFromCol(grid, 1:ncol(grid))
gy <- rev(yFromRow(grid, 1:nrow(grid)))    # south to north
z_top <- seq(0, 100 - slice_cm, by = slice_cm)
z_mid <- z_top + slice_cm / 2
as_xy <- function(r) t(as.matrix(r, wide = TRUE))[, nrow(r):1] # x by y, y increasing

density <- lower <- upper <- array(NA_real_, dim = c(length(gx), length(gy), length(z_mid)))
for (i in 1:nrow(layers)) {
  v <- vect(map_file, layer = paste0("stock_", layers$top[i], "_", layers$bottom[i]))
  thickness <- layers$bottom[i] - layers$top[i]
  d <- as_xy(rasterize(v, grid, field = "stock_pred")) / thickness * 100
  lo <- as_xy(rasterize(v, grid, field = "stock_lower")) / thickness * 100
  up <- as_xy(rasterize(v, grid, field = "stock_upper")) / thickness * 100
  for (k in which(z_mid > layers$top[i] & z_mid < layers$bottom[i])) {
    density[, , k] <- d; lower[, , k] <- lo; upper[, , k] <- up
  }
}
cores_measured <- sapply(z_top + slice_cm, function(b) sum(incr$maxd >= b))

cell_xy <- expand.grid(x = gx, y = gy)
dated_cores <- distinct(dated, `Core ID`, x, y)
deposition_year <- array(NA_real_, dim = dim(density))
for (k in seq_along(z_mid)) {
  yr <- sapply(dated_cores$`Core ID`, function(core) {
    d <- filter(dated, `Core ID` == core, !is.na(year))
    if (nrow(d) < 2 || z_mid[k] > max(d$mid_corrected_cm)) return(NA)
    approx(c(0, d$mid_corrected_cm), c(coring_year, d$year), xout = z_mid[k])$y
  })
  ok <- !is.na(yr)
  if (sum(ok) < 3) next # too few dated cores at this depth
  dist <- sqrt(outer(cell_xy$x, dated_cores$x[ok], "-")^2 + outer(cell_xy$y, dated_cores$y[ok], "-")^2)
  w <- 1 / pmax(dist, 1)^2
  deposition_year[, , k] <- matrix(as.vector(w %*% yr[ok] / rowSums(w)), nrow = length(gx))
}
deposition_year[is.na(density)] <- NA

dim_x <- ncdim_def("x", "m", gx, longname = "Easting (WGS 84 / UTM zone 10N)")
dim_y <- ncdim_def("y", "m", gy, longname = "Northing (WGS 84 / UTM zone 10N)")
dim_z <- ncdim_def("depth", "m", z_mid / 100, longname = "Depth below the sediment surface (slice middle)")
xyz <- list(dim_x, dim_y, dim_z)
nc_vars <- list(
  ncvar_def("carbon_density", "mg C cm-3", xyz, -9999, "Soil carbon density (inlabru mean)", prec = "float"),
  ncvar_def("carbon_density_lower", "mg C cm-3", xyz, -9999, "Carbon density, 95% range lower", prec = "float"),
  ncvar_def("carbon_density_upper", "mg C cm-3", xyz, -9999, "Carbon density, 95% range upper", prec = "float"),
  ncvar_def("deposition_year", "year", xyz, -9999, "Year the slice was laid down (SIMULATED Pb-210, IDW mock)", prec = "float"),
  ncvar_def("cores_measured", "count", list(dim_z), -1L, "Cores (of 12) that reach the bottom of this slice", prec = "integer"),
  ncvar_def("crs", "", list(), NULL, prec = "integer"))

voxel_file <- file.path(output_folder, "13_carbon_voxel_arcgis_SIMULATED.nc")
# netCDF-4 (HDF5) will not overwrite a file that is still open or locked. Close any handle left open
# by an earlier run in this R session, then delete the old file before writing the new one
if (exists("nc") && inherits(nc, "ncdf4")) try(nc_close(nc), silent = TRUE)
if (file.exists(voxel_file) && !file.remove(voxel_file)) {
  stop("Can't replace ", voxel_file, ". Close it in ArcGIS Pro, Panoply or any other program, or restart R, then run this Part again")
}
nc <- nc_create(voxel_file, nc_vars, force_v4 = TRUE)
ncvar_put(nc, "carbon_density", density)
ncvar_put(nc, "carbon_density_lower", lower)
ncvar_put(nc, "carbon_density_upper", upper)
ncvar_put(nc, "deposition_year", deposition_year)
ncvar_put(nc, "cores_measured", cores_measured)
ncatt_put(nc, "x", "standard_name", "projection_x_coordinate"); ncatt_put(nc, "x", "axis", "X")
ncatt_put(nc, "y", "standard_name", "projection_y_coordinate"); ncatt_put(nc, "y", "axis", "Y")
ncatt_put(nc, "depth", "standard_name", "depth"); ncatt_put(nc, "depth", "axis", "Z"); ncatt_put(nc, "depth", "positive", "down")
ncatt_put(nc, "crs", "grid_mapping_name", "transverse_mercator")
ncatt_put(nc, "crs", "crs_wkt", terra::crs(grid))
ncatt_put(nc, "crs", "spatial_ref", terra::crs(grid))
for (v in c("carbon_density", "carbon_density_lower", "carbon_density_upper", "deposition_year")) ncatt_put(nc, v, "grid_mapping", "crs")
ncatt_put(nc, 0, "Conventions", "CF-1.8")
ncatt_put(nc, 0, "title", "Chemainus Estuary soil carbon, by 100 m cell and 5 cm slice")
ncatt_put(nc, 0, "comment", "Below 30 cm most cores are extended by the BlueCarbon package (Part 1); see cores_measured. deposition_year uses SIMULATED dating")
nc_close(nc)

print(paste("Saved the technical figures in", output_folder))
