# Part 4B - Community figures

# Plain-language figures for the community.
# Everything is saved in outputs/part4b_community_figures.
# File names ending in _SIMULATED use the fake Pb-210 data (make_fake_dating_data.R):
# their layout is final, their numbers are not results. Re-run this Part when the lab results arrive.
# The figures have no titles: the headline numbers for any text that goes with them are in
# carbon_numbers_for_text.csv

# In this script:
# 1. How much carbon is in 1 m of mud under one square metre, by zone
# 2. Heavy mud or light mud: which holds more carbon
# 3. Map: where the estuary stores its carbon (top 30 cm)
# 4. The mud as a history book: how deep each period reaches and the carbon it added

# Before you start: run Step 1 of run_analysis.R, and Parts 1 to 3 (and 2C for the map)

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(sf)

output_folder <- "outputs/part4b_community_figures"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

map_file <- "outputs/maps/inlabru/inlabru_stock.gpkg"   # the model the map comes from

zone_labels <- c(MF = "Mudflat", IM = "Intact marsh", NM = "New marsh", RM = "Recessed marsh")
zone_cols <- c("Mudflat" = "#B08850", "Intact marsh" = "#2E7D32", "New marsh" = "#7CB342", "Recessed marsh" = "#5C6BC0")
lab_zone <- function(z) factor(zone_labels[z], levels = zone_labels)
theme_set(theme_minimal(base_size = 13) + theme(panel.grid.minor = element_blank()))

record <- read_csv("outputs/part3a_sediment/sediment_record.csv", show_col_types = FALSE)
incr <- read_csv("outputs/part1_stocks/stock_increments.csv", show_col_types = FALSE)
cumu <- read_csv("outputs/part1_stocks/stock_cumulative.csv", show_col_types = FALSE)
dated <- read_csv("outputs/part3c_accumulation/sediment_record_dated.csv", show_col_types = FALSE)

co2_per_c <- 44 / 12       # 1 kg C = 3.67 kg CO2
co2_per_car <- 4.6         # US EPA: t CO2 per typical passenger car per year
numbers <- list()          # headline numbers for the text, saved at the end



# Step 1 - Carbon in 1 m of mud under one square metre ------

# Measured part: zone mean carbon density in 5 cm bins (bins reached by at least 2 cores).
# Below that, the Part 1 extension (BlueCarbon package) spread over each interval, faded
measured <- record |>
  mutate(bin_top = floor(mid_corrected_cm / 5) * 5) |>
  group_by(`Core ID`, zone, bin_top) |> summarise(cd = mean(carbon_density_g_cm3) * 1000, .groups = "drop") |>
  group_by(zone, bin_top) |> summarise(cd = mean(cd), n = n(), .groups = "drop") |>
  filter(n >= 2) |>
  mutate(bin_bottom = bin_top + 5, measured = TRUE)
deepest <- measured |> group_by(zone) |> summarise(deep = max(bin_bottom))

extended <- incr |>
  group_by(zone) |> summarise(across(starts_with("stock_"), mean)) |>
  pivot_longer(starts_with("stock_"), names_to = "iv", values_to = "stock") |>
  mutate(top = as.numeric(sub("stock_(\\d+)_.*", "\\1", iv)),
         bottom = as.numeric(sub(".*_(\\d+)$", "\\1", iv)),
         cd = stock / (bottom - top) * 100) |>      # kg C/m² per cm x 100 = mg C/cm³
  left_join(deepest, by = "zone") |>
  filter(bottom > deep) |>
  transmute(zone, bin_top = pmax(top, deep), bin_bottom = bottom, cd, measured = FALSE)

column <- bind_rows(select(measured, zone, bin_top, bin_bottom, cd, measured), extended) |>
  mutate(zone = lab_zone(zone), x = as.numeric(zone))
totals <- cumu |>
  group_by(zone) |> summarise(s30 = mean(stock_0_30), s100 = mean(stock_0_100)) |>
  mutate(zone = lab_zone(zone), x = as.numeric(zone))
deep_line <- deepest |> mutate(zone = lab_zone(zone), x = as.numeric(zone))

column_plot <- ggplot(column) +
  geom_rect(aes(xmin = x - 0.32, xmax = x + 0.32, ymin = bin_top, ymax = bin_bottom, fill = cd, alpha = measured), colour = NA) +
  geom_segment(data = deep_line, aes(x = x - 0.4, xend = x + 0.4, y = deep, yend = deep), linetype = "dashed") +
  geom_text(data = totals, aes(x = x, y = -11, label = sprintf("%.0f kg", s100)), fontface = "bold", size = 7) +
  geom_text(data = totals, aes(x = x, y = -3.5, label = sprintf("of carbon\n(≈ %.0f kg CO₂)", s100 * co2_per_c)),
            size = 3.3, colour = "grey30", lineheight = 0.9) +
  annotate("text", x = 4.45, y = 70, label = "Below the dashed line\nwe did not core:\nthese numbers are\nestimates (faded)",
           hjust = 0, size = 3.4, colour = "grey30") +
  scale_y_reverse(breaks = seq(0, 100, 20), labels = function(x) paste0(x, " cm"), expand = expansion(mult = c(0.02, 0.02))) +
  scale_x_continuous(breaks = 1:4, labels = levels(totals$zone), position = "top", limits = c(0.6, 5.3)) +
  scale_fill_gradient(low = "#F3E9D2", high = "#3B2A1A", name = "Carbon packed\ninto the mud\n(darker = more)", labels = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.45), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(face = "bold", size = 13))

ggsave(file.path(output_folder, "01_carbon_in_1m_of_mud.png"), column_plot, width = 11, height = 8, dpi = 200, bg = "white")

numbers$zone_kg_C_per_m2_0_100 <- with(totals, setNames(round(s100, 1), as.character(zone)))



# Step 2 - Heavy mud or light mud ------

# Dashed lines join points with the same carbon per cm³ (= bulk density x %C)
iso <- expand.grid(bd = seq(0.12, 2.05, length.out = 300), cd = c(10, 20, 30, 40)) |>
  mutate(c_pct = cd / 1000 / bd * 100) |>
  filter(c_pct <= 14)
iso_labels <- iso |> group_by(cd) |> slice_min(abs(c_pct - 0.9 * 14 / (cd / 10)), n = 1) |> ungroup()

mud_plot <- ggplot(record, aes(dbd_corrected, total_carbon_pct)) +
  geom_line(data = iso, aes(bd, c_pct, group = cd), colour = "grey55", linetype = "dashed") +
  geom_text(data = iso_labels, aes(bd, c_pct, label = paste0(cd, " mg C in each cm³")),
            colour = "grey40", size = 3.1, hjust = -0.05, vjust = -0.4) +
  geom_point(aes(colour = lab_zone(zone)), alpha = 0.75, size = 2) +
  annotate("label", x = 0.25, y = 12.8, hjust = 0, size = 3.6, label.size = 0, fill = "#E8F5E9",
           label = "LIGHT, SPONGY MUD\nfull of old roots and plant matter.\nLots of carbon in every scoop.") +
  annotate("label", x = 1.25, y = 8.8, hjust = 0, size = 3.6, label.size = 0, fill = "#F3E9D2",
           label = "HEAVY, SANDY OR SILTY MUD\nmostly mineral grains brought in by\nthe river and tides. Packed tight, but\nlittle carbon in each scoop.") +
  scale_colour_manual(values = zone_cols, name = NULL) +
  scale_x_continuous("How heavy the dry mud is (bulk density, g/cm³)  →  heavier", limits = c(0.1, 2.1)) +
  scale_y_continuous("How much of the dry mud is carbon (%)", limits = c(0, 14)) +
  theme(legend.position = "bottom")

ggsave(file.path(output_folder, "02_heavy_vs_light_mud.png"), mud_plot, width = 11, height = 7.5, dpi = 200, bg = "white")

numbers$spearman_rho_bulk_density_vs_carbon_pct <- round(cor(record$dbd_corrected, record$total_carbon_pct, method = "spearman"), 2)



# Step 3 - Map: where the estuary stores its carbon ------

# Three plain classes of the 0-30 cm stock (Mg C/ha = kg C/m² x 10).
# DRAFT: the area is the whole study boundary, not yet trimmed to marsh and mudflat
cores_sf <- cumu |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)
map_0_30 <- st_read(map_file, layer = "stock_0_30", quiet = TRUE)
cell_area <- as.numeric(st_area(map_0_30))
map_0_30$class <- cut(map_0_30$stock_pred * 10, breaks = c(-Inf, 60, 72, Inf), labels = c("Less", "Medium", "More"))

map_plot <- ggplot() +
  geom_sf(data = map_0_30, aes(fill = class), colour = NA) +
  geom_sf(data = cores_sf, shape = 21, fill = "white", size = 2.5) +
  scale_fill_manual(values = c(Less = "#E3D3A8", Medium = "#8DB369", More = "#2F5D34"), name = "Carbon in the\ntop 30 cm") +
  theme(axis.text = element_blank(), panel.grid = element_blank())

ggsave(file.path(output_folder, "03_carbon_map_top_30cm.png"), map_plot, width = 8, height = 8, dpi = 200, bg = "white")

numbers$map_area_ha <- round(sum(cell_area) / 1e4)
numbers$map_t_C_0_30 <- round(sum(map_0_30$stock_pred * cell_area) / 1000)
numbers$map_t_CO2_0_30 <- round(numbers$map_t_C_0_30 * co2_per_c)
numbers$map_car_years_0_30 <- round(numbers$map_t_CO2_0_30 / co2_per_car)



# Step 4 - The mud as a history book ------

# How deep the mud from 2000, 1980 and 1963 lies, and the carbon each period added (zones with 2+ dated cores)
horizons <- c(2000, 1980, 1963)
core_curves <- dated |>
  filter(!is.na(year)) |>
  group_by(`Core ID`, zone) |>
  reframe(year = c(coring_year, year),
          carbon_above = c(0, cumulative_carbon_kg_m2 - section_carbon_kg_m2 / 2),
          depth = c(0, mid_corrected_cm))
at_year <- function(core, yr, what) {
  d <- filter(core_curves, `Core ID` == core)
  if (min(d$year) > yr) return(NA)
  approx(rev(d$year), rev(d[[what]]), xout = yr, ties = mean)$y
}

history <- expand.grid(`Core ID` = unique(core_curves$`Core ID`), year = horizons, stringsAsFactors = FALSE) |>
  rowwise() |>
  mutate(depth = at_year(`Core ID`, year, "depth"), carbon = at_year(`Core ID`, year, "carbon_above")) |>
  ungroup() |>
  left_join(distinct(core_curves, `Core ID`, zone), by = "Core ID") |>
  group_by(zone, year) |>
  summarise(n = sum(!is.na(depth)), depth = mean(depth, na.rm = TRUE), carbon = mean(carbon, na.rm = TRUE), .groups = "drop") |>
  filter(n >= 2) |>
  mutate(zone = lab_zone(zone), x = as.numeric(zone))

period_names <- paste0(horizons, "–", c(coring_year, head(horizons, -1)))
bands <- history |>
  arrange(zone, desc(year)) |>
  group_by(zone, x) |>
  mutate(top = lag(depth, default = 0), to = lag(year, default = coring_year), c_band = carbon - lag(carbon, default = 0)) |>
  ungroup() |>
  mutate(period = factor(paste0(year, "–", to), levels = period_names))

history_plot <- ggplot(bands) +
  geom_rect(aes(xmin = x - 0.33, xmax = x + 0.33, ymin = top, ymax = depth, fill = period), colour = "white", linewidth = 0.8) +
  geom_text(aes(x = x, y = (top + depth) / 2, label = sprintf("%.1f kg C", c_band)), size = 3.6, colour = "white", fontface = "bold") +
  geom_text(aes(x = x + 0.36, y = depth, label = year), hjust = 0, size = 3.2, colour = "grey35") +
  scale_y_reverse(labels = function(x) paste0(x, " cm")) +
  scale_x_continuous(breaks = 1:4, labels = zone_labels, limits = c(0.6, 4.6), position = "top") +
  scale_fill_manual(values = setNames(c("#7FB77E", "#4E8D5C", "#2B5B3A"), period_names), name = "Mud laid down in") +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(face = "bold", size = 13), legend.position = "bottom")

ggsave(file.path(output_folder, "04_mud_history_book_SIMULATED.png"), history_plot, width = 11, height = 7.5, dpi = 200, bg = "white")

write_csv(as.data.frame(lapply(numbers, function(v) if (length(v) > 1) paste(names(v), v, sep = " = ", collapse = "; ") else v)) |>
            pivot_longer(everything(), names_to = "number", values_to = "value", values_transform = as.character),
          file.path(output_folder, "carbon_numbers_for_text.csv"))



print(paste("Saved the community figures in", output_folder))
