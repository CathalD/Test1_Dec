# --------------------------------------------------

# Part 3A - The sediment record: what is the marsh made of, down each core?

# --------------------------------------------------

# Part 1 added the carbon up into stocks. Here we keep every section, so we can see
# how the physical (bulk density) and chemical (carbon, nitrogen, C:N) make-up of the
# sediment changes with depth, between zones and across the estuary.
# This is the 3-D record: x and y from the core location, z from the depth.
# Part 3B adds time to it.

# In this script:
# 1. Bring in the sections and cores from Part 1 (already corrected for compaction)
# 2. Add mass depth
# 3. Add the chemistry: carbon density and C:N
# 4. Build the 3-D record (x, y, depth) and save it
# 5. Look at the profiles, by zone
# 6. Summarize each zone by depth interval

# Before you start: run Step 1 of run_analysis.R, and Part 1

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(sf)

sections_file <- "outputs/part1_stocks/sections_corrected.csv"
cores_file <- "outputs/part1_stocks/stock_increments.csv"
output_folder <- "outputs/part3a_sediment"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)



# ============================================================

# Step 1 - Bring in the sections and cores from Part 1 ------

# ============================================================

# Part 1 has already read the workbook and corrected every section for compaction
# (BlueCarbon::decompact), so we start from its outputs
sections <- read_csv(sections_file, show_col_types = FALSE)

cores <- read_csv(cores_file, show_col_types = FALSE) |>
  select(`Core ID`, `Site ID`, zone, Latitude, Longitude)

# How complete is each measurement? Organic carbon is missing below the top of many cores,
# so like Part 1 we use total carbon (inorganic carbon is small here, see the summary)
print(summarise(sections, across(c(dry_bulk_density_g_cm3, total_carbon_pct, organic_carbon_pct,
                                   inorganic_carbon_pct, nitrogen_pct), ~ sum(!is.na(.x)))))
print(summary(sections$inorganic_carbon_pct))



# ============================================================

# Step 2 - Add mass depth ------

# ============================================================

# Mass depth (g/cm²) is the dry mass above a point. Compaction squashes the core but
# does not change its mass, so mass depth is the same before and after the correction.
# Part 3B dates the sediment by mass depth for this reason
record <- sections |>
  select(-`Site ID`) |>
  left_join(cores, by = "Core ID") |>
  arrange(`Core ID`, top_cm) |>
  group_by(`Core ID`) |>
  mutate(
    dbd = dry_bulk_density_g_cm3,
    top_corrected_cm = mind_corrected,
    bottom_corrected_cm = maxd_corrected,
    mid_corrected_cm = midd,
    section_mass_g_cm2 = dbd * (bottom_cm - top_cm),
    mass_bottom_g_cm2 = cumsum(section_mass_g_cm2),
    mass_top_g_cm2 = mass_bottom_g_cm2 - section_mass_g_cm2
  ) |>
  ungroup()

# Check: the mass is the same either way
stopifnot(all.equal(
  record$section_mass_g_cm2,
  record$dbd_corrected * (record$bottom_corrected_cm - record$top_corrected_cm)
))



# ============================================================

# Step 3 - Add the chemistry ------

# ============================================================

# Carbon density (g C/cm³) = corrected density x carbon fraction
# Section carbon (kg C/m²) and the running total down the core come straight from Part 1
# C:N is molar: (carbon / 12) / (nitrogen / 14). Marsh plants are about 15-40, algae and
# marine organic matter about 6-10, so C:N hints at where the carbon came from
record <- record |>
  mutate(
    carbon_density_g_cm3 = dbd_corrected * total_carbon_pct / 100,
    section_carbon_kg_m2 = section_carbon,
    cumulative_carbon_kg_m2 = cumulative_carbon,
    cn_molar = (total_carbon_pct / 12) / (nitrogen_pct / 14)
  )



# ============================================================

# Step 4 - The 3-D record ------

# ============================================================

# x and y in the same projection as the maps (UTM 10N), z is the corrected depth
core_xy <- cores |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(analysis_crs)

core_xy <- data.frame(
  `Core ID` = core_xy$`Core ID`,
  x = st_coordinates(core_xy)[, 1],
  y = st_coordinates(core_xy)[, 2],
  check.names = FALSE
)

record <- left_join(record, core_xy, by = "Core ID") |>
  select(
    `Core ID`, `Site ID`, zone, x, y,
    top_cm, bottom_cm, top_corrected_cm, bottom_corrected_cm, mid_corrected_cm,
    mass_top_g_cm2, mass_bottom_g_cm2, section_mass_g_cm2,
    dbd, dbd_corrected, total_carbon_pct, organic_carbon_pct, inorganic_carbon_pct, nitrogen_pct,
    cn_molar, carbon_density_g_cm3, section_carbon_kg_m2, cumulative_carbon_kg_m2
  )

write_csv(record, file.path(output_folder, "sediment_record.csv"))



# ============================================================

# Step 5 - The profiles, by zone ------

# ============================================================

zone_labels <- c(MF = "MF mudflat", IM = "IM intact marsh", NM = "NM new marsh", RM = "RM recessed marsh")

profile_data <- record |>
  mutate(zone = zone_labels[zone]) |>
  select(`Core ID`, zone, mid_corrected_cm,
         `Bulk density (g/cm³)` = dbd_corrected,
         `Total carbon (%)` = total_carbon_pct,
         `Nitrogen (%)` = nitrogen_pct,
         `C:N (molar)` = cn_molar,
         `Carbon density (g C/cm³)` = carbon_density_g_cm3) |>
  pivot_longer(-c(`Core ID`, zone, mid_corrected_cm), names_to = "property")

profile_plot <- ggplot(profile_data, aes(value, mid_corrected_cm, colour = zone, group = `Core ID`)) +
  geom_path(alpha = 0.6) +
  geom_point(size = 0.8, alpha = 0.7) +
  scale_y_reverse() +
  facet_wrap(~ property, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "Depth, corrected for compaction (cm)", colour = NULL,
       title = "The sediment down each core") +
  theme_bw() +
  theme(legend.position = "bottom")

print(profile_plot)



# ============================================================

# Step 6 - Each zone by depth interval ------

# ============================================================

# For each core and interval: the mass and carbon in the interval, using only measured
# sections (no extending below the core, unlike Part 1). A section that crosses the
# boundary is split by thickness. A core counts in an interval only if it reaches the bottom
interval_summary <- list()

for (i in 1:length(depth_tops)) {
  top <- depth_tops[i]
  bottom <- depth_bottoms[i]

  interval_summary[[i]] <- record |>
    mutate(
      overlap = pmax(0, pmin(bottom_corrected_cm, bottom) - pmax(top_corrected_cm, top)),
      share = overlap / (bottom_corrected_cm - top_corrected_cm)
    ) |>
    group_by(`Core ID`, zone) |>
    summarise(
      reaches_bottom = max(bottom_corrected_cm) >= bottom,
      mass = sum(section_mass_g_cm2 * share),
      carbon = sum(section_mass_g_cm2 * share * total_carbon_pct / 100),
      nitrogen = sum(section_mass_g_cm2 * share * nitrogen_pct / 100),
      .groups = "drop"
    ) |>
    filter(reaches_bottom) |>
    mutate(
      interval_cm = paste0(top, "-", bottom),
      dbd_corrected = mass / (bottom - top),
      total_carbon_pct = carbon / mass * 100,
      cn_molar = (carbon / 12) / (nitrogen / 14),
      stock_kg_m2 = carbon * 10
    )
}

core_intervals <- bind_rows(interval_summary)

# Zone mean and SD across cores. With 3 cores a zone, the SD is rough
zone_intervals <- core_intervals |>
  group_by(zone, interval_cm) |>
  summarise(
    n_cores = n(),
    across(c(dbd_corrected, total_carbon_pct, cn_molar, stock_kg_m2),
           list(mean = mean, sd = sd)),
    .groups = "drop"
  ) |>
  arrange(match(interval_cm, paste0(depth_tops, "-", depth_bottoms)), zone)

print(zone_intervals, width = Inf)



# ============================================================

# Step 7 - Save ------

# ============================================================

write_csv(core_intervals, file.path(output_folder, "core_intervals.csv"))
write_csv(zone_intervals, file.path(output_folder, "zone_intervals.csv"))
ggsave(file.path(output_folder, "sediment_profiles.png"), profile_plot, width = 13, height = 6, dpi = 200)
