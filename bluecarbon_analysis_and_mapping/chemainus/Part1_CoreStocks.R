# --------------------------------------------------

# Part 1 - Ingest the Digital Data Sheet and calculate stocks

# -----------------------------------------------

# How much carbon is under each square metre at each of our cores?

# In this script:
# 1. Ingest and organize the Excel workbook (sites, cores and sections)
# 2. Correct for compaction
# 3. Look at the profiles, carbon and bulk density down each core
# 4. Calculate the carbon stock for one depth, 0-15 cm and Calculate the carbon stock for every depth interval
# 5. Save

# Before you start: run Step 1 of run_analysis.R

library(readxl)
library(dplyr)
library(readr)
library(ggplot2)
library(BlueCarbon) # Package for correcting for compationa and calulating C-stocks to defined depths

# The workbook is set in Step 1 of run_analysis.R (field_workbook)
workbook <- field_workbook
output_folder <- "outputs/part1_stocks"

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)


# ======================================================

# Step 1 - Ingest and organize the Excel workbook ------

# ====================================================
# First organize the data by site

sites <- read_excel(workbook, sheet = "Field Data", skip = 2, col_types = "text") |>
  filter(!is.na(`Site ID`)) |>
  transmute(
    `Site ID`,
    site_latitude = as.numeric(Latitude),
    site_longitude = as.numeric(Longitude),
    site_zone = Strata
  ) |>
  group_by(`Site ID`) |>
  summarise(
    site_latitude = first(na.omit(site_latitude)),
    site_longitude = first(na.omit(site_longitude)),
    site_zone = first(na.omit(site_zone))
  )

# then by each individual core
cores <- read_excel(workbook, sheet = "Core Log", skip = 2, col_types = "text") |>
  filter(!is.na(`Core ID`)) |>
  transmute(
    `Core ID`,
    `Site ID`,
    Latitude = as.numeric(Latitude),
    Longitude = as.numeric(Longitude),
    zone = `Sampling zone`,
    inserted_cm = as.numeric(`Inserted length (cm)`),
    innerdepth_cm = as.numeric(`Inner corer depth (cm)`),
    adjusted_cm = as.numeric(`Adjusted Core length`)
  ) |>
  left_join(sites, by = "Site ID") |>
  # If a core has no location of its own, use its site's location
  mutate(
    Latitude = coalesce(Latitude, site_latitude),
    Longitude = coalesce(Longitude, site_longitude),
    zone = coalesce(zone, site_zone)
  )

# Organize by sections
sections <- read_excel(workbook, sheet = "Sample Data", skip = 2, col_types = "text") |>
  filter(!is.na(`Section ID`)) |>
  transmute(
    `Section ID`,
    `Core ID`,
    `Site ID`,
    top_cm = as.numeric(`Top depth (cm)`),
    bottom_cm = as.numeric(`Bottom depth (cm)`),
    dry_bulk_density_g_cm3 = as.numeric(`Bulk density (g/cm³)`),
    total_carbon_pct = as.numeric(`Total carbon (%)`),
    organic_carbon_pct = as.numeric(`Organic carbon (%)`),     # not used here, kept for Part 3A
    inorganic_carbon_pct = as.numeric(`Inorganic carbon (%)`), # not used here, kept for Part 3A
    nitrogen_pct = as.numeric(`Nitrogen (%)`)                  # not used here, kept for Part 3A
  )

head(sites)
head(cores)
head(sections)


# ===============================================

# Step 2 - Correct for compaction ------

# =================================================

# Compaction (%) = how much shorter the core is, out of its full length
cores <- cores |>
  mutate(
    compaction_cm = inserted_cm - innerdepth_cm,
    compaction_pct = compaction_cm / adjusted_cm * 100
  )

print(select(cores, `Core ID`, inserted_cm, innerdepth_cm, compaction_pct))

sections <- sections |>
  left_join(select(cores, `Core ID`, compaction_pct), by = "Core ID")

# decompact() function corrects compaction by depth:   corrected depth = depth / (1 - compaction)
# and by volume r more volume:   corrected density = density x (1 - compaction)
corrected_sections <- decompact(
  df = sections,
  core = "Core ID",
  compaction = "compaction_pct",
  mind = "top_cm",
  maxd = "bottom_cm",
  dbd = "dry_bulk_density_g_cm3"
)

# Add the thickness and middle depth of each section, and the carbon to use
corrected_sections <- corrected_sections |>
  mutate(
    h = maxd_corrected - mind_corrected,
    midd = (mind_corrected + maxd_corrected) / 2,
    oc = total_carbon_pct
  )


# ==============================================

# Step 3 - Visualizing the data -----------------

# ========================================

# Carbon and bulk density depth profile graphs

carbon_plot <- ggplot(corrected_sections, aes(total_carbon_pct, midd, colour = `Site ID`, group = `Core ID`)) +
  geom_path(alpha = 0.5) +
  geom_point(alpha = 0.75) +
  scale_y_reverse() +
  labs(x = "Carbon (%)", y = "Depth (cm)", title = "Carbon down each core") +
  theme_bw()

print(carbon_plot)

density_plot <- ggplot(corrected_sections, aes(dbd_corrected, midd, colour = `Site ID`, group = `Core ID`)) +
  geom_path(alpha = 0.5) +
  geom_point(alpha = 0.75) +
  scale_y_reverse() +
  labs(x = "Dry bulk density (g/cm³)", y = "Depth (cm)", title = "Bulk density down each core") +
  theme_bw()

print(density_plot)

# Cumulative Carbon Curves
#   carbon (g/cm²) = density (g/cm³) x carbon fraction x thickness (cm)
#  Convert units by: x  g/cm² x 1000/100 =  kg/m²
corrected_sections <- corrected_sections |>
  arrange(`Core ID`, midd) |>
  group_by(`Core ID`) |>
  mutate(
    section_carbon = dbd_corrected * total_carbon_pct / 100 * h * 10,
    cumulative_carbon = cumsum(section_carbon)
  ) |>
  ungroup()

cumulative_plot <- ggplot(corrected_sections, aes(cumulative_carbon, midd, colour = `Site ID`, group = `Core ID`)) +
  geom_path() +
  geom_point(size = 1.5) +
  scale_y_reverse() +
  labs(x = "Carbon stock from the surface (kg C/m²)", y = "Depth (cm)", title = "Carbon added up down each core") +
  theme_bw()

print(cumulative_plot)


# ====================================================================

# Step 4 - Calculate the carbon stock for different depth intervals

# =====================================================================

# first we calculate the first 15 cm of sediment

stock_15 <- estimate_oc_stock(
  df = corrected_sections,
  core = "Core ID",
  mind = "mind_corrected",
  maxd = "maxd_corrected",
  depth = 15,
  dbd = "dbd_corrected",
  oc = "oc"
)

# Convert to kg/m^2
stock_15$stock_kg_m2 <- stock_15$stock * 10
print(stock_15)


# Repeat this for all depth intervals

# First the stock from the surface down to each depth (cumulative)
stock_cumulative <- select(cores, `Core ID`)

# Note - AI helped to write this loop function

for (bottom in depth_bottoms) {

  stock_i <- estimate_oc_stock(
    df = corrected_sections,
    core = "Core ID",
    mind = "mind_corrected",
    maxd = "maxd_corrected",
    depth = bottom,
    dbd = "dbd_corrected",
    oc = "oc"
  )

  stock_cumulative[[paste0("stock_0_", bottom)]] <- stock_i$stock[match(stock_cumulative$`Core ID`, stock_i$core)] * 10
  stock_cumulative$maxd <- stock_i$maxd[match(stock_cumulative$`Core ID`, stock_i$core)]
}

stock_increments <- select(stock_cumulative, `Core ID`, maxd)

# Note - AI helped to write this loop function

for (i in 1:length(depth_tops)) {

  top <- depth_tops[i]
  bottom <- depth_bottoms[i]
  increment_name <- paste0("stock_", top, "_", bottom)

  if (top == 0) {
    stock_increments[[increment_name]] <- stock_cumulative[[paste0("stock_0_", bottom)]]
  } else {
    stock_increments[[increment_name]] <- stock_cumulative[[paste0("stock_0_", bottom)]] - stock_cumulative[[paste0("stock_0_", top)]]
  }
}

print(stock_increments)


# =====================================

# Step 5 - Save outputs  ------

# ====================================

# Add the core locations, which the maps need
core_info <- select(cores, `Core ID`, `Site ID`, zone, Latitude, Longitude)

stock_increments <- left_join(core_info, stock_increments, by = "Core ID")
stock_cumulative <- left_join(core_info, stock_cumulative, by = "Core ID")

write_csv(stock_increments, file.path(output_folder, "stock_increments.csv"))
write_csv(stock_cumulative, file.path(output_folder, "stock_cumulative.csv"))
# Every section, corrected for compaction. Part 3A builds the sediment record from this
write_csv(corrected_sections, file.path(output_folder, "sections_corrected.csv"))
ggsave(file.path(output_folder, "carbon_profiles.png"), carbon_plot, width = 9, height = 5, dpi = 200)
ggsave(file.path(output_folder, "density_profiles.png"), density_plot, width = 9, height = 5, dpi = 200)
ggsave(file.path(output_folder, "cumulative_carbon.png"), cumulative_plot, width = 8, height = 6, dpi = 200)


