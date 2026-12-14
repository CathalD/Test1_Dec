"Blue Carbon Analysis and Reporting"

# Chemainus River Estuary Carbon Project

#setwd("C:/Users/cdoherty/Documents/Carbon Analysis and Mapping/BlueCarbon/Chemainus_Estuary/Carbon_ChemainusEstuary")

workbook <- "data/field/Chem_carbondata.xlsx"

#Option to compare to external data:
#reference_file <- "data/reference/janousek_core_locations.csv.gz"
reporting_depth_cm <- 100

output_folder <- "outputs/script1"  # Keep this path for the existing Script 2.

data_label <- "Chemainus River Estuary Carbon Project"    

#Configuration

diameter_cm <- 3


#For external data comparision
# Both field data and comparison data will have a "habitat label", here we will make sure they align
habitat_codes <- c(
  em = "EM", "salt marsh" = "EM", saltmarsh = "EM", "tidal marsh" = "EM",
  "emergent marsh" = "EM", sg = "SG", seagrass = "SG", eelgrass = "SG",
  "seagrass meadow" = "SG", "eelgrass meadow" = "SG",
  fl = "FL", tideflat = "FL", "tidal flat" = "FL", mudflat = "FL", "mud flat" = "FL",
  ts = "TS", "tidal swamp" = "TS", "tidal forest" = "TS", "tidal forested wetland" = "TS"
)
habitat_names <- c(EM = "Salt marsh", SG = "Seagrass", FL = "Tideflat", TS = "Tidal swamp")






# Analysis Starts here


# ==============================
# Import packages - 
library(readxl)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(janitor)


# Read in workbook sheet 1

sites <- read_excel(
  workbook,
  sheet = "Field Data",
  skip = 2,
  col_types = "text"
) |>
  filter(!is.na(`Site ID`), `Site ID` != "") |>
  transmute(
    `Site ID`,
    site_latitude = as.numeric(Latitude),
    site_longitude = as.numeric(Longitude),
    site_zone = as.character(Strata),
    habitat_record = as.character(`Habitat type`)
  ) |>
  group_by(`Site ID`) |>
  summarise(
    site_latitude = first(na.omit(site_latitude), default = NA_real_),
    site_longitude = first(na.omit(site_longitude), default = NA_real_),
    site_zone = first(na.omit(site_zone), default = NA_character_),
    habitat_record = first(na.omit(habitat_record), default = NA_character_),
    .groups = "drop"
  )

# We need the individual cores and compaction data
cores <- read_excel(
  workbook,
  sheet = "Core Log",
  skip = 2,
  col_types = "text"
) |>
  filter(!is.na(`Core ID`), `Core ID` != "") |>
  transmute(
    `Core ID`,
    `Site ID`,
    
    Latitude = as.numeric(Latitude),
    Longitude = as.numeric(Longitude),
    
    zone = as.character(`Sampling zone`),
    
    inserted_cm = as.numeric(`Inserted length (cm)`),
    innerdepth_cm = as.numeric(`Inner corer depth (cm)`),
    recovered_cm = as.numeric(`Recovered Core length`),
    adjusted_cm = as.numeric(`Adjusted Core length`),
    
    compaction_pct = as.numeric(`Compaction Factor`),
    
    # Replace this value with your actual internal corer diameter
    diameter_cm = diameter_cm
  ) |>
  left_join(
    sites,
    by = "Site ID",
    relationship = "many-to-one"
  ) |>
  mutate(
    Latitude = coalesce(Latitude, site_latitude),
    Longitude = coalesce(Longitude, site_longitude),
    
    zone = coalesce(zone, site_zone, "Unspecified"),
    
    ecosystem = unname(
      habitat_codes[tolower(trimws(habitat_record))]
    ),
    
    habitat = coalesce(
      unname(habitat_names[ecosystem]),
      "Unclassified"
    )
  ) |>
  select(
    -site_latitude,
    -site_longitude,
    -site_zone
  )

# ---- Import the sections too


sections <- read_excel(
  workbook,
  sheet = "Sample Data",
  skip = 2,
  col_types = "text"
) |>
  filter(!is.na(`Section ID`), `Section ID` != "") |>
  transmute(
    `Section ID`,
    `Core ID`,
    `Site ID`,
    
    top_cm = as.numeric(`Top depth (cm)`),
    bottom_cm = as.numeric(`Bottom depth (cm)`),
    
    dry_mass_g = as.numeric(`Dry Mass (g)`),
    dry_bdod = as.numeric(`Bulk density (g/cm³)`),
    loi_pct = as.numeric(`LOI₅₅₀ (%)`),
    organic_carbon_pct = as.numeric(`Organic carbon (%)`),
    total_carbon_pct = as.numeric(`Total carbon (%)`)
  ) |>
  left_join(
    cores,
    by = c("Core ID", "Site ID"),
    relationship = "many-to-one"
  ) |>
  mutate(
    thickness_cm = bottom_cm - top_cm
  )

# ==========================

# Stopping here to check what wee have so far:
# We ingested our workbook

# We organized and cleaned up 3 workbook sheets regarding
# 1. the Sites,
# 2. the cores within these sites, and 
# 3. the sampels within these cores


# Next we will import the "Blue Carbon Package and analyse the data

library(BlueCarbon)

# Option to model LOI - Org C relationship
# alternatively assume 0.5
#loi_intercept <-
#loi_slope <- 
# -----------------

# Step 1 is to adjust for compaction

# This is already calculated in out workbook
cores <- cores |>
  mutate(
    compaction_cm = inserted_cm - innerdepth_cm,
    compaction_pct = compaction_cm / adjusted_cm * 100
  )

# decompact cores

# add to the sections df
sections <- sections |>
  select(-any_of(c("compaction_cm", "compaction_pct"))) |>
  left_join(
    cores |>
      select(
        `Core ID`,
        `Site ID`,
        compaction_cm,
        compaction_pct
      ),
    by = c("Core ID", "Site ID"),
    relationship = "many-to-one"
  )

sections <- sections |>
  mutate(
    compaction_pct = as.numeric(compaction_pct),
    top_cm = as.numeric(top_cm),
    bottom_cm = as.numeric(bottom_cm),
    dry_bulk_density_g_cm3 = as.numeric(dry_bdod)
  )

corrected_sections <- BlueCarbon::decompact(
  df = sections,
  core = "Core ID",
  compaction = "compaction_pct",
  mind = "top_cm",
  maxd = "bottom_cm",
  dbd = "dry_bulk_density_g_cm3"
) 


# Now that compaction is corrected for, we can run some Carbon analyses

# Step 1 - depth interval, carbon and mid depth of each sample

corrected_sections <- corrected_sections |>
  mutate(
    h = maxd_corrected - mind_corrected, # depth interval of sample 
    oc =  total_carbon_pct,
    midd = (mind_corrected + maxd_corrected)/2 
  )

# Step 2 - Carbon stocks at different depths

# First we work through one depth, 0-15 cm
# The package cuts the core at the depth we give it
stock_15 <- estimate_oc_stock(
  df = corrected_sections,
  core = "Core ID",
  mind = "mind_corrected",
  maxd = "maxd_corrected",
  depth = 15,
  dbd = "dbd_corrected",
  oc = "oc"
)

# The package gives g/cm^2, multiply by 10 to get kg/m^2
stock_15 <- stock_15 |>
  mutate(
    `Core ID` = core,
    stock_0_15 = stock * 10
  ) |>
  select(`Core ID`, maxd, stock_0_15)

# Start our two data frames. For the first depth they are the same
stock_increments <- stock_15
stock_cumulative <- stock_15

# Now loop through the other depths
top_depths <- c(15, 30, 50)
bottom_depths <- c(30, 50, 100)

for (i in 1:3) {

  top <- top_depths[i]
  bottom <- bottom_depths[i]

  stock_i <- estimate_oc_stock(
    df = corrected_sections,
    core = "Core ID",
    mind = "mind_corrected",
    maxd = "maxd_corrected",
    depth = bottom,
    dbd = "dbd_corrected",
    oc = "oc"
  )

  # Cumulative stock, from the surface to this depth
  cumulative_name <- paste0("stock_0_", bottom)
  stock_cumulative[[cumulative_name]] <- stock_i$stock * 10

  # Increment, this depth minus the depth above it
  above_name <- paste0("stock_0_", top)
  increment_name <- paste0("stock_", top, "_", bottom)
  stock_increments[[increment_name]] <- stock_cumulative[[cumulative_name]] - stock_cumulative[[above_name]]
}

# Note - where a core is shorter than the depth, the package extends a straight line
# through its cumulative carbon. Compare maxd with the depth to see which cores these are.
print(stock_increments)
print(stock_cumulative)


# Now we have out data frame we will be using, including:

# 1. Carbon stocks (kg/m^2) to different depths
# 2. Bulk density corrected for compaction
# 3. Depth intervals corrected for compaction

# we can now apply summary statistics to the data...

# Create a mapping df

Profiles <- corrected_sections |>
  select(`Core ID`, `Site ID`, midd, total_carbon_pct, dbd_corrected) |>
  mutate(
    core_id = `Core ID`,
    site_id = `Site ID`,
    tc_pct = total_carbon_pct,
    bdb_cor = dbd_corrected
  )


# Plot the data (Note to self - Make it a little more appealing...)
Profile_plot1 <- ggplot(
  Profiles,
  aes(tc_pct, midd, colour = site_id, group = core_id)) +
  geom_path(alpha = 0.5) +
  geom_point(alpha = 0.75)+
  scale_y_reverse()+
  labs(
    x = "Carbon concentration (%)",
    y = "depth below ground surface (cm)",
    colour = "site_id"
  ) +
  theme_bw()
print(Profile_plot1)



Profile_plot2 <- ggplot(
  Profiles,
  aes(dbd_corrected, midd, colour = site_id, group = core_id)) +
  geom_path(alpha = 0.5) +
  geom_point(alpha = 0.75)+
  scale_y_reverse()+
  labs(
    x = "Dry Bulk Density (g/cm^3)",
    y = "depth below ground surface (cm)",
    colour = "site_id"
  ) +
  theme_bw()
print(Profile_plot2)


# Cumulative carbon data

cumulative_df <- corrected_sections |>
  select(`Core ID`, `Site ID`, midd, h, total_carbon_pct, dbd_corrected, oc) |>
  mutate(
    C_sample = (total_carbon_pct/100*dbd_corrected*h)*(1000/100)
  ) |>
  arrange(`Core ID`, midd) |>
  group_by(`Core ID`) |>
  mutate(cumulative_c = cumsum(C_sample))|>
  ungroup()

cumulative_plot1 <- ggplot(
  cumulative_df,
  aes(cumulative_c, midd, group = `Core ID`, colour = `Site ID`)
) +
  geom_path() + geom_point(size = 1.5) +
  labs(title = "Cumulative measured carbon stock", subtitle = data_label,
       x = "Carbon stock (kg C/m²)", y = "Depth below ground surface (cm)", colour = "Zone",) +
  theme_bw()
print(cumulative_plot1)



# Export as Mapping Data compatible in data folder for next steps:

# Core locations, to add to both of our stock data frames
core_info <- cores |>
  select(`Core ID`, `Site ID`, zone, Latitude, Longitude)

stock_increments <- core_info |>
  left_join(stock_increments, by = "Core ID")

stock_cumulative <- core_info |>
  left_join(stock_cumulative, by = "Core ID")

# Measured stock for the full length of each core
stock_max <- cumulative_df |>
  group_by(`Core ID`) |>
  summarise(stock_max = sum(C_sample))

mapping_data <- stock_increments |>
  left_join(stock_max, by = "Core ID")


dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
write_csv(stock_increments, file.path(output_folder, "stock_increments.csv"))
write_csv(stock_cumulative, file.path(output_folder, "stock_cumulative.csv"))
write_csv(mapping_data, file.path(output_folder, "core_summary.csv"))
write_csv(mapping_data, file.path(output_folder, "mapping_data.csv"))
ggsave(file.path(output_folder, "sediment_profiles.png"), Profile_plot1, width = 9, height = 5, dpi = 200)
ggsave(file.path(output_folder, "cumulative_carbon_stock.png"), cumulative_plot1, width = 8, height = 6, dpi = 200) 
