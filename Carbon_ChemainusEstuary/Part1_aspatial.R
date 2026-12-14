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

# Step 1 - estimate carbon stocks

corrected_sections <- corrected_sections |>
  mutate(
    h = maxd_corrected - mind_corrected, # depth interval of sample 
    oc =  total_carbon_pct,
    midd = (mind_corrected + maxd_corrected)/2 
  )

stocks <- estimate_oc_stock(
  df = corrected_sections,
  core = "Core ID",
  mind = "mind_corrected",
  maxd = "maxd_corrected",
  dbd = "dbd_corrected",
  oc = "oc"
)

stocks_100 <- estimate_oc_stock(
  df = corrected_sections,
  core = "Core ID",
  mind = "mind_corrected",
  maxd = "maxd_corrected",
  depth = 100,
  dbd = "dbd_corrected",
  oc = "oc"
)

stocks_30 <- estimate_oc_stock(
  df = corrected_sections,
  core = "Core ID",
  mind = "mind_corrected",
  maxd = "maxd_corrected",
  depth = 30,
  dbd = "dbd_corrected",
  oc = "oc"
)


stocks <- stocks |>
  mutate(
    stock_kgm2 = (stocks$stock)* ((100*100)/(1000))
  )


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

# First add the carbon dat aback into the cores df

stock_data <- cumulative_df |>
  group_by(`Core ID`)|>
  summarise(
    stock_0_15 = sum(C_sample[midd>= 0 & midd < 15], na.rm = TRUE),
    stock_15_30 = sum(C_sample[midd>= 15 & midd < 30], na.rm = TRUE),
    stock_30_50 = sum(C_sample[midd>= 30 & midd < 50], na.rm = TRUE),
    stock_50_100 = sum(C_sample[midd>= 50 & midd < 100], na.rm = TRUE),
    stock_max = sum(C_sample),
    stock_max_check = stock_0_15 + stock_15_30 + stock_30_50 + stock_50_100
  )

clean_data <- cores |>
  select(`Core ID`, `Site ID`, zone, Latitude, Longitude)|>
  left_join(
    stocks|>
      mutate(
        `Core ID` = core
      ),
    select(`Core ID`, maxd),
    by = "Core ID")


mapping_data <- clean_data |>
  select(`Core ID`, `Site ID`, zone, Latitude, Longitude, maxd, stock)|>
  left_join(
    stock_data|>
      select(`Core ID`, stock_0_15, stock_15_30, stock_30_50, stock_50_100, stock_max),
    by = "Core ID")


dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
write_csv(mapping_data, file.path(output_folder, "core_summary.csv"))
write_csv(mapping_data, file.path(output_folder, "mapping_data.csv"))
ggsave(file.path(output_folder, "sediment_profiles.png"), Profile_plot1, width = 9, height = 5, dpi = 200)
ggsave(file.path(output_folder, "cumulative_carbon_stock.png"), cumulative_plot1, width = 8, height = 6, dpi = 200) 
