# Make a FAKE radionuclide sheet for testing Part 3B and 3C

# The real Pb-210, Ra-226 and Cs-137 results are not back from the lab yet.
# This script makes a simulated sheet in the same shape, so the Part 3 scripts
# can be written and checked now. Delete data/dating/SIMULATED_* when the real results arrive.

# How the fake data is made:
# - Each core gets 9 Pb-210 samples, spread down the core, taken from its existing sections
# - The 3 deepest of those also get Ra-226 (the supported Pb-210)
# - Every Pb-210 sample also gets Cs-137
# - Each zone gets its own TRUE mass accumulation rate (g/cm²/yr), set below
# - The Pb-210 flux is constant, so the CRS model should get the true rates back
# - Counting errors are added to every activity

# The true rates are saved too (SIMULATED_truth.csv), so Part 3C can check the CRS gets them back
# Run this from the chemainus folder. You only need to run it once

library(readxl)
library(dplyr)
library(readr)

set.seed(42)

field_workbook <- "data/field/Chem_carbondata.xlsx"
coring_year <- 2024
output_folder <- "data/dating"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)



# Step 1 - The sections, and their mass depth ------

# Mass depth (g/cm²) is the dry mass above a point. Compaction squashes the core
# but does not change the mass, so mass depth needs no compaction correction
sections <- read_excel(field_workbook, sheet = "Sample Data", skip = 2, col_types = "text") |>
  filter(!is.na(`Section ID`)) |>
  transmute(
    `Section ID`,
    `Core ID`,
    top_cm = as.numeric(`Top depth (cm)`),
    bottom_cm = as.numeric(`Bottom depth (cm)`),
    dbd = as.numeric(`Bulk density (g/cm³)`)
  ) |>
  arrange(`Core ID`, top_cm) |>
  group_by(`Core ID`) |>
  mutate(
    mass_bottom = cumsum(dbd * (bottom_cm - top_cm)),
    mass_top = mass_bottom - dbd * (bottom_cm - top_cm)
  ) |>
  ungroup()



# Step 2 - The true accumulation history of each zone ------

# Mass accumulation rate, g/cm²/yr. Made-up but reasonable values for a Pacific tidal marsh
#   MF mudflat:        fast, mineral sediment
#   IM intact marsh:   slow and steady
#   NM new marsh:      slow before 1980, then fast as the new marsh built up
#   RM recessed marsh: slow
zone_rates <- data.frame(
  zone = c("MF", "IM", "NM", "RM"),
  rate_before_1980 = c(0.35, 0.15, 0.20, 0.18),
  rate_after_1980 = c(0.35, 0.15, 0.45, 0.18)
)

cores <- distinct(sections, `Core ID`) |>
  mutate(zone = sub("CHE_([A-Z]+)_.*", "\\1", `Core ID`)) |>
  left_join(zone_rates, by = "zone") |>
  mutate(
    # Each core varies a little around its zone, by about 10%
    core_factor = exp(rnorm(n(), 0, 0.1)),
    rate_before_1980 = rate_before_1980 * core_factor,
    rate_after_1980 = rate_after_1980 * core_factor,
    # Pb-210 flux, Bq/cm²/yr (about 120 Bq/m²/yr), and the supported Pb-210 (Ra-226), Bq/kg
    flux = 0.012 * exp(rnorm(n(), 0, 0.1)),
    supported = runif(n(), 15, 25)
  )

# Age (years before coring) at a mass depth m, for one core
years_since_1980 <- coring_year - 1980
age_at_mass <- function(m, before, after) {
  mass_1980 <- after * years_since_1980
  ifelse(m <= mass_1980, m / after, years_since_1980 + (m - mass_1980) / before)
}

# Rate at that mass depth
rate_at_mass <- function(m, before, after) {
  ifelse(m <= after * years_since_1980, after, before)
}



# Step 3 - Pick the 9 dating samples in each core ------

# Spread evenly down the core, always including the top section
pick_samples <- function(core_sections, n = 9) {
  targets <- seq(min(core_sections$top_cm), max(core_sections$top_cm), length.out = n)
  rows <- sapply(targets, function(t) which.min(abs(core_sections$top_cm - t)))
  core_sections[sort(unique(rows)), ]
}

samples <- sections |>
  group_by(`Core ID`) |>
  group_modify(~ pick_samples(.x)) |>
  ungroup() |>
  left_join(cores, by = "Core ID")



# Step 4 - The true activities ------

lambda <- log(2) / 22.23 # Pb-210 decay constant, per year

# Each slice gets the average activity over its mass (50 points down the slice)
slice_mean <- function(f, top, bottom) {
  m <- seq(top, bottom, length.out = 50)
  mean(f(m))
}

samples <- samples |>
  rowwise() |>
  mutate(
    # Excess Pb-210 (Bq/g) at mass depth m = flux / rate x exp(-lambda x age)
    excess_true = slice_mean(function(m) {
      flux / rate_at_mass(m, rate_before_1980, rate_after_1980) *
        exp(-lambda * age_at_mass(m, rate_before_1980, rate_after_1980))
    }, mass_top, mass_bottom) * 1000,
    # Cs-137 (Bq/kg): a peak in 1963 (61 years before 2024), a little after it, none before 1954
    cs_true = slice_mean(function(m) {
      age <- age_at_mass(m, rate_before_1980, rate_after_1980)
      dilution <- 0.2 / rate_at_mass(m, rate_before_1980, rate_after_1980)
      peak <- 25 * exp(-0.5 * ((age - (coring_year - 1963)) / 5)^2)
      tail <- ifelse(age < coring_year - 1963, 3 * exp(-age / 30), 0)
      ifelse(age > coring_year - 1954, 0, (peak + tail) * dilution)
    }, mass_top, mass_bottom)
  ) |>
  ungroup()



# Step 5 - Add counting errors, as a lab would report them (1 SD) ------

samples <- samples |>
  group_by(`Core ID`) |>
  mutate(
    total_true = excess_true + supported,
    pb_error = sqrt((0.05 * total_true)^2 + 2^2),
    pb_total = total_true + rnorm(n(), 0, pb_error),
    # Ra-226 on the 3 deepest samples only
    has_ra = rank(-top_cm) <= 3,
    ra_error = ifelse(has_ra, 1.5, NA),
    ra = ifelse(has_ra, supported + rnorm(n(), 0, 1.5), NA),
    cs_error = sqrt((0.08 * cs_true)^2 + 0.5^2),
    cs = pmax(cs_true + rnorm(n(), 0, cs_error), 0)
  ) |>
  ungroup()



# Step 6 - Save ------

lab_sheet <- samples |>
  transmute(
    `Core ID`,
    `Sample ID` = `Section ID`,
    `Top depth (cm)` = top_cm,
    `Bottom depth (cm)` = bottom_cm,
    `Pb210 total (Bq/kg)` = round(pb_total, 1),
    `Pb210 error (Bq/kg)` = round(pb_error, 1),
    `Ra226 (Bq/kg)` = round(ra, 1),
    `Ra226 error (Bq/kg)` = round(ra_error, 1),
    `Cs137 (Bq/kg)` = round(cs, 2),
    `Cs137 error (Bq/kg)` = round(cs_error, 2)
  )

truth <- cores |>
  transmute(`Core ID`, zone, rate_before_1980, rate_after_1980, flux_Bq_cm2_yr = flux, supported_Bq_kg = supported)

write_csv(lab_sheet, file.path(output_folder, "SIMULATED_radionuclides.csv"), na = "")
write_csv(truth, file.path(output_folder, "SIMULATED_truth.csv"))

print(lab_sheet, n = 20)
