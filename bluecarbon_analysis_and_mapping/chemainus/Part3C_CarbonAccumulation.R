# --------------------------------------------------

# Part 3C - How fast is carbon building up? Carbon accumulation rates

# --------------------------------------------------

# Part 3B gave each layer an age. Here we ask: how much carbon has been laid down since
# a given year, and at what rate? That is the carbon accumulation rate (CAR), in g C/m²/yr.
#
# CAR over a window = carbon stock above the layer of that year / years in the window
#
# We use whole windows (since 1980, the imagery baseline, the last 100 years, and the whole
# dated record) rather
# than a rate for every sample, because a window average is far less noisy, and the
# 1980 window lines up with the zones (MF, IM, NM, RM), which are defined against 1980 imagery.
#
# A caution: CAR is the carbon buried in the window, not the carbon removed from the
# atmosphere. Some of the carbon came from elsewhere (rivers, the sea), and young
# carbon is still decomposing, so recent rates run high compared with long-term rates.

# In this script:
# 1. Ingest the sediment record (3A) and the CRS draws (3B)
# 2. For each window, find the layer of the start year, in every draw
# 3. Carbon, mass and depth above that layer, per year
# 4. Summarize by core and by zone
# 5. Put the ages onto the sediment record: the record in space and time
# 6. Simulated data only: did we get the true rates back?
# 7. Save

# Before you start: run Step 1 of run_analysis.R, and Parts 3A and 3B

library(dplyr)
library(readr)
library(ggplot2)

output_folder <- "outputs/part3c_accumulation"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)



# ============================================================

# Step 1 - Ingest ------

# ============================================================

record <- read_csv("outputs/part3a_sediment/sediment_record.csv", show_col_types = FALSE)
draws <- readRDS("outputs/part3b_chronology/crs_draws.rds")
ages <- read_csv("outputs/part3b_chronology/crs_ages.csv", show_col_types = FALSE)
flags <- read_csv("outputs/part3b_chronology/background_flags.csv", show_col_types = FALSE)

# Cumulative carbon and corrected depth at the bottom of each section, from the surface (0)
# Between section bottoms we interpolate in a straight line
# Two small functions: give them a core and a mass depth,
# they return the carbon above it (kg C/m²) and the corrected depth (cm)
carbon_at_mass <- function(core, mass) {
  d <- filter(record, `Core ID` == core)
  approx(c(0, d$mass_bottom_g_cm2), c(0, d$cumulative_carbon_kg_m2), xout = mass)$y
}

depth_at_mass <- function(core, mass) {
  d <- filter(record, `Core ID` == core)
  approx(c(0, d$mass_bottom_g_cm2), c(0, d$bottom_corrected_cm), xout = mass)$y
}



# ============================================================

# Step 2 - The layer of each start year ------

# ============================================================

# In each draw, the age-depth line runs through the top and bottom of every dated sample
# (age 0 at the surface). We find the mass depth where the age equals the window length.
# If the window is older than the deepest dated layer in that draw, it is not covered
# A function: give it one draw of one core's ages, and a window length (years),
# it returns the mass depth of the layer that age
mass_at_age <- function(d, window_years) {
  m <- c(0, rbind(d$mass_top_g_cm2, d$mass_bottom_g_cm2))
  a <- c(0, rbind(d$age_top, d$age_bottom))
  ok <- is.finite(a)
  if (max(a[ok]) < window_years) return(NA)
  approx(a[ok], m[ok], xout = window_years, ties = "ordered")$y
}

windows <- data.frame(
  window = paste0("since_", window_start_years),
  years = coring_year - window_start_years
)

layers <- list()
for (w in 1:nrow(windows)) {
  layers[[w]] <- draws |>
    group_by(`Core ID`, draw) |>
    summarise(mass_g_cm2 = mass_at_age(pick(everything()), windows$years[w]), .groups = "drop") |>
    mutate(window = windows$window[w], years = windows$years[w])
}

# One more window for every core: the whole dated record, from the surface to the bottom of
# the deepest dated sample. Its length differs between cores (and draws), but every core has one.
# Use it to compare cores whose dated record does not reach 1980
layers[[nrow(windows) + 1]] <- draws |>
  group_by(`Core ID`, draw) |>
  summarise(mass_g_cm2 = last(mass_bottom_g_cm2), years = last(age_bottom), .groups = "drop") |>
  mutate(window = "dated_record")

layers <- bind_rows(layers)



# ============================================================

# Step 3 - Carbon, mass and depth per year ------

# ============================================================

# CAR (g C/m²/yr) = carbon above (kg C/m²) x 1000 / years
# MAR (g/cm²/yr)  = mass above / years
# Accretion (mm/yr) = depth above (cm, corrected) x 10 / years. Compare it with local sea-level rise
layers <- layers |>
  group_by(`Core ID`) |>
  mutate(
    carbon_kg_m2 = carbon_at_mass(first(`Core ID`), mass_g_cm2),
    depth_cm = depth_at_mass(first(`Core ID`), mass_g_cm2)
  ) |>
  ungroup() |>
  mutate(
    car_g_m2_yr = carbon_kg_m2 * 1000 / years,
    mar_g_cm2_yr = mass_g_cm2 / years,
    accretion_mm_yr = depth_cm * 10 / years
  )



# ============================================================

# Step 4 - By core and by zone ------

# ============================================================

# A core gets a rate for a window only if at least 95% of its draws reach the start year.
# Otherwise the window is older than the dated part of the core
core_rates <- layers |>
  group_by(`Core ID`, window) |>
  summarise(
    share_of_draws_covered = mean(!is.na(car_g_m2_yr)),
    years_median = median(years, na.rm = TRUE),
    across(c(car_g_m2_yr, mar_g_cm2_yr, accretion_mm_yr),
           list(median = ~ median(.x, na.rm = TRUE),
                lower = ~ quantile(.x, 0.025, na.rm = TRUE),
                upper = ~ quantile(.x, 0.975, na.rm = TRUE))),
    .groups = "drop"
  ) |>
  mutate(across(car_g_m2_yr_median:accretion_mm_yr_upper,
                ~ ifelse(share_of_draws_covered >= 0.95, .x, NA))) |>
  left_join(select(flags, `Core ID`, zone, reached_background), by = "Core ID")

print(core_rates, width = Inf)

# Zone: mean and SD of the core medians (the spread between cores, not within them)
zone_rates <- core_rates |>
  filter(!is.na(car_g_m2_yr_median)) |>
  group_by(zone, window) |>
  summarise(
    n_cores = n(),
    car_g_m2_yr_mean = mean(car_g_m2_yr_median),
    car_g_m2_yr_sd = sd(car_g_m2_yr_median),
    accretion_mm_yr_mean = mean(accretion_mm_yr_median),
    accretion_mm_yr_sd = sd(accretion_mm_yr_median),
    .groups = "drop"
  )

print(zone_rates)

car_plot <- ggplot(filter(core_rates, !is.na(car_g_m2_yr_median)),
                   aes(car_g_m2_yr_median, `Core ID`, colour = zone, shape = reached_background)) +
  geom_errorbar(aes(xmin = car_g_m2_yr_lower, xmax = car_g_m2_yr_upper), width = 0, orientation = "y") +
  geom_point(size = 2) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1)) +
  facet_wrap(~ window) +
  labs(x = "Carbon accumulation rate (g C/m²/yr), 95% range", y = NULL, colour = NULL,
       shape = "Pb-210 reached background",
       title = "Carbon accumulation rate by core") +
  theme_bw()

print(car_plot)



# ============================================================

# Step 5 - The record in space and time ------

# ============================================================

# Each section gets the CRS age at its middle (best estimate), if it is in the dated part
section_ages <- list()
for (core in unique(ages$`Core ID`)) {
  a <- filter(ages, `Core ID` == core)
  m <- c(0, rbind(a$mass_top_g_cm2, a$mass_bottom_g_cm2))
  age <- c(0, rbind(a$age_top, a$age_bottom))
  r <- filter(record, `Core ID` == core)
  r$age_years <- approx(m, age, xout = (r$mass_top_g_cm2 + r$mass_bottom_g_cm2) / 2, ties = "ordered")$y
  section_ages[[core]] <- r
}

record_dated <- bind_rows(section_ages) |>
  mutate(year = coring_year - age_years)

# x, y, depth, year and the sediment properties: one row per section
print(select(record_dated, `Core ID`, x, y, mid_corrected_cm, year, total_carbon_pct, dbd_corrected))



# ============================================================

# Step 6 - Simulated data only: did we get the true rates back? ------

# ============================================================

# The fake data in make_fake_dating_data.R was made from known rates. If the CRS works,
# the true mass accumulation rate should sit inside the 95% range for most cores.
# (For the dated_record window the true rate is taken over its median length, a close approximation)
if (grepl("SIMULATED", dating_file) && file.exists("data/dating/SIMULATED_truth.csv")) {

  truth <- read_csv("data/dating/SIMULATED_truth.csv", show_col_types = FALSE)

  # True mass above each start year (the rate changes in 1980 for NM)
  # A function: the true mass laid down in a window, from the known rates
  true_mass <- function(rate_before, rate_after, years) {
    after_years <- pmin(years, coring_year - 1980)
    rate_after * after_years + rate_before * (years - after_years)
  }

  recovery <- core_rates |>
    filter(!is.na(mar_g_cm2_yr_median)) |>
    left_join(truth, by = c("Core ID", "zone")) |>
    mutate(
      true_mar = true_mass(rate_before_1980, rate_after_1980, years_median) / years_median,
      inside_95 = true_mar >= mar_g_cm2_yr_lower & true_mar <= mar_g_cm2_yr_upper,
      error_pct = (mar_g_cm2_yr_median - true_mar) / true_mar * 100
    ) |>
    select(`Core ID`, zone, window, true_mar, mar_g_cm2_yr_median, mar_g_cm2_yr_lower,
           mar_g_cm2_yr_upper, error_pct, inside_95)

  print(recovery)
  print(paste0("True rate inside the 95% range: ", sum(recovery$inside_95), " of ", nrow(recovery)))
  write_csv(recovery, file.path(output_folder, "SIMULATED_recovery_check.csv"))
}



# ============================================================

# Step 7 - Save ------

# ============================================================

write_csv(core_rates, file.path(output_folder, "core_accumulation_rates.csv"))
write_csv(zone_rates, file.path(output_folder, "zone_accumulation_rates.csv"))
write_csv(record_dated, file.path(output_folder, "sediment_record_dated.csv"))
ggsave(file.path(output_folder, "carbon_accumulation_rates.png"), car_plot, width = 10, height = 5, dpi = 200)
