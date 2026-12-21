# --------------------------------------------------

# Part 3B - How old is the sediment? Pb-210 dating with the CRS model

# --------------------------------------------------

# Pb-210 falls from the air at a steady rate, gets buried with the sediment and decays
# with a half-life of 22.2 years. The deeper (older) the layer, the less is left.
# Counting what is left down the core tells us the age of each layer, back about 100-150 years.

# In this script:
# 1. Ingest the lab results, and match each sample to its mass depth (Part 3A)
# 2. Excess Pb-210 = total Pb-210 - supported Pb-210 (from Ra-226)
# 3. Where does the excess run out? (the background depth)
# 4. The CRS model: inventory, age and mass accumulation rate
# 5. Uncertainty: repeat the CRS with the counting errors (Monte Carlo)
# 6. Check against Cs-137: does the 1963 peak land at 1963?
# 7. Save

# Before you start: run Step 1 of run_analysis.R, and Part 3A

library(dplyr)
library(readr)
library(ggplot2)

output_folder <- "outputs/part3b_chronology"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

record <- read_csv("outputs/part3a_sediment/sediment_record.csv", show_col_types = FALSE)

lambda <- log(2) / pb210_half_life # decay constant, per year

set.seed(seed)



# ============================================================

# Step 1 - Ingest the lab results ------

# ============================================================

lab <- read_csv(dating_file, show_col_types = FALSE) |>
  transmute(
    `Core ID`,
    `Sample ID`,
    top_cm = `Top depth (cm)`,
    bottom_cm = `Bottom depth (cm)`,
    pb_total = `Pb210 total (Bq/kg)`,
    pb_error = `Pb210 error (Bq/kg)`,
    ra = `Ra226 (Bq/kg)`,
    ra_error = `Ra226 error (Bq/kg)`,
    cs = `Cs137 (Bq/kg)`,
    cs_error = `Cs137 error (Bq/kg)`
  )

# Each dating sample is a slice from the carbon sections, so we look up its mass depth.
# The depths are the field (uncorrected) depths, the same as the workbook
lab <- lab |>
  left_join(
    select(record, `Core ID`, zone, top_cm, bottom_cm, mass_top_g_cm2, mass_bottom_g_cm2,
           top_corrected_cm, bottom_corrected_cm),
    by = c("Core ID", "top_cm", "bottom_cm")
  ) |>
  arrange(`Core ID`, top_cm)

# Every sample must match a section
if (any(is.na(lab$mass_top_g_cm2))) {
  print(filter(lab, is.na(mass_top_g_cm2)))
  stop("Some dating samples do not match a section in the workbook")
}



# ============================================================

# Step 2 - Excess Pb-210 ------

# ============================================================

# Supported Pb-210 comes from radium in the sediment itself, so it carries no age.
# Each core's supported level is the mean of its Ra-226 samples
supported <- lab |>
  filter(!is.na(ra)) |>
  group_by(`Core ID`) |>
  summarise(
    n_ra = n(),
    supported = mean(ra),
    # error of the mean: the counting errors, or the spread between samples if that is bigger
    supported_error = max(sqrt(sum(ra_error^2)) / n(), sd(ra) / sqrt(n()))
  )

print(supported)

lab <- lab |>
  left_join(supported, by = "Core ID") |>
  mutate(
    excess = pb_total - supported,
    excess_error = sqrt(pb_error^2 + supported_error^2),
    mass_mid_g_cm2 = (mass_top_g_cm2 + mass_bottom_g_cm2) / 2
  )



# ============================================================

# Step 3 - The background depth ------

# ============================================================

# Below a certain depth the excess is indistinguishable from zero: the Pb-210 has decayed away.
# A sample is below detection when its excess is under 2 errors. The background starts at the
# shallowest sample from which every sample down is below detection (one noisy low sample
# higher up does not end the dating).
# If even the deepest sample still has excess, the core did not reach background. CRS then
# needs more of its inventory from below the core (Step 4). Those ages are less certain,
# and the core is flagged
lab <- lab |>
  group_by(`Core ID`) |>
  mutate(
    below_detection = excess < 2 * excess_error,
    at_background = rev(cumall(rev(below_detection)))
  ) |>
  ungroup()

core_flags <- lab |>
  group_by(`Core ID`, zone) |>
  summarise(
    samples_above_background = sum(!at_background),
    reached_background = any(at_background),
    .groups = "drop"
  )

print(core_flags)



# ============================================================

# Step 4 - The CRS model ------

# ============================================================

# CRS: Constant Rate of Supply. The Pb-210 flux to the surface is constant, but the
# sediment rate can change. With A0 the total excess inventory (Bq/cm²) and A(m) the
# inventory below mass depth m:
#   age(m)  = ln(A0 / A(m)) / lambda
#   rate(m) = lambda x A(m) / C(m)       (g/cm²/yr, C in Bq/g)
#
# The inventory adds up the excess down the whole core, the background samples included.
# One background sample is too low to tell from zero, but together they still hold some
# excess, and leaving it out would make the deepest ages too old. A negative excess counts as zero.
#   - inside each sample:       activity x sample mass
#   - in the gaps between them: exponential between the two neighbours (a straight line
#                               when one of them is zero)
#   - below the last sample:    nothing if the core reached background. If not, we extend
#                               the decline of the dated samples, activity = a x exp(-k x mass depth),
#                               which adds (activity at the bottom) / k. Low activities are very
#                               uncertain on the log scale, so each sample is weighted by
#                               (activity / error)^2. These cores are flagged

# A function: give it one core's samples (mass depths and excess Pb-210),
# it returns the CRS age and mass accumulation rate of each sample
crs_age_model <- function(mass_top, mass_bottom, excess_bq_kg, excess_error_bq_kg, dated, reached_background) {

  n <- length(mass_top)
  c_bq_g <- pmax(excess_bq_kg, 0) / 1000
  mass_mid <- (mass_top + mass_bottom) / 2

  # Inventory inside each sample
  in_sample <- c_bq_g * (mass_bottom - mass_top)

  # Inventory in the gap below each sample (to the top of the next one)
  in_gap <- numeric(n)
  for (i in seq_len(n - 1)) {
    gap <- mass_top[i + 1] - mass_bottom[i]
    a <- c_bq_g[i]
    b <- c_bq_g[i + 1]
    if (gap <= 0) next
    if (a > 0 && b > 0 && abs(a - b) > 1e-9) {
      in_gap[i] <- gap * (a - b) / log(a / b)
    } else {
      in_gap[i] <- gap * (a + b) / 2
    }
  }

  # Tail below the last sample
  tail <- 0
  if (!reached_background) {
    use <- dated & c_bq_g > 0
    w <- (excess_bq_kg[use] / excess_error_bq_kg[use])^2
    k <- unname(-coef(lm(log(c_bq_g[use]) ~ mass_mid[use], weights = w))[2])
    tail <- if (is.finite(k) && k > 0) c_bq_g[n] * exp(-k * (mass_bottom[n] - mass_mid[n])) / k else NA
  }

  # Inventory below the bottom, the middle and the top of each sample
  # (below the bottom of sample i = the gap under it + every sample and gap further down + the tail)
  below_bottom <- c(rev(cumsum(rev(in_sample[-1] + in_gap[-n]))), 0) + tail
  below_mid <- below_bottom + in_sample / 2
  below_top <- below_bottom + in_sample

  a0 <- below_top[1] + c_bq_g[1] * mass_top[1] # mass_top[1] is 0 when the top sample starts at the surface

  out <- data.frame(
    inventory_bq_cm2 = a0,
    tail_share = tail / a0, # the share of the inventory added below the core
    age_top = log(a0 / below_top) / lambda,
    age_mid = log(a0 / below_mid) / lambda,
    age_bottom = log(a0 / below_bottom) / lambda,
    mar_g_cm2_yr = lambda * below_mid / c_bq_g
  )

  # Ages only for the dated samples (above background)
  out[!dated, c("age_top", "age_mid", "age_bottom", "mar_g_cm2_yr")] <- NA
  out
}

core_ids <- unique(lab$`Core ID`)

best <- list()
for (core in core_ids) {
  d <- filter(lab, `Core ID` == core)
  reached <- core_flags$reached_background[core_flags$`Core ID` == core]
  best[[core]] <- cbind(d, crs_age_model(d$mass_top_g_cm2, d$mass_bottom_g_cm2, d$excess, d$excess_error,
                               !d$at_background, reached))
}
best <- bind_rows(best)

# The total inventory, and the flux it implies (Bq/m²/yr): flux = lambda x inventory
inventories <- best |>
  group_by(`Core ID`, zone) |>
  summarise(
    inventory_bq_m2 = first(inventory_bq_cm2) * 1e4,
    tail_share = first(tail_share),
    .groups = "drop"
  ) |>
  mutate(flux_bq_m2_yr = lambda * inventory_bq_m2)

print(inventories)



# ============================================================

# Step 5 - Uncertainty, by Monte Carlo ------

# ============================================================

# Draw every activity from its counting error, redo the CRS, and repeat n_dating_draws times.
# The spread of the ages is their uncertainty. The background depth stays as found in Step 3
draws <- list()

for (core in core_ids) {
  d <- filter(lab, `Core ID` == core)
  ra_d <- filter(d, !is.na(ra))
  reached <- core_flags$reached_background[core_flags$`Core ID` == core]

  core_draws <- vector("list", n_dating_draws)
  for (j in 1:n_dating_draws) {
    supported_j <- mean(rnorm(nrow(ra_d), ra_d$ra, ra_d$ra_error))
    total_j <- rnorm(nrow(d), d$pb_total, d$pb_error)
    fit_j <- crs_age_model(d$mass_top_g_cm2, d$mass_bottom_g_cm2, total_j - supported_j, d$excess_error,
                 !d$at_background, reached)
    core_draws[[j]] <- data.frame(
      `Core ID` = core,
      draw = j,
      `Sample ID` = d$`Sample ID`,
      mass_top_g_cm2 = d$mass_top_g_cm2,
      mass_bottom_g_cm2 = d$mass_bottom_g_cm2,
      fit_j,
      check.names = FALSE,
      row.names = NULL
    ) |>
      filter(!d$at_background)
  }
  draws[[core]] <- bind_rows(core_draws)
}
draws <- bind_rows(draws)

# In a core that did not reach background, the tail fails in a draw if the excess does not
# decline with depth. Count them
print(paste("Draws with no tail estimate:", n_distinct(draws[is.na(draws$age_bottom), c("Core ID", "draw")])))

ages <- draws |>
  group_by(`Core ID`, `Sample ID`) |>
  summarise(
    across(c(age_top, age_mid, age_bottom, mar_g_cm2_yr),
           list(lower = ~ quantile(.x, 0.025, na.rm = TRUE),
                upper = ~ quantile(.x, 0.975, na.rm = TRUE))),
    .groups = "drop"
  )

ages <- best |>
  filter(!at_background) |>
  left_join(ages, by = c("Core ID", "Sample ID")) |>
  mutate(
    year_mid = coring_year - age_mid,
    year_mid_lower = coring_year - age_mid_upper,
    year_mid_upper = coring_year - age_mid_lower
  )



# ============================================================

# Step 6 - Check against Cs-137 ------

# ============================================================

# Cs-137 comes from bomb tests and peaked in 1963. It is not used in the CRS, so it is an
# independent check: the CRS date range of the Cs-137 peak sample should cover 1963.
# A peak can be missed between samples, or smeared by mixing and mobility, so a miss
# here is a reason to look closer, not proof the CRS is wrong
cs_check <- lab |>
  group_by(`Core ID`) |>
  slice_max(cs, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(`Core ID`, `Sample ID`, cs_peak_bq_kg = cs) |>
  left_join(select(ages, `Core ID`, `Sample ID`, age_top_lower, age_bottom_upper,
                   age_top, age_bottom), by = c("Core ID", "Sample ID")) |>
  mutate(
    crs_year_from = coring_year - age_bottom_upper,
    crs_year_to = coring_year - age_top_lower,
    covers_1963 = crs_year_from <= 1963 & crs_year_to >= 1963,
    note = ifelse(is.na(covers_1963), "Cs-137 peak is below the Pb-210 background, so it has no CRS age", "")
  )

print(cs_check)



# ============================================================

# Step 7 - Look at it and save ------

# ============================================================

pb_plot <- ggplot(lab, aes(y = mass_mid_g_cm2)) +
  geom_vline(aes(xintercept = supported), linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = pb_total - pb_error, xmax = pb_total + pb_error), width = 0, orientation = "y") +
  geom_point(aes(x = pb_total, shape = at_background)) +
  scale_y_reverse() +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("excess", "at background")) +
  facet_wrap(~ `Core ID`, scales = "free") +
  labs(x = "Total Pb-210 (Bq/kg), dashed line = supported (Ra-226)", y = "Mass depth (g/cm²)",
       shape = NULL, title = "Pb-210 down each core") +
  theme_bw() +
  theme(legend.position = "bottom")

age_plot <- ggplot(ages, aes(year_mid, bottom_corrected_cm - (bottom_corrected_cm - top_corrected_cm) / 2, colour = zone)) +
  geom_errorbar(aes(xmin = year_mid_lower, xmax = year_mid_upper), width = 0, orientation = "y") +
  geom_path(aes(group = `Core ID`)) +
  geom_point() +
  geom_vline(xintercept = c(1963, 1980), linetype = "dotted") +
  scale_y_reverse() +
  facet_wrap(~ `Core ID`) +
  labs(x = "Year (CRS, 95% range)", y = "Depth, corrected for compaction (cm)", colour = NULL,
       title = "Age down each core", subtitle = "Dotted lines: 1963 (Cs-137 peak) and 1980 (imagery baseline)") +
  theme_bw()

print(pb_plot)
print(age_plot)

write_csv(lab, file.path(output_folder, "radionuclides_with_mass_depth.csv"))
write_csv(ages, file.path(output_folder, "crs_ages.csv"))
write_csv(inventories, file.path(output_folder, "pb210_inventories.csv"))
write_csv(core_flags, file.path(output_folder, "background_flags.csv"))
write_csv(cs_check, file.path(output_folder, "cs137_check.csv"))
saveRDS(draws, file.path(output_folder, "crs_draws.rds")) # Part 3C uses these
ggsave(file.path(output_folder, "pb210_profiles.png"), pb_plot, width = 11, height = 8, dpi = 200)
ggsave(file.path(output_folder, "age_depth.png"), age_plot, width = 11, height = 8, dpi = 200)
