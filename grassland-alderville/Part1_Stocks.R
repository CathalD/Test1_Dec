# Part 1 - Carbon stocks at each site, 0-30 cm and 0-100 cm

# Each site is either a core (one point, 5 cm layers)
# or a composite (4 corners of a 20 x 20 m plot bulked, 4 layers: 0-15, 15-30, 30-60, 60-100 cm)
# Both reach 100 cm and both have a layer boundary at 30 cm,
# so the stocks are plain sums of layers. No depth extrapolation is needed

# The data are TEST data for now: the soil values are simulated (data_status column)

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

output_folder <- "outputs/part1_stocks"

# These settings can also be set in run_analysis.R
if (!exists("use_run_settings")) {
  field_samples_file <- "data/field/alderville_TEST_simulated_samples.csv"
  site_locations_file <- "data/field/alderville_TEST_site_locations.csv"
  depth_bottoms <- c(30, 100)        # stocks are summed from 0 cm to each of these
}
strata_levels <- c("0_5", "5_10", "10_15", "15_20", "Remnant")

dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)



# Step 1 - Read the sites and their layers ------

sites <- read.csv(site_locations_file)
samples <- read.csv(field_samples_file)

# Is this TEST data or real lab data? Every row says so in data_status
# One dataset should have one label. A mix means test and real rows have been joined
data_label <- unique(c(sites$data_status, samples$data_status))
if (length(data_label) != 1 || is.na(data_label)) {
  stop("Expected one data_status for all sites and samples, found: ", paste(data_label, collapse = " / "))
}
print(paste("Data:", data_label))

print(table(sites$area, sites$sample_type))

# Step 2 - Stock in each layer ------

# SOC / 1000 (g C per g soil) x bulk density (g soil per cm3) x thickness (cm) = g C per cm2
# and 1 g C per cm2 = 10 kg C per m2. Put together: SOC x BD x thickness / 100 = kg C per m2
samples <- samples |>
  mutate(
    thickness_cm = depth_bottom_cm - depth_top_cm,
    layer_stock = soc_g_kg * bulk_density_g_cm3 * thickness_cm / 100
  )

# Step 3 - Add up the layers from 0 cm to each reporting depth ------

# A layer that crosses the bottom only counts the part above it
# (with these data no layer crosses 30 or 100 cm, but real data might)
site_stocks <- sites
for (bottom in depth_bottoms) {
  stock_i <- samples |>
    group_by(core_id) |>
    summarise(
      reaches = max(depth_bottom_cm) >= bottom,
      gaps = sum(depth_top_cm[-1] != depth_bottom_cm[-n()]),
      stock = sum(layer_stock * pmax(0, pmin(depth_bottom_cm, bottom) - depth_top_cm) / thickness_cm)
    )
  # A site that stops short of the depth, or has a gap, gets no stock for that depth
  stock_i$stock[!stock_i$reaches | stock_i$gaps > 0] <- NA
  site_stocks[[paste0("stock_0_", bottom)]] <- stock_i$stock[match(site_stocks$core_id, stock_i$core_id)]
}

print(summary(site_stocks[, paste0("stock_0_", depth_bottoms)]))

# Step 4 - Summary for each area and restoration age ------

stock_long <- site_stocks |>
  pivot_longer(starts_with("stock_0_"), names_to = "depth", values_to = "stock") |>
  mutate(
    depth = paste0(sub("stock_", "", depth), " cm") |> sub(pattern = "_", replacement = "-"),
    stratum = factor(stratum, levels = strata_levels)
  )

# All sites together, then cores and composites apart
bin_summary <- bind_rows(
  stock_long |> mutate(sample_type = "all"),
  stock_long
) |>
  group_by(depth, area, stratum, sample_type) |>
  summarise(
    n = sum(!is.na(stock)),
    mean_stock = mean(stock, na.rm = TRUE),
    sd_stock = sd(stock, na.rm = TRUE),
    se_stock = sd_stock / sqrt(n),
    .groups = "drop"
  ) |>
  arrange(depth, area, stratum, sample_type)

print(as.data.frame(filter(bin_summary, sample_type == "all")), digits = 3)

# Step 5 - Paired sites: a core at the centre of a composite plot ------

# The "P" composites share their centre with a core. The difference between the two
# tells us how much carbon changes within 20 m, and whether bulking shifts the value
pairs <- site_stocks |>
  filter(sample_type == "composite", grepl("COMP_P", core_id)) |>
  select(composite_id = core_id, area, stratum, longitude, latitude,
         composite_0_30 = stock_0_30, composite_0_100 = stock_0_100) |>
  inner_join(
    site_stocks |>
      filter(sample_type == "core") |>
      select(core_id, longitude, latitude, core_0_30 = stock_0_30, core_0_100 = stock_0_100),
    by = c("longitude", "latitude")
  )
print(pairs)
print(paste("Mean core minus composite, 0-100 cm:",
            round(mean(pairs$core_0_100 - pairs$composite_0_100), 2), "kg C/m2 over", nrow(pairs), "pairs"))

# Step 6 - Plot ------

stock_plot <- ggplot(stock_long, aes(stratum, stock)) +
  geom_boxplot(outlier.shape = NA, colour = "grey50") +
  geom_point(aes(colour = sample_type, shape = area),
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5), size = 2) +
  facet_wrap(~ depth, scales = "free_y") +
  scale_colour_manual(values = c(core = "#1b7837", composite = "#762a83")) +
  labs(x = "Years since restoration", y = "Soil carbon stock (kg C/m²)",
       colour = "Sample type", shape = "Area",
       title = paste0("Soil carbon by restoration age (", data_label, ")")) +
  theme_minimal()

print(stock_plot)

write_csv(site_stocks, file.path(output_folder, "site_stocks.csv"))
write_csv(bin_summary, file.path(output_folder, "bin_summary.csv"))
write_csv(pairs, file.path(output_folder, "paired_sites.csv"))
ggsave(file.path(output_folder, "stocks_by_age.png"), stock_plot, width = 10, height = 5, dpi = 200, bg = "white")
