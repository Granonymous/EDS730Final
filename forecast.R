# 03 — Spatial methane budget and warming scenario
library(randomForest)
library(terra)
library(tidyverse)
library(zoo)
load("CT_Wetland_Forecast/outputs/ct_wetland_model.RDATA")

# Connecticut prediction grid and in-state cell area.
ct_boundary <- vect("data/products/ct_boundary.shp")
ct_grid <- rast("data/MODIS_IGBP_2001-2022_CT.tif")[[2018 - 2001 + 1]]
crs(ct_grid) <- "EPSG:4326"
ct_grid[ct_grid == 0] <- NA
ct_fraction <- rasterize(ct_boundary, ct_grid, cover = TRUE)
ct_grid <- mask(ct_grid, ct_fraction)
ct_fraction <- mask(ct_fraction, ct_grid)
cell_area_m2 <- cellSize(ct_grid, unit = "m") * ct_fraction

# Keep a table of CT grid cells so we can reuse inputs for every scenario.
cells <- which(!is.na(values(ct_grid, mat = FALSE)))
xy <- xyFromCell(ct_grid, cells)
cell_data <- tibble(cell = cells, area_m2 = values(cell_area_m2, mat = FALSE)[cells])

# Prepare temperature layers on the CT grid.
# Use all complete historical weather years, not just 2018.
reference_years <- 2007:2018
era5_tmean_all <- rast("data/products/era5_tmean_monthly.tif")
names(era5_tmean_all) <- format(time(era5_tmean_all), "%Y-%m")
reference_dates <- format(seq(as.Date("2007-01-01"), as.Date("2018-12-01"), by = "month"), "%Y-%m")
ta_f <- era5_tmean_all[[reference_dates]] %>%
  crop(ext(-75, -70.5, 40, 43)) %>%
  resample(ct_grid, method = "bilinear") %>% mask(ct_grid)
# Keep dates explicit after raster operations.
names(ta_f) <- reference_dates

# Extract the same soil and moisture values used for tower training.
soil <- rast("data/GlobalSoil_grids.tif")[[c("PH", "Nitrogen")]]
ct_points <- vect(xy, type = "points", crs = "EPSG:4326")
soil_values <- terra::extract(soil, project(ct_points, crs(soil)), ID = FALSE) %>%
  rename(soil_ph = PH, soil_nitrogen = Nitrogen)
cell_data <- bind_cols(cell_data, soil_values)
moisture <- rast("data/data_stream-moda_stepType-avgua.nc", subds = "swvl1")
moisture_dates <- format(time(moisture), "%Y-%m")
xy_east <- xy
xy_east[, 1] <- xy_east[, 1] %% 360
water <- terra::extract(moisture, xy_east)

# WAD2M wetland fractions; fill missing months with climatology.
wad2m_all <- rast("data/products/wad2m_fw_ct_2000-2020.tif")
wad2m_month <- as.integer(substr(names(wad2m_all), 6, 7))
wad2m_climatology <- tapp(wad2m_all, index = wad2m_month, fun = mean, na.rm = TRUE)
to_ct_grid <- function(r) {
  r %>% resample(ct_grid, method = "bilinear") %>%
    clamp(lower = 0, upper = 1, values = TRUE) %>% mask(ct_grid)
}
# Extend the workshop's annual operation to all reference years.
wad2m <- rast(lapply(reference_years, function(y) {
  cover(wad2m_all[[grepl(paste0("^", y), names(wad2m_all))]], wad2m_climatology) %>% to_ct_grid()
}))
names(wad2m) <- names(ta_f)

# Build one row per CT cell and historical month.
# This is the table equivalent of the workshop's monthly raster predictor stack.
ct_data <- map_dfr(names(ta_f), function(date) {
  m <- as.integer(substr(date, 6, 7))
  j <- match(date, moisture_dates)
  cell_data %>%
    mutate(date = date, weather_year = as.integer(substr(date, 1, 4)), month = m,
           TA_F = values(ta_f[[date]], mat = FALSE)[cells],
           moisture_prev3 = rowMeans(water[, (j - 3):(j - 1), drop = FALSE]),
           IGBP_model = factor("WET", levels = levels(model_data$IGBP_model)),
           month_sin = sin(2 * pi * m / 12), month_cos = cos(2 * pi * m / 12),
           inundated_fraction = values(wad2m[[date]], mat = FALSE)[cells],
           inundated_m2 = area_m2 * inundated_fraction)
})
# Do not interpret missing predictions as zero emissions. Report usable area.
ct_ready <- ct_data %>% drop_na(all_of(final_predictors), inundated_m2)
coverage <- tibble(total_cell_months = nrow(ct_data), usable_cell_months = nrow(ct_ready),
                   unknown_wet_fraction_cell_months = sum(is.na(ct_data$inundated_fraction)),
                   known_wet_area_coverage_pct = 100 * sum(ct_ready$inundated_m2) /
                     sum(ct_data$inundated_m2, na.rm = TRUE))
print(coverage)
write_csv(coverage, "CT_Wetland_Forecast/outputs/coverage.csv")

# Predict flux, multiply by inundated area, and convert C to CH4.
# These are the 2018 workshop-style results, before any added warming.
ct_2018 <- ct_ready %>% filter(weather_year == 2018)
ct_2018$flux_g_c_m2 <- predict(fch4_rf, ct_2018)
ct_2018 <- ct_2018 %>% mutate(emissions_tg_ch4 = flux_g_c_m2 * inundated_m2 * (16 / 12) / 1e12)
monthly_budget <- ct_2018 %>% group_by(month) %>%
  summarise(mean_flux_g_c_m2 = mean(flux_g_c_m2), inundated_area_km2 = sum(inundated_m2) / 1e6,
            emissions_tg_ch4 = sum(emissions_tg_ch4), .groups = "drop")
write_csv(monthly_budget, "CT_Wetland_Forecast/outputs/ct_2018_monthly_budget.csv")
# Compare the inundation-scaled budget with the all-land estimate.
area_sensitivity <- tibble(scenario = c("50% of WAD2M", "WAD2M", "150% of WAD2M", "All land"),
  annual_tg_ch4 = c(sum(ct_2018$emissions_tg_ch4) * 0.5, sum(ct_2018$emissions_tg_ch4),
    sum(ct_2018$flux_g_c_m2 * ct_2018$area_m2 * pmin(1, ct_2018$inundated_fraction * 1.5)) * (16 / 12) / 1e12,
    sum(ct_2018$flux_g_c_m2 * ct_2018$area_m2) * (16 / 12) / 1e12))
write_csv(area_sensitivity, "CT_Wetland_Forecast/outputs/ct_2018_area_sensitivity.csv")

# Put table predictions back into raster cells for the workshop maps.
make_map <- function(cell_ids, estimates) {
  r <- rast(ct_grid)
  values(r) <- rep(NA_real_, ncell(r))
  r[cell_ids] <- estimates
  r
}
july <- ct_2018 %>% filter(month == 7)
flux_july <- make_map(july$cell, july$flux_g_c_m2)
wad2m_july <- wad2m[["2018-07"]]
annual_2018 <- ct_2018 %>% group_by(cell) %>%
  summarise(annual_tg_ch4 = sum(emissions_tg_ch4), n_months = n(), .groups = "drop") %>% filter(n_months == 12)
annual_map <- make_map(annual_2018$cell, annual_2018$annual_tg_ch4)
names(flux_july) <- "july_flux_g_c_m2"
names(wad2m_july) <- "july_wet_fraction"
names(annual_map) <- "annual_tg_ch4"
writeRaster(c(flux_july, wad2m_july, annual_map), "CT_Wetland_Forecast/outputs/ct_2018_maps.tif", overwrite = TRUE)
plot(flux_july, main = "July 2018 wetland methane flux (g C/m²/month)")
lines(ct_boundary)
# Extract the Yale-Myers grid cell.
yale_myers_cell <- cellFromXY(ct_grid, matrix(c(-72.123859, 41.952909), ncol = 2))
write_csv(filter(ct_2018, cell == yale_myers_cell), "CT_Wetland_Forecast/outputs/yale_myers_2018.csv")

# Locate the nearest held-out wetland towers with ERA5-based predictions.
# This is a regional comparison, not direct validation with Connecticut observations.
nearby <- read_csv("CT_Wetland_Forecast/outputs/held_out_tower_predictions.csv", show_col_types = FALSE) %>%
  filter(IGBP_model == "WET") %>% drop_na(tower_prediction) %>%
  group_by(SITE_ID, LOCATION_LONG, LOCATION_LAT) %>%
  summarise(n_months = n(), rmse = sqrt(mean((observed - tower_prediction)^2)), .groups = "drop")
nearby_points <- vect(nearby, geom = c("LOCATION_LONG", "LOCATION_LAT"), crs = "EPSG:4326")
nearby$distance_to_ct_km <- as.numeric(terra::distance(nearby_points, ct_boundary, unit = "km"))
write_csv(slice_min(nearby, distance_to_ct_km, n = 5), "CT_Wetland_Forecast/outputs/nearest_wetland_towers.csv")

# Calculate the warming still needed to reach +2.7 C by 2050.
noaa <- read_csv("CT_Wetland_Forecast/NOAA_CT_Monthly_Temperature.csv", show_col_types = FALSE) %>%
  mutate(tavg_c = (tavg_f - 32) * 5 / 9)
historical_mean <- noaa %>% filter(year %in% 1970:1999) %>% summarise(t = mean(tavg_c)) %>% pull(t)
recent_mean <- noaa %>% filter(year %in% reference_years) %>% summarise(t = mean(tavg_c)) %>% pull(t)
recent_anomaly <- recent_mean - historical_mean
remaining_warming <- 2.7 - recent_anomaly
reference_midpoint <- mean(reference_years)

# Compare mapped conditions with the training domain.
# Compare specifically to WET tower conditions at both endpoints.
wet_training <- model_data %>% filter(IGBP_model == "WET")
continuous <- c("TA_F", "soil_ph", "soil_nitrogen", "moisture_prev3")
domain_check <- map_dfr(continuous, function(p) {
  lower <- min(wet_training[[p]])
  upper <- max(wet_training[[p]])
  future <- ct_ready[[p]]
  if (p == "TA_F") future <- future + remaining_warming
  tibble(predictor = p, train_min = lower, train_max = upper,
         map_min = min(ct_ready[[p]]), map_max = max(ct_ready[[p]]),
         future_min = min(future), future_max = max(future),
         wet_area_outside_recent_pct = 100 * weighted.mean(ct_ready[[p]] < lower | ct_ready[[p]] > upper, ct_ready$inundated_m2),
         wet_area_outside_2050_pct = 100 * weighted.mean(future < lower | future > upper, ct_ready$inundated_m2))
})
write_csv(domain_check, "CT_Wetland_Forecast/outputs/training_domain.csv")

# Repeat the class's one-variable sensitivity method for all months.
# Each scenario uses the same 12 weather years and changes air temperature only.
forecast_year <- function(year) {
  added_c <- remaining_warming * (year - reference_midpoint) / (2050 - reference_midpoint)
  warmed <- ct_ready %>% mutate(TA_F = TA_F + added_c)
  warmed$flux <- predict(fch4_rf, warmed)
  warmed %>% mutate(emissions_tg_ch4 = flux * inundated_m2 * (16 / 12) / 1e12) %>%
    group_by(weather_year) %>% summarise(annual_tg_ch4 = sum(emissions_tg_ch4), .groups = "drop") %>%
    mutate(scenario_year = year, added_c = added_c, anomaly_c = recent_anomaly + added_c)
}
annual_results <- map_dfr(c(reference_midpoint, 2013:2050), forecast_year)
projection <- annual_results %>% group_by(scenario_year, added_c, anomaly_c) %>%
  summarise(mean_tg_ch4 = mean(annual_tg_ch4), low_tg_ch4 = min(annual_tg_ch4),
            high_tg_ch4 = max(annual_tg_ch4), .groups = "drop") %>% arrange(scenario_year) %>%
  mutate(change_pct = 100 * (mean_tg_ch4 / first(mean_tg_ch4) - 1))
write_csv(annual_results, "CT_Wetland_Forecast/outputs/ct_annual_by_weather_year.csv")
write_csv(projection, "CT_Wetland_Forecast/outputs/ct_projection.csv")
chart <- ggplot(projection, aes(scenario_year, mean_tg_ch4)) +
  geom_ribbon(aes(ymin = low_tg_ch4, ymax = high_tg_ch4), alpha = 0.2) + geom_line() +
  labs(title = "Connecticut wetland methane under gradual warming", x = "Scenario year",
       y = "Annual emissions (Tg CH4)", subtitle = "Mean and range across 12 historical weather years; only temperature changes") +
  theme_minimal()
ggsave("CT_Wetland_Forecast/outputs/ct_projection.png", chart, width = 8, height = 5)
print(projection %>% filter(scenario_year %in% c(reference_midpoint, 2050)))

