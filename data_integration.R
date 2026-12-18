# 01 — Data integration
library(terra) 
library(tidyverse)
library(zoo)

dir.create("CT_Wetland_Forecast/outputs", showWarnings = FALSE)

# Site metadata and monthly flux observations
fluxnet_sites <- read.csv("data/FluxNet_Sites_2024.csv")
fluxnet_ch4 <- fluxnet_sites %>%
  filter(FLUXNET.CH4 != "", !is.na(LOCATION_LONG), !is.na(LOCATION_LAT)) %>%
  select(SITE_ID, IGBP, LOCATION_LONG, LOCATION_LAT)
points <- vect(fluxnet_ch4, geom = c("LOCATION_LONG", "LOCATION_LAT"), crs = "EPSG:4326")
load("data/FLUXNET_FLUXES.RDATA")
fluxnet_flux <- FLUXNET.flux %>%
  ungroup() %>%
  mutate(SITE_ID = SITE) %>%
  select(SITE_ID, YearMon, FCH4_F_gC, TA_F)

# Extract static soil predictors; keep pH and nitrogen only.
soil <- rast("data/GlobalSoil_grids.tif")[[c("PH", "Nitrogen")]]
soil_values <- terra::extract(soil, project(points, crs(soil)), ID = FALSE) %>%
  rename(soil_ph = PH, soil_nitrogen = Nitrogen)
site_static <- bind_cols(fluxnet_ch4, soil_values)

# Repeat the same extraction for ERA5 top-layer soil moisture and calculate antecedent mean
moisture <- rast("data/data_stream-moda_stepType-avgua.nc", subds = "swvl1")
names(moisture) <- format(time(moisture), "%Y-%m")
points_east <- fluxnet_ch4 %>% mutate(LOCATION_LONG = LOCATION_LONG %% 360)
points_east <- vect(points_east, geom = c("LOCATION_LONG", "LOCATION_LAT"), crs = "EPSG:4326")
moisture_long <- terra::extract(moisture, points_east, ID = FALSE) %>%
  mutate(SITE_ID = fluxnet_ch4$SITE_ID) %>%
  pivot_longer(-SITE_ID, names_to = "YearMon", values_to = "water") %>%
  mutate(YearMon = as.yearmon(YearMon, "%Y-%m")) %>%
  arrange(SITE_ID, YearMon) %>%
  group_by(SITE_ID) %>%
  mutate(moisture_prev3 = (lag(water, 1) + lag(water, 2) + lag(water, 3)) / 3) %>%
  ungroup() %>%
  select(SITE_ID, YearMon, moisture_prev3)

# Join static data by site, monthly data by site and month.
# Add two cyclic month predictors
methane_model_data <- fluxnet_flux %>%
  left_join(site_static, by = "SITE_ID") %>%
  left_join(moisture_long, by = c("SITE_ID", "YearMon")) %>%
  mutate(month = as.integer(format(YearMon, "%m")),
         month_sin = sin(2 * pi * month / 12),
         month_cos = cos(2 * pi * month / 12)) %>%
  filter(!is.na(FCH4_F_gC))

# Inspect the table and join keys, then save the result.
glimpse(methane_model_data)
print(methane_model_data %>% count(SITE_ID, YearMon) %>% filter(n > 1))
save(methane_model_data, file = "CT_Wetland_Forecast/outputs/methane_model_data.RDATA")
