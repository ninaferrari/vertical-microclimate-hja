
# Code Instruction --------------------------------------------------------
# Title:        Analysis for "Canopy structure influences vertical microclimate of old-growth 
#               and second-growth trees in a temperate montane forest"
# Description:  Analysis of microclimate patterns from understory
#               to canopy across old-growth and second-growth Douglas fir
#               stands at H.J. Andrews Experimental Forest.
#
# Authors:    Ferrari N. C., (corresponding), Fleishman E., Schulze, M., Bell D. M., Betts M. G.
# Contact:      nina.ferrari@oregonstate.edu
# ORCID:        https://orcid.org/0000-0003-4205-9708
#
# Manuscript:   CITATION AND DOI LINK
# Data:         H.J. Andrews Data Portal: https://andrewsforest.oregonstate.edu/data/datacatalog/MV010
#               EDI Data Repository: https://doi.org/10.6073/pasta/a25e4235f0df941f8cfafa1af7d6b804
#
#
# R version:    R version 4.5.1 (2025-06-13 ucrt)
#
# Usage:
#   1. Set up your project folder. All data files must be placed in the
#      SAME folder as this script (no subfolders) — paths in this script
#      are relative (e.g. "./mv010_1.csv").
#
#   2. Download the following files and save them into that folder:
#
#      From EDI (or H.J. Andrews Data Portal):
#        - mv010_1.csv   [DOI/link]  (vertical microclimate data)
#        - mv010_2.csv   [DOI/link]  (LiDAR data)
#
#      From the H.J. Andrews meteorological data portal:
#        CENMET (central reference station):
#          https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/CENMET/data/index.html
#          - cenmet_234_a_5min_2022.csv
#          - cenmet_234_a_5min_2023.csv
#          - cenmet_234_a_5min_2024.csv
#
#        VANMET (secondary reference station, used for QA/QC of CENMET):
#          https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/VANMET/data/index.html
#          - vanmet_231_a_5min_2022.csv
#          - vanmet_241_a_5min_2023.csv
#          - vanmet_241_a_5min_2024.csv
#
#   3. Set your working directory to that folder:
#      Run setwd("path/to/your/folder") at the top of your session.
#
#   4. Run sections in order; see section headers for structure:
#        Packages -> Data Import -> Data Prep -> Models -> Figures -> Tables
#
#
# Last updated: 2026-12-14

# Packages ------------------------------------------------
#load packages
library(broom.mixed)
library(cowplot)
library(dplyr)
library(hms)
library(emmeans)
library(ggcorrplot)
library(ggplot2)
library(grid)
library(gt)
library(lubridate)
library(lme4)
library(nlme)
library(patchwork)
library(purrr)
library(readr)
library(scales)
library(suncalc)
library(tidyverse)
library(zoo) 
library(rlang)

# Data Import -------------------------------------------------------------

#setwd
setwd("C:\\Users\\ninaf\\OneDrive\\Desktop\\OSU\\Research\\Projects\\vertical_microclimate\\metadata")

#read in data
mv010_1= read_csv("./MV01001_v1/MV010/MV01001_v1.txt")
mv010_2 = read_csv("./MV01002_v1/MV010/MV01002_v1.csv")
mv010_3 = read_csv("./MV01003_v1/MV010/MV01003_v2.csv")

#format data
vert_tree_microclimate <- mv010_1 %>%
  select(-DBCODE, -ENTITY, -TREE, -PROBE_CODE) %>% 
  rename(TREE = TREE_NAME,
         TEMP = AIRTEMP_INST,
         RH = RH_INST) %>% 
  mutate(across(c(TREE, STRATA), as.factor)) %>%
  mutate(across(c(HEIGHT, TEMP, RH), as.numeric)) %>% 
  rename_with(tolower) %>% 
  mutate(
    year   = year(date_time),
    month  = month(date_time),
    day    = day(date_time),
    hour   = hour(date_time),
    min    = minute(date_time),
    sec    = second(date_time),
    date = ymd(format(date_time, "%Y-%m-%d")),
    time = hms::as_hms(format(date_time, "%H:%M:00")),
    season = case_when(
      month %in% c(12, 1, 2) ~ "winter",
      month %in% c(3, 4, 5)  ~ "spring",
      month %in% c(6, 7, 8)  ~ "summer",
      month %in% c(9, 10, 11) ~ "fall"
    ),
    pair_id = case_when(
      tree %in% c("Reality Check", "Snake") ~ 1,  
      tree %in% c("PC2", "Narnia") ~ 2,  
      tree %in% c("Big Mack", "Little Mack") ~ 3, 
      tree %in% c("McRae", "Mystery") ~ 4, 
      tree %in% c("PC12", "PC11") ~ 5,
      tree %in% c("Traverse", "Red") ~ 6, 
      tree %in% c("PC17", "PC18") ~ 7, 
    )
  ) %>% 
  rename(temp_c = temp,
         height_m = height,
         rh_percent = rh)


lidar_data = mv010_2 %>% 
  select(-DBCODE, -ENTITY, -TREE, -PROBE_CODE) %>% 
  rename(TREE = TREE_NAME,
         LIDAR_RETURNS_ABOVE_5X5M = RETURNS_5M, 
         TOTAL_LIDAR_RETURNS_5M = TOTAL_5M,
         CUMULATIVE_LIDAR_RETURNS_ABOVE_30M = CUMULATIVE_30M, 
         TOTAL_LIDAR_RETURNS_30M = TOTAL_30M) %>% 
  mutate(across(c(TREE, STRATA), as.factor)) %>%
  mutate(across(c(HEIGHT,LIDAR_RETURNS_ABOVE_5X5M, TOTAL_LIDAR_RETURNS_5M, 
                  CUMULATIVE_LIDAR_RETURNS_ABOVE_30M, TOTAL_LIDAR_RETURNS_30M), as.numeric)) %>% 
  rename_with(tolower) %>% 
  rename(height_m = height)

tree_site_data = mv010_3 %>% 
  select(-DBCODE, -ENTITY, -TREE, -TREE_DESCRIPTION,
         -LONGITUDE, -LATITUDE, -SLOPE, -ASPECT) %>%
  rename(TREE = TREE_NAME,
         TREE_HEIGHT_M = TREE_HEIGHT,
         ELEVATION_M = ELEVATION) %>% 
  mutate(FOREST_TYPE = case_when(
    FOREST_TYPE == "OG" ~ "Old Growth",
    FOREST_TYPE == "SG" ~ "Second Growth"
  )) %>% 
  rename_with(tolower)
  
  
#add sunrise and sunset times
sunrise_sunset <- getSunlightTimes(
  date = unique(vert_tree_microclimate$date),
  lat  = 44.23431590652112,
  lon  = -122.17579015894258,
  keep = c("sunrise", "sunset"),
  tz   = "America/Los_Angeles"
) %>%
  dplyr::select(date, sunrise, sunset) %>%
  mutate(
    sunrise = force_tz(sunrise, tzone = "UTC"),
    sunset  = force_tz(sunset, tzone = "UTC")
  )

#combine into one dataframe
vert_tree_microclimate <- vert_tree_microclimate %>%
  # join tree site data
  left_join(tree_site_data, by = "tree") %>%
  # join lidar data
  left_join(lidar_data, by = c("tree", "height_m", "strata")) %>%
  # join sunrise/sunset data
  left_join(sunrise_sunset, by = "date") %>% 
  mutate(
    #standardize tree data type and naming conventions (no spaces anywhere)
    tree = as.factor(str_remove_all(tree, " ")),
    # relative height %
    relative_height_perc = height_m / tree_height_m * 100,
    # VPD (kPa) 
    es  = 0.6108 * exp((17.27 * temp_c) / (temp_c + 237.3)),
    vpd = es * (1 - rh_percent / 100),
    # strata as integer (for AR[1] structure)
    height_int = as.integer(strata),
  ) %>%
  dplyr::select(-es) %>%
  mutate(
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    pair_id = as.factor(pair_id),
    year = as.factor(year),
    hour = as.numeric(hour),
    min = as.numeric(min),
    height_int = as.numeric(height_int)
  )

#Prep Data Frames ----------------------------------------------------------

## Min and Max Temp ---------------------------------------------

### Summer ------------------------------------------------------------------

summer_daily_temp = vert_tree_microclimate %>% 
  filter(season== "summer") %>% 
  group_by(tree, strata, date) %>% 
  #daily max and min
  mutate(daily_max_t = max(temp_c),
         daily_min_t = min(temp_c),
         perc_95_t = quantile(temp_c, 0.95),
         perc_05_t = quantile(temp_c, 0.05),) %>% 
  group_by(tree, strata) %>% 
  #mean daily max and min
  mutate(mean_daily_max_t = mean(daily_max_t),
         mean_daily_min_t = mean(daily_min_t),
         mean_daily_max_95 = mean(perc_95_t),
         mean_daily_min_05 = mean(perc_05_t))%>% 
  distinct(tree, strata, mean_daily_max_t, .keep_all = TRUE) %>%
  filter(!is.na(relative_height_perc)) %>% 
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int,  mean_daily_max_95, mean_daily_min_05)

### Winter ------------------------------------------------------------------

winter_daily_temp = vert_tree_microclimate %>% 
  filter(season == "winter") %>% 
  group_by(tree, strata, date) %>% 
  #daily max and min
  mutate(daily_max_t = max(temp_c),
         daily_min_t = min(temp_c),
         perc_95_t = quantile(temp_c, 0.95),
         perc_05_t = quantile(temp_c, 0.05),) %>% 
  group_by(tree, strata) %>% 
  #mean daily max and min
  mutate(mean_daily_max_t = mean(daily_max_t),
         mean_daily_min_t = mean(daily_min_t),
         mean_daily_max_95 = mean(perc_95_t),
         mean_daily_min_05 = mean(perc_05_t))%>% 
  distinct(tree, strata, mean_daily_max_t, .keep_all = TRUE) %>%
  filter(!is.na(relative_height_perc)) %>% 
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int, mean_daily_max_95, mean_daily_min_05)



##Warming and Cooling Rates ------------------------------------

### Summer ------------------------------------------------------------------
summer_warming_cooling_mean_daily <- vert_tree_microclimate %>%
  filter(season == "summer") %>%
  mutate(
    julian_day = yday(date_time),
    sunrise = as.POSIXct(sunrise, tz = "UTC"),
    sunset  = as.POSIXct(sunset, tz = "UTC"),
    part_of_day = case_when(
      between(date_time, sunrise - hours(3), sunrise + hours(3)) ~ "AM",
      between(hour(date_time), 11, 17) ~ "MD",
      between(date_time, sunset - hours(3), sunset + hours(3)) ~ "PM",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(part_of_day)) %>%
  # Step 1: daily min/max per tree × strata × day × part_of_day
  group_by(tree, pair_id, forest_type, strata, julian_day, part_of_day) %>%
  reframe(
    min_t = min(temp_c, na.rm = TRUE),
    max_t = max(temp_c, na.rm = TRUE),
    min_time = date_time[which.min(temp_c)],
    max_time = date_time[which.max(temp_c)],
    height_m = first(height_m),
    relative_height_perc = first(relative_height_perc),
    height_int = first(height_int)
  ) %>%
  # Step 2: pivot to wide
  pivot_wider(
    names_from = part_of_day,
    values_from = c(min_t, max_t, min_time, max_time),
    names_glue = "{.value}_{part_of_day}"
  ) %>%
  # Step 3: calculate daily warming and cooling rates
  mutate(
    warming_rate = (max_t_MD - min_t_AM) / 6,
    cooling_rate = abs((min_t_PM - max_t_MD) / as.numeric(difftime(min_time_PM, max_time_MD, units = "hours")))
  ) %>%
  # Step 4: summarize mean daily rates per tree × strata
  group_by(tree, pair_id, forest_type, strata) %>%
  reframe(
    mean_daily_warming_rate = mean(warming_rate, na.rm = TRUE),
    mean_daily_cooling_rate = mean(cooling_rate, na.rm = TRUE),
    height_m = first(height_m),
    relative_height_perc = first(relative_height_perc),
    height_int = first(height_int)
  ) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int,
         mean_daily_warming_rate, mean_daily_cooling_rate) %>% 
  mutate(
    height_m = case_when(
      tree == "BigMack" & strata == "21.5" ~ 17.5,
      TRUE ~ height_m),
    height_m = case_when(
      tree == "BigMack" & strata == "31.5" ~ 25.5,
      TRUE ~ height_m),
    height_m = case_when(
      tree == "PC2" & strata == "61.5" ~ 57.5,
      TRUE ~ height_m)) %>% 
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)) 


### Winter ------------------------------------------------------------------
winter_warming_cooling_mean_daily <- vert_tree_microclimate %>%
  filter(season == "winter") %>%
  mutate(
    julian_day = yday(date_time),
    sunrise = as.POSIXct(sunrise, tz = "UTC"),
    sunset  = as.POSIXct(sunset, tz = "UTC"),
    part_of_day = case_when(
      between(date_time, sunrise - hours(3), sunrise + hours(3)) ~ "AM",
      between(hour(date_time), 10, 16) ~ "MD",
      between(date_time, sunset - hours(3), sunset + hours(3)) ~ "PM",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(part_of_day)) %>%
  # Step 1: daily min/max per tree × strata × day × part_of_day
  group_by(tree, pair_id, strata, julian_day, part_of_day) %>%
  reframe(
    min_t = min(temp_c, na.rm = TRUE),
    max_t = max(temp_c, na.rm = TRUE),
    min_time = date_time[which.min(temp_c)],
    max_time = date_time[which.max(temp_c)],
    height_m = first(height_m),
    relative_height_perc = first(relative_height_perc),
    height_int = first(height_int)
  ) %>%
  # Step 2: pivot to wide
  pivot_wider(
    names_from = part_of_day,
    values_from = c(min_t, max_t, min_time, max_time),
    names_glue = "{.value}_{part_of_day}"
  ) %>%
  # Step 3: calculate daily warming and cooling rates
  mutate(
    warming_rate = (max_t_MD - min_t_AM) / 6,
    cooling_rate = abs((min_t_PM - max_t_MD) / as.numeric(difftime(min_time_PM, max_time_MD, units = "hours")))
  ) %>%
  # Step 4: summarize mean daily rates per tree × strata
  group_by(tree, pair_id, strata) %>%
  reframe(
    mean_daily_warming_rate = mean(warming_rate, na.rm = TRUE),
    mean_daily_cooling_rate = mean(cooling_rate, na.rm = TRUE),
    height_m = first(height_m),
    relative_height_perc = first(relative_height_perc),
    height_int = first(height_int)
  ) %>%
  # Step 5: add forest_type from original data
  left_join(
    vert_tree_microclimate %>%
      dplyr::select(tree, forest_type) %>% 
      distinct(),
    by = "tree"
  ) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int,
         mean_daily_warming_rate, mean_daily_cooling_rate) %>%
  mutate(
    height_m = case_when(
      tree == "BigMack" & strata == "21.5" ~ 17.5,
      TRUE ~ height_m),
    height_m = case_when(
      tree == "BigMack" & strata == "31.5" ~ 25.5,
      TRUE ~ height_m),
    height_m = case_when(
      tree == "PC2" & strata == "61.5" ~ 57.5,
      TRUE ~ height_m)) %>% 
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)) 

## Cumulative Hours ---------------------------------------------------------------------

### Summer ------------------------------------------------------------------


# calculate the 90th and 10th percentile temperatures for the summer season
summer_percentiles <- vert_tree_microclimate %>%
  filter(season == "summer") %>%
  summarize(
    perc_90_t = quantile(temp_c, 0.90, na.rm = TRUE),
    perc_10_t = quantile(temp_c, 0.10, na.rm = TRUE)
  )

perc_90_t_summer <- summer_percentiles$perc_90_t
perc_10_t_summer <- summer_percentiles$perc_10_t

#count unique hours per day where temp_c > perc_90_t (hot) and temp_c < perc_10_t (cold)
summer_cumulative_hours <- vert_tree_microclimate %>%
  filter(season == "summer") %>%
  mutate(
    julian_day = yday(date_time),
    above_90 = temp_c > perc_90_t_summer,  # TRUE if temp is above 90th percentile
    below_10 = temp_c < perc_10_t_summer   # TRUE if temp is below 10th percentile
  ) %>%
  group_by(tree, strata, date, hour) %>%  # Group by hour to ensure unique counting
  summarize(
    above_90 = max(above_90),  # If temp was above 90th percentile at least once that hour, keep it
    below_10 = max(below_10),  # If temp was below 10th percentile at least once that hour, keep it
    .groups = "drop"
  ) %>%
  group_by(tree, strata, date) %>%
  summarize(
    hours_above_90 = sum(above_90, na.rm = TRUE),  # Count unique hours above 90th percentile
    hours_below_10 = sum(below_10, na.rm = TRUE),  # Count unique hours below 10th percentile
    .groups = "drop"
  )

# calculate mean daily values for each tree and strata
summer_cumulative_hours_mean_daily <- summer_cumulative_hours %>%
  group_by(tree, strata) %>%
  summarize(
    mean_daily_hours_above_90 = mean(hours_above_90, na.rm = TRUE),
    mean_daily_hours_below_10 = mean(hours_below_10, na.rm = TRUE),
    .groups = "drop"
  ) %>%   
  left_join(vert_tree_microclimate, by = c("tree", "strata")) %>% 
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int, mean_daily_hours_above_90, mean_daily_hours_below_10) %>% 
  distinct()

#update height_int to it is sequential and will work in AR(1) correlation structure 
summer_cumulative_hours_mean_daily <- summer_cumulative_hours_mean_daily %>%
  arrange(pair_id, tree, height_m) %>%
  group_by(pair_id, tree) %>%
  mutate(height_int = row_number()) %>%
  ungroup() %>% 
  filter(!is.na(relative_height_perc))

### Winter ------------------------------------------------------------------

# calculate the 90th and 10th percentile temperatures for the winter season
winter_percentiles <- vert_tree_microclimate %>%
  filter(season == "winter") %>%
  summarize(
    perc_90_t = quantile(temp_c, 0.90, na.rm = TRUE),
    perc_10_t = quantile(temp_c, 0.10, na.rm = TRUE)
  )

perc_90_t_winter <- winter_percentiles$perc_90_t
perc_10_t_winter <- winter_percentiles$perc_10_t

#count unique hours per day where temp_c > perc_90_t (hot) and temp_c < perc_10_t (cold)
winter_cumulative_hours <- vert_tree_microclimate %>%
  filter(season == "winter") %>%
  mutate(
    julian_day = yday(date_time),
    above_90 = temp_c > perc_90_t_winter,  # TRUE if temp is above 90th percentile
    below_10 = temp_c < perc_10_t_winter   # TRUE if temp is below 10th percentile
  ) %>%
  group_by(tree, strata, date, hour) %>%  # Group by hour to ensure unique counting
  summarize(
    above_90 = max(above_90),  # If temp was above 90th percentile at least once that hour, keep it
    below_10 = max(below_10),  # If temp was below 10th percentile at least once that hour, keep it
    .groups = "drop"
  ) %>%
  group_by(tree, strata, date) %>%
  summarize(
    hours_above_90 = sum(above_90, na.rm = TRUE),  # Count unique hours above 90th percentile
    hours_below_10 = sum(below_10, na.rm = TRUE),  # Count unique hours below 10th percentile
    .groups = "drop"
  )

# calculate mean daily values for each tree and strata
winter_cumulative_hours_mean_daily <- winter_cumulative_hours %>%
  group_by(tree, strata) %>%
  summarize(
    mean_daily_hours_above_90 = mean(hours_above_90, na.rm = TRUE),
    mean_daily_hours_below_10 = mean(hours_below_10, na.rm = TRUE),
    .groups = "drop"
  ) %>% 
  left_join(vert_tree_microclimate, by = c("tree", "strata")) %>% 
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int, mean_daily_hours_above_90, mean_daily_hours_below_10) %>% 
  distinct()

#update height_int to it is sequential and will work in AR(1) correlation structure 
winter_cumulative_hours_mean_daily <- winter_cumulative_hours_mean_daily %>%
  arrange(pair_id, tree, height_m) %>%
  group_by(pair_id, tree) %>%
  mutate(height_int = row_number()) %>%
  ungroup() %>% 
  filter(!is.na(relative_height_perc))



## Vapor Pressure Deficit --------------------------------------------------

### Summer ------------------------------------------------------------------

# Compute summer mean daily 95th and 5th percentile VPD
summer_vpd_mean_daily = vert_tree_microclimate %>%
  filter(season == "summer") %>%
  group_by(tree, strata, date) %>%
  mutate(
    daily_max_vpd = max(vpd, na.rm = TRUE),
    daily_min_vpd = min(vpd, na.rm = TRUE),
    perc_95_vpd = quantile(vpd, 0.95, na.rm = TRUE),
    perc_05_vpd = quantile(vpd, 0.05, na.rm = TRUE)
  ) %>%
  group_by(tree, strata) %>%
  mutate(
    mean_daily_max_vpd = mean(daily_max_vpd, na.rm = TRUE),
    mean_daily_min_vpd = mean(daily_min_vpd, na.rm = TRUE),
    mean_daily_max_95_vpd = mean(perc_95_vpd, na.rm = TRUE),
    mean_daily_min_05_vpd = mean(perc_05_vpd, na.rm = TRUE)
  ) %>%
  distinct(tree, strata, mean_daily_max_vpd, .keep_all = TRUE) %>%
  filter(!is.na(relative_height_perc)) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int, mean_daily_max_95_vpd, mean_daily_min_05_vpd)


### Winter ------------------------------------------------------------------


# Compute winter mean daily 95th and 5th percentile VPD
winter_vpd_mean_daily = vert_tree_microclimate %>%
  filter(season == "winter") %>%
  group_by(tree, strata, date) %>%
  mutate(
    daily_max_vpd = max(vpd, na.rm = TRUE),
    daily_min_vpd = min(vpd, na.rm = TRUE),
    perc_95_vpd = quantile(vpd, 0.95, na.rm = TRUE),
    perc_05_vpd = quantile(vpd, 0.05, na.rm = TRUE)
  ) %>%
  group_by(tree, strata) %>%
  mutate(
    mean_daily_max_vpd = mean(daily_max_vpd, na.rm = TRUE),
    mean_daily_min_vpd = mean(daily_min_vpd, na.rm = TRUE),
    mean_daily_max_95_vpd = mean(perc_95_vpd, na.rm = TRUE),
    mean_daily_min_05_vpd = mean(perc_05_vpd, na.rm = TRUE)
  ) %>%
  distinct(tree, strata, mean_daily_max_vpd, .keep_all = TRUE) %>%
  filter(!is.na(relative_height_perc)) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc, height_int, mean_daily_max_95_vpd, mean_daily_min_05_vpd)



# Plot Formatting Standardization -----------------------------------------
#define colors
deep_purple   <- "#440154"
purple_blue   <- "#443983"
blue          <- "#31688e"
teal          <- "#21918c"
green         <- "#35b779"
yellow_green  <- "#73d055"
yellow        <- "#aadc32"


alt_yellow = "#f9e157"

# Define colors as objects
sg_vir_color <- "#2E7D5E" 
og_vir_color <- deep_purple   

gray_color  <- "gray60"
black_color <- "#2B2B2B"

# Define the tree pair labels (for the legend)
pair_labels <- c(
  "1" = "RealityCheck & Snake",
  "2" = "Narnia & PC2",
  "4" = "LittleMack & BigMack",
  "3" = "McRae & Mystery",
  "5" = "Red & Traverse",
  "6" = "PC11 & PC12",
  "7" = "PC17 & PC18"
)

# Define colors for each pair_id

pair_colors <- c(
  "1" = deep_purple,
  "2" = purple_blue,
  "3" = blue,
  "4" = teal,
  "5" = green,
  "6" = yellow_green,
  "7" = yellow
)

# Tree-color mapping (based on pair_id) with viridis colors
tree_colors <- c(
  "RealityCheck" = deep_purple, "Snake"     = deep_purple,  # deep purple
  "Narnia"       = purple_blue, "PC2"      = purple_blue,   # purple-blue
  "LittleMack"   = teal,        "BigMack"  = teal,          # blue
  "McRae"        = blue,        "Mystery"  = teal,          # teal
  "Red"         = green,       "Traverse" = green,         # green
  "PC11"         = yellow_green, "PC12"    = yellow_green,  # yellow-green
  "PC17"         = yellow,      "PC18"     = yellow         # yellow
)

tree_to_pair <- c(
  "RealityCheck" = 1, "Snake" = 1,
  "Narnia" = 2, "PC2" = 2,
  "LittleMack" = 4, "BigMack" = 4,
  "McRae" = 3, "Mystery" = 3,
  gray_color = 5, "Traverse" = 5,
  "PC11" = 6, "PC12" = 6,
  "PC17" = 7, "PC18" = 7
)

tree_order_elevation_asc <- c(
  "RealityCheck", "Snake", 
  "PC2", "Narnia", 
  "McRae", "Mystery", 
  "BigMack", "LittleMack", 
  "Traverse", "Red", 
  "PC12", "PC11", 
  "PC17", "PC18"
)

# Forest type shape mapping
forest_shapes <- c("Second Growth" = 16, "Old Growth" = 17)

forest_fills <- c(
  "Second Growth" = sg_vir_color,
  "Old Growth"    = og_vir_color
)


# Absolute Height Linear Models --------------------------------------------------

### Min and Max Temp ------------------------------------------------------------

# summer max model
summer_mean_daily_max_temp_model= lme(
  fixed = mean_daily_max_95 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_daily_temp
)

# summer min model
summer_mean_daily_min_temp_model= lme(
  fixed = mean_daily_min_05 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_daily_temp
)

# winter max model
winter_mean_daily_max_temp_model= lme(
  fixed = mean_daily_max_95 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_daily_temp
)

# winter min model
winter_mean_daily_min_temp_model= lme(
  fixed = mean_daily_min_05 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_daily_temp
)


### Warming and Cooling Rate ------------------------------------------------------------

# summer wr model
summer_mean_daily_warming_rate_model= lme(
  fixed = mean_daily_warming_rate ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# summer cr model
summer_mean_daily_cooling_rate_model= lme(
  fixed = mean_daily_cooling_rate ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# winter wr model
winter_mean_daily_warming_rate_model= lme(
  fixed = mean_daily_warming_rate ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

# winter cr model
winter_mean_daily_cooling_rate_model= lme(
  fixed = mean_daily_cooling_rate ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

### Cumulative Hours ------------------------------------------------------------

# summer above 90 model
summer_mean_daily_above_90_model= lme(
  fixed = mean_daily_hours_above_90 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# summer below 10 model
summer_mean_daily_below_10_model= lme(
  fixed = mean_daily_hours_below_10 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# winter above 90 model
winter_mean_daily_above_90_model= lme(
  fixed = mean_daily_hours_above_90 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

# winter below 10 model
winter_mean_daily_below_10_model= lme(
  fixed = mean_daily_hours_below_10 ~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

### Min and Max VPD ------------------------------------------------------------

# summer max vpd
summer_mean_daily_max_vpd_model= lme(
  fixed =  mean_daily_max_95_vpd~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_vpd_mean_daily
)

# summer min vpd
summer_mean_daily_min_vpd_model= lme(
  fixed =  mean_daily_min_05_vpd~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = summer_vpd_mean_daily
)

# winter max vpd
winter_mean_daily_max_vpd_model= lme(
  fixed =  mean_daily_max_95_vpd~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_vpd_mean_daily
)

# winter min vpd
winter_mean_daily_min_vpd_model= lme(
  fixed =  mean_daily_min_05_vpd~ height_m *forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int|pair_id/tree),
  data = winter_vpd_mean_daily
)


# Absolute Height Polynomial Models ---------------------------------

### Min and Max Temp ------------------------------------------------------------

# summer max model
summer_mean_daily_max_temp_model_poly = lme(
  fixed = mean_daily_max_95 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# summer min model
summer_mean_daily_min_temp_model_poly = lme(
  fixed = mean_daily_min_05 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# winter max model
winter_mean_daily_max_temp_model_poly = lme(
  fixed = mean_daily_max_95 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

# winter min model
winter_mean_daily_min_temp_model_poly = lme(
  fixed = mean_daily_min_05 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

### Warming and Cooling Rate ----------------------------------------------------

# summer wr model
summer_mean_daily_warming_rate_model_poly = lme(
  fixed = mean_daily_warming_rate ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# summer cr model
summer_mean_daily_cooling_rate_model_poly = lme(
  fixed = mean_daily_cooling_rate ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# winter wr model
winter_mean_daily_warming_rate_model_poly = lme(
  fixed = mean_daily_warming_rate ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

# winter cr model
winter_mean_daily_cooling_rate_model_poly = lme(
  fixed = mean_daily_cooling_rate ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

### Cumulative Hours ------------------------------------------------------------

# summer above 90 model
summer_mean_daily_above_90_model_poly = lme(
  fixed = mean_daily_hours_above_90 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# summer below 10 model
summer_mean_daily_below_10_model_poly = lme(
  fixed = mean_daily_hours_below_10 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# winter above 90 model
winter_mean_daily_above_90_model_poly = lme(
  fixed = mean_daily_hours_above_90 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

# winter below 10 model
winter_mean_daily_below_10_model_poly = lme(
  fixed = mean_daily_hours_below_10 ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

### Min and Max VPD -------------------------------------------------------------

# summer max vpd
summer_mean_daily_max_vpd_model_poly = lme(
  fixed = mean_daily_max_95_vpd ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# summer min vpd
summer_mean_daily_min_vpd_model_poly = lme(
  fixed = mean_daily_min_05_vpd ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# winter max vpd
winter_mean_daily_max_vpd_model_poly = lme(
  fixed = mean_daily_max_95_vpd ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)

# winter min vpd
winter_mean_daily_min_vpd_model_poly = lme(
  fixed = mean_daily_min_05_vpd ~ poly(height_m, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)

# Absolute Height Logarithmic Models --------------------------------------------------

### Min and Max Temp ------------------------------------------------------------

# summer max model
summer_mean_daily_max_temp_model_log = lme(
  fixed = mean_daily_max_95 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# summer min model
summer_mean_daily_min_temp_model_log = lme(
  fixed = mean_daily_min_05 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# winter max model
winter_mean_daily_max_temp_model_log = lme(
  fixed = mean_daily_max_95 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

# winter min model
winter_mean_daily_min_temp_model_log = lme(
  fixed = mean_daily_min_05 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

### Warming and Cooling Rate ------------------------------------------------------------

# summer wr model
summer_mean_daily_warming_rate_model_log = lme(
  fixed = mean_daily_warming_rate ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# summer cr model
summer_mean_daily_cooling_rate_model_log = lme(
  fixed = mean_daily_cooling_rate ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# winter wr model
winter_mean_daily_warming_rate_model_log = lme(
  fixed = mean_daily_warming_rate ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

# winter cr model
winter_mean_daily_cooling_rate_model_log = lme(
  fixed = mean_daily_cooling_rate ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

### Cumulative Hours ------------------------------------------------------------

# summer above 90 model
summer_mean_daily_above_90_model_log = lme(
  fixed = mean_daily_hours_above_90 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# summer below 10 model
summer_mean_daily_below_10_model_log = lme(
  fixed = mean_daily_hours_below_10 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# winter above 90 model
winter_mean_daily_above_90_model_log = lme(
  fixed = mean_daily_hours_above_90 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

# winter below 10 model
winter_mean_daily_below_10_model_log = lme(
  fixed = mean_daily_hours_below_10 ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

### Min and Max VPD ------------------------------------------------------------

# summer max vpd
summer_mean_daily_max_vpd_model_log = lme(
  fixed = mean_daily_max_95_vpd ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# summer min vpd
summer_mean_daily_min_vpd_model_log = lme(
  fixed = mean_daily_min_05_vpd ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# winter max vpd
winter_mean_daily_max_vpd_model_log = lme(
  fixed = mean_daily_max_95_vpd ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)

# winter min vpd
winter_mean_daily_min_vpd_model_log = lme(
  fixed = mean_daily_min_05_vpd ~ log(height_m) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)


# Check Assumptions -----------------------
## Reusable Functions for Assumption Plots-----------------------------------------
# Q-Q Plot Function
plot_qq <- function(df, residual_col, title) {
  qq <- qqnorm(df[[residual_col]], plot.it = FALSE)
  df$theoretical <- qq$x
  df$sample <- qq$y
  ggplot(df, aes(x = theoretical, y = sample)) +
    geom_point(aes(color = tree, shape = forest_type)) +
    geom_abline(slope = 1, intercept = 0, color = gray_color) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Theoretical Quantiles", y = "Sample Quantiles") +
    theme_minimal()
}

# Histogram of Residuals Function
plot_hist <- function(df, residual_col, title) {
  ggplot(df, aes_string(x = residual_col)) +
    geom_histogram(
      aes(fill = forest_type, color = tree),
      bins = 20,
      position = "identity",
      size = 1.2
    ) +
    scale_color_manual(values = tree_colors) +
    scale_fill_manual(values = forest_fills) +
    labs(title = title, x = "Residuals", y = "Frequency") +
    theme_minimal()
}

# Residuals vs Fitted
plot_rvf <- function(df, fitted_col, residual_col, title) {
  ggplot(df, aes_string(x = fitted_col, y = residual_col)) +
    geom_point(aes(color = tree, shape = forest_type), size = 2) +
    geom_hline(yintercept = 0, color = gray_color, linetype = "dashed", size = 1) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Fitted Values", y = "Residuals") +
    theme_minimal()
}

# Residuals vs Height
plot_rv_height <- function(df, residual_col, title) {
  ggplot(df, aes(x = height_m, y = .data[[residual_col]])) +
    geom_point(aes(color = tree, shape = forest_type), size = 2) +
    geom_hline(yintercept = 0, color = gray_color, linetype = "dashed", size = 1) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Height (m)", y = "Residuals") +
    theme_minimal()
}

# Residuals vs Forest Type
plot_rv_forest <- function(df, residual_col, title) {
  ggplot(df, aes(x = forest_type, y = .data[[residual_col]])) +
    geom_point(aes(color = tree, shape = forest_type), size = 2) +
    geom_hline(yintercept = 0, color = gray_color, linetype = "dashed", size = 1) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Forest Type", y = "Residuals") +
    theme_minimal()
}



## Assumptions: Linear Absolute Height Model --------------------------------------------------------

### Min and Max Temp ------------------------------------------------------------

### Summer temperature data: max and min temperatures
summer_daily_temp$max_residuals <- residuals(summer_mean_daily_max_temp_model, type = "normalized")
summer_daily_temp$max_fitted_values <- fitted(summer_mean_daily_max_temp_model)

summer_daily_temp$min_residuals <- residuals(summer_mean_daily_min_temp_model, type = "normalized")
summer_daily_temp$min_fitted_values <- fitted(summer_mean_daily_min_temp_model)

### Winter temperature data: max and min temperatures
winter_daily_temp$max_residuals <- residuals(winter_mean_daily_max_temp_model, type = "normalized")
winter_daily_temp$max_fitted_values <- fitted(winter_mean_daily_max_temp_model)

winter_daily_temp$min_residuals <- residuals(winter_mean_daily_min_temp_model, type = "normalized")
winter_daily_temp$min_fitted_values <- fitted(winter_mean_daily_min_temp_model)

# Generate and view the plots directly without naming them

# Q-Q Plots
plot_qq(summer_daily_temp, "max_residuals", "Summer Max Temperature - Q-Q Plot")
plot_qq(summer_daily_temp, "min_residuals", "Summer Min Temperature - Q-Q Plot")
plot_qq(winter_daily_temp, "max_residuals", "Winter Max Temperature - Q-Q Plot")
plot_qq(winter_daily_temp, "min_residuals", "Winter Min Temperature - Q-Q Plot")

# Histograms
plot_hist(summer_daily_temp, "max_residuals", "Summer Max Temperature - Histogram of Residuals")
plot_hist(summer_daily_temp, "min_residuals", "Summer Min Temperature - Histogram of Residuals")
plot_hist(winter_daily_temp, "max_residuals", "Winter Max Temperature - Histogram of Residuals")
plot_hist(winter_daily_temp, "min_residuals", "Winter Min Temperature - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_daily_temp, "max_fitted_values", "max_residuals", "Summer Max Temperature - Residuals vs Fitted")
plot_rvf(summer_daily_temp, "min_fitted_values", "min_residuals", "Summer Min Temperature - Residuals vs Fitted")
plot_rvf(winter_daily_temp, "max_fitted_values", "max_residuals", "Winter Max Temperature - Residuals vs Fitted")
plot_rvf(winter_daily_temp, "min_fitted_values", "min_residuals", "Winter Min Temperature - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_daily_temp, "max_residuals", "Summer Max Temperature - Residuals vs Height")
plot_rv_height(summer_daily_temp, "min_residuals", "Summer Min Temperature - Residuals vs Height")
plot_rv_height(winter_daily_temp, "max_residuals", "Winter Max Temperature - Residuals vs Height")
plot_rv_height(winter_daily_temp, "min_residuals", "Winter Min Temperature - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_daily_temp, "max_residuals", "Summer Max Temperature - Residuals vs Forest Type")
plot_rv_forest(summer_daily_temp, "min_residuals", "Summer Min Temperature - Residuals vs Forest Type")
plot_rv_forest(winter_daily_temp, "max_residuals", "Winter Max Temperature - Residuals vs Forest Type")
plot_rv_forest(winter_daily_temp, "min_residuals", "Winter Min Temperature - Residuals vs Forest Type")

### Warming and Cooling Rates ------------------------------------------------------------

# Summer warming rate model
summer_warming_cooling_mean_daily$wr_residuals <- residuals(summer_mean_daily_warming_rate_model, type = "normalized")
summer_warming_cooling_mean_daily$wr_fitted_values <- fitted(summer_mean_daily_warming_rate_model)

# Summer cooling rate model
summer_warming_cooling_mean_daily$cr_residuals <- residuals(summer_mean_daily_cooling_rate_model, type = "normalized")
summer_warming_cooling_mean_daily$cr_fitted_values <- fitted(summer_mean_daily_cooling_rate_model)

# Winter warming rate model
winter_warming_cooling_mean_daily$wr_residuals <- residuals(winter_mean_daily_warming_rate_model, type = "normalized")
winter_warming_cooling_mean_daily$wr_fitted_values <- fitted(winter_mean_daily_warming_rate_model)

# Winter cooling rate model
winter_warming_cooling_mean_daily$cr_residuals <- residuals(winter_mean_daily_cooling_rate_model, type = "normalized")
winter_warming_cooling_mean_daily$cr_fitted_values <- fitted(winter_mean_daily_cooling_rate_model)

# Generate and view the plots directly without naming them

# Q-Q Plots
plot_qq(summer_warming_cooling_mean_daily, "wr_residuals", "Summer Warming Rate - Q-Q Plot")
plot_qq(summer_warming_cooling_mean_daily, "cr_residuals", "Summer Cooling Rate - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "wr_residuals", "Winter Warming Rate - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "cr_residuals", "Winter Cooling Rate - Q-Q Plot")

# Histograms
plot_hist(summer_warming_cooling_mean_daily, "wr_residuals", "Summer Warming Rate - Histogram of Residuals")
plot_hist(summer_warming_cooling_mean_daily, "cr_residuals", "Summer Cooling Rate - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "wr_residuals", "Winter Warming Rate - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "cr_residuals", "Winter Cooling Rate - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_warming_cooling_mean_daily, "wr_fitted_values", "wr_residuals", "Summer Warming Rate - Residuals vs Fitted")
plot_rvf(summer_warming_cooling_mean_daily, "cr_fitted_values", "cr_residuals", "Summer Cooling Rate - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "wr_fitted_values", "wr_residuals", "Winter Warming Rate - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "cr_fitted_values", "cr_residuals", "Winter Cooling Rate - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_warming_cooling_mean_daily, "wr_residuals", "Summer Warming Rate - Residuals vs Height")
plot_rv_height(summer_warming_cooling_mean_daily, "cr_residuals", "Summer Cooling Rate - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "wr_residuals", "Winter Warming Rate - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "cr_residuals", "Winter Cooling Rate - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_warming_cooling_mean_daily, "wr_residuals", "Summer Warming Rate - Residuals vs Forest Type")
plot_rv_forest(summer_warming_cooling_mean_daily, "cr_residuals", "Summer Cooling Rate - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "wr_residuals", "Winter Warming Rate - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "cr_residuals", "Winter Cooling Rate - Residuals vs Forest Type")

### Cumulative Hours Above and Below ------------------------------------------------------------
# Summer ch90 model
summer_cumulative_hours_mean_daily$ch90_residuals <- residuals(summer_mean_daily_above_90_model, type = "normalized")
summer_cumulative_hours_mean_daily$ch90_fitted_values <- fitted(summer_mean_daily_above_90_model)

# Summer ch10 model
summer_cumulative_hours_mean_daily$ch10_residuals <- residuals(summer_mean_daily_below_10_model, type = "normalized")
summer_cumulative_hours_mean_daily$ch10_fitted_values <- fitted(summer_mean_daily_below_10_model)

# Winter ch90 model
winter_cumulative_hours_mean_daily$ch90_residuals <- residuals(winter_mean_daily_above_90_model, type = "normalized")
winter_cumulative_hours_mean_daily$ch90_fitted_values <- fitted(winter_mean_daily_above_90_model)

# Winter ch10 model
winter_cumulative_hours_mean_daily$ch10_residuals <- residuals(winter_mean_daily_below_10_model, type = "normalized")
winter_cumulative_hours_mean_daily$ch10_fitted_values <- fitted(winter_mean_daily_below_10_model)

# Generate and view the plots directly without naming them

# Q-Q Plots
plot_qq(summer_cumulative_hours_mean_daily, "ch90_residuals", "Summer Ch90 - Q-Q Plot")
plot_qq(summer_cumulative_hours_mean_daily, "ch10_residuals", "Summer Ch10 - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "ch90_residuals", "Winter Ch90 - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "ch10_residuals", "Winter Ch10 - Q-Q Plot")

# Histograms
plot_hist(summer_cumulative_hours_mean_daily, "ch90_residuals", "Summer Ch90 - Histogram of Residuals")
plot_hist(summer_cumulative_hours_mean_daily, "ch10_residuals", "Summer Ch10 - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "ch90_residuals", "Winter Ch90 - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "ch10_residuals", "Winter Ch10 - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_cumulative_hours_mean_daily, "ch90_fitted_values", "ch90_residuals", "Summer Ch90 - Residuals vs Fitted")
plot_rvf(summer_cumulative_hours_mean_daily, "ch10_fitted_values", "ch10_residuals", "Summer Ch10 - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "ch90_fitted_values", "ch90_residuals", "Winter Ch90 - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "ch10_fitted_values", "ch10_residuals", "Winter Ch10 - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_cumulative_hours_mean_daily, "ch90_residuals", "Summer Ch90 - Residuals vs Height")
plot_rv_height(summer_cumulative_hours_mean_daily, "ch10_residuals", "Summer Ch10 - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "ch90_residuals", "Winter Ch90 - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "ch10_residuals", "Winter Ch10 - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_cumulative_hours_mean_daily, "ch90_residuals", "Summer Ch90 - Residuals vs Forest Type")
plot_rv_forest(summer_cumulative_hours_mean_daily, "ch10_residuals", "Summer Ch10 - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "ch90_residuals", "Winter Ch90 - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "ch10_residuals", "Winter Ch10 - Residuals vs Forest Type")

### Min and Max VPD ------------------------------------------------------------
# Summer max VPD model
summer_vpd_mean_daily$max_residuals <- residuals(summer_mean_daily_max_vpd_model, type = "normalized")
summer_vpd_mean_daily$max_fitted_values <- fitted(summer_mean_daily_max_vpd_model)

# Summer min VPD model
summer_vpd_mean_daily$min_residuals <- residuals(summer_mean_daily_min_vpd_model, type = "normalized")
summer_vpd_mean_daily$min_fitted_values <- fitted(summer_mean_daily_min_vpd_model)

# Winter max VPD model
winter_vpd_mean_daily$max_residuals <- residuals(winter_mean_daily_max_vpd_model, type = "normalized")
winter_vpd_mean_daily$max_fitted_values <- fitted(winter_mean_daily_max_vpd_model)

# Winter min VPD model
winter_vpd_mean_daily$min_residuals <- residuals(winter_mean_daily_min_vpd_model, type = "normalized")
winter_vpd_mean_daily$min_fitted_values <- fitted(winter_mean_daily_min_vpd_model)

# Generate and view the plots 

# Q-Q Plots
plot_qq(summer_vpd_mean_daily, "max_residuals", "Summer Max VPD - Q-Q Plot")
plot_qq(summer_vpd_mean_daily, "min_residuals", "Summer Min VPD - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "max_residuals", "Winter Max VPD - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "min_residuals", "Winter Min VPD - Q-Q Plot")

# Histograms
plot_hist(summer_vpd_mean_daily, "max_residuals", "Summer Max VPD - Histogram of Residuals")
plot_hist(summer_vpd_mean_daily, "min_residuals", "Summer Min VPD - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "max_residuals", "Winter Max VPD - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "min_residuals", "Winter Min VPD - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_vpd_mean_daily, "max_fitted_values", "max_residuals", "Summer Max VPD - Residuals vs Fitted")
plot_rvf(summer_vpd_mean_daily, "min_fitted_values", "min_residuals", "Summer Min VPD - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "max_fitted_values", "max_residuals", "Winter Max VPD - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "min_fitted_values", "min_residuals", "Winter Min VPD - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_vpd_mean_daily, "max_residuals", "Summer Max VPD - Residuals vs Height")
plot_rv_height(summer_vpd_mean_daily, "min_residuals", "Summer Min VPD - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "max_residuals", "Winter Max VPD - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "min_residuals", "Winter Min VPD - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_vpd_mean_daily, "max_residuals", "Summer Max VPD - Residuals vs Forest Type")
plot_rv_forest(summer_vpd_mean_daily, "min_residuals", "Summer Min VPD - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "max_residuals", "Winter Max VPD - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "min_residuals", "Winter Min VPD - Residuals vs Forest Type")


## Assumptions: Quadratic (Polynomial) Absolute Height Model -----------------------
### Min and Max Temp --------------------------------------------------------------------
### Summer temperature data: max and min temperatures (Polynomial models)
summer_daily_temp$max_residuals_poly <- residuals(summer_mean_daily_max_temp_model_poly, type = "normalized")
summer_daily_temp$max_fitted_values_poly <- fitted(summer_mean_daily_max_temp_model_poly)


summer_daily_temp$min_residuals_poly <- residuals(summer_mean_daily_min_temp_model_poly, type = "normalized")
summer_daily_temp$min_fitted_values_poly <- fitted(summer_mean_daily_min_temp_model_poly)

### Winter temperature data: max and min temperatures (Polynomial models)
winter_daily_temp$max_residuals_poly <- residuals(winter_mean_daily_max_temp_model_poly, type = "normalized")
winter_daily_temp$max_fitted_values_poly <- fitted(winter_mean_daily_max_temp_model_poly)

winter_daily_temp$min_residuals_poly <- residuals(winter_mean_daily_min_temp_model_poly, type = "normalized")
winter_daily_temp$min_fitted_values_poly <- fitted(winter_mean_daily_min_temp_model_poly)

# Generate and view the plots directly without naming them

# Q-Q Plots_poly
plot_qq(summer_daily_temp, "max_residuals_poly", "Summer Max Temperature - Q-Q Plot (Polynomial Model)")
plot_qq(summer_daily_temp, "min_residuals_poly", "Summer Min Temperature - Q-Q Plot (Polynomial Model)")
plot_qq(winter_daily_temp, "max_residuals_poly", "Winter Max Temperature - Q-Q Plot (Polynomial Model)")
plot_qq(winter_daily_temp, "min_residuals_poly", "Winter Min Temperature - Q-Q Plot (Polynomial Model)")

# Histograms
plot_hist(summer_daily_temp, "max_residuals_poly", "Summer Max Temperature - Histogram of Residuals (Polynomial Model)")
plot_hist(summer_daily_temp, "min_residuals_poly", "Summer Min Temperature - Histogram of Residuals (Polynomial Model)")
plot_hist(winter_daily_temp, "max_residuals_poly", "Winter Max Temperature - Histogram of Residuals (Polynomial Model)")
plot_hist(winter_daily_temp, "min_residuals_poly", "Winter Min Temperature - Histogram of Residuals (Polynomial Model)")

# Residuals vs Fitted Plots
plot_rvf(summer_daily_temp, "max_fitted_values_poly", "max_residuals_poly", "Summer Max Temperature - Residuals vs Fitted (Polynomial Model)")
plot_rvf(summer_daily_temp, "min_fitted_values_poly", "min_residuals_poly", "Summer Min Temperature - Residuals vs Fitted (Polynomial Model)")
plot_rvf(winter_daily_temp, "max_fitted_values_poly", "max_residuals_poly", "Winter Max Temperature - Residuals vs Fitted (Polynomial Model)")
plot_rvf(winter_daily_temp, "min_fitted_values_poly", "min_residuals_poly", "Winter Min Temperature - Residuals vs Fitted (Polynomial Model)")

# Residuals vs Height Plots
plot_rv_height(summer_daily_temp, "max_residuals_poly", "Summer Max Temperature - Residuals vs Height (Polynomial Model)")
plot_rv_height(summer_daily_temp, "min_residuals_poly", "Summer Min Temperature - Residuals vs Height (Polynomial Model)")
plot_rv_height(winter_daily_temp, "max_residuals_poly", "Winter Max Temperature - Residuals vs Height (Polynomial Model)")
plot_rv_height(winter_daily_temp, "min_residuals_poly", "Winter Min Temperature - Residuals vs Height (Polynomial Model)")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_daily_temp, "max_residuals_poly", "Summer Max Temperature - Residuals vs Forest Type (Polynomial Model)")
plot_rv_forest(summer_daily_temp, "min_residuals_poly", "Summer Min Temperature - Residuals vs Forest Type (Polynomial Model)")
plot_rv_forest(winter_daily_temp, "max_residuals_poly", "Winter Max Temperature - Residuals vs Forest Type (Polynomial Model)")
plot_rv_forest(winter_daily_temp, "min_residuals_poly", "Winter Min Temperature - Residuals vs Forest Type (Polynomial Model)")


### Warming and Cooling Rates -----------------------------------------------

# Residuals and fitted values from _poly models

# Summer warming rate model (poly)
summer_warming_cooling_mean_daily$wr_residuals_poly <- residuals(summer_mean_daily_warming_rate_model_poly, type = "normalized")
summer_warming_cooling_mean_daily$wr_fitted_values_poly <- fitted(summer_mean_daily_warming_rate_model_poly)

# Summer cooling rate model (poly)
summer_warming_cooling_mean_daily$cr_residuals_poly <- residuals(summer_mean_daily_cooling_rate_model_poly, type = "normalized")
summer_warming_cooling_mean_daily$cr_fitted_values_poly <- fitted(summer_mean_daily_cooling_rate_model_poly)

# Winter warming rate model (poly)
winter_warming_cooling_mean_daily$wr_residuals_poly <- residuals(winter_mean_daily_warming_rate_model_poly, type = "normalized")
winter_warming_cooling_mean_daily$wr_fitted_values_poly <- fitted(winter_mean_daily_warming_rate_model_poly)

# Winter cooling rate model (poly)
winter_warming_cooling_mean_daily$cr_residuals_poly <- residuals(winter_mean_daily_cooling_rate_model_poly, type = "normalized")
winter_warming_cooling_mean_daily$cr_fitted_values_poly <- fitted(winter_mean_daily_cooling_rate_model_poly)

# Q-Q Plots
plot_qq(summer_warming_cooling_mean_daily, "wr_residuals_poly", "Summer Warming Rate (Poly) - Q-Q Plot")
plot_qq(summer_warming_cooling_mean_daily, "cr_residuals_poly", "Summer Cooling Rate (Poly) - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "wr_residuals_poly", "Winter Warming Rate (Poly) - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "cr_residuals_poly", "Winter Cooling Rate (Poly) - Q-Q Plot")

# Histograms
plot_hist(summer_warming_cooling_mean_daily, "wr_residuals_poly", "Summer Warming Rate (Poly) - Histogram of Residuals")
plot_hist(summer_warming_cooling_mean_daily, "cr_residuals_poly", "Summer Cooling Rate (Poly) - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "wr_residuals_poly", "Winter Warming Rate (Poly) - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "cr_residuals_poly", "Winter Cooling Rate (Poly) - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_warming_cooling_mean_daily, "wr_fitted_values_poly", "wr_residuals_poly", "Summer Warming Rate (Poly) - Residuals vs Fitted")
plot_rvf(summer_warming_cooling_mean_daily, "cr_fitted_values_poly", "cr_residuals_poly", "Summer Cooling Rate (Poly) - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "wr_fitted_values_poly", "wr_residuals_poly", "Winter Warming Rate (Poly) - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "cr_fitted_values_poly", "cr_residuals_poly", "Winter Cooling Rate (Poly) - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_warming_cooling_mean_daily, "wr_residuals_poly", "Summer Warming Rate (Poly) - Residuals vs Height")
plot_rv_height(summer_warming_cooling_mean_daily, "cr_residuals_poly", "Summer Cooling Rate (Poly) - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "wr_residuals_poly", "Winter Warming Rate (Poly) - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "cr_residuals_poly", "Winter Cooling Rate (Poly) - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_warming_cooling_mean_daily, "wr_residuals_poly", "Summer Warming Rate (Poly) - Residuals vs Forest Type")
plot_rv_forest(summer_warming_cooling_mean_daily, "cr_residuals_poly", "Summer Cooling Rate (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "wr_residuals_poly", "Winter Warming Rate (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "cr_residuals_poly", "Winter Cooling Rate (Poly) - Residuals vs Forest Type")


### Cumulative Hours --------------------------------------------------------
# Residuals and fitted values for summer models
summer_cumulative_hours_mean_daily$above90_residuals_poly <- residuals(summer_mean_daily_above_90_model_poly, type = "normalized")
summer_cumulative_hours_mean_daily$above90_fitted_poly <- fitted(summer_mean_daily_above_90_model_poly)

summer_cumulative_hours_mean_daily$below10_residuals_poly <- residuals(summer_mean_daily_below_10_model_poly, type = "normalized")
summer_cumulative_hours_mean_daily$below10_fitted_poly <- fitted(summer_mean_daily_below_10_model_poly)

# Residuals and fitted values for winter models
winter_cumulative_hours_mean_daily$above90_residuals_poly <- residuals(winter_mean_daily_above_90_model_poly, type = "normalized")
winter_cumulative_hours_mean_daily$above90_fitted_poly <- fitted(winter_mean_daily_above_90_model_poly)

winter_cumulative_hours_mean_daily$below10_residuals_poly <- residuals(winter_mean_daily_below_10_model_poly, type = "normalized")
winter_cumulative_hours_mean_daily$below10_fitted_poly <- fitted(winter_mean_daily_below_10_model_poly)

# Q-Q Plots
plot_qq(summer_cumulative_hours_mean_daily, "above90_residuals_poly", "Summer Hours >90 (Poly) - Q-Q Plot")
plot_qq(summer_cumulative_hours_mean_daily, "below10_residuals_poly", "Summer Hours <10 (Poly) - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "above90_residuals_poly", "Winter Hours >90 (Poly) - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "below10_residuals_poly", "Winter Hours <10 (Poly) - Q-Q Plot")

# Histograms
plot_hist(summer_cumulative_hours_mean_daily, "above90_residuals_poly", "Summer Hours >90 (Poly) - Histogram of Residuals")
plot_hist(summer_cumulative_hours_mean_daily, "below10_residuals_poly", "Summer Hours <10 (Poly) - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "above90_residuals_poly", "Winter Hours >90 (Poly) - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "below10_residuals_poly", "Winter Hours <10 (Poly) - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_cumulative_hours_mean_daily, "above90_fitted_poly", "above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Fitted")
plot_rvf(summer_cumulative_hours_mean_daily, "below10_fitted_poly", "below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "above90_fitted_poly", "above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "below10_fitted_poly", "below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_cumulative_hours_mean_daily, "above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Height")
plot_rv_height(summer_cumulative_hours_mean_daily, "below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_cumulative_hours_mean_daily, "above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Forest Type")
plot_rv_forest(summer_cumulative_hours_mean_daily, "below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Forest Type")


### Min and Max VPD ---------------------------------------------------------
# Residuals and fitted values for summer models
summer_vpd_mean_daily$max_residuals_poly <- residuals(summer_mean_daily_max_vpd_model_poly, type = "normalized")
summer_vpd_mean_daily$max_fitted_poly <- fitted(summer_mean_daily_max_vpd_model_poly)

summer_vpd_mean_daily$min_residuals_poly <- residuals(summer_mean_daily_min_vpd_model_poly, type = "normalized")
summer_vpd_mean_daily$min_fitted_poly <- fitted(summer_mean_daily_min_vpd_model_poly)

# Residuals and fitted values for winter models
winter_vpd_mean_daily$max_residuals_poly <- residuals(winter_mean_daily_max_vpd_model_poly, type = "normalized")
winter_vpd_mean_daily$max_fitted_poly <- fitted(winter_mean_daily_max_vpd_model_poly)

winter_vpd_mean_daily$min_residuals_poly <- residuals(winter_mean_daily_min_vpd_model_poly, type = "normalized")
winter_vpd_mean_daily$min_fitted_poly <- fitted(winter_mean_daily_min_vpd_model_poly)

# Q-Q Plots
plot_qq(summer_vpd_mean_daily, "max_residuals_poly", "Summer Max VPD (Poly) - Q-Q Plot")
plot_qq(summer_vpd_mean_daily, "min_residuals_poly", "Summer Min VPD (Poly) - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "max_residuals_poly", "Winter Max VPD (Poly) - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "min_residuals_poly", "Winter Min VPD (Poly) - Q-Q Plot")

# Histograms
plot_hist(summer_vpd_mean_daily, "max_residuals_poly", "Summer Max VPD (Poly) - Histogram of Residuals")
plot_hist(summer_vpd_mean_daily, "min_residuals_poly", "Summer Min VPD (Poly) - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "max_residuals_poly", "Winter Max VPD (Poly) - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "min_residuals_poly", "Winter Min VPD (Poly) - Histogram of Residuals")

# Residuals vs Fitted
plot_rvf(summer_vpd_mean_daily, "max_fitted_poly", "max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Fitted")
plot_rvf(summer_vpd_mean_daily, "min_fitted_poly", "min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "max_fitted_poly", "max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "min_fitted_poly", "min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Fitted")

# Residuals vs Height
plot_rv_height(summer_vpd_mean_daily, "max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Height")
plot_rv_height(summer_vpd_mean_daily, "min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Height")

# Residuals vs Forest Type
plot_rv_forest(summer_vpd_mean_daily, "max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Forest Type")
plot_rv_forest(summer_vpd_mean_daily, "min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Forest Type")


## Assumptions: Logarithmic Absolute Height Model -----------------------

### Min and Max Temp ------------------------------------------------------------

### Summer temperature data: max and min temperatures (Logarithmic models)
summer_daily_temp$max_residuals_log <- residuals(summer_mean_daily_max_temp_model_log, type = "normalized")
summer_daily_temp$max_fitted_values_log <- fitted(summer_mean_daily_max_temp_model_log)

summer_daily_temp$min_residuals_log <- residuals(summer_mean_daily_min_temp_model_log, type = "normalized")
summer_daily_temp$min_fitted_values_log <- fitted(summer_mean_daily_min_temp_model_log)

### Winter temperature data: max and min temperatures (Logarithmic models)
winter_daily_temp$max_residuals_log <- residuals(winter_mean_daily_max_temp_model_log, type = "normalized")
winter_daily_temp$max_fitted_values_log <- fitted(winter_mean_daily_max_temp_model_log)

winter_daily_temp$min_residuals_log <- residuals(winter_mean_daily_min_temp_model_log, type = "normalized")
winter_daily_temp$min_fitted_values_log <- fitted(winter_mean_daily_min_temp_model_log)

# Generate and view the plots directly without naming them

# Q-Q Plots_log
plot_qq(summer_daily_temp, "max_residuals_log", "Summer Max Temperature - Q-Q Plot (Logarithmic Model)")
plot_qq(summer_daily_temp, "min_residuals_log", "Summer Min Temperature - Q-Q Plot (Logarithmic Model)")
plot_qq(winter_daily_temp, "max_residuals_log", "Winter Max Temperature - Q-Q Plot (Logarithmic Model)")
plot_qq(winter_daily_temp, "min_residuals_log", "Winter Min Temperature - Q-Q Plot (Logarithmic Model)")

# Histograms
plot_hist(summer_daily_temp, "max_residuals_log", "Summer Max Temperature - Histogram of Residuals (Logarithmic Model)")
plot_hist(summer_daily_temp, "min_residuals_log", "Summer Min Temperature - Histogram of Residuals (Logarithmic Model)")
plot_hist(winter_daily_temp, "max_residuals_log", "Winter Max Temperature - Histogram of Residuals (Logarithmic Model)")
plot_hist(winter_daily_temp, "min_residuals_log", "Winter Min Temperature - Histogram of Residuals (Logarithmic Model)")

# Residuals vs Fitted Plots
plot_rvf(summer_daily_temp, "max_fitted_values_log", "max_residuals_log", "Summer Max Temperature - Residuals vs Fitted (Logarithmic Model)")
plot_rvf(summer_daily_temp, "min_fitted_values_log", "min_residuals_log", "Summer Min Temperature - Residuals vs Fitted (Logarithmic Model)")
plot_rvf(winter_daily_temp, "max_fitted_values_log", "max_residuals_log", "Winter Max Temperature - Residuals vs Fitted (Logarithmic Model)")
plot_rvf(winter_daily_temp, "min_fitted_values_log", "min_residuals_log", "Winter Min Temperature - Residuals vs Fitted (Logarithmic Model)")

# Residuals vs Height Plots
plot_rv_height(summer_daily_temp, "max_residuals_log", "Summer Max Temperature - Residuals vs Height (Logarithmic Model)")
plot_rv_height(summer_daily_temp, "min_residuals_log", "Summer Min Temperature - Residuals vs Height (Logarithmic Model)")
plot_rv_height(winter_daily_temp, "max_residuals_log", "Winter Max Temperature - Residuals vs Height (Logarithmic Model)")
plot_rv_height(winter_daily_temp, "min_residuals_log", "Winter Min Temperature - Residuals vs Height (Logarithmic Model)")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_daily_temp, "max_residuals_log", "Summer Max Temperature - Residuals vs Forest Type (Logarithmic Model)")
plot_rv_forest(summer_daily_temp, "min_residuals_log", "Summer Min Temperature - Residuals vs Forest Type (Logarithmic Model)")
plot_rv_forest(winter_daily_temp, "max_residuals_log", "Winter Max Temperature - Residuals vs Forest Type (Logarithmic Model)")
plot_rv_forest(winter_daily_temp, "min_residuals_log", "Winter Min Temperature - Residuals vs Forest Type (Logarithmic Model)")


### Warming and Cooling Rates -----------------------------------------------

# Residuals and fitted values from _log models

# Summer warming rate model (log)
summer_warming_cooling_mean_daily$wr_residuals_log <- residuals(summer_mean_daily_warming_rate_model_log, type = "normalized")
summer_warming_cooling_mean_daily$wr_fitted_values_log <- fitted(summer_mean_daily_warming_rate_model_log)

# Summer cooling rate model (log)
summer_warming_cooling_mean_daily$cr_residuals_log <- residuals(summer_mean_daily_cooling_rate_model_log, type = "normalized")
summer_warming_cooling_mean_daily$cr_fitted_values_log <- fitted(summer_mean_daily_cooling_rate_model_log)

# Winter warming rate model (log)
winter_warming_cooling_mean_daily$wr_residuals_log <- residuals(winter_mean_daily_warming_rate_model_log, type = "normalized")
winter_warming_cooling_mean_daily$wr_fitted_values_log <- fitted(winter_mean_daily_warming_rate_model_log)

# Winter cooling rate model (log)
winter_warming_cooling_mean_daily$cr_residuals_log <- residuals(winter_mean_daily_cooling_rate_model_log, type = "normalized")
winter_warming_cooling_mean_daily$cr_fitted_values_log <- fitted(winter_mean_daily_cooling_rate_model_log)

# Q-Q Plots
plot_qq(summer_warming_cooling_mean_daily, "wr_residuals_log", "Summer Warming Rate (Log) - Q-Q Plot")
plot_qq(summer_warming_cooling_mean_daily, "cr_residuals_log", "Summer Cooling Rate (Log) - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "wr_residuals_log", "Winter Warming Rate (Log) - Q-Q Plot")
plot_qq(winter_warming_cooling_mean_daily, "cr_residuals_log", "Winter Cooling Rate (Log) - Q-Q Plot")

# Histograms
plot_hist(summer_warming_cooling_mean_daily, "wr_residuals_log", "Summer Warming Rate (Log) - Histogram of Residuals")
plot_hist(summer_warming_cooling_mean_daily, "cr_residuals_log", "Summer Cooling Rate (Log) - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "wr_residuals_log", "Winter Warming Rate (Log) - Histogram of Residuals")
plot_hist(winter_warming_cooling_mean_daily, "cr_residuals_log", "Winter Cooling Rate (Log) - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_warming_cooling_mean_daily, "wr_fitted_values_log", "wr_residuals_log", "Summer Warming Rate (Log) - Residuals vs Fitted")
plot_rvf(summer_warming_cooling_mean_daily, "cr_fitted_values_log", "cr_residuals_log", "Summer Cooling Rate (Log) - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "wr_fitted_values_log", "wr_residuals_log", "Winter Warming Rate (Log) - Residuals vs Fitted")
plot_rvf(winter_warming_cooling_mean_daily, "cr_fitted_values_log", "cr_residuals_log", "Winter Cooling Rate (Log) - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_warming_cooling_mean_daily, "wr_residuals_log", "Summer Warming Rate (Log) - Residuals vs Height")
plot_rv_height(summer_warming_cooling_mean_daily, "cr_residuals_log", "Summer Cooling Rate (Log) - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "wr_residuals_log", "Winter Warming Rate (Log) - Residuals vs Height")
plot_rv_height(winter_warming_cooling_mean_daily, "cr_residuals_log", "Winter Cooling Rate (Log) - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_warming_cooling_mean_daily, "wr_residuals_log", "Summer Warming Rate (Log) - Residuals vs Forest Type")
plot_rv_forest(summer_warming_cooling_mean_daily, "cr_residuals_log", "Summer Cooling Rate (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "wr_residuals_log", "Winter Warming Rate (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_warming_cooling_mean_daily, "cr_residuals_log", "Winter Cooling Rate (Log) - Residuals vs Forest Type")


### Cumulative Hours --------------------------------------------------------
# Residuals and fitted values for summer models
summer_cumulative_hours_mean_daily$above90_residuals_log <- residuals(summer_mean_daily_above_90_model_log, type = "normalized")
summer_cumulative_hours_mean_daily$above90_fitted_log <- fitted(summer_mean_daily_above_90_model_log)

summer_cumulative_hours_mean_daily$below10_residuals_log <- residuals(summer_mean_daily_below_10_model_log, type = "normalized")
summer_cumulative_hours_mean_daily$below10_fitted_log <- fitted(summer_mean_daily_below_10_model_log)

# Residuals and fitted values for winter models
winter_cumulative_hours_mean_daily$above90_residuals_log <- residuals(winter_mean_daily_above_90_model_log, type = "normalized")
winter_cumulative_hours_mean_daily$above90_fitted_log <- fitted(winter_mean_daily_above_90_model_log)

winter_cumulative_hours_mean_daily$below10_residuals_log <- residuals(winter_mean_daily_below_10_model_log, type = "normalized")
winter_cumulative_hours_mean_daily$below10_fitted_log <- fitted(winter_mean_daily_below_10_model_log)

# Q-Q Plots
plot_qq(summer_cumulative_hours_mean_daily, "above90_residuals_log", "Summer Hours >90 (Log) - Q-Q Plot")
plot_qq(summer_cumulative_hours_mean_daily, "below10_residuals_log", "Summer Hours <10 (Log) - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "above90_residuals_log", "Winter Hours >90 (Log) - Q-Q Plot")
plot_qq(winter_cumulative_hours_mean_daily, "below10_residuals_log", "Winter Hours <10 (Log) - Q-Q Plot")

# Histograms
plot_hist(summer_cumulative_hours_mean_daily, "above90_residuals_log", "Summer Hours >90 (Log) - Histogram of Residuals")
plot_hist(summer_cumulative_hours_mean_daily, "below10_residuals_log", "Summer Hours <10 (Log) - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "above90_residuals_log", "Winter Hours >90 (Log) - Histogram of Residuals")
plot_hist(winter_cumulative_hours_mean_daily, "below10_residuals_log", "Winter Hours <10 (Log) - Histogram of Residuals")

# Residuals vs Fitted Plots
plot_rvf(summer_cumulative_hours_mean_daily, "above90_fitted_log", "above90_residuals_log", "Summer Hours >90 (Log) - Residuals vs Fitted")
plot_rvf(summer_cumulative_hours_mean_daily, "below10_fitted_log", "below10_residuals_log", "Summer Hours <10 (Log) - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "above90_fitted_log", "above90_residuals_log", "Winter Hours >90 (Log) - Residuals vs Fitted")
plot_rvf(winter_cumulative_hours_mean_daily, "below10_fitted_log", "below10_residuals_log", "Winter Hours <10 (Log) - Residuals vs Fitted")

# Residuals vs Height Plots
plot_rv_height(summer_cumulative_hours_mean_daily, "above90_residuals_log", "Summer Hours >90 (Log) - Residuals vs Height")
plot_rv_height(summer_cumulative_hours_mean_daily, "below10_residuals_log", "Summer Hours <10 (Log) - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "above90_residuals_log", "Winter Hours >90 (Log) - Residuals vs Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "below10_residuals_log", "Winter Hours <10 (Log) - Residuals vs Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_cumulative_hours_mean_daily, "above90_residuals_log", "Summer Hours >90 (Log) - Residuals vs Forest Type")
plot_rv_forest(summer_cumulative_hours_mean_daily, "below10_residuals_log", "Summer Hours <10 (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "above90_residuals_log", "Winter Hours >90 (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_cumulative_hours_mean_daily, "below10_residuals_log", "Winter Hours <10 (Log) - Residuals vs Forest Type")


### Min and Max VPD ---------------------------------------------------------
# Residuals and fitted values for summer models
summer_vpd_mean_daily$max_residuals_log <- residuals(summer_mean_daily_max_vpd_model_log, type = "normalized")
summer_vpd_mean_daily$max_fitted_log <- fitted(summer_mean_daily_max_vpd_model_log)

summer_vpd_mean_daily$min_residuals_log <- residuals(summer_mean_daily_min_vpd_model_log, type = "normalized")
summer_vpd_mean_daily$min_fitted_log <- fitted(summer_mean_daily_min_vpd_model_log)

# Residuals and fitted values for winter models
winter_vpd_mean_daily$max_residuals_log <- residuals(winter_mean_daily_max_vpd_model_log, type = "normalized")
winter_vpd_mean_daily$max_fitted_log <- fitted(winter_mean_daily_max_vpd_model_log)

winter_vpd_mean_daily$min_residuals_log <- residuals(winter_mean_daily_min_vpd_model_log, type = "normalized")
winter_vpd_mean_daily$min_fitted_log <- fitted(winter_mean_daily_min_vpd_model_log)

# Q-Q Plots
plot_qq(summer_vpd_mean_daily, "max_residuals_log", "Summer Max VPD (Log) - Q-Q Plot")
plot_qq(summer_vpd_mean_daily, "min_residuals_log", "Summer Min VPD (Log) - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "max_residuals_log", "Winter Max VPD (Log) - Q-Q Plot")
plot_qq(winter_vpd_mean_daily, "min_residuals_log", "Winter Min VPD (Log) - Q-Q Plot")

# Histograms
plot_hist(summer_vpd_mean_daily, "max_residuals_log", "Summer Max VPD (Log) - Histogram of Residuals")
plot_hist(summer_vpd_mean_daily, "min_residuals_log", "Summer Min VPD (Log) - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "max_residuals_log", "Winter Max VPD (Log) - Histogram of Residuals")
plot_hist(winter_vpd_mean_daily, "min_residuals_log", "Winter Min VPD (Log) - Histogram of Residuals")

# Residuals vs Fitted
plot_rvf(summer_vpd_mean_daily, "max_fitted_log", "max_residuals_log", "Summer Max VPD (Log) - Residuals vs Fitted")
plot_rvf(summer_vpd_mean_daily, "min_fitted_log", "min_residuals_log", "Summer Min VPD (Log) - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "max_fitted_log", "max_residuals_log", "Winter Max VPD (Log) - Residuals vs Fitted")
plot_rvf(winter_vpd_mean_daily, "min_fitted_log", "min_residuals_log", "Winter Min VPD (Log) - Residuals vs Fitted")

# Residuals vs Height
plot_rv_height(summer_vpd_mean_daily, "max_residuals_log", "Summer Max VPD (Log) - Residuals vs Height")
plot_rv_height(summer_vpd_mean_daily, "min_residuals_log", "Summer Min VPD (Log) - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "max_residuals_log", "Winter Max VPD (Log) - Residuals vs Height")
plot_rv_height(winter_vpd_mean_daily, "min_residuals_log", "Winter Min VPD (Log) - Residuals vs Height")

# Residuals vs Forest Type
plot_rv_forest(summer_vpd_mean_daily, "max_residuals_log", "Summer Max VPD (Log) - Residuals vs Forest Type")
plot_rv_forest(summer_vpd_mean_daily, "min_residuals_log", "Summer Min VPD (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "max_residuals_log", "Winter Max VPD (Log) - Residuals vs Forest Type")
plot_rv_forest(winter_vpd_mean_daily, "min_residuals_log", "Winter Min VPD (Log) - Residuals vs Forest Type")


# Compare  Absolute Height Models --------------------------------------------------
## AIC Comparisons ---------------------------------------------------------

# Model specification table
model_specs <- tribble(
  ~model_name,                              ~response,                        ~data,
  "summer_mean_daily_max_temp",            "mean_daily_max_95",             "summer_daily_temp",
  "summer_mean_daily_min_temp",            "mean_daily_min_05",             "summer_daily_temp",
  "winter_mean_daily_max_temp",            "mean_daily_max_95",             "winter_daily_temp",
  "winter_mean_daily_min_temp",            "mean_daily_min_05",             "winter_daily_temp",
  
  "summer_mean_daily_max_vpd",             "mean_daily_max_95_vpd",         "summer_vpd_mean_daily",
  "summer_mean_daily_min_vpd",             "mean_daily_min_05_vpd",         "summer_vpd_mean_daily",
  "winter_mean_daily_max_vpd",             "mean_daily_max_95_vpd",         "winter_vpd_mean_daily",
  "winter_mean_daily_min_vpd",             "mean_daily_min_05_vpd",         "winter_vpd_mean_daily",
  
  "summer_mean_daily_warming_rate",        "mean_daily_warming_rate",       "summer_warming_cooling_mean_daily",
  "summer_mean_daily_cooling_rate",        "mean_daily_cooling_rate",       "summer_warming_cooling_mean_daily",
  "winter_mean_daily_warming_rate",        "mean_daily_warming_rate",       "winter_warming_cooling_mean_daily",
  "winter_mean_daily_cooling_rate",        "mean_daily_cooling_rate",       "winter_warming_cooling_mean_daily",
  
  "summer_mean_daily_above_90",            "mean_daily_hours_above_90",     "summer_cumulative_hours_mean_daily",
  "summer_mean_daily_below_10",            "mean_daily_hours_below_10",     "summer_cumulative_hours_mean_daily",
  "winter_mean_daily_above_90",            "mean_daily_hours_above_90",     "winter_cumulative_hours_mean_daily",
  "winter_mean_daily_below_10",            "mean_daily_hours_below_10",     "winter_cumulative_hours_mean_daily"
)

# Fit null / linear / polynomial / logarithmic models and compare via AICc
fit_and_compare <- function(model_name, response, data_name) {
  data_df <- get(data_name)
  
  vars_needed <- c(response, "height_m", "forest_type", "pair_id", "tree", "height_int")
  data_df <- data_df %>% drop_na(any_of(vars_needed))
  
  model_null <- lme(fixed = as.formula(paste(response, "~ 1")),
                    random = ~ 1 | pair_id/tree,
                    correlation = corAR1(form = ~ height_int | pair_id/tree),
                    data = data_df)
  
  model_linear <- lme(fixed = as.formula(paste(response, "~ height_m * forest_type")),
                      random = ~ 1 | pair_id/tree,
                      correlation = corAR1(form = ~ height_int | pair_id/tree),
                      data = data_df)
  
  model_poly <- lme(fixed = as.formula(paste(response, "~ poly(height_m, 2) * forest_type")),
                    random = ~ 1 | pair_id/tree,
                    correlation = corAR1(form = ~ height_int | pair_id/tree),
                    data = data_df)
  
  model_log <- lme(fixed = as.formula(paste(response, "~ log(height_m) * forest_type")),
                   random = ~ 1 | pair_id/tree,
                   correlation = corAR1(form = ~ height_int | pair_id/tree),
                   data = data_df)
  
  # AIC values
  aic_null   <- AIC(model_null)
  aic_linear <- AIC(model_linear)
  aic_poly   <- AIC(model_poly)
  aic_log    <- AIC(model_log)
  
  # Effective sample size (n) and number of parameters (k)
  n <- nobs(model_null)  # assuming all models have same number of obs
  k_null   <- length(fixef(model_null)) + 1
  k_linear <- length(fixef(model_linear)) + 1
  k_poly   <- length(fixef(model_poly)) + 1
  k_log    <- length(fixef(model_log)) + 1
  
  # Manual AICc calculation
  aicc <- function(aic, k, n) {
    aic + (2 * k * (k + 1)) / (n - k - 1)
  }
  
  aicc_null   <- aicc(aic_null, k_null, n)
  aicc_linear <- aicc(aic_linear, k_linear, n)
  aicc_poly   <- aicc(aic_poly, k_poly, n)
  aicc_log    <- aicc(aic_log, k_log, n)
  
  best_model_name <- c("Null", "Linear", "Polynomial", "Logarithmic")[
    which.min(c(aicc_null, aicc_linear, aicc_poly, aicc_log))
  ]
  
  # Partial F-test: linear vs poly only (these two are nested).
  # Linear vs. log are NOT nested (different transforms of height_m), so a
  # partial F-test isn't valid there — AICc / delta-AICc is the comparison
  # tool used for linear vs. log instead.
  f_test_poly <- anova(model_linear, model_poly)
  f_val_poly  <- f_test_poly$F[2]
  p_val_poly  <- f_test_poly$"p-value"[2]
  
  tibble(
    model_name = model_name,
    response = response,
    data = data_name,
    null_AICc = aicc_null,
    linear_AICc = aicc_linear,
    poly_AICc = aicc_poly,
    log_AICc = aicc_log,
    best_model = best_model_name,
    delta_AICc_poly_vs_linear = linear_AICc - poly_AICc,
    delta_AICc_log_vs_linear = linear_AICc - aicc_log,
    delta_AICc_linear_vs_null = null_AICc - linear_AICc,
    f_value_poly_vs_linear = f_val_poly,
    partial_f_p_value_poly_vs_linear = p_val_poly
  )
}

# Apply AICc function to all model specs
aic_results <- pmap_dfr(model_specs, fit_and_compare)

aic_results_clean <- aic_results %>%
  mutate(
    model_name = paste(response, data, sep = "_"),
    Season = case_when(
      str_detect(model_name, "summer") ~ "Summer",
      str_detect(model_name, "winter") ~ "Winter",
      TRUE ~ model_name
    ),
    Model = case_when(
      model_name == "mean_daily_max_95_summer_daily_temp" ~ "Daytime Maximum Temperature",
      model_name == "mean_daily_min_05_summer_daily_temp" ~ "Nighttime Minimum Temperature",
      model_name == "mean_daily_max_95_winter_daily_temp" ~ "Daytime Maximum Temperature",
      model_name == "mean_daily_min_05_winter_daily_temp" ~ "Nighttime Minimum Temperature",
      model_name == "mean_daily_max_95_vpd_summer_vpd_mean_daily" ~ "Daytime Maximum VPD",
      model_name == "mean_daily_min_05_vpd_summer_vpd_mean_daily" ~ "Nighttime Minimum VPD",
      model_name == "mean_daily_max_95_vpd_winter_vpd_mean_daily" ~ "Daytime Maximum VPD",
      model_name == "mean_daily_min_05_vpd_winter_vpd_mean_daily" ~ "Nighttime Minimum VPD",
      model_name == "mean_daily_warming_rate_summer_warming_cooling_mean_daily" ~ "Daytime Warming Rate",
      model_name == "mean_daily_cooling_rate_summer_warming_cooling_mean_daily" ~ "Nighttime Cooling Rate",
      model_name == "mean_daily_warming_rate_winter_warming_cooling_mean_daily" ~ "Daytime Warming Rate",
      model_name == "mean_daily_cooling_rate_winter_warming_cooling_mean_daily" ~ "Nighttime Cooling Rate",
      model_name == "mean_daily_hours_above_90_summer_cumulative_hours_mean_daily" ~ "Hours Hot",
      model_name == "mean_daily_hours_below_10_summer_cumulative_hours_mean_daily" ~ "Hours Cold",
      model_name == "mean_daily_hours_above_90_winter_cumulative_hours_mean_daily" ~ "Hours Hot",
      model_name == "mean_daily_hours_below_10_winter_cumulative_hours_mean_daily" ~ "Hours Cold",
      TRUE ~ NA_character_
    ),
    min_AICc = pmin(null_AICc, linear_AICc, poly_AICc, log_AICc),
    `Δ null` = round(null_AICc - min_AICc, 2),
    `Δ linear` = round(linear_AICc - min_AICc, 2),
    `Δ polynomial` = round(poly_AICc - min_AICc, 2),
    `Δ logarithmic` = round(log_AICc - min_AICc, 2),
    `Null model AICc` = round(null_AICc, 2),
    `Linear model AICc` = round(linear_AICc, 2),
    `Polynomial model AICc` = round(poly_AICc, 2),
    `Logarithmic model AICc` = round(log_AICc, 2)
  ) %>%
  dplyr::select(
    Season, Model,
    `Null model AICc`, `Δ null`,
    `Linear model AICc`, `Δ linear`,
    `Polynomial model AICc`, `Δ polynomial`,
    `Logarithmic model AICc`, `Δ logarithmic`,
    best_model
  )


## Check Partial Residuals For Cases Where Polynomial vs Logarithmic Is Better Fit --------------

best_fit_cases <- aic_results %>%
  filter(best_model %in% c("Polynomial", "Logarithmic"))

for (i in 1:nrow(best_fit_cases)) {
  model_name <- best_fit_cases$model_name[i]
  response   <- best_fit_cases$response[i]
  data_name  <- best_fit_cases$data[i]
  best       <- best_fit_cases$best_model[i]
  
  data_df <- get(data_name)
  
  linear_model <- lme(
    fixed = as.formula(paste(response, "~ height_m * forest_type")),
    random = ~ 1 | pair_id/tree,
    correlation = corAR1(form = ~ height_int | pair_id/tree),
    data = data_df
  )
  
  residuals <- resid(linear_model)
  height_m_effect <- fixef(linear_model)["height_m"]
  partial_residuals <- residuals + height_m_effect * data_df$height_m
  
  plot <- ggplot(data_df, aes(x = height_m, y = partial_residuals)) +
    geom_point(alpha = 0.5, color = green) +
    geom_smooth(
      method = "lm",
      formula = if (best == "Logarithmic") y ~ log(x) else y ~ x + I(x^2),
      color = blue, size = 1
    ) +
    labs(title = paste("Partial Residuals and Model Fit for", model_name, "-", best),
         x = "Height (m)", y = "Partial Residuals") +
    theme_minimal()
  
  print(plot)
}


## Linear vs Polynomial vs Logarithmic with LOESS -----------------------------------------

# List of dataframes and their corresponding parameters
dfs <- list(
  summer_daily_temp = c("mean_daily_max_95", "mean_daily_min_05"),
  winter_daily_temp = c("mean_daily_max_95", "mean_daily_min_05"),
  summer_warming_cooling_mean_daily = c("mean_daily_warming_rate", "mean_daily_cooling_rate"),
  winter_warming_cooling_mean_daily = c("mean_daily_warming_rate", "mean_daily_cooling_rate"),
  summer_cumulative_hours_mean_daily = c("mean_daily_hours_above_90", "mean_daily_hours_below_10"),
  winter_cumulative_hours_mean_daily = c("mean_daily_hours_above_90", "mean_daily_hours_below_10"),
  summer_vpd_mean_daily = c("mean_daily_max_95_vpd", "mean_daily_min_05_vpd"),
  winter_vpd_mean_daily = c("mean_daily_max_95_vpd", "mean_daily_min_05_vpd")
)

loess_span <- 1  

facet_plots <- list()

for (df_name in names(dfs)) {
  df <- get(df_name)
  params <- dfs[[df_name]]
  
  long_df <- map_dfr(params, function(param) {
    df %>%
      dplyr::select(height_m, forest_type, !!sym(param)) %>%
      rename(value = !!sym(param)) %>%
      mutate(parameter = param)
  })
  
  long_df_all <- bind_rows(
    long_df %>% mutate(model_type = "Linear"),
    long_df %>% mutate(model_type = "Quadratic"),
    long_df %>% mutate(model_type = "Logarithmic")
  )
  
  facet_plot <- ggplot(long_df_all, aes(x = height_m, y = value, color = forest_type)) +
    geom_point(alpha = 0.3) +
    
    geom_smooth(
      data = filter(long_df_all, model_type == "Linear"),
      method = "lm", formula = y ~ x, se = FALSE, size = 1
    ) +
    geom_smooth(
      data = filter(long_df_all, model_type == "Quadratic"),
      method = "lm", formula = y ~ x + I(x^2), se = FALSE, size = 1
    ) +
    geom_smooth(
      data = filter(long_df_all, model_type == "Logarithmic"),
      method = "lm", formula = y ~ log(x), se = FALSE, size = 1
    ) +
    
    geom_smooth(
      method = "loess", span = loess_span, se = FALSE, size = 1, linetype = "dashed"
    ) +
    
    scale_color_manual(
      values = c("Second Growth" = sg_vir_color, "Old Growth" = og_vir_color)
    ) +
    
    scale_linetype_manual(
      name = "Line Type",
      values = c("Model fit" = "solid", "LOESS smoother" = "dashed")
    ) +
    
    facet_grid(parameter ~ model_type, scales = "free_y") +
    labs(
      title = df_name,
      x = "Height (m)",
      y = "Value",
      color = "Forest Type"
    ) +
    theme_minimal()
  
  facet_plots[[df_name]] <- facet_plot
}

# Print each facet plot
print(facet_plots[["summer_daily_temp"]])
print(facet_plots[["winter_daily_temp"]])
print(facet_plots[["summer_warming_cooling_mean_daily"]])
print(facet_plots[["winter_warming_cooling_mean_daily"]])
print(facet_plots[["summer_cumulative_hours_mean_daily"]])
print(facet_plots[["winter_cumulative_hours_mean_daily"]])
print(facet_plots[["summer_vpd_mean_daily"]])
print(facet_plots[["winter_vpd_mean_daily"]])

# Absolute Height Polynomial Model Summaries ----------------------------------
summary(summer_mean_daily_max_temp_model_poly)
summary(summer_mean_daily_min_temp_model_poly)
summary(winter_mean_daily_max_temp_model_poly)
summary(winter_mean_daily_min_temp_model_poly)

summary(summer_mean_daily_warming_rate_model_poly)
summary(summer_mean_daily_cooling_rate_model_poly)
summary(winter_mean_daily_warming_rate_model_poly)
summary(winter_mean_daily_cooling_rate_model_poly)

summary(summer_mean_daily_above_90_model_poly)
summary(summer_mean_daily_below_10_model_poly)
summary(winter_mean_daily_above_90_model_poly)
summary(winter_mean_daily_below_10_model_poly)

summary(summer_mean_daily_max_vpd_model_poly)
summary(summer_mean_daily_min_vpd_model_poly)
summary(winter_mean_daily_max_vpd_model_poly)
summary(winter_mean_daily_min_vpd_model_poly)


# Estimated Marginal Mean Prediction Plots ------------------------------------
#list models
abs_models_poly <- list(
  summer_mean_daily_max_temp_model_poly,
  summer_mean_daily_min_temp_model_poly,
  winter_mean_daily_max_temp_model_poly,
  winter_mean_daily_min_temp_model_poly,
  summer_mean_daily_max_vpd_model_poly,
  summer_mean_daily_min_vpd_model_poly,
  winter_mean_daily_max_vpd_model_poly,
  winter_mean_daily_min_vpd_model_poly,
  summer_mean_daily_warming_rate_model_poly,
  summer_mean_daily_cooling_rate_model_poly,
  winter_mean_daily_warming_rate_model_poly,
  winter_mean_daily_cooling_rate_model_poly,
  summer_mean_daily_above_90_model_poly,
  summer_mean_daily_below_10_model_poly,
  winter_mean_daily_above_90_model_poly,
  winter_mean_daily_below_10_model_poly
)


abs_model_poly_names <- c(
  "summer_max_temp", "summer_min_temp",
  "winter_max_temp", "winter_min_temp",
  "summer_max_vpd", "summer_min_vpd",
  "winter_max_vpd", "winter_min_vpd",
  "summer_warming_rate", "summer_cooling_rate",
  "winter_warming_rate", "winter_cooling_rate",
  "summer_above_90", "summer_below_10",
  "winter_above_90", "winter_below_10"
)

generate_emmeans_df <- function(model, height_seq = seq(1.5, 95, length.out = 100)) {
  emm <- emmeans(
    object = model,
    specs = ~ forest_type | height_m,
    at = list(height_m = height_seq)
  )
  as.data.frame(emm)
}


# Plot function without back-transform
plot_emmeans <- function(emm_df, raw_data, response_var, title, y_label, max_height_for_second_growth = 45) {
  # Filter heights > 45m for Second Growth in both emm_df and raw_data
  emm_df_filtered <- emm_df %>%
    mutate(height_m = ifelse(forest_type == "Second Growth" & height_m > max_height_for_second_growth, NA, height_m)) %>%
    tidyr::drop_na()
  
  raw_data_filtered <- raw_data %>%
    filter(!(forest_type == "Second Growth" & height_m > max_height_for_second_growth))
  
  ggplot() +
    geom_point(
      data = raw_data_filtered,
      aes_string(x = "height_m", y = response_var, color = "forest_type"),
      alpha = 0.3, size = 1
    ) +
    geom_line(
      data = emm_df_filtered,
      aes(x = height_m, y = emmean, color = forest_type),
      size = 1.2
    ) +
    geom_ribbon(
      data = emm_df_filtered,
      aes(x = height_m, ymin = lower.CL, ymax = upper.CL, fill = forest_type),
      alpha = 0.2, color = NA
    ) +
    scale_color_manual(
      name = "Age Class",  # legend title
      values = c("Old Growth" = og_vir_color, "Second Growth" = sg_vir_color),
      labels = c("Old Growth" = "Old-growth", "Second Growth" = "Second-growth")  # legend labels
    ) +
    scale_fill_manual(
      name = "Age Class",  # legend title
      values = c("Old Growth" = og_vir_color, "Second Growth" = sg_vir_color),
      labels = c("Old Growth" = "Old-growth", "Second Growth" = "Second-growth")  # legend labels
    ) +
    scale_x_continuous(limits = c(0, 90), breaks = seq(0, 90, by = 15)) +
    labs(
      title = title,
      x = "Absolute Height (m)",
      y = y_label
    ) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "bottom",
          axis.text = element_text(color = "black") )
}


## Min and Max Temperature -------------------------------------------------
# list of polynomial models
temp_model_list_poly <- list(
  summer_max  = list(model = summer_mean_daily_max_temp_model_poly, data = summer_daily_temp),
  summer_min  = list(model = summer_mean_daily_min_temp_model_poly, data = summer_daily_temp),
  winter_max  = list(model = winter_mean_daily_max_temp_model_poly, data = winter_daily_temp),
  winter_min  = list(model = winter_mean_daily_min_temp_model_poly, data = winter_daily_temp)
)
# Summer Max
emm_summer_max_poly <- generate_emmeans_df(temp_model_list_poly$summer_max$model)

summer_max_temp_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_max_poly,
  raw_data = temp_model_list_poly$summer_max$data,
  response_var = all.vars(formula(temp_model_list_poly$summer_max$model))[1],
  title = "Maximum Temperature",
  y_label = "DTmax (°C)"
)

print(summer_max_temp_emmeans_plot_poly)


# Summer Min
emm_summer_min_poly <- generate_emmeans_df(temp_model_list_poly$summer_min$model)

summer_min_temp_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_min_poly,
  raw_data = temp_model_list_poly$summer_min$data,
  response_var = all.vars(formula(temp_model_list_poly$summer_min$model))[1],
  title = "Minimum Temperature",
  y_label = "NTMin (°C)"
)
print(summer_min_temp_emmeans_plot_poly)

# Winter Max
emm_winter_max_poly <- generate_emmeans_df(temp_model_list_poly$winter_max$model)

winter_max_temp_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_max_poly,
  raw_data = temp_model_list_poly$winter_max$data,
  response_var = all.vars(formula(temp_model_list_poly$winter_max$model))[1],
  title = "Maximum Temperature",
  y_label = "DTmax (°C)"
)
print(winter_max_temp_emmeans_plot_poly)

# Winter Min
emm_winter_min_poly <- generate_emmeans_df(temp_model_list_poly$winter_min$model)

winter_min_temp_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_min_poly,
  raw_data = temp_model_list_poly$winter_min$data,
  response_var = all.vars(formula(temp_model_list_poly$winter_min$model))[1],
  title = "Minimum Temperature",
  y_label = "NTMin (°C)"
)
print(winter_min_temp_emmeans_plot_poly)

## Warming  and Cooling Rates ----------------------------------------------
#rates_model_list_poly <- list(
rates_model_list_poly <- list(
  summer_wr  = list(model = summer_mean_daily_warming_rate_model_poly, data = summer_warming_cooling_mean_daily),
  summer_cr  = list(model = summer_mean_daily_cooling_rate_model_poly, data = summer_warming_cooling_mean_daily),
  winter_wr  = list(model = winter_mean_daily_warming_rate_model_poly, data = winter_warming_cooling_mean_daily),
  winter_cr  = list(model = winter_mean_daily_cooling_rate_model_poly, data = winter_warming_cooling_mean_daily)
)

# Summer WR
emm_summer_wr_poly <- generate_emmeans_df(rates_model_list_poly$summer_wr$model)

summer_wr_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_wr_poly,
  raw_data = rates_model_list_poly$summer_wr$data,
  response_var = all.vars(formula(rates_model_list_poly$summer_wr$model))[1],
  title = "Warming Rate",
  y_label = "ΔTw (°C/hour)"
)
print(summer_wr_emmeans_plot_poly)

# Summer CR
emm_summer_cr_poly <- generate_emmeans_df(rates_model_list_poly$summer_cr$model)

summer_cr_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_cr_poly,
  raw_data = rates_model_list_poly$summer_cr$data,
  response_var = all.vars(formula(rates_model_list_poly$summer_cr$model))[1],
  title = "Cooling Rate",
  y_label = "ΔTc (°C/hour)"
)
print(summer_cr_emmeans_plot_poly)

# Winter WR
emm_winter_wr_poly <- generate_emmeans_df(rates_model_list_poly$winter_wr$model)

winter_wr_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_wr_poly,
  raw_data = rates_model_list_poly$winter_wr$data,
  response_var = all.vars(formula(rates_model_list_poly$winter_wr$model))[1],
  title = "Warming Rate",
  y_label = "ΔTw (°C/hour)"
)
print(winter_wr_emmeans_plot_poly)

# Winter CR
emm_winter_cr_poly <- generate_emmeans_df(rates_model_list_poly$winter_cr$model)

winter_cr_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_cr_poly,
  raw_data = rates_model_list_poly$winter_cr$data,
  response_var = all.vars(formula(rates_model_list_poly$winter_cr$model))[1],
  title = "Cooling Rate",
  y_label = "ΔTc (°C/hour)"
)
print(winter_cr_emmeans_plot_poly)

## Cumulative Hours ------------------------------------------------------------

cumulative_hours_model_list_poly <- list(
  summer_above_90  = list(model = summer_mean_daily_above_90_model_poly, data = summer_cumulative_hours_mean_daily),
  summer_below_10  = list(model = summer_mean_daily_below_10_model_poly, data = summer_cumulative_hours_mean_daily),
  winter_above_90  = list(model = winter_mean_daily_above_90_model_poly, data = winter_cumulative_hours_mean_daily),
  winter_below_10  = list(model = winter_mean_daily_below_10_model_poly, data = winter_cumulative_hours_mean_daily)
)
# Summer Above 90
emm_summer_above_90_poly <- generate_emmeans_df(cumulative_hours_model_list_poly$summer_above_90$model)

summer_above_90_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_above_90_poly,
  raw_data = cumulative_hours_model_list_poly$summer_above_90$data,
  response_var = all.vars(formula(cumulative_hours_model_list_poly$summer_above_90$model))[1],
  title = "Hours Hot",
  y_label = "H > 90% (hrs/day)"
)
print(summer_above_90_emmeans_plot_poly)


# Summer Below 10
emm_summer_below_10_poly <- generate_emmeans_df(cumulative_hours_model_list_poly$summer_below_10$model)

summer_below_10_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_below_10_poly,
  raw_data = cumulative_hours_model_list_poly$summer_below_10$data,
  response_var = all.vars(formula(cumulative_hours_model_list_poly$summer_below_10$model))[1],
  title = "Hours Cold",
  y_label = "H < 10% (hrs/day)"
)
print(summer_below_10_emmeans_plot_poly)


# Winter Above 90
emm_winter_above_90_poly <- generate_emmeans_df(cumulative_hours_model_list_poly$winter_above_90$model)

winter_above_90_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_above_90_poly,
  raw_data = cumulative_hours_model_list_poly$winter_above_90$data,
  response_var = all.vars(formula(cumulative_hours_model_list_poly$winter_above_90$model))[1],
  title = "Hours Hot",
  y_label = "H > 90% (hrs/day)"
)
print(winter_above_90_emmeans_plot_poly)


# Winter Below 10
emm_winter_below_10_poly <- generate_emmeans_df(cumulative_hours_model_list_poly$winter_below_10$model)

winter_below_10_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_below_10_poly,
  raw_data = cumulative_hours_model_list_poly$winter_below_10$data,
  response_var = all.vars(formula(cumulative_hours_model_list_poly$winter_below_10$model))[1],
  title = "Hours Cold",
  y_label = "H < 10% (hrs/day)"
)
print(winter_below_10_emmeans_plot_poly)


## Min and Max VPD ------------------------------------------------------------
vpd_model_list_poly <- list(
  summer_max_vpd  = list(model = summer_mean_daily_max_vpd_model_poly, data = summer_vpd_mean_daily),
  summer_min_vpd  = list(model = summer_mean_daily_min_vpd_model_poly, data = summer_vpd_mean_daily),
  winter_max_vpd  = list(model = winter_mean_daily_max_vpd_model_poly, data = winter_vpd_mean_daily),
  winter_min_vpd  = list(model = winter_mean_daily_min_vpd_model_poly, data = winter_vpd_mean_daily)
)
# Summer Max VPD
emm_summer_max_vpd_poly <- generate_emmeans_df(vpd_model_list_poly$summer_max_vpd$model)

summer_max_vpd_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_max_vpd_poly,
  raw_data = vpd_model_list_poly$summer_max_vpd$data,
  response_var = all.vars(formula(vpd_model_list_poly$summer_max_vpd$model))[1],
  title = "Maximum VPD",
  y_label = "VPDmax (kPa)"
)
print(summer_max_vpd_emmeans_plot_poly)

# Summer Min VPD
emm_summer_min_vpd_poly <- generate_emmeans_df(vpd_model_list_poly$summer_min_vpd$model)

summer_min_vpd_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_summer_min_vpd_poly,
  raw_data = vpd_model_list_poly$summer_min_vpd$data,
  response_var = all.vars(formula(vpd_model_list_poly$summer_min_vpd$model))[1],
  title = "Minimum VPD",
  y_label = "VPDmin (kPa)"
)
print(summer_min_vpd_emmeans_plot_poly)

# Winter Max VPD
emm_winter_max_vpd_poly <- generate_emmeans_df(vpd_model_list_poly$winter_max_vpd$model)

winter_max_vpd_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_max_vpd_poly,
  raw_data = vpd_model_list_poly$winter_max_vpd$data,
  response_var = all.vars(formula(vpd_model_list_poly$winter_max_vpd$model))[1],
  title = "Maximum VPD",
  y_label = "VPDmax (kPa)"
)
print(winter_max_vpd_emmeans_plot_poly)


# Winter Min VPD
emm_winter_min_vpd_poly <- generate_emmeans_df(vpd_model_list_poly$winter_min_vpd$model)

winter_min_vpd_emmeans_plot_poly <- plot_emmeans(
  emm_df = emm_winter_min_vpd_poly,
  raw_data = vpd_model_list_poly$winter_min_vpd$data,
  response_var = all.vars(formula(vpd_model_list_poly$winter_min_vpd$model))[1],
  title = "Minimum VPD",
  y_label = "VPDmin (kPa)"
)
print(winter_min_vpd_emmeans_plot_poly)


# Adjust the size of axis titles, axis text, and plot titles for the _plot_poly emmeans plots
# Define custom theme
theme_emmeans <- theme(
  axis.title = element_text(size = 8), 
  axis.text = element_text(size = 7),
  plot.title = element_text(size = 9),
  aspect.ratio = 1  # 1 = square panel
)

summer_max_temp_emmeans_plot_poly <- summer_max_temp_emmeans_plot_poly + theme_emmeans
summer_min_temp_emmeans_plot_poly <- summer_min_temp_emmeans_plot_poly + theme_emmeans
winter_max_temp_emmeans_plot_poly <- winter_max_temp_emmeans_plot_poly + theme_emmeans
winter_min_temp_emmeans_plot_poly <- winter_min_temp_emmeans_plot_poly + theme_emmeans

summer_max_vpd_emmeans_plot_poly <- summer_max_vpd_emmeans_plot_poly + theme_emmeans
summer_min_vpd_emmeans_plot_poly <- summer_min_vpd_emmeans_plot_poly + theme_emmeans
winter_max_vpd_emmeans_plot_poly <- winter_max_vpd_emmeans_plot_poly + theme_emmeans
winter_min_vpd_emmeans_plot_poly <- winter_min_vpd_emmeans_plot_poly + theme_emmeans

summer_wr_emmeans_plot_poly <- summer_wr_emmeans_plot_poly + theme_emmeans
summer_cr_emmeans_plot_poly <- summer_cr_emmeans_plot_poly + theme_emmeans
winter_wr_emmeans_plot_poly <- winter_wr_emmeans_plot_poly + theme_emmeans
winter_cr_emmeans_plot_poly <- winter_cr_emmeans_plot_poly + theme_emmeans

summer_above_90_emmeans_plot_poly <- summer_above_90_emmeans_plot_poly + theme_emmeans
summer_below_10_emmeans_plot_poly <- summer_below_10_emmeans_plot_poly + theme_emmeans
winter_above_90_emmeans_plot_poly <- winter_above_90_emmeans_plot_poly + theme_emmeans
winter_below_10_emmeans_plot_poly <- winter_below_10_emmeans_plot_poly + theme_emmeans


#adjust plot tick for y axis so aligned
#temp
summer_max_temp_emmeans_plot_poly <- summer_max_temp_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 1))

#vpd
winter_min_vpd_emmeans_plot_poly <- winter_min_vpd_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01))

#rates
winter_cr_emmeans_plot_poly <- winter_cr_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.2))

#hours
summer_above_90_emmeans_plot_poly <- summer_above_90_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

summer_below_10_emmeans_plot_poly <- summer_below_10_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

winter_above_90_emmeans_plot_poly <- winter_above_90_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

winter_below_10_emmeans_plot_poly <- winter_below_10_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

em_abs_poly_plots <- list(
  summer_max_temp_emmeans_plot_poly,
  summer_min_temp_emmeans_plot_poly,
  winter_max_temp_emmeans_plot_poly,
  winter_min_temp_emmeans_plot_poly,
  summer_max_vpd_emmeans_plot_poly,
  summer_min_vpd_emmeans_plot_poly,
  winter_max_vpd_emmeans_plot_poly,
  winter_min_vpd_emmeans_plot_poly,
  summer_wr_emmeans_plot_poly,
  summer_cr_emmeans_plot_poly,
  winter_wr_emmeans_plot_poly,
  winter_cr_emmeans_plot_poly,
  summer_above_90_emmeans_plot_poly,
  summer_below_10_emmeans_plot_poly,
  winter_above_90_emmeans_plot_poly,
  winter_below_10_emmeans_plot_poly
)

#custom theme
theme_emmeans <- theme_minimal() +
  theme(
    text = element_text(color = "black"),                   # base color for all text
    axis.title = element_text(size = 11),    # axis titles slightly bigger and bold
    axis.text  = element_text(size = 10, color = "black"),                   # axis tick labels
    strip.text = element_text(size = 11),    # facet labels
    plot.title = element_text(size = 12, hjust = 0.5),   # main plot title
    plot.subtitle = element_text(size = 12, hjust = 0.5),  # subtitle
    legend.title = element_text(size = 11),  # legend title
    legend.text  = element_text(size = 10),                # legend labels
    legend.position = "bottom",                            # place legend below combined plot
    panel.grid.major = element_line(color = "grey80"),     # optional: nicer grid lines
    panel.grid.minor = element_line(color = "grey90")      # optional: finer grid lines
  )


em_abs_poly_plots <- lapply(em_abs_poly_plots, function(p) {
  p + 
    theme_emmeans
})

remove_x_axis <- function(p) {
  p + theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )
}

em_abs_poly_plots[1:12] <- lapply(em_abs_poly_plots[1:12], remove_x_axis)

em_abs_poly_plots <- wrap_plots(em_abs_poly_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

em_abs_poly_plots

column_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 2, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    annotate("text", x = 3, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 4, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    coord_cartesian(xlim = c(0.65, 4.35), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

group_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1.5, y = 1, label = "Summer", size = 6, fontface = "bold") +
    annotate("text", x = 3.5, y = 1, label = "Winter", size = 6, fontface = "bold") +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)


final_emmeans_abs_poly_plot <-
  group_titles /
  column_titles /
  em_abs_poly_plots/
  plot_layout(heights = c(0.025, 0.03, 1)) 

final_emmeans_abs_poly_plot

#Absolute height: OG vs SG contrast at 0m (both) and each type's own top (45 SG / 90 OG)
get_realized_diff <- function(model, og_height, sg_height) {
  
  emm_og <- emmeans(model, specs = ~ forest_type, at = list(height_m = og_height, forest_type = "Old Growth"))
  emm_sg <- emmeans(model, specs = ~ forest_type, at = list(height_m = sg_height, forest_type = "Second Growth"))
  
  # Combine into one emmGrid so contrast() can properly account for covariance
  emm_combined <- rbind(emm_og, emm_sg)
  
  contrast(emm_combined, method = "revpairwise") %>%
    confint() %>%
    as.data.frame()
}

abs_diffs <- lapply(seq_along(abs_models_poly), function(i) {
  bind_rows(
    get_realized_diff(abs_models_poly[[i]], og_height = 0,  sg_height = 0)  %>% mutate(comparison = "Ground (0m)"),
    get_realized_diff(abs_models_poly[[i]], og_height = 90, sg_height = 45) %>% mutate(comparison = "Top (45m vs 90m)")
  ) %>%
    mutate(model = abs_model_poly_names[i])
}) %>%
  bind_rows()

# Add descriptive Model and Season columns, matching the naming convention
# used in the inflection and extremes tables
model_name_lookup <- c(
  summer_max_temp = "Daytime Maximum Temperature",
  summer_min_temp = "Nighttime Minimum Temperature",
  winter_max_temp = "Daytime Maximum Temperature",
  winter_min_temp = "Nighttime Minimum Temperature",
  summer_max_vpd = "Daytime Maximum VPD",
  summer_min_vpd = "Nighttime Minimum VPD",
  winter_max_vpd = "Daytime Maximum VPD",
  winter_min_vpd = "Nighttime Minimum VPD",
  summer_warming_rate = "Daytime Warming Rate",
  summer_cooling_rate = "Nighttime Cooling Rate",
  winter_warming_rate = "Daytime Warming Rate",
  winter_cooling_rate = "Nighttime Cooling Rate",
  summer_above_90 = "Hours Hot",
  summer_below_10 = "Hours Cold",
  winter_above_90 = "Hours Hot",
  winter_below_10 = "Hours Cold"
)

abs_diffs <- abs_diffs %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = dplyr::recode(model, !!!model_name_lookup),
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    ),
    across(c(estimate, SE, lower.CL, upper.CL), ~ round(.x, 3))
  ) %>%
  dplyr::select(
    Season, Model,
    Comparison = comparison,
    Contrast = contrast,
    Estimate = estimate,
    SE = SE,
    df = df,
    `Lower CI` = lower.CL,
    `Upper CI` = upper.CL
  ) %>%
  arrange(Model, Season, Comparison)

abs_diffs

## Second-growth Curvature -------------------------------
# Relevel forest_type so Second Growth becomes the reference level —
# this makes "Absolute height (linear/quadratic term)" mean SG's own slope,
# with its own real SE and p-value, exactly like Old Growth gets by default.

# Define a named vector to map old model names to new descriptive names
model_name_lookup <- c(
  summer_max_temp = "Daytime Maximum Temperature",
  summer_min_temp = "Nighttime Minimum Temperature",
  winter_max_temp = "Daytime Maximum Temperature",
  winter_min_temp = "Nighttime Minimum Temperature",
  summer_max_vpd = "Daytime Maximum VPD",
  summer_min_vpd = "Nighttime Minimum VPD",
  winter_max_vpd = "Daytime Maximum VPD",
  winter_min_vpd = "Nighttime Minimum VPD",
  summer_warming_rate = "Daytime Warming Rate",
  summer_cooling_rate = "Nighttime Cooling Rate",
  winter_warming_rate = "Daytime Warming Rate",
  winter_cooling_rate = "Nighttime Cooling Rate",
  summer_above_90 = "Hours Hot",
  summer_below_10 = "Hours Cold",
  winter_above_90 = "Hours Hot",
  winter_below_10 = "Hours Cold"
)


relevel_sg <- function(model) {
  update(model, data = model$data %>% mutate(forest_type = relevel(forest_type, ref = "Second Growth")))
}

abs_models_poly_sg_ref <- lapply(abs_models_poly, relevel_sg)

get_sg_curvature_row <- function(model, name) {
  s <- summary(model)$tTable %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(term %in% c("poly(height_m, 2, raw = TRUE)1", "poly(height_m, 2, raw = TRUE)2"))
  s$model <- name
  s
}

sg_curvature <- purrr::map2_dfr(abs_models_poly_sg_ref, abs_model_poly_names, get_sg_curvature_row)

sg_curvature <- sg_curvature %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = dplyr::recode(model, !!!model_name_lookup),
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    ),
    Effect = dplyr::recode(term,
                           "poly(height_m, 2, raw = TRUE)1" = "Absolute height (linear term)",
                           "poly(height_m, 2, raw = TRUE)2" = "Absolute height (quadratic term)"
    ),
    across(c(Value, Std.Error, `t-value`, `p-value`), ~ round(.x, 5))
  ) %>%
  dplyr::select(
    Season, Model, Effect,
    Estimate = Value,
    SE = Std.Error,
    `t-stat` = `t-value`,
    DF,
    `p-value`
  ) %>%
  arrange(Model, Season, Effect)


# Absolute Height Maximum Values (Inflection and Extremes)  ----------------------------------
# Define a function to extract inflection information
get_inflection <- function(model,
                           og_range = c(0, 90),
                           sg_range = c(0, 45)) {
  coefs <- fixef(model)
  vc <- vcov(model)
  
  # Helper to safely extract coefficients by name
  get_coef <- function(name) if (name %in% names(coefs)) coefs[[name]] else NA
  
  # Extract relevant coefficients
  b0 <- get_coef("(Intercept)")
  b1 <- get_coef("poly(height_m, 2, raw = TRUE)1")
  b2 <- get_coef("poly(height_m, 2, raw = TRUE)2")
  b1_sg <- get_coef("poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth")
  b2_sg <- get_coef("poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth")
  b_sg_int <- get_coef("forest_typeSecond Growth")
  
  # Check if quadratic term is valid
  is_quadratic <- !is.na(b2) && b2 != 0
  
  # Function to calculate inflection info for a forest type
  get_inflection_info <- function(forest, b1_curr, b2_curr, b_int = 0, valid_range) {
    if (!is_quadratic || is.na(b2_curr) || b2_curr == 0) {
      return(list(height = NA, value = NA, ci_h = c(NA, NA), ci_val = c(NA, NA)))
    }
    
    infl_pt <- -b1_curr / (2 * b2_curr)
    
    # Check if inflection point lies within the valid range
    if (is.na(infl_pt) || infl_pt < valid_range[1] || infl_pt > valid_range[2]) {
      return(list(height = NA, value = NA, ci_h = c(NA, NA), ci_val = c(NA, NA)))
    }
    
    # Calculate gradient vector for inflection height SE
    grad <- numeric(length(coefs))
    names(grad) <- names(coefs)
    grad["poly(height_m, 2, raw = TRUE)1"] <- -1 / (2 * b2_curr)
    grad["poly(height_m, 2, raw = TRUE)2"] <- b1_curr / (2 * b2_curr^2)
    
    if (forest == "Second Growth") {
      grad["poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth"] <- -1 / (2 * b2_curr)
      grad["poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"] <- b1_curr / (2 * b2_curr^2)
    }
    
    # Only keep gradient elements that are in vcov matrix
    grad <- grad[names(grad) %in% rownames(vc)]
    vc_sub <- vc[names(grad), names(grad), drop = FALSE]
    se_h <- sqrt(t(grad) %*% vc_sub %*% grad)
    ci_h <- c(infl_pt - 1.96 * se_h, infl_pt + 1.96 * se_h)
    
    # Calculate predicted value at inflection point
    value <- b0 + b_int + b1_curr * infl_pt + b2_curr * infl_pt^2
    
    # Gradient vector for predicted value SE
    grad_val <- numeric(length(coefs))
    names(grad_val) <- names(coefs)
    grad_val["(Intercept)"] <- 1
    if (forest == "Second Growth") grad_val["forest_typeSecond Growth"] <- 1
    grad_val["poly(height_m, 2, raw = TRUE)1"] <- infl_pt
    grad_val["poly(height_m, 2, raw = TRUE)2"] <- infl_pt^2
    if (forest == "Second Growth") {
      grad_val["poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth"] <- infl_pt
      grad_val["poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"] <- infl_pt^2
    }
    
    grad_val <- grad_val[names(grad_val) %in% rownames(vc)]
    vc_val <- vc[names(grad_val), names(grad_val), drop = FALSE]
    se_val <- sqrt(t(grad_val) %*% vc_val %*% grad_val)
    ci_val <- c(value - 1.96 * se_val, value + 1.96 * se_val)
    
    list(height = infl_pt, value = value, ci_h = ci_h, ci_val = ci_val)
  }
  
  # Calculate inflection info for Old Growth
  res_og <- get_inflection_info("Old Growth", b1, b2, b_int = 0, valid_range = og_range)
  
  # Calculate inflection info for Second Growth
  res_sg <- get_inflection_info("Second Growth", b1 + b1_sg, b2 + b2_sg, b_int = b_sg_int, valid_range = sg_range)
  
  # Return results as data frame
  data.frame(
    forest_type = c("Old Growth", "Second Growth"),
    inflection_height = c(res_og$height, res_sg$height),
    predicted_value = c(res_og$value, res_sg$value),
    ci_inflection_lower = c(res_og$ci_h[1], res_sg$ci_h[1]),
    ci_inflection_upper = c(res_og$ci_h[2], res_sg$ci_h[2]),
    ci_value_lower = c(res_og$ci_val[1], res_sg$ci_val[1]),
    ci_value_upper = c(res_og$ci_val[2], res_sg$ci_val[2])
  )
}

# Apply the function to each model in abs_models_poly
results_list <- lapply(abs_models_poly, get_inflection)

# Add model names to each element
for (i in seq_along(results_list)) {
  results_list[[i]]$model_name <- abs_model_poly_names[i]
}

# Combine all results into one data frame
results_inflection <- do.call(rbind, results_list)

# Format Inflection Height with confidence intervals (skip if NA)
results_inflection$`Inflection Height (m)` <- ifelse(
  is.na(results_inflection$inflection_height),
  NA,
  sprintf("%.2f (%.2f–%.2f)",
          results_inflection$inflection_height,
          results_inflection$ci_inflection_lower,
          results_inflection$ci_inflection_upper)
)

# Format Predicted Value at Inflection with confidence intervals (skip if NA)
results_inflection$`Predicted Value at Inflection` <- ifelse(
  is.na(results_inflection$predicted_value),
  NA,
  sprintf("%.2f (%.2f–%.2f)",
          results_inflection$predicted_value,
          results_inflection$ci_value_lower,
          results_inflection$ci_value_upper)
)

# Optional: reorder columns nicely
results_inflection <- results_inflection[, c("model_name", "forest_type",
                                             "Inflection Height (m)",
                                             "Predicted Value at Inflection")]

names(results_inflection) <- c("Model", "Age class", 
                               "Inflection height (m)", 
                               "Predicted microclimate value at inflection (CI)")

#drop NAs for cleaner table
# Drop rows where inflection or predicted value is NA
results_inflection <- results_inflection[complete.cases(results_inflection), ]


# First extract Season from the original Model column (before renaming)
stand_type_lookup <- c(
  "Old Growth" = "Old-growth",
  "Second Growth" = "Second-growth"
)

results_inflection <- results_inflection %>%
  mutate(
    Season = case_when(
      str_starts(Model, "summer_") ~ "Summer",
      str_starts(Model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    `Age class` = as.character(`Age class`),
    `Age class` = dplyr::recode(`Age class`, !!!stand_type_lookup),
    Model = dplyr::recode(Model, !!!model_name_lookup),
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    )
  ) %>%
  dplyr::select(
    Season,
    Model,
    `Age class`,
    `Inflection height (m)`,
    `Predicted microclimate value at inflection (CI)`
  ) %>%
  arrange(Model, Season)

#get extrema
get_extrema <- function(model, og_range = c(0, 90), sg_range = c(0, 45), n_points = 1000) {
  coefs <- fixef(model)
  vc <- vcov(model)
  
  # Extract coefficients
  b0 <- coefs["(Intercept)"]
  b1 <- coefs["poly(height_m, 2, raw = TRUE)1"]
  b2 <- if ("poly(height_m, 2, raw = TRUE)2" %in% names(coefs)) coefs["poly(height_m, 2, raw = TRUE)2"] else 0
  
  b1_sg <- coefs["poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth"]
  b2_sg <- if ("poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth" %in% names(coefs)) coefs["poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"] else 0
  b_sg_int <- coefs["forest_typeSecond Growth"]
  
  # Prediction function
  predict_val <- function(h, intercept, b1, b2) {
    intercept + b1 * h + b2 * h^2
  }
  
  ## OLD GROWTH
  height_seq_og <- seq(og_range[1], og_range[2], length.out = n_points)
  preds_og <- predict_val(height_seq_og, b0, b1, b2)
  max_idx_og <- which.max(preds_og)
  min_idx_og <- which.min(preds_og)
  max_height_og <- height_seq_og[max_idx_og]
  min_height_og <- height_seq_og[min_idx_og]
  max_value_og <- preds_og[max_idx_og]
  min_value_og <- preds_og[min_idx_og]
  
  # CI for OG max and min using delta method
  make_ci <- function(h, b0, b1, b2, vc) {
    grad <- c(1, h, h^2)
    names(grad) <- c("(Intercept)", "poly(height_m, 2, raw = TRUE)1", "poly(height_m, 2, raw = TRUE)2")
    grad <- grad[names(grad) %in% rownames(vc)]
    vc_sub <- vc[names(grad), names(grad)]
    se <- sqrt(t(grad) %*% vc_sub %*% grad)
    c(pred = sum(grad * coefs[names(grad)]),
      lower = sum(grad * coefs[names(grad)]) - 1.96 * se,
      upper = sum(grad * coefs[names(grad)]) + 1.96 * se)
  }
  
  ci_max_og <- make_ci(max_height_og, b0, b1, b2, vc)
  ci_min_og <- make_ci(min_height_og, b0, b1, b2, vc)
  
  ## SECOND GROWTH
  b1_sg_tot <- b1 + b1_sg
  b2_sg_tot <- b2 + b2_sg
  height_seq_sg <- seq(sg_range[1], sg_range[2], length.out = n_points)
  preds_sg <- predict_val(height_seq_sg, b0 + b_sg_int, b1_sg_tot, b2_sg_tot)
  max_idx_sg <- which.max(preds_sg)
  min_idx_sg <- which.min(preds_sg)
  max_height_sg <- height_seq_sg[max_idx_sg]
  min_height_sg <- height_seq_sg[min_idx_sg]
  max_value_sg <- preds_sg[max_idx_sg]
  min_value_sg <- preds_sg[min_idx_sg]
  
  make_ci_sg <- function(h) {
    grad <- numeric(length(coefs))
    names(grad) <- names(coefs)
    grad["(Intercept)"] <- 1
    grad["forest_typeSecond Growth"] <- 1
    grad["poly(height_m, 2, raw = TRUE)1"] <- h
    grad["poly(height_m, 2, raw = TRUE)2"] <- h^2
    grad["poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth"] <- h
    grad["poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"] <- h^2
    grad <- grad[names(grad) %in% rownames(vc)]
    vc_sub <- vc[names(grad), names(grad)]
    se <- sqrt(t(grad) %*% vc_sub %*% grad)
    pred <- sum(grad * coefs[names(grad)])
    c(pred = pred, lower = pred - 1.96 * se, upper = pred + 1.96 * se)
  }
  
  ci_max_sg <- make_ci_sg(max_height_sg)
  ci_min_sg <- make_ci_sg(min_height_sg)
  
  #delta method
  make_mean_ci <- function(heights, preds, is_sg = FALSE) {
    grads <- sapply(heights, function(h) {
      g <- numeric(length(coefs))
      names(g) <- names(coefs)
      g["(Intercept)"] <- 1
      g["poly(height_m, 2, raw = TRUE)1"] <- h
      g["poly(height_m, 2, raw = TRUE)2"] <- h^2
      if (is_sg) {
        g["forest_typeSecond Growth"] <- 1
        g["poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth"] <- h
        g["poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"] <- h^2
      }
      g
    })
    grad_mean <- rowMeans(grads)
    grad_mean <- grad_mean[names(grad_mean) %in% rownames(vc)]
    vc_sub <- vc[names(grad_mean), names(grad_mean)]
    se <- sqrt(t(grad_mean) %*% vc_sub %*% grad_mean)
    pred <- mean(preds)
    c(pred = pred, lower = pred - 1.96 * se, upper = pred + 1.96 * se)
  }
  
  mean_og <- make_mean_ci(height_seq_og, preds_og, is_sg = FALSE)
  mean_sg <- make_mean_ci(height_seq_sg, preds_sg, is_sg = TRUE)
  
  #output
  output <- data.frame(
    forest_type = c("Old Growth", "Old Growth", "Second Growth", "Second Growth", "Old Growth", "Second Growth"),
    extremum = c("Maximum", "Minimum", "Maximum", "Minimum", "Mean", "Mean"),
    height = c(max_height_og, min_height_og, max_height_sg, min_height_sg, NA, NA),
    value = c(max_value_og, min_value_og, max_value_sg, min_value_sg, mean_og["pred"], mean_sg["pred"]),
    ci_lower = c(ci_max_og["lower"], ci_min_og["lower"], ci_max_sg["lower"], ci_min_sg["lower"], mean_og["lower"], mean_sg["lower"]),
    ci_upper = c(ci_max_og["upper"], ci_min_og["upper"], ci_max_sg["upper"], ci_min_sg["upper"], mean_og["upper"], mean_sg["upper"])
  )
  
  return(output)
}


# Extract and process extrema results
# 1. Extract extrema for all models and add model name
results_extremes <- lapply(seq_along(abs_models_poly), function(i) {
  get_extrema(abs_models_poly[[i]]) %>%
    mutate(model = abs_model_poly_names[i])
}) %>%
  bind_rows()

# 2. Add metadata and units
results_extremes <- results_extremes %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = case_when(
      model == "summer_max_temp"        ~ "Daytime Maximum Temperature",
      model == "summer_min_temp"        ~ "Nighttime Minimum Temperature",
      model == "winter_max_temp"        ~ "Daytime Maximum Temperature",
      model == "winter_min_temp"        ~ "Nighttime Minimum Temperature",
      model == "summer_warming_rate"    ~ "Daytime Warming Rate",
      model == "summer_cooling_rate"    ~ "Nighttime Cooling Rate",
      model == "winter_warming_rate"    ~ "Daytime Warming Rate",
      model == "winter_cooling_rate"    ~ "Nighttime Cooling Rate",
      model == "summer_above_90"        ~ "Hours Hot",
      model == "summer_below_10"        ~ "Hours Cold",
      model == "winter_above_90"        ~ "Hours Hot",
      model == "winter_below_10"        ~ "Hours Cold",
      model == "summer_max_vpd"         ~ "Daytime Maximum VPD",
      model == "summer_min_vpd"         ~ "Nighttime Minimum VPD",
      model == "winter_max_vpd"         ~ "Daytime Maximum VPD",
      model == "winter_min_vpd"         ~ "Nighttime Minimum VPD",
      TRUE ~ model
    ),
    `Age class` = case_when(
      forest_type == "Old Growth"    ~ "Old-growth",
      forest_type == "Second Growth" ~ "Second-growth",
      TRUE ~ forest_type
    ),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ ""
    )
  ) %>% 
  dplyr::select(-forest_type, -model) %>% 
  dplyr::select(Season, Model, `Age class`, extremum, everything()) %>% 
  filter(extremum != "Mean") %>% 
  mutate(
    height = case_when(
      height == 0  ~ "0 (bottom)",
      height == 45 ~ "45 (top)",
      height == 90 ~ "90 (top)",
      TRUE         ~ formatC(round(height, 2), format = "f", digits = 2)
    ),
    # round value and CIs
    value = round(value, 2),
    ci_lower = round(ci_lower, 2),
    ci_upper = round(ci_upper, 2),
    # combine into a single string: "value (lower–upper)"
    value = paste0(
      formatC(value, format = "f", digits = 2),
      " (", 
      formatC(ci_lower, format = "f", digits = 2),
      "–",
      formatC(ci_upper, format = "f", digits = 2),
      ")"
    ),
    # relevel Model factor here
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    )
  ) %>%
  dplyr::select(-ci_lower, -ci_upper) %>% 
  rename(Extreme = extremum,
         `Absolute height at extreme (m)` = height,
         `Predicted value at extreme (CI)` = value
  ) %>% 
  arrange(Season, Model, `Age class`)


# 3. Compute difference between Maximum and Minimum per group

results_extremes_numeric <- results_extremes %>%
  mutate(
    value_num = as.numeric(
      str_extract(`Predicted value at extreme (CI)`, "^-?[0-9\\.]+")
    ),
    ci_lower_num = as.numeric(
      str_extract(`Predicted value at extreme (CI)`, "(?<=\\()\\-?[0-9\\.]+(?=–)")
    ),
    ci_upper_num = as.numeric(
      str_extract(`Predicted value at extreme (CI)`, "(?<=–)\\-?[0-9\\.]+(?=\\))")
    )
  )


results_extremes_diff <- results_extremes_numeric %>%
  group_by(Season, Model, `Age class`) %>%
  summarise(
    diff_value = value_num[Extreme == "Maximum"] - value_num[Extreme == "Minimum"],
    diff_se = sqrt(
      ((ci_upper_num[Extreme == "Maximum"] - value_num[Extreme == "Maximum"]) / 1.96)^2 +
        ((ci_upper_num[Extreme == "Minimum"] - value_num[Extreme == "Minimum"]) / 1.96)^2
    ),
    diff_lower = diff_value - 1.96 * diff_se,
    diff_upper = diff_value + 1.96 * diff_se,
    .groups = "drop"
  )


# 4. Factor for plotting order
facet_labels <- c(
  "Daytime Maximum Temperature" = "Daytime Maximum Temperature (°C)",
  "Nighttime Minimum Temperature" = "Nighttime Minimum Temperature (°C)",
  "Daytime Maximum VPD" = "Daytime Maximum VPD (kPa)",
  "Nighttime Minimum VPD" = "Nighttime Minimum VPD (kPa)",
  "Daytime Warming Rate" = "Daytime Warming Rate (°C/hour)",
  "Nighttime Cooling Rate" = "Nighttime Cooling Rate (°C/hour)",
  "Hours Hot" = "Hours Hot (hours/day)",
  "Hours Cold" = "Hours Cold (hours/day)"
)

results_extremes_diff$Model <- factor(results_extremes_diff$Model, levels = names(facet_labels))

# 5. Plot
extremes_diff_plot <- ggplot(results_extremes_diff, aes(Season, diff_value, color = `Age class`)) +
  geom_point(size = 3, position = position_dodge(width = 0.3)) +
  geom_errorbar(aes(
    ymin = diff_value - 1.96 * diff_se,
    ymax = diff_value + 1.96 * diff_se
  ),
  width = 0.2,
  position = position_dodge(width = 0.3)) +
  facet_wrap(~Model, scales = "free_y", ncol = 2, labeller = as_labeller(facet_labels)) +
  ylab("Differences in predicted extremes") +
  scale_color_manual(values = c("Old-growth" = og_vir_color, "Second-growth" = sg_vir_color)) +
  theme_minimal() +
  theme(strip.text = element_text(size = 11),
        axis.title.y = element_text(size = 11),
        axis.text = element_text(size = 10, color = "black"),
        legend.text = element_text(size = 10, color = "black"),
        legend.position = "bottom")

extremes_diff_plot




results_extremes_diff_table = results_extremes_diff %>% 
  mutate_at(vars(diff_value, diff_lower, diff_upper), ~round(., 2)) %>% 
  rename(`Max - Min` = diff_value,
         `CI High` = diff_upper,
         `CI Low` = diff_lower) %>% 
  mutate(
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate") ~ "°C/hour",
      str_detect(tolower(Model), "vpd") ~ "kPa",
      str_detect(tolower(Model), "hours") ~ "hours/day",
      TRUE ~ ""
    )) %>% 
  dplyr::select(Season, Model, `Age class`, `Max - Min`, `Units`, `CI High`, `CI Low` , -diff_se) %>% 
  mutate(Model = factor(Model, levels = c("Daytime Maximum Temperature", "Nighttime Minimum Temperature", "Daytime Maximum VPD", "Nighttime Minimum VPD",
                                          "Daytime Warming Rate", "Nighttime Cooling Rate", "Hours Hot", "Hours Cold"))) %>%
  arrange(Season, Model)


### Range of Predicted Values -----------------------------------------------
get_height_predictions_emm <- function(
    model,
    forest_ranges = c(`Old Growth` = 90, `Second Growth` = 45),
    n_points = 1000,
    type = "link"
) {
  
  # Old Growth predictions
  emm_og <- emmeans(
    model,
    specs = "height_m",
    at = list(
      height_m = seq(0, forest_ranges["Old Growth"], length.out = n_points),
      forest_type = "Old Growth"
    ),
    type = type
  ) %>%
    as.data.frame() %>%
    mutate(
      Effect = "Old growth",
      Effect_m = height_m,
      Predicted = emmean
    ) %>%
    dplyr::select(Effect, Effect_m, Predicted)
  
  # Second Growth predictions
  emm_sg <- emmeans(
    model,
    specs = "height_m",
    at = list(
      height_m = seq(0, forest_ranges["Second Growth"], length.out = n_points),
      forest_type = "Second Growth"
    ),
    type = type
  ) %>%
    as.data.frame() %>%
    mutate(
      Effect = "Second growth",
      Effect_m = height_m,
      Predicted = emmean
    ) %>%
    dplyr::select(Effect, Effect_m, Predicted)
  
  bind_rows(emm_og, emm_sg)
}

all_height_predictions <- lapply(seq_along(abs_models_poly), function(i) {
  
  df <- get_height_predictions_emm(
    model = abs_models_poly[[i]],
    forest_ranges = c(`Old Growth` = 90, `Second Growth` = 45),
    n_points = 1000,
    type = "link"   # or "response"
  )
  
  df$model <- abs_model_poly_names[i]
  df
}) %>%
  bind_rows() %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = case_when(
      model == "summer_max_temp"        ~ "Daytime Maximum Temperature",
      model == "summer_min_temp"        ~ "Nighttime Minimum Temperature",
      model == "winter_max_temp"        ~ "Daytime Maximum Temperature",
      model == "winter_min_temp"        ~ "Nighttime Minimum Temperature",
      model == "summer_warming_rate"    ~ "Daytime Warming Rate",
      model == "summer_cooling_rate"    ~ "Nighttime Cooling Rate",
      model == "winter_warming_rate"    ~ "Daytime Warming Rate",
      model == "winter_cooling_rate"    ~ "Nighttime Cooling Rate",
      model == "summer_above_90"        ~ "Cumulative Hours Hot",
      model == "summer_below_10"        ~ "Cumulative Hours Cold",
      model == "winter_above_90"        ~ "Cumulative Hours Hot",
      model == "winter_below_10"        ~ "Cumulative Hours Cold",
      model == "summer_max_vpd"         ~ "Daytime Maximum VPD",
      model == "summer_min_vpd"         ~ "Nighttime Minimum VPD",
      model == "winter_max_vpd"         ~ "Daytime Maximum VPD",
      model == "winter_min_vpd"         ~ "Nighttime Minimum VPD",
      TRUE ~ model
    ),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ ""
    )
  ) %>%
  dplyr::select(Season, Model, Effect, Effect_m, Predicted, Units)
# Model Summary Tables ----------------------------------------------------
for (i in seq_along(abs_models_poly)) {
  cat("\n====================\n")
  cat("Model", i, "\n")
  print(summary(abs_models_poly[[i]]))
  cat("====================\n")
}


# Define the function to extract fixed effects from polynomial models with raw=TRUE
extract_fixed_effects_poly <- function(name, model_entry) {
  model <- model_entry$model
  parts <- str_split(name, "_", simplify = TRUE)
  season <- parts[1]
  
  # Capitalize season names properly
  season <- case_when(
    season == "summer" ~ "Summer",
    season == "winter" ~ "Winter",
    TRUE ~ str_to_title(season)
  )
  
  # Define microclimate parameter based on model name
  parameter <- case_when(
    grepl("max", name, ignore.case = TRUE) & !grepl("vpd", name, ignore.case = TRUE) ~ "Daytime Maximum Temperature",
    grepl("min", name, ignore.case = TRUE) & !grepl("vpd", name, ignore.case = TRUE) ~ "Nighttime Minimum Temperature",
    grepl("wr", name, ignore.case = TRUE) ~ "Daytime Warming Rate",
    grepl("cr", name, ignore.case = TRUE) ~ "Nighttime Cooling Rate",
    grepl("90", name, ignore.case = TRUE) ~ "Number of Hours Hot",
    grepl("10", name, ignore.case = TRUE) ~ "Number of Hours Cold",
    grepl("vpd", name, ignore.case = TRUE) ~ case_when(
      grepl("max", name, ignore.case = TRUE) ~ "Daytime Maximum VPD",
      grepl("min", name, ignore.case = TRUE) ~ "Nighttime Minimum VPD",
      TRUE ~ "VPD"
    ),
    TRUE ~ name
  )
  
  # Extract fixed effects from model summary with confidence intervals
  fixed_df <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)
  
  # Terms of interest for raw = TRUE polynomial models
  terms_of_interest <- c(
    "(Intercept)",
    "poly(height_m, 2, raw = TRUE)1",
    "poly(height_m, 2, raw = TRUE)2",
    "forest_typeSecond Growth",
    "poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth",
    "poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth"
  )
  
  # Filter and rename the effects
  fixed_filtered <- fixed_df %>%
    filter(term %in% terms_of_interest) %>%
    mutate(effect = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "poly(height_m, 2, raw = TRUE)1" ~ "Absolute height (linear term)",
      term == "poly(height_m, 2, raw = TRUE)2" ~ "Absolute height (quadratic term)",
      term == "forest_typeSecond Growth" ~ "Age class",
      term == "poly(height_m, 2, raw = TRUE)1:forest_typeSecond Growth" ~ "Absolute height (linear term) x age class",
      term == "poly(height_m, 2, raw = TRUE)2:forest_typeSecond Growth" ~ "Absolute height (quadratic term) x age class"
    )) %>%
    dplyr::select(effect, estimate, std.error, statistic, df, conf.low, conf.high, p.value) %>%
    mutate(season = season, parameter = parameter) %>%
    
    # Custom rounding: if rounding gives 0, use scientific notation
    mutate(across(
      c(estimate, std.error, conf.low, conf.high, statistic, df),
      ~ ifelse(abs(.) < 0.01 & . != 0,
               formatC(., format = "e", digits = 2),
               formatC(round(., 2), format = "f", digits = 2))
    )) %>%
    
    mutate(
      signif_marker = if_else(p.value < 0.05, "*", ""),
      p.value = case_when(
        p.value < 0.001 ~ "<0.001",
        TRUE ~ formatC(p.value, format = "f", digits = 3)
      ),
      p.value = paste0(p.value, signif_marker)
    ) %>%
    rename(
      "Season" = "season",
      "Model" = "parameter",
      "Effect" = "effect",
      "Estimate" = "estimate",
      "SE" = "std.error",
      "t-stat" = "statistic",
      "DF" = "df",
      "CI High" = "conf.high",
      "CI Low" = "conf.low",
      "p-value" = "p.value"
    ) %>%
    dplyr::select(Season, `Model`, Effect, Estimate, SE, `t-stat`, DF, `CI High`, `CI Low`, `p-value`)
  
  return(fixed_filtered)
}

## Min and Max Temperature -------------------------------------------------

# Create summaries for each model group with the updated function
poly_temp_summary <- map2_dfr(names(temp_model_list_poly), temp_model_list_poly, extract_fixed_effects_poly)

# Convert the summary to a gt table
poly_temp_summary_table <- poly_temp_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Temperature Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

## Warming and Cooling Rates -----------------------------------------------
# Create summaries for each model group with the updated function
poly_rates_summary <- map2_dfr(names(rates_model_list_poly), rates_model_list_poly, extract_fixed_effects_poly)

# Convert the summary to a gt table
poly_rates_summary_table <- poly_rates_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Rates Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

## Cumulative Hours -----------------------------------------------
# Create summaries for each model group with the updated function
poly_cumulative_hours_summary <- map2_dfr(names(cumulative_hours_model_list_poly), cumulative_hours_model_list_poly, extract_fixed_effects_poly)

# Convert the summary to a gt table
poly_cumulative_hours_summary_table <- poly_cumulative_hours_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Cumulative Hours Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )


## Min and Max VPD ---------------------------------------------------------
# Create summaries for each model group with the updated function
poly_vpd_summary <- map2_dfr(names(vpd_model_list_poly), vpd_model_list_poly, extract_fixed_effects_poly)

# Convert the summary to a gt table
poly_vpd_summary_table <- poly_vpd_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial VPD Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )


# Raw Data Plots -------------------------------------------------------
raw_data_theme <- function() {
  theme_minimal() +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text = element_text(color = "black", size = 14),
      axis.title = element_text(color = "black", size = 14),
      axis.text.x = element_text(vjust = 0.55),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      plot.title = element_text(size = 16, hjust = 0.5)  # bold & centered
    )
}

#custom theme
custom_facet_theme <- theme(
  plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
  strip.text = element_text(size = 13),
  axis.text = element_text(size = 11),
  axis.title = element_text(size = 13),
  legend.text = element_text(size = 12),
  legend.title = element_text(size = 13),
  legend.position = "right"
)

#long form data
temp_long <- bind_rows(
  
  winter_daily_temp %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_max_95, mean_daily_min_05) %>%
    pivot_longer(
      cols      = c(mean_daily_max_95, mean_daily_min_05),
      names_to  = "Metric",
      values_to = "Temperature"
    ) %>%
    mutate(
      Season = "Winter",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_max_95 = "Winter \nMean Daily Max.",
        mean_daily_min_05 = "Winter \nMean Daily Min."
      )
    ),
  
  summer_daily_temp %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_max_95, mean_daily_min_05) %>%
    pivot_longer(
      cols      = c(mean_daily_max_95, mean_daily_min_05),
      names_to  = "Metric",
      values_to = "Temperature"
    ) %>%
    mutate(
      Season = "Summer",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_max_95 = "Summer \nMean Daily Max.",
        mean_daily_min_05 = "Summer \nMean Daily Min."
      )
    )
)


rates_long <- bind_rows(
  
  winter_warming_cooling_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_warming_rate,
           mean_daily_cooling_rate) %>%
    pivot_longer(
      cols      = c(mean_daily_warming_rate,
                    mean_daily_cooling_rate),
      names_to  = "Metric",
      values_to = "Rate"
    ) %>%
    mutate(
      Season = "Winter",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_warming_rate = "Winter \nMean Daily Warming Rate",
        mean_daily_cooling_rate = "Winter \nMean Daily Cooling Rate"
      )
    ),
  
  summer_warming_cooling_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_warming_rate,
           mean_daily_cooling_rate) %>%
    pivot_longer(
      cols      = c(mean_daily_warming_rate,
                    mean_daily_cooling_rate),
      names_to  = "Metric",
      values_to = "Rate"
    ) %>%
    mutate(
      Season = "Summer",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_warming_rate = "Summer \nMean Daily Warming Rate",
        mean_daily_cooling_rate = "Summer \nMean Daily Cooling Rate"
      )
    )
)

rates_long$Panel <- factor(
  rates_long$Panel,
  levels = c(
    "Summer \nMean Daily Warming Rate",
    "Summer \nMean Daily Cooling Rate",
    "Winter \nMean Daily Warming Rate",
    "Winter \nMean Daily Cooling Rate"
  )
)

hours_long <- bind_rows(
  
  winter_cumulative_hours_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_hours_above_90,
           mean_daily_hours_below_10) %>%
    pivot_longer(
      cols      = c(mean_daily_hours_above_90,
                    mean_daily_hours_below_10),
      names_to  = "Metric",
      values_to = "Hours"
    ) %>%
    mutate(
      Season = "Winter",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_hours_above_90 = "Winter \nHours Hot",
        mean_daily_hours_below_10 = "Winter \nHours Cold"
      )
    ),
  
  summer_cumulative_hours_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_hours_above_90,
           mean_daily_hours_below_10) %>%
    pivot_longer(
      cols      = c(mean_daily_hours_above_90,
                    mean_daily_hours_below_10),
      names_to  = "Metric",
      values_to = "Hours"
    ) %>%
    mutate(
      Season = "Summer",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_hours_above_90 = "Summer \nHours Hot",
        mean_daily_hours_below_10 = "Summer \nHours Cold"
      )
    )
)

hours_long$Panel <- factor(
  hours_long$Panel,
  levels = c(
    "Summer \nHours Hot",
    "Summer \nHours Cold",
    "Winter \nHours Hot",
    "Winter \nHours Cold"
  )
)


vpd_long <- bind_rows(
  
  winter_vpd_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_max_95_vpd,
           mean_daily_min_05_vpd) %>%
    pivot_longer(
      cols      = c(mean_daily_max_95_vpd,
                    mean_daily_min_05_vpd),
      names_to  = "Metric",
      values_to = "VPD"
    ) %>%
    mutate(
      Season = "Winter",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_max_95_vpd = "Winter \nMean Daily Max. VPD",
        mean_daily_min_05_vpd = "Winter \nMean Daily Min. VPD"
      )
    ),
  
  summer_vpd_mean_daily %>%
    dplyr::select(pair_id, forest_type, height_m,
           mean_daily_max_95_vpd,
           mean_daily_min_05_vpd) %>%
    pivot_longer(
      cols      = c(mean_daily_max_95_vpd,
                    mean_daily_min_05_vpd),
      names_to  = "Metric",
      values_to = "VPD"
    ) %>%
    mutate(
      Season = "Summer",
      Panel  = dplyr::recode(
        Metric,
        mean_daily_max_95_vpd = "Summer \nMean Daily Max. VPD",
        mean_daily_min_05_vpd = "Summer \nMean Daily Min. VPD"
      )
    )
)

vpd_long$Panel <- factor(
  vpd_long$Panel,
  levels = c(
    "Summer \nMean Daily Max. VPD",
    "Summer \nMean Daily Min. VPD",
    "Winter \nMean Daily Max. VPD",
    "Winter \nMean Daily Min. VPD"
  )
)

#plot
make_plots <- function(data, y_col, y_label, title_prefix, y_axis_list = NULL) {
  # Split by panel
  panel_list <- split(data, data$Panel)
  
  lapply(names(panel_list), function(p_name) {
    plot_data <- panel_list[[p_name]]
    
    p <- ggplot(plot_data, aes(x = height_m, y = .data[[y_col]],
                               color = factor(pair_id),
                               linetype = forest_type)) +
      geom_line(linewidth = 1) +
      scale_linetype_manual(
        values = c("Old Growth" = "solid", "Second Growth" = "dashed"),
        labels = c("Old-growth", "Second-growth")
      ) +
      scale_color_manual(values = pair_colors, labels = pair_labels) +
      labs(color = 'Tree Pair', linetype = 'Age class') +
      xlab("Absolute Height (m)") +
      ylab(y_label) +
      raw_data_theme() +
      custom_facet_theme
    
    # Apply custom y-axis if provided
    if (!is.null(y_axis_list) && p_name %in% names(y_axis_list)) {
      axis_settings <- y_axis_list[[p_name]]
      p <- p + scale_y_continuous(
        limits = axis_settings$limits,
        breaks = axis_settings$breaks,
        labels = axis_settings$labels
      )
    }
    
    return(p)
  })
}

#temp
temp_y_axes <- list(
  "Summer \nMean Daily Max." = list(limits = c(20, 28.5),
                                    breaks = seq(20, 28, 2),
                                    labels = number_format(accuracy = 2)),
  "Summer \nMean Daily Min." = list(limits = c(10.5, 13.5),
                                    breaks = seq(11, 13, 1),
                                    labels = number_format(accuracy = 1)),
  "Winter \nMean Daily Max." = list(limits = c(1, 7),
                                    breaks = seq(1, 7, 1),
                                    labels = number_format(accuracy = 1)),
  "Winter \nMean Daily Min." = list(limits = c(-2, 2),
                                    breaks = seq(-2, 2, 1),
                                    labels = number_format(accuracy = 1))
)

temp_plots <- make_plots(temp_long, "Temperature", "°C", 
                         "Temperature Raw Data", y_axis_list = temp_y_axes)

#rates
rates_y_axes <- list(
  "Summer \nMean Daily Warming Rate" = list(limits = c(1.75, 3.75),
                                            breaks = seq(2, 3.5, 0.5),
                                            labels = number_format(accuracy = 0.5)),
  "Summer \nMean Daily Cooling Rate" = list(limits = c(0, 1.5),
                                            breaks = seq(0, 1.5, 0.5),
                                            labels = number_format(accuracy = 0.5)),
  "Winter \nMean Daily Warming Rate" = list(limits = c(0.4, 1.6),
                                            breaks = seq(0.4, 1.6, 0.2),
                                            labels = number_format(accuracy = 0.2)),
  "Winter \nMean Daily Cooling Rate" = list(limits = c(0, 0.75),
                                            breaks = seq(0, 0.75, 0.25),
                                            labels = number_format(accuracy = 0.25))
)

rate_plots <- make_plots(rates_long, "Rate", "°C/hour", 
                         "Warming/Cooling Rate Raw Data", y_axis_list = rates_y_axes)

#hours
hours_y_axes <- list(
  "Summer \nHours Hot" = list(limits = c(0.5, 5),
                              breaks = seq(1, 5, 1),
                              labels = number_format(accuracy = 1)),
  "Summer \nHours Cold" = list(limits = c(0.75, 5),
                               breaks = seq(1, 5, 1),
                               labels = number_format(accuracy = 1)),
  "Winter \nHours Hot" = list(limits = c(0, 5),
                              breaks = seq(0, 5, 1),
                              labels = number_format(accuracy = 1)),
  "Winter \nHours Cold" = list(limits = c(0, 6.25),
                               breaks = seq(0, 6, 2),
                               labels = number_format(accuracy = 2))
)

hours_plots <- make_plots(hours_long, "Hours", "Hours", 
                          "Hours Hot/Cold Raw Data", y_axis_list = hours_y_axes)

#vpd
vpd_y_axes <- list(
  "Summer \nMean Daily Max. VPD" = list(limits = c(1.5, 2.75),
                                        breaks = seq(1.5, 2.75, 0.25),
                                        labels = number_format(accuracy = 0.25)),
  "Summer \nMean Daily Min. VPD" = list(limits = c(0.1, 0.5),
                                        breaks = seq(0.1, 0.5, 0.1),
                                        labels = number_format(accuracy = 0.1)),
  "Winter \nMean Daily Max. VPD" = list(limits = c(0, 0.325),
                                        breaks = seq(0, 0.3, 0.1),
                                        labels = number_format(accuracy = 0.1)),
  "Winter \nMean Daily Min. VPD" = list(limits = c(0, 0.075),
                                        breaks = seq(0, 0.075, 0.025),
                                        labels = number_format(accuracy = 0.025))
)

vpd_plots <- make_plots(vpd_long, "VPD", "kPa", 
                        "VPD Raw Data", y_axis_list = vpd_y_axes)

#print
for(p in temp_plots) print(p)
for(p in rate_plots) print(p)
for(p in hours_plots) print(p)
for(p in vpd_plots) print(p)

all_raw_plots <- c(temp_plots, vpd_plots, rate_plots, hours_plots)

remove_x_axis <- function(p) {
  p + theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )
}

all_raw_plots[1:12] <- lapply(all_raw_plots[1:12], remove_x_axis)

all_raw_plot <- wrap_plots(all_raw_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "right")

all_raw_plot

column_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 2, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    annotate("text", x = 3, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 4, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    coord_cartesian(xlim = c(0.65, 4.35), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

group_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1.5, y = 1, label = "Summer", size = 6, fontface = "bold") +
    annotate("text", x = 3.5, y = 1, label = "Winter", size = 6, fontface = "bold") +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

final_all_raw_plot <-
  group_titles /
  column_titles /
  all_raw_plot /
  plot_layout(heights = c(0.025, 0.03, 1)) 

final_all_raw_plot


#facet plots by variable
facet_temp_raw_plot_abs <- ggplot(
  temp_long,
  aes(
    x        = height_m,
    y        = Temperature,
    color    = factor(pair_id),
    linetype = forest_type
  )
) +
  geom_line(linewidth = 1.2) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid",
               "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  scale_color_manual(values = pair_colors,
                     labels = pair_labels) +
  labs(color = "Tree Pair",
       linetype = "Age class") +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(
    breaks = function(x)
      seq(floor(min(x)), ceiling(max(x)), by = 1)
  ) +
  xlab("Absolute Height (m)") +
  ylab("Temperature (°C)") +
  ggtitle("Temperature Raw Data Plots") +
  raw_data_theme() +
  custom_facet_theme

facet_temp_raw_plot_abs

facet_rates_raw_plot_abs <- ggplot(
  rates_long,
  aes(
    x        = height_m,
    y        = Rate,
    color    = factor(pair_id),
    linetype = forest_type
  )
) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors,
                     labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid",
               "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = "Tree Pair",
       linetype = "Age class") +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(
    breaks = function(x)
      seq(floor(min(x)), ceiling(max(x)), by = 0.5)
  ) +
  xlab("Absolute Height (m)") +
  ylab("Rate (°C/hour)") +
  ggtitle("Warming and Cooling Rates Raw Data Plots") +
  raw_data_theme() +
  custom_facet_theme

facet_rates_raw_plot_abs

facet_hours_raw_plot_abs <- ggplot(
  hours_long,
  aes(
    x        = height_m,
    y        = Hours,
    color    = factor(pair_id),
    linetype = forest_type
  )
) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors,
                     labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid",
               "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = "Tree Pair",
       linetype = "Age class") +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(
    breaks = function(x)
      seq(floor(min(x)), ceiling(max(x)), by = 1)
  ) +
  xlab("Absolute Height (m)") +
  ylab("Hours") +
  ggtitle("Hours Hot and Cold Raw Data Plots") +
  raw_data_theme() +
  custom_facet_theme

facet_hours_raw_plot_abs

facet_vpd_raw_plot_abs <- ggplot(
  vpd_long,
  aes(
    x        = height_m,
    y        = VPD,
    color    = factor(pair_id),
    linetype = forest_type
  )
) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors,
                     labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid",
               "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = "Tree Pair",
       linetype = "Age class") +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(
    breaks = function(x)
      seq(floor(min(x)), ceiling(max(x)), by = 0.25)
  ) +
  xlab("Absolute Height (m)") +
  ylab("VPD (kPa)") +
  ggtitle("VPD Raw Data Plots") +
  raw_data_theme() +
  custom_facet_theme

facet_vpd_raw_plot_abs


# Relative Height Quadratic (Polynomial) Models ---------------------------------

### Min and Max Temp ------------------------------------------------------------

# summer max model
rel_summer_mean_daily_max_temp_model_poly = lme(
  fixed = mean_daily_max_95 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# summer min model
rel_summer_mean_daily_min_temp_model_poly = lme(
  fixed = mean_daily_min_05 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_daily_temp
)

# winter max model
rel_winter_mean_daily_max_temp_model_poly = lme(
  fixed = mean_daily_max_95 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

# winter min model
rel_winter_mean_daily_min_temp_model_poly = lme(
  fixed = mean_daily_min_05 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_daily_temp
)

### Warming and Cooling Rate ----------------------------------------------------

# summer warming rate
rel_summer_mean_daily_warming_rate_model_poly = lme(
  fixed = mean_daily_warming_rate ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# summer cooling rate
rel_summer_mean_daily_cooling_rate_model_poly = lme(
  fixed = mean_daily_cooling_rate ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_warming_cooling_mean_daily
)

# winter warming rate
rel_winter_mean_daily_warming_rate_model_poly = lme(
  fixed = mean_daily_warming_rate ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

# winter cooling rate
rel_winter_mean_daily_cooling_rate_model_poly = lme(
  fixed = mean_daily_cooling_rate ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_warming_cooling_mean_daily
)

### Cumulative Hours ------------------------------------------------------------

# summer hours above 90
rel_summer_mean_daily_above_90_model_poly = lme(
  fixed = mean_daily_hours_above_90 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# summer hours below 10
rel_summer_mean_daily_below_10_model_poly = lme(
  fixed = mean_daily_hours_below_10 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_cumulative_hours_mean_daily
)

# winter hours above 90
rel_winter_mean_daily_above_90_model_poly = lme(
  fixed = mean_daily_hours_above_90 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

# winter hours below 10
rel_winter_mean_daily_below_10_model_poly = lme(
  fixed = mean_daily_hours_below_10 ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_cumulative_hours_mean_daily
)

### Min and Max VPD -------------------------------------------------------------

# summer max VPD
rel_summer_mean_daily_max_vpd_model_poly = lme(
  fixed = mean_daily_max_95_vpd ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# summer min VPD
rel_summer_mean_daily_min_vpd_model_poly = lme(
  fixed = mean_daily_min_05_vpd ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = summer_vpd_mean_daily
)

# winter max VPD
rel_winter_mean_daily_max_vpd_model_poly = lme(
  fixed = mean_daily_max_95_vpd ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)

# winter min VPD
rel_winter_mean_daily_min_vpd_model_poly = lme(
  fixed = mean_daily_min_05_vpd ~ poly(relative_height_perc, 2, raw = TRUE) * forest_type,
  random = ~ 1 | pair_id/tree,
  correlation = corAR1(form = ~ height_int | pair_id/tree),
  data = winter_vpd_mean_daily
)

## Check Assumptions -----------------------

### Min and Max Temp --------------------------------------------------------------------
### Summer temperature data: max and min temperatures (Polynomial models)
summer_daily_temp$rel_max_residuals_poly <- residuals(rel_summer_mean_daily_max_temp_model_poly, type = "normalized")
summer_daily_temp$rel_max_fitted_values_poly <- fitted(rel_summer_mean_daily_max_temp_model_poly)


summer_daily_temp$rel_min_residuals_poly <- residuals(rel_summer_mean_daily_min_temp_model_poly, type = "normalized")
summer_daily_temp$rel_min_fitted_values_poly <- fitted(rel_summer_mean_daily_min_temp_model_poly)

### Winter temperature data: max and min temperatures (Polynomial models)
winter_daily_temp$rel_max_residuals_poly <- residuals(rel_winter_mean_daily_max_temp_model_poly, type = "normalized")
winter_daily_temp$rel_max_fitted_values_poly <- fitted(rel_winter_mean_daily_max_temp_model_poly)

winter_daily_temp$rel_min_residuals_poly <- residuals(rel_winter_mean_daily_min_temp_model_poly, type = "normalized")
winter_daily_temp$rel_min_fitted_values_poly <- fitted(rel_winter_mean_daily_min_temp_model_poly)


# Generate and view the plots directly without naming them

# Q-Q Plots
plot_qq(summer_daily_temp, "rel_max_residuals_poly", "Summer Max Temperature - Q-Q Plot (Polynomial Model) - Relative Height")
plot_qq(summer_daily_temp, "rel_min_residuals_poly", "Summer Min Temperature - Q-Q Plot (Polynomial Model) - Relative Height")
plot_qq(winter_daily_temp, "rel_max_residuals_poly", "Winter Max Temperature - Q-Q Plot (Polynomial Model) - Relative Height")
plot_qq(winter_daily_temp, "rel_min_residuals_poly", "Winter Min Temperature - Q-Q Plot (Polynomial Model) - Relative Height")

# Histograms
plot_hist(summer_daily_temp, "rel_max_residuals_poly", "Summer Max Temperature - Histogram of Residuals (Polynomial Model) - Relative Height")
plot_hist(summer_daily_temp, "rel_min_residuals_poly", "Summer Min Temperature - Histogram of Residuals (Polynomial Model) - Relative Height")
plot_hist(winter_daily_temp, "rel_max_residuals_poly", "Winter Max Temperature - Histogram of Residuals (Polynomial Model) - Relative Height")
plot_hist(winter_daily_temp, "rel_min_residuals_poly", "Winter Min Temperature - Histogram of Residuals (Polynomial Model) - Relative Height")

# Residuals vs Fitted Plots
plot_rvf(summer_daily_temp, "rel_max_fitted_values_poly", "max_residuals_poly", "Summer Max Temperature - Residuals vs Fitted (Polynomial Model) - Relative Height")
plot_rvf(summer_daily_temp, "rel_min_fitted_values_poly", "min_residuals_poly", "Summer Min Temperature - Residuals vs Fitted (Polynomial Model) - Relative Height")
plot_rvf(winter_daily_temp, "rel_max_fitted_values_poly", "max_residuals_poly", "Winter Max Temperature - Residuals vs Fitted (Polynomial Model) - Relative Height")
plot_rvf(winter_daily_temp, "rel_min_fitted_values_poly", "min_residuals_poly", "Winter Min Temperature - Residuals vs Fitted (Polynomial Model) - Relative Height")

# Residuals vs Height Plots
plot_rv_height(summer_daily_temp, "rel_max_residuals_poly", "Summer Max Temperature - Residuals vs Height (Polynomial Model) - Relative Height")
plot_rv_height(summer_daily_temp, "rel_min_residuals_poly", "Summer Min Temperature - Residuals vs Height (Polynomial Model) - Relative Height")
plot_rv_height(winter_daily_temp, "rel_max_residuals_poly", "Winter Max Temperature - Residuals vs Height (Polynomial Model) - Relative Height")
plot_rv_height(winter_daily_temp, "rel_min_residuals_poly", "Winter Min Temperature - Residuals vs Height (Polynomial Model) - Relative Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_daily_temp, "rel_max_residuals_poly", "Summer Max Temperature - Residuals vs Forest Type (Polynomial Model) - Relative Height")
plot_rv_forest(summer_daily_temp, "rel_min_residuals_poly", "Summer Min Temperature - Residuals vs Forest Type (Polynomial Model) - Relative Height")
plot_rv_forest(winter_daily_temp, "rel_max_residuals_poly", "Winter Max Temperature - Residuals vs Forest Type (Polynomial Model) - Relative Height")
plot_rv_forest(winter_daily_temp, "rel_min_residuals_poly", "Winter Min Temperature - Residuals vs Forest Type (Polynomial Model) - Relative Height")

### Warming and Cooling Rates -----------------------------------------------

# Residuals and fitted values from _poly models

# Summer warming rate model (poly)
summer_warming_cooling_mean_daily$rel_wr_residuals_poly <- residuals(rel_summer_mean_daily_warming_rate_model_poly, type = "normalized")
summer_warming_cooling_mean_daily$rel_wr_fitted_values_poly <- fitted(rel_summer_mean_daily_warming_rate_model_poly)

# Summer cooling rate model (poly)
summer_warming_cooling_mean_daily$rel_cr_residuals_poly <- residuals(rel_summer_mean_daily_cooling_rate_model_poly, type = "normalized")
summer_warming_cooling_mean_daily$rel_cr_fitted_values_poly <- fitted(rel_summer_mean_daily_cooling_rate_model_poly)

# Winter warming rate model (poly)
winter_warming_cooling_mean_daily$rel_wr_residuals_poly <- residuals(rel_winter_mean_daily_warming_rate_model_poly, type = "normalized")
winter_warming_cooling_mean_daily$rel_wr_fitted_values_poly <- fitted(rel_winter_mean_daily_warming_rate_model_poly)

# Winter cooling rate model (poly)
winter_warming_cooling_mean_daily$rel_cr_residuals_poly <- residuals(rel_winter_mean_daily_cooling_rate_model_poly, type = "normalized")
winter_warming_cooling_mean_daily$rel_cr_fitted_values_poly <- fitted(rel_winter_mean_daily_cooling_rate_model_poly)

# Q-Q Plots
plot_qq(summer_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Summer Warming Rate (Poly) - Q-Q Plot - Relative Height")
plot_qq(summer_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Summer Cooling Rate (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Winter Warming Rate (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Winter Cooling Rate (Poly) - Q-Q Plot - Relative Height")

# Histograms
plot_hist(summer_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Summer Warming Rate (Poly) - Histogram of Residuals - Relative Height")
plot_hist(summer_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Summer Cooling Rate (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Winter Warming Rate (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Winter Cooling Rate (Poly) - Histogram of Residuals - Relative Height")

# Residuals vs Fitted Plots
plot_rvf(summer_warming_cooling_mean_daily, "rel_wr_fitted_values_poly", "wr_residuals", "Summer Warming Rate (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(summer_warming_cooling_mean_daily, "rel_cr_fitted_values_poly", "cr_residuals", "Summer Cooling Rate (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_warming_cooling_mean_daily, "rel_wr_fitted_values_poly", "wr_residuals", "Winter Warming Rate (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_warming_cooling_mean_daily, "rel_cr_fitted_values_poly", "cr_residuals", "Winter Cooling Rate (Poly) - Residuals vs Fitted - Relative Height")

# Residuals vs Height Plots
plot_rv_height(summer_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Summer Warming Rate (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(summer_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Summer Cooling Rate (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Winter Warming Rate (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Winter Cooling Rate (Poly) - Residuals vs Height - Relative Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Summer Warming Rate (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(summer_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Summer Cooling Rate (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_warming_cooling_mean_daily, "rel_wr_residuals_poly", "Winter Warming Rate (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_warming_cooling_mean_daily, "rel_cr_residuals_poly", "Winter Cooling Rate (Poly) - Residuals vs Forest Type - Relative Height")


### Cumulative Hours --------------------------------------------------------
# Residuals and fitted values for summer models
summer_cumulative_hours_mean_daily$rel_above90_residuals_poly <- residuals(rel_summer_mean_daily_above_90_model_poly, type = "normalized")
summer_cumulative_hours_mean_daily$rel_above90_fitted_poly <- fitted(rel_summer_mean_daily_above_90_model_poly)

summer_cumulative_hours_mean_daily$rel_below10_residuals_poly <- residuals(rel_summer_mean_daily_below_10_model_poly, type = "normalized")
summer_cumulative_hours_mean_daily$rel_below10_fitted_poly <- fitted(rel_summer_mean_daily_below_10_model_poly)

# Residuals and fitted values for winter models
winter_cumulative_hours_mean_daily$rel_above90_residuals_poly <- residuals(rel_winter_mean_daily_above_90_model_poly, type = "normalized")
winter_cumulative_hours_mean_daily$rel_above90_fitted_poly <- fitted(rel_winter_mean_daily_above_90_model_poly)

winter_cumulative_hours_mean_daily$rel_below10_residuals_poly <- residuals(rel_winter_mean_daily_below_10_model_poly, type = "normalized")
winter_cumulative_hours_mean_daily$rel_below10_fitted_poly <- fitted(rel_winter_mean_daily_below_10_model_poly)

# Q-Q Plots
plot_qq(summer_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Summer Hours >90 (Poly) - Q-Q Plot - Relative Height")
plot_qq(summer_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Summer Hours <10 (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Winter Hours >90 (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Winter Hours <10 (Poly) - Q-Q Plot - Relative Height")

# Histograms
plot_hist(summer_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Summer Hours >90 (Poly) - Histogram of Residuals - Relative Height")
plot_hist(summer_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Summer Hours <10 (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Winter Hours >90 (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Winter Hours <10 (Poly) - Histogram of Residuals - Relative Height")

# Residuals vs Fitted Plots
plot_rvf(summer_cumulative_hours_mean_daily, "rel_above90_fitted_poly", "above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(summer_cumulative_hours_mean_daily, "rel_below10_fitted_poly", "below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_cumulative_hours_mean_daily, "rel_above90_fitted_poly", "above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_cumulative_hours_mean_daily, "rel_below10_fitted_poly", "below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Fitted - Relative Height")

# Residuals vs Height Plots
plot_rv_height(summer_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(summer_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Height - Relative Height")

# Residuals vs Forest Type Plots
plot_rv_forest(summer_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Summer Hours >90 (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(summer_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Summer Hours <10 (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_cumulative_hours_mean_daily, "rel_above90_residuals_poly", "Winter Hours >90 (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_cumulative_hours_mean_daily, "rel_below10_residuals_poly", "Winter Hours <10 (Poly) - Residuals vs Forest Type - Relative Height")


### Min and Max VPD ---------------------------------------------------------
# Residuals and fitted values for summer models
summer_vpd_mean_daily$rel_max_residuals_poly <- residuals(rel_summer_mean_daily_max_vpd_model_poly, type = "normalized")
summer_vpd_mean_daily$rel_max_fitted_poly <- fitted(rel_summer_mean_daily_max_vpd_model_poly)

summer_vpd_mean_daily$rel_min_residuals_poly <- residuals(rel_summer_mean_daily_min_vpd_model_poly, type = "normalized")
summer_vpd_mean_daily$rel_min_fitted_poly <- fitted(rel_summer_mean_daily_min_vpd_model_poly)

# Residuals and fitted values for winter models
winter_vpd_mean_daily$rel_max_residuals_poly <- residuals(rel_winter_mean_daily_max_vpd_model_poly, type = "normalized")
winter_vpd_mean_daily$rel_max_fitted_poly <- fitted(rel_winter_mean_daily_max_vpd_model_poly)

winter_vpd_mean_daily$rel_min_residuals_poly <- residuals(rel_winter_mean_daily_min_vpd_model_poly, type = "normalized")
winter_vpd_mean_daily$rel_min_fitted_poly <- fitted(rel_winter_mean_daily_min_vpd_model_poly)

# Q-Q Plots
plot_qq(summer_vpd_mean_daily, "rel_max_residuals_poly", "Summer Max VPD (Poly) - Q-Q Plot - Relative Height")
plot_qq(summer_vpd_mean_daily, "rel_min_residuals_poly", "Summer Min VPD (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_vpd_mean_daily, "rel_max_residuals_poly", "Winter Max VPD (Poly) - Q-Q Plot - Relative Height")
plot_qq(winter_vpd_mean_daily, "rel_min_residuals_poly", "Winter Min VPD (Poly) - Q-Q Plot - Relative Height")

# Histograms
plot_hist(summer_vpd_mean_daily, "rel_max_residuals_poly", "Summer Max VPD (Poly) - Histogram of Residuals - Relative Height")
plot_hist(summer_vpd_mean_daily, "rel_min_residuals_poly", "Summer Min VPD (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_vpd_mean_daily, "rel_max_residuals_poly", "Winter Max VPD (Poly) - Histogram of Residuals - Relative Height")
plot_hist(winter_vpd_mean_daily, "rel_min_residuals_poly", "Winter Min VPD (Poly) - Histogram of Residuals - Relative Height")

# Residuals vs Fitted
plot_rvf(summer_vpd_mean_daily, "rel_max_fitted_poly", "max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(summer_vpd_mean_daily, "rel_min_fitted_poly", "min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_vpd_mean_daily, "rel_max_fitted_poly", "max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Fitted - Relative Height")
plot_rvf(winter_vpd_mean_daily, "rel_min_fitted_poly", "min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Fitted - Relative Height")

# Residuals vs Height
plot_rv_height(summer_vpd_mean_daily, "rel_max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(summer_vpd_mean_daily, "rel_min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_vpd_mean_daily, "rel_max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Height - Relative Height")
plot_rv_height(winter_vpd_mean_daily, "rel_min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Height - Relative Height")

# Residuals vs Forest Type
plot_rv_forest(summer_vpd_mean_daily, "rel_max_residuals_poly", "Summer Max VPD (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(summer_vpd_mean_daily, "rel_min_residuals_poly", "Summer Min VPD (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_vpd_mean_daily, "rel_max_residuals_poly", "Winter Max VPD (Poly) - Residuals vs Forest Type - Relative Height")
plot_rv_forest(winter_vpd_mean_daily, "rel_min_residuals_poly", "Winter Min VPD (Poly) - Residuals vs Forest Type - Relative Height")


# Relative Height Polynomial Model Summaries ----------------------------------
summary(rel_summer_mean_daily_max_temp_model_poly)
summary(rel_summer_mean_daily_min_temp_model_poly)
summary(rel_winter_mean_daily_max_temp_model_poly)
summary(rel_winter_mean_daily_min_temp_model_poly)

summary(rel_summer_mean_daily_warming_rate_model_poly)
summary(rel_summer_mean_daily_cooling_rate_model_poly)
summary(rel_winter_mean_daily_warming_rate_model_poly)
summary(rel_winter_mean_daily_cooling_rate_model_poly)

summary(rel_summer_mean_daily_above_90_model_poly)
summary(rel_summer_mean_daily_below_10_model_poly)
summary(rel_winter_mean_daily_above_90_model_poly)
summary(rel_winter_mean_daily_below_10_model_poly)

summary(rel_summer_mean_daily_max_vpd_model_poly)
summary(rel_summer_mean_daily_min_vpd_model_poly)
summary(rel_winter_mean_daily_max_vpd_model_poly)
summary(rel_winter_mean_daily_min_vpd_model_poly)



#Estimated Marginal Mean Prediction Plots------------------------------------------------------------------

generate_rel_emmeans_df <- function(model, height_seq = seq(1, 100, length.out = 100)) {
  emm <- emmeans(
    object = model,
    specs = ~ forest_type | relative_height_perc,
    at = list(relative_height_perc = height_seq)
  )
  as.data.frame(emm)
}

plot_rel_emmeans <- function(
    emm_df,
    raw_data,
    response_var,
    title,
    y_label
) {
  
  ggplot() +
    # Raw data
    geom_point(
      data = raw_data,
      aes(x = relative_height_perc, y = response_var, color = forest_type),
      alpha = 0.3,
      size = 1
    ) +
    
    # EMMEANS line
    geom_line(
      data = emm_df,
      aes(x = relative_height_perc, y = emmean, color = forest_type),
      size = 1.2
    ) +
    
    # Confidence ribbon
    geom_ribbon(
      data = emm_df,
      aes(
        x = relative_height_perc,
        ymin = lower.CL,
        ymax = upper.CL,
        fill = forest_type
      ),
      alpha = 0.2,
      color = NA
    ) +
    
    
    scale_color_manual(
      name   = "Age Class",
      values = c(
        "Old Growth"    = og_vir_color,
        "Second Growth" = sg_vir_color
      ),
      labels = c(
        "Old Growth"    = "Old-growth",
        "Second Growth" = "Second-growth"
      )
    ) +
    scale_fill_manual(
      name   = "Age Class",
      values = c(
        "Old Growth"    = og_vir_color,
        "Second Growth" = sg_vir_color
      ),
      labels = c(
        "Old Growth"    = "Old-growth",
        "Second Growth" = "Second-growth"
      )
    ) +
    
    labs(
      title = title,
      x     = "Relative Height (%)",
      y     = y_label
    ) +
    
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5)
    )
}

## Min and Max Temperature -------------------------------------------------
rel_temp_model_list_poly <- list(
  summer_max  = list(model = rel_summer_mean_daily_max_temp_model_poly, data = summer_daily_temp),
  summer_min  = list(model = rel_summer_mean_daily_min_temp_model_poly, data = summer_daily_temp),
  winter_max  = list(model = rel_winter_mean_daily_max_temp_model_poly, data = winter_daily_temp),
  winter_min  = list(model = rel_winter_mean_daily_min_temp_model_poly, data = winter_daily_temp)
)

# Extract raw data for summer max temperature (poly)
raw_data_summer_max_poly <- rel_temp_model_list_poly$summer_max$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_max_95) %>%
  dplyr::rename(response_var = mean_daily_max_95)

# Generate EMMEANS for summer max temp poly
rel_emm_summer_max_poly <- generate_rel_emmeans_df(rel_temp_model_list_poly$summer_max$model)

# Plot with raw data overlay
rel_summer_max_temp_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_max_poly,
  raw_data = raw_data_summer_max_poly,
  response_var = response_var,
  title = "Maximum Temperature",
  y_label = "DTmax (°C)"
)

rel_summer_max_temp_emmeans_plot_poly

# Extract raw data for summer min temp poly
raw_data_summer_min_poly <- rel_temp_model_list_poly$summer_min$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_min_05) %>%
  dplyr::rename(response_var = mean_daily_min_05)

# Generate EMMEANS for summer min temp poly
rel_emm_summer_min_poly <- generate_rel_emmeans_df(rel_temp_model_list_poly$summer_min$model)

# Plot with raw data overlay
rel_summer_min_temp_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_min_poly,
  raw_data = raw_data_summer_min_poly,
  response_var = response_var,
  title = "Minimum Temperature",
  y_label = "NTmin (°C)"
)

rel_summer_min_temp_emmeans_plot_poly

# Extract raw data for winter max temp poly
raw_data_winter_max_poly <- rel_temp_model_list_poly$winter_max$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_max_95) %>%
  dplyr::rename(response_var = mean_daily_max_95)

# Generate EMMEANS for winter max temp poly
rel_emm_winter_max_poly <- generate_rel_emmeans_df(rel_temp_model_list_poly$winter_max$model)

# Plot with raw data overlay
rel_winter_max_temp_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_max_poly,
  raw_data = raw_data_winter_max_poly,
  response_var = response_var,
  title = "Maximum Temperature",
  y_label = "DTmax (°C)"
)

rel_winter_max_temp_emmeans_plot_poly


# Extract raw data for winter min temp poly
raw_data_winter_min_poly <- rel_temp_model_list_poly$winter_min$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_min_05) %>%
  dplyr::rename(response_var = mean_daily_min_05)

# Generate EMMEANS for winter min temp poly
rel_emm_winter_min_poly <- generate_rel_emmeans_df(rel_temp_model_list_poly$winter_min$model)

# Plot with raw data overlay
rel_winter_min_temp_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_min_poly,
  raw_data = raw_data_winter_min_poly,
  response_var = response_var,
  title = "Minimum Temperature",
  y_label = "NTmin (°C)"
)

rel_winter_min_temp_emmeans_plot_poly

## Warming  and Cooling Rates ----------------------------------------------
rel_rates_model_list_poly <- list(
  summer_wr  = list(model = rel_summer_mean_daily_warming_rate_model_poly, data = summer_warming_cooling_mean_daily),
  summer_cr  = list(model = rel_summer_mean_daily_cooling_rate_model_poly, data = summer_warming_cooling_mean_daily),
  winter_wr  = list(model = rel_winter_mean_daily_warming_rate_model_poly, data = winter_warming_cooling_mean_daily),
  winter_cr  = list(model = rel_winter_mean_daily_cooling_rate_model_poly, data = winter_warming_cooling_mean_daily)
)

# Extract raw data for summer warming rate (poly)
raw_data_summer_wr_poly <- rel_rates_model_list_poly$summer_wr$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_warming_rate) %>%
  dplyr::rename(response_var = mean_daily_warming_rate)


# Generate EMMEANS for summer warming rate (poly)
rel_emm_summer_wr_poly <- generate_rel_emmeans_df(rel_rates_model_list_poly$summer_wr$model)

# Plot with raw data overlay
rel_summer_wr_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_wr_poly,
  raw_data = raw_data_summer_wr_poly,
  response_var = response_var,
  title = "Warming Rate",
  y_label = "ΔTw (°C/hour)"
)

rel_summer_wr_emmeans_plot_poly


# Extract raw data for Summer Cooling Rate (poly)
raw_data_summer_cr_poly <- rel_rates_model_list_poly$summer_cr$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_cooling_rate) %>%
  dplyr::rename(response_var = mean_daily_cooling_rate)

# Generate EMMEANS for Summer Cooling Rate (poly)
rel_emm_summer_cr_poly <- generate_rel_emmeans_df(rel_rates_model_list_poly$summer_cr$model)

# Plot with raw data overlay
rel_summer_cr_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_cr_poly,
  raw_data = raw_data_summer_cr_poly,
  response_var = response_var,
  title = "Cooling Rate",
  y_label = "ΔTc (°C/hour)"
)
rel_summer_cr_emmeans_plot_poly


# Extract raw data for Winter Warming Rate (poly)
raw_data_winter_wr_poly <- rel_rates_model_list_poly$winter_wr$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_warming_rate) %>%
  dplyr::rename(response_var = mean_daily_warming_rate)

# Generate EMMEANS for Winter Warming Rate (poly)
rel_emm_winter_wr_poly <- generate_rel_emmeans_df(rel_rates_model_list_poly$winter_wr$model)

# Plot with raw data overlay
rel_winter_wr_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_wr_poly,
  raw_data = raw_data_winter_wr_poly,
  response_var = response_var,
  title = "Warming Rate",
  y_label = "ΔTw (°C/hour)"
)
rel_winter_wr_emmeans_plot_poly


# Extract raw data for Winter Cooling Rate (poly)
raw_data_winter_cr_poly <- rel_rates_model_list_poly$winter_cr$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_cooling_rate) %>%
  dplyr::rename(response_var = mean_daily_cooling_rate)

# Generate EMMEANS for Winter Cooling Rate (poly)
rel_emm_winter_cr_poly <- generate_rel_emmeans_df(rel_rates_model_list_poly$winter_cr$model)

# Plot with raw data overlay
rel_winter_cr_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_cr_poly,
  raw_data = raw_data_winter_cr_poly,
  response_var = response_var,
  title = "Cooling Rate",
  y_label = "ΔTc (°C/hour)"
)
rel_winter_cr_emmeans_plot_poly

## Cumulative Hours ------------------------------------------------------------
rel_cumulative_hours_model_list_poly <- list(
  summer_above_90  = list(model = rel_summer_mean_daily_above_90_model_poly, data = summer_cumulative_hours_mean_daily),
  summer_below_10  = list(model = rel_summer_mean_daily_below_10_model_poly, data = summer_cumulative_hours_mean_daily),
  winter_above_90  = list(model = rel_winter_mean_daily_above_90_model_poly, data = winter_cumulative_hours_mean_daily),
  winter_below_10  = list(model = rel_winter_mean_daily_below_10_model_poly, data = winter_cumulative_hours_mean_daily)
)
# Summer Above 90 
# Extract raw data for Summer Above 90 (poly)
raw_data_summer_ch90_poly <- rel_cumulative_hours_model_list_poly$summer_above_90$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_hours_above_90) %>%
  dplyr::rename(response_var = mean_daily_hours_above_90)

# Generate EMMEANS for Summer Above 90 (poly)
rel_emm_summer_ch90_poly <- generate_rel_emmeans_df(rel_cumulative_hours_model_list_poly$summer_above_90$model)

# Plot with raw data overlay
rel_summer_ch90_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_ch90_poly,
  raw_data = raw_data_summer_ch90_poly,
  response_var = response_var,
  title = "Hours Hot",
  y_label = "H > 90% (hrs/day)"
)
rel_summer_ch90_emmeans_plot_poly


# Extract raw data for Summer Below 10 (poly)
raw_data_summer_ch10_poly <- rel_cumulative_hours_model_list_poly$summer_below_10$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_hours_below_10) %>%
  dplyr::rename(response_var = mean_daily_hours_below_10)

# Generate EMMEANS for Summer Below 10 (poly)
rel_emm_summer_ch10_poly <- generate_rel_emmeans_df(rel_cumulative_hours_model_list_poly$summer_below_10$model)

# Plot with raw data overlay
rel_summer_ch10_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_ch10_poly,
  raw_data = raw_data_summer_ch10_poly,
  response_var = response_var,
  title = "Hours Cold",
  y_label = "H < 10% (hrs/day)"
)
rel_summer_ch10_emmeans_plot_poly


# Extract raw data for Winter Above 90 (poly)
raw_data_winter_ch90_poly <- rel_cumulative_hours_model_list_poly$winter_above_90$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_hours_above_90) %>%
  dplyr::rename(response_var = mean_daily_hours_above_90)

# Generate EMMEANS for Winter Above 90 (poly)
rel_emm_winter_ch90_poly <- generate_rel_emmeans_df(rel_cumulative_hours_model_list_poly$winter_above_90$model)

# Plot with raw data overlay
rel_winter_ch90_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_ch90_poly,
  raw_data = raw_data_winter_ch90_poly,
  response_var = response_var,
  title = "Hours Hot",
  y_label = "H > 90% (hrs/day)"
)
rel_winter_ch90_emmeans_plot_poly


# Extract raw data for Winter Below 10 (poly)
raw_data_winter_ch10_poly <- rel_cumulative_hours_model_list_poly$winter_below_10$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_hours_below_10) %>%
  dplyr::rename(response_var = mean_daily_hours_below_10)

# Generate EMMEANS for Winter Below 10 (poly)
rel_emm_winter_ch10_poly <- generate_rel_emmeans_df(rel_cumulative_hours_model_list_poly$winter_below_10$model)

# Plot with raw data overlay
rel_winter_ch10_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_ch10_poly,
  raw_data = raw_data_winter_ch10_poly,
  response_var = response_var,
  title = "Hours Cold",
  y_label = "H < 10% (hrs/day)"
)
rel_winter_ch10_emmeans_plot_poly

## Min and Max VPD ------------------------------------------------------------
rel_vpd_model_list_poly <- list(
  summer_max_vpd  = list(model = rel_summer_mean_daily_max_vpd_model_poly, data = summer_vpd_mean_daily),
  summer_min_vpd  = list(model = rel_summer_mean_daily_min_vpd_model_poly, data = summer_vpd_mean_daily),
  winter_max_vpd  = list(model = rel_winter_mean_daily_max_vpd_model_poly, data = winter_vpd_mean_daily),
  winter_min_vpd  = list(model = rel_winter_mean_daily_min_vpd_model_poly, data = winter_vpd_mean_daily)
)

# Extract raw data and plot for Summer Max VPD
raw_data_summer_max_vpd_poly <- rel_vpd_model_list_poly$summer_max_vpd$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_max_95_vpd) %>%
  dplyr::rename(response_var = mean_daily_max_95_vpd)

rel_emm_summer_max_vpd_poly <- generate_rel_emmeans_df(rel_vpd_model_list_poly$summer_max_vpd$model)

rel_summer_max_vpd_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_max_vpd_poly,
  raw_data = raw_data_summer_max_vpd_poly,
  response_var = response_var,
  title = "Maximum VPD",
  y_label = "VPDMax (kPa)"
)

rel_summer_max_vpd_emmeans_plot_poly


# Extract raw data and plot for Summer Min VPD
raw_data_summer_min_vpd_poly <- rel_vpd_model_list_poly$summer_min_vpd$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_min_05_vpd) %>%
  dplyr::rename(response_var = mean_daily_min_05_vpd)

rel_emm_summer_min_vpd_poly <- generate_rel_emmeans_df(rel_vpd_model_list_poly$summer_min_vpd$model)

rel_summer_min_vpd_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_summer_min_vpd_poly,
  raw_data = raw_data_summer_min_vpd_poly,
  response_var = response_var,
  title = "Minimum VPD",
  y_label = "VPDMin (kPa)"
)

rel_summer_min_vpd_emmeans_plot_poly


# Extract raw data and plot for Winter Max VPD
raw_data_winter_max_vpd_poly <- rel_vpd_model_list_poly$winter_max_vpd$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_max_95_vpd) %>%
  dplyr::rename(response_var = mean_daily_max_95_vpd)

rel_emm_winter_max_vpd_poly <- generate_rel_emmeans_df(rel_vpd_model_list_poly$winter_max_vpd$model)

rel_winter_max_vpd_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_max_vpd_poly,
  raw_data = raw_data_winter_max_vpd_poly,
  response_var = response_var,
  title = "Maximum VPD",
  y_label = "VPDMax (kPa)"
)

rel_winter_max_vpd_emmeans_plot_poly


# Extract raw data and plot for Winter Min VPD
raw_data_winter_min_vpd_poly <- rel_vpd_model_list_poly$winter_min_vpd$data %>%
  dplyr::select(relative_height_perc, forest_type, mean_daily_min_05_vpd) %>%
  dplyr::rename(response_var = mean_daily_min_05_vpd)

rel_emm_winter_min_vpd_poly <- generate_rel_emmeans_df(rel_vpd_model_list_poly$winter_min_vpd$model)

rel_winter_min_vpd_emmeans_plot_poly <- plot_rel_emmeans(
  emm_df = rel_emm_winter_min_vpd_poly,
  raw_data = raw_data_winter_min_vpd_poly,
  response_var = response_var,
  title = "Minimum VPD",
  y_label = "VPDMin (kPa)"
)

rel_winter_min_vpd_emmeans_plot_poly



# Adjust the size of axis titles, axis text, and plot titles for the _plot_poly emmeans plots
# Define your custom theme
theme_emmeans <- theme(
  axis.title = element_text(size = 8),
  axis.text  = element_text(size = 7),
  plot.title = element_text(size = 9),
  aspect.ratio = 1
)

rel_summer_max_temp_emmeans_plot_poly <- rel_summer_max_temp_emmeans_plot_poly + theme_emmeans
rel_summer_min_temp_emmeans_plot_poly <- rel_summer_min_temp_emmeans_plot_poly + theme_emmeans
rel_winter_max_temp_emmeans_plot_poly <- rel_winter_max_temp_emmeans_plot_poly + theme_emmeans
rel_winter_min_temp_emmeans_plot_poly <- rel_winter_min_temp_emmeans_plot_poly + theme_emmeans

rel_summer_max_vpd_emmeans_plot_poly <- rel_summer_max_vpd_emmeans_plot_poly + theme_emmeans
rel_summer_min_vpd_emmeans_plot_poly <- rel_summer_min_vpd_emmeans_plot_poly + theme_emmeans
rel_winter_max_vpd_emmeans_plot_poly <- rel_winter_max_vpd_emmeans_plot_poly + theme_emmeans
rel_winter_min_vpd_emmeans_plot_poly <- rel_winter_min_vpd_emmeans_plot_poly + theme_emmeans

rel_summer_wr_emmeans_plot_poly <- rel_summer_wr_emmeans_plot_poly + theme_emmeans
rel_summer_cr_emmeans_plot_poly <- rel_summer_cr_emmeans_plot_poly + theme_emmeans
rel_winter_wr_emmeans_plot_poly <- rel_winter_wr_emmeans_plot_poly + theme_emmeans
rel_winter_cr_emmeans_plot_poly <- rel_winter_cr_emmeans_plot_poly + theme_emmeans

rel_summer_ch90_emmeans_plot_poly <- rel_summer_ch90_emmeans_plot_poly + theme_emmeans
rel_summer_ch10_emmeans_plot_poly <- rel_summer_ch10_emmeans_plot_poly + theme_emmeans
rel_winter_ch90_emmeans_plot_poly <- rel_winter_ch90_emmeans_plot_poly + theme_emmeans
rel_winter_ch10_emmeans_plot_poly <- rel_winter_ch10_emmeans_plot_poly + theme_emmeans


#adjust plot tick for y axis so aligned
#temp
rel_summer_min_temp_emmeans_plot_poly <- rel_summer_min_temp_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 1))

#vpd
rel_winter_min_vpd_emmeans_plot_poly <- rel_winter_min_vpd_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01))

#rates
rel_winter_wr_emmeans_plot_poly <- rel_winter_wr_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.5))

rel_winter_cr_emmeans_plot_poly <- rel_winter_cr_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.5))

#hours
rel_summer_ch90_emmeans_plot_poly <- rel_summer_ch90_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

rel_summer_ch10_emmeans_plot_poly <- rel_summer_ch10_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

rel_winter_ch90_emmeans_plot_poly <- rel_winter_ch90_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

rel_winter_ch10_emmeans_plot_poly <- rel_winter_ch10_emmeans_plot_poly +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1))

rel_em_poly_plots <- list(
  rel_summer_max_temp_emmeans_plot_poly,
  rel_summer_min_temp_emmeans_plot_poly,
  rel_winter_max_temp_emmeans_plot_poly,
  rel_winter_min_temp_emmeans_plot_poly,
  rel_summer_max_vpd_emmeans_plot_poly,
  rel_summer_min_vpd_emmeans_plot_poly,
  rel_winter_max_vpd_emmeans_plot_poly,
  rel_winter_min_vpd_emmeans_plot_poly,
  rel_summer_wr_emmeans_plot_poly,
  rel_summer_cr_emmeans_plot_poly,
  rel_winter_wr_emmeans_plot_poly,
  rel_winter_cr_emmeans_plot_poly,
  rel_summer_ch90_emmeans_plot_poly,
  rel_summer_ch10_emmeans_plot_poly,
  rel_winter_ch90_emmeans_plot_poly,
  rel_winter_ch10_emmeans_plot_poly)

#custom theme
theme_emmeans <- theme_minimal() +
  theme(
    text = element_text(color = "black"),                   # base color for all text
    axis.title = element_text(size = 11),    # axis titles slightly bigger and bold
    axis.text  = element_text(size = 10, color = "black"),                   # axis tick labels
    strip.text = element_text(size = 11),    # facet labels
    plot.title = element_text(size = 12, hjust = 0.5),   # main plot title
    plot.subtitle = element_text(size = 12, hjust = 0.5),  # subtitle
    legend.title = element_text(size = 11),  # legend title
    legend.text  = element_text(size = 10),                # legend labels
    legend.position = "bottom",                            # place legend below combined plot
    panel.grid.major = element_line(color = "grey80"),     # optional: nicer grid lines
    panel.grid.minor = element_line(color = "grey90")      # optional: finer grid lines
  )


rel_em_poly_plots <- lapply(rel_em_poly_plots, function(p) {
  p + 
    theme_emmeans
})

remove_x_axis <- function(p) {
  p + theme(
    axis.title.x = element_blank(),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )
}

# Apply to top 3 rows (first 12 plots)
rel_em_poly_plots[1:12] <- lapply(rel_em_poly_plots[1:12], remove_x_axis)


rel_emm_poly_plots <- wrap_plots(rel_em_poly_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

rel_emm_poly_plots

column_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 2, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    annotate("text", x = 3, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 4, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    coord_cartesian(xlim = c(0.65, 4.35), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

group_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1.5, y = 1, label = "Summer", size = 6, fontface = "bold") +
    annotate("text", x = 3.5, y = 1, label = "Winter", size = 6, fontface = "bold") +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

final_emmeans_rel_poly_plot <-
  group_titles /
  column_titles /
  rel_emm_poly_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

final_emmeans_rel_poly_plot

# Relative Height Predicted Values at 0%, 50%, 100% -----------------------

#combine relative height models into list
rel_models_poly <- list(
  rel_summer_mean_daily_max_temp_model_poly,
  rel_summer_mean_daily_min_temp_model_poly,
  rel_winter_mean_daily_max_temp_model_poly,
  rel_winter_mean_daily_min_temp_model_poly,
  rel_summer_mean_daily_max_vpd_model_poly,
  rel_summer_mean_daily_min_vpd_model_poly,
  rel_winter_mean_daily_max_vpd_model_poly,
  rel_winter_mean_daily_min_vpd_model_poly,
  rel_summer_mean_daily_warming_rate_model_poly,
  rel_summer_mean_daily_cooling_rate_model_poly,
  rel_winter_mean_daily_warming_rate_model_poly,
  rel_winter_mean_daily_cooling_rate_model_poly,
  rel_summer_mean_daily_above_90_model_poly,
  rel_summer_mean_daily_below_10_model_poly,
  rel_winter_mean_daily_above_90_model_poly,
  rel_winter_mean_daily_below_10_model_poly
)

rel_model_poly_names <- c(
  "summer_max_temp", "summer_min_temp",
  "winter_max_temp", "winter_min_temp",
  "summer_max_vpd", "summer_min_vpd",
  "winter_max_vpd", "winter_min_vpd",
  "summer_warming_rate", "summer_cooling_rate",
  "winter_warming_rate", "winter_cooling_rate",
  "summer_above_90", "summer_below_10",
  "winter_above_90", "winter_below_10"
)

# function to extract predicted values (+ CI) at 0%, 50%, 100% relative height
get_rel_predictions <- function(model, heights = c(0, 50, 100)) {
  emm <- emmeans(
    object = model,
    specs  = ~ forest_type | relative_height_perc,
    at     = list(relative_height_perc = heights)
  )
  as.data.frame(emm)
}

# Apply across all models 
results_rel_predictions <- lapply(seq_along(rel_models_poly), function(i) {
  get_rel_predictions(rel_models_poly[[i]]) %>%
    mutate(model = rel_model_poly_names[i])
}) %>%
  bind_rows()

#add metadata, labels, and units
results_rel_predictions <- results_rel_predictions %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = case_when(
      model == "summer_max_temp"     ~ "Daytime Maximum Temperature",
      model == "summer_min_temp"     ~ "Nighttime Minimum Temperature",
      model == "winter_max_temp"     ~ "Daytime Maximum Temperature",
      model == "winter_min_temp"     ~ "Nighttime Minimum Temperature",
      model == "summer_warming_rate" ~ "Daytime Warming Rate",
      model == "summer_cooling_rate" ~ "Nighttime Cooling Rate",
      model == "winter_warming_rate" ~ "Daytime Warming Rate",
      model == "winter_cooling_rate" ~ "Nighttime Cooling Rate",
      model == "summer_above_90"     ~ "Hours Hot",
      model == "summer_below_10"     ~ "Hours Cold",
      model == "winter_above_90"     ~ "Hours Hot",
      model == "winter_below_10"     ~ "Hours Cold",
      model == "summer_max_vpd"      ~ "Daytime Maximum VPD",
      model == "summer_min_vpd"      ~ "Nighttime Minimum VPD",
      model == "winter_max_vpd"      ~ "Daytime Maximum VPD",
      model == "winter_min_vpd"      ~ "Nighttime Minimum VPD",
      TRUE ~ model
    ),
    `Age class` = case_when(
      forest_type == "Old Growth"    ~ "Old-growth",
      forest_type == "Second Growth" ~ "Second-growth",
      TRUE ~ forest_type
    ),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ ""
    ),
    `Relative height (%)` = relative_height_perc,
    `Predicted value (CI)` = paste0(
      formatC(round(emmean, 2), format = "f", digits = 2),
      " (",
      formatC(round(lower.CL, 2), format = "f", digits = 2),
      "–",
      formatC(round(upper.CL, 2), format = "f", digits = 2),
      ")"
    ),
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    )
  ) %>%
  dplyr::select(Season, Model, `Age class`, `Relative height (%)`, `Predicted value (CI)`, Units) %>%
  arrange(Season, Model, `Age class`, `Relative height (%)`)



# Relative Height Difference Table (Top - Base canopy) -----------------------

#Function to get Top (100%) - Base (0%) contrast per forest type
get_rel_diff <- function(model) {
  emm <- emmeans(
    object = model,
    specs  = ~ relative_height_perc | forest_type,
    at     = list(relative_height_perc = c(0, 100))
  )
  
  # revpairwise gives (100% - 0%), i.e. Top - Base
  contr <- contrast(emm, method = "revpairwise", by = "forest_type")
  
  as.data.frame(confint(contr))
}

#Apply across all relative-height poly models
results_rel_diff <- lapply(seq_along(rel_models_poly), function(i) {
  get_rel_diff(rel_models_poly[[i]]) %>%
    mutate(model = rel_model_poly_names[i])
}) %>%
  bind_rows()

#Add metadata, labels, and units
results_rel_diff <- results_rel_diff %>%
  mutate(
    Season = case_when(
      str_starts(model, "summer_") ~ "Summer",
      str_starts(model, "winter_") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = case_when(
      model == "summer_max_temp"     ~ "Daytime Maximum Temperature",
      model == "summer_min_temp"     ~ "Nighttime Minimum Temperature",
      model == "winter_max_temp"     ~ "Daytime Maximum Temperature",
      model == "winter_min_temp"     ~ "Nighttime Minimum Temperature",
      model == "summer_warming_rate" ~ "Daytime Warming Rate",
      model == "summer_cooling_rate" ~ "Nighttime Cooling Rate",
      model == "winter_warming_rate" ~ "Daytime Warming Rate",
      model == "winter_cooling_rate" ~ "Nighttime Cooling Rate",
      model == "summer_above_90"     ~ "Hours Hot",
      model == "summer_below_10"     ~ "Hours Cold",
      model == "winter_above_90"     ~ "Hours Hot",
      model == "winter_below_10"     ~ "Hours Cold",
      model == "summer_max_vpd"      ~ "Daytime Maximum VPD",
      model == "summer_min_vpd"      ~ "Nighttime Minimum VPD",
      model == "winter_max_vpd"      ~ "Daytime Maximum VPD",
      model == "winter_min_vpd"      ~ "Nighttime Minimum VPD",
      TRUE ~ model
    ),
    `Age class` = case_when(
      forest_type == "Old Growth"    ~ "Old-growth",
      forest_type == "Second Growth" ~ "Second-growth",
      TRUE ~ forest_type
    ),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ ""
    ),
    Model = factor(
      Model,
      levels = c(
        "Daytime Maximum Temperature",
        "Nighttime Minimum Temperature",
        "Daytime Maximum VPD",
        "Nighttime Minimum VPD",
        "Daytime Warming Rate",
        "Nighttime Cooling Rate",
        "Hours Hot",
        "Hours Cold"
      )
    )
  )

#Plot 
facet_labels <- c(
  "Daytime Maximum Temperature" = "Daytime Maximum Temperature (°C)",
  "Nighttime Minimum Temperature" = "Nighttime Minimum Temperature (°C)",
  "Daytime Maximum VPD" = "Daytime Maximum VPD (kPa)",
  "Nighttime Minimum VPD" = "Nighttime Minimum VPD (kPa)",
  "Daytime Warming Rate" = "Daytime Warming Rate (°C/hour)",
  "Nighttime Cooling Rate" = "Nighttime Cooling Rate (°C/hour)",
  "Hours Hot" = "Hours Hot (hours/day)",
  "Hours Cold" = "Hours Cold (hours/day)"
)

rel_extremes_diff_plot <- ggplot(results_rel_diff, aes(Season, estimate, color = `Age class`)) +
  geom_point(size = 3, position = position_dodge(width = 0.3)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.2,
                position = position_dodge(width = 0.3)) +
  facet_wrap(~Model, scales = "free_y", ncol = 2, labeller = as_labeller(facet_labels)) +
  ylab("Difference in predicted values (Top - Base canopy)") +
  scale_color_manual(values = c("Old-growth" = og_vir_color, "Second-growth" = sg_vir_color)) +
  theme_minimal() +
  theme(strip.text = element_text(size = 11),
        axis.title.y = element_text(size = 11),
        axis.text = element_text(size = 10, color = "black"),
        legend.text = element_text(size = 10, color = "black"),
        legend.position = "bottom")

rel_extremes_diff_plot


#Final table
results_rel_diff_table <- results_rel_diff %>%
  mutate(across(c(estimate, lower.CL, upper.CL), ~round(., 2))) %>%
  rename(
    `Top - Base` = estimate,
    `CI Low`  = lower.CL,
    `CI High` = upper.CL
  ) %>%
  dplyr::select(Season, Model, `Age class`, `Top - Base`, Units, `CI Low`, `CI High`) %>%
  arrange(Season, Model, `Age class`)


#Relative height: OG vs SG contrast at 0% and 100%, all relative-height models
get_forest_type_diff_at_rel_height <- function(model, height) {
  emm <- emmeans(model, specs = ~ forest_type, at = list(relative_height_perc = height))
  contrast(emm, method = "revpairwise") %>%
    confint() %>%
    as.data.frame() %>%
    mutate(relative_height_perc = height)
}

rel_diffs <- lapply(seq_along(rel_models_poly), function(i) {
  bind_rows(
    get_forest_type_diff_at_rel_height(rel_models_poly[[i]], height = 0),
    get_forest_type_diff_at_rel_height(rel_models_poly[[i]], height = 100)
  ) %>%
    mutate(model = rel_model_poly_names[i])
}) %>%
  bind_rows()

rel_diffs


# Model Summary Tables ----------------------------------------------------
rel_extract_fixed_effects_poly <- function(name, model_entry) {
  model <- model_entry$model
  parts <- str_split(name, "_", simplify = TRUE)
  season <- parts[1]
  
  # Capitalize season names properly
  season <- case_when(
    season == "summer" ~ "Summer",
    season == "winter" ~ "Winter",
    TRUE ~ str_to_title(season)
  )
  
  # Define microclimate parameter
  parameter <- case_when(
    grepl("max", name, ignore.case = TRUE) & !grepl("vpd", name, ignore.case = TRUE) ~ "Daytime Maximum Temperature",
    grepl("min", name, ignore.case = TRUE) & !grepl("vpd", name, ignore.case = TRUE) ~ "Nighttime Minimum Temperature",
    grepl("wr", name, ignore.case = TRUE) ~ "Daytime Warming Rate",
    grepl("cr", name, ignore.case = TRUE) ~ "Nighttime Cooling Rate",
    grepl("90", name, ignore.case = TRUE) ~ "Number of Hours Hot",
    grepl("10", name, ignore.case = TRUE) ~ "Number of Hours Cold",
    grepl("vpd", name, ignore.case = TRUE) ~ case_when(
      grepl("max", name, ignore.case = TRUE) ~ "Daytime Maximum VPD",
      grepl("min", name, ignore.case = TRUE) ~ "Nighttime Minimum VPD",
      TRUE ~ "VPD"
    ),
    TRUE ~ name
  )
  
  # Extract fixed effects
  fixed_df <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)
  
  # Terms of interest for relative height polynomial models
  terms_of_interest <- c(
    "(Intercept)",
    "poly(relative_height_perc, 2, raw = TRUE)1",
    "poly(relative_height_perc, 2, raw = TRUE)2",
    "forest_typeSecond Growth",
    "poly(relative_height_perc, 2, raw = TRUE)1:forest_typeSecond Growth",
    "poly(relative_height_perc, 2, raw = TRUE)2:forest_typeSecond Growth"
  )
  
  # Filter and label effects
  fixed_filtered <- fixed_df %>%
    mutate(effect = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "poly(relative_height_perc, 2, raw = TRUE)1" ~ "Relative height (linear term)",
      term == "poly(relative_height_perc, 2, raw = TRUE)2" ~ "Relative height (quadratic term)",
      term == "forest_typeSecond Growth" ~ "Age class",
      term == "poly(relative_height_perc, 2, raw = TRUE)1:forest_typeSecond Growth" ~ 
        "Relative height (linear term) x age class",
      term == "poly(relative_height_perc, 2, raw = TRUE)2:forest_typeSecond Growth" ~ 
        "Relative height (quadratic term) x age class",
      TRUE ~ NA_character_
    )) %>%
    dplyr::select(effect, estimate, std.error, statistic, df, conf.low, conf.high, p.value) %>%
    mutate(season = season, parameter = parameter) %>%
    # Custom rounding: if rounding gives 0, use scientific notation
    mutate(across(
      c(estimate, std.error, conf.low, conf.high, statistic, df),
      ~ ifelse(abs(.) < 0.01 & . != 0,
               formatC(., format = "e", digits = 2),
               formatC(round(., 2), format = "f", digits = 2))
    )) %>%
    
    mutate(
      signif_marker = if_else(p.value < 0.05, "*", ""),
      p.value = case_when(
        p.value < 0.001 ~ "<0.001",
        TRUE ~ formatC(p.value, format = "f", digits = 3)
      ),
      p.value = paste0(p.value, signif_marker)
    )
  
  # Final renaming, ordering, and adding blank columns
  fixed_filtered <- fixed_filtered %>%
    rename(
      "Season" = "season",
      "Model" = "parameter",
      "Effect" = "effect",
      "Estimate" = "estimate",
      "SE" = "std.error",
      "t-stat" = "statistic",
      "DF" = "df",
      "CI High" = "conf.high",
      "CI Low" = "conf.low",
      "p-value" = "p.value"
    ) %>%
    mutate(
      `Similar form` = "",
      `Similar magnitude` = ""
    ) %>%
    dplyr::select(Season, Model, Effect, Estimate, SE, `t-stat`, DF, `CI High`, `CI Low`, `p-value`, `Similar form`, `Similar magnitude`)
  
  return(fixed_filtered)
}

## Min and Max Temperature -------------------------------------------------

# Create summaries for each model group with the updated function
rel_poly_temp_summary <- map2_dfr(names(rel_temp_model_list_poly), rel_temp_model_list_poly, rel_extract_fixed_effects_poly)

# Convert the summary to a gt table
rel_poly_temp_summary_table <- rel_poly_temp_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Temperature Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

## Warming and Cooling Rates -----------------------------------------------
# Create summaries for each model group with the updated function
rel_poly_rates_summary <- map2_dfr(names(rel_rates_model_list_poly), rel_rates_model_list_poly, rel_extract_fixed_effects_poly)

# Convert the summary to a gt table
rel_poly_rates_summary_table <- rel_poly_rates_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Rates Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

## Cumulative Hours -----------------------------------------------
# Create summaries for each model group with the updated function
rel_poly_cumulative_hours_summary <- map2_dfr(names(rel_cumulative_hours_model_list_poly), rel_cumulative_hours_model_list_poly, rel_extract_fixed_effects_poly)

# Convert the summary to a gt table
rel_poly_cumulative_hours_summary_table <- rel_poly_cumulative_hours_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial Cumulative Hours Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

## Min and Max VPD ---------------------------------------------------------
# Create summaries for each model group with the updated function
rel_poly_vpd_summary <- map2_dfr(names(rel_vpd_model_list_poly), rel_vpd_model_list_poly, rel_extract_fixed_effects_poly)

# Convert the summary to a gt table
rel_poly_vpd_summary_table <- rel_poly_vpd_summary %>%
  gt() %>%
  tab_header(
    title = "Polynomial VPD Model Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )



# Raw Data Plots -------------------------------------------------------
raw_data_theme <- function() {
  theme_minimal() +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text = element_text(color = "black", size = 14),
      axis.title = element_text(color = "black", size = 14),
      axis.text.x = element_text(vjust = 0.55),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14),
      plot.title = element_text(size = 16, hjust = 0.5)  # bold & centered
    )
}

#custom theme
custom_facet_theme <- theme(
  plot.title = element_text(size = 15, face = "bold", hjust = 0.5),  # bold and centered title
  strip.text = element_text(size = 13),               # facet/subplot titles larger
  axis.text = element_text(size = 11),                               # axes tick labels slightly smaller
  axis.title = element_text(size = 13),                              # axis titles slightly smaller
  legend.text = element_text(size = 12),                             # legend item text slightly smaller
  legend.title = element_text(size = 13),                            # legend title
  legend.position = "right"                                          # legend on the right
)
### Max and Min Temp ---------------------------------------------

# Combine winter and summer data
temp_rel_long <- bind_rows(
  winter_daily_temp %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_max_95, mean_daily_min_05) %>%
    pivot_longer(cols = c(mean_daily_max_95, mean_daily_min_05),
                 names_to = "Metric", values_to = "Temperature") %>%
    mutate(
      Season = "Winter",
      Panel = dplyr::recode(Metric,
                            mean_daily_max_95 = "Winter \nMean Daily Max.",
                            mean_daily_min_05 = "Winter \nMean Daily Min.")
    ),
  summer_daily_temp %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_max_95, mean_daily_min_05) %>%
    pivot_longer(cols = c(mean_daily_max_95, mean_daily_min_05),
                 names_to = "Metric", values_to = "Temperature") %>%
    mutate(
      Season = "Summer",
      Panel = dplyr::recode(Metric,
                            mean_daily_max_95 = "Summer \nMean Daily Max.",
                            mean_daily_min_05 = "Summer \nMean Daily Min.")
    )
)

#set facet order
temp_rel_long$Panel <- factor(temp_rel_long$Panel, levels = c(
  "Summer \nMean Daily Max.", "Summer \nMean Daily Min.",
  "Winter \nMean Daily Max.", "Winter \nMean Daily Min."
))

# Plot
facet_temp_rel_plot <- ggplot(temp_rel_long,
                              aes(x = relative_height_perc, y = Temperature,
                                  color = factor(pair_id),
                                  linetype = forest_type)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors, labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid", "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = 'Tree Pair', linetype = 'Age class') +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1)) +
  xlab("Relative Height (%)") +
  ylab("Temperature (°C)") +
  ggtitle("Temperature Raw Data Plots (Relative Height)") +
  raw_data_theme() +
  custom_facet_theme

facet_temp_rel_plot


### Daily Warming and Cooling Rate -------------------------------------
# Combine winter and summer warming/cooling data
wr_cr_long <- bind_rows(
  winter_warming_cooling_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_warming_rate, mean_daily_cooling_rate) %>%
    pivot_longer(
      cols = c(mean_daily_warming_rate, mean_daily_cooling_rate),
      names_to = "Metric",
      values_to = "Rate"
    ) %>%
    mutate(
      Season = "Winter",
      Panel = dplyr::recode(Metric,
                            mean_daily_warming_rate = "Winter \nMean Daily Warming Rate",
                            mean_daily_cooling_rate = "Winter \nMean Daily Cooling Rate")
    ),
  summer_warming_cooling_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_warming_rate, mean_daily_cooling_rate) %>%
    pivot_longer(
      cols = c(mean_daily_warming_rate, mean_daily_cooling_rate),
      names_to = "Metric",
      values_to = "Rate"
    ) %>%
    mutate(
      Season = "Summer",
      Panel = dplyr::recode(Metric,
                            mean_daily_warming_rate = "Summer \nMean Daily Warming Rate",
                            mean_daily_cooling_rate = "Summer \nMean Daily Cooling Rate")
    )
)

# Set facet order
wr_cr_long$Panel <- factor(wr_cr_long$Panel, levels = c(
  "Summer \nMean Daily Warming Rate", "Summer \nMean Daily Cooling Rate",
  "Winter \nMean Daily Warming Rate", "Winter \nMean Daily Cooling Rate"
))

# Plot
facet_wr_cr_plot <- ggplot(wr_cr_long,
                           aes(x = relative_height_perc, y = Rate,
                               color = factor(pair_id),
                               linetype = forest_type)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors, labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid", "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = 'Tree Pair', linetype = 'Age class') +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 0.25)) +
  xlab("Relative Height (%)") +
  ylab("Rate (Temp Change / Time)") +
  ggtitle("Warming/Cooling Rates (Relative Height)") +
  raw_data_theme() +
  custom_facet_theme

facet_wr_cr_plot


### Cumulative Hours --------------------------------------------------------
ch_long <- bind_rows(
  winter_cumulative_hours_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_hours_above_90, mean_daily_hours_below_10) %>%
    pivot_longer(
      cols = c(mean_daily_hours_above_90, mean_daily_hours_below_10),
      names_to = "Metric",
      values_to = "Hours"
    ) %>%
    mutate(
      Season = "Winter",
      Panel = dplyr::recode(Metric,
                            mean_daily_hours_above_90 = "Winter \nHours Above 90th Percentile",
                            mean_daily_hours_below_10 = "Winter \nHours Below 10th Percentile")
    ),
  summer_cumulative_hours_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_hours_above_90, mean_daily_hours_below_10) %>%
    pivot_longer(
      cols = c(mean_daily_hours_above_90, mean_daily_hours_below_10),
      names_to = "Metric",
      values_to = "Hours"
    ) %>%
    mutate(
      Season = "Summer",
      Panel = dplyr::recode(Metric,
                            mean_daily_hours_above_90 = "Summer \nHours Above 90th Percentile",
                            mean_daily_hours_below_10 = "Summer \nHours Below 10th Percentile")
    )
)

# Set facet order
ch_long$Panel <- factor(ch_long$Panel, levels = c(
  "Summer \nHours Above 90th Percentile", "Summer \nHours Below 10th Percentile",
  "Winter \nHours Above 90th Percentile", "Winter \nHours Below 10th Percentile"
))

# Plot
facet_ch_plot <- ggplot(ch_long,
                        aes(x = relative_height_perc, y = Hours,
                            color = factor(pair_id),
                            linetype = forest_type)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors, labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid", "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = 'Tree Pair', linetype = 'Age class') +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  scale_y_continuous(breaks = function(x) seq(floor(min(x)), ceiling(max(x)), by = 1)) +
  xlab("Relative Height (%)") +
  ylab("Cumulative Hours") +
  ggtitle("Cumulative Hours Above/Below Percentiles (Relative Height)") +
  raw_data_theme() +
  custom_facet_theme

facet_ch_plot

### Vapor Pressure Deficit --------------------------------------------------

vpd_long <- bind_rows(
  winter_vpd_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_max_95_vpd, mean_daily_min_05_vpd) %>%
    pivot_longer(
      cols = c(mean_daily_max_95_vpd, mean_daily_min_05_vpd),
      names_to = "Metric",
      values_to = "VPD"
    ) %>%
    mutate(
      Season = "Winter",
      Panel = dplyr::recode(Metric,
                            mean_daily_max_95_vpd = "Winter \nMean Daily Max VPD",
                            mean_daily_min_05_vpd = "Winter \nMean Daily Min VPD")
    ),
  summer_vpd_mean_daily %>%
    dplyr::select(pair_id, forest_type, relative_height_perc, mean_daily_max_95_vpd, mean_daily_min_05_vpd) %>%
    pivot_longer(
      cols = c(mean_daily_max_95_vpd, mean_daily_min_05_vpd),
      names_to = "Metric",
      values_to = "VPD"
    ) %>%
    mutate(
      Season = "Summer",
      Panel = dplyr::recode(Metric,
                            mean_daily_max_95_vpd = "Summer \nMean Daily Max VPD",
                            mean_daily_min_05_vpd = "Summer \nMean Daily Min VPD")
    )
)

# Set facet order
vpd_long$Panel <- factor(vpd_long$Panel, levels = c(
  "Summer \nMean Daily Max VPD", "Summer \nMean Daily Min VPD",
  "Winter \nMean Daily Max VPD", "Winter \nMean Daily Min VPD"
))

# Plot
facet_vpd_plot <- ggplot(vpd_long,
                         aes(x = relative_height_perc, y = VPD,
                             color = factor(pair_id),
                             linetype = forest_type)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = pair_colors, labels = pair_labels) +
  scale_linetype_manual(
    values = c("Old Growth" = "solid", "Second Growth" = "dashed"),
    labels = c("Old-growth", "Second-growth")
  ) +
  labs(color = 'Tree Pair', linetype = 'Age class') +
  facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  xlab("Relative Height (%)") +
  ylab("VPD") +
  ggtitle("Vapor Pressure Deficit (VPD) by Relative Height") +
  raw_data_theme() +
  custom_facet_theme

facet_vpd_plot

# LiDAR and Elevation Mechanistic Models ------------------------------------------------------

## Prepare Dataframes ----------------------------------------------------
mech_vars_df <- vert_tree_microclimate %>% 
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  dplyr::select(
    pair_id, tree, forest_type, strata, height_m, 
    elevation_m, lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m
  ) %>% 
  distinct()


# Define explicit join columns
join_cols <- c("tree", "pair_id", "forest_type", "strata", "height_m")

summer_daily_temp_mech <- summer_daily_temp %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m,
                mean_daily_max_95, mean_daily_min_05, elevation_m, 
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()

winter_daily_temp_mech <- winter_daily_temp %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m,
                mean_daily_max_95, mean_daily_min_05, elevation_m, 
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()

summer_warming_cooling_mean_daily_mech <- summer_warming_cooling_mean_daily %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc,
                mean_daily_warming_rate, mean_daily_cooling_rate,
                elevation_m, lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()


winter_warming_cooling_mean_daily_mech <- winter_warming_cooling_mean_daily %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc,
                mean_daily_warming_rate, mean_daily_cooling_rate,
                elevation_m, lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()


summer_cumulative_hours_mean_daily_mech <- summer_cumulative_hours_mean_daily %>%
  mutate(pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc,
                mean_daily_hours_above_90, mean_daily_hours_below_10, elevation_m, 
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()

winter_cumulative_hours_mean_daily_mech <- winter_cumulative_hours_mean_daily %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m, relative_height_perc,
                mean_daily_hours_above_90, mean_daily_hours_below_10, elevation_m,
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()


summer_vpd_mean_daily_mech <- summer_vpd_mean_daily %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m,
                mean_daily_max_95_vpd, mean_daily_min_05_vpd, elevation_m, 
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()

winter_vpd_mean_daily_mech <- winter_vpd_mean_daily %>%
  mutate(
    pair_id = as.factor(pair_id),
    tree = as.factor(tree),
    forest_type = as.factor(forest_type),
    height_m = as.numeric(height_m),
    strata = as.factor(strata)
  ) %>% 
  left_join(mech_vars_df, by = join_cols) %>%
  dplyr::select(tree, pair_id, forest_type, strata, height_m,
                mean_daily_max_95_vpd, mean_daily_min_05_vpd, elevation_m, 
                lidar_returns_above_5x5m, cumulative_lidar_returns_above_30m) %>%
  distinct()

#Scale Dataframes
scale_mech_df <- function(df) {
  df %>%
    ungroup() %>%
    mutate(
      lidar_returns_above_5x5m_z = scale(lidar_returns_above_5x5m)[,1], 
      cumulative_lidar_returns_above_30m_z = scale(cumulative_lidar_returns_above_30m)[,1],
      elevation_m_z = scale(elevation_m)[,1]
    )
}

summer_daily_temp_mech_scaled <- scale_mech_df(summer_daily_temp_mech)
winter_daily_temp_mech_scaled <- scale_mech_df(winter_daily_temp_mech)
summer_vpd_mean_daily_mech_scaled <- scale_mech_df(summer_vpd_mean_daily_mech)
winter_vpd_mean_daily_mech_scaled <- scale_mech_df(winter_vpd_mean_daily_mech)
summer_warming_cooling_mean_daily_mech_scaled <- scale_mech_df(summer_warming_cooling_mean_daily_mech)
winter_warming_cooling_mean_daily_mech_scaled <- scale_mech_df(winter_warming_cooling_mean_daily_mech)
summer_cumulative_hours_mean_daily_mech_scaled <- scale_mech_df(summer_cumulative_hours_mean_daily_mech)
winter_cumulative_hours_mean_daily_mech_scaled <- scale_mech_df(winter_cumulative_hours_mean_daily_mech)

summer_warming_cooling_mean_daily_mech_scaled_clean <- summer_warming_cooling_mean_daily_mech_scaled %>%
  drop_na(mean_daily_warming_rate, lidar_returns_above_5x5m_z, cumulative_lidar_returns_above_30m_z, elevation_m_z)

winter_warming_cooling_mean_daily_mech_scaled_clean <- winter_warming_cooling_mean_daily_mech_scaled %>%
  drop_na(mean_daily_warming_rate, lidar_returns_above_5x5m_z, cumulative_lidar_returns_above_30m_z, elevation_m_z)


## Interaction Models ------------------------------------------------------

# Summer Max Temp
intx_mech_scaled_summer_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Min Temp
intx_mech_scaled_summer_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Warming Rate
intx_mech_scaled_summer_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Cooling Rate
intx_mech_scaled_summer_cooling_rate_model <- lme(
  mean_daily_cooling_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Max VPD
intx_mech_scaled_summer_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Min VPD
intx_mech_scaled_summer_min_vpd_model <- lme(
  mean_daily_min_05_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Hours Above 90
intx_mech_scaled_summer_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Summer Hours Below 10
intx_mech_scaled_summer_below_10_model <- lme(
  mean_daily_hours_below_10 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Winter Max Temp
intx_mech_scaled_winter_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Min Temp
intx_mech_scaled_winter_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Warming Rate
intx_mech_scaled_winter_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Cooling Rate
intx_mech_scaled_winter_cooling_rate_model <- lme(
  mean_daily_cooling_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Max VPD
intx_mech_scaled_winter_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Min VPD
intx_mech_scaled_winter_min_vpd_model <- lme(
  mean_daily_min_05_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Hours Above 90
intx_mech_scaled_winter_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | pair_id/tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

# Winter Hours Below 10
intx_mech_scaled_winter_below_10_model <- lme(
  mean_daily_hours_below_10 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

#### Check Assumptions -------------------------------------------------------
#determine if explanatory variables are correlated

lidar_mech_expl_vars <- vert_tree_microclimate %>% 
  dplyr::select(elevation_m,
                lidar_returns_above_5x5m,cumulative_lidar_returns_above_30m) %>% 
  mutate(across(everything(), as.numeric))

# Create correlation matrix (pearson)
lidar_mech_expl_vars_corr_matrix <- cor(lidar_mech_expl_vars, use = "complete.obs")

# Modify row and column names for wrapping (replace "__" with line break)
colnames(lidar_mech_expl_vars_corr_matrix) <- gsub("__", "\n", colnames(lidar_mech_expl_vars_corr_matrix))
rownames(lidar_mech_expl_vars_corr_matrix) <- gsub("__", "\n", rownames(lidar_mech_expl_vars_corr_matrix))

lidar_mech_expl_vars_corr_plot <- ggcorrplot(lidar_mech_expl_vars_corr_matrix, 
                                             method = "square",    
                                             type = "lower",       
                                             lab = TRUE,           
                                             title = "Correlation Matrix for Mechanistic Explanatory Variables",
                                             lab_size = 3)

lidar_mech_expl_vars_corr_plot

#generate assumption plots
#predictor variables
intx_lidar_predictor_vars <- c("lidar_returns_above_5x5m_z", "cumulative_lidar_returns_above_30m_z", "elevation_m_z", "forest_type")

#assumption plot functions

intx_plot_qq <- function(df, residual_col, title) {
  qq <- qqnorm(df[[residual_col]], plot.it = FALSE)
  df$theoretical <- qq$x
  df$sample <- qq$y
  ggplot(df, aes(x = theoretical, y = sample)) +
    geom_point(aes(color = tree, shape = forest_type)) +
    geom_abline(slope = 1, intercept = 0, color = gray_color) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Theoretical Quantiles", y = "Sample Quantiles") +
    theme_minimal()
}

intx_plot_hist <- function(df, residual_col, title) {
  ggplot(df, aes(x = .data[[residual_col]])) +
    geom_histogram(
      aes(fill = forest_type, color = tree),
      bins = 20,
      position = "identity",
      size = 1.2
    ) +
    scale_color_manual(values = tree_colors) +
    scale_fill_manual(values = forest_fills) +
    labs(title = title, x = "Residuals", y = "Frequency") +
    theme_minimal()
}

intx_plot_rvf <- function(df, fitted_col, residual_col, title) {
  ggplot(df, aes(x = .data[[fitted_col]], y = .data[[residual_col]])) +
    geom_point(aes(color = tree, shape = forest_type), size = 2) +
    geom_hline(yintercept = 0, color = gray_color, linetype = "dashed", size = 1) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(title = title, x = "Fitted Values", y = "Residuals") +
    theme_minimal()
}

intx_plot_rv_predictor <- function(df, residual_col, predictor_col, title = NULL) {
  # Handle interactions like "x:forest_type"
  if (grepl(":", predictor_col)) {
    main_var <- strsplit(predictor_col, ":")[[1]][1]
    gg <- ggplot(df, aes(x = .data[[main_var]], y = .data[[residual_col]])) +
      geom_point(aes(color = tree, shape = forest_type), size = 2)
    xlabel <- paste(main_var, "by forest_type")
  } else {
    gg <- ggplot(df, aes(x = .data[[predictor_col]], y = .data[[residual_col]])) +
      geom_point(aes(color = tree, shape = forest_type), size = 2)
    xlabel <- predictor_col
  }
  
  gg +
    geom_hline(yintercept = 0, color = gray_color, linetype = "dashed", size = 1) +
    scale_color_manual(values = tree_colors) +
    scale_shape_manual(values = forest_shapes) +
    labs(
      title = ifelse(is.null(title), paste("Residuals vs", predictor_col), title),
      x = xlabel,
      y = "Residuals"
    ) +
    theme_minimal()
}

# Add residuals and fitted values to dfs for interaction models
intx_prepare_resid_df <- function(df, model, resid_type = "normalized") {
  df %>%
    mutate(
      residuals = residuals(model, type = resid_type),
      fitted_values = fitted(model)
    )
}

# Plot all assumption plots for interaction models
intx_plot_all_assumptions <- function(df, title_prefix, predictor_vars) {
  # Q-Q Plot
  p1 <- intx_plot_qq(df, "residuals", paste(title_prefix, "- Q-Q Plot"))
  print(p1); dev.flush()
  
  # Residual Histogram
  p2 <- intx_plot_hist(df, "residuals", paste(title_prefix, "- Residual Histogram"))
  print(p2); dev.flush()
  
  # Residuals vs Fitted
  p3 <- intx_plot_rvf(df, "fitted_values", "residuals", paste(title_prefix, "- Residuals vs Fitted"))
  print(p3); dev.flush()
  
  # Residuals vs Predictors
  for (pred in predictor_vars) {
    p <- intx_plot_rv_predictor(df, "residuals", pred, paste(title_prefix, "- Residuals vs", pred))
    print(p); dev.flush()
  }
}


#define model objects
intx_mech_models <- list(
  intx_summer_daily_temp_max = intx_mech_scaled_summer_mean_daily_max_temp_model,
  intx_summer_daily_temp_min = intx_mech_scaled_summer_mean_daily_min_temp_model,
  intx_summer_daily_temp_warming = intx_mech_scaled_summer_warming_rate_model,
  intx_summer_daily_temp_cooling = intx_mech_scaled_summer_cooling_rate_model,
  intx_summer_vpd_max = intx_mech_scaled_summer_max_vpd_model,
  intx_summer_vpd_min = intx_mech_scaled_summer_min_vpd_model,
  intx_summer_cum_hours_above_90 = intx_mech_scaled_summer_above_90_model,
  intx_summer_cum_hours_below_10 = intx_mech_scaled_summer_below_10_model,
  intx_winter_daily_temp_max = intx_mech_scaled_winter_mean_daily_max_temp_model,
  intx_winter_daily_temp_min = intx_mech_scaled_winter_mean_daily_min_temp_model,
  intx_winter_daily_temp_warming = intx_mech_scaled_winter_warming_rate_model,
  intx_winter_daily_temp_cooling = intx_mech_scaled_winter_cooling_rate_model,
  intx_winter_vpd_max = intx_mech_scaled_winter_max_vpd_model,
  intx_winter_vpd_min = intx_mech_scaled_winter_min_vpd_model,
  intx_winter_cum_hours_above_90 = intx_mech_scaled_winter_above_90_model,
  intx_winter_cum_hours_below_10 = intx_mech_scaled_winter_below_10_model
)


# --- Define the corresponding dataset for each model ---
intx_mech_model_data_lookup <- list(
  intx_summer_daily_temp_max = summer_daily_temp_mech_scaled,
  intx_summer_daily_temp_min = summer_daily_temp_mech_scaled,
  intx_summer_daily_temp_warming = summer_warming_cooling_mean_daily_mech_scaled_clean,
  intx_summer_daily_temp_cooling = summer_warming_cooling_mean_daily_mech_scaled_clean,
  intx_summer_vpd_max = summer_vpd_mean_daily_mech_scaled,
  intx_summer_vpd_min = summer_vpd_mean_daily_mech_scaled,
  intx_summer_cum_hours_above_90 = summer_cumulative_hours_mean_daily_mech_scaled,
  intx_summer_cum_hours_below_10 = summer_cumulative_hours_mean_daily_mech_scaled,
  intx_winter_daily_temp_max = winter_daily_temp_mech_scaled,
  intx_winter_daily_temp_min = winter_daily_temp_mech_scaled,
  intx_winter_daily_temp_warming = winter_warming_cooling_mean_daily_mech_scaled_clean,
  intx_winter_daily_temp_cooling = winter_warming_cooling_mean_daily_mech_scaled_clean,
  intx_winter_vpd_max = winter_vpd_mean_daily_mech_scaled,
  intx_winter_vpd_min = winter_vpd_mean_daily_mech_scaled,
  intx_winter_cum_hours_above_90 = winter_cumulative_hours_mean_daily_mech_scaled,
  intx_winter_cum_hours_below_10 = winter_cumulative_hours_mean_daily_mech_scaled
)

# Run assumption plots for interaction models
for (model_name in names(intx_mech_models)) {
  cat("Processing:", model_name, "\n")
  
  # Get the model and the corresponding dataset
  df <- intx_mech_model_data_lookup[[model_name]]
  model <- intx_mech_models[[model_name]]
  
  # Prepare residuals and fitted values
  resid_df <- intx_prepare_resid_df(df, model)
  
  # Generate all assumption plots
  intx_plot_all_assumptions(
    resid_df,
    title_prefix = paste("Model:", model_name),
    predictor_vars = intx_lidar_predictor_vars
  )
}

#### Log Transformations -----------------------------------------------------
# there are still some issues with assumption violations, so we need to log transform

#ensure only positive values 
sum(summer_warming_cooling_mean_daily_mech_scaled_clean$mean_daily_cooling_rate <= 0)
sum(winter_warming_cooling_mean_daily_mech_scaled_clean$mean_daily_cooling_rate <= 0)
sum(winter_cumulative_hours_mean_daily_mech_scaled$mean_daily_hours_below_10 <= 0)
sum(winter_vpd_mean_daily_mech_scaled$mean_daily_min_05_vpd <= 0)

#log transform
# Summer Cooling Rate (log)
intx_log_mech_scaled_summer_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Cooling Rate (log)
intx_log_mech_scaled_winter_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)


# Winter Min VPD (log)
intx_log_mech_scaled_winter_min_vpd_model <- lme(
  log(mean_daily_min_05_vpd) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Hours Below 10 (log)
intx_log_mech_scaled_winter_below_10_model <- lme(
  log(mean_daily_hours_below_10) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

# Generate assumption plots for interaction log models
intx_generate_log_assumption_plots <- function(df, title_prefix, predictors) {
  plots <- list()
  
  # Q-Q plot
  plots[["Q-Q Plot"]] <- intx_plot_qq(df, "residuals", paste(title_prefix, "- Q-Q Plot"))
  
  # Histogram
  plots[["Histogram"]] <- intx_plot_hist(df, "residuals", paste(title_prefix, "- Residual Histogram"))
  
  # Residuals vs Fitted
  plots[["Residuals vs Fitted"]] <- intx_plot_rvf(df, "fitted_values", "residuals", paste(title_prefix, "- Residuals vs Fitted"))
  
  # Residuals vs predictors
  for (pred in predictors) {
    key <- paste("Residuals vs", pred)
    plots[[key]] <- intx_plot_rv_predictor(df, "residuals", pred, paste(title_prefix, "-", key))
  }
  
  return(plots)
}


#define original and log transformed pairs for visual comparison
# Define interaction log and original model pairs for visual comparison
intx_original_log_model_pairs <- list(
  summer_cooling_rate = list(
    original_model = intx_mech_scaled_summer_cooling_rate_model,
    log_model = intx_log_mech_scaled_summer_cooling_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean
  ),
  winter_cooling_rate = list(
    original_model = intx_mech_scaled_winter_cooling_rate_model,
    log_model = intx_log_mech_scaled_winter_cooling_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean
  ),
  winter_vpd_min = list(
    original_model = intx_mech_scaled_winter_min_vpd_model,
    log_model = intx_log_mech_scaled_winter_min_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled
  ),
  winter_cum_hours_below_10 = list(
    original_model = intx_mech_scaled_winter_below_10_model,
    log_model = intx_log_mech_scaled_winter_below_10_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled
  )
)

# Run comparison for interaction original-log models
for (model_name in names(intx_original_log_model_pairs)) {
  cat("Comparing:", model_name, "\n")
  
  model_info <- intx_original_log_model_pairs[[model_name]]
  
  # Prepare residuals for both models
  original_df <- intx_prepare_resid_df(model_info$data, model_info$original_model)
  log_df <- intx_prepare_resid_df(model_info$data, model_info$log_model)
  
  # Generate assumption plots
  original_plots <- intx_generate_log_assumption_plots(
    original_df,
    paste("Original:", model_name),
    intx_lidar_predictor_vars
  )
  log_plots <- intx_generate_log_assumption_plots(
    log_df,
    paste("Log:", model_name),
    intx_lidar_predictor_vars
  )
  
  # Interleave plots: original then log for each diagnostic type
  for (plot_name in names(original_plots)) {
    cat("  Plotting:", plot_name, "\n")
    
    print(original_plots[[plot_name]])
    dev.flush()
    
    print(log_plots[[plot_name]])
    dev.flush()
  }
}


#### Model Summaries ---------------------------------------------------------

intx_predictors <- c(
  "lidar_returns_above_5x5m_z",
  "cumulative_lidar_returns_above_30m_z",
  "elevation_m_z",
  "forest_type"
)

#final mech models list with some original and some log transformed
final_mech_intx_models <- list(
  # --- Summer ---
  intx_summer_max_temp      = intx_mech_scaled_summer_mean_daily_max_temp_model,
  intx_summer_min_temp           = intx_mech_scaled_summer_mean_daily_min_temp_model,
  intx_summer_warming_rate       = intx_mech_scaled_summer_warming_rate_model,
  intx_summer_cooling_rate_log       = intx_log_mech_scaled_summer_cooling_rate_model,
  intx_summer_max_vpd        = intx_mech_scaled_summer_max_vpd_model,
  intx_summer_min_vpd            = intx_mech_scaled_summer_min_vpd_model,
  intx_summer_above_90           = intx_mech_scaled_summer_above_90_model,
  intx_summer_below_10           = intx_mech_scaled_summer_below_10_model,
  
  # --- Winter ---
  intx_winter_max_temp           = intx_mech_scaled_winter_mean_daily_max_temp_model,
  intx_winter_min_temp           = intx_mech_scaled_winter_mean_daily_min_temp_model,
  intx_winter_warming_rate       = intx_mech_scaled_winter_warming_rate_model,
  intx_winter_cooling_rate_log       = intx_log_mech_scaled_winter_cooling_rate_model,
  intx_winter_max_vpd            = intx_mech_scaled_winter_max_vpd_model,
  intx_winter_min_vpd_log        = intx_log_mech_scaled_winter_min_vpd_model,
  intx_winter_above_90           = intx_mech_scaled_winter_above_90_model,
  intx_winter_below_10_log       = intx_log_mech_scaled_winter_below_10_model
)


# Print full summaries of each interaction model one at a time
for (model_name in names(final_mech_intx_models)) {
  cat("\n\n==============================\n")
  cat("Summary of Model:", model_name, "\n")
  cat("==============================\n")
  print(summary(final_mech_intx_models[[model_name]]))
}


# Desired order and corresponding new names
predictor_order <- c(
  "(Intercept)",
  "forest_typeSecond Growth",
  "lidar_returns_above_5x5m_z",
  "cumulative_lidar_returns_above_30m_z",
  "elevation_m_z",
  "lidar_returns_above_5x5m_z:forest_typeSecond Growth",
  "forest_typeSecond Growth:cumulative_lidar_returns_above_30m_z"
)

predictor_new_names <- c(
  "(Intercept)",
  "Forest Type (Second Growth)",
  "Local Lidar Returns (5x5 m)",
  "Canopy Lidar Returns (30 m)",
  "Elevation",
  "Local Lidar x Forest Type",
  "Canopy Lidar x Forest Type"
)

# Create a named vector for renaming
rename_lookup <- setNames(predictor_new_names, predictor_order)

# Summarize all fixed effects, reorder, and rename
intx_mech_model_fixed_effects <- imap_dfr(final_mech_intx_models, ~ {
  coefs <- summary(.x)$tTable %>%
    as.data.frame() %>%
    rownames_to_column("predictor") %>%
    filter(predictor %in% predictor_order) %>%
    mutate(
      predictor = factor(predictor, levels = predictor_order),
      predictor = rename_lookup[as.character(predictor)]
    )
  
  coefs$model <- .y
  coefs
}, .id = "model_name") %>%
  arrange(model_name, predictor)


intx_extract_fixed_effects_mech <- function(name, model_entry) {
  
  model <- model_entry
  
  # Determine season
  Season <- case_when(
    str_detect(name, "summer") ~ "Summer",
    str_detect(name, "winter") ~ "Winter",
    TRUE ~ str_to_title(str_split(name, "_", simplify = TRUE)[1])
  )
  
  # Map model names to human-readable microclimate parameter names
  microclimate_map <- c(
    "intx_summer_max_temp" = "Daytime Maximum Temperature",
    "intx_summer_min_temp" = "Nighttime Minimum Temperature",
    "intx_summer_max_vpd" = "Daytime Maximum VPD",
    "intx_summer_min_vpd" = "Nighttime Minimum VPD",
    "intx_summer_warming_rate" = "Daytime Warming Rate",
    "intx_summer_cooling_rate_log" = "Nighttime Cooling Rate (Back-transformed)",
    "intx_summer_above_90" = "Number of Hours Hot",
    "intx_summer_below_10" = "Number of Hours Cold",
    "intx_winter_max_temp" = "Daytime Maximum Temperature",
    "intx_winter_min_temp" = "Nighttime Minimum Temperature",
    "intx_winter_max_vpd" = "Daytime Maximum VPD",
    "intx_winter_min_vpd_log" = "Nighttime Minimum VPD (Back-transformed)",
    "intx_winter_warming_rate" = "Daytime Warming Rate",
    "intx_winter_cooling_rate_log" = "Nighttime Cooling Rate (Back-transformed)",
    "intx_winter_above_90" = "Number of Hours Hot",
    "intx_winter_below_10_log" = "Number of Hours Cold (Back-transformed)"
  )
  
  # Ordered predictors for consistent display
  predictor_order <- c(
    "(Intercept)",
    "forest_typeSecond Growth",
    "lidar_returns_above_5x5m_z",
    "cumulative_lidar_returns_above_30m_z",
    "elevation_m_z",
    "lidar_returns_above_5x5m_z:forest_typeSecond Growth",
    "forest_typeSecond Growth:cumulative_lidar_returns_above_30m_z"
  )
  
  # Human-readable names for predictors
  predictor_names <- c(
    "(Intercept)" = "Intercept",
    "forest_typeSecond Growth" = "Age class (second-growth)",
    "lidar_returns_above_5x5m_z" = "Local LiDAR",
    "cumulative_lidar_returns_above_30m_z" = "Canopy LiDAR",
    "elevation_m_z" = "Elevation",
    "lidar_returns_above_5x5m_z:forest_typeSecond Growth" = "Local LiDAR x age class (second-growth)",
    "forest_typeSecond Growth:cumulative_lidar_returns_above_30m_z" = "Canopy LiDAR x age class (second-growth)"
  )
  
  # Extract fixed effects using broom.mixed
  fixed <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)
  
  fixed_filtered <- fixed %>%
    filter(term %in% predictor_order) %>%
    mutate(
      term = factor(term, levels = predictor_order),
      Effect = predictor_names[as.character(term)]
    ) %>% 
    arrange(term)
  
  # Detect log-transformed model
  is_log_model <- str_detect(name, "log")
  
  fixed_filtered <- fixed_filtered %>%
    mutate(
      `Back-transformed` = ifelse(is_log_model, "Yes", "No"),
      `Estimate interpretation` = ifelse(`Back-transformed` == "Yes", "Multiplicative", "Standard"),
      `Estimate (scaled)` = ifelse(`Back-transformed` == "Yes", round(exp(estimate), 2), round(estimate, 2)),
      `CI Low` = ifelse(`Back-transformed` == "Yes", round(exp(conf.low), 2), round(conf.low, 2)),
      `CI High` = ifelse(`Back-transformed` == "Yes", round(exp(conf.high), 2), round(conf.high, 2)),
      SE = round(std.error, 2),
      `t-stat` = round(statistic, 2),
      DF = round(df, 2),
      `p-value` = case_when(
        p.value < 0.001 ~ "<0.001*",
        p.value < 0.05  ~ paste0(formatC(p.value, format = "f", digits = 3), "*"),
        TRUE ~ formatC(p.value, format = "f", digits = 3)
      ),
      Season = Season,
      Model = if (name %in% names(microclimate_map)) microclimate_map[[name]] else name
    ) %>% 
    dplyr::select(
      Season,
      `Model`,
      Effect,
      `Estimate interpretation`,
      `Estimate (scaled)`,
      SE,
      `t-stat`,
      DF,
      `CI High`,
      `CI Low`,
      `p-value`,
      `Back-transformed`
    )
  
  return(fixed_filtered)
}

intx_mech_summary <- map2_dfr(names(final_mech_intx_models), final_mech_intx_models, intx_extract_fixed_effects_mech)



# Create a gt table and save it (update path accordingly)
intx_mech_summary_table <- intx_mech_summary %>%
  gt() %>%
  tab_header(
    title = "Mechanistic Model Fixed Effects Summary"
  ) %>%
  tab_spanner(
    label = "Confidence Interval",
    columns = c("CI Low", "CI High")
  )

#### Unscale Predictors ------------------------------------------------------
# Summer Max Temp
intx_mech_scaled_summer_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Min Temp
intx_mech_scaled_summer_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Warming Rate
intx_mech_scaled_summer_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Cooling Rate (log)
intx_log_mech_scaled_summer_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Max VPD
intx_mech_scaled_summer_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Min VPD
intx_mech_scaled_summer_min_vpd_model <- lme(
  mean_daily_min_05_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Hours Above 90
intx_mech_scaled_summer_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Summer Hours Below 10
intx_mech_scaled_summer_below_10_model <- lme(
  mean_daily_hours_below_10 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Winter Max Temp
intx_mech_scaled_winter_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Min Temp
intx_mech_scaled_winter_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Warming Rate
intx_mech_scaled_winter_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Cooling Rate (log)
intx_log_mech_scaled_winter_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Max VPD
intx_mech_scaled_winter_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Min VPD (log)
intx_log_mech_scaled_winter_min_vpd_model <- lme(
  log(mean_daily_min_05_vpd) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Hours Above 90
intx_mech_scaled_winter_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | pair_id/tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

# Winter Hours Below 10 (log)
intx_log_mech_scaled_winter_below_10_model <- lme(
  log(mean_daily_hours_below_10) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

intx_mech_model_list <- list(
  intx_summer_max_temp = list(
    model = intx_mech_scaled_summer_mean_daily_max_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_summer_min_temp = list(
    model = intx_mech_scaled_summer_mean_daily_min_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_summer_warming_rate = list(
    model = intx_mech_scaled_summer_warming_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_summer_cooling_rate_log = list(
    model = intx_log_mech_scaled_summer_cooling_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_summer_max_vpd = list(
    model = intx_mech_scaled_summer_max_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_summer_min_vpd = list(
    model = intx_mech_scaled_summer_min_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_min_05_vpd"
  ),
  intx_summer_hours_above_90 = list(
    model = intx_mech_scaled_summer_above_90_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_summer_hours_below_10 = list(
    model = intx_mech_scaled_summer_below_10_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_below_10"
  ),
  intx_winter_max_temp = list(
    model = intx_mech_scaled_winter_mean_daily_max_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_winter_min_temp = list(
    model = intx_mech_scaled_winter_mean_daily_min_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_winter_warming_rate = list(
    model = intx_mech_scaled_winter_warming_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_winter_cooling_rate_log = list(
    model = intx_log_mech_scaled_winter_cooling_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_winter_max_vpd = list(
    model = intx_mech_scaled_winter_max_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_winter_min_vpd_log = list(
    model = intx_log_mech_scaled_winter_min_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "log(mean_daily_min_05_vpd)"
  ),
  intx_winter_hours_above_90 = list(
    model = intx_mech_scaled_winter_above_90_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_winter_hours_below_10_log = list(
    model = intx_log_mech_scaled_winter_below_10_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "log(mean_daily_hours_below_10)"
  )
)

scaled_to_unscaled <- list(
  lidar_returns_above_5x5m_z = "lidar_returns_above_5x5m",
  cumulative_lidar_returns_above_30m_z = "cumulative_lidar_returns_above_30m",
  elevation_m_z = "elevation_m",
  forest_type = "forest_type"
)


predictors_scaled <- names(scaled_to_unscaled)

unscaled_dfs <- list(
  summer_daily_temp_mech = summer_daily_temp_mech,
  winter_daily_temp_mech = winter_daily_temp_mech,
  summer_vpd_mean_daily_mech = summer_vpd_mean_daily_mech,
  winter_vpd_mean_daily_mech = winter_vpd_mean_daily_mech,
  summer_warming_cooling_mean_daily_mech = summer_warming_cooling_mean_daily_mech,
  winter_warming_cooling_mean_daily_mech = winter_warming_cooling_mean_daily_mech,
  summer_cumulative_hours_mean_daily_mech = summer_cumulative_hours_mean_daily_mech,
  winter_cumulative_hours_mean_daily_mech = winter_cumulative_hours_mean_daily_mech
)
predictors <- unname(scaled_to_unscaled)

# Combine and compute mean & SD
combined_unscaled <- dplyr::bind_rows(unscaled_dfs)

numeric_predictors <- c("lidar_returns_above_5x5m", 
                        "cumulative_lidar_returns_above_30m", 
                        "elevation_m")

original_data <- lapply(numeric_predictors, function(var) {
  vals <- combined_unscaled[[var]]
  list(mean = mean(vals, na.rm = TRUE), sd = sd(vals, na.rm = TRUE))
})
names(original_data) <- numeric_predictors

extract_fixed_effects_unscaled <- function(model_name, model_entry, original_data_list, scaled_to_unscaled) {
  model <- model_entry$model
  original_data <- original_data_list[[model_name]]
  response_col <- model_entry$response_col
  is_log_model <- str_detect(response_col, "log")
  
  # tidy fixed effects (on model's native scale)
  fixed <- broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE)
  
  # initialize unscaled copies (will overwrite slopes / interactions below)
  fixed$estimate_unscaled <- fixed$estimate
  fixed$conf.low_unscaled <- fixed$conf.low
  fixed$conf.high_unscaled <- fixed$conf.high
  
  # Unscale numeric predictors (slopes)
  for (pred_scaled in names(scaled_to_unscaled)) {
    pred_unscaled <- scaled_to_unscaled[[pred_scaled]]
    if (pred_scaled %in% fixed$term) {
      sd_val <- sd(original_data[[pred_unscaled]], na.rm = TRUE)
      fixed$estimate_unscaled[fixed$term == pred_scaled]   <- fixed$estimate[fixed$term == pred_scaled]   / sd_val
      fixed$conf.low_unscaled[fixed$term == pred_scaled]   <- fixed$conf.low[fixed$term == pred_scaled]   / sd_val
      fixed$conf.high_unscaled[fixed$term == pred_scaled]  <- fixed$conf.high[fixed$term == pred_scaled]  / sd_val
    }
  }
  
  #  Unscale numeric x factor interactions (if one numeric part present)
  interaction_terms <- fixed$term[str_detect(fixed$term, ":")]
  for (term in interaction_terms) {
    parts <- str_split(term, ":", simplify = TRUE)
    numeric_part <- parts[parts %in% names(scaled_to_unscaled)]
    if (length(numeric_part) == 1) {
      sd_val <- sd(original_data[[scaled_to_unscaled[[numeric_part]]]], na.rm = TRUE)
      fixed$estimate_unscaled[fixed$term == term]  <- fixed$estimate[fixed$term == term]  / sd_val
      fixed$conf.low_unscaled[fixed$term == term]  <- fixed$conf.low[fixed$term == term]  / sd_val
      fixed$conf.high_unscaled[fixed$term == term] <- fixed$conf.high[fixed$term == term] / sd_val
    }
  }
  
  #  Adjust intercept for linear (non-log) models only
  if (!is_log_model) {
    intercept_row <- fixed$term == "(Intercept)"
    if (any(intercept_row)) {
      # only include numeric terms that are present in the model
      numeric_terms <- names(scaled_to_unscaled)[names(scaled_to_unscaled) %in% fixed$term]
      intercept_adjustment <- sum(
        sapply(numeric_terms, function(term) {
          mean_val <- mean(original_data[[scaled_to_unscaled[[term]]]], na.rm = TRUE)
          slope_unscaled <- fixed$estimate_unscaled[fixed$term == term]
          slope_unscaled * mean_val
        })
      )
      fixed$estimate_unscaled[intercept_row]   <- fixed$estimate[intercept_row]   - intercept_adjustment
      fixed$conf.low_unscaled[intercept_row]   <- fixed$conf.low[intercept_row]   - intercept_adjustment
      fixed$conf.high_unscaled[intercept_row]  <- fixed$conf.high[intercept_row]  - intercept_adjustment
    }
  }
  
  # back-transform for log models
  # produce both multiplicative per 1 SD (scaled) and  multiplicative per original unit (unscaled)
  if (is_log_model) {
    # multiplicative per 1 SD (use raw model estimate/conf from tidy)
    fixed$back_transformed_scaled      <- exp(fixed$estimate)
    fixed$back_transformed_low_scaled  <- exp(fixed$conf.low)
    fixed$back_transformed_high_scaled <- exp(fixed$conf.high)
    
    # multiplicative per original predictor unit (use the unscaled slope/conf)
    # (note: for intercept this is exp(estimate_unscaled) as well; interpret with caution)
    fixed$back_transformed_unscaled      <- exp(fixed$estimate_unscaled)
    fixed$back_transformed_low_unscaled  <- exp(fixed$conf.low_unscaled)
    fixed$back_transformed_high_unscaled <- exp(fixed$conf.high_unscaled)
  } else {
    fixed$back_transformed_scaled <- NA_real_
    fixed$back_transformed_low_scaled <- NA_real_
    fixed$back_transformed_high_scaled <- NA_real_
    fixed$back_transformed_unscaled <- NA_real_
    fixed$back_transformed_low_unscaled <- NA_real_
    fixed$back_transformed_high_unscaled <- NA_real_
  }
  
  fixed$model_name <- model_name
  return(fixed)
}

#data list
original_data_list <- list(
  intx_summer_max_temp = summer_daily_temp_mech,
  intx_summer_min_temp = summer_daily_temp_mech,
  intx_summer_warming_rate = summer_warming_cooling_mean_daily_mech,
  intx_summer_cooling_rate_log = summer_warming_cooling_mean_daily_mech,
  intx_summer_max_vpd = summer_vpd_mean_daily_mech,
  intx_summer_min_vpd = summer_vpd_mean_daily_mech,
  intx_summer_hours_above_90 = summer_cumulative_hours_mean_daily_mech,
  intx_summer_hours_below_10 = summer_cumulative_hours_mean_daily_mech,
  intx_winter_max_temp = winter_daily_temp_mech,
  intx_winter_min_temp = winter_daily_temp_mech,
  intx_winter_warming_rate = winter_warming_cooling_mean_daily_mech,
  intx_winter_cooling_rate_log = winter_warming_cooling_mean_daily_mech,
  intx_winter_max_vpd = winter_vpd_mean_daily_mech,
  intx_winter_min_vpd_log = winter_vpd_mean_daily_mech,
  intx_winter_hours_above_90 = winter_cumulative_hours_mean_daily_mech,
  intx_winter_hours_below_10_log = winter_cumulative_hours_mean_daily_mech
)

#Extract fixed effects for all models
fixed_effects_unscaled_list <- map(names(intx_mech_model_list), function(model_name) {
  extract_fixed_effects_unscaled(
    model_name = model_name,
    model_entry = intx_mech_model_list[[model_name]],
    original_data_list = original_data_list,
    scaled_to_unscaled = scaled_to_unscaled
  )
})

# Combine all into one data frame
fixed_effects_unscaled_df <- bind_rows(fixed_effects_unscaled_list)


#formatting
# Define the mapping of terms
clean_terms <- c(
  "(Intercept)" = "Intercept",
  "lidar_returns_above_5x5m_z" = "Local LiDAR",
  "forest_typeSecond Growth" = "Age class (second-growth)",
  "cumulative_lidar_returns_above_30m_z" = "Canopy LiDAR",
  "elevation_m_z" = "Elevation",
  "lidar_returns_above_5x5m_z:forest_typeSecond Growth" = "Local LiDAR x age class (second-growth)",
  "forest_typeSecond Growth:cumulative_lidar_returns_above_30m_z" = "Canopy LiDAR x age class (second-growth)"
)

predictor_order <- c(
  "Intercept",
  "Age class (second-growth)",
  "Local LiDAR",
  "Canopy LiDAR",
  "Elevation",
  "Local LiDAR x age class (second-growth)",
  "Canopy LiDAR x age class (second-growth)"
)

microclimate_map <- c(
  "intx_summer_max_temp" = "Daytime Maximum Temperature",
  "intx_summer_min_temp" = "Nighttime Minimum Temperature",
  "intx_summer_warming_rate" = "Daytime Warming Rate",
  "intx_summer_cooling_rate_log" = "Nighttime Cooling Rate (Back-transformed)",
  "intx_summer_max_vpd" = "Daytime Maximum VPD",
  "intx_summer_min_vpd" = "Nighttime Minimum VPD",
  "intx_summer_hours_above_90" = "Number of Hours Hot",
  "intx_summer_hours_below_10" = "Number of Hours Cold",
  "intx_winter_max_temp" = "Daytime Maximum Temperature",
  "intx_winter_min_temp" = "Nighttime Minimum Temperature",
  "intx_winter_warming_rate" = "Daytime Warming Rate",
  "intx_winter_cooling_rate_log" = "Nighttime Cooling Rate (Back-transformed)",
  "intx_winter_max_vpd" = "Daytime Maximum VPD",
  "intx_winter_min_vpd_log" = "Nighttime Minimum VPD (Back-transformed)",
  "intx_winter_hours_above_90" = "Number of Hours Hot",
  "intx_winter_hours_below_10_log" = "Number of Hours Cold (Back-transformed)"
)

intx_mech_summary_unscaled <- fixed_effects_unscaled_df %>%
  mutate(
    # term names
    term = dplyr::recode(as.character(term), !!!clean_terms),
    
    # flag for log / back-transformed models
    back_flag = !is.na(back_transformed_scaled),
    
    # UN-SCALED (report per original unit if log -> use back_transformed_unscaled)
    `Estimate (unscaled)` = ifelse(back_flag, back_transformed_unscaled, estimate_unscaled),
    `CI Low (unscaled)`   = ifelse(back_flag, back_transformed_low_unscaled, conf.low_unscaled),
    `CI High (unscaled)`  = ifelse(back_flag, back_transformed_high_unscaled, conf.high_unscaled),
    
    # SCALED (report per SD if log -> use back_transformed_scaled)
    `Estimate (scaled)` = ifelse(back_flag, back_transformed_scaled, estimate),
    `CI Low (scaled)`   = ifelse(back_flag, back_transformed_low_scaled, conf.low),
    `CI High (scaled)`  = ifelse(back_flag, back_transformed_high_scaled, conf.high),
    
    `Back-transformed` = ifelse(back_flag, "Yes", "No"),
    `Estimate interpretation` = ifelse(`Back-transformed` == "Yes", "Multiplicative", "Standard"),
    SE = std.error,
    `t-stat` = statistic,
    DF = df,
    p_num = p.value,
    `p-value` = ifelse(p_num < 0.001, "<0.001", formatC(p_num, format = "f", digits = 3)),
    `p-value` = ifelse(p_num < 0.05, paste0(`p-value`, "*"), `p-value`),
    Season = case_when(
      str_detect(model_name, "^intx_summer") ~ "Summer",
      str_detect(model_name, "^intx_winter") ~ "Winter",
      TRUE ~ NA_character_
    ),
    Model = coalesce(microclimate_map[model_name], model_name)
  ) %>%
  dplyr::select(
    Season, Model, term, `Estimate interpretation`,
    `Estimate (scaled)`, `CI Low (scaled)`, `CI High (scaled)`,
    `Estimate (unscaled)`, `CI Low (unscaled)`, `CI High (unscaled)`,
    SE, `t-stat`, DF, `p-value`, `Back-transformed`
  ) %>%
  rename(Effect = term) %>% 
  mutate(Effect = factor(Effect, levels = predictor_order)) %>%
  arrange(Season, Model, Effect)


#sci notation fxn
format_with_sci <- function(x, digits = 2) {
  ifelse(
    abs(x) < 10^-digits & x != 0, #small non-zero nums
    format(x, scientific = TRUE, digits = digits),
    format(round(x, digits = digits), nsmall = digits)
  )
}

intx_mech_summary_unscaled_units <- intx_mech_summary_unscaled %>%
  mutate(`Effect interpretation` = ifelse(`Back-transformed` == "Yes", "Multiplicative", "Additive")) %>%
  group_by(Season, Model) %>%
  mutate(`Baseline value` = first(`Estimate (unscaled)`[Effect == "Intercept"])) %>%
  ungroup() %>%
  mutate(
    `Δ 1-unit increase from baseline` = case_when(
      `Effect interpretation` == "Multiplicative" ~ `Baseline value` * `Estimate (unscaled)` - `Baseline value`,
      `Effect interpretation` == "Additive" ~ `Baseline value` + `Estimate (unscaled)` - `Baseline value`,
      TRUE ~ NA_real_
    ),
    `Δ 1% increase from baseline` = case_when(
      `Effect interpretation` == "Multiplicative" ~ 100 * ((`Baseline value` * `Estimate (unscaled)`) / `Baseline value` - 1),
      `Effect interpretation` == "Additive" ~ 100 * ((`Baseline value` + `Estimate (unscaled)`) - `Baseline value`) / `Baseline value`,
      TRUE ~ NA_real_
    )
  ) %>%
  mutate(
    `Baseline value` = if_else(Effect == "Intercept", "-", format_with_sci(`Baseline value`, 2)),
    `Δ 1-unit increase from baseline` = if_else(Effect == "Intercept", "-", format_with_sci(`Δ 1-unit increase from baseline`, 2)),
    `Δ 1% increase from baseline` = if_else(Effect == "Intercept", "-", format_with_sci(`Δ 1% increase from baseline`, 2)),
    `Estimate (unscaled)` = format_with_sci(`Estimate (unscaled)`, 2),
    `CI low (unscaled)` = format_with_sci(`CI Low (unscaled)`, 2),
    `CI high (unscaled)` = format_with_sci(`CI High (unscaled)`, 2),
    `Estimate (scaled)` = format_with_sci(`Estimate (scaled)`, 2),
    SE = format_with_sci(SE, 2),
    `t-stat` = format_with_sci(`t-stat`, 2)
  ) %>%
  mutate(
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate") ~ "°C/hour",
      str_detect(tolower(Model), "vpd") ~ "kPa",
      str_detect(tolower(Model), "hours") ~ "hours/day",
      TRUE ~ ""
    ),
    Units = if_else(Effect == "Intercept", "-", Units)
  ) %>%
  dplyr::select(
    Season, Model, Effect,
    `Effect interpretation`,
    `Estimate (unscaled)`,
    `CI low (unscaled)`, `CI high (unscaled)`,
    `Baseline value`,
    `Δ 1-unit increase from baseline`,
    Units,
    SE, `t-stat`, DF, `p-value`
  )


intx_mech_summary_unscaled_units_unrounded <- intx_mech_summary_unscaled %>%
  # Identify multiplicative vs additive
  mutate(`Effect interpretation` = ifelse(`Back-transformed` == "Yes", "Multiplicative", "Additive")) %>% 
  
  # Extract intercept as baseline per model & season (take first if multiple)
  group_by(Season, Model) %>%
  mutate(`Baseline value` = first(`Estimate (unscaled)`[Effect == "Intercept"])) %>%
  ungroup() %>%
  
  # Compute changes for 1-unit increase
  mutate(
    `Δ 1-unit increase from baseline` = case_when(
      `Effect interpretation` == "Multiplicative" ~ `Baseline value` * `Estimate (unscaled)` - `Baseline value`,
      `Effect interpretation` == "Additive"       ~ `Baseline value` + `Estimate (unscaled)` - `Baseline value`,
      TRUE ~ NA_real_
    ),
    `Δ 1% increase from baseline` = case_when(
      `Effect interpretation` == "Multiplicative" ~ 100 * ((`Baseline value` * `Estimate (unscaled)`) / `Baseline value` - 1),
      `Effect interpretation` == "Additive"       ~ 100 * ((`Baseline value` + `Estimate (unscaled)`) - `Baseline value`) / `Baseline value`,
      TRUE ~ NA_real_
    ),
    sig = ifelse(`p-value` < 0.05, "Yes", "No")
  ) %>%
  
  # Replace intercept values with "-" but keep all others numeric
  mutate(
    `Baseline value` = if_else(Effect == "Intercept", "-", as.character(`Baseline value`)),
    `Δ 1-unit increase from baseline` = if_else(Effect == "Intercept", "-", as.character(`Δ 1-unit increase from baseline`)),
    `Δ 1% increase from baseline` = if_else(Effect == "Intercept", "-", as.character(`Δ 1% increase from baseline`))
  ) %>%
  
  # Add Units column based on Model name
  mutate(
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate") ~ "°C/hour",
      str_detect(tolower(Model), "vpd") ~ "kPa",
      str_detect(tolower(Model), "hours") ~ "hours/day",
      TRUE ~ ""
    ),
    Units = if_else(Effect == "Intercept", "-", Units)
  ) %>%
  
  # Reorder/select columns
  dplyr::select(
    Season, Model, Effect,
    `Effect interpretation`,
    `Estimate (scaled)`, `Estimate (unscaled)`,
    `CI Low (unscaled)`, `CI High (unscaled)`,
    `Baseline value`,
    `Δ 1-unit increase from baseline`, `Δ 1% increase from baseline`,
    Units,
    SE, `t-stat`, DF, `p-value`, sig
  )


#### Contextualize Lidar ---------------------------------------------

summary_stats_lidar = mech_vars_df %>%
  group_by(forest_type) %>%
  summarise(
    mean_lidar = mean(lidar_returns_above_5x5m, na.rm = TRUE),
    sd_lidar = sd(lidar_returns_above_5x5m, na.rm = TRUE),
    min_lidar = min(lidar_returns_above_5x5m, na.rm = TRUE),
    max_lidar = max(lidar_returns_above_5x5m, na.rm = TRUE),
    range_lidar = max_lidar - min_lidar,
    n = n()
  )

summary_stats_cum_lidar = mech_vars_df %>%
  group_by(forest_type) %>%
  summarise(
    mean_cumulative_lidar = mean(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    sd_cumulative_lidar = sd(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    min_cumulative_lidar = min(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    max_cumulative_lidar = max(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    range_cumulative_lidar = max_cumulative_lidar - min_cumulative_lidar,
    n = n()
  )

summary_stats_lidar_height <- mech_vars_df %>%
  group_by(forest_type, strata) %>%
  summarise(
    mean_lidar = mean(lidar_returns_above_5x5m, na.rm = TRUE),
    sd_lidar   = sd(lidar_returns_above_5x5m, na.rm = TRUE),
    min_lidar  = min(lidar_returns_above_5x5m, na.rm = TRUE),
    q10_lidar  = quantile(lidar_returns_above_5x5m, 0.10, na.rm = TRUE),
    q25_lidar  = quantile(lidar_returns_above_5x5m, 0.25, na.rm = TRUE),
    median_lidar = quantile(lidar_returns_above_5x5m, 0.50, na.rm = TRUE),
    q75_lidar  = quantile(lidar_returns_above_5x5m, 0.75, na.rm = TRUE),
    q90_lidar  = quantile(lidar_returns_above_5x5m, 0.90, na.rm = TRUE),
    max_lidar  = max(lidar_returns_above_5x5m, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(strata_num = as.numeric(as.character(strata))) %>%
  arrange(forest_type, strata_num)


summary_stats_cum_lidar_height <- mech_vars_df %>%
  group_by(forest_type, strata) %>%
  summarise(
    mean_cumulative_lidar = mean(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    sd_cumulative_lidar   = sd(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    min_cumulative_lidar  = min(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    q10_cumulative_lidar  = quantile(cumulative_lidar_returns_above_30m, 0.10, na.rm = TRUE),
    q25_cumulative_lidar  = quantile(cumulative_lidar_returns_above_30m, 0.25, na.rm = TRUE),
    median_cumulative_lidar = quantile(cumulative_lidar_returns_above_30m, 0.50, na.rm = TRUE),
    q75_cumulative_lidar  = quantile(cumulative_lidar_returns_above_30m, 0.75, na.rm = TRUE),
    q90_cumulative_lidar  = quantile(cumulative_lidar_returns_above_30m, 0.90, na.rm = TRUE),
    max_cumulative_lidar  = max(cumulative_lidar_returns_above_30m, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>% 
  mutate(strata_num = as.numeric(as.character(strata))) %>%
  arrange(forest_type, strata_num)


# Hard-coded tree counts per height threshold (from manual tally of source data)
n_lookup <- tribble(
  ~strata_num, ~forest_type,     ~n_hardcoded,
  1.5,         "Old Growth",     7,
  1.5,         "Second Growth",  7,
  11.5,        "Old Growth",     7,
  11.5,        "Second Growth",  7,
  21.5,        "Old Growth",     7,
  21.5,        "Second Growth",  7,
  31.5,        "Old Growth",     7,
  31.5,        "Second Growth",  6,
  41.5,        "Old Growth",     7,
  41.5,        "Second Growth",  2,
  51.5,        "Old Growth",     6,
  51.5,        "Second Growth",  0,
  61.5,        "Old Growth",     5,
  61.5,        "Second Growth",  0,
  71.5,        "Old Growth",     2,
  71.5,        "Second Growth",  0,
  81.5,        "Old Growth",     2,
  81.5,        "Second Growth",  0
)


# x-axis is capped at 180; put n= labels flush against the right edge
x_axis_max <- 180
x_label_pos <- x_axis_max

label_data <- summary_stats_lidar_height %>%
  left_join(n_lookup, by = c("forest_type", "strata_num")) %>%
  mutate(
    label = paste0("n=", n_hardcoded),
    y_nudge = ifelse(forest_type == "Old Growth", strata_num + 1.2, strata_num - 1.2)
  )

lidar_returns_height_plot <- ggplot(
  summary_stats_lidar_height,
  aes(x = mean_lidar, y = strata_num, color = forest_type)) +
  geom_point(size = 3) +
  geom_path(aes(group = forest_type), linewidth = 1) +
  geom_errorbarh(aes(xmin = mean_lidar - sd_lidar,
                     xmax = mean_lidar + sd_lidar),
                 height = 0.8, alpha = 0.4) +
  geom_text(
    data = label_data,
    aes(x = x_label_pos, y = y_nudge, label = label, color = forest_type),
    hjust = 1, size = 3.2, show.legend = FALSE
  ) +
  scale_y_continuous(
    breaks = sort(unique(summary_stats_lidar_height$strata_num)),
    labels = sort(unique(summary_stats_lidar_height$strata))
  ) +
  scale_x_continuous(limits = c(0, x_axis_max), expand = expansion(mult = c(0.05, 0))) +
  scale_color_manual(
    values = c("Old Growth" = og_vir_color,
               "Second Growth" = sg_vir_color),
    labels = c("Old Growth" = "Old-growth",
               "Second Growth" = "Second-growth")
  ) +
  labs(
    x = "LiDAR returns",
    y = "Height (m)",
    color = "Age class",
    title = "Local LiDAR Returns"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom"
  )

lidar_returns_height_plot


# n= labels flush against the right edge of the cumulative returns plot
x_axis_max_cum <- max(summary_stats_cum_lidar_height$mean_cumulative_lidar +
                        summary_stats_cum_lidar_height$sd_cumulative_lidar,
                      na.rm = TRUE) * 1.05

label_data_cum <- summary_stats_cum_lidar_height %>%
  left_join(n_lookup, by = c("forest_type", "strata_num")) %>%
  mutate(
    label = paste0("n=", n_hardcoded),
    y_nudge = ifelse(forest_type == "Old Growth", strata_num + 1.2, strata_num - 1.2)
  )

cum_lidar_returns_height_plot = ggplot(
  summary_stats_cum_lidar_height, 
  aes(x = mean_cumulative_lidar, y = strata_num, color = forest_type)) +
  geom_point(size = 3) +
  geom_line(aes(group = forest_type), linewidth = 1) +
  geom_errorbarh(aes(xmin = mean_cumulative_lidar - sd_cumulative_lidar,
                     xmax = mean_cumulative_lidar + sd_cumulative_lidar),
                 height = 0.8, alpha = 0.4) +
  geom_text(
    data = label_data_cum,
    aes(x = x_axis_max_cum, y = y_nudge, label = label, color = forest_type),
    hjust = 1, size = 3.2, show.legend = FALSE
  ) +
  scale_y_continuous(
    breaks = sort(unique(summary_stats_cum_lidar_height$strata_num)),
    labels = sort(unique(summary_stats_cum_lidar_height$strata))
  ) +
  scale_x_continuous(limits = c(0, x_axis_max_cum), expand = expansion(mult = c(0.05, 0))) +
  scale_color_manual(
    values = c("Old Growth" = og_vir_color,
               "Second Growth" = sg_vir_color),
    labels = c("Old Growth" = "Old-growth",
               "Second Growth" = "Second-growth")
  ) +
  labs(x = "Lidar Returns",
       y = "Height (m)",
       color = "Age Class",
       title = "Canopy Lidar Returns") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom"
  )

cum_lidar_returns_height_plot

lidar_violin_plot = ggplot(mech_vars_df, aes(x = forest_type, y = cumulative_lidar_returns_above_30m, fill = forest_type)) +
  geom_violin(alpha = 0.5) +
  geom_jitter(width = 0.1, alpha = 0.3, size = 1) +
  scale_fill_manual(
    values = c("Old Growth" = og_vir_color,
               "Second Growth" = sg_vir_color),
    labels = c("Old Growth" = "Old-growth",
               "Second Growth" = "Second-growth")
  ) +
  labs(fill = "Age Class", y = "Cumulative Lidar above 30 m", x = "") +
  theme_minimal(base_size = 14) +
  theme(
    axis.text = element_text(color = "black"),
  )

lidar_violin_plot



### Generate Prediction Plots -------------------------------------------------------------
#### Emmeans -----------------------------------------------------------------

intx_mech_model_list <- list(
  intx_summer_max_temp = list(
    model = intx_mech_scaled_summer_mean_daily_max_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_summer_min_temp = list(
    model = intx_mech_scaled_summer_mean_daily_min_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_summer_warming_rate = list(
    model = intx_mech_scaled_summer_warming_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_summer_cooling_rate_log = list(
    model = intx_log_mech_scaled_summer_cooling_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_summer_max_vpd = list(
    model = intx_mech_scaled_summer_max_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_summer_min_vpd = list(
    model = intx_mech_scaled_summer_min_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_min_05_vpd"
  ),
  intx_summer_hours_above_90 = list(
    model = intx_mech_scaled_summer_above_90_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_summer_hours_below_10 = list(
    model = intx_mech_scaled_summer_below_10_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_below_10"
  ),
  intx_winter_max_temp = list(
    model = intx_mech_scaled_winter_mean_daily_max_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_winter_min_temp = list(
    model = intx_mech_scaled_winter_mean_daily_min_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_winter_warming_rate = list(
    model = intx_mech_scaled_winter_warming_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_winter_cooling_rate_log = list(
    model = intx_log_mech_scaled_winter_cooling_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_winter_max_vpd = list(
    model = intx_mech_scaled_winter_max_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_winter_min_vpd_log = list(
    model = intx_log_mech_scaled_winter_min_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "log(mean_daily_min_05_vpd)"
  ),
  intx_winter_hours_above_90 = list(
    model = intx_mech_scaled_winter_above_90_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_winter_hours_below_10_log = list(
    model = intx_log_mech_scaled_winter_below_10_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "log(mean_daily_hours_below_10)"
  )
)

#rename axes for plots
# x axis labels (predictors)
x_axis_labels_map <- c(
  "lidar_returns_above_5x5m_z" = "Local Lidar (5 m radius)",
  "cumulative_lidar_returns_above_30m_z" = "Canopy Lidar (30 m radius)",
  "elevation_m_z" = "Elevation",
  "forest_type" = "Forest Type"
)

# y axis labels (response variables)
y_axis_labels_map <- c(
  "mean_daily_max_95" = "DTmax (°C)",
  "mean_daily_min_05" = "NTmin (°C)",
  "mean_daily_warming_rate" = "ΔDT (°C/hour)",
  "mean_daily_cooling_rate" = "ΔNT (°C/hour)",
  "log(mean_daily_cooling_rate) (back-transformed)" = "ΔNT (°C/hour) \n(back-transformed)",
  "mean_daily_max_95_vpd" = "VPDMax (kPa)",
  "mean_daily_min_05_vpd" = "VPDMin (kPa)",
  "log(mean_daily_min_05_vpd) (back-transformed)" = "VPDMin (kPa) \n(back-transformed)",
  "mean_daily_hours_above_90" = "CH > 90% (hrs/day)",
  "mean_daily_hours_below_10" = "CH < 10% (hrs/day)",
  "log(mean_daily_hours_below_10) (back-transformed)" = "CH < 10% (hrs/day) \n(back-transformed)"
)

title_labels_map <- c(
  "mean_daily_max_95" = "Maximum Temperature",
  "mean_daily_min_05" = "Minimum Temperature",
  "mean_daily_warming_rate" = "Warming Rate",
  "mean_daily_cooling_rate" = "Cooling Rate",
  "log(mean_daily_cooling_rate) (back-transformed)" = "Cooling Rate",
  "mean_daily_max_95_vpd" = "Maximum VPD",
  "mean_daily_min_05_vpd" = "Minimum VPD",
  "log(mean_daily_min_05_vpd) (back-transformed)" = "Minimum VPD",
  "mean_daily_hours_above_90" = "Hours Hot",
  "mean_daily_hours_below_10" = "Hours Cold",
  "log(mean_daily_hours_below_10) (back-transformed)" = "Hours Cold"
)

standard_theme <- theme(
  axis.title = element_text(size = 10),
  axis.text = element_text(size = 8),
  plot.title = element_text(size = 11, hjust = 0.5),  # centers title
  legend.title = element_text(size = 10),  # legend title formatting
  legend.text = element_text(size = 9)  # legend labels formatting
)


##### Standard Models ---------------------------------------------------------

# Function to generate EMM plots for a model
plot_intx_model_emm <- function(model_name, model_list, predictors,
                                x_axis_labels_map, y_axis_labels_map, title_labels_map) {
  
  model_info <- model_list[[model_name]]
  model <- model_info$model
  data <- model_info$data
  response_col <- model_info$response_col
  
  plots <- list()
  
  for (pred in predictors) {
    if (!pred %in% names(data)) next
    
    # Prepare sequence for numeric predictors
    pred_seq <- if (is.numeric(data[[pred]])) {
      seq(min(data[[pred]], na.rm = TRUE),
          max(data[[pred]], na.rm = TRUE),
          length.out = 50)
    } else {
      unique(data[[pred]])
    }
    
    at_list <- list()
    at_list[[pred]] <- pred_seq
    
    # ---- Check model terms ----
    model_terms <- attr(terms(model), "term.labels")
    has_interaction <- (paste(pred, "forest_type", sep=":") %in% model_terms) |
      (paste("forest_type", pred, sep=":") %in% model_terms)
    
    # ---- Decide specs ----
    specs <- pred
    if (pred == "forest_type" || has_interaction) {
      specs <- c(pred, "forest_type")
    }
    
    # ---- Run emmeans ----
    emm <- emmeans(model,
                   specs = specs,
                   at = at_list,
                   type = "link")
    emm_df <- as.data.frame(emm)
    
    # ---- Decide aesthetics ----
    color_aes <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    fill_aes  <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    group_aes <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    
    # ---- Plotting ----
    if (is.numeric(data[[pred]])) {
      if (is.null(color_aes)) {
        p <- ggplot() +
          geom_point(data = data, aes(x = !!sym(pred), y = !!sym(response_col)),
                     alpha = 0.5, size = 1.5, color = gray_color) +
          geom_line(data = emm_df, aes(x = !!sym(pred), y = emmean),
                    size = 1, color = black_color) +
          geom_ribbon(data = emm_df, aes(x = !!sym(pred), ymin = lower.CL, ymax = upper.CL),
                      alpha = 0.2, fill = black_color)
      } else {
        p <- ggplot() +
          geom_point(data = data,
                     aes_string(x = pred, y = response_col, color = color_aes),
                     alpha = 0.5, size = 1.5) +
          geom_line(data = emm_df,
                    aes_string(x = pred, y = "emmean", color = color_aes, group = group_aes),
                    size = 1) +
          geom_ribbon(data = emm_df,
                      aes_string(x = pred, ymin = "lower.CL", ymax = "upper.CL",
                                 fill = fill_aes, group = group_aes),
                      alpha = 0.2, color = NA)
      }
    } else {
      if (is.null(color_aes)) {
        p <- ggplot() +
          geom_jitter(data = data, aes(x = !!sym(pred), y = !!sym(response_col)),
                      width = 0.1, alpha = 0.5, size = 1.5, color = gray_color) +
          geom_point(data = emm_df, aes(x = !!sym(pred), y = emmean),
                     size = 3, position = position_dodge(width = 0.4), color = gray_color) +
          geom_errorbar(data = emm_df, aes(x = !!sym(pred), ymin = lower.CL, ymax = upper.CL),
                        width = 0.1, position = position_dodge(width = 0.4), size = 1, color = gray_color)
      } else {
        p <- ggplot() +
          geom_jitter(data = data,
                      aes_string(x = pred, y = response_col, color = color_aes),
                      width = 0.1, alpha = 0.5, size = 1.5) +
          geom_point(data = emm_df,
                     aes_string(x = pred, y = "emmean", color = color_aes),
                     size = 3, position = position_dodge(width = 0.4)) +
          geom_errorbar(data = emm_df,
                        aes_string(x = pred, ymin = "lower.CL", ymax = "upper.CL", color = color_aes),
                        width = 0.1, position = position_dodge(width = 0.4), size = 1)
      }
    }
    
    # ---- Common formatting ----
    p <- p +
      scale_color_manual(
        name = "Age Class",
        values = c(
          "Old Growth"    = og_vir_color,
          "Second Growth" = sg_vir_color
        ),
        labels = c(
          "Old Growth"    = "Old-growth",
          "Second Growth" = "Second-growth"
        ),
        guide = if (!is.null(color_aes)) "legend" else "none"
      ) +
      scale_fill_manual(
        name = "Age Class",
        values = c(
          "Old Growth"    = og_vir_color,
          "Second Growth" = sg_vir_color
        ),
        labels = c(
          "Old Growth"    = "Old-growth",
          "Second Growth" = "Second-growth"
        ),
        guide = if (!is.null(fill_aes)) "legend" else "none"
      )+
      labs(
        x = x_axis_labels_map[pred],
        y = y_axis_labels_map[response_col],
        title = title_labels_map[response_col],
        color = if (!is.null(color_aes)) "Age Class" else NULL,
        fill  = if (!is.null(fill_aes)) "Age Class" else NULL
      ) +
      theme_minimal() +
      standard_theme
    
    plots[[pred]] <- p
  }
  
  return(plots)
}


# Non-log models
intx_mech_model_list_nonlog <- intx_mech_model_list[!grepl("_log", names(intx_mech_model_list))]

# Plot non-log models
all_nonlog_plots <- list()
for (m in names(intx_mech_model_list_nonlog)) {
  all_nonlog_plots[[m]] <- plot_intx_model_emm(
    model_name = m,
    model_list = intx_mech_model_list_nonlog,
    predictors = intx_predictors,
    x_axis_labels_map = x_axis_labels_map,
    y_axis_labels_map = y_axis_labels_map,
    title_labels_map = title_labels_map
  )
}

# Print all plots
for (model_name in names(all_nonlog_plots)) {
  cat("Plots for model:", model_name, "\n")
  model_plots <- all_nonlog_plots[[model_name]]
  for (pred in names(model_plots)) {
    print(model_plots[[pred]])
  }
}


##### Log Models --------------------------------------------------------------
plot_intx_model_emm_log <- function(model_name, model_list, predictors,
                                    x_axis_labels_map, y_axis_labels_map, title_labels_map) {
  
  model_info <- model_list[[model_name]]
  model <- model_info$model
  data <- model_info$data
  
  # Extract original response variable from model formula
  resp_name <- all.vars(formula(model))[1]
  response_col <- resp_name
  
  plots <- list()
  
  # Raw data for plotting (original scale)
  data_plot <- data
  raw_points_available <- FALSE
  if (response_col %in% names(data_plot)) {
    raw_points_available <- TRUE
    if (!is.numeric(data_plot[[response_col]])) {
      data_plot[[response_col]] <- as.numeric(as.character(data_plot[[response_col]]))
    }
  } else {
    warning(paste("Original response column", response_col, "not found; raw points will be skipped"))
  }
  
  # Adjust y-axis label for back-transformed values
  if (grepl("_log", model_name)) {
    y_label <- paste0(y_axis_labels_map[response_col], " \n(back-transformed)")
  } else {
    y_label <- y_axis_labels_map[response_col]
  }
  
  for (pred in predictors) {
    if (!pred %in% names(data_plot)) next
    
    # Sequence for numeric predictors
    pred_seq <- if (is.numeric(data_plot[[pred]])) {
      seq(min(data_plot[[pred]], na.rm = TRUE),
          max(data_plot[[pred]], na.rm = TRUE),
          length.out = 50)
    } else {
      unique(data_plot[[pred]])
    }
    
    at_list <- list()
    at_list[[pred]] <- pred_seq
    
    # ---- Check model terms ----
    model_terms <- attr(terms(model), "term.labels")
    has_interaction <- (paste(pred, "forest_type", sep=":") %in% model_terms) |
      (paste("forest_type", pred, sep=":") %in% model_terms)
    
    # ---- Decide specs ----
    specs <- pred
    if (pred == "forest_type" || has_interaction) {
      specs <- c(pred, "forest_type")
    }
    
    # ---- Generate emmeans (on link scale) ----
    emm <- emmeans(model,
                   specs = specs,
                   at = at_list,
                   type = "link")
    emm_df <- as.data.frame(emm)
    
    # ---- Back-transform EMMs ----
    emm_df$emmean   <- exp(emm_df$emmean)
    emm_df$lower.CL <- exp(emm_df$lower.CL)
    emm_df$upper.CL <- exp(emm_df$upper.CL)
    
    y_col <- "emmean"
    
    # ---- Decide aesthetics ----
    color_aes <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    fill_aes  <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    group_aes <- if (pred == "forest_type" || has_interaction) "forest_type" else NULL
    
    # ---- Start ggplot ----
    p <- ggplot()
    
    # Raw points
    if (raw_points_available) {
      if (is.numeric(data_plot[[pred]])) {
        if (is.null(color_aes)) {
          p <- p + geom_point(
            data = data_plot,
            aes(x = !!sym(pred), y = !!sym(response_col)),
            alpha = 0.5, size = 1.5,
            color = gray_color
          )
        } else {
          p <- p + geom_point(
            data = data_plot,
            aes_string(x = pred, y = response_col, color = color_aes),
            alpha = 0.5, size = 1.5
          )
        }
      } else {
        if (is.null(color_aes)) {
          p <- p + geom_jitter(
            data = data_plot,
            aes(x = !!sym(pred), y = !!sym(response_col)),
            width = 0.1, alpha = 0.5, size = 1.5,
            color = gray_color
          )
        } else {
          p <- p + geom_jitter(
            data = data_plot,
            aes_string(x = pred, y = response_col, color = color_aes),
            width = 0.1, alpha = 0.5, size = 1.5
          )
        }
      }
    }
    
    # EMMs
    if (is.numeric(data_plot[[pred]])) {
      if (is.null(color_aes)) {
        p <- p +
          geom_line(
            data = emm_df,
            aes(x = !!sym(pred), y = !!sym(y_col)),
            size = 1,
            color = black_color
          ) +
          geom_ribbon(
            data = emm_df,
            aes(x = !!sym(pred), ymin = lower.CL, ymax = upper.CL),
            alpha = 0.2, fill = black_color
          )
      } else {
        p <- p +
          geom_line(
            data = emm_df,
            aes_string(x = pred, y = y_col, color = color_aes, group = group_aes),
            size = 1
          ) +
          geom_ribbon(
            data = emm_df,
            aes_string(x = pred, ymin = "lower.CL", ymax = "upper.CL",
                       fill = fill_aes, group = group_aes),
            alpha = 0.2, color = NA
          )
      }
    } else {
      if (is.null(color_aes)) {
        p <- p +
          geom_point(
            data = emm_df,
            aes(x = !!sym(pred), y = !!sym(y_col)),
            size = 3, position = position_dodge(width = 0.4),
            color = gray_color
          ) +
          geom_errorbar(
            data = emm_df,
            aes(x = !!sym(pred), ymin = lower.CL, ymax = upper.CL),
            width = 0.1, position = position_dodge(width = 0.4),
            size = 1, color = gray_color
          )
      } else {
        p <- p +
          geom_point(
            data = emm_df,
            aes_string(x = pred, y = y_col, color = color_aes),
            size = 3, position = position_dodge(width = 0.4)
          ) +
          geom_errorbar(
            data = emm_df,
            aes_string(x = pred, ymin = "lower.CL", ymax = "upper.CL", color = color_aes),
            width = 0.1, position = position_dodge(width = 0.4), size = 1
          )
      }
    }
    
    # ---- Common formatting ----
    p <- p +
      scale_color_manual(
        name = "Age Class",
        values = c(
          "Old Growth"    = og_vir_color,
          "Second Growth" = sg_vir_color
        ),
        labels = c(
          "Old Growth"    = "Old-growth",
          "Second Growth" = "Second-growth"
        ),
        guide = if (!is.null(color_aes)) "legend" else "none"
      )
    
    if (!is.null(fill_aes)) {
      p <- p +
        scale_fill_manual(
          name = "Age Class",
          values = c(
            "Old Growth"    = og_vir_color,
            "Second Growth" = sg_vir_color
          ),
          labels = c(
            "Old Growth"    = "Old-growth",
            "Second Growth" = "Second-growth"
          )
        )
    }
    
    p <- p +
      labs(
        x = x_axis_labels_map[pred],
        y = y_label,
        title = title_labels_map[response_col],
        color = if (!is.null(color_aes)) "Age Class" else NULL,
        fill  = if (!is.null(fill_aes)) "Age Class" else NULL
      ) +
      theme_minimal() +
      standard_theme
    
    
    plots[[pred]] <- p
  }
  
  return(plots)
}


# Example usage for log-transformed models
intx_mech_model_list_log <- intx_mech_model_list[grepl("_log", names(intx_mech_model_list))]

all_log_plots <- list()
for (m in names(intx_mech_model_list_log)) {
  all_log_plots[[m]] <- plot_intx_model_emm_log(
    model_name = m,
    model_list = intx_mech_model_list_log,
    predictors = intx_predictors,
    x_axis_labels_map = x_axis_labels_map,
    y_axis_labels_map = y_axis_labels_map,
    title_labels_map = title_labels_map
  )
}

# Print log-transformed plots
for (model_name in names(all_log_plots)) {
  cat("Plots for log model:", model_name, "\n")
  model_plots <- all_log_plots[[model_name]]
  for (pred in names(model_plots)) {
    print(model_plots[[pred]])
  }
}


#name each plot as standalone object
# Save standalone objects and print them for non-log models
for (model_name in names(all_nonlog_plots)) {
  model_plots <- all_nonlog_plots[[model_name]]
  for (pred in names(model_plots)) {
    # Construct standalone name: model_predictor_plot
    plot_name <- paste0(model_name, "_", pred, "_plot")
    assign(plot_name, model_plots[[pred]])
    
    # Print plot to screen
    cat("Printing:", plot_name, "\n")
    print(get(plot_name))
  }
}

# Save standalone objects and print them for log models
for (model_name in names(all_log_plots)) {
  model_plots <- all_log_plots[[model_name]]
  for (pred in names(model_plots)) {
    # Construct standalone name: model_predictor_plot
    plot_name <- paste0(model_name, "_", pred, "_plot")
    assign(plot_name, model_plots[[pred]])
    
    # Print plot to screen
    cat("Printing:", plot_name, "\n")
    print(get(plot_name))
  }
}


#### Combine Plots -----------------------------------------------------------
intx_temp_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend completely
  all_nonlog_plots$intx_summer_max_temp$cumulative_lidar_returns_above_30m_z +
    theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_summer_min_temp$cumulative_lidar_returns_above_30m_z +
    theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_max_temp$cumulative_lidar_returns_above_30m_z +
    theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_min_temp$cumulative_lidar_returns_above_30m_z +
    theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5 m) → keep legend (this one will be collected)
  all_nonlog_plots$intx_summer_max_temp$lidar_returns_above_5x5m_z + theme_emmeans,
  all_nonlog_plots$intx_summer_min_temp$lidar_returns_above_5x5m_z + theme_emmeans,
  all_nonlog_plots$intx_winter_max_temp$lidar_returns_above_5x5m_z + theme_emmeans,
  all_nonlog_plots$intx_winter_min_temp$lidar_returns_above_5x5m_z + theme_emmeans,
  
  # elevation → hide legend completely
  all_nonlog_plots$intx_summer_max_temp$elevation_m_z + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_summer_min_temp$elevation_m_z + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_max_temp$elevation_m_z + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_min_temp$elevation_m_z + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend completely
  all_nonlog_plots$intx_summer_max_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_summer_min_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_max_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_nonlog_plots$intx_winter_min_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# axis alignment
intx_temp_emm_plots[[1]] <- intx_temp_emm_plots[[1]] +
  scale_y_continuous(labels = scales::number_format(accuracy = 1))

# wrap — only one legend 
intx_temp_emm_plots <- wrap_plots(intx_temp_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# titles (redefined here so they can't be overwritten by later code)
column_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 2, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    annotate("text", x = 3, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 4, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    coord_cartesian(xlim = c(0.65, 4.35), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

group_titles <- wrap_elements(
  ggplot() +
    annotate("text", x = 1.5, y = 1, label = "Summer", size = 6, fontface = "bold") +
    annotate("text", x = 3.5, y = 1, label = "Winter", size = 6, fontface = "bold") +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

final_intx_temp_emm_plot <-
  group_titles /
  column_titles /
  intx_temp_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

final_intx_temp_emm_plot


# Define VPD plots with a single legend
vpd_intx_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend completely
  intx_summer_max_vpd_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_min_vpd_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_max_vpd_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_min_vpd_log_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5 m) → keep legend only for the first plot
  intx_summer_max_vpd_lidar_returns_above_5x5m_z_plot + theme_emmeans,
  intx_summer_min_vpd_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_max_vpd_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_min_vpd_log_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # elevation → hide legend completely
  intx_summer_max_vpd_elevation_m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_min_vpd_elevation_m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_max_vpd_elevation_m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_min_vpd_log_elevation_m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend completely
  intx_summer_max_vpd_forest_type_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_min_vpd_forest_type_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_max_vpd_forest_type_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_min_vpd_log_forest_type_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# Wrap plots with 4 columns, collect only one legend
combined_vpd_intx_emm_plot <- wrap_plots(vpd_intx_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# Optionally, add your group/column titles if needed:
final_combined_vpd_intx_emm_plot <- group_titles / column_titles / combined_vpd_intx_emm_plot +
  plot_layout(heights = c(0.025, 0.03, 1))

final_combined_vpd_intx_emm_plot

# Define warming/cooling plots with single legend
rate_intx_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  intx_summer_warming_rate_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_cooling_rate_log_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_warming_rate_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_cooling_rate_log_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5 m) → keep legend only for first plot
  intx_summer_warming_rate_lidar_returns_above_5x5m_z_plot + theme_emmeans,
  intx_summer_cooling_rate_log_lidar_returns_above_5x5m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_warming_rate_lidar_returns_above_5x5m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_cooling_rate_log_lidar_returns_above_5x5m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # elevation → hide legend
  intx_summer_warming_rate_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_cooling_rate_log_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_warming_rate_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_cooling_rate_log_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  intx_summer_warming_rate_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_cooling_rate_log_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_warming_rate_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_cooling_rate_log_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# Wrap plots with single legend
rate_intx_emm_plots <- wrap_plots(rate_intx_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# Add optional group/column titles if needed
final_rate_intx_emm_plot <- group_titles / column_titles / rate_intx_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

final_rate_intx_emm_plot

# CH plots with a single legend
hours_intx_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  intx_summer_hours_above_90_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_hours_below_10_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_above_90_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_below_10_log_cumulative_lidar_returns_above_30m_z_plot + 
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5 m) → keep legend only for first plot
  intx_summer_hours_above_90_lidar_returns_above_5x5m_z_plot + theme_emmeans,
  intx_summer_hours_below_10_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_above_90_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_below_10_log_lidar_returns_above_5x5m_z_plot + theme_emmeans + 
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # elevation → hide legend
  intx_summer_hours_above_90_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_hours_below_10_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_above_90_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_below_10_log_elevation_m_z_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  intx_summer_hours_above_90_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_summer_hours_below_10_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_above_90_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  intx_winter_hours_below_10_log_forest_type_plot + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# Wrap plots in 4×4 layout with single legend
hours_intx_emm_plots <- wrap_plots(hours_intx_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# Add group/column titles if needed
final_hours_intx_emm_plot <- group_titles / column_titles / hours_intx_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

final_hours_intx_emm_plot

## Generate Unscaled Prediction Plots ------------------------------------------------------------
#### Emmeans -----------------------------------------------------------------
# Summer Max Temp
## Generate Unscaled Prediction Plots ------------------------------------------------------------
#### Emmeans -----------------------------------------------------------------
# Summer Max Temp
intx_mech_scaled_summer_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Min Temp
intx_mech_scaled_summer_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_daily_temp_mech_scaled
)

# Summer Warming Rate
intx_mech_scaled_summer_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Cooling Rate (log)
intx_log_mech_scaled_summer_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = summer_warming_cooling_mean_daily_mech_scaled_clean
)

# Summer Max VPD
intx_mech_scaled_summer_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Min VPD
intx_mech_scaled_summer_min_vpd_model <- lme(
  mean_daily_min_05_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_vpd_mean_daily_mech_scaled
)

# Summer Hours Above 90
intx_mech_scaled_summer_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Summer Hours Below 10
intx_mech_scaled_summer_below_10_model <- lme(
  mean_daily_hours_below_10 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = summer_cumulative_hours_mean_daily_mech_scaled
)

# Winter Max Temp
intx_mech_scaled_winter_mean_daily_max_temp_model <- lme(
  mean_daily_max_95 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Min Temp
intx_mech_scaled_winter_mean_daily_min_temp_model <- lme(
  mean_daily_min_05 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_daily_temp_mech_scaled
)

# Winter Warming Rate
intx_mech_scaled_winter_warming_rate_model <- lme(
  mean_daily_warming_rate ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Cooling Rate (log)
intx_log_mech_scaled_winter_cooling_rate_model <- lme(
  log(mean_daily_cooling_rate) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_warming_cooling_mean_daily_mech_scaled_clean
)

# Winter Max VPD
intx_mech_scaled_winter_max_vpd_model <- lme(
  mean_daily_max_95_vpd ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Min VPD (log)
intx_log_mech_scaled_winter_min_vpd_model <- lme(
  log(mean_daily_min_05_vpd) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_vpd_mean_daily_mech_scaled
)

# Winter Hours Above 90
intx_mech_scaled_winter_above_90_model <- lme(
  mean_daily_hours_above_90 ~ lidar_returns_above_5x5m_z*forest_type + 
    cumulative_lidar_returns_above_30m_z*forest_type + 
    elevation_m_z,
  random = ~1 | pair_id/tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

# Winter Hours Below 10 (log)
intx_log_mech_scaled_winter_below_10_model <- lme(
  log(mean_daily_hours_below_10) ~ lidar_returns_above_5x5m_z*forest_type +
    cumulative_lidar_returns_above_30m_z*forest_type +
    elevation_m_z,
  random = ~1 | tree,
  data = winter_cumulative_hours_mean_daily_mech_scaled
)

intx_mech_model_list <- list(
  intx_summer_max_temp = list(
    model = intx_mech_scaled_summer_mean_daily_max_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_summer_min_temp = list(
    model = intx_mech_scaled_summer_mean_daily_min_temp_model,
    data = summer_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_summer_warming_rate = list(
    model = intx_mech_scaled_summer_warming_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_summer_cooling_rate_log = list(
    model = intx_log_mech_scaled_summer_cooling_rate_model,
    data = summer_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_summer_max_vpd = list(
    model = intx_mech_scaled_summer_max_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_summer_min_vpd = list(
    model = intx_mech_scaled_summer_min_vpd_model,
    data = summer_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_min_05_vpd"
  ),
  intx_summer_hours_above_90 = list(
    model = intx_mech_scaled_summer_above_90_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_summer_hours_below_10 = list(
    model = intx_mech_scaled_summer_below_10_model,
    data = summer_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_below_10"
  ),
  intx_winter_max_temp = list(
    model = intx_mech_scaled_winter_mean_daily_max_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_max_95"
  ),
  intx_winter_min_temp = list(
    model = intx_mech_scaled_winter_mean_daily_min_temp_model,
    data = winter_daily_temp_mech_scaled,
    response_col = "mean_daily_min_05"
  ),
  intx_winter_warming_rate = list(
    model = intx_mech_scaled_winter_warming_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "mean_daily_warming_rate"
  ),
  intx_winter_cooling_rate_log = list(
    model = intx_log_mech_scaled_winter_cooling_rate_model,
    data = winter_warming_cooling_mean_daily_mech_scaled_clean,
    response_col = "log(mean_daily_cooling_rate)"
  ),
  intx_winter_max_vpd = list(
    model = intx_mech_scaled_winter_max_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "mean_daily_max_95_vpd"
  ),
  intx_winter_min_vpd_log = list(
    model = intx_log_mech_scaled_winter_min_vpd_model,
    data = winter_vpd_mean_daily_mech_scaled,
    response_col = "log(mean_daily_min_05_vpd)"
  ),
  intx_winter_hours_above_90 = list(
    model = intx_mech_scaled_winter_above_90_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "mean_daily_hours_above_90"
  ),
  intx_winter_hours_below_10_log = list(
    model = intx_log_mech_scaled_winter_below_10_model,
    data = winter_cumulative_hours_mean_daily_mech_scaled,
    response_col = "log(mean_daily_hours_below_10)"
  )
)

scaled_to_unscaled <- list(
  lidar_returns_above_5x5m_z = "lidar_returns_above_5x5m",
  cumulative_lidar_returns_above_30m_z = "cumulative_lidar_returns_above_30m",
  elevation_m_z = "elevation_m",
  forest_type = "forest_type"
)


predictors_scaled <- names(scaled_to_unscaled)

unscaled_dfs <- list(
  summer_daily_temp_mech = summer_daily_temp_mech,
  winter_daily_temp_mech = winter_daily_temp_mech,
  summer_vpd_mean_daily_mech = summer_vpd_mean_daily_mech,
  winter_vpd_mean_daily_mech = winter_vpd_mean_daily_mech,
  summer_warming_cooling_mean_daily_mech = summer_warming_cooling_mean_daily_mech,
  winter_warming_cooling_mean_daily_mech = winter_warming_cooling_mean_daily_mech,
  summer_cumulative_hours_mean_daily_mech = summer_cumulative_hours_mean_daily_mech,
  winter_cumulative_hours_mean_daily_mech = winter_cumulative_hours_mean_daily_mech
)
predictors <- unname(scaled_to_unscaled)

# Combine and compute mean & SD
combined_unscaled <- dplyr::bind_rows(unscaled_dfs)

numeric_predictors <- c("lidar_returns_above_5x5m", 
                        "cumulative_lidar_returns_above_30m", 
                        "elevation_m")

original_data <- lapply(numeric_predictors, function(var) {
  vals <- combined_unscaled[[var]]
  list(mean = mean(vals, na.rm = TRUE), sd = sd(vals, na.rm = TRUE))
})
names(original_data) <- numeric_predictors


#rename axes for plots
# x axis labels (predictors)
x_axis_labels_map <- list(
  "lidar_returns_above_5x5m" = "Local Lidar",
  "cumulative_lidar_returns_above_30m" = "Canopy Lidar",
  "elevation_m" = "Elevation (m)",
  "forest_type" = "Age Class"
)
# y axis labels (response variables)
y_axis_labels_map <- c(
  "mean_daily_max_95" = "DTmax (°C)",
  "mean_daily_min_05" = "NTmin (°C)",
  "mean_daily_warming_rate" = "Delta Tw (°C/hour)",
  "log(mean_daily_cooling_rate)" = "DeltaTc (°C/hour) \n(back-transformed)",
  "mean_daily_max_95_vpd" = "VPDmax (kPa)",
  "mean_daily_min_05_vpd" = "VPDmin (kPa)",
  "log(mean_daily_min_05_vpd)" = "VPDmin (kPa) \n(back-transformed)",
  "mean_daily_hours_above_90" = "H > 90% (hrs/day)",
  "mean_daily_hours_below_10" = "H < 10% (hrs/day)",
  "log(mean_daily_hours_below_10)" = "H < 10% (hrs/day) \n(back-transformed)"
)


title_labels_map <- c(
  "mean_daily_max_95" = "Maximum Temperature",
  "mean_daily_min_05" = "Minimum Temperature",
  "mean_daily_warming_rate" = "Warming Rate",
  "log(mean_daily_cooling_rate)" = "Cooling Rate",
  "mean_daily_max_95_vpd" = "Maximum VPD",
  "mean_daily_min_05_vpd" = "Minimum VPD",
  "log(mean_daily_min_05_vpd)" = "Minimum VPD",
  "mean_daily_hours_above_90" = "Hours Hot",
  "mean_daily_hours_below_10" = "Hours Cold",
  "log(mean_daily_hours_below_10)" = "Hours Cold"
)

standard_theme <- theme(
  axis.title = element_text(size = 10),
  axis.text = element_text(size = 8),
  plot.title = element_text(size = 11, hjust = 0.5),  # centers title
  legend.title = element_text(size = 10),  # legend title formatting
  legend.text = element_text(size = 9)  # legend labels formatting
)


plot_intx_model_emm_unscaled <- function(
    model_name, model_list, 
    predictors_scaled, scaled_to_unscaled, 
    original_data, x_axis_labels_map, 
    y_axis_labels_map, title_labels_map, 
    standard_theme
) {
  
  # Extract the model object, data, and response column for this model
  model_info <- model_list[[model_name]]
  model <- model_info$model
  data <- model_info$data
  response_col <- model_info$response_col
  
  plots <- list()  # Initialize empty list to store plots
  
  # Loop through each scaled predictor (numeric or categorical)
  for (scaled_pred in predictors_scaled) {
    
    if (!scaled_pred %in% names(data)) next  # Skip if predictor not in this dataset
    
    unscaled_pred <- scaled_to_unscaled[[scaled_pred]]  # Map scaled name -> original name
    
    #Numeric predictors: generate sequence for EMMs in unscaled units
    if (unscaled_pred %in% names(original_data)) {
      mean_val <- original_data[[unscaled_pred]]$mean  # original mean
      sd_val <- original_data[[unscaled_pred]]$sd      # original SD
      
      # Convert the scaled predictor back to original units for plotting
      pred_seq_unscaled <- seq(
        min(data[[scaled_pred]] * sd_val + mean_val, na.rm = TRUE),
        max(data[[scaled_pred]] * sd_val + mean_val, na.rm = TRUE),
        length.out = 50
      )
      
      # Convert the unscaled sequence back to scaled units for emmeans (model expects scaled input)
      pred_seq_scaled <- (pred_seq_unscaled - mean_val) / sd_val
      at_list <- setNames(list(pred_seq_scaled), scaled_pred)
      
    } else {
      # Categorical predictors (e.g., forest_type)
      pred_seq_unscaled <- levels(data[[scaled_pred]])
      at_list <- setNames(list(pred_seq_unscaled), scaled_pred)
    }
    
    #Check if this predictor interacts with forest_type
    model_terms <- attr(terms(model), "term.labels")
    has_interaction <- any(c(paste0(scaled_pred, ":forest_type"),
                             paste0("forest_type:", scaled_pred)) %in% model_terms)
    specs <- if (has_interaction) c(scaled_pred, "forest_type") else scaled_pred
    
    #Compute EMMs using emmeans
    emm <- emmeans(model, specs = specs, at = at_list, type = "link")
    emm_df <- as.data.frame(emm)
    
    # Back-transform numeric predictor values in emm_df and plot_data for plotting
    if (unscaled_pred %in% names(original_data)) {
      emm_df[[unscaled_pred]] <- emm_df[[scaled_pred]] * sd_val + mean_val
      plot_data <- data
      plot_data[[unscaled_pred]] <- plot_data[[scaled_pred]] * sd_val + mean_val
    } else {
      plot_data <- data
    }
    
    #Recode forest_type to new Age Class labels
    if ("forest_type" %in% names(plot_data)) {
      plot_data$forest_type <- dplyr::recode(plot_data$forest_type,
                                             "Old Growth" = "Old-growth",
                                             "Second Growth" = "Second-growth")
    }
    if ("forest_type" %in% names(emm_df)) {
      emm_df$forest_type <- dplyr::recode(emm_df$forest_type,
                                          "Old Growth" = "Old-growth",
                                          "Second Growth" = "Second-growth")
    }
    
    #Handle log-transformed response
    response_for_points <- response_col
    if (grepl("^log\\(", response_col)) {
      resp_raw <- gsub("log\\(|\\)", "", response_col)  # remove "log()"
      
      # Back-transform predicted means and confidence intervals
      emm_df$emmean <- exp(emm_df$emmean)
      emm_df$lower.CL <- exp(emm_df$lower.CL)
      emm_df$upper.CL <- exp(emm_df$upper.CL)
      
      response_for_points <- resp_raw  # plot raw response values
    }
    
    #plot
    if (unscaled_pred == "forest_type") {
      # Categorical predictor: plot points, EMM points, and error bars
      p <- ggplot() +
        geom_point(
          data = plot_data,
          aes_string(x = unscaled_pred, y = response_for_points, color = "forest_type"),
          alpha = 0.5, size = 1.5, position = position_jitter(width = 0.2)
        ) +
        geom_point(
          data = emm_df,
          aes(x = forest_type, y = emmean, color = forest_type),
          size = 3
        ) +
        geom_errorbar(
          data = emm_df,
          aes(x = forest_type, ymin = lower.CL, ymax = upper.CL, color = forest_type),
          width = 0.2, size = 1
        ) +
        scale_color_manual(
          name = "Age Class",
          values = c("Old-growth" = og_vir_color, "Second-growth" = sg_vir_color)
        ) +
        labs(
          x = x_axis_labels_map[[unscaled_pred]],
          y = y_axis_labels_map[[response_col]],
          title = title_labels_map[[response_col]]
        ) +
        theme_minimal() + standard_theme +
        theme(plot.title = element_text(hjust = 0.5))
      
    } else {
      # Numeric predictor
      color_aes <- if (has_interaction) "forest_type" else NULL
      fill_aes <- if (has_interaction) "forest_type" else NULL
      group_aes <- if (has_interaction) "forest_type" else NULL
      
      p <- ggplot() +
        # Raw data points
        {if (has_interaction) {
          geom_point(data = plot_data,
                     aes_string(x = unscaled_pred, y = response_for_points, color = color_aes),
                     alpha = 0.5, size = 1.5)
        } else {
          geom_point(data = plot_data,
                     aes_string(x = unscaled_pred, y = response_for_points),
                     color = gray_color, alpha = 0.5, size = 1.5)
        }} +
        # Predicted EMM line
        {if (has_interaction) {
          geom_line(data = emm_df,
                    aes_string(x = unscaled_pred, y = "emmean", color = color_aes, group = group_aes),
                    size = 1)
        } else {
          geom_line(data = emm_df,
                    aes_string(x = unscaled_pred, y = "emmean"),
                    color = black_color, size = 1)
        }} +
        # Confidence interval ribbon
        {if (has_interaction) {
          geom_ribbon(data = emm_df,
                      aes_string(x = unscaled_pred, ymin = "lower.CL", ymax = "upper.CL",
                                 fill = fill_aes, group = group_aes),
                      alpha = 0.2, color = NA)
        } else {
          geom_ribbon(data = emm_df,
                      aes_string(x = unscaled_pred, ymin = "lower.CL", ymax = "upper.CL"),
                      alpha = 0.2, fill = black_color, color = NA)
        }} +
        # Color and fill scales for interactions
        {if (has_interaction) {
          scale_color_manual(
            name = "Age Class",
            values = c("Old-growth" = og_vir_color, "Second-growth" = sg_vir_color)
          )
        }} +
        {if (has_interaction) {
          scale_fill_manual(
            name = "Age Class",
            values = c("Old-growth" = og_vir_color, "Second-growth" = sg_vir_color)
          )
        }} +
        labs(
          x = x_axis_labels_map[[unscaled_pred]],
          y = y_axis_labels_map[[response_col]],
          title = title_labels_map[[response_col]]
        ) +
        theme_minimal() + standard_theme +
        theme(plot.title = element_text(hjust = 0.5))
    }
    
    plots[[unscaled_pred]] <- p  # Store plot
  }
  
  return(plots)
}


# Create an empty list to hold plots for all models
all_unscaled_plots <- list()

# Loop through every model in your list
for (m in names(intx_mech_model_list)) {
  all_unscaled_plots[[m]] <- plot_intx_model_emm_unscaled(
    model_name = m,
    model_list = intx_mech_model_list,
    predictors_scaled = predictors_scaled,   # <- your scaled predictor names
    scaled_to_unscaled = scaled_to_unscaled, # mapping
    original_data = original_data,           # means + sds
    x_axis_labels_map = x_axis_labels_map,
    y_axis_labels_map = y_axis_labels_map,
    title_labels_map = title_labels_map,
    standard_theme = standard_theme
  )
}

# Print plots for every model and predictor
for (model_name in names(all_unscaled_plots)) {
  cat("Plots for model:", model_name, "\n")
  model_plots <- all_unscaled_plots[[model_name]]
  for (pred in names(model_plots)) {
    print(model_plots[[pred]])
  }
}

for (model_name in names(all_unscaled_plots)) {
  model_plots <- all_unscaled_plots[[model_name]]
  
  for (pred in names(model_plots)) {
    # Construct standalone object name: model_predictor_plot
    plot_name <- paste0(model_name, "_", pred, "_plot")
    
    # Save the plot as an object in the environment
    assign(plot_name, model_plots[[pred]], envir = .GlobalEnv)
    
    # Print the plot to the screen
    cat("Printing:", plot_name, "\n")
    print(get(plot_name, envir = .GlobalEnv))
  }
}

#### Combine Plots -----------------------------------------------------------

intx_temp_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  all_unscaled_plots$intx_summer_max_temp$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_temp$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_temp$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_temp$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5x5 m) → keep legend
  all_unscaled_plots$intx_summer_max_temp$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_summer_min_temp$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_winter_max_temp$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_winter_min_temp$lidar_returns_above_5x5m + theme_emmeans,
  
  # elevation → hide legend
  all_unscaled_plots$intx_summer_max_temp$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_temp$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_temp$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_temp$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  all_unscaled_plots$intx_summer_max_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_temp$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

intx_temp_emm_plots[[1]] <- intx_temp_emm_plots[[1]] +
  scale_y_continuous(labels = scales::number_format(accuracy = 1))

intx_temp_emm_plots <- wrap_plots(intx_temp_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")


unscaled_intx_temp_emm_plot <-
  group_titles /  
  column_titles / 
  intx_temp_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

unscaled_intx_temp_emm_plot


# Create a list of all rate plots in the desired order
intx_rate_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  all_unscaled_plots$intx_summer_warming_rate$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_cooling_rate_log$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_warming_rate$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_cooling_rate_log$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5x5 m) → hide legend for all but one column
  all_unscaled_plots$intx_summer_warming_rate$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_summer_cooling_rate_log$lidar_returns_above_5x5m + theme_emmeans + 
    theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_warming_rate$lidar_returns_above_5x5m + theme_emmeans + 
    theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_cooling_rate_log$lidar_returns_above_5x5m + theme_emmeans + 
    theme(legend.position = "none"),
  
  # elevation → hide legend
  all_unscaled_plots$intx_summer_warming_rate$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_cooling_rate_log$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_warming_rate$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_cooling_rate_log$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  all_unscaled_plots$intx_summer_warming_rate$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_cooling_rate_log$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_warming_rate$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_cooling_rate_log$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# If needed, modify first plot y-axis formatting
intx_rate_emm_plots[[1]] <- intx_rate_emm_plots[[1]] +
  scale_y_continuous(labels = scales::number_format(accuracy = 1))

# Wrap into 4x4 grid
intx_rate_emm_plots <- wrap_plots(intx_rate_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# Add top-level group and column titles (if you have them)
unscaled_rate_intx_emm_plot <- 
  group_titles / 
  column_titles / 
  intx_rate_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))  # adjust relative heights

# Print combined plot
unscaled_rate_intx_emm_plot


# Create a list of all VPD plots in the desired order
intx_vpd_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  all_unscaled_plots$intx_summer_max_vpd$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_vpd$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_vpd$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_vpd_log$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5x5 m) → hide legend for all but first column
  all_unscaled_plots$intx_summer_max_vpd$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_summer_min_vpd$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_max_vpd$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_min_vpd_log$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  
  # elevation → hide legend
  all_unscaled_plots$intx_summer_max_vpd$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_vpd$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_vpd$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_vpd_log$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  all_unscaled_plots$intx_summer_max_vpd$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_min_vpd$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_max_vpd$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_min_vpd_log$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)

# Wrap into 4x4 grid
intx_vpd_emm_plots <- wrap_plots(intx_vpd_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

# Add top-level group and column titles (if you have them)
unscaled_vpd_intx_emm_plot <- 
  group_titles / 
  column_titles / 
  intx_vpd_emm_plots +
  plot_layout(heights = c(0.025, 0.03, 1))

# Print combined plot
unscaled_vpd_intx_emm_plot


intx_hours_emm_plots <- list(
  # cumulative lidar (30 m) → hide legend
  all_unscaled_plots$intx_summer_hours_above_90$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_hours_below_10$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_above_90$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_below_10_log$cumulative_lidar_returns_above_30m +
    theme_emmeans + guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # lidar (5x5 m) → hide legend for all but first column
  all_unscaled_plots$intx_summer_hours_above_90$lidar_returns_above_5x5m + theme_emmeans,
  all_unscaled_plots$intx_summer_hours_below_10$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_hours_above_90$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  all_unscaled_plots$intx_winter_hours_below_10_log$lidar_returns_above_5x5m + theme_emmeans + theme(legend.position = "none"),
  
  # elevation → hide legend
  all_unscaled_plots$intx_summer_hours_above_90$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_hours_below_10$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_above_90$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_below_10_log$elevation_m + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  
  # forest type → hide legend
  all_unscaled_plots$intx_summer_hours_above_90$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_summer_hours_below_10$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_above_90$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none"),
  all_unscaled_plots$intx_winter_hours_below_10_log$forest_type + theme_emmeans +
    guides(fill = "none", color = "none", linetype = "none", shape = "none")
)


intx_hours_emm_plots_grid <- wrap_plots(intx_hours_emm_plots, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")


# Add top-level group and column titles (if applicable)
unscaled_hours_intx_emm_plot <- 
  group_titles / 
  column_titles / 
  intx_hours_emm_plots_grid +
  plot_layout(heights = c(0.025, 0.03, 1))

# Print combined plot
unscaled_hours_intx_emm_plot



## Effect Comparisons (Empirical) -----------------------------------

unscaled_dfs <- list(
  summer_daily_temp_mech = summer_daily_temp_mech,
  winter_daily_temp_mech = winter_daily_temp_mech,
  summer_vpd_mean_daily_mech = summer_vpd_mean_daily_mech,
  winter_vpd_mean_daily_mech = winter_vpd_mean_daily_mech,
  summer_warming_cooling_mean_daily_mech = summer_warming_cooling_mean_daily_mech,
  winter_warming_cooling_mean_daily_mech = winter_warming_cooling_mean_daily_mech,
  summer_cumulative_hours_mean_daily_mech = summer_cumulative_hours_mean_daily_mech,
  winter_cumulative_hours_mean_daily_mech = winter_cumulative_hours_mean_daily_mech
)

# define min/max variables and labels for each dataset
range_vars <- list(
  summer_daily_temp_mech = list(min = "mean_daily_min_05", max = "mean_daily_max_95", ylab = "°C"),
  winter_daily_temp_mech = list(min = "mean_daily_min_05", max = "mean_daily_max_95", ylab = "°C"),
  summer_vpd_mean_daily_mech = list(min = "mean_daily_min_05_vpd", max = "mean_daily_max_95_vpd", ylab = "kPa"),
  winter_vpd_mean_daily_mech = list(min = "mean_daily_min_05_vpd", max = "mean_daily_max_95_vpd", ylab = "kPa"),
  summer_warming_cooling_mean_daily_mech = list(min = "mean_daily_cooling_rate", max = "mean_daily_warming_rate", ylab = "°C/hour"),
  winter_warming_cooling_mean_daily_mech = list(min = "mean_daily_cooling_rate", max = "mean_daily_warming_rate", ylab = "°C/hour"),
  summer_cumulative_hours_mean_daily_mech = list(min = "mean_daily_hours_below_10", max = "mean_daily_hours_above_90", ylab = "hours/day"),
  winter_cumulative_hours_mean_daily_mech = list(min = "mean_daily_hours_below_10", max = "mean_daily_hours_above_90", ylab = "hours/day")
)


# compute_range of values comparison
compute_range_comparison <- function(df, col_name) {
  col_sym <- rlang::sym(col_name)
  
  # Elevation (1.5 m): range = Max - Min of tree-level means across trees
  elev_15 <- df %>%
    filter(height_m == 1.5) %>%
    group_by(tree, forest_type) %>%
    summarise(value_tree = mean(!!col_sym, na.rm = TRUE), .groups = "drop") %>%
    group_by(forest_type) %>%
    summarise(
      range_value = max(value_tree, na.rm = TRUE) - min(value_tree, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(comparison = "Elevation\nRange\n(at\n1.5 m)")
  
  # Elevation (top of tree): range = Max - Min of tree-level means across trees,
  # each tree's own topmost sampled sensor
  elev_top <- df %>%
    group_by(tree) %>%
    filter(height_m == max(height_m, na.rm = TRUE)) %>%
    ungroup() %>%
    group_by(tree, forest_type) %>%
    summarise(value_tree = mean(!!col_sym, na.rm = TRUE), .groups = "drop") %>%
    group_by(forest_type) %>%
    summarise(
      range_value = max(value_tree, na.rm = TRUE) - min(value_tree, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(comparison = "Elevation\nRange\n(at top\nof tree)")
  
  # Vertical (within tree): each tree's own top-to-bottom range,
  # then median of those per-tree ranges across trees
  vertical <- df %>%
    group_by(tree, forest_type, height_m) %>%
    summarise(value = mean(!!col_sym, na.rm = TRUE), .groups = "drop") %>%
    group_by(tree, forest_type) %>%
    summarise(
      range_tree = max(value, na.rm = TRUE) - min(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(forest_type) %>%
    summarise(
      range_value = median(range_tree, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(comparison = "Vertical\nRange\n(within\ntree)")
  
  bind_rows(elev_15, elev_top, vertical)
}

#plot formatting
theme_effects <- theme_minimal() +
  theme(
    text = element_text(color = "black"),
    axis.title = element_text(size = 11),
    axis.text  = element_text(size = 10, color = "black"),
    strip.text = element_text(size = 11),
    plot.title = element_text(size = 12, hjust = 0.5),
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 10),
    legend.position = "bottom",
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_line(color = "grey90")
  )

plot_titles <- c(
  "summer_daily_temp_mech_max" = "Maximum Temperature",
  "summer_daily_temp_mech_min" = "Minimum Temperature",
  "winter_daily_temp_mech_max" = "Maximum Temperature",
  "winter_daily_temp_mech_min" = "Minimum Temperature",
  "summer_vpd_mean_daily_mech_max" = "Maximum VPD",
  "summer_vpd_mean_daily_mech_min" = "Minimum VPD",
  "winter_vpd_mean_daily_mech_max" = "Maximum VPD",
  "winter_vpd_mean_daily_mech_min" = "Minimum VPD",
  "summer_warming_cooling_mean_daily_mech_max" = "Warming Rate",
  "summer_warming_cooling_mean_daily_mech_min" = "Cooling Rate",
  "winter_warming_cooling_mean_daily_mech_max" = "Warming Rate",
  "winter_warming_cooling_mean_daily_mech_min" = "Cooling Rate",
  "summer_cumulative_hours_mean_daily_mech_max" = "Hours Hot",
  "summer_cumulative_hours_mean_daily_mech_min" = "Hours Cold",
  "winter_cumulative_hours_mean_daily_mech_max" = "Hours Hot",
  "winter_cumulative_hours_mean_daily_mech_min" = "Hours Cold"
)

plot_order <- names(plot_titles)


range_comparisons <- purrr::imap_dfr(unscaled_dfs, function(df, name) {
  spec <- range_vars[[name]]
  
  min_df <- compute_range_comparison(df, spec$min) %>%
    mutate(model = name, metric = "min", ylab = spec$ylab)
  
  max_df <- compute_range_comparison(df, spec$max) %>%
    mutate(model = name, metric = "max", ylab = spec$ylab)
  
  bind_rows(min_df, max_df)
})

range_comparisons <- range_comparisons %>%
  mutate(plot_name = paste(model, metric, sep = "_"))

#plot
make_range_plot <- function(df, ylab, title = NULL, plot_name) {
  
  p <- ggplot(df, aes(x = comparison, y = range_value, color = forest_type)) +
    geom_linerange(
      aes(ymin = 0, ymax = range_value),
      position = position_dodge(width = 0.5),
      linewidth = 1
    ) +
    scale_color_manual(
      name = "Age Class",
      values = c("Old Growth" = og_vir_color, "Second Growth" = sg_vir_color),
      labels = c("Old Growth" = "Old-growth", "Second Growth" = "Second-growth")
    ) +
    theme_effects +
    labs(x = NULL, y = ylab, title = title) +
    scale_x_discrete(
      limits = c(
        "Elevation\nRange\n(at\n1.5 m)",
        "Elevation\nRange\n(at top\nof tree)",
        "Vertical\nRange\n(within\ntree)"
      )
    ) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), limits = c(0, NA)) +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  return(p)
}

# generate individual plots
range_plots_list <- split(range_comparisons, range_comparisons$plot_name) %>%
  .[plot_order] %>%
  purrr::imap(
    ~ make_range_plot(
      df = .x,
      ylab = unique(.x$ylab),
      title = plot_titles[.y],
      plot_name = .y
    )
  )

n_cols <- 4
n_plots <- length(range_plots_list)
bottom_idx <- (n_plots - n_cols + 1):n_plots

range_plots_list[bottom_idx] <- lapply(
  range_plots_list[bottom_idx],
  function(p) {
    p + theme(
      axis.text.x  = element_text(size = 9, color = "black", hjust = 0.5),
      axis.ticks.x = element_line(color = "black")
    )
  }
)

final_range_patchwork <- wrap_plots(range_plots_list, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

final_range_plot_y <- ggdraw() +
  draw_label(
    "Range of Microclimate Values",
    x = 0.02, y = 0.57, angle = 90, vjust = 0.5,
    fontface = "bold", size = 12
  ) +
  draw_plot(final_range_patchwork, x = 0.05, y = 0, width = 0.95, height = 1)

column_titles_1 <- wrap_elements(
  ggplot() +
    annotate("text", x = 1, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 2, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    annotate("text", x = 3, y = 1, label = "Daytime", size = 5, fontface = "bold") +
    annotate("text", x = 4, y = 1, label = "Nighttime", size = 5, fontface = "bold") +
    coord_cartesian(xlim = c(0.2, 4.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

group_titles_1 <- wrap_elements(
  ggplot() +
    annotate("text", x = 2, y = 1, label = "Summer", size = 6, fontface = "bold") +
    annotate("text", x = 4.3, y = 1, label = "Winter", size = 6, fontface = "bold") +
    coord_cartesian(xlim = c(0.5, 5.5), ylim = c(0.9, 1.1), expand = FALSE) +
    theme_void()
)

final_range_plot <- group_titles_1 /
  column_titles_1 /
  final_range_plot_y +
  plot_layout(heights = c(0.025, 0.03, 1))

final_range_plot

#table
model_metric_name_map <- c(
  "summer_daily_temp_mech_max"                 = "Summer Daytime Maximum Temperature",
  "summer_daily_temp_mech_min"                 = "Summer Nighttime Minimum Temperature",
  "summer_warming_cooling_mean_daily_mech_max" = "Summer Daytime Warming Rate",
  "summer_warming_cooling_mean_daily_mech_min" = "Summer Nighttime Cooling Rate",
  "summer_vpd_mean_daily_mech_max"             = "Summer Daytime Maximum VPD",
  "summer_vpd_mean_daily_mech_min"             = "Summer Nighttime Minimum VPD",
  "summer_cumulative_hours_mean_daily_mech_max" = "Summer Hours Hot",
  "summer_cumulative_hours_mean_daily_mech_min" = "Summer Hours Cold",
  "winter_daily_temp_mech_max"                 = "Winter Daytime Maximum Temperature",
  "winter_daily_temp_mech_min"                 = "Winter Nighttime Minimum Temperature",
  "winter_warming_cooling_mean_daily_mech_max" = "Winter Daytime Warming Rate",
  "winter_warming_cooling_mean_daily_mech_min" = "Winter Nighttime Cooling Rate",
  "winter_vpd_mean_daily_mech_max"             = "Winter Daytime Maximum VPD",
  "winter_vpd_mean_daily_mech_min"             = "Winter Nighttime Minimum VPD",
  "winter_cumulative_hours_mean_daily_mech_max" = "Winter Hours Hot",
  "winter_cumulative_hours_mean_daily_mech_min" = "Winter Hours Cold"
)

model_order <- c(
  "Summer Daytime Maximum Temperature",
  "Summer Nighttime Minimum Temperature",
  "Summer Daytime Warming Rate",
  "Summer Nighttime Cooling Rate",
  "Summer Daytime Maximum VPD",
  "Summer Nighttime Minimum VPD",
  "Summer Hours Hot",
  "Summer Hours Cold",
  "Winter Daytime Maximum Temperature",
  "Winter Nighttime Minimum Temperature",
  "Winter Daytime Warming Rate",
  "Winter Nighttime Cooling Rate",
  "Winter Daytime Maximum VPD",
  "Winter Nighttime Minimum VPD",
  "Winter Hours Hot",
  "Winter Hours Cold"
)

# Build a clean table: one directly-comparable range value per season x model x forest type x comparison category
range_comparisons_table <- range_comparisons %>%
  mutate(
    comparison_clean = str_replace_all(comparison, "\n", " ") %>% str_squish(),
    Model = dplyr::recode(plot_name, !!!model_metric_name_map),
    Model = factor(Model, levels = model_order)
  ) %>%
  mutate(
    Season = if_else(str_starts(as.character(Model), "Summer"), "Summer", "Winter"),
    Model  = str_remove(as.character(Model), "^(Summer|Winter)\\s+")
  ) %>%
  dplyr::select(
    Season,
    Model,
    `Forest Type` = forest_type,
    Comparison = comparison_clean,
    `Range` = range_value,
    Units = ylab
  ) %>%
  mutate(Range = round(Range, 2)) %>%
  arrange(Season, Model, `Forest Type`, Comparison)

### Per Meter Rate of Change ------------------------------------------------
elev <- vert_tree_microclimate %>% distinct(tree, elevation_m)

#calculate elevation span
elev_span <- elev %>%
  mutate(forest_type = case_when(
    tree %in% c("BigMack", "McRae", "PC2", "RealityCheck", "PC12", "Traverse", "PC17") ~ "Old Growth",
    TRUE ~ "Second Growth"
  )) %>%
  group_by(forest_type) %>%
  summarise(elev_span_m = max(elevation_m) - min(elevation_m))

#calculate height span
height_span <- tibble(
  forest_type   = c("Old Growth", "Second Growth"),
  height_span_m = c(90, 45)
)

#create rate of change per meter table
rate_table <- range_comparisons_table %>%
  left_join(elev_span,   by = c("Forest Type" = "forest_type")) %>%
  left_join(height_span, by = c("Forest Type" = "forest_type")) %>%
  mutate(
    `Span (m)`   = if_else(str_starts(Comparison, "Vertical"), height_span_m, elev_span_m),
    `Rate per m` = Range / `Span (m)`,
    Units        = paste0(Units, " per 1 m")
  ) %>%
  dplyr::select(Season, Model, `Forest Type`, Comparison, Range, `Span (m)`, `Rate per m`, Units)

units_lookup <- rate_table %>%
  distinct(Season, Model, Units) %>%
  mutate(Units = str_remove(Units, " per 1 m"))

#create ratio table (vertical vs elevational rate per m)
ratio_table <- rate_table %>%
  dplyr::select(Season, Model, `Forest Type`, Comparison, `Rate per m`) %>%
  tidyr::pivot_wider(names_from = Comparison, values_from = `Rate per m`) %>%
  left_join(height_span, by = c("Forest Type" = "forest_type")) %>%
  mutate(
    # how many times stronger the within-tree gradient is than the elevational gradient
    ratio_vs_elev_1.5m = `Vertical Range (within tree)` / `Elevation Range (at 1.5 m)`,
    ratio_vs_elev_top  = `Vertical Range (within tree)` / `Elevation Range (at top of tree)`,
    # meters of elevation that would produce the same change as the full tree height
    equiv_elev_m_1.5m  = ratio_vs_elev_1.5m * height_span_m,
    equiv_elev_m_top   = ratio_vs_elev_top  * height_span_m
  )

ratio_table_export <- ratio_table %>%
  mutate(
    `Forest Type` = dplyr::recode(`Forest Type`,
                                  "Old Growth"    = "Old-growth",
                                  "Second Growth" = "Second-growth"),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::transmute(
    Season,
    Variable                                 = Model,
    Units,
    `Age class`                              = `Forest Type`,
    `Tree height (m)`                        = height_span_m,
    `Vertical rate (per m)`                  = signif(`Vertical Range (within tree)`, 3),
    `Elevational rate, 1.5 m (per m)`        = signif(`Elevation Range (at 1.5 m)`, 3),
    `Elevational rate, top of tree (per m)`  = signif(`Elevation Range (at top of tree)`, 3),
    `Ratio, vertical : elevational (1.5 m)`  = round(ratio_vs_elev_1.5m, 1),
    `Ratio, vertical : elevational (top)`    = round(ratio_vs_elev_top, 1),
    `Elevation equivalent, 1.5 m (m)`        = round(equiv_elev_m_1.5m, 0),
    `Elevation equivalent, top of tree (m)`  = round(equiv_elev_m_top, 0)
  ) %>%
  arrange(Season, Variable, `Age class`)


ratio_table_simple <- ratio_table %>%
  mutate(
    `Forest Type` = dplyr::recode(`Forest Type`,
                                  "Old Growth"    = "Old-growth",
                                  "Second Growth" = "Second-growth"),
    Units = case_when(
      str_detect(tolower(Model), "temperature") ~ "°C",
      str_detect(tolower(Model), "rate")        ~ "°C/hour",
      str_detect(tolower(Model), "vpd")         ~ "kPa",
      str_detect(tolower(Model), "hours")       ~ "hours/day",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::transmute(
    Season,
    Variable                   = Model,
    Units,
    `Age class`                = `Forest Type`,
    `Vertical rate (per m)`    = formatC(`Vertical Range (within tree)`, format = "f", digits = 5),
    `Elevational rate (per m)` = formatC(`Elevation Range (at 1.5 m)`,   format = "f", digits = 5),
    `Elevation equivalent (m)` = round(equiv_elev_m_1.5m, 0)
  ) %>%
  arrange(Season, Variable, `Age class`)

ratio_long <- ratio_table %>%
  tidyr::pivot_longer(
    cols = c(ratio_vs_elev_1.5m, ratio_vs_elev_top),
    names_to = "Elevation reference",
    values_to = "Ratio"
  ) %>%
  mutate(
    `Elevation reference` = dplyr::recode(`Elevation reference`,
                                          ratio_vs_elev_1.5m = "vs. elevation at 1.5 m",
                                          ratio_vs_elev_top  = "vs. elevation at top of tree"),
    Model = factor(Model, levels = rev(unique(str_remove(model_order, "^(Summer|Winter)\\s+"))))
  )

ratio_plot <- ggplot(ratio_long, aes(x = Model, y = Ratio, color = `Forest Type`)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
  scale_y_log10() +
  scale_color_manual(
    name = "Age Class",
    values = c("Old Growth" = og_vir_color, "Second Growth" = sg_vir_color),
    labels = c("Old Growth" = "Old-growth", "Second Growth" = "Second-growth")
  ) +
  coord_flip() +
  facet_grid(`Elevation reference` ~ Season) +
  labs(x = NULL, y = "Vertical rate ÷ elevational rate (per m, log scale)") +
  theme_effects

ratio_plot

equiv_long <- ratio_table %>%
  tidyr::pivot_longer(
    cols = c(equiv_elev_m_1.5m, equiv_elev_m_top),
    names_to = "Elevation reference",
    values_to = "Equivalent elevation (m)"
  ) %>%
  mutate(
    `Elevation reference` = dplyr::recode(`Elevation reference`,
                                          equiv_elev_m_1.5m = "Elevation at 1.5 m",
                                          equiv_elev_m_top  = "Elevation at top of tree"),
    Model = factor(Model, levels = rev(unique(str_remove(model_order, "^(Summer|Winter)\\s+"))))
  )

# tree heights for the reference lines
tree_heights <- height_span %>% dplyr::rename(`Forest Type` = forest_type)

equiv_plot <- ggplot(equiv_long,
                     aes(x = Model, y = `Equivalent elevation (m)`,
                         color = `Forest Type`, shape = `Elevation reference`,
                         group = `Forest Type`)) +
  geom_hline(data = tree_heights,
             aes(yintercept = height_span_m, color = `Forest Type`),
             linetype = "dashed", inherit.aes = FALSE) +
  geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
  scale_shape_manual(values = c(16, 1)) +   # filled = 1.5 m, open = top
  scale_color_manual(
    name = "Age Class",
    values = c("Old Growth" = og_vir_color, "Second Growth" = sg_vir_color),
    labels = c("Old Growth" = "Old-growth", "Second Growth" = "Second-growth")
  ) +
  coord_flip() +
  facet_wrap(~ Season) +
  labs(x = NULL,
       y = "Elevation change equivalent to within-tree vertical change (m)",
       shape = "Elevation Reference") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  theme_effects +
  theme(
    strip.text    = element_text(size = 12, face = "bold"), 
    panel.spacing = unit(1, "lines"),
    plot.margin  = margin(t = 10, r = 25, b = 15, l = 10),     
    axis.title.x = element_text(margin = margin(t = 8))
  )

equiv_plot

## Effect Comparison Dot and Whisker Plot  ---------------------------------------------------------------------

dw_theme_01 <- function(base_size = 25, base_family = "") {  # really large
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(color = "black"),
      plot.title = element_text(size = base_size + 8, hjust = 0.5),
      plot.subtitle = element_text(size = base_size + 4, margin = margin(b = 6)),
      plot.caption = element_text(size = base_size + 2, hjust = 1, margin = margin(t = 8)),
      axis.title.x = element_text(size = base_size + 6, margin = margin(t = 8), color = "black"),
      axis.title.y = element_text(size = base_size + 6, margin = margin(r = 8), color = "black"),
      axis.text.x = element_text(size = base_size + 4, color = "black"),
      axis.text.y = element_text(size = base_size + 4, color = "black"),
      strip.text = element_text(face = "bold", size = base_size + 6, color = "black"),
      strip.background = element_rect(fill = NA, color = NA),
      panel.grid.major = element_line(color = "grey85"),
      panel.grid.minor = element_line(color = "grey85"),
      legend.position = "none",
      panel.spacing = unit(2, "lines"),
      plot.margin = margin(16, 18, 16, 18)
    )
}


# Prepare dw dataframe
dw_intx_mech_summary_scaled <- intx_mech_summary %>%
  mutate(Season_Model = paste(Season, Model, sep = " "))

# Model colors
model_colors <- c(
  "Summer Daytime Maximum Temperature" = deep_purple,
  "Summer Daytime Warming Rate" = deep_purple,
  "Summer Number of Hours Hot" = deep_purple,
  "Summer Daytime Maximum VPD" = deep_purple,
  "Summer Nighttime Minimum Temperature" = blue,
  "Summer Nighttime Cooling Rate (Back-transformed)" = blue,
  "Summer Number of Hours Cold" = blue,
  "Summer Nighttime Minimum VPD" = blue,
  "Winter Daytime Maximum Temperature" = green,
  "Winter Daytime Warming Rate" = green,
  "Winter Number of Hours Hot" = green,
  "Winter Daytime Maximum VPD" = green,
  "Winter Nighttime Minimum Temperature" = yellow,
  "Winter Nighttime Cooling Rate (Back-transformed)" = yellow,
  "Winter Number of Hours Cold (Back-transformed)" = yellow,
  "Winter Nighttime Minimum VPD (Back-transformed)" = yellow
)

# Grouped models
model_groups_log <- list(
  warming_cooling = c(
    "Summer Nighttime Cooling Rate (Back-transformed)",
    "Winter Nighttime Cooling Rate (Back-transformed)"
  ),
  vpd = c("Winter Nighttime Minimum VPD (Back-transformed)"),
  hours = c("Winter Number of Hours Cold (Back-transformed)")
)

model_groups_original <- list(
  temp = c(
    "Summer Daytime Maximum Temperature",
    "Summer Nighttime Minimum Temperature",
    "Winter Daytime Maximum Temperature",
    "Winter Nighttime Minimum Temperature"
  ),
  warming_cooling = c(
    "Summer Daytime Warming Rate",
    "Winter Daytime Warming Rate"
  ),
  vpd = c(
    "Summer Daytime Maximum VPD",
    "Summer Nighttime Minimum VPD",
    "Winter Daytime Maximum VPD"
  ),
  hours = c(
    "Summer Number of Hours Hot",
    "Summer Number of Hours Cold",
    "Winter Number of Hours Hot"
  )
)

models_to_plot <- c(
  "Summer_Max",
  "Summer_Min",
  "Winter_Max",
  "Winter_Min"
)

# Term order
term_order <- c(
  "Local LiDAR",
  "Canopy LiDAR",
  "Elevation",
  "Age Class \n(Second-growth)",
  "Local LiDAR x \nAge Class (Second-growth)",
  "Canopy LiDAR x \nAge Class (Second-growth)"
)

# Helper to convert p-value strings to numeric
pval_to_numeric <- function(pval) {
  as.numeric(str_replace_all(pval, "<0\\.001\\*", "0.001") %>% str_replace("\\*", ""))
}

# Function to create dot-and-whisker plots with stars
plot_model_group <- function(models_to_plot, group_title, use_scaled = TRUE, hide_y = FALSE) {
  
  est_col <- ifelse(use_scaled, "Estimate (scaled)", NA)
  ci_low_col <- ifelse(use_scaled, "CI Low", NA)
  ci_high_col <- ifelse(use_scaled, "CI High", NA)
  
  # Term order
  term_order <- c(
    "Local LiDAR",
    "Canopy LiDAR",
    "Elevation",
    "Age Class \n(Second-growth)",
    "Local LiDAR x \nAge Class (Second-growth)",
    "Canopy LiDAR x \nAge Class (Second-growth)"
  )
  
  plot_df <- dw_intx_mech_summary_scaled %>%
    filter(Season_Model %in% models_to_plot, Effect != "Intercept") %>%
    mutate(
      term = case_when(
        Effect == "Age class (second-growth)" ~ "Age Class \n(Second-growth)",
        Effect == "Local LiDAR" ~ "Local LiDAR",
        Effect == "Canopy LiDAR" ~ "Canopy LiDAR",
        Effect == "Elevation" ~ "Elevation",
        Effect == "Local LiDAR x age class (second-growth)" ~ "Local LiDAR x \nAge Class (Second-growth)",
        Effect == "Canopy LiDAR x age class (second-growth)" ~ "Canopy LiDAR x \nAge Class (Second-growth)",
        TRUE ~ Effect
      ),
      estimate_plot = .data[[est_col]],
      conf.low_plot = .data[[ci_low_col]],
      conf.high_plot = .data[[ci_high_col]],
      model = Season_Model,
      ref_line = if_else(str_detect(Season_Model, "Back-transformed"), 1, 0),
      p_numeric = pval_to_numeric(`p-value`),
      signif_star = ifelse(p_numeric < 0.05, "*", "")
    ) %>%
    # Keep only terms in term_order and reverse for plotting (first term at top)
    filter(term %in% term_order) %>%
    mutate(term = factor(term, levels = rev(term_order)))
  
  # Star position (slightly left of CI bars)
  x_star_pos <- min(plot_df$conf.low_plot, na.rm = TRUE) - 
    0.05 * diff(range(plot_df$conf.low_plot, plot_df$conf.high_plot, na.rm = TRUE))
  
  # Build ggplot
  p <- ggplot(plot_df, aes(x = estimate_plot, y = term, color = model)) +
    geom_point(position = position_dodge(width = 0.5), size = 2) +
    geom_errorbarh(aes(xmin = conf.low_plot, xmax = conf.high_plot),
                   position = position_dodge(width = 0.5),
                   height = 0.2, size = 0.8) +
    geom_vline(data = distinct(plot_df, ref_line),
               aes(xintercept = ref_line),
               linetype = "dashed", color = "gray50") +
    geom_text(data = plot_df %>% filter(signif_star != ""),
              aes(x = x_star_pos, y = term, label = signif_star, color = model),
              inherit.aes = FALSE, size = 7, hjust = 1,
              position = position_dodge(width = 0.5)) +  
    scale_color_manual(name = NULL, values = model_colors) +
    dw_theme_01(base_size = 11) +
    labs(title = group_title, x = "Estimate (± 95% CI)", y = NULL)
  
  if (hide_y) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  
  return(p)
}


# Top-level titles
group_titles <- c(
  temp = "Temperature Models",
  warming_cooling = "Warming and Cooling Rate Models",
  vpd = "VPD Models",
  hours = "Hours Hot and Cold Models"
)

# Generate combined plots
plots_combined <- list()
for (group_name in names(model_groups_original)) {
  
  orig_models <- model_groups_original[[group_name]]
  plot_orig <- plot_model_group(orig_models, "Original Scale", use_scaled = TRUE, hide_y = FALSE)
  
  if (!is.null(model_groups_log[[group_name]])) {
    log_models <- model_groups_log[[group_name]]
    plot_log <- plot_model_group(log_models, "Multiplicative Scale", use_scaled = TRUE, hide_y = TRUE)
    
    combined <- plot_orig + plot_log +
      plot_layout(guides = "collect", widths = c(1, 1)) &
      theme(legend.position = "bottom")
    
  } else {
    combined <- plot_orig + plot_spacer() + plot_layout(widths = c(1, 1)) &
      theme(legend.position = "bottom")
  }
  
  plots_combined[[group_name]] <- combined + plot_annotation(
    title = group_titles[[group_name]],
    theme = theme(plot.title = element_text(size = 25, face = "bold", hjust = 0.5))
  )
}

# Now you can print any group:
plots_combined$temp
plots_combined$warming_cooling
plots_combined$vpd
plots_combined$hours


# Combine the 4 grouped plots (each is already a 2-panel layout)
plots_combined_nolegend <- list()

for (group_name in names(model_groups_original)) {
  
  orig_models <- model_groups_original[[group_name]]
  plot_orig <- plot_model_group(
    models_to_plot = orig_models,
    group_title = "Original Scale",
    use_scaled = TRUE,
    hide_y = group_name %in% c("warming_cooling", "hours")
  ) + theme(legend.position = "none")  # remove legend at plot level
  
  if (!is.null(model_groups_log[[group_name]])) {
    log_models <- model_groups_log[[group_name]]
    plot_log <- plot_model_group(
      models_to_plot = log_models,
      group_title = "Multiplicative Scale",
      use_scaled = TRUE,
      hide_y = TRUE
    ) + theme(legend.position = "none")  # remove legend at plot level
    
    combined <- plot_orig + plot_log + plot_layout(widths = c(1,1)) # no guides
  } else {
    combined <- plot_orig + plot_spacer() + plot_layout(widths = c(1,1))
  }
  
  # Add top-level title
  plots_combined_nolegend[[group_name]] <- combined +
    plot_annotation(
      title = group_titles[[group_name]],
      theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
    )
}


#drop y axis labels
plots_combined_nolegend$temp
plots_combined_nolegend$warming_cooling
plots_combined_nolegend$vpd
plots_combined_nolegend$hours


plots_wrapped <- plots_combined_nolegend

# Function to add a group title above a patchwork
add_group_title <- function(plot, title_text) {
  title_grob <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = title_text, size = 7, fontface = "bold") +
    theme_void()
  title_grob / plot + plot_layout(heights = c(0.1, 1))
}

# Apply to each group
p_temp <- add_group_title(plots_combined_nolegend$temp, group_titles["temp"])
p_wc   <- add_group_title(plots_combined_nolegend$warming_cooling, group_titles["warming_cooling"])
p_vpd  <- add_group_title(plots_combined_nolegend$vpd, group_titles["vpd"])
p_hours<- add_group_title(plots_combined_nolegend$hours, group_titles["hours"])

# Combine 2x2 grid
combined_intx_mech_plot <- 
  (p_temp | p_wc) /
  (p_vpd | p_hours) +
  plot_layout(
    widths = c(1,1), 
    heights = c(1,1),
    guides = "collect"
  ) &
  theme(plot.margin = margin(10, 10, 10, 10))

combined_intx_mech_plot

## Volume Calculations -----------------------------------------------------

#CENMET is the meteorological station centrally located between the trees in this study and represents ambient conditions
#VANMET is another proximal meteorological station that was used as a reference to remove anomalous data from the CENMET dataset

#Meteorological data can be downloaded at:
#https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/VANMET/data/index.html (VANMET) 
#vanmet_231_a_5min_2022.csv, vanmet_241_a_5min_2023.csv, vanmet_241_a_5min_2024.csv

#https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/CENMET/data/index.html (CENMET)
#cenmet_233_a_5min_2022.csv, cenmet_233_a_5min_2023.csv, cenmet_233_a_5min_2024.csv

#VANMET
vanmet_2022 <- read_csv("./vanmet_231_a_5min_2022.csv", skip = 2) %>% 
  slice(-(1:2))

vanmet_2023 <- read_csv("./vanmet_241_a_5min_2023.csv", skip = 2) %>% 
  slice(-(1:2))

vanmet_2024 <- read_csv("./vanmet_241_a_5min_2024.csv", skip = 2) %>% 
  slice(-(1:2))

vanmet_raw_22 = vanmet_2022

vanmet_raw_23_24 = rbind(vanmet_2023, vanmet_2024)

# Identify common columns
vanmet_common_cols <- intersect(names(vanmet_raw_22), names(vanmet_raw_23_24))

# Reorder columns consistently
vanmet_raw_22 <- vanmet_raw_22 %>%
  dplyr::select(vanmet_common_cols)

vanmet_raw_23_24 <- vanmet_raw_23_24 %>%
  dplyr::select(vanmet_common_cols)

# Bind the data frames row-wise
vanmet_raw <- bind_rows(vanmet_raw_22, vanmet_raw_23_24) %>% 
  mutate_all(~na_if(., ""))

# Find columns starting with "flag_"
flag_cols <- grep("^Flag_", names(vanmet_raw), value = TRUE)

for (col in flag_cols) {
  col_indices <- !is.na(vanmet_raw[[col]])
  preceding_col_index <- which(colnames(vanmet_raw) == col) - 1
  
  # Replace only the corresponding cells with NA
  vanmet_raw[col_indices, preceding_col_index] <- NA
}

vanmet = vanmet_raw %>% 
  rename(date_time = Date) %>% 
  rename(vanmet_temp_c_3.5 = AIRTEMP_MEAN_350_0_02) %>% 
  rename(vanmet_rh_percent_1.5 = RELHUM_MEAN_150_0_04) %>% 
  mutate(min = minute(date_time)) %>% 
  filter(min == 0 |min == 30) %>% 
  filter(date_time >= as.POSIXct("2022-05-03 00:00:00") &
           date_time <= as.POSIXct("2023-07-05 11:30:00")) %>% 
  mutate(vanmet_temp_c_3.5 = as.numeric(vanmet_temp_c_3.5)) %>% 
  dplyr::select(date_time, vanmet_temp_c_3.5, vanmet_rh_percent_1.5)

# Set the threshold for temperature spike
threshold <- 7

# Add a new column called smoothed_temp using a rolling mean with a 7-point window
smooth_vanmet <- vanmet %>%
  mutate(smoothed_temp = zoo::rollmean(vanmet_temp_c_3.5, k = 7, fill = NA, align = "right"))

flagged_vanmet = smooth_vanmet %>% 
  mutate(flag = ifelse(abs(vanmet_temp_c_3.5) - (smoothed_temp) > threshold, "spike", NA))

#remove flagged data
flags_removed_vanmet  =  flagged_vanmet %>%
  filter(is.na(flag))

vanmet =  flags_removed_vanmet

#CENMET
cenmet_2022 <- read_csv("./cenmet_233_a_5min_2022.csv", skip = 2) %>% 
  slice(-(1:2))

cenmet_2023 <- read_csv("./cenmet_233_a_5min_2023.csv", skip = 2) %>% 
  slice(-(1:2))

cenmet_2024 <- read_csv("./cenmet_233_a_5min_2024.csv", skip = 2) %>% 
  slice(-(1:2))

cenmet_raw = rbind(cenmet_2022, cenmet_2023, cenmet_2024) %>% 
  mutate_all(~na_if(., ""))

# Find columns starting with "flag_"
flag_cols <- grep("^Flag_", names(cenmet_raw), value = TRUE)

for (col in flag_cols) {
  col_indices <- !is.na(cenmet_raw[[col]])
  preceding_col_index <- which(colnames(cenmet_raw) == col) - 1
  
  # Replace only the corresponding cells with NA
  cenmet_raw[col_indices, preceding_col_index] <- NA
}

#clean data with smoothing window
#select only necessary columns
cenmet = cenmet_raw %>%
  rename(date_time = Date) %>%
  rename(cenmet_temp_c = AIRTEMP_MEAN_350_0_02) %>%
  rename(cenmet_rh_percent = RELHUM_MEAN_150_0_04) %>%
  add_column(strata = "Ambient") %>%
  add_column(height_m = 3.5) %>%
  mutate(min = minute(date_time)) %>%
  filter(min == 0 | min == 30) %>%
  filter(date_time >= as.POSIXct("2022-05-03 00:00:00") &
           date_time <= as.POSIXct("2023-07-05 11:30:00")) %>%
  mutate(cenmet_temp_c = as.numeric(cenmet_temp_c)) %>% 
  dplyr::select(date_time, cenmet_temp_c, cenmet_rh_percent)

# Set the threshold for temperature spike
threshold <- 7

# Add a new column called smoothed_temp using a rolling mean with a 7-point window
smooth_cenmet <- cenmet %>%
  mutate(smoothed_temp = zoo::rollmean(cenmet_temp_c, k = 7, fill = NA, align = "right"))

flagged_cenmet = smooth_cenmet %>% 
  mutate(flag = ifelse(abs(cenmet_temp_c) - (smoothed_temp) > threshold, "spike", NA))

#remove flagged data
flags_removed_cenmet  =  flagged_cenmet %>%
  filter(is.na(flag))


cenmet =  flags_removed_cenmet

#join with vanmet to compare
cenmet_comp = cenmet %>% 
  left_join(vanmet, by = "date_time") %>% 
  mutate(temp_diff = abs(cenmet_temp_c - vanmet_temp_c_3.5)) 

hist(cenmet_comp$temp_diff)

cenmet_comp_clean = cenmet_comp %>% 
  #remove any where temp_diff > 3
  filter(temp_diff < 3)

hist(cenmet_comp_clean$temp_diff)

cenmet = cenmet_comp_clean %>% 
  dplyr::select(date_time, cenmet_temp_c, cenmet_rh_percent) %>% 
  filter(!(is.na(cenmet_temp_c) & is.na(cenmet_rh_percent))) %>% 
  rename(temp_c = cenmet_temp_c,
         rh_percent = cenmet_rh_percent) %>% 
  mutate(rh_percent = as.numeric(rh_percent))

cenmet_summer <- cenmet %>% 
  drop_na() %>% 
  filter(month(date_time) %in% 6:8) %>%
  mutate(
    es = 0.6108 * exp((17.27 * temp_c) / (temp_c + 237.3)),   
    ea = es * (rh_percent / 100),                             
    vpd = es - ea,
    date = as.Date(date_time)
  ) %>%
  group_by(date) %>%
  summarise(
    daily_max_temp = max(temp_c, na.rm = TRUE),
    daily_max_vpd  = max(vpd, na.rm = TRUE)
  )

#determine maximum values
max_temp_cenmet = cenmet_summer$daily_max_temp
max_vpd_cenmet = cenmet_summer$daily_max_vpd

max_temp = 28.18062 #max(summer_daily_temp_mech$mean_daily_max_95) 
max_vpd = 2.708735 #max(summer_vpd_mean_daily_mech$mean_daily_max_95_vpd) 

#determine quantiles 
q_temp_cenmet = quantile(cenmet_summer$daily_max_temp, probs = c (0.50, 0.75, 0.95))
q_vpd_cenmet = quantile(cenmet_summer$daily_max_vpd, probs = c(0.50, 0.75, 0.95))

q_temp = quantile(summer_daily_temp_mech$mean_daily_max_95, probs = c(0.50, 0.75, 0.95))
q_vpd = quantile(summer_vpd_mean_daily_mech$mean_daily_max_95_vpd, probs = c(0.50, 0.75, 0.95))

temp_thresholds_cenmet <- list(
  q1 = q_temp_cenmet[1],
  q2 = q_temp_cenmet[2],
  q3 = q_temp_cenmet[3]
)

vpd_thresholds_cenmet <- list(
  q1 = q_vpd_cenmet[1],
  q2 = q_vpd_cenmet[2],
  q3 = q_vpd_cenmet[3]
)

temp_thresholds <- list(
  q1 = q_temp[1],
  q2 = q_temp[2],
  q3 = q_temp[3]
)

vpd_thresholds <- list(
  q1 = q_vpd[1],
  q2 = q_vpd[2],
  q3 = q_vpd[3]
)

#3m
radius = 3 #m
area = pi * radius^2  # m^2
mean_og_ht = 67.6 #m
mean_sg_ht = 35.7 #m

# loop over temp thresholds for volume
vol_temp_cenmet_3<- map_dfr(
  temp_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(temp_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(temp_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

vol_vpd_cenmet_3<- map_dfr(
  vpd_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_vpd_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(vpd_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(vpd_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

# Combine dfs for volume thresholds
volume_thresholds_cenmet_3 <- bind_cols(
  vol_temp_cenmet_3,
  vol_vpd_cenmet_3 %>% dplyr::select(-forest_type)
) %>%
  rename(
    "Forest type" = forest_type,
    "Temperature threshold volume (m³)"  = temp_volume_m3,
    "VPD threshold volume (m³)"         = vpd_volume_m3,
    "Temperature threshold (°C)"        = temp_threshold_value,
    "VPD threshold (kPa)"               = vpd_threshold_value
  ) %>% 
  mutate(
    Quantile = c("50%", "50%", "75%", "75%", "95%", "95%")
  ) %>% 
  mutate('Radius (m)' = 3) %>% 
  dplyr::select(
    "Forest type",
    "Radius (m)",
    Quantile,
    "Temperature threshold (°C)",
    "Temperature threshold volume (m³)",
    "VPD threshold (kPa)",
    "VPD threshold volume (m³)"
  ) %>% 
  arrange(`Forest type`, Quantile)


#5m
radius = 5 #m
area = pi * radius^2  # m^2
mean_og_ht = 67.6 #m
mean_sg_ht = 35.7 #m

# loop over temp thresholds for volume
vol_temp_cenmet_5<- map_dfr(
  temp_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(temp_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(temp_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

vol_vpd_cenmet_5<- map_dfr(
  vpd_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_vpd_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(vpd_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(vpd_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

# Combine dfs for volume thresholds
volume_thresholds_cenmet_5 <- bind_cols(
  vol_temp_cenmet_5,
  vol_vpd_cenmet_5 %>% dplyr::select(-forest_type)
) %>%
  rename(
    "Forest type" = forest_type,
    "Temperature threshold volume (m³)"  = temp_volume_m3,
    "VPD threshold volume (m³)"         = vpd_volume_m3,
    "Temperature threshold (°C)"        = temp_threshold_value,
    "VPD threshold (kPa)"               = vpd_threshold_value
  ) %>% 
  mutate(
    Quantile = c("50%", "50%", "75%", "75%", "95%", "95%")
  ) %>% 
  mutate('Radius (m)' = 5) %>% 
  dplyr::select(
    "Forest type",
    "Radius (m)",
    Quantile,
    "Temperature threshold (°C)",
    "Temperature threshold volume (m³)",
    "VPD threshold (kPa)",
    "VPD threshold volume (m³)"
  ) %>% 
  arrange(`Forest type`, Quantile)

#10m
radius = 10 #m
area = pi * radius^2  # m^2
mean_og_ht = 67.6 #m
mean_sg_ht = 35.7 #m

# loop over temp thresholds for volume
vol_temp_cenmet_10<- map_dfr(
  temp_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(temp_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(temp_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

vol_vpd_cenmet_10<- map_dfr(
  vpd_thresholds_cenmet,
  function(thresh_value) {
    emm_summer_max_vpd_poly %>%
      arrange(forest_type, height_m) %>%
      group_by(forest_type) %>%
      filter(
        (forest_type == "Old Growth" & height_m < mean_og_ht) |
          (forest_type == "Second Growth" & height_m < mean_sg_ht)
      ) %>%
      mutate(
        below_thresh = emmean < thresh_value,
        dh = lead(height_m) - height_m
      ) %>%
      filter(below_thresh & !is.na(dh)) %>%
      summarise(vpd_volume_m3 = round(sum(dh * area), 2), .groups = "drop") %>%
      mutate(vpd_threshold_value = round(thresh_value, 2))   # now numeric value
  }
)

# Combine dfs for volume thresholds
volume_thresholds_cenmet_10 <- bind_cols(
  vol_temp_cenmet_10,
  vol_vpd_cenmet_10 %>% dplyr::select(-forest_type)
) %>%
  rename(
    "Forest type" = forest_type,
    "Temperature threshold volume (m³)"  = temp_volume_m3,
    "VPD threshold volume (m³)"         = vpd_volume_m3,
    "Temperature threshold (°C)"        = temp_threshold_value,
    "VPD threshold (kPa)"               = vpd_threshold_value
  ) %>% 
  mutate(
    Quantile = c("50%", "50%", "75%", "75%", "95%", "95%")
  ) %>% 
  mutate('Radius (m)' = 10) %>% 
  dplyr::select(
    "Forest type",
    "Radius (m)",
    Quantile,
    "Temperature threshold (°C)",
    "Temperature threshold volume (m³)",
    "VPD threshold (kPa)",
    "VPD threshold volume (m³)"
  ) %>% 
  arrange(`Forest type`, Quantile)

volume_thresholds_cenmet = rbind(
  volume_thresholds_cenmet_3,
  volume_thresholds_cenmet_5,
  volume_thresholds_cenmet_10
)

