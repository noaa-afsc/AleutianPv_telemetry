library(here)
library(readr)
library(tidyverse)
library(sf)
library(marmap)
library(langevinSSM)

pv_data <- read_csv(here("data","AleutianPv_DiveData4analysis.csv"), col_types = cols(dt = col_datetime(format = "%Y-%m-%d %H:%M:%S"), 
                                                                                      timeline_start_dt = col_datetime(format = "%Y-%m-%d %H:%M:%S")))

pv_data <- pv_data %>% arrange(deployid,dt) 

pv_locs <- pv_data %>% rename(id=deployid,date=dt,lc=quality,smaj=error_semi_major_axis,smin=error_semi_minor_axis,eor=error_ellipse_orientation)

pv_locs$x.err <- pv_locs$y.err <- NA
pv_locs$x.err[which(pv_locs$dt_type=="FastGPS")] <- pv_locs$y.err[which(pv_locs$dt_type=="FastGPS")] <- 50

pv_locs <- pv_locs %>% select(id,sex,age_class,date,dt_type,lc,latitude,longitude,smaj,smin,eor,x.err,y.err)

pv_locs_clean <- pv_locs %>% 
  filter(latitude > 40 & latitude < 75) %>% 
  filter(longitude < -150 | longitude > 150)

pv_locs_sf <- sf::st_as_sf(pv_locs_clean, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) %>% 
  sf::st_transform(crs = 3571)

capture_regions <- pv_locs_sf %>%
  sf::st_drop_geometry() %>% 
  filter(dt_type == "capture_location") %>%
  mutate(
    region = case_when(
      longitude > -169.5 & longitude < 0 ~ "eastern",
      longitude < -179.5 | longitude > 0 ~ "western",
      TRUE ~ "central"
    )
  ) %>%
  select(id, region) %>%
  distinct()

predTimes <- pv_locs %>% 
  filter(dt_type=="dive_mid") %>% 
  select(id,date) %>%
  left_join(capture_regions, by = "id")

saveRDS(predTimes, file = here("data","processed","predTimes.rds"))

pv_locs_sf <- pv_locs_sf %>%
  select(-any_of("region")) %>% 
  left_join(capture_regions, by = "id")

pv_locs_sf <- pv_locs_sf %>% filter(dt_type=="Argos" | dt_type=="FastGPS")

pv_locs_sf$lc[which(pv_locs_sf$dt_type=="FastGPS")] <- "G"
pv_locs_sf <- pv_locs_sf %>% filter(id!="PV2016_3015_16A0237") # not enough observations

saveRDS(pv_locs_sf, file = here("data","processed","pv_locs_sf.rds"))