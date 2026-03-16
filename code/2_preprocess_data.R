library(here)

pv_data <- read_csv(here("data",target_file), col_types = cols(dt = col_datetime(format = "%Y-%m-%d %H:%M:%S"), 
                                                               timeline_start_dt = col_datetime(format = "%Y-%m-%d %H:%M:%S")))

pv_data <- pv_data %>% arrange(deployid,dt)
