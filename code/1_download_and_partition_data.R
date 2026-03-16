library(googledrive)
library(readr)
library(dplyr)
library(stringr)
library(purrr)
library(tidyr)
library(here)
library(fs)

drive_auth(scopes = "https://www.googleapis.com/auth/drive")

meta_file <- "1vgophedYHJIa6HSPMltKtSLvRhMow7OVeWpdNGG2kW8" # google drive id for `AleutianPv_DiveDataDetails.docx`
drive_download(as_id(meta_file),path=here("data",drive_get(id = as_id(meta_file))$name),overwrite = TRUE)

file_id <- "13NhSD2aecO_3vvVDMDewNRgaIm-qFDSO" # google drive id for 'AleutianPv_DiveData4analysis.csv'
target_file <- drive_get(id = as_id(file_id))$name
target_file

drive_download(as_id(file_id),path=here("data",target_file),overwrite = TRUE)
  
pv_data <- read_csv(here("data",target_file))
orig_spec <- spec(pv_data)

rows_per_chunk <- 100000 

chunk_num <- 1
base_name <- str_remove(target_file, "\\.csv$")

read_csv_chunked(here("data",target_file), callback = function(chunk, pos) {
  chunk_path <- paste0(here("data",base_name), "_part", str_pad(chunk_num, 3, pad = "0"), ".csv")
  write_csv(chunk, chunk_path)
  message("  Created: ", chunk_path)
  chunk_num <<- chunk_num + 1
}, chunk_size = rows_per_chunk,
   col_types = orig_spec)


## test recovery of original files
seeds <- dir_ls(here("data"), recurse = TRUE, regexp = "_part001\\.csv$")

for (seed in seeds) {

  pattern <- str_replace(seed, "_part001\\.csv$", "_part[0-9]+\\.csv")
  pattern_escaped <- gsub("\\.", "\\\\.", pattern) # Escape dots for regex
  
  all_parts <- dir_ls(path_dir(seed), regexp = pattern_escaped) %>% sort()
  
  all_parts %>%
    map_df(~read_csv(.x, col_types = orig_spec)) %>%
    write_csv(here("data","test.csv"))
  
  test <- read_csv(here("data","test.csv"))
  
  if(!all.equal(pv_data,test)) {
    stop("original ",basename(str_replace(seed, "_part001\\.csv$", ".csv"))," file not recovered")
  } else {
    message("Success!")
    file_delete(here("data","test.csv"))
    rm(pv_data)
  }  
  
}