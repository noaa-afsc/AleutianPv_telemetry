library(dplyr)
library(terra)

# 1. Extract the distance to coast for every observation
coords <- cbind(pvDatEast_noNA$x, pvDatEast_noNA$y)
pvDatEast_noNA$d2c <- terra::extract(covs$barrier, coords)[, 1] 

# 2. Summarize the maximum distance to coast for each individual seal
track_summary <- pvDatEast_noNA %>%
  group_by(id) %>%
  summarize(
    # Using the 95th percentile to ignore single GPS glitches
    max_d2c = quantile(d2c, probs = 0.95, na.rm = TRUE) 
  ) %>%
  # Sort them so we can easily see the natural break in the console
  arrange(max_d2c)

# --- FIND YOUR THRESHOLD ---
# Print the distances to the console. You will likely see a jump in the 
# numbers between the coastal seals and that southwest seal.
print(track_summary, n = 30)

# 3. Set your manual distance threshold.
dist_cutoff <- 82000

# Create clear labels based on the cutoff
track_summary$behavior <- ifelse(track_summary$max_d2c > dist_cutoff, "Offshore", "Coastal")

message("Group assignments:")
print(table(track_summary$behavior))

# 4. Merge the labels back to the full dataset
pvDatEast_labelled <- pvDatEast_noNA %>%
  left_join(dplyr::select(track_summary, id, behavior), by = "id")

# 5. Split the data into two separate tracking dataframes
dat_coastal <- pvDatEast_labelled %>% filter(behavior == "Coastal")
dat_offshore <- pvDatEast_labelled %>% filter(behavior == "Offshore")

# 6. Re-apply the dataLangevin classes and attributes
class(dat_coastal) <- c("dataLangevin", "data.frame")
attr(dat_coastal, "time.unit") <- attr(pvDatEast_noNA, "time.unit")
attr(dat_coastal, "coord") <- attr(pvDatEast_noNA, "coord")

class(dat_offshore) <- c("dataLangevin", "data.frame")
attr(dat_offshore, "time.unit") <- attr(pvDatEast_noNA, "time.unit")
attr(dat_offshore, "coord") <- attr(pvDatEast_noNA, "coord")

library(ggplot2)

# 1. Generate the base map using your package's native method
# (You can swap 'mask' for 'd2coast_rast' if you prefer to see the gradient)
base_plot <- plot(pvDatEast_noNA, 
                  spatialCovs = list(Background = mask), 
                  compact = TRUE)[[1]]

# 2. Add the tracks colored by the new behavioral label
behavior_plot <- base_plot + 
  
  # Add the paths, grouped by individual animal (id) but colored by their cluster
  ggplot2::geom_path(data = pvDatEast_labelled, 
                     aes(x = x, y = y, group = id, color = behavior), 
                     linewidth = 0.6, alpha = 0.8) +
  
  # Add the observation points
  ggplot2::geom_point(data = pvDatEast_labelled, 
                      aes(x = x, y = y, color = behavior), 
                      shape = 16, size = 1, alpha = 0.8) +
  
  # Apply distinct colors for the behaviors and hide the base plot's default tracks
  ggplot2::scale_color_manual(
    name = "Behavioral Group",
    values = c(
      "Coastal" = "tomato", 
      "Offshore" = "dodgerblue",
      "Observed" = "transparent" # Prevents the base plot's grey tracks from duplicating in the legend
    )
  ) +
  
  # Clean up the titles
  ggplot2::labs(title = "K-Means Clustering: Coastal vs. Offshore Seals") +
  ggplot2::theme(legend.position = "right")

# 3. Render the plot
plot(behavior_plot)

pvDatEast_noNA$offshore <- ifelse(pvDatEast_labelled$behavior=="Offshore",1,0)
