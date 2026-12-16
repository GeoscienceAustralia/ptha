
# Define Sumatra 2005 scenario animation shots inputs as data frame
library(ncdf4)
library(tibble)
library(dplyr)

scenario <- list(
  multidomain_dir = "../swals/OUTPUTS/movie/sumatra2005_Fujii20_movie-full-ambient_sea_level_0/RUN_20261211_072505631",
  intro_title = "2005 Sumatra Tsunami",
  title = "2005 Sumatra Tsunami",
  dir = "sumatra_2005",
  info_text = "On March 28, 2005, 3 months after the 2004 Indian Ocean Earthquake, a magnitude 8.6 earthquake offshore from   northern Sumatra produced a tsunami.\n\nGeoscience Australia modelled the tsunami from the earthquake source to the coast of Western Australia.",
  info_text_2 = "",
  info_text_3 = "",
  fps = 24,
  zlim_stage = c(-0.15, 0.15),
  zlim_speed = c(0, 0.5)
)
stopifnot(dir.exists(scenario$multidomain_dir))
scenario$sample_nc_file <- file.path(scenario$multidomain_dir, "RUN_ID00000000010000000001_00011_20261211_072505.844", "Grid_output_ID00000000010000000001.nc")

shots <- rbind(
    tibble(dir = "intro", start = 1, end = 160, file_pattern = "intro_%03d.png"),
    tibble(dir = "indian_ocean", start = 1, end = 120*4, file_pattern = "frame_%03d.png"),
    tibble(dir = "nw_australia", start = 120*3.5+1, end = 120*7, file_pattern = "frame_%03d.png"),
    tibble(dir = "cape_range", start = 120*4.5+1, end = 120*7, file_pattern = "frame_%03d.png"),
    tibble(dir = "onslow", start = 120*5+1, end = 120*8, file_pattern = "frame_%03d.png"),
    tibble(dir = "coral_bay", start = 120*4+1, end = 120*8, file_pattern = "frame_%03d.png"),
    tibble(dir = "midwest_gascoyne", start = 120*4.5+1, end = 120*8, file_pattern = "frame_%03d.png"),
    tibble(dir = "indian_ocean", start = 120*8+1, end = 120*10+1, file_pattern = "frame_%03d.png")
    #,
    # tibble(dir = "../outro", start = 1, end = 192, file_pattern = "outro_%03d.png")
) %>%
    # see how long they'll be with their framerate
    mutate(sec = (end - start) / scenario$fps)


# read times saved in the netcdf output.
# Beware, it may have some floating point issues
get_output_times <- function(nc_file) {
  fid <- nc_open(nc_file)
  OUTPUT_TIMES <- ncvar_get(fid, "time")
  # round to the nearest microsecond to avoid floating point issues
  OUTPUT_TIMES <- round(OUTPUT_TIMES, 3)
  nc_close(fid)
  return(OUTPUT_TIMES)
}

file_path = file.path(scenario$dir, "times.csv")
dir.create(scenario$dir)
if (file.exists(file_path)) {
  OUTPUT_TIMES <- read.csv(file_path)
} else {
  OUTPUT_TIMES <- get_output_times(scenario$sample_nc_file)
  write.table(OUTPUT_TIMES, file_path, row.names = FALSE, col.names = "seconds")
}

scenario$time <- list(seconds = OUTPUT_TIMES$seconds)
scenario$time_index <- seq_along(scenario$time$seconds)
