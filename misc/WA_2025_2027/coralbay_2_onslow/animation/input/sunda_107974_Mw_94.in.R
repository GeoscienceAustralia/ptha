
# Define Sumatra 2005 scenario animation shots inputs as data frame
library(ncdf4)
library(tibble)
library(dplyr)

scenario <- list(
  multidomain_dir = "../swals/OUTPUTS/movie/sunda2_row_0107974_Mw_94_HS-full-ambient_sea_level_0/RUN_20261207_182302287",
  intro_title = "Hypothetical Tsunami (Mw 9.4)",
  title = "Hypothetical Tsunami (Mw 9.4)",
  dir = "sunda_107974_Mw_94",
  info_text = "Geoscience Australia modelled hundreds of tsunami scenarios as part of a hazard assessment from Geraldton to Onslow.",
  info_text_2 = "This simulation shows one example - a hypothetical Mw 9.4 on the eastern Sunda Arc.\n\nScientists are uncertain whether such large earthquakes can occur here [1]. They are included in tsunami hazard assessments to translate this uncertainty to the coast.",
  footnote_2 = "[1] Berryman K., Wallace L., Hayes G., Bird P., Wang K., Basili R., Lay T., Pagani M., Stein R., Sagiya T., 
Rubin C., Barreintos S., Kreemer C., Litchfield N., Stirling M., Gledhill K., Haller K., Costa C. (2015) The GEM 
Faulted Earth Subduction Interface Characterisation Project, Version 2.0, April 2015, GEM Faulted Earth 
Project, available from http://www.nexus.globalquakemodel.org/gem-faulted-earth/posts",
  fps = 24,
  zlim_stage = c(-3, 3),
  zlim_speed = c(0, 3)
)
stopifnot(dir.exists(scenario$multidomain_dir))
scenario$sample_nc_file <- file.path(scenario$multidomain_dir, "RUN_ID00000000010000000001_00118_20261207_182302.773", "Grid_output_ID00000000010000000001.nc")

shots <- rbind(
    tibble(dir = "intro", start = 1, end = 384, file_pattern = "intro_%03d.png"),
    tibble(dir = "indian_ocean", start = 1, end = 120*4, file_pattern = "frame_%03d.png"),
    tibble(dir = "nw_australia", start = 181, end = 600, file_pattern = "frame_%03d.png"),
    tibble(dir = "onslow", start = 181, end = 780, file_pattern = "frame_%03d.png"),
    tibble(dir = "cape_range", start = 241, end = 120*7, file_pattern = "frame_%03d.png"),
    tibble(dir = "coral_bay", start = 301, end = 900, file_pattern = "frame_%03d.png"),
    tibble(dir = "midwest_gascoyne", start = 301, end = 120*8, file_pattern = "frame_%03d.png"),
    tibble(dir = "indian_ocean", start = 120*7+1, end = 120*10+1, file_pattern = "frame_%03d.png")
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
