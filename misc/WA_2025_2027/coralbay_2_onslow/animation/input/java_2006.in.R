
# Define Sumatra 2005 scenario animation shots inputs as data frame
library(ncdf4)
library(tibble)
library(dplyr)

scenario <- list(
  multidomain_dir = "../swals/OUTPUTS/movie/java2006_FujiiSatake2006_1kms_timevarying_horizontalcomp_movie-full-ambient_sea_level_0/RUN_20261210_204933618",
  intro_title = "2006 Java Tsunami",
  title = "2006 Java Tsunami",
  dir = "java_2006",
  info_text = "On July 17 2006, a magnitude 7.7 earthquake in Java, Indonesia produced an unusually large tsunami (for its magnitude) that rose to 7.9 m near Steep Point, Western Australia.\n\n
  Geoscience Australia modelled the tsunami from the earthquake source to the coast of Western Australia.",
  info_text_2 = "",
  fps = 24,
  zlim_stage = c(-0.5, 0.5),
  zlim_speed = c(0, 0.5)
)
stopifnot(dir.exists(scenario$multidomain_dir))
scenario$sample_nc_file <- file.path(scenario$multidomain_dir, "RUN_ID00000000010000000001_00011_20261210_204933.753", "Grid_output_ID00000000010000000001.nc")

shots <- rbind(
    tibble(dir = "intro", start = 1, end = 192, file_pattern = "intro_%03d.png"),
    tibble(dir = "indian_ocean", start = 1, end = 300, file_pattern = "frame_%03d.png"),
    tibble(dir = "nw_australia", start = 181, end = 540, file_pattern = "frame_%03d.png"),
    tibble(dir = "cape_range", start = 241, end = 540, file_pattern = "frame_%03d.png"),
    tibble(dir = "onslow", start = 361, end = 600, file_pattern = "frame_%03d.png"),
    tibble(dir = "coral_bay", start = 301, end = 480, file_pattern = "frame_%03d.png"),
    tibble(dir = "shark_bay", start = 301, end = 600, file_pattern = "frame_%03d.png"),
    tibble(dir = "shelter_bay", start = 361, end = 540, file_pattern = "frame_%03d.png"),
    tibble(dir = "midwest_gascoyne", start = 421, end = 960, file_pattern = "frame_%03d.png"),
    tibble(dir = "indian_ocean", start = 961, end = 1201, file_pattern = "frame_%03d.png")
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
