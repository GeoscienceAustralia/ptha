#' Make symlink to fresh frames directory and count
#' then combine into a movie with ffmpeg
library(tibble)


# load camera shots data frame
source("input/java_2006.in.R")
# source("input/sumatra_2005.in.R")
# source("input/sumatra_2004.in.R")
# source("input/sunda_107974_Mw_94.in.R")
flow_variable <- "speed"

frame_dir <- file.path(scenario$dir, flow_variable, "frames")
stopifnot(!dir.exists(frame_dir))
dir.create(frame_dir)

# consistent frame count for output
i <- 0

print(paste0("Copying all png files into ", frame_dir, " with single frame count."))
for (scene_idx in seq_len(nrow(shots))) {
  scene <- shots[scene_idx, ]
  tt <- seq.int(scene$start, scene$end)
  filenames <- sprintf(scene$file_pattern, tt)

  if (scene$dir == "intro") {
    src <- file.path(scenario$dir, scene$dir, filenames)
  } else {
    src <- file.path(scenario$dir, flow_variable, scene$dir, filenames)
  }
  src <- normalizePath(src, mustWork = TRUE)

  missing <- !file.exists(src)
  if (any(missing)) {stop("Missing image: ", src[which(missing)[1]])}

  dest <- file.path(
    frame_dir,
    sprintf("frame_%05d.png", seq.int(i, length.out = length(src)))
  )
  to_link <- !file.exists(dest)

  # make symlinks
  ok <- file.symlink(from = src[to_link], to   = dest[to_link])
  if (!all(ok)) {stop("Failed to create symlink: ", dest[to_link][which(!ok)[1]])}

  i <- i + length(src)
}

path_save <- file.path(scenario$dir, flow_variable, paste0(scenario$dir, ".mp4"))
path_save <- if (flow_variable == "speed") sub(".mp4", "_speed.mp4", path_save) else path_save

# merge shots into movie with ffmpeg
cmd <- paste0(
    "ffmpeg -framerate ", scenario$fps, " -i ", frame_dir, "/frame_%05d.png -preset slow -c:v libx264 -pix_fmt yuv420p ", path_save
  )
print(cmd)
system(cmd)

unlink(frame_dir)
