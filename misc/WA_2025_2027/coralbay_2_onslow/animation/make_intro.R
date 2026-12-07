#' Make the introduction slides
#' Uses text content from input scenario
library(magick)
library(purrr)
library(dplyr)

source("input/sumatra_2005.in.R")

n_slides <- c(8 * scenario$fps, 8 * scenario$fps, 0 * scenario$fps)

ga_logo <- image_read("input/intro_images/geoscience_inline.png")
ga_logo <- image_scale(ga_logo, "x180")
# ga_logo <- image_extent(ga_logo, "1260x100", gravity = "east", color = "white")
right_logo_pad <- image_blank(20, 100, "white")
ga_logo <- image_append(c(ga_logo, right_logo_pad))

dfes_logo <- image_read("input/intro_images/DFES_Safer_State_Logo_Landscape-Blue-01.png")
dfes_logo <- image_scale(dfes_logo, "x180") %>%
  image_crop("400x180")

logo <- image_append(c(dfes_logo, right_logo_pad, ga_logo))
logo <- image_extent(logo, "1260x180", gravity = "east", color = "white")


intro_dir <- file.path(scenario$dir, "intro")

# first slide
wrapped_text <- paste(strwrap(scenario$info_text, width = 42), collapse = "\n")
intro1 <- image_blank(1280, 700-200-20, "white") %>%
  image_annotate(
    scenario$intro_title,
    font = "C059",
    size = 64,
    color = "#00718B",
    gravity = "north",
    location = "+0+10"
  ) %>%
  image_annotate(
    wrapped_text,
    font = "C059",
    size = 42,
    color = "black",
    gravity = "west",
    location = "+200+0"
  )
bottom_space <- image_blank(1280, 20, "white")
intro1 <- image_append(c(intro1, logo, bottom_space), stack = TRUE)

dir.create(intro_dir, showWarnings = FALSE)

intro_id <- seq_len(n_slides[1])
map(intro_id, ~ {
  filename <- file.path(intro_dir, sprintf("intro_%03d.png", .x))
  image_write(intro1, path = filename)
})
