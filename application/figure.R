# Draws the two maps of the application figure:
#   (a) the tree cover map (the synthetic label) with the labeled pixels,
#   (b) the estimated optimal strategy at b = 1 with the queried pixels.
# It needs results/strategy.rds from main.R, and the packages sf and maps for the map.
# The panels go through tikzDevice and pdflatex so that the text uses LaTeX fonts.

library(ggplot2)
library(tikzDevice)
source("data.R")
data <- load_data("data")
strategy <- readRDS("results/strategy.rds")

# Coordinates in km under the Albers equal-area projection of the contiguous US, and
# the state and national borders from the maps package.
project <- function(location) sf::sf_project("EPSG:4326", "EPSG:5070", as.matrix(location)) / 1000
outline <- function(database) {
  border <- maps::map(database, plot = FALSE)
  xy <- project(cbind(border$x, border$y))
  data.frame(x = xy[, 1], y = xy[, 2], piece = cumsum(is.na(border$x)))[!is.na(border$x), ]
}
states <- outline("state")
nation <- outline("usa")
pool_xy <- project(data$pool_location)
labeled_xy <- project(data$location)

# Turn a pool variable into an image: its mean over cells of 12 km, mapped to colours.
# Values above `upper` take the last colour, and cells without pool pixels stay white.
cell <- 12
x_range <- range(states$x) + c(-1, 1) * cell
y_range <- range(states$y) + c(-1, 1) * cell
n_col <- ceiling(diff(x_range) / cell)
n_row <- ceiling(diff(y_range) / cell)
cell_image <- function(value, colours, upper) {
  column <- pmin(pmax(floor((pool_xy[, 1] - x_range[1]) / cell) + 1, 1), n_col)
  row <- pmin(pmax(floor((y_range[1] + n_row * cell - pool_xy[, 2]) / cell) + 1, 1), n_row)
  average <- tapply(value, factor((column - 1) * n_row + row, levels = seq_len(n_row * n_col)), mean)
  shade <- rep("#FFFFFF", n_row * n_col)
  filled <- !is.na(average)
  shade[filled] <- rgb(colorRamp(colours)(pmin(average[filled] / upper, 1)), maxColorValue = 255)
  matrix(shade, n_row, n_col)[rep(seq_len(n_row), each = 4), rep(seq_len(n_col), each = 4)]
}

green <- c("#f3f2ec", "#dfe9d2", "#b3d3a6", "#74b27a", "#3a8a52", "#1c6236")
orange <- c("#f3f2ec", "#fbe2cb", "#f9c39b", "#f39558", "#dc6a26", "#a8460f")
navy <- "#1f3a5f"

# One panel: the image, the borders, the points, and a key below the map. The key has a
# colour bar with its title above and its end values at the sides, then the point label.
# Lengths are in pt and converted to map units (km) with pt().
width <- 3.18                                         # panel width in inches
key_height <- 25.7                                    # height of the key strip in pt
height <- diff(y_range) / diff(x_range) * width + key_height / 72.27
text_size <- 8
pt_per_mm <- 72.27 / 25.4
titles <- c("Tree cover $\\widetilde Y$", "Optimal strategy $\\widehat\\rho$")
map_panel <- function(image, points, colours, title, low, high, point_label) {
  pt <- function(value) value * diff(x_range) / (width * 72.27)
  text_width <- function(text) pt(getLatexStrWidth(text) * text_size / 10)
  bar_width <- max(sapply(titles, text_width))        # same bar length in both panels
  bottom <- y_range[2] - pt(height * 72.27)
  key_width <- text_width(low) + pt(2.3) + bar_width + pt(2.3) + text_width(high) +
    pt(11.4) + pt(3.8) + text_width(point_label)
  bar_left <- x_range[1] + (diff(x_range) - key_width) / 2 + text_width(low) + pt(2.3)
  bar_right <- bar_left + bar_width
  dot <- bar_right + pt(2.3) + text_width(high) + pt(11.4)
  bar <- matrix(rgb(colorRamp(colours)(seq(0, 1, length.out = 256)), maxColorValue = 255), 1)
  label <- function(x, text, hjust, colour = "black", y = bottom + pt(4.9)) {
    annotate("text", x = x, y = y, label = text, hjust = hjust, vjust = 0,
             size = text_size / pt_per_mm, colour = colour)
  }
  ggplot() +
    annotation_raster(image, x_range[1], x_range[1] + n_col * cell, y_range[1], y_range[1] + n_row * cell) +
    geom_path(data = states, aes(x, y, group = piece), colour = "white", alpha = 0.8,
              linewidth = 0.3 / (0.75 * pt_per_mm)) +
    geom_path(data = nation, aes(x, y, group = piece), colour = "#7d848e",
              linewidth = 0.4 / (0.75 * pt_per_mm)) +
    geom_point(data = points, aes(x, y), colour = navy, shape = 16, stroke = 0, size = 0.5) +
    annotation_raster(bar, bar_left, bar_right, bottom + pt(4.6), bottom + pt(9.2)) +
    label(bar_left - pt(2.3), low, 1, "grey30") + label(bar_right + pt(2.3), high, 0, "grey30") +
    label((bar_left + bar_right) / 2, title, 0.5, y = bottom + pt(13.3)) +
    label(dot + pt(3.8), point_label, 0) +
    annotate("point", x = dot, y = bottom + pt(6.9), colour = navy, shape = 16, stroke = 0, size = 0.95) +
    coord_fixed(xlim = x_range, ylim = c(bottom, y_range[2]), expand = FALSE, clip = "off") +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
}
panel_a <- map_panel(cell_image(data$pool_map, green, 100), data.frame(x = labeled_xy[, 1], y = labeled_xy[, 2]),
                     green, titles[1], "0\\%", "100\\%", "Labeled pixels")
panel_b <- map_panel(cell_image(strategy$rho, orange, 3),
                     data.frame(x = pool_xy[strategy$queried, 1], y = pool_xy[strategy$queried, 2]),
                     orange, titles[2], "0", "$\\geq 3$", "Queried pixels")

# Save a plot as results/<name>.pdf: write TikZ code, then compile it with pdflatex.
save_pdf <- function(plot, name) {
  tex <- file.path(tempdir(), paste0(name, ".tex"))
  tikz(tex, width = width, height = height, standAlone = TRUE,
       packages = c(getOption("tikzLatexPackages"), "\\usepackage{amsmath}"))
  print(plot)
  invisible(dev.off())
  system2("pdflatex", c("-interaction=batchmode", "-output-directory", shQuote(tempdir()), shQuote(tex)),
          stdout = FALSE)
  invisible(file.copy(sub("tex$", "pdf", tex), file.path("results", paste0(name, ".pdf")), overwrite = TRUE))
}
save_pdf(panel_a, "application-data")
save_pdf(panel_b, "application-design")
