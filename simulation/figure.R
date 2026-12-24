# Draws the three panels of the simulation figure from results/simulation.rds:
#   (a) relative efficiency against the budget, (b) recovered fraction against the budget,
#   (c) the optimal strategy at two budgets next to uniform sampling.
# The panels go through tikzDevice and pdflatex so that the text uses LaTeX fonts.

library(ggplot2)
library(tikzDevice)
source("dgp.R")  # for population_rho(), used in panel (c)

# Relative efficiency (RE) of each strategy at each budget.
results <- readRDS("results/simulation.rds")
re <- function(method) {
  r <- results[results$method == method, ]
  as.vector(tapply(r$estimate, r$b, sd)) / sd(results$estimate[results$method == "Labeled-only"])
}
budgets <- sort(unique(results$b[results$method == "Optimal"]))
curves <- data.frame(strategy = factor(rep(c("uniform", "optimal"), each = length(budgets)),
                                       levels = c("uniform", "optimal")),
                     b = budgets, re = c(re("Uniform"), re("Optimal")))
# Recovered fraction: share of the variance gain from querying everything (b = Inf)
# over querying nothing (b = 0) that is already obtained at budget b.
curves$recovery <- (re("No query")^2 - curves$re^2) / (re("No query")^2 - re("Query all")^2)

# Common look of the panels.
theme_paper <- theme_bw(base_size = 9) +
  theme(panel.border = element_blank(), panel.grid = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5),
        axis.ticks = element_line(colour = "black", linewidth = 0.5),
        axis.text = element_text(size = 9, colour = "black"), axis.title = element_text(size = 9),
        legend.title = element_blank(), legend.text = element_text(size = 8),
        legend.key.width = grid::unit(1.4, "lines"), legend.key.height = grid::unit(0.7, "lines"),
        legend.background = element_rect(fill = "white", colour = NA),
        legend.margin = margin(1, 3, 1, 3), legend.position = "inside",
        plot.margin = margin(6, 4, 2, 2))
legend_at <- function(x, y, hjust, vjust) {
  theme(legend.position.inside = c(x, y), legend.justification = c(hjust, vjust))
}
dotted <- function(...) annotate("segment", ..., linetype = "dotted", colour = "grey50", linewidth = 0.5)
lines_and_points <- list(
  geom_line(aes(linetype = strategy), linewidth = 0.45),
  geom_point(aes(shape = strategy), fill = "white", size = 1.5, stroke = 0.55),
  scale_linetype_manual(values = c(uniform = "22", optimal = "solid")),
  scale_shape_manual(values = c(uniform = 21, optimal = 19)),
  scale_x_continuous(breaks = c(1, 3, 5, 7, 9)), theme_paper)

# Panel (a). The dotted guides mark the two relative efficiencies at b = 1.
re_at_1 <- curves$re[curves$b == 1]
ticks <- seq(0.2, 1, 0.1)
ticks <- c(re_at_1, ticks[sapply(ticks, function(t) min(abs(t - re_at_1))) > 0.06])
bottom <- min(curves$re) - 0.04
panel_a <- ggplot(curves, aes(b, re)) +
  dotted(x = 1, xend = 1, y = bottom, yend = re_at_1[1]) +
  dotted(x = 0, xend = 1, y = re_at_1, yend = re_at_1) +
  lines_and_points +
  scale_y_continuous(breaks = ticks, labels = function(x) sprintf("%.2f", x)) +
  coord_cartesian(xlim = c(0, 9.6), ylim = c(bottom, max(curves$re) + 0.04), expand = FALSE) +
  labs(x = "$b$", y = "Relative efficiency") + legend_at(0.99, 0.99, 1, 1)

# Panel (b). The dotted guides mark what the optimal strategy recovers at b = 1 and the
# budget that uniform sampling needs to recover the same (linear interpolation).
target <- curves$recovery[curves$strategy == "optimal" & curves$b == 1]
uniform <- curves[curves$strategy == "uniform", ]
b_uniform <- approx(uniform$recovery, uniform$b, target)$y
panel_b <- ggplot(curves, aes(b, recovery)) +
  geom_hline(yintercept = 1, linetype = "53", colour = "grey40", linewidth = 0.45) +
  dotted(x = 0, xend = b_uniform, y = target, yend = target) +
  dotted(x = c(1, b_uniform), xend = c(1, b_uniform), y = 0, yend = target) +
  lines_and_points +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = function(x) paste0(round(100 * x), "\\%")) +
  coord_cartesian(xlim = c(0, 9.6), ylim = c(0, 1.12), expand = FALSE) +
  labs(x = "$b$", y = "Recovered fraction") + legend_at(0.88, 0.04, 1, 0)

# Panel (c). Population optimal strategy at b = 0.5 and 4, and uniform sampling (rho = 1).
x <- seq(-2, 2, length.out = 1201)
labels <- c("uniform (any $b$)", "optimal ($b = 0.5$)", "optimal ($b = 4$)")
strategies <- data.frame(x = x, rho = c(rep(1, length(x)), population_rho(x, 0.5), population_rho(x, 4)),
                         strategy = factor(rep(labels, each = length(x)), levels = labels))
panel_c <- ggplot(strategies, aes(x, rho, linetype = strategy, colour = strategy, linewidth = strategy)) +
  geom_line() +
  scale_linetype_manual(values = c("dotted", "solid", "42")) +
  scale_colour_manual(values = c("grey30", "black", "black")) +
  scale_linewidth_manual(values = c(0.55, 0.45, 0.45)) +
  scale_x_continuous(breaks = -2:2) +
  coord_cartesian(xlim = c(-2, 2), ylim = c(0, 1.3 * max(strategies$rho)), expand = FALSE) +
  labs(x = "$x$", y = "$\\rho$") + theme_paper + legend_at(0.5, 0.98, 0.5, 1) +
  theme(legend.key.width = grid::unit(1.2, "lines"), plot.margin = margin(6, 7, 2, 2))

# Save a plot as results/<name>.pdf: write TikZ code, then compile it with pdflatex.
save_pdf <- function(plot, name, width, height = 1.9) {
  tex <- file.path(tempdir(), paste0(name, ".tex"))
  tikz(tex, width = width, height = height, standAlone = TRUE,
       packages = c(getOption("tikzLatexPackages"), "\\usepackage{amsmath}"))
  print(plot)
  invisible(dev.off())
  system2("pdflatex", c("-interaction=batchmode", "-output-directory", shQuote(tempdir()), shQuote(tex)),
          stdout = FALSE)
  invisible(file.copy(sub("tex$", "pdf", tex), file.path("results", paste0(name, ".pdf")), overwrite = TRUE))
}
save_pdf(panel_a, "simulation-efficiency", 2.3)
save_pdf(panel_b, "simulation-recovery", 2.3)
save_pdf(panel_c, "simulation-allocation", 1.75)
