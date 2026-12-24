# Makes the simulation table from results/simulation.rds: bias, SD, average estimated
# SE, relative efficiency (SD over the SD of labeled-only) and coverage of the 95% CI.
# The last row is the misspecified-OLS case quoted in the text.

source("dgp.R")  # for true_slope
results <- readRDS("results/simulation.rds")
sd_labeled <- sd(results$estimate[results$method == "Labeled-only"])

shown <- data.frame(method = c("Labeled-only", "No query", "Uniform", "Optimal", "Optimal",
                               "Query all", "Optimal, OLS nuisances"),
                    b = c(NA, 0, 1, 1, 9, Inf, 1))
table <- do.call(rbind, lapply(seq_len(nrow(shown)), function(i) {
  r <- results[results$method == shown$method[i] & results$b %in% shown$b[i], ]
  error <- r$estimate - true_slope
  data.frame(method = shown$method[i], b = shown$b[i], query_percent = mean(r$query_percent),
             bias = mean(error), sd = sd(error), se = mean(r$se), re = sd(error) / sd_labeled,
             cp = mean(abs(error) <= qnorm(0.975) * r$se))
}))

print(table, digits = 3, row.names = FALSE)
write.csv(table, "results/table.csv", row.names = FALSE)
