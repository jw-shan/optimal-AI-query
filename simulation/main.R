# MAIN FILE of the simulation study (Section 6). Run this one.
# It runs the Monte Carlo, then makes the simulation table and the simulation figure.
#   Rscript main.R     (or source it in RStudio, with this folder as the working directory)
# Everything it produces goes to results/.

n_rep   <- 1000                          # Monte Carlo replications
n_cores <- parallel::detectCores() - 1   # use 1 on Windows
n       <- 1000                          # labeled sample size
N       <- 100000                        # pool size
budgets <- c(0.25, 0.5, 1:9)             # budgets b; about b * n pool units are queried

source("dgp.R")
source("method.R")
dir.create("results", showWarnings = FALSE)

# Replication r uses the seed 4100000 + r, so the cores used do not change the results.
results <- parallel::mclapply(1:n_rep, function(r) {
  cbind(replication = r, one_replication(seed = 4100000 + r, n, N, budgets))
}, mc.cores = n_cores)
saveRDS(do.call(rbind, results), "results/simulation.rds")

source("table.R")   # the simulation table, printed and saved as results/table.csv
source("figure.R")  # the three panels of the simulation figure, saved as PDF
