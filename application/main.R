# MAIN FILE of the tree cover application (Section 7). Run this one.
# First put the two raw data files in data/ (the README says where to get them). Then
#   Rscript main.R     (or source it in RStudio, with this folder as the working directory)
# It regresses tree cover on aridity, elevation and slope, with the labeled pixels only
# and with the proposed method at several budgets, then makes the application table and
# the two maps of the application figure. Everything it produces goes to results/.

budgets <- c(1, 5, 20, Inf)  # budgets b; Inf means every pool pixel is queried
K       <- 5                 # number of folds
seed    <- 202612

source("data.R")
source("method.R")
dir.create("results", showWarnings = FALSE)

data <- load_data("data")
data$M <- diag(c(0, 1, 1, 1))  # the criterion is the total variance of the three slopes
n <- length(data$y)
N <- length(data$pool_map)

# Random draws, made once: the query draws and the folds. The labeled data outside a
# fold is split into two halves for the nuisance fits.
set.seed(seed)
data$query_draw <- runif(N)  # pool pixel j is queried if query_draw[j] <= its query probability
fold <- sample(rep(1:K, length.out = n))
pool_fold <- sample(rep(1:K, length.out = N))
splits <- lapply(1:K, function(k) {
  training <- which(fold != k)
  first <- sample(training, floor(length(training) / 2))
  list(first = first, second = setdiff(training, first),
       held = which(fold == k), pool = which(pool_fold == k))
})

# Labeled-only least squares, with its gradient and Hessian.
Z <- data$Z
data$beta_labeled <- drop(solve(crossprod(Z), crossprod(Z, data$y)))
data$gradient <- Z * (drop(Z %*% data$beta_labeled) - data$y)
data$hessian <- crossprod(Z) / n
H_inv <- solve(data$hessian)
labeled_only <- list(estimate = data$beta_labeled, queried = FALSE,
                     covariance = H_inv %*% cov(data$gradient) %*% H_inv / n)

# Nuisance fits, one per fold (the long number is just the seed of the XGBoost fits),
# then the proposed estimator at each budget.
fits <- lapply(1:K, function(k) fit_nuisance(data, splits[[k]], seed = 1009 * seed + 5000 + 50 * k))
estimates <- c(list(labeled_only), lapply(budgets, function(b) proposed(data, fits, b)))

# The application table: estimate, SE and 95% CI of the three slopes in original units.
table <- do.call(rbind, lapply(estimates, function(fit) {
  estimate <- drop(data$to_original %*% fit$estimate)[2:4]
  se <- sqrt(diag(data$to_original %*% fit$covariance %*% t(data$to_original)))[2:4]
  row <- c(rbind(estimate, se, estimate - qnorm(0.975) * se, estimate + qnorm(0.975) * se))
  names(row) <- paste(rep(c("aridity", "elevation", "slope"), each = 4),
                      c("est", "se", "lower", "upper"), sep = "_")
  data.frame(queries = sum(fit$queried), query_percent = 100 * mean(fit$queried), as.list(row))
}))
table <- cbind(method = c("Labeled-only", rep("Proposed", length(budgets))), b = c(NA, budgets), table)
print(table, digits = 3, row.names = FALSE)
write.csv(table, "results/table.csv", row.names = FALSE)

# Keep the estimated strategy and the queried pixels at b = 1 for the maps.
saveRDS(data.frame(estimates[[2]][c("rho", "queried")]), "results/strategy.rds")
source("figure.R")
