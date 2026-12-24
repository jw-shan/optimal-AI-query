# The method, written for the simulation (least squares of y on (1, x), slope as target).
# It follows Algorithm 1 of the paper and has three pieces:
#   waterfill()     the water-filling query strategy
#   fit_nuisance()  the nuisance estimates for one fold
#   proposed()      the augmented estimator at a given budget and strategy
# one_replication() at the bottom runs every method on one simulated data set.

library(mgcv)

# Water-filling rule: rho = min{cap, max(s / tau - 1, 0) / b}, where the level tau is
# chosen so that rho averages to one over the pool signals s. Returns rho as a function.
waterfill <- function(s, b, cap) {
  rho <- function(s, tau) pmin(cap, pmax(s / tau - 1, 0) / b)
  tau <- uniroot(function(tau) mean(rho(s, tau)) - 1, max(s) * c(1e-12, 1),
                 tol = 1e-11 * max(s))$root
  function(s) rho(s, tau)
}

# Regress a response on x, or on x and the synthetic label, and return the fitted function.
# learner is "GAM" (penalized splines) or "OLS" (linear, misspecified on purpose).
regress <- function(response, predictors, learner) {
  d <- cbind(predictors, response = response)
  fit <- if (learner == "OLS") {
    lm(response ~ ., data = d)
  } else if (ncol(predictors) == 1) {
    gam(response ~ s(x, bs = "cr", k = 10), data = d, method = "REML")
  } else {
    gam(response ~ te(x, synthetic, bs = c("cr", "cr"), k = c(6, 6)), data = d, method = "REML")
  }
  function(newdata) as.numeric(predict(fit, newdata))
}

# Nuisance estimates for one fold, fitted on the labeled data outside the fold.
# The gradient of the loss is z (z'beta - y) with z = (1, x), so its conditional means
# come from two outcome regressions, m(x) = E(Y | x) and mt(x, yt) = E(Y | x, yt):
#   mu = z (z'beta - m)   and   mu~ - mu = z (m - mt).
fit_nuisance <- function(data, split, learner) {
  labeled <- data.frame(x = data$x, synthetic = data$synthetic)
  pool <- data.frame(x = data$pool_x, synthetic = data$pool_synthetic)
  first <- split$first
  second <- split$second

  # First half: preliminary least squares and the two outcome regressions.
  z <- cbind(1, data$x[first])
  beta <- drop(solve(crossprod(z), crossprod(z, data$y[first])))
  H_inv <- solve(crossprod(z) / length(first))
  m <- regress(data$y[first], labeled[first, "x", drop = FALSE], learner)
  mt <- regress(data$y[first], labeled[first, ], learner)
  mu <- function(d) cbind(1, d$x) * (beta[1] + beta[2] * d$x - m(d))
  mu_diff <- function(d) cbind(1, d$x) * (m(d) - mt(d))

  # Second half: regress (m - mt)^2 on x. Times the squared slope row of H^{-1} z, this
  # is the signal s(x)^2 for the slope. The signal is capped at 100 for stability.
  v <- regress((m(labeled[second, ]) - mt(labeled[second, ]))^2,
               labeled[second, "x", drop = FALSE], learner)
  signal <- function(d) pmin(sqrt(pmax(v(d), 0)) * abs(H_inv[1, 2] + H_inv[2, 2] * d$x), 100)

  # Evaluate everything on the held-out fold and on the pool. To save time mu~ - mu is
  # computed for the whole pool fold here; proposed() only uses the queried units.
  list(held = split$held, pool = split$pool,
       mu_held = mu(labeled[split$held, ]), mu_pool_mean = colMeans(mu(pool)),
       mu_diff_held = mu_diff(labeled[split$held, ]), mu_diff_pool = mu_diff(pool[split$pool, ]),
       signal_held = signal(labeled[split$held, ]), signal_pool = signal(pool[split$pool, ]))
}

# The proposed estimator of the slope at budget b, with strategy "optimal" or "uniform".
# b = 0 means no pool unit is queried, and b = Inf means the whole pool is queried.
proposed <- function(data, fits, b, strategy = "optimal") {
  n <- length(data$x)
  N <- length(data$pool_x)
  query_all <- is.infinite(b)
  if (query_all) b <- N / n
  phi <- rho_psi <- matrix(0, n, 2)
  psi_queried <- NULL
  D_phi <- D_psi <- numeric(2)

  for (fit in fits) {
    held <- fit$held
    n_k <- length(held)
    N_k <- length(fit$pool)

    # Covariate part: phi = mu, contrasted between the labeled fold and the pool.
    phi[held, ] <- fit$mu_held
    D_phi <- D_phi + n_k / n * (colMeans(fit$mu_held) - fit$mu_pool_mean)
    if (b == 0) next

    # Query strategy rho on this fold, then the Bernoulli query draws.
    if (strategy == "optimal" && !query_all) {
      rho <- waterfill(fit$signal_pool, b, cap = N_k / (b * n_k))
      rho_held <- rho(fit$signal_held)
      rho_pool <- rho(fit$signal_pool)
    } else {
      rho_held <- rep(1, n_k)
      rho_pool <- rep(1, N_k)
    }
    queried <- which(data$query_draw[fit$pool] <= if (query_all) 1 else b * n_k / N_k * rho_pool)

    # Synthetic-label part: psi = (mu~ - mu) / (1 + b rho), contrasted between the
    # labeled fold (weighted by rho) and the queried pool units.
    rho_psi[held, ] <- fit$mu_diff_held * rho_held / (1 + b * rho_held)
    psi_k <- fit$mu_diff_pool[queried, , drop = FALSE] / (1 + b * rho_pool[queried])
    psi_queried <- rbind(psi_queried, psi_k)
    D_psi <- D_psi + n_k / n * (colMeans(rho_psi[held, , drop = FALSE]) - colMeans(psi_k))
  }

  # Projection step: labeled-only estimator + H^{-1} Lambda D, with Lambda = B_D Sigma_D^{-1}.
  if (b == 0) {
    d <- phi
    D <- D_phi
    Sigma_D <- cov(d)
  } else {
    d <- cbind(phi, rho_psi)
    D <- c(D_phi, D_psi)
    Sigma_D <- cov(d)
    Sigma_D[3:4, 3:4] <- Sigma_D[3:4, 3:4] + n / nrow(psi_queried) * cov(psi_queried)
  }
  # A tiny ridge in case Sigma_D is numerically singular (phi is zero with OLS nuisances).
  if (rcond(Sigma_D) < 1e-10) Sigma_D <- Sigma_D + diag(max(1, diag(Sigma_D)) * 1e-6 / n, nrow(Sigma_D))
  B_D <- cov(data$gradient, d)
  Lambda <- B_D %*% solve(Sigma_D)
  H_inv <- solve(data$hessian)
  V <- H_inv %*% (cov(data$gradient) - Lambda %*% t(B_D)) %*% H_inv
  estimate <- data$beta_labeled + drop(H_inv %*% Lambda %*% D)
  list(estimate = estimate[2], se = sqrt(V[2, 2] / n), queries = NROW(psi_queried))
}

# One Monte Carlo replication. All methods share the data, the folds, the nuisance fits
# and the query draws. Returns one row per method and budget.
one_replication <- function(seed, n, N, budgets, K = 5) {
  set.seed(seed)
  data <- generate_data(n, N)
  data$query_draw <- runif(N)  # pool unit j is queried if query_draw[j] <= its query probability

  # K folds for the labeled sample and for the pool. The labeled data outside a fold
  # is split into two halves for the nuisance fits.
  fold <- sample(rep(1:K, length.out = n))
  pool_fold <- sample(rep(1:K, length.out = N))
  splits <- lapply(1:K, function(k) {
    training <- which(fold != k)
    first <- sample(training, floor(length(training) / 2))
    list(first = first, second = setdiff(training, first),
         held = which(fold == k), pool = which(pool_fold == k))
  })

  # Labeled-only least squares, with its gradient and Hessian.
  z <- cbind(1, data$x)
  data$beta_labeled <- drop(solve(crossprod(z), crossprod(z, data$y)))
  data$gradient <- z * (drop(z %*% data$beta_labeled) - data$y)
  data$hessian <- crossprod(z) / n
  H_inv <- solve(data$hessian)
  labeled_only <- list(estimate = data$beta_labeled[2], queries = 0,
                       se = sqrt((H_inv %*% cov(data$gradient) %*% H_inv)[2, 2] / n))

  gam_fits <- lapply(splits, function(split) fit_nuisance(data, split, "GAM"))
  ols_fits <- lapply(splits, function(split) fit_nuisance(data, split, "OLS"))

  row <- function(method, b, fit) {
    data.frame(method = method, b = b, estimate = fit$estimate, se = fit$se,
               query_percent = 100 * fit$queries / N)
  }
  rows <- list(row("Labeled-only", NA, labeled_only),
               row("No query", 0, proposed(data, gam_fits, 0)),
               row("Query all", Inf, proposed(data, gam_fits, Inf)),
               row("Optimal, OLS nuisances", 1, proposed(data, ols_fits, 1, "optimal")))
  for (b in budgets) {
    rows <- c(rows, list(row("Uniform", b, proposed(data, gam_fits, b, "uniform")),
                         row("Optimal", b, proposed(data, gam_fits, b, "optimal"))))
  }
  do.call(rbind, rows)
}
