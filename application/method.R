# The method for the application (least squares of y on several covariates).
# It follows Algorithm 1 of the paper and has three pieces:
#   waterfill()     the water-filling query strategy
#   fit_nuisance()  the nuisance estimates for one fold, by XGBoost
#   proposed()      the augmented estimator at a given budget

library(xgboost)

# Water-filling rule: rho = min{cap, max(s / tau - 1, 0) / b}, where the level tau is
# chosen so that rho averages to one over the pool signals s. Returns rho as a function.
waterfill <- function(s, b, cap) {
  rho <- function(s, tau) pmin(cap, pmax(s / tau - 1, 0) / b)
  tau <- uniroot(function(tau) mean(rho(s, tau)) - 1, max(s) * c(1e-12, 1),
                 tol = 1e-11 * max(s))$root
  function(s) rho(s, tau)
}

# XGBoost regression of a response on a data frame of predictors. The number of rounds
# (at most 500) is chosen by three-fold cross-validation. Returns the fitted function.
regress <- function(response, predictors, seed) {
  set.seed(seed)
  cv_folds <- split(seq_along(response), sample(rep(1:3, length.out = length(response))))
  settings <- list(objective = "reg:squarederror", max_depth = 3, eta = 0.03, subsample = 0.8,
                   min_child_weight = 15, nthread = 1, seed = seed)
  training <- xgb.DMatrix(as.matrix(predictors), label = response, nthread = 1)
  cv <- xgb.cv(params = settings, data = training, nrounds = 500, folds = cv_folds,
               early_stopping_rounds = 30, verbose = FALSE)
  set.seed(seed)
  fit <- xgb.train(params = settings, data = training, verbose = FALSE,
                   nrounds = which.min(cv$evaluation_log$test_rmse_mean))
  function(newdata) predict(fit, xgb.DMatrix(as.matrix(newdata), nthread = 1))
}

# Nuisance estimates for one fold, fitted on the labeled data outside the fold.
# The gradient of the loss is z (z'beta - y) with z = (1, x), so its conditional means
# come from two outcome regressions, m(x) = E(Y | x) and mt(x, map) = E(Y | x, map):
#   mu = z (z'beta - m)   and   mu~ - mu = z (m - mt).
fit_nuisance <- function(data, split, seed) {
  first <- split$first
  second <- split$second
  held <- split$held
  X_map <- cbind(data$X, map = data$map)

  # First half: preliminary least squares and the two outcome regressions.
  Z <- data$Z[first, ]
  beta <- solve(crossprod(Z), crossprod(Z, data$y[first]))
  H_inv <- solve(crossprod(Z) / length(first))
  m <- regress(data$y[first], data$X[first, ], seed)
  mt <- regress(data$y[first], X_map[first, ], seed + 10)

  # Second half: regress (m - mt)^2 on x. Times z' H^{-1} M H^{-1} z, this is the
  # signal s(x)^2.
  v <- regress((m(data$X[second, ]) - mt(X_map[second, ]))^2, data$X[second, ], seed + 20)
  W <- H_inv %*% data$M %*% H_inv
  signal <- function(X, Z) sqrt(pmax(v(X), 0) * rowSums((Z %*% W) * Z))

  # Evaluate on the held-out fold and on the pool. Nothing here uses the map values of
  # the pool; mt is kept so that proposed() can apply it to the queried pixels.
  m_held <- m(data$X[held, ])
  m_pool <- m(data$pool_X)
  list(held = held, pool = split$pool, mt = mt, m_pool = m_pool,
       mu_held = data$Z[held, ] * (drop(data$Z[held, ] %*% beta) - m_held),
       mu_pool_mean = colMeans(data$pool_Z * (drop(data$pool_Z %*% beta) - m_pool)),
       mu_diff_held = data$Z[held, ] * (m_held - mt(X_map[held, ])),
       signal_held = signal(data$X[held, ], data$Z[held, ]),
       signal_pool = signal(data$pool_X[split$pool, ], data$pool_Z[split$pool, ]))
}

# The proposed estimator at budget b under the estimated optimal strategy.
# b = Inf means every pool pixel is queried.
proposed <- function(data, fits, b) {
  n <- length(data$y)
  N <- length(data$pool_map)
  p <- ncol(data$Z)
  query_all <- is.infinite(b)
  if (query_all) b <- N / n
  phi <- rho_psi <- matrix(0, n, p)
  psi_queried <- NULL
  D_phi <- D_psi <- numeric(p)
  rho <- numeric(N)
  queried <- logical(N)

  for (fit in fits) {
    held <- fit$held
    pool <- fit$pool
    n_k <- length(held)
    N_k <- length(pool)

    # Covariate part: phi = mu, contrasted between the labeled fold and the pool.
    phi[held, ] <- fit$mu_held
    D_phi <- D_phi + n_k / n * (colMeans(fit$mu_held) - fit$mu_pool_mean)

    # Optimal strategy rho on this fold, then the Bernoulli query draws.
    if (query_all) {
      rho_held <- rep(1, n_k)
      rho[pool] <- 1
    } else {
      rule <- waterfill(fit$signal_pool, b, cap = N_k / (b * n_k))
      rho_held <- rule(fit$signal_held)
      rho[pool] <- rule(fit$signal_pool)
    }
    j <- pool[data$query_draw[pool] <= if (query_all) 1 else b * n_k / N_k * rho[pool]]
    queried[j] <- TRUE

    # Synthetic-label part: psi = (mu~ - mu) / (1 + b rho), contrasted between the
    # labeled fold (weighted by rho) and the queried pixels. This is the only place
    # where the map values of pool pixels are used, and only for the queried ones.
    rho_psi[held, ] <- fit$mu_diff_held * rho_held / (1 + b * rho_held)
    mt_queried <- fit$mt(cbind(data$pool_X[j, ], map = data$pool_map[j]))
    psi_k <- data$pool_Z[j, ] * (fit$m_pool[j] - mt_queried) / (1 + b * rho[j])
    psi_queried <- rbind(psi_queried, psi_k)
    D_psi <- D_psi + n_k / n * (colMeans(rho_psi[held, ]) - colMeans(psi_k))
  }

  # Projection step: labeled-only estimator + H^{-1} Lambda D, with Lambda = B_D Sigma_D^{-1}.
  d <- cbind(phi, rho_psi)
  Sigma_D <- cov(d)
  Sigma_D[p + 1:p, p + 1:p] <- Sigma_D[p + 1:p, p + 1:p] + n / nrow(psi_queried) * cov(psi_queried)
  B_D <- cov(data$gradient, d)
  Lambda <- B_D %*% solve(Sigma_D)
  H_inv <- solve(data$hessian)
  V <- H_inv %*% (cov(data$gradient) - Lambda %*% t(B_D)) %*% H_inv
  list(estimate = data$beta_labeled + drop(H_inv %*% Lambda %*% c(D_phi, D_psi)),
       covariance = V / n, rho = rho, queried = queried)
}
