# Data generation for the simulation.
#   X ~ N(0,1), U = -1 or 1, Y = 1 + X + X^2 + X^2 U + noise,
#   synthetic label = 1 + 2X + X^2 U (from a misspecified model).
# We regress Y on (1, X) by least squares and care about the slope, which is 1.

true_slope <- 1

# One data set: n labeled units and a pool of N units.
# Synthetic labels are generated for the whole pool, but the estimators only look at
# the ones that get queried.
generate_data <- function(n, N) {
  x <- rnorm(n)
  u <- 2 * rbinom(n, 1, 0.5) - 1
  y <- 1 + x + x^2 + x^2 * u + rnorm(n)
  pool_x <- rnorm(N)
  pool_u <- 2 * rbinom(N, 1, 0.5) - 1
  list(x = x, y = y, synthetic = 1 + 2 * x + x^2 * u,
       pool_x = pool_x, pool_synthetic = 1 + 2 * pool_x + pool_x^2 * pool_u)
}

# Population optimal strategy rho*(x) at budget b, drawn in panel (c) of the figure.
# Here the signal is s(x) = |x|^3, and tau solves E[max{s(X)/tau - 1, 0}] = b.
population_rho <- function(x, b) {
  grid <- seq(-9, 9, length.out = 1200001)
  weight <- dnorm(grid) / sum(dnorm(grid))
  s <- abs(grid)^3
  tau <- uniroot(function(tau) sum(weight * pmax(s / tau - 1, 0)) - b,
                 c(1e-10, max(s)), tol = 1e-13)$root
  pmax(abs(x)^3 / tau - 1, 0) / b
}
