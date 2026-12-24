# solve_alpha() solves the calibration equation
# alpha^theta(P) := (Psi_z(P))^-1(theta) from Rytgaard & van der Laan's
# calibrated stochastic interventions paper (Section 3.3). Lemma 1
# guarantees alpha -> Psi_z^alpha(P) is increasing and concave, an
# assumption the code here relies on.

test_that("solve_alpha() validates its arguments", {
  fun <- function(alpha) fake.estimate(alpha, NA, alpha)

  expect_error(
    solve_alpha(theta = 1, fun = fun),
    "c_n"
  )

  expect_error(
    solve_alpha(
      theta = 1,
      fun = fun,
      c_n = 1e-4,
      alpha_min = 5,
      alpha_max = 1
    ),
    "0 < alpha_min < alpha_max"
  )

  expect_error(
    solve_alpha(theta = 1, fun = fun, c_n = 1e-4, alpha_init = Inf),
    "alpha_init"
  )
})

test_that("solve_alpha() returns immediately when alpha_init already matches theta", {
  n_calls <- 0
  fun <- function(alpha) {
    n_calls <<- n_calls + 1
    fake.estimate(alpha, 0.1, rep(alpha, 10))
  }

  res <- solve_alpha(
    theta = 1,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 1
  )

  expect_true(res$converged)
  expect_equal(res$alpha_hat, 1)
  expect_equal(n_calls, 1)
})

test_that("solve_alpha() finds alpha for a monotone increasing estimand", {
  # psi(alpha) = alpha, so the root at theta is alpha = theta
  fun <- function(alpha) {
    fake.estimate(alpha, 0.1, rep(alpha - 3, 20))
  }

  res <- solve_alpha(
    theta = 3,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 1
  )

  expect_true(res$converged)
  expect_equal(res$alpha_hat, 3)
  expect_equal(res$eic, rep(res$alpha_hat - 3, 20))
})

test_that("solve_alpha() searches downward when starting above theta", {
  fun <- function(alpha) {
    fake.estimate(alpha, 0.1, rep(0, 5))
  }

  res <- solve_alpha(
    theta = 2,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 50
  )

  expect_true(res$converged)
  expect_equal(res$alpha_hat, 2)
})

test_that("solve_alpha() caches evaluations: every fun call is recorded exactly once", {
  n_calls <- 0
  fun <- function(alpha) {
    n_calls <<- n_calls + 1
    fake.estimate(alpha, 0.1, rep(0, 5))
  }

  res <- solve_alpha(
    theta = 2.5,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 1
  )

  expect_equal(n_calls, nrow(res$grid))
  expect_equal(n_calls, length(unique(res$grid$alpha)))
})

test_that("solve_alpha() solves the calibration equation for a Psi_z-shaped curve", {
  # Psi_z^alpha(P) = L * (1 - exp(-alpha))
  # has analytic inverse
  # alpha = -log(1 - theta / L).
  L <- 0.6
  fun <- function(alpha) {
    psi <- L * (1 - exp(-alpha))
    fake.estimate(psi, 0.05, rep(psi, 10))
  }

  theta <- 0.3
  res <- solve_alpha(
    theta = theta,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 1
  )

  expected_alpha <- -log(1 - theta / L)

  expect_true(res$converged)
  expect_equal(res$alpha_hat, expected_alpha, tolerance = 1e-3)
})

test_that("solve_alpha() reports no bracket found when the estimand is out of range", {
  # psi is constant, so it can never bracket a theta above it
  fun <- function(alpha) {
    fake.estimate(1, 0.1, rep(0, 5))
  }

  res <- solve_alpha(
    theta = 100,
    fun = fun,
    c_n = 1e-4,
    alpha_init = 1,
    alpha_max = 10
  )

  expect_false(res$converged)
  expect_equal(
    res$alpha_hat,
    res$grid$alpha[which.min(abs(res$grid$psi - 100))]
  )
})

test_that("solve_alpha(final_step = TRUE) interpolates at theta and keeps the closer point", {
  # A concave, increasing exposure; a wide tolerance, so the search stops
  # early, at a miss of one sign.
  psi <- function(alpha) 1 - exp(-alpha)
  fun <- function(alpha) fake.estimate(psi(alpha), 0.1, rep(psi(alpha), 10))
  theta <- psi(2.25)

  plain <- solve_alpha(fun = fun, theta = theta, c_n = 0.02)
  final <- solve_alpha(fun = fun, theta = theta, c_n = 0.02, final_step = TRUE)
  expect_null(plain$alpha_before_final_step)
  expect_equal(final$alpha_before_final_step, plain$alpha_hat)
  expect_true(final$converged)
  # One more evaluation, and at least as close to theta
  expect_equal(nrow(final$grid), nrow(plain$grid) + 1L)
  expect_lte(final$dist, plain$dist)
  expect_lte(abs(final$alpha_hat - 2.25), abs(plain$alpha_hat - 2.25))
})

test_that("solve_alpha(final_step = TRUE) with a single evaluation changes nothing", {
  fun <- function(alpha) fake.estimate(alpha, 0.1, rep(alpha, 10))
  res <- solve_alpha(fun = fun, theta = 1, c_n = 0.01, final_step = TRUE)
  expect_equal(res$alpha_hat, 1)
  expect_equal(nrow(res$grid), 1L)
})
