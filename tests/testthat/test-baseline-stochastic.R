# Stochastic interventions on the baseline treatment: shift_treatment() and
# tilt_treatment(), with density_model() for a continuous treatment.

# A gamma distributed given L, exponential cause-specific hazards, so that
# the true risks are known; monthly times.
stochastic.rate <- function(d) exp(0.1 + 0.25 * d$L1 + 0.5 * d$L2)
stochastic.h1 <- function(a, d) 0.05 * exp(-0.7 * log1p(a / 0.5) + 0.4 * d$L1 + 0.7 * d$L2)
stochastic.h2 <- function(a, d) 0.02 * exp(-0.1 * a + 0.5 * d$L1)
stochastic.risk <- function(a, d) {
  h1 <- stochastic.h1(a, d)
  h <- h1 + stochastic.h2(a, d)
  h1 / h * (1 - exp(-8 * h))
}
stochastic.data <- function(n, seed = 1, zeros = 0) {
  withr::local_seed(seed)
  d <- data.table::data.table(id = seq_len(n), L1 = stats::runif(n, -1.5, 1.5), L2 = stats::rbinom(n, 1, 0.4))
  d[, A := stats::rgamma(n, 2, rate = stochastic.rate(d)) * (stats::runif(n) >= zeros)]
  h1 <- stochastic.h1(d$A, d)
  h2 <- stochastic.h2(d$A, d)
  t.event <- stats::rexp(n, h1 + h2)
  t.cens <- pmin(stats::rexp(n, 0.04 * exp(0.3 * d$L2)), 9)
  d[, time := ceiling(12 * pmin(t.event, t.cens)) / 12]
  d[, event := ifelse(t.cens < t.event, "censoring", ifelse(stats::runif(n) < h1 / (h1 + h2), "outcome", "death"))]
  d[, c("id", "time", "event", "A", "L1", "L2")]
}
stochastic.fit <- function(d, density = density_model(A ~ L1 + L2, fit = "glm"), outcome = outcome ~ log1p(A / 0.5) + L1 + L2, ...) {
  fit_initial(d, models = list(outcome, death ~ A + L1, censoring ~ L2), tau = 8, treatment_model = density, ...)
}

baseline.stochastic.binary <- function() {
  d <- data.table::as.data.table(illness_death)
  d <- d[order(id, time)][, .SD[1], by = "id"]
  fit_initial(d, models = list(illness ~ biomarker + treatment, death ~ biomarker + treatment, censoring ~ biomarker),
              tau = 1, treatment_model = treatment ~ biomarker)
}

test_that("the interventions and the density model check their input", {
  expect_equal(format(shift_treatment(0.5, cap = 6)), "shift(0.5, cap = 6)")
  expect_equal(format(tilt_treatment(0)), "natural course")
  expect_error(shift_treatment(-1))
  expect_error(tilt_treatment("a"))
  expect_error(shift_treatment(y ~ x), "one-sided")
  expect_error(density_model(~ L1), "two-sided")
  d <- stochastic.data(100)
  expect_error(stochastic.fit(d, density_model(A ~ L3)), "no column L3")
  expect_error(stochastic.fit(d, density_model(L2 ~ L1)), "fewer than 10")
  expect_error(stochastic.fit(d, arms = 1), "binary")
  expect_error(
    fit_initial(illness_death, models = list(hazard_model(illness ~ biomarker, limit = 1), death ~ illness, censoring ~ 1),
                tau = 1, treatment_model = density_model(biomarker ~ treatment)),
    "baseline setting"
  )
})

test_that("calls outside its scope are refused", {
  d <- stochastic.data(150)
  fit <- stochastic.fit(d)
  expect_error(tmle_estimate(fit, risk(outcome), a = tilt_treatment(0.1), times = c(4, 8)), "risk at tau")
  expect_error(tmle_estimate(fit, years_lost(outcome), a = tilt_treatment(0.1)), "must be risk")
  plain <- fit_initial(d, models = list(outcome ~ A, death ~ A, censoring ~ 1), tau = 8)
  expect_error(tmle_estimate(plain, risk(outcome), a = tilt_treatment(0.1)), "density_model")
  binary <- baseline.stochastic.binary()
  expect_error(tmle_estimate(binary, risk(death), a = shift_treatment(1)), "continuous treatment")
})

test_that("for a binary treatment the tilt has the static interventions as limits", {
  fit <- baseline.stochastic.binary()
  e <- tmle_estimate(fit, risk(death), a = list(treated = tilt_treatment(30), untreated = tilt_treatment(-30)))
  strict <- list(conv_const = 0.01)
  one <- tmle_estimate(fit, risk(death), a = 1, control = strict)$estimate
  zero <- tmle_estimate(fit, risk(death), a = 0, control = strict)$estimate
  none <- tmle_estimate(fit, risk(death), control = strict)$estimate
  expect_equal(e$estimate$estimate, c(one$estimate, zero$estimate, none$estimate), tolerance = 2e-3)
  expect_equal(e$estimate$se, c(one$se, zero$se, none$se), tolerance = 0.02)
  expect_equal(e$checks$treatment$mean_treatment[1:2], c(1, 0), tolerance = 1e-8)
})

test_that("the fitted density is a density close to the true one", {
  d <- stochastic.data(2000)
  x <- stochastic.fit(d)$treatment_density
  expect_equal(rowSums(x$p), rep(1, 2000), tolerance = 1e-10)
  kl <- mean(stats::dgamma(d$A, 2, stochastic.rate(d), log = TRUE)) - x$log_density
  expect_lt(abs(kl), 0.03)
  # the cell probabilities are the integral of the density
  lower <- rep(x$edges[3], 2000)
  width <- x$edges[4] - x$edges[3]
  mids <- vapply((seq_len(200) - 0.5) / 200, function(u) .density_at(x, lower + u * width), numeric(2000))
  expect_equal(rowMeans(mids) * width, x$p[, 3], tolerance = 1e-4)
})

test_that("hazards at the observed treatment are those of the fit", {
  d <- stochastic.data(150)
  fit <- stochastic.fit(d)
  tl <- fit$tmp_long
  K <- nrow(tl) / fit$n
  times <- tl$time[seq_len(K)]
  base <- tl[seq(1, by = K, length.out = fit$n)]
  x <- list(causes = c("outcome", "death"), K = K, base = base, binary = FALSE, tstart = c(0, times[-K]), A.name = "A",
            fits = fit$cox_fits, dhazard = list(outcome = tl$dhazard.outcome[seq_len(K)], death = tl$dhazard.death[seq_len(K)]))
  P <- .hazards_at(x, cbind(base$A), seq_len(fit$n))
  for (k in x$causes) {
    expect_equal(as.numeric(t(P[[k]])), as.numeric(as.matrix(fit$hazards$observed[[k]])[, 1]), tolerance = 1e-12)
  }
})

test_that("shift and tilt solve the EIC equation and cover the truth", {
  d <- stochastic.data(2000)
  fit <- stochastic.fit(d)
  e <- tmle_estimate(fit, risk(outcome, death), a = list(shift_treatment(0.5, cap = 6), tilt_treatment(0.25)),
                     control = list(conv_const = 1e-3))
  expect_s3_class(e, "tmle_stochastic")
  expect_equal(nrow(e$estimate), 6)
  expect_true(all(e$estimate$converged))
  expect_lt(max(abs(colMeans(e$eic))), 1e-5)
  x <- withr::with_seed(2, data.table::data.table(L1 = stats::runif(2e5, -1.5, 1.5), L2 = stats::rbinom(2e5, 1, 0.4), u = stats::runif(2e5)))
  b <- stochastic.rate(x)
  a <- stats::qgamma(x$u, 2, b)
  truth <- c(mean(stochastic.risk(ifelse(a + 0.5 <= 6, a + 0.5, a), x)),
             mean(stochastic.risk(stats::qgamma(x$u, 2, b - 0.25), x)), mean(stochastic.risk(a, x)))
  est <- e$estimate[target == "outcome"]
  expect_true(all(abs(est$estimate - truth) < 3 * est$se))
  # the contrasts are the differences and ratios of the estimates
  con <- e$contrasts[target == "outcome" & contrast == "difference"]
  expect_equal(con$estimate, est$estimate[1:2] - est$estimate[3])
  expect_true(all(con$se < est$se[1:2]))
  expect_equal(e$checks$treatment$mean_ratio, c(1, 1, 1), tolerance = 0.05)
  expect_output(print(e), "natural course")
})

test_that("the update of the density matters: a wrong density and right hazards", {
  d <- stochastic.data(4000, seed = 3)
  right <- stochastic.fit(d)
  wrong <- stochastic.fit(d, density_model(A ~ 1, fit = "glm"))
  a <- shift_treatment(0.5, cap = 6)
  tight <- list(conv_const = 1e-3)
  r <- tmle_estimate(right, risk(outcome), a = a, control = tight)$estimate
  w <- tmle_estimate(wrong, risk(outcome), a = a, control = tight)$estimate
  expect_gt(abs(w$initial[1] - r$initial[1]), 3 * abs(w$estimate[1] - r$estimate[1]))
})

test_that("blocks of individuals give the same estimates", {
  fit <- stochastic.fit(stochastic.data(200))
  a <- list(shift_treatment(0.5), tilt_treatment(0.2))
  expect_equal(
    tmle_estimate(fit, risk(outcome), a = a, control = list(chunk_gb = 1e-3))$estimate,
    tmle_estimate(fit, risk(outcome), a = a)$estimate
  )
})

test_that("with a point mass at 0 the shift moves the others only", {
  d <- stochastic.data(1000, zeros = 0.2)
  fit <- stochastic.fit(d)
  x <- fit$treatment_density
  expect_true(x$atom)
  expect_equal(mean(x$p[, 1]), mean(d$A == 0), tolerance = 1e-6)
  e <- tmle_estimate(fit, risk(outcome), a = list(shift = shift_treatment(0.5), tilt = tilt_treatment(0.25)))
  expect_true(all(e$estimate$converged))
  m <- e$checks$treatment$mean_treatment
  expect_equal(m[1] - m[3], 0.5 * mean(d$A > 0), tolerance = 0.02)
  expect_gt(m[2], m[3])
})

test_that("delta and cap can depend on covariates, and the order of the data does not matter", {
  d <- stochastic.data(300)
  a <- shift_treatment(~ 0.3 + 0.2 * L2, cap = ~ 5 + L2)
  e <- tmle_estimate(stochastic.fit(d), risk(outcome), a = a)$estimate
  shuffled <- withr::with_seed(1, d[sample(.N)])
  s <- tmle_estimate(stochastic.fit(shuffled), risk(outcome), a = a)$estimate
  expect_equal(s$estimate, e$estimate, tolerance = 1e-6)
})

test_that("HAL for the density and the hazards, with a note on products", {
  skip_if_not_installed("glmnet")
  d <- stochastic.data(400)
  hal <- hazard_model(outcome ~ A + L1 + L2, fit = "hal")
  expect_message(
    fit <- stochastic.fit(d, density_model(A ~ L1 + L2, v_folds = 3), hal, hal_control = list(seed = 1, v_folds = 3)),
    "no products of A"
  )
  expect_true(fit$treatment_density$fit$variant %in% c("glm", "hal"))
  expect_no_message(
    fit2 <- stochastic.fit(d, density_model(A ~ L1 + L2, fit = "hal", v_folds = 3), hal,
                           hal_control = list(seed = 1, v_folds = 3, two_way = "all", first_order = character(0)))
  )
  e <- tmle_estimate(fit2, risk(outcome), a = shift_treatment(0.5, cap = 6))
  expect_true(all(e$estimate$converged))
  expect_true(all(e$estimate$estimate > 0 & e$estimate$estimate < 1))
})

test_that("calibrate_treatment() checks its input", {
  expect_error(calibrate_treatment(), "Give either")
  expect_error(calibrate_treatment(mean = 2, share = 0.5), "Give either")
  expect_error(calibrate_treatment(share = 0.5), "Give either")
  expect_error(calibrate_treatment(mean = "a"), "must be a number")
  expect_equal(format(calibrate_treatment(mean = relative_change(1.2))), "calibrated(mean: relative_change(1.2))")
})

test_that("calibrated tilts attain their value and equal the tilt with that delta", {
  fit <- stochastic.fit(stochastic.data(1000))
  a <- list(
    relative = calibrate_treatment(mean = relative_change(1.2)),
    absolute = calibrate_treatment(mean = absolute_change(0.3)),
    share = calibrate_treatment(at_least = 1.5, share = 0.55)
  )
  e <- tmle_estimate(fit, risk(outcome), a = a, control = list(conv_const = 1e-3))
  expect_true(all(e$estimate$converged))
  expect_lt(max(abs(colMeans(e$eic))), 1e-5)
  cal <- e$calibration
  expect_equal(cal$attained, c(1.2 * cal$natural[1], cal$natural[2] + 0.3, 0.55), tolerance = 1e-7)
  expect_true(all(cal$delta > 0 & cal$se > 0))
  tilt <- tmle_estimate(fit, risk(outcome), a = lapply(cal$delta, tilt_treatment), control = list(conv_const = 1e-3))
  expect_true(all(abs(tilt$estimate$estimate - e$estimate$estimate) < e$estimate$se / 10))
  # no change: the natural course, with delta = 0
  none <- tmle_estimate(fit, risk(outcome), a = calibrate_treatment(mean = relative_change(1)), control = list(conv_const = 1e-3))
  expect_equal(none$calibration$delta, 0, tolerance = 1e-6)
  expect_equal(none$estimate$estimate[1], none$estimate$estimate[2], tolerance = 1e-4)
  expect_error(tmle_estimate(fit, risk(outcome), a = calibrate_treatment(mean = 1000)), "cannot be attained")
})

test_that("a binary treatment can be calibrated to a proportion treated", {
  fit <- baseline.stochastic.binary()
  e <- tmle_estimate(fit, risk(death), a = calibrate_treatment(mean = 0.6))
  expect_true(all(e$estimate$converged))
  expect_equal(e$checks$treatment$mean_treatment[1], 0.6, tolerance = 1e-7)
})

test_that("calibration works with a point mass at 0", {
  d <- stochastic.data(800, zeros = 0.2)
  e <- tmle_estimate(stochastic.fit(d), risk(outcome), a = calibrate_treatment(at_least = 1.5, share = relative_change(1.3)))
  expect_true(all(e$estimate$converged))
  expect_equal(e$calibration$natural, mean(d$A >= 1.5), tolerance = 0.05)
})
