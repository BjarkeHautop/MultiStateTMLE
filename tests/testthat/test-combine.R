test_that("combine(), baseline_mean() and rate() validate their arguments", {
  expect_error(combine(fun = function() 1), "at least one part")
  expect_error(combine(risk(death), fun = function(x) x), "distinct names")
  expect_error(
    combine(a = risk(death), a = risk(illness), fun = function(a) a),
    "distinct names"
  )
  expect_error(
    combine(a = risk(death, illness), fun = function(a) a),
    "several processes"
  )
  expect_error(combine(a = "death", fun = function(a) a), "risk\\(\\)")
  expect_error(
    combine(a = risk(death), b = risk(illness), fun = function(a) a),
    "lacks: b"
  )
  expect_error(baseline_mean(y ~ x), "one-sided")
  expect_error(rate(), "at least one process")
  expect_s3_class(rate(illness), "tmle_rate")
  expect_equal(format(rate("illness")), "rate(illness)")
  expect_error(
    calibrate(combine(a = risk(death), fun = function(a) a), relative_change(0.8)),
    "Give `process`"
  )
})

test_that("rate() is the risk over the time at risk, as written out by hand", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  n <- length(unique(illness_death$id))
  iv <- scale_intensity(illness = 0.7)

  r <- tmle_estimate(fit, rate(illness), iv)
  expect_s3_class(r, "tmle_estimate")
  expect_equal(r$estimate$target, "rate.illness")
  expect_length(r$eic$rate.illness, n)

  # Everyone starts at risk of illness (one jump), so the time at risk is
  # tau - years lost to illness - years lost to death before illness.
  mu <- tmle_estimate(fit, risk(illness), iv)
  yl.z <- tmle_estimate(fit, years_lost(illness), iv)
  yl.d <- tmle_estimate(fit, years_lost(death, when = ~ illness == 0), iv)
  R <- 1 - yl.d$estimate$estimate - yl.z$estimate$estimate
  rho <- mu$estimate$estimate / R
  expect_equal(r$estimate$estimate, rho, tolerance = 1e-10)

  eic <- (mu$eic$illness + rho * (yl.z$eic$illness + yl.d$eic$death)) / R
  expect_equal(r$eic$rate.illness, eic, tolerance = 1e-8)
  expect_equal(r$estimate$se, sqrt(mean(eic^2) / n), tolerance = 1e-8)

  parts <- r$checks$parts
  expect_setequal(parts$part, c("events", "at.risk.0", "lost.illness", "lost.death"))
  expect_equal(parts[part == "at.risk.0", estimate], 1)
  expect_true(r$checks$converged[["rate.illness"]])
  expect_output(print(r), "rate")
})

test_that("baseline_mean() is the sample mean with influence curve x - mean", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  b <- tmle_estimate(fit, baseline_mean(~ biomarker > 0))
  x <- unique(as.data.table(illness_death)[, list(id, biomarker)], by = "id")
  setorder(x, id)
  expect_equal(b$estimate$estimate, mean(x$biomarker > 0))
  expect_equal(b$eic[[1]], (x$biomarker > 0) - mean(x$biomarker > 0))
})

test_that("combine() takes the delta method, with or without a gradient", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  iv <- scale_intensity(illness = 1.5)
  fun <- function(d, z) d / z
  numeric <- tmle_estimate(
    fit,
    combine(d = risk(death), z = risk(illness), fun = fun, name = "ratio"),
    iv
  )
  analytic <- tmle_estimate(
    fit,
    combine(
      d = risk(death), z = risk(illness), fun = fun, name = "ratio",
      gradient = function(d, z) c(1 / z, -d / z^2)
    ),
    iv
  )
  expect_equal(numeric$estimate$estimate, analytic$estimate$estimate)
  expect_equal(numeric$eic$ratio, analytic$eic$ratio, tolerance = 1e-6)

  d <- tmle_estimate(fit, risk(death), iv)
  z <- tmle_estimate(fit, risk(illness), iv)
  expect_equal(
    numeric$estimate$estimate,
    d$estimate$estimate / z$estimate$estimate
  )
})

test_that("calibrate() hits a relative change of rate()", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  n <- length(unique(illness_death$id))

  cal <- tmle_estimate(
    fit,
    risk(death),
    calibrate(rate(illness), relative_change(0.8))
  )
  expect_s3_class(cal, "tmle_estimate")
  expect_true(cal$checks$calibration$converged)
  alpha_hat <- cal$calibration[quantity == "alpha", estimate]
  theta <- cal$calibration[quantity == "theta", estimate]
  expect_lt(alpha_hat, 1)

  at.1 <- tmle_estimate(fit, rate(illness), scale_intensity(illness = 1))
  expect_equal(theta, 0.8 * at.1$estimate$estimate)
  at.hat <- tmle_estimate(fit, rate(illness), scale_intensity(illness = alpha_hat))
  expect_lt(abs(at.hat$estimate$estimate - theta), n^(-1 / 2) / log(n))
  expect_length(cal$alpha_eic, n)
  expect_match(format(cal$intervention), "rate\\(illness\\)")
})

test_that("calibrate() handles a combined exposure that decreases in alpha", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  n <- length(unique(illness_death$id))
  # The expected time before illness (or tau): decreases in the factor of illness.
  free <- combine(
    lost = years_lost(illness),
    fun = function(lost) 1 - lost,
    name = "time.free",
    process = "illness"
  )
  cal <- tmle_estimate(fit, risk(death), calibrate(free, relative_change(1.05)))
  alpha_hat <- cal$calibration[quantity == "alpha", estimate]
  theta <- cal$calibration[quantity == "theta", estimate]
  expect_lt(alpha_hat, 1)
  at.hat <- tmle_estimate(fit, free, scale_intensity(illness = alpha_hat))
  expect_lt(abs(at.hat$estimate$estimate - theta), n^(-1 / 2) / log(n))
})

test_that("intervention_curve() takes rate() as the exposure", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  cv <- intervention_curve(fit, risk(death), rate(illness), alpha = c(0, 1))
  expect_s3_class(cv, "intervention_curve")
  at.1 <- tmle_estimate(fit, rate(illness), scale_intensity(illness = 1))
  expect_equal(
    cv$estimate[alpha == 1, exposure_estimate],
    at.1$estimate$estimate
  )
  expect_equal(cv$estimate[alpha == 0, exposure_estimate], 0)
  expect_equal(cv$process, "illness")
  expect_output(print(cv), "intensity of illness")
})

test_that("control$calibration_tolerance: default unchanged, scaled tolerance, signed miss", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  n <- length(unique(illness_death$id))
  intervention <- calibrate(rate(illness), relative_change(0.8))

  default <- tmle_estimate(fit, risk(death), intervention)
  expect_equal(default$checks$calibration$c_n, n^(-1 / 2) / log(n))
  expect_lte(abs(default$checks$calibration$difference), default$checks$calibration$c_n)
  expect_equal(abs(default$checks$calibration$difference), default$checks$calibration$dist)

  at.1 <- tmle_estimate(fit, rate(illness), scale_intensity(illness = 1))
  tight <- tmle_estimate(fit, risk(death), intervention,
                         control = list(calibration_tolerance = 0.01))
  expect_equal(tight$checks$calibration$c_n, 0.01 * at.1$estimate$se / log(n), tolerance = 1e-6)
  expect_true(tight$checks$calibration$converged)
  expect_lte(abs(tight$checks$calibration$difference), tight$checks$calibration$c_n)

  expect_error(tmle_estimate(fit, risk(death), intervention,
                             control = list(calibration_tolerance = -1)),
               "calibration_tolerance")
})

test_that("control$calibration_final_step: one more fit, a smaller miss, default unchanged", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  intervention <- calibrate(rate(illness), relative_change(0.8))
  default <- tmle_estimate(fit, risk(death), intervention)
  final <- tmle_estimate(fit, risk(death), intervention,
                         control = list(calibration_final_step = TRUE))
  expect_null(default$checks$calibration$alpha_before_final_step)
  expect_equal(final$checks$calibration$alpha_before_final_step,
               default$calibration[quantity == "alpha", estimate])
  expect_lte(abs(final$checks$calibration$difference),
             abs(default$checks$calibration$difference))
  expect_true(final$checks$calibration$converged)
})
