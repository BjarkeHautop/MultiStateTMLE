# The analytic derivative (control$derivative = "analytic") is the exact
# derivative in alpha of the plug-in estimate: at the initial hazards it
# must agree with a finite difference of the initial (untargeted) estimate
# with a small step.

plug.in <- function(fit, alpha, derivative = NULL) {
  .tmle_fixed(
    fit,
    "death",
    risk(death),
    if (alpha == 1 && is.null(derivative)) NULL else scale_intensity(illness = alpha),
    NULL,
    .tmle_control(list()),
    FALSE,
    derivative = derivative
  )
}

test_that("the analytic derivative matches a finite difference of the plug-in", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  h <- 1e-5
  for (alpha in c(0.25, 1, 2)) {
    an <- plug.in(fit, alpha, derivative = "illness")$derivative[["initial"]]
    fd <- (plug.in(fit, alpha + h)$initial_estimate[[1]] -
      plug.in(fit, alpha - h)$initial_estimate[[1]]) / (2 * h)
    expect_equal(an, fd, tolerance = 1e-4)
  }
  # alpha = 0: one-sided
  an0 <- plug.in(fit, 0, derivative = "illness")$derivative[["initial"]]
  fd0 <- (plug.in(fit, h)$initial_estimate[[1]] -
    plug.in(fit, 0)$initial_estimate[[1]]) / h
  expect_equal(an0, fd0, tolerance = 1e-3)
})

test_that("the analytic derivative does not depend on control$chunk_rows", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  one <- .tmle_fixed(fit, "death", risk(death), scale_intensity(illness = 0.5), NULL,
                     .tmle_control(list(chunk_rows = Inf)), FALSE, derivative = "illness")
  many <- .tmle_fixed(fit, "death", risk(death), scale_intensity(illness = 0.5), NULL,
                      .tmle_control(list(chunk_rows = 50)), FALSE, derivative = "illness")
  expect_equal(many$derivative, one$derivative, tolerance = 1e-10)
})

test_that("intervention_curve() and calibrate() report both derivatives with control$derivative = 'both'", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  curve <- intervention_curve(fit, risk(death), exposure = risk(illness),
                              alpha = c(0, 0.5, 1), control = list(derivative = "both"))
  ch <- curve$checks[alpha > 0]
  expect_true(all(c("derivative_exposure_analytic", "derivative_target_analytic") %in% names(ch)))
  # finite differences of targeted fits with a large step: close, not equal
  expect_equal(ch$derivative_exposure_analytic, ch$derivative_exposure, tolerance = 0.25)
  expect_equal(ch$derivative_target_analytic, ch$derivative_target, tolerance = 0.25)

  an <- intervention_curve(fit, risk(death), exposure = risk(illness),
                           alpha = c(0, 0.5, 1), control = list(derivative = "analytic"))
  expect_equal(an$estimate$estimate, curve$estimate$estimate, tolerance = 1e-10)
  expect_equal(an$checks[alpha > 0]$derivative_target, ch$derivative_target_analytic,
               tolerance = 1e-10)
})
