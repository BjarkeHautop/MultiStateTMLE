test_that("calibrate() with fixed = scale_intensity() of factor 1 changes nothing", {
  fit <- fixture.fit(100)

  plain <- tmle_estimate(fit, risk(death), calibrate(risk(illness), relative_change(0.8)))
  with1 <- tmle_estimate(
    fit,
    risk(death),
    calibrate(risk(illness), relative_change(0.8), fixed = scale_intensity(death = 1))
  )

  expect_equal(with1$estimate, plain$estimate)
  expect_equal(with1$calibration, plain$calibration)
  expect_equal(with1$eic, plain$eic)
})

test_that("calibrate() with fixed calibrates and estimates under the joint scaling", {
  fit <- fixture.fit(100)
  n <- length(unique(fixture.data(100)$id))
  fixed <- scale_intensity(death = 0.5)

  cal <- tmle_estimate(
    fit,
    risk(death),
    calibrate(risk(illness), level(0.2), fixed = fixed)
  )
  alpha_hat <- cal$calibration$estimate[1]
  expect_true(cal$checks$calibration$converged)

  # The exposure under the joint scaling is within the stopping tolerance
  # of the level...
  z_risk <- tmle_estimate(
    fit,
    risk(illness),
    scale_intensity(illness = alpha_hat, death = 0.5)
  )
  expect_lt(abs(z_risk$estimate$estimate - 0.2), n^(-1 / 2) / log(n))
  # ...and the target is the fit under the joint scaling at alpha-hat.
  expect_equal(
    cal$estimate$estimate,
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = alpha_hat, death = 0.5)
    )$estimate$estimate
  )
  # Not the same as without fixed.
  plain <- tmle_estimate(fit, risk(death), calibrate(risk(illness), level(0.2)))
  expect_false(isTRUE(all.equal(cal$estimate$estimate, plain$estimate$estimate)))
})

test_that("calibrate() with fixed estimates the reference under fixed", {
  fit <- fixture.fit(100)

  cal <- tmle_estimate(
    fit,
    risk(death),
    calibrate(risk(illness), relative_change(0.8), fixed = scale_intensity(death = 0.5))
  )

  expect_equal(
    cal$calibration$estimate[2],
    0.8 * tmle_estimate(fit, risk(illness), scale_intensity(death = 0.5))$estimate$estimate
  )
})

test_that("calibrate() with fixed works across arms and with the analytic derivative", {
  fit <- fit_initial(
    fixture.data(100),
    models = illness.death.models,
    tau = 1,
    treatment_model = treatment ~ biomarker,
    arms = 0:1
  )
  rule <- calibrate(risk(illness), relative_change(1), reference_a = 0,
                    fixed = scale_intensity(death = 0.5))

  cal <- tmle_estimate(fit, risk(death), rule, a = 1)
  expect_equal(
    cal$calibration$estimate[2],
    tmle_estimate(fit, risk(illness), scale_intensity(death = 0.5), a = 0)$estimate$estimate
  )

  both <- tmle_estimate(fit, risk(death), rule, a = 1, control = list(derivative = "both"))
  expect_equal(both$estimate$estimate, cal$estimate$estimate)
  expect_true(is.finite(both$checks$calibration$derivative_target_analytic[[1]]))
})

test_that("calibrate() validates fixed", {
  fit <- fixture.fit(30)

  expect_error(
    calibrate(risk(illness), level(0.2), fixed = list(death = 0.5)),
    "scale_intensity"
  )
  expect_error(
    calibrate(risk(illness), level(0.2), fixed = calibrate(risk(death), level(0.1))),
    "scale_intensity"
  )
  expect_error(
    calibrate(risk(illness), level(0.2), fixed = scale_intensity(illness = 0.5)),
    "must not scale the exposure process illness"
  )
  expect_error(
    tmle_estimate(
      fit,
      risk(death),
      calibrate(risk(illness), level(0.2), fixed = scale_intensity(w = 0.5))
    ),
    "intervention is on w"
  )
  expect_output(
    print(calibrate(risk(illness), relative_change(0.8), fixed = scale_intensity(death = 0.5))),
    "calibrate\\(risk\\(illness\\), relative_change\\(0.8\\), fixed = scale_intensity\\(death = 0.5\\)\\)"
  )
})

test_that("intervention_curve() with fixed scales the other processes at every alpha", {
  fit <- fixture.fit(100)
  fixed <- scale_intensity(death = 0.5)

  curve <- intervention_curve(fit, risk(death), risk(illness), alpha = c(0, 0.5), fixed = fixed)

  for (al in c(0, 0.5)) {
    expect_equal(
      curve$estimate[alpha == al, estimate],
      tmle_estimate(
        fit,
        risk(death),
        scale_intensity(illness = al, death = 0.5)
      )$estimate$estimate
    )
  }
  expect_error(
    intervention_curve(fit, risk(death), risk(illness), alpha = 0.5,
                       fixed = scale_intensity(illness = 0.5)),
    "must not scale the exposure process"
  )
})
