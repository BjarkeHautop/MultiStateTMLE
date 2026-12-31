test_that("tmle_estimate() returns the estimate and diagnostics", {
  fit <- fit_initial(
    illness_death,
    models = illness.death.models,
    tau = 1
  )

  est <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))

  expect_s3_class(est, "tmle_estimate")
  expect_named(est$estimate, c("target", "estimate", "se", "lower", "upper"))
  expect_equal(est$estimate$target, "death")
  expect_true(est$estimate$estimate > 0 && est$estimate$estimate < 1)
  expect_equal(
    c(est$estimate$lower, est$estimate$upper),
    est$estimate$estimate + c(-1, 1) * qnorm(0.975) * est$estimate$se
  )
  expect_equal(est$method, "tmle")
  expect_equal(est$target, risk(death))
  expect_equal(est$intervention, scale_intensity(illness = 0.5))
  expect_named(est$eic, "death")
  expect_length(est$eic$death, length(unique(illness_death$id)))
  expect_named(
    est$checks,
    c("iter", "eic_solved_at", "se_initial", "converged", "unstable", "weights", "n_truncated", "ess")
  )
  expect_true(est$checks$converged)
  weights <- est$checks$weights
  expect_equal(
    dimnames(weights),
    list(
      c("intervention", "censoring", "treatment", "total"),
      c("q50", "q90", "q99", "q100")
    )
  )
  expect_true(all(weights >= 0))
  # Without a baseline intervention, the treatment weights are 1.
  expect_equal(unname(weights["treatment", ]), rep(1, 4))
  expect_equal(est$checks$n_truncated, 0)
  # The maximum of a product is at most the product of the maxima.
  expect_lte(
    weights["total", "q100"],
    prod(weights[c("intervention", "censoring"), "q100"]) + 1e-8
  )

  one_step <- tmle_estimate(
    fit,
    risk(death),
    scale_intensity(illness = 0.5),
    control = list(one_step = TRUE)
  )
  expect_equal(one_step$method, "one_step")
  expect_named(one_step$estimate, names(est$estimate))
  expect_equal(one_step$initial_estimate, est$initial_estimate)
})

test_that("tmle_estimate() validates its arguments", {
  fit <- fixture.fit(30)

  expect_error(tmle_estimate(list(), risk(death)), "initial_fit")
  expect_error(tmle_estimate(fit, "death"), "risk\\(\\) or years_lost")
  expect_error(tmle_estimate(fit, risk(stroke)), "stroke.*not in initial_fit")
  expect_error(tmle_estimate(fit, risk(DEATH)), "DEATH")
  expect_error(
    tmle_estimate(fit, risk(death), list(illness = 0.5)),
    "scale_intensity\\(\\) or calibrate"
  )
  expect_error(
    tmle_estimate(fit, risk(death), scale_intensity(w = 0.5)),
    "intervention is on w"
  )
  expect_error(
    tmle_estimate(fit, risk(death), a = 1),
    "a requires a treatment_model in fit_initial()",
    fixed = TRUE
  )
  expect_error(
    tmle_estimate(fit, risk(death), control = list(foo = 1)),
    "control"
  )
  expect_error(
    tmle_estimate(fit, risk(death), control = list(conv_const = 0)),
    "control\\$conv_const"
  )
  expect_error(
    tmle_estimate(fit, risk(death), control = list(truncate_weights = 0)),
    "control\\$truncate_weights"
  )
  expect_error(
    tmle_estimate(fit, risk(death), scale_intensity(illness = ~ -1)),
    "non-negative"
  )
  expect_error(
    tmle_estimate(fit, risk(death), scale_intensity(illness = ~undefined_var)),
    "Could not evaluate the factor of illness"
  )
})

test_that("tmle_estimate() supports when, only_first and target_by_state", {
  fit <- fixture.fit(30)
  plain <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))

  # only_first is a no-op here: death ends follow-up.
  expect_equal(
    tmle_estimate(
      fit,
      risk(death, only_first = TRUE),
      scale_intensity(illness = 0.5)
    )$estimate,
    plain$estimate
  )

  before_z <- tmle_estimate(fit, risk(death, when = ~ illness == 0))
  expect_lt(
    before_z$estimate$estimate,
    tmle_estimate(fit, risk(death))$estimate$estimate
  )
  expect_error(
    tmle_estimate(fit, risk(death, when = ~ biomarker > 0)),
    "`when` uses biomarker"
  )

  expect_true(is.numeric(
    tmle_estimate(
      fit,
      risk(death),
      control = list(target_by_state = TRUE)
    )$estimate$estimate
  ))
})

test_that("tmle_estimate() truncates clever weights", {
  est <- tmle_estimate(
    fixture.fit(30),
    risk(death),
    scale_intensity(illness = 3),
    control = list(truncate_weights = 1.5)
  )

  expect_lte(est$checks$weights["intervention", "q100"], 1.5 + 1e-8)
  expect_gt(est$checks$n_truncated, 0)
})

test_that("tmle_estimate() estimates under a baseline intervention 'a'", {
  fit <- fit_initial(
    fixture.data(),
    models = illness.death.models,
    tau = 1,
    treatment_model = treatment ~ biomarker,
    arms = 0:1
  )

  est <- tmle_estimate(fit, risk(death), a = 1)
  # The treatment weights are 1 / P(treatment = 1 | biomarker) > 1 for the
  # treated, and separate from the censoring weights.
  expect_gt(est$checks$weights["treatment", "q100"], 1)
  expect_equal(
    est$checks$weights["censoring", ],
    tmle_estimate(fit, risk(death), a = 0)$checks$weights["censoring", ]
  )
  expect_true(est$estimate$estimate >= 0 && est$estimate$estimate <= 1)
  expect_output(print(est), "without intervention|with a = 1")

  expect_error(tmle_estimate(fit, risk(death), a = 5), "a")
})

test_that("without 'a', a treatment model fit uses the observed treatment", {
  models <- list(
    hazard_model(illness ~ biomarker + treatment, limit = 1),
    death ~ biomarker + treatment + illness,
    censoring ~ biomarker
  )
  plain <- fit_initial(fixture.data(), models = models, tau = 1)
  treated <- fit_initial(
    fixture.data(),
    models = models,
    tau = 1,
    treatment_model = treatment ~ biomarker
  )

  interventions <- list(
    NULL,
    scale_intensity(illness = 0.5),
    scale_intensity(illness = ~ ifelse(treatment == 1, 0.5, 1))
  )
  for (intervention in interventions) {
    expect_equal(
      tmle_estimate(treated, risk(death), intervention)$estimate,
      tmle_estimate(plain, risk(death), intervention)$estimate
    )
  }

  one_arm <- fit_initial(
    fixture.data(),
    models = models,
    tau = 1,
    treatment_model = treatment ~ biomarker,
    arms = 1
  )
  expect_error(tmle_estimate(one_arm, risk(death)), "both arms")
})

test_that("an intervention formula sees the treatment set by 'a'", {
  fit <- fit_initial(
    fixture.data(),
    models = list(
      hazard_model(illness ~ biomarker + treatment, limit = 1),
      death ~ biomarker + treatment + illness,
      censoring ~ biomarker
    ),
    tau = 1,
    treatment_model = treatment ~ biomarker
  )
  treated_only <- scale_intensity(illness = ~ ifelse(treatment == 1, 0.5, 1))

  expect_equal(
    tmle_estimate(fit, risk(death), treated_only, a = 0)$estimate,
    tmle_estimate(fit, risk(death), a = 0)$estimate
  )
  expect_equal(
    tmle_estimate(fit, risk(death), treated_only, a = 1)$estimate,
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = 0.5),
      a = 1
    )$estimate
  )
})

test_that("scale_intensity() takes time-varying factors", {
  fit <- fixture.fit(30)
  constant <- tmle_estimate(fit, risk(death), scale_intensity(illness = 2))

  expect_equal(
    tmle_estimate(fit, risk(death), scale_intensity(illness = ~2))$estimate,
    constant$estimate
  )
  factor <- 2
  expect_equal(
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = ~factor)
    )$estimate,
    constant$estimate
  )
  expect_equal(
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = ~ rep(2, length(time))),
      control = list(target_by_state = TRUE)
    )$estimate$estimate,
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = 2),
      control = list(target_by_state = TRUE)
    )$estimate$estimate
  )
  # Scaling by 1 after time 0.5 lies between scaling by 1 and by 2 always.
  early <- tmle_estimate(
    fit,
    risk(illness),
    scale_intensity(illness = ~ ifelse(time < 0.5, 2, 1))
  )
  expect_gt(
    early$estimate$estimate,
    tmle_estimate(fit, risk(illness))$estimate$estimate
  )
  expect_lt(
    early$estimate$estimate,
    tmle_estimate(
      fit,
      risk(illness),
      scale_intensity(illness = 2)
    )$estimate$estimate
  )
})

test_that("tmle_estimate() estimates the expected years lost", {
  fit <- fixture.fit(30)

  at_risk <- tmle_estimate(fit, risk(death))
  lost <- tmle_estimate(fit, years_lost(death))

  expect_equal(lost$target$estimand, "years_lost")
  # The integral of the risk up to tau = 1 is below the risk at tau.
  expect_lt(lost$estimate$estimate, at_risk$estimate$estimate)
  expect_gt(lost$estimate$estimate, 0)
  expect_output(print(lost), "estimate of years_lost\\(death\\)")
  expect_error(
    tmle_estimate(fit, years_lost(death), control = list(block_size = 0)),
    "control\\$block_size"
  )
})

test_that("tmle_estimate() only accepts a values prepared by fit_initial()", {
  fit <- fit_initial(
    fixture.data(),
    models = illness.death.models,
    tau = 1,
    treatment_model = treatment ~ biomarker,
    arms = 1
  )

  expect_equal(tmle_estimate(fit, risk(death), a = 1)$a, 1)
  expect_error(
    tmle_estimate(fit, risk(death), a = 0),
    "a must be one of the values prepared by fit_initial(): 1.",
    fixed = TRUE
  )
  expect_error(
    tmle_estimate(
      fit,
      risk(death),
      calibrate(risk(illness), relative_change(1), reference_a = 0),
      a = 1
    ),
    "reference_a must be one of"
  )
})

test_that("tmle_estimate() estimates several targets separately", {
  fit <- fixture.fit(30)
  scaled <- scale_intensity(illness = 2)

  both <- tmle_estimate(fit, risk(death, illness), scaled)
  death <- tmle_estimate(fit, risk(death), scaled)
  illness <- tmle_estimate(fit, risk(illness), scaled)

  expect_equal(both$estimate, rbind(death$estimate, illness$estimate))
  expect_equal(
    both$initial_estimate,
    c(death$initial_estimate, illness$initial_estimate)
  )
  expect_equal(both$eic, c(death$eic, illness$eic))
  expect_named(both$checks$converged, c("death", "illness"))
  expect_equal(both$checks$weights, death$checks$weights)
  expect_equal(
    coef(both),
    c(death = coef(death), illness = coef(illness)),
    ignore_attr = TRUE
  )
  expect_output(print(both), "illness: Initial estimate")
})

test_that("scale_intensity() intervenes on several processes at once", {
  fit <- fixture.fit(30)

  # Scaling death by 1 is no intervention on it.
  expect_equal(
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = 0.5, death = 1)
    )$estimate,
    tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))$estimate
  )
  expect_gt(
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = 0.5, death = 2)
    )$estimate$estimate,
    tmle_estimate(
      fit,
      risk(death),
      scale_intensity(illness = 0.5)
    )$estimate$estimate
  )
})

test_that("a one-jump target not possible at baseline has an eic for everyone", {
  # Progression is possible only after illness, so most individuals are
  # never at risk of it.
  withr::local_seed(1)
  model <- simevent::sim_model(
    biomarker = simevent::sim_covariate(function(N) rnorm(N)),
    illness = simevent::sim_process("transient", limit = 1, eta = 0.4, nu = 1),
    progression = simevent::sim_process(
      "transient",
      limit = 1,
      eta = 1e-6,
      nu = 1
    ),
    death = simevent::sim_process("terminal", eta = 0.2, nu = 1),
    censoring = simevent::sim_process("censoring", eta = 0.1, nu = 1),
    effects = list(
      simevent::sim_effect(illness ~ biomarker, coef = 0.5),
      simevent::sim_effect(progression ~ illness, coef = log(0.8 / 1e-6))
    )
  )
  data <- simevent::simulate_events(model, n = 200)
  fit <- fit_initial(
    data,
    models = list(
      hazard_model(illness ~ biomarker, limit = 1),
      hazard_model(
        progression ~ biomarker,
        limit = 1,
        at_risk = ~ illness == 1
      ),
      death ~ biomarker + illness,
      censoring ~ biomarker
    ),
    tau = 1
  )

  est <- tmle_estimate(fit, risk(progression), scale_intensity(illness = 0.5))
  one_step <- tmle_estimate(
    fit,
    risk(progression),
    scale_intensity(illness = 0.5),
    control = list(one_step = TRUE)
  )

  expect_length(est$eic$progression, 200)
  expect_true(est$checks$converged)
  expect_equal(
    one_step$estimate$estimate,
    est$estimate$estimate,
    tolerance = 0.01
  )
})

test_that("a failed default targeting step falls back to target_by_state", {
  fit <- fixture.fit(150)
  iv <- scale_intensity(illness = 0.5)
  # conv_const tiny and one step: the default step cannot converge, so the
  # fallback runs; whichever attempt is kept, the result is finite.
  ctl <- list(max_iter = 1, conv_const = 1e-12)
  est <- suppressWarnings(tmle_estimate(fit, risk(death), iv, control = ctl))
  expect_true(is.finite(est$estimate$estimate[1]))
  # Without the fallback, the same call keeps the default step.
  off <- suppressWarnings(tmle_estimate(
    fit, risk(death), iv,
    control = c(ctl, list(fallback_by_state = FALSE))
  ))
  expect_null(off$checks$fallback)
  # When the default step converges, nothing changes.
  a <- tmle_estimate(fit, risk(death), iv)
  b <- tmle_estimate(fit, risk(death), iv, control = list(fallback_by_state = FALSE))
  expect_equal(a$estimate, b$estimate)
  expect_null(a$checks$fallback)
})

test_that("the fallback rescues a step that errors", {
  fit <- fixture.fit(150)
  iv <- scale_intensity(illness = 0.5)
  # An error in the first attempt only: the second (target_by_state) runs.
  calls <- 0
  real <- .tmle_fixed_once
  local_mocked_bindings(.tmle_fixed_once = function(...) {
    calls <<- calls + 1
    args <- list(...)
    if (!isTRUE(args[[6]]$target_by_state)) stop("non-finite value for `x[1]`")
    real(...)
  })
  est <- tmle_estimate(fit, risk(death), iv)
  expect_true(is.finite(est$estimate$estimate[1]))
  expect_match(est$checks$fallback[["death"]], "failed: non-finite")
  expect_equal(calls, 2)
})

test_that("the default step, with the fallback by state (lazy), for Cox and HAL fits", {
  ctl <- .tmle_control(list())
  expect_null(ctl$target_by_state)
  expect_true(ctl$fallback_by_state)
  expect_true(ctl$lazy_by_state)
  cox <- list(hal_fits = list())
  hal <- list(hal_fits = list(death = structure(list(), class = "hal_fit")))
  expect_false(.resolve_target_by_state(ctl, cox)$target_by_state)
  expect_false(.resolve_target_by_state(ctl, hal)$target_by_state)
  an <- .tmle_control(list(derivative = "analytic"))
  expect_false(.resolve_target_by_state(an, hal)$target_by_state)
  # given explicitly, it is kept
  expect_true(.resolve_target_by_state(.tmle_control(list(target_by_state = TRUE)), hal)$target_by_state)
  expect_false(.resolve_target_by_state(.tmle_control(list(target_by_state = FALSE)), hal)$target_by_state)
})

test_that("a HAL fit by default: the same as the default step with fallback; by state on request", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(illness_death, models = list(
    hazard_model(illness ~ biomarker, limit = 1, fit = "hal"),
    hazard_model(death ~ biomarker + illness, fit = "hal"),
    censoring ~ biomarker
  ), tau = 1, hal_control = list(seed = 1, v_folds = 3))
  iv <- scale_intensity(illness = 0.5)
  e.default <- tmle_estimate(fit, risk(death), iv)
  e.step <- tmle_estimate(fit, risk(death), iv, control = list(target_by_state = FALSE, fallback_by_state = TRUE))
  expect_equal(e.default$estimate, e.step$estimate)
  # by state on request, lazily by default: the same as with the matrices
  e.lazy <- tmle_estimate(fit, risk(death), iv, control = list(target_by_state = TRUE))
  e.mat <- tmle_estimate(fit, risk(death), iv, control = list(target_by_state = TRUE, lazy_by_state = FALSE))
  expect_equal(e.lazy$estimate$estimate, e.mat$estimate$estimate, tolerance = 1e-9)
  expect_equal(e.lazy$estimate$se, e.mat$estimate$se, tolerance = 1e-9)
  # the default step and by state solve the same equation: close estimates
  expect_lt(abs(e.default$estimate$estimate - e.lazy$estimate$estimate), 0.5 * e.lazy$estimate$se)
})
