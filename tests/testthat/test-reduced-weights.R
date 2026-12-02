reduced_models <- function(censoring = censoring ~ biomarker + treatment) {
  list(
    hazard_model(illness ~ treatment, limit = 1),
    death ~ treatment + illness,
    censoring
  )
}

test_that("aj reduced weights equal the clever weights when censoring depends on the reduced state only", {
  fit <- fit_initial(
    illness_death,
    reduced_models(censoring ~ treatment),
    tau = 1,
    treatment_model = treatment ~ biomarker,
    control = list(
      reduced_weights = "aj",
      reduced_censoring = censoring ~ treatment
    )
  )
  rows <- fit$tmp_long[time <= final.time]
  # Up to the product integral against the exponential of the censoring
  # survival.
  expect_equal(
    rows[["clever.weight.reduced.a1"]],
    rows[["clever.weight.a1"]],
    tolerance = 0.01
  )
  expect_equal(fit$reduced_weights, "aj")
  expect_false(any(grepl("reduced_censoring", names(fit$tmp_long))))
  expect_false("reduced_censoring" %in% names(fit$cox_fits))
})

test_that("reduced weights are 0 outside the arm and after the final time", {
  fit <- fit_initial(
    illness_death,
    reduced_models(),
    tau = 1,
    treatment_model = treatment ~ biomarker,
    control = list(
      reduced_weights = "aj",
      reduced_censoring = censoring ~ treatment + illness
    )
  )
  tl <- fit$tmp_long
  expect_true(all(tl[A0.obs != 1][["clever.weight.reduced.a1"]] == 0))
  expect_true(all(tl[time > final.time][["clever.weight.reduced.a1"]] == 0))
  expect_true(all(is.finite(tl[["clever.weight.reduced.a1"]])))
})

test_that("tmle_estimate() uses the reduced weights", {
  skip_if_not_installed("SuperLearner")
  withr::local_seed(1)
  fit <- fit_initial(
    illness_death,
    reduced_models(),
    tau = 1,
    control = list(
      reduced_weights = "regression",
      sl_library = c("SL.mean", "SL.glm")
    )
  )
  rows <- fit$tmp_long[time <= final.time & clever.weight > 0]
  expect_equal(
    mean(rows[["clever.weight.reduced"]]),
    mean(rows[["clever.weight"]]),
    tolerance = 1e-6
  )

  full <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
  reduced <- tmle_estimate(
    fit,
    risk(death),
    scale_intensity(illness = 0.5),
    control = list(reduced_weights = TRUE)
  )
  expect_equal(
    reduced$estimate$estimate,
    full$estimate$estimate,
    tolerance = 0.05
  )
  expect_false(isTRUE(all.equal(reduced$eic, full$eic)))
})

test_that("reduced weights give informative errors", {
  expect_error(
    fit_initial(
      illness_death,
      reduced_models(),
      tau = 1,
      control = list(reduced_weights = "aj")
    ),
    "needs control\\$reduced_censoring"
  )
  expect_error(
    fit_initial(
      illness_death,
      reduced_models(),
      tau = 1,
      control = list(
        reduced_weights = "aj",
        reduced_censoring = censoring ~ biomarker
      )
    ),
    "uses biomarker"
  )
  expect_error(
    fit_initial(
      illness_death,
      reduced_models(),
      tau = 1,
      control = list(reduced_weights = "other")
    ),
    "reduced_weights"
  )

  plain <- fit_initial(
    illness_death,
    reduced_models(),
    tau = 1,
    treatment_model = treatment ~ biomarker
  )
  expect_error(
    tmle_estimate(
      plain,
      risk(death),
      a = 1,
      control = list(reduced_weights = TRUE)
    ),
    "needs reduced weights from fit_initial"
  )

  treated <- fit_initial(
    illness_death,
    reduced_models(),
    tau = 1,
    treatment_model = treatment ~ biomarker,
    control = list(
      reduced_weights = "aj",
      reduced_censoring = ~ treatment + illness
    )
  )
  expect_error(
    tmle_estimate(
      treated,
      risk(death),
      control = list(reduced_weights = TRUE)
    ),
    "needs `a`"
  )
})
