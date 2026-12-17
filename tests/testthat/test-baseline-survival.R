# The baseline setting: competing risks with baseline covariates only. The
# first event of each individual in illness_death makes illness and death
# competing terminal events.

baseline.data <- function() {
  d <- data.table::as.data.table(illness_death)
  d[order(id, time)][, .SD[1], by = "id"]
}

baseline.fit <- function(...) {
  fit_initial(
    baseline.data(),
    models = list(
      illness ~ biomarker + treatment,
      death ~ biomarker + treatment,
      censoring ~ biomarker
    ),
    tau = 1,
    treatment_model = treatment ~ biomarker,
    ...
  )
}

test_that("the baseline setting is recognised", {
  expect_true(.is_baseline_fit(baseline.fit()))
  expect_false(.is_baseline_fit(fixture.fit(80)))
  expect_error(
    tmle_estimate(fixture.fit(80), risk(death), control = list(targeting = "one_step_tmle")),
    "baseline setting"
  )
})

test_that("at tau the closed form gives the general recursion's initial fit and EIC", {
  fit <- baseline.fit()
  for (a in 0:1) {
    general <- tmle_estimate(fit, risk(death), a = a)
    closed <- tmle_estimate(fit, risk(death), a = a, times = 1)
    expect_s3_class(closed, "tmle_baseline")
    expect_equal(unname(closed$initial_estimate), unname(general$initial_estimate), tolerance = 1e-8)
    expect_equal(unname(closed$checks$se_initial), unname(general$checks$se_initial), tolerance = 1e-6)
    # both target the same parameter (with different submodels)
    expect_lt(abs(closed$estimate$estimate - general$estimate$estimate),
              general$estimate$se / 5)
    expect_true(all(closed$checks$converged))
  }
})

test_that("several causes and time points come from one fit", {
  fit <- baseline.fit()
  times <- c(0.25, 0.5, 1)
  est <- tmle_estimate(fit, risk(illness, death), a = 1, times = times)
  expect_equal(nrow(est$estimate), 6)
  expect_equal(dim(est$eic), c(fit$n, 6))
  expect_true(all(est$checks$converged))
  # the initial risks (one fitted distribution) increase with time; the
  # targeted ones need not, since each target has its own fluctuation
  for (cc in c("illness", "death")) {
    r <- est$initial_estimate[paste0(cc, "@", times)]
    expect_true(all(diff(r) >= -1e-10))
  }
  # each target is targeted on its own: at tau the same as alone
  alone <- tmle_estimate(fit, risk(death), a = 1, times = 1)
  expect_equal(est$estimate[target == "death@1"]$estimate, alone$estimate$estimate,
               tolerance = 1e-10)
  # simultaneous intervals are wider than pointwise ones
  expect_true(all(est$estimate$upper_band - est$estimate$lower_band >
                    est$estimate$upper - est$estimate$lower))
})

test_that("the one-step TMLE solves all EIC equations together", {
  fit <- baseline.fit()
  times <- c(0.25, 0.5, 1)
  iter <- tmle_estimate(fit, risk(illness, death), a = 0, times = times)
  one <- tmle_estimate(fit, risk(illness, death), a = 0, times = times,
                       control = list(targeting = "one_step_tmle"))
  expect_equal(one$method, "one_step_tmle")
  expect_true(all(one$checks$converged))
  n <- fit$n
  crit <- one$checks$se_initial / log(n)
  expect_true(all(abs(colMeans(one$eic)) <= crit + 1e-12))
  # the same parameters as the iterative TMLE, up to a fraction of the SE
  expect_true(all(abs(one$estimate$estimate - iter$estimate$estimate) < iter$estimate$se / 3))
  # one submodel, one distribution: the targeted risks increase with time
  # (not a loop variable called `cause`: inside [ ] it would be the column)
  for (cc in c("illness", "death")) {
    r <- one$estimate[cause == cc][order(time)]$estimate
    expect_true(all(diff(r) >= -1e-10))
  }
  # survival is one minus the sum of the causes, with the summed EIC
  surv <- 1 - one$estimate[time == 1, sum(estimate)]
  expect_true(surv > 0 && surv < 1)
})

test_that("the default call of tmle_estimate() is unchanged in the baseline setting", {
  fit <- baseline.fit()
  a <- tmle_estimate(fit, risk(death), a = 1)
  expect_s3_class(a, "tmle_estimate")
  expect_false(inherits(a, "tmle_baseline"))
})
