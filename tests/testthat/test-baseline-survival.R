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

test_that("both arms together give the arms and their contrasts", {
  fit <- baseline.fit()
  times <- c(0.5, 1)
  # iterative: each arm and target on its own, so the same as one arm at a time
  both <- tmle_estimate(fit, risk(illness, death), a = c(1, 0), times = times)
  one1 <- tmle_estimate(fit, risk(illness, death), a = 1, times = times)
  one0 <- tmle_estimate(fit, risk(illness, death), a = 0, times = times)
  expect_equal(nrow(both$estimate), 8)
  expect_equal(both$estimate[a == 1]$estimate, one1$estimate$estimate, tolerance = 1e-10)
  expect_equal(both$estimate[a == 0]$estimate, one0$estimate$estimate, tolerance = 1e-10)
  expect_equal(dim(both$eic), c(fit$n, 8))
  # contrasts: the risk difference and ratio of the two arms
  rd <- both$contrasts[grepl("difference", contrast)]
  rr <- both$contrasts[grepl("ratio", contrast)]
  expect_equal(nrow(rd), 4)
  expect_equal(rd$estimate, one1$estimate$estimate - one0$estimate$estimate, tolerance = 1e-10)
  expect_equal(rr$estimate, one1$estimate$estimate / one0$estimate$estimate, tolerance = 1e-10)
  expect_true(all(rd$se > 0) && all(rr$se > 0))
  expect_true(all(rd$upper_band - rd$lower_band >= rd$upper - rd$lower - 1e-12))
  # the one-step TMLE moves both arms with one norm and solves all equations
  os <- tmle_estimate(fit, risk(illness, death), a = c(1, 0), times = times,
                      control = list(targeting = "one_step_tmle"))
  expect_true(all(os$checks$converged))
  crit <- os$checks$se_initial / log(fit$n)
  expect_true(all(abs(colMeans(os$eic)) <= crit + 1e-12))
  expect_true(all(abs(os$estimate$estimate - both$estimate$estimate) < both$estimate$se / 2))
  # a single arm is unchanged by the new code: no contrasts
  expect_null(one1$contrasts)
  expect_error(tmle_estimate(fit, risk(death), a = c(1, 1)), "must differ")
})

test_that("the propensity score can be estimated by super learning", {
  skip_if_not_installed("SuperLearner")
  glm.fit <- baseline.fit()
  set.seed(5)
  before <- .Random.seed
  sl.fit <- baseline.fit(control = list(treatment_sl_library = "SL.glm", treatment_sl_folds = 3))
  expect_identical(.Random.seed, before)
  # SL.glm alone is the logistic regression of treatment_model
  expect_equal(sl.fit$tmp_long$pi.A0.1, glm.fit$tmp_long$pi.A0.1, tolerance = 1e-8)
  expect_named(sl.fit$treatment_fit, c("library", "coef", "cv_risk"))
  sl2 <- baseline.fit(control = list(treatment_sl_library = c("SL.mean", "SL.glm"),
                                     treatment_sl_folds = 3))
  expect_equal(sum(sl2$treatment_fit$coef), 1, tolerance = 1e-8)
  p <- sl2$tmp_long$pi.A0.1
  expect_true(all(p > 0 & p < 1))
  # one value per individual
  expect_true(all(sl2$tmp_long[, uniqueN(pi.A0.1), by = id]$V1 == 1))
  est <- tmle_estimate(sl2, risk(death), a = c(1, 0), times = 1)
  expect_true(all(est$checks$converged))
})

test_that("an exploding censoring hazard gives bounded weights, not NaN", {
  fit <- baseline.fit()
  # censoring survival under a near 0 for some: bounded by min_nuisance
  set.seed(2)
  fit$cox_fits$censoring$coefficients[] <- 40
  est <- suppressWarnings(tmle_estimate(fit, risk(illness, death), a = 1, times = c(0.5, 1)))
  expect_true(all(is.finite(est$estimate$estimate)) && all(is.finite(est$estimate$se)))
  expect_true(est$checks$truncated[[1]][["surv_c"]] > 0)
  # with the default data nothing is bounded
  ok <- tmle_estimate(baseline.fit(), risk(death), a = 1, times = 1)
  expect_equal(unname(ok$checks$truncated[[1]]), c(0, 0, 0))
})

test_that("the one-step TMLE: weighted norms, the step guard and moved_se", {
  fit <- baseline.fit()
  times <- c(0.5, 1)
  ests <- lapply(c("Sigma", "sigma", "none"), function(w)
    tmle_estimate(fit, risk(illness, death), a = 1, times = times,
                  control = list(targeting = "one_step_tmle", weighted_norm = w)))
  for (e in ests) {
    expect_true(all(e$checks$converged))
    expect_true(all(abs(e$checks$moved_se) < 2))
  }
  # the three norms reach estimates within a fraction of an SE of each other
  d <- abs(ests[[1]]$estimate$estimate - ests[[3]]$estimate$estimate) / ests[[1]]$estimate$se
  expect_true(all(d < 0.5))
  # with max_jump = 0 no step can be taken: the initial estimates, not converged
  e0 <- suppressWarnings(tmle_estimate(fit, risk(illness, death), a = 1, times = times,
                                       control = list(targeting = "one_step_tmle", max_jump = 0,
                                                      max_steps = 20)))
  expect_equal(unname(e0$estimate$estimate), unname(e0$initial_estimate), tolerance = 1e-12)
  expect_error(tmle_estimate(fit, risk(death), a = 1, times = 1,
                             control = list(targeting = "one_step_tmle", weighted_norm = "x")))
})

test_that("the one-step TMLE with a line search", {
  fit <- baseline.fit()
  times <- c(0.25, 0.5, 1)
  small <- tmle_estimate(fit, risk(illness, death), a = 0, times = times,
                         control = list(targeting = "one_step_tmle"))
  ls <- tmle_estimate(fit, risk(illness, death), a = 0, times = times,
                      control = list(targeting = "one_step_tmle", line_search = TRUE))
  expect_true(all(ls$checks$converged))
  crit <- ls$checks$se_initial / log(fit$n)
  expect_true(all(abs(colMeans(ls$eic)) <= crit + 1e-12))
  expect_true(all(abs(ls$estimate$estimate - small$estimate$estimate) < small$estimate$se / 3))
  expect_true(ls$checks$evaluations > 0 && small$checks$evaluations > 0)
  # both arms with contrasts work with it too
  both <- tmle_estimate(fit, risk(illness, death), a = c(1, 0), times = times,
                        control = list(targeting = "one_step_tmle", line_search = TRUE))
  expect_true(all(both$checks$converged))
})

test_that("the one-step TMLE moving only along unsolved targets (skip_solved)", {
  fit <- baseline.fit()
  times <- c(0.25, 0.5, 1)
  full <- tmle_estimate(fit, risk(illness, death), a = 0, times = times,
                        control = list(targeting = "one_step_tmle"))
  skip <- tmle_estimate(fit, risk(illness, death), a = 0, times = times,
                        control = list(targeting = "one_step_tmle", skip_solved = TRUE))
  expect_true(all(skip$checks$converged))
  crit <- skip$checks$se_initial / log(fit$n)
  expect_true(all(abs(colMeans(skip$eic)) <= crit + 1e-12))
  expect_true(all(abs(skip$estimate$estimate - full$estimate$estimate) < full$estimate$se / 3))
  expect_error(tmle_estimate(fit, risk(death), a = 1, times = 1,
                             control = list(targeting = "one_step_tmle", skip_solved = "yes")))
})

test_that("fluctuating a zero hazard increment stays zero where exp() overflows", {
  out <- MultiStateTMLE:::.baseline_fluctuate(c(0, 0.1, 0.2), c(1e6, 1, -1))
  expect_equal(out, c(0, min(0.1 * exp(1), 1), 0.2 * exp(-1)))
  expect_false(anyNA(out))
})

test_that("the Sigma norm with a floor on its eigenvalues (sigma_floor)", {
  fit <- baseline.fit()
  times <- c(0.5, 1)
  e <- tmle_estimate(fit, risk(illness, death), a = 1, times = times,
                     control = list(targeting = "one_step_tmle"))
  nc <- e$checks$norm_condition
  expect_true(is.finite(nc[["condition"]]) && nc[["condition"]] >= 1)
  expect_true(nc[["floored"]] >= 0)
  e0 <- tmle_estimate(fit, risk(illness, death), a = 1, times = times,
                      control = list(targeting = "one_step_tmle", sigma_floor = 0))
  expect_true(all(e0$checks$converged))
  expect_true(all(abs(e0$estimate$estimate - e$estimate$estimate) < e$estimate$se / 3))
  expect_error(tmle_estimate(fit, risk(death), a = 1, times = 1,
                             control = list(targeting = "one_step_tmle", sigma_floor = 2)))
})

test_that("targets not solved are visible: converged, unsolved_se and not_converged", {
  fit <- baseline.fit()
  times <- c(0.5, 1)
  ok <- tmle_estimate(fit, risk(illness, death), a = 1, times = times)
  expect_true(all(c("converged", "unsolved_se") %in% names(ok$estimate)))
  expect_true(all(ok$estimate$converged) && all(ok$estimate$unsolved_se <= 1 / log(fit$n) + 1e-12))
  # the initial fit here already solves the default criterion, so a much
  # stricter one (conv_const) with no step allowed (max_jump = 0): not solved
  ctl <- list(targeting = "one_step_tmle", max_jump = 0, max_steps = 5, conv_const = 1e-6)
  w <- suppressWarnings(tmle_estimate(fit, risk(illness, death), a = 1, times = times, control = ctl))
  bad <- !w$estimate$converged
  expect_true(any(bad))
  expect_true(all(w$estimate$unsolved_se[bad] > 1e-6 / log(fit$n)))
  expect_output(print(w), "NOT SOLVED")
  expect_error(suppressWarnings(tmle_estimate(fit, risk(illness, death), a = 1, times = times,
                                              control = c(ctl, not_converged = "error"))))
  na <- suppressWarnings(tmle_estimate(fit, risk(illness, death), a = c(1, 0), times = times,
                                       control = c(ctl, not_converged = "na")))
  expect_true(all(is.na(na$estimate$estimate[!na$estimate$converged])))
  expect_true(all(!is.na(na$estimate$estimate[na$estimate$converged])))
  expect_true(any(is.na(na$contrasts$estimate)))
})

test_that("positivity: a warning when weights are bounded, and positivity_bound", {
  fit <- baseline.fit()
  fit$cox_fits$censoring$coefficients[] <- 40
  expect_warning(tmle_estimate(fit, risk(illness, death), a = 1, times = c(0.5, 1)),
                 "positivity")
  ad <- suppressWarnings(tmle_estimate(fit, risk(illness, death), a = 1, times = c(0.5, 1),
                                       control = list(positivity_bound = "adaptive")))
  expect_true(ad$checks$truncated[[1]][["product"]] > 0)
  expect_true(all(is.finite(ad$estimate$estimate)))
  expect_error(tmle_estimate(fit, risk(death), a = 1, times = 1,
                             control = list(positivity_bound = "x")))
  # no warning about positivity with the default data
  expect_warning(tmle_estimate(baseline.fit(), risk(illness, death), a = 1, times = c(0.5, 1)), NA)
})
