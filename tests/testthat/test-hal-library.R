## Library learners: event-time knots per variant, natural cubic splines of
## baseline covariates, and the constructors glm_learner() / hal_learner().
## (fixture.data() is defined in the helpers; hal.models() as in test-hal.R,
## whose definitions other test files do not see.)

hal.models <- function(death.fit = "hal", illness.fit = "hal", death = NULL) {
  list(
    hazard_model(illness ~ biomarker, limit = 1, fit = illness.fit),
    hazard_model(
      if (is.null(death)) death ~ biomarker + illness else death,
      fit = death.fit
    ),
    censoring ~ biomarker
  )
}

library.hal.models <- function(death = death ~ biomarker + illness) {
  list(
    hazard_model(illness ~ biomarker, limit = 1),
    hazard_model(death, fit = "hal"),
    censoring ~ biomarker
  )
}

test_that("cut_tk per library variant: knots at the largest, an evenly spread subset for the others", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  # The variant asks for 2 knots; the process's own setting is 6: the event
  # times are made with 6 knots, and the variant uses 2 of them.
  fit <- fit_initial(
    data,
    models = library.hal.models(death ~ illness + event_time(illness)),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3, cut_tk = 6, reduce_states = FALSE,
                       library = list(tk2 = list(cut_tk = 2)))
  )
  tl <- fit$tmp_long
  expect_true(all(tl$T.illness %in% 0:6))
  expect_true(any(tl$T.illness > 2))
  k <- fit$hal_fits$death$knots$T.illness
  expect_true(length(k) <= 2)
  expect_true(all(k %in% 1:6))
  # those nearest the 1/3 and 2/3 quantiles of the 6: positions 2 and 5
  expect_identical(.hal_quantile_positions(6, 2), c(2, 5))
  expect_identical(.hal_quantile_positions(10, 3), c(3, 6, 8))
  expect_identical(.hal_quantile_positions(4, 10), 1:4)

  # A variant with a larger cut_tk than the process's: the event times get its knots.
  fit <- fit_initial(
    data,
    models = library.hal.models(death ~ illness + event_time(illness)),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3, cut_tk = 2, reduce_states = FALSE,
                       library = list(small = list(), large = list(cut_tk = 5)))
  )
  expect_true(all(fit$tmp_long$T.illness %in% 0:5))
  k <- fit$hal_fits$death$knots$T.illness
  if (fit$hal_fits$death$variant == "small") {
    expect_true(length(k) <= 2)
  } else {
    expect_true(length(k) <= 5)
  }
  expect_true(is.finite(tmle_estimate(fit, risk(death))$estimate$estimate[1]))
})

test_that("spline: natural cubic splines of a baseline covariate (the Poisson MLE, and lp)", {
  skip_if_not_installed("glmnet")
  control <- list(
    penalty = "none",
    spline = list(biomarker = 3),
    cut_one_way = 3,
    two_way = NULL,
    knots = list(time = c(0.25, 0.5, 0.75)),
    support = 0,
    v_folds = 3,
    seed = 1
  )
  fit <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ treatment + biomarker + illness),
    tau = 1,
    hal_control = control
  )
  hal <- fit$hal_fits$death
  expect_identical(names(hal$beta_spline), "biomarker")
  expect_length(hal$beta_spline$biomarker, 3)
  expect_null(hal$knots$biomarker)
  expect_length(hal$beta_linear, 0)

  # The same likelihood by glm, with the same natural spline basis.
  tl <- fit$tmp_long
  d <- tl[time <= final.time]
  d[, event := 1 * (time == time.obs & delta == 2)]
  d[, rt := time - tstart]
  d <- d[rt > 0]
  N <- splines::ns(d$biomarker, knots = hal$splines$biomarker$knots,
                   Boundary.knots = hal$splines$biomarker$boundary)
  glm.fit <- glm(
    d$event ~ I(d$tstart >= 0.25) + I(d$tstart >= 0.5) + I(d$tstart >= 0.75) +
      I(d$treatment >= 1) + I(d$illness >= 1) + N,
    offset = log(d$rt),
    family = poisson
  )
  expect_equal(
    unname(c(hal$intercept, hal$beta, unlist(hal$beta_spline))),
    unname(coef(glm.fit)),
    tolerance = 1e-6
  )
  # The hazard increments carry the splines.
  expect_equal(tl$P.death, exp(.hal_lp(hal, tl)) * tl$dhazard.death, tolerance = 1e-12)

  # One degree of freedom is the linear term.
  fit1 <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ treatment + biomarker + illness),
    tau = 1,
    hal_control = utils::modifyList(control, list(spline = list(biomarker = 1)))
  )
  fitl <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ treatment + biomarker + illness),
    tau = 1,
    hal_control = utils::modifyList(control, list(spline = NULL, linear = "biomarker"))
  )
  expect_equal(fit1$tmp_long$P.death, fitl$tmp_long$P.death, tolerance = 1e-6)

  # Only baseline covariates, and a whole number of degrees of freedom.
  expect_error(
    fit_initial(fixture.data(100), models = hal.models(), tau = 1,
                hal_control = list(spline = list(illness = 2))),
    "baseline covariates"
  )
  expect_error(
    fit_initial(fixture.data(100), models = hal.models(), tau = 1,
                hal_control = list(spline = list(biomarker = 0), seed = 1, v_folds = 3)),
    "degrees of freedom"
  )
})

test_that("glm_learner() and hal_learner() build library entries", {
  g <- glm_learner(linear = "biomarker")
  expect_identical(g$penalty, "none")
  expect_true("two_way" %in% names(g))
  expect_null(g$two_way)
  expect_identical(g$linear, "biomarker")
  expect_false("spline" %in% names(g))
  expect_identical(glm_learner(spline = c(biomarker = 3))$spline, list(biomarker = 3))
  expect_identical(glm_learner(interactions = list(c("treatment", "biomarker")))$two_way,
                   list(c("treatment", "biomarker")))

  h <- hal_learner(first_order = "biomarker", npenalize = "illness", cut_tk = 3)
  expect_identical(h$penalty, "lasso")
  expect_identical(h$two_way, "time")
  expect_identical(h$npenalize_vars, "illness")
  expect_identical(h$cut_tk, 3)
  expect_null(hal_learner(two_way = NULL)$two_way)
  expect_true("two_way" %in% names(hal_learner(two_way = NULL)))
  expect_identical(hal_learner(cut_one_way = 5)$cut_one_way, 5)

  expect_error(hal_learner(seed = 1), "belong to hal_control")
  expect_error(glm_learner(spline = 3), "named")
  expect_error(glm_learner(nonsense = 1), "Unknown setting")

  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3, library = list(
      glm.spline = glm_learner(spline = list(biomarker = 2)),
      hal.fo = hal_learner(first_order = "biomarker", npenalize = "illness")
    ))
  )
  expect_true(fit$hal_fits$death$variant %in% c("glm.spline", "hal.fo"))
  expect_true(all(is.finite(fit$tmp_long$P.death)))
  expect_true(is.finite(tmle_estimate(fit, risk(death))$estimate$estimate[1]))
})

test_that("HAL censoring model: censorings at tau are end of follow-up, not events", {
  skip_if_not_installed("glmnet")
  tau <- 1
  data <- as.data.frame(fixture.data(200))
  # Administrative censoring at tau, as in a trial with fixed follow-up:
  # events after tau dropped, and everyone still in the study censored at tau.
  base <- data[!duplicated(data$id), c("id", "biomarker", "treatment")]
  ev <- data[data$time < tau, c("id", "time", "event")]
  ended <- unique(ev$id[ev$event %in% c("death", "censoring")])
  open <- setdiff(base$id, ended)
  ev <- rbind(ev, data.frame(id = open, time = tau, event = "censoring"))
  at.tau <- merge(ev, base, by = "id")
  at.tau <- at.tau[order(at.tau$id, at.tau$time), ]
  # The same, with those censorings just after tau.
  after.tau <- at.tau
  after.tau$time[after.tau$event == "censoring" & after.tau$time >= tau] <- tau + 1e-6

  models <- list(
    hazard_model(illness ~ biomarker, limit = 1),
    death ~ biomarker + illness,
    hazard_model(censoring ~ biomarker, fit = "hal")
  )
  control <- list(seed = 1, cut_time = 20)
  f.at <- fit_initial(at.tau, models = models, tau = tau, hal_control = control)
  f.after <- fit_initial(after.tau, models = models, tau = tau, hal_control = control)
  e.at <- tmle_estimate(f.at, risk(death), scale_intensity(illness = 1))
  e.after <- tmle_estimate(f.after, risk(death), scale_intensity(illness = 1))
  expect_equal(e.at$estimate$estimate, e.after$estimate$estimate, tolerance = 1e-8)
  # The SE can differ in the 5th digit: with the censorings at tau, tau is a
  # time of the grid, so the last interval of the influence curve is split
  # there; with them after tau it is not.
  expect_equal(e.at$estimate$se, e.after$estimate$se, tolerance = 1e-3)
})

test_that("the default HAL: continuous baseline covariates first-order, state main effects unpenalized", {
  d <- data.table::data.table(
    id = rep(1:4, each = 2),
    age = rep(c(40, 55, 61, 70), each = 2),
    sex = rep(c(0, 1, 0, 1), each = 2),
    illness = c(0, 1, 0, 0, 0, 1, 0, 0),
    T.illness = c(0, 2, 0, 0, 0, 1, 0, 0),
    A0 = rep(c(0, 1, 1, 0), each = 2)
  )
  settings <- c(MultiStateTMLE:::.hal_control_defaults,
                list(.count_names = "illness", .T_names = "T.illness", .A0_name = "A0"))
  vars <- c("age", "sex", "illness", "T.illness", "A0")
  out <- MultiStateTMLE:::.hal_resolve_defaults(settings, vars, d)
  expect_equal(out$first_order, "age")
  expect_equal(out$npenalize_vars, "illness")

  # Given values are used as given; NULL (or character(0)) gives none
  own <- utils::modifyList(settings, list(first_order = NULL, npenalize_vars = "sex"))
  out <- MultiStateTMLE:::.hal_resolve_defaults(own, vars, d)
  expect_null(out$first_order)
  expect_equal(out$npenalize_vars, "sex")
  # A covariate in linear or spline is not also first-order
  out <- MultiStateTMLE:::.hal_resolve_defaults(utils::modifyList(settings, list(linear = "age")), vars, d)
  expect_length(out$first_order, 0)
})

test_that("cut_tk above cut_one_way + 1: every interval of an event time is a knot", {
  skip_if_not_installed("glmnet")
  # Before, an event time with more than cut_one_way + 1 = 16 values got the
  # quantiles of its values at risk (mostly 0), so 1 or 2 knots.
  data <- fixture.data(400)
  fit <- fit_initial(
    data,
    models = library.hal.models(death ~ illness + event_time(illness)),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3, cut_tk = 20, reduce_states = FALSE)
  )
  m <- max(fit$tmp_long$T.illness)
  skip_if(m <= 16, "too few distinct illness times for 17 or more knots")
  expect_equal(fit$hal_fits$death$knots$T.illness, seq_len(m))
})

test_that("the number of event-time knots in the basis follows cut_tk on both sides of cut_one_way + 1", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(400)
  for (k in c(5, 16, 17, 25)) {
    fit <- fit_initial(
      data,
      models = library.hal.models(death ~ illness + event_time(illness)),
      tau = 1,
      hal_control = list(seed = 1, v_folds = 3, cut_tk = k, reduce_states = FALSE)
    )
    m <- max(fit$tmp_long$T.illness)
    # the event-time intervals: at most cut_tk knots (fewer with few distinct times)
    expect_lte(m, k)
    expect_equal(fit$hal_fits$death$knots$T.illness, seq_len(m), info = paste("cut_tk", k))
    s <- hal_basis_summary(fit)
    expect_equal(s[process == "death" & variable == "T.illness", knots], m, info = paste("cut_tk", k))
    expect_gte(s[process == "death" & variable == "T.illness", main], 1)
  }
})

test_that("hal_basis_summary(): one row per HAL process and variable, empty without HAL", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  fit <- fit_initial(data, models = library.hal.models(), tau = 1,
                     hal_control = list(seed = 1, v_folds = 3))
  s <- hal_basis_summary(fit)
  expect_true(all(c("process", "variable", "knots", "main", "main_nonzero",
                    "products", "products_nonzero") %in% names(s)))
  expect_true("death" %in% s$process)
  expect_true(all(s$main_nonzero <= s$main) && all(s$products_nonzero <= s$products))
  expect_output(print(fit$hal_fits$death), "knots:")
  cox <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_equal(nrow(hal_basis_summary(cox)), 0)
})
