# Tests of the HAL hazard models of fit_initial() (R/fit-initial-hal.R).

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

test_that(".hal_lp() equals the design matrix times the coefficients", {
  set.seed(1)
  n <- 200
  data <- data.table(
    tstart = runif(n),
    x = rnorm(n),
    z = rbinom(n, 1, 0.5)
  )
  knots <- list(time = c(0.2, 0.5, 0.8), x = c(-1, 0, 1), z = 1)
  columns <- rbind(
    data.table(
      var1 = c(rep("time", 3), rep("x", 3), "z"),
      k1 = c(1:3, 1:3, 1L),
      var2 = NA_character_,
      k2 = NA_integer_
    ),
    data.table(var1 = "time", k1 = c(1L, 3L), var2 = "x", k2 = c(2L, 3L)),
    data.table(var1 = "x", k1 = 2L, var2 = "z", k2 = 1L)
  )
  fit <- structure(
    list(
      knots = knots,
      columns = columns,
      intercept = -1,
      beta = rnorm(nrow(columns))
    ),
    class = "hal_fit"
  )
  X <- .hal_design(columns, .hal_intervals(knots, data))
  expect_equal(
    .hal_lp(fit, data),
    as.numeric(-1 + X %*% fit$beta)
  )
  # The indicators are I(value >= knot), time from tstart.
  expect_equal(as.numeric(X[, 2]), as.numeric(data$tstart >= 0.5))
  expect_equal(
    as.numeric(X[, 8]),
    as.numeric(data$tstart >= 0.2 & data$x >= 0)
  )
})

test_that("HAL with a tiny penalty is the Poisson MLE of its basis", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ treatment + illness),
    tau = 1,
    hal_control = list(
      lambda = 1e-9,
      two_way = NULL,
      knots = list(time = c(0.25, 0.5, 0.75)),
      support = 0,
      standardize = FALSE,
      maxit = 1e6
    )
  )
  hal <- fit$hal_fits$death
  expect_s3_class(hal, "hal_fit")

  # The same likelihood by glm on the expanded rows.
  tl <- fit$tmp_long
  d <- tl[time <= final.time]
  d[, event := 1 * (time == time.obs & delta == 2)]
  d[, rt := time - tstart]
  d <- d[rt > 0]
  glm.fit <- glm(
    event ~ I(tstart >= 0.25) + I(tstart >= 0.5) + I(tstart >= 0.75) +
      I(treatment >= 1) + I(illness >= 1),
    offset = log(rt),
    family = poisson,
    data = d
  )
  expect_equal(
    unname(c(hal$intercept, hal$beta)),
    unname(coef(glm.fit)),
    tolerance = 1e-3
  )
})

test_that("HAL hazard increments are exp(lp) times the grid widths", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5)
  )
  tl <- fit$tmp_long
  at.risk <- tl$time <= tl$final.time
  lp <- .hal_lp(fit$hal_fits$death, tl)
  expect_equal(
    tl$P.death,
    exp(lp) * tl$dhazard.death,
    tolerance = 1e-12
  )
  expect_equal(tl$dhazard.death, tl$time - tl$tstart)
  # The illness is at risk only before it happens.
  expect_true(all(tl$P.illness[tl$illness >= 1] == 0))
  # The CV choice is recorded, and the hazards are finite.
  expect_true(is.finite(fit$hal_fits$death$lambda_cv))
  expect_true(all(is.finite(tl$P.death)))
})

test_that("HAL fits give estimates close to Cox and to the truth", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.illness.death(1000, seed = 11)
  fit.cox <- fit_initial(data, models = illness.death.models, tau = 1)
  fit.hal <- fit_initial(
    data,
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1)
  )
  for (alpha in c(1, 0.5)) {
    truth <- analytic.truth(alpha = alpha)
    cox <- tmle_estimate(fit.cox, risk(death), scale_intensity(illness = alpha))
    hal <- tmle_estimate(fit.hal, risk(death), scale_intensity(illness = alpha))
    est <- hal$estimate$estimate[1]
    se <- hal$estimate$se[1]
    expect_lt(abs(est - truth), 3.5 * se)
    expect_lt(abs(est - cox$estimate$estimate[1]), se)
    expect_lt(abs(se / cox$estimate$se[1] - 1), 0.25)
  }
})

test_that("HAL works with a treatment model and the arms", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(death = death ~ treatment + biomarker + illness),
    tau = 1,
    treatment_model = treatment ~ biomarker,
    hal_control = list(seed = 1, v_folds = 5)
  )
  for (a in 0:1) {
    est <- tmle_estimate(fit, risk(death), a = a)
    expect_true(is.finite(est$estimate$estimate[1]))
    expect_true(is.finite(est$estimate$se[1]))
  }
  # The treatment main effect is unpenalized by default.
  hal <- fit$hal_fits$death
  expect_true(any(grepl("^treatment", names(hal$beta)) & hal$beta != 0))
})

test_that("HAL chooses between the variants of a library by CV", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(
      seed = 1,
      v_folds = 5,
      library = list(
        coarse = list(cut_time = 3, cut_one_way = 3),
        fine = list(cut_time = 10, cut_one_way = 10),
        products = list(two_way = list(c("time", "biomarker")))
      )
    )
  )
  hal <- fit$hal_fits$death
  expect_length(hal$variant_cv_loss, 3)
  expect_equal(hal$variant, names(which.min(hal$variant_cv_loss)))
})

test_that("HAL settings can be given per process", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(
      seed = 1, v_folds = 5, events_per_time_knot = NULL,
      illness = list(cut_time = 2)
    )
  )
  expect_lte(length(fit$hal_fits$illness$knots$time), 2)
  expect_gt(length(fit$hal_fits$death$knots$time), 2)
})

test_that("HAL rejects what it does not support", {
  skip_if_not_installed("glmnet")
  expect_error(
    fit_initial(
      fixture.data(50),
      models = hal.models(death = death ~ biomarker + I(biomarker^2) + illness),
      tau = 1
    ),
    "plain covariate names"
  )
  expect_error(
    fit_initial(
      fixture.data(50),
      models = hal.models(),
      tau = 1,
      hal_control = list(censoring = list(cut_time = 2))
    ),
    "neither settings nor processes"
  )
  fit <- fit_initial(
    fixture.data(100),
    models = hal.models(illness.fit = "cox"),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3)
  )
  expect_error(as_sim_model(fit, fixture.data(100)), "hal")
})

# The state space reduced by the selected HAL basis.

recurrent.hal.models <- function() {
  list(
    relapse ~ biomarker,
    hazard_model(death ~ biomarker + relapse, fit = "hal"),
    censoring ~ biomarker
  )
}

test_that("HAL counts of a recurrent process are tracked up to the selected k", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.recurrent(150, seed = 1)
  fit <- fit_initial(
    data,
    models = recurrent.hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5)
  )
  hal <- fit$hal_fits$death
  # The basis is I(relapse >= k), k <= max_count.
  expect_true(all(hal$knots$relapse %in% 1:5))
  selected <- .hal_selected_knots(list(list(fit = hal)))$relapse
  cap <- max(c(1, selected))
  expect_equal(fit$processes$tracked[1], cap)
  expect_equal(fit$state_space$states$relapse, 0:cap)
  tl <- fit$tmp_long
  expect_equal(tl$state, pmin(tl$relapse, cap) + 1)
  # The predictions are the same at the capped counts.
  capped <- copy(tl)[, relapse := pmin(relapse, cap)]
  expect_equal(.hal_lp(hal, capped), .hal_lp(hal, tl))
})

test_that("the reduced state space gives the estimates of the full one", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.recurrent(150, seed = 1)
  fits <- lapply(c(TRUE, FALSE), function(reduce) {
    fit_initial(
      data,
      models = recurrent.hal.models(),
      tau = 1,
      hal_control = list(seed = 1, v_folds = 5, reduce_states = reduce)
    )
  })
  expect_equal(max(fits[[2]]$state_space$states$relapse), 5)
  expect_lte(
    nrow(fits[[1]]$state_space$states),
    nrow(fits[[2]]$state_space$states)
  )
  est <- vapply(fits, function(fit) {
    e <- tmle_estimate(fit, risk(death))
    c(e$estimate$estimate[1], e$estimate$se[1])
  }, numeric(2))
  expect_equal(est[, 1], est[, 2], tolerance = 1e-6)

  # event_time(illness) in an illness-death model.
  data <- fixture.data(200)
  models <- list(
    hazard_model(illness ~ biomarker, limit = 1),
    hazard_model(
      death ~ biomarker + illness + event_time(illness),
      fit = "hal"
    ),
    censoring ~ biomarker
  )
  fits <- lapply(c(TRUE, FALSE), function(reduce) {
    fit_initial(
      data,
      models = models,
      tau = 1,
      hal_control = list(seed = 1, v_folds = 5, reduce_states = reduce)
    )
  })
  full <- fits[[2]]$state_space$states$T.illness
  reduced <- fits[[1]]$state_space$states$T.illness
  hal <- fits[[1]]$hal_fits$death
  selected <- .hal_selected_knots(list(list(fit = hal)))$T.illness
  expect_true(all(reduced %in% c(0, selected)))
  expect_lte(length(unique(reduced)), length(unique(full)))
  est <- vapply(fits, function(fit) {
    e <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
    c(e$estimate$estimate[1], e$estimate$se[1])
  }, numeric(2))
  expect_equal(est[, 1], est[, 2], tolerance = 1e-6)
})

test_that("event_time() in a HAL model is the knot interval of the event", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  fit <- fit_initial(
    data,
    models = list(
      hazard_model(illness ~ biomarker, limit = 1),
      hazard_model(death ~ illness + event_time(illness), fit = "hal"),
      censoring ~ biomarker
    ),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, cut_tk = 4, reduce_states = FALSE)
  )
  tl <- fit$tmp_long
  # 0 before the illness, then the number of knots at or below its time.
  expect_true(all(tl$T.illness[tl$illness == 0] == 0))
  expect_true(all(tl$T.illness %in% 0:4))
  expect_true(any(tl$T.illness[tl$illness == 1] > 0))
  expect_true(all(fit$hal_fits$death$knots$T.illness %in% 1:4))
})

test_that("a HAL basis without selected counts or jump times shrinks the states", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  # A single large penalty: only the unpenalized time terms are non-zero.
  fit <- fit_initial(
    simulate.recurrent(150, seed = 1),
    models = recurrent.hal.models(),
    tau = 1,
    hal_control = list(lambda = 10, first_order = NULL, npenalize_vars = NULL)
  )
  expect_true(all(fit$hal_fits$death$beta[
    !grepl("^time", names(fit$hal_fits$death$beta))
  ] == 0))
  # Whether a relapse has happened is kept.
  expect_equal(fit$state_space$states$relapse, 0:1)

  fit <- fit_initial(
    fixture.data(200),
    models = list(
      hazard_model(illness ~ biomarker, limit = 1),
      hazard_model(death ~ illness + event_time(illness), fit = "hal"),
      censoring ~ biomarker
    ),
    tau = 1,
    hal_control = list(lambda = 10, first_order = NULL, npenalize_vars = NULL)
  )
  expect_equal(unique(fit$state_space$states$T.illness), 0)
  expect_true(is.finite(tmle_estimate(fit, risk(death))$estimate$estimate[1]))
})

test_that("drop lets HAL remove an irrelevant process, with a guard rail", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.recurrent(150, seed = 1)
  fits <- lapply(list(NULL, "relapse"), function(drop) {
    fit_initial(
      data,
      models = recurrent.hal.models(),
      tau = 1,
      hal_control = list(lambda = 10, drop = drop, first_order = NULL, npenalize_vars = NULL)
    )
  })
  # By default the has-happened state is kept; with drop it goes.
  expect_equal(fits[[1]]$state_space$states$relapse, 0:1)
  expect_length(fits[[1]]$hal_dropped, 0)
  expect_equal(fits[[2]]$hal_dropped, "relapse")
  expect_equal(unique(fits[[2]]$state_space$states$relapse), 0)
  est <- vapply(fits, function(fit) {
    tmle_estimate(fit, risk(death))$estimate$estimate[1]
  }, numeric(1))
  expect_equal(est[1], est[2], tolerance = 1e-6)
  expect_error(tmle_estimate(fits[[2]], risk(relapse)), "not tracked")
  expect_error(
    tmle_estimate(fits[[2]], risk(death), scale_intensity(relapse = 0.5)),
    "not tracked"
  )
  expect_error(
    fit_initial(
      data,
      models = recurrent.hal.models(),
      tau = 1,
      hal_control = list(lambda = 10, drop = "nonsense", first_order = NULL, npenalize_vars = NULL)
    ),
    "not processes"
  )
})

test_that("HAL has time products by default, and screens products if asked", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  fit <- fit_initial(
    data,
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5)
  )
  cols <- fit$hal_fits$death$columns
  expect_true(any(cols$var1 == "time" & cols$var2 %in% c("biomarker", "illness")))

  main <- fit_initial(
    data,
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, two_way = NULL)
  )$hal_fits$death
  screened <- fit_initial(
    data,
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, two_way = "all", screen_two_way = TRUE)
  )$hal_fits$death
  selected <- main$columns[main$beta != 0 & is.na(main$columns$var2)]
  products <- screened$columns[!is.na(screened$columns$var2)]
  in.selected <- function(v, k) {
    paste(v, k) %in% paste(selected$var1, selected$k1)
  }
  expect_true(all(in.selected(products$var1, products$k1)))
  expect_true(all(in.selected(products$var2, products$k2)))
})

test_that("HAL stops before a design matrix above max_gb", {
  skip_if_not_installed("glmnet")
  expect_error(
    fit_initial(
      fixture.data(100),
      models = hal.models(),
      tau = 1,
      hal_control = list(max_gb = 1e-9)
    ),
    "would need about"
  )
})

test_that("HAL works with a state variable and an event_order grid", {
  skip_if_not_installed("glmnet")
  # As in the LEADER-like simulation: a HAL covariate that is a state
  # variable, and event times rounded to a grid of cells.
  models <- function(fit) list(
    hazard_model(illness ~ biomarker + treatment, limit = 1, fit = fit),
    hazard_model(death ~ biomarker + sick, fit = fit),
    hazard_model(censoring ~ biomarker, fit = fit)
  )
  fits <- lapply(c(cox = "cox", hal = "hal"), function(fit) {
    fit_initial(
      illness_death,
      models = models(fit),
      tau = 1,
      state_variables = list(sick = state_variable(start = 0, illness = 1)),
      event_order = event_order("illness", "death", unit = 1 / 52),
      hal_control = list(seed = 1, two_way = "all")
    )
  })
  hal <- fits$hal$hal_fits$death
  expect_s3_class(hal, "hal_fit")
  expect_true("sick" %in% names(hal$knots))
  est <- vapply(fits, function(f) {
    tmle_estimate(f, risk(death), scale_intensity(illness = 0.5))$estimate$estimate[1]
  }, numeric(1))
  expect_true(all(is.finite(est)))
  expect_lt(abs(est[["hal"]] - est[["cox"]]), 0.03)
})

# Named presets of the library (after make.hal() of the old code).

test_that(".hal_resolve_library() turns preset names into settings", {
  lib <- .hal_resolve_library(c("low", "high"))
  expect_named(lib, c("low", "high"))
  expect_equal(lib$high$cut_one_way, 35)
  lib <- .hal_resolve_library(list("default", wide = list(two_way = "all"), list(cut_time = 5)))
  expect_named(lib, c("default", "wide", "3"))
  expect_equal(lib$default$two_way, "history")
  expect_equal(lib$wide$two_way, "all")
  expect_error(.hal_resolve_library("huge"), "Unknown HAL preset")
  expect_null(.hal_resolve_library(NULL))
})

test_that("two_way = \"history\" pairs time with history and treatment, and baseline pairs", {
  vars <- c("time", "trt", "relapse", "x", "z")
  kinds <- c(time = "time", trt = "treatment", relapse = "history", x = "baseline", z = "baseline")
  pairs <- .hal_pairs("history", vars, "death", kinds)
  expect_setequal(
    vapply(pairs, paste, character(1), collapse = ":"),
    c("time:trt", "time:relapse", "x:z")
  )
})

test_that("a library of presets is chosen by cross-validation", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, library = c("low", "medium", "high"))
  )
  hal <- fit$hal_fits$death
  expect_true(hal$variant %in% c("low", "medium", "high"))
  expect_named(hal$variant_cv_loss, c("low", "medium", "high"))
  expect_equal(unname(hal$variant_cv_loss[hal$variant]), min(hal$variant_cv_loss))
  est <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
  expect_true(is.finite(est$estimate$estimate[1]))
})

test_that("presets with other max_count: counts are tracked for the largest", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.recurrent(150, seed = 1)
  # "baseline": no basis from the counts, but the count stays in the data.
  fit <- fit_initial(
    data,
    models = recurrent.hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, library = "baseline")
  )
  expect_null(fit$hal_fits$death$knots$relapse)
  expect_true(is.finite(
    tmle_estimate(fit, risk(death), scale_intensity(relapse = 0.5))$estimate$estimate[1]
  ))
  # "baseline" and "high" (counts up to 10): HAL can use I(relapse >= k)
  # beyond the default max_count of 5 if the data have such counts.
  fit2 <- fit_initial(
    data,
    models = recurrent.hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, library = c("baseline", "high"))
  )
  expect_true(fit2$hal_fits$death$variant %in% c("baseline", "high"))
  if (fit2$hal_fits$death$variant == "high") {
    expect_true(all(fit2$hal_fits$death$knots$relapse %in% 1:10))
  }
})

test_that("rare processes get at most one time knot per events_per_time_knot events", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(150)
  deaths <- sum(data$event == "death" & data$time <= 1)
  fit <- fit_initial(data, models = hal.models(), tau = 1,
                     hal_control = list(seed = 1, v_folds = 5, events_per_time_knot = 25))
  expect_lte(length(fit$hal_fits$death$knots$time), max(1, floor(deaths / 25)))
  # NULL: cut_time knots, whatever the number of events.
  fit <- fit_initial(data, models = hal.models(), tau = 1,
                     hal_control = list(seed = 1, v_folds = 5, events_per_time_knot = NULL,
                                        cut_time = 6))
  expect_gt(length(fit$hal_fits$death$knots$time), max(1, floor(deaths / 25)))
})

test_that("penalty = \"none\" is the Poisson MLE of the basis and the linear terms", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    illness_death,
    models = hal.models(
      illness.fit = "cox",
      death = death ~ treatment + biomarker + illness
    ),
    tau = 1,
    hal_control = list(
      penalty = "none",
      linear = "biomarker",
      two_way = NULL,
      knots = list(time = c(0.25, 0.5, 0.75)),
      support = 0,
      v_folds = 3,
      seed = 1
    )
  )
  hal <- fit$hal_fits$death
  expect_s3_class(hal, "hal_fit")
  expect_identical(names(hal$beta_linear), "biomarker")
  expect_true(hal$converged)
  expect_true(is.finite(hal$cv_loss))
  # No knots of the linear variable.
  expect_null(hal$knots$biomarker)

  # The same likelihood by glm on the expanded rows.
  tl <- fit$tmp_long
  d <- tl[time <= final.time]
  d[, event := 1 * (time == time.obs & delta == 2)]
  d[, rt := time - tstart]
  d <- d[rt > 0]
  glm.fit <- glm(
    event ~ I(tstart >= 0.25) + I(tstart >= 0.5) + I(tstart >= 0.75) +
      I(treatment >= 1) + I(illness >= 1) + biomarker,
    offset = log(rt),
    family = poisson,
    data = d
  )
  expect_equal(
    unname(c(hal$intercept, hal$beta, hal$beta_linear)),
    unname(coef(glm.fit)),
    tolerance = 1e-6
  )
  # The hazard increments carry the linear term.
  expect_equal(
    tl$P.death,
    exp(.hal_lp(hal, tl)) * tl$dhazard.death,
    tolerance = 1e-12
  )
})

test_that("penalty = \"none\" with the true terms gives estimates close to Cox", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  skip_if_not_installed("simevent")
  data <- simulate.illness.death(1000, seed = 11)
  fit.cox <- fit_initial(data, models = illness.death.models, tau = 1)
  fit.glm <- fit_initial(
    data,
    models = list(
      hazard_model(illness ~ biomarker, limit = 1, fit = "hal"),
      hazard_model(death ~ biomarker + illness, fit = "hal"),
      censoring ~ biomarker
    ),
    tau = 1,
    hal_control = list(penalty = "none", linear = "biomarker", two_way = NULL, seed = 1)
  )
  expect_lt(
    abs(fit.glm$hal_fits$death$beta_linear[["biomarker"]] -
      coef(fit.cox$cox_fits$death)[["biomarker"]]),
    0.15
  )
  for (alpha in c(1, 0.5)) {
    cox <- tmle_estimate(fit.cox, risk(death), scale_intensity(illness = alpha))
    glm <- tmle_estimate(fit.glm, risk(death), scale_intensity(illness = alpha))
    se <- cox$estimate$se[1]
    expect_lt(abs(glm$initial_estimate[1] - cox$initial_estimate[1]), 0.5 * se)
    expect_lt(abs(glm$estimate$estimate[1] - cox$estimate$estimate[1]), 0.5 * se)
  }
})

test_that("a library can mix unpenalized and penalized variants", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(
      seed = 1,
      v_folds = 3,
      library = list(
        glm = list(penalty = "none", linear = "biomarker", two_way = NULL, cut_time = 3),
        hal = list()
      )
    )
  )
  hf <- fit$hal_fits$death
  expect_true(hf$variant %in% c("glm", "hal"))
  expect_true(all(is.finite(hf$variant_cv_loss)))
  expect_true(all(is.finite(fit$tmp_long$P.death)))
})

test_that("first_order: first-order splines of a baseline covariate (the Poisson MLE, and lp)", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    illness_death,
    models = hal.models(
      illness.fit = "cox",
      death = death ~ treatment + biomarker + illness
    ),
    tau = 1,
    hal_control = list(
      penalty = "none",
      first_order = "biomarker",
      cut_one_way = 3,
      two_way = NULL,
      knots = list(time = c(0.25, 0.5, 0.75)),
      support = 0,
      v_folds = 3,
      seed = 1
    )
  )
  hal <- fit$hal_fits$death
  expect_identical(names(hal$beta_linear), "biomarker")
  expect_null(hal$knots$biomarker)
  expect_true(nrow(hal$hinges) >= 1)
  expect_identical(unique(hal$hinges$var), "biomarker")
  expect_length(hal$beta_hinge, nrow(hal$hinges))

  # The same likelihood by glm, with the hinges (biomarker - k)+.
  tl <- fit$tmp_long
  d <- tl[time <= final.time]
  d[, event := 1 * (time == time.obs & delta == 2)]
  d[, rt := time - tstart]
  d <- d[rt > 0]
  H <- sapply(hal$hinges$knot, function(k) pmax(d$biomarker - k, 0))
  glm.fit <- glm(
    d$event ~ I(d$tstart >= 0.25) + I(d$tstart >= 0.5) + I(d$tstart >= 0.75) +
      I(d$treatment >= 1) + I(d$illness >= 1) + d$biomarker + H,
    offset = log(d$rt),
    family = poisson
  )
  expect_equal(
    unname(c(hal$intercept, hal$beta, hal$beta_linear, hal$beta_hinge)),
    unname(coef(glm.fit)),
    tolerance = 1e-6
  )
  # The hazard increments carry the splines.
  expect_equal(
    tl$P.death,
    exp(.hal_lp(hal, tl)) * tl$dhazard.death,
    tolerance = 1e-12
  )
  # Penalized, and in a library, it runs.
  fit2 <- fit_initial(
    fixture.data(150),
    models = hal.models(),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 3, library = list(
      fo = list(first_order = "biomarker"), hal = list()))
  )
  expect_true(fit2$hal_fits$death$variant %in% c("fo", "hal"))
  expect_true(all(is.finite(fit2$tmp_long$P.death)))
  expect_error(
    fit_initial(
      fixture.data(100),
      models = hal.models(),
      tau = 1,
      hal_control = list(first_order = "illness")
    ),
    "baseline covariates"
  )
})

test_that("linear and penalty are checked", {
  skip_if_not_installed("glmnet")
  expect_error(
    fit_initial(
      fixture.data(100),
      models = hal.models(),
      tau = 1,
      hal_control = list(linear = "illness")
    ),
    "baseline covariates"
  )
  expect_error(
    fit_initial(
      fixture.data(100),
      models = hal.models(),
      tau = 1,
      hal_control = list(penalty = "ridge")
    ),
    "must be"
  )
})

test_that("relax_states frees the selected state terms and chooses lambda again", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ biomarker + illness),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5, relax_states = TRUE)
  )
  hal <- fit$hal_fits$death
  expect_false(is.null(hal$relaxed))
  expect_true("illness>=1" %in% hal$relaxed$free)
  expect_true(hal$beta[["illness>=1"]] != 0)
  expect_true(is.finite(hal$cv_loss))
  expect_true(all(is.finite(fit$tmp_long$P.death)))
  # Without the option: no second stage.
  plain <- fit_initial(
    illness_death,
    models = hal.models(illness.fit = "cox", death = death ~ biomarker + illness),
    tau = 1,
    hal_control = list(seed = 1, v_folds = 5)
  )
  expect_null(plain$hal_fits$death$relaxed)
})

test_that("library variants can use subsets of the terms, also event_time() terms", {
  skip_if_not_installed("glmnet")
  models <- hal.models(
    illness.fit = "cox",
    death = death ~ biomarker + illness + I(event_time(illness, 1) > 0.5)
  )
  glm <- list(penalty = "none", linear = "biomarker", two_way = NULL)
  fit <- fit_initial(
    illness_death,
    models = models,
    tau = 1,
    hal_control = list(
      seed = 1,
      v_folds = 3,
      library = list(
        glm.small = c(glm, list(terms = list(death = ~ biomarker))),
        glm.time = c(glm, list(terms = list(death = ~ biomarker + illness +
          I(event_time(illness, 1) > 0.5)))),
        hal = list()
      )
    ),
    verbose = FALSE
  )
  hal <- fit$hal_fits$death
  losses <- hal$variant_cv_loss
  expect_named(losses, c("glm.small", "glm.time", "hal"))
  expect_true(all(is.finite(losses)))
  expect_identical(hal$variant, names(losses)[which.min(losses)])

  # Each variant on its own: its variables.
  one <- function(terms) {
    fit_initial(
      illness_death,
      models = models,
      tau = 1,
      hal_control = c(glm, list(seed = 1, v_folds = 3, terms = terms))
    )$hal_fits$death
  }
  small <- one(list(death = ~ biomarker))
  expect_identical(small$vars, "biomarker")
  timed <- one(~ biomarker + I(event_time(illness, 1) > 0.5))
  expect_true(any(grepl("^T\\.illness", timed$vars)))
  expect_false("illness" %in% timed$vars)

  expect_error(
    fit_initial(
      illness_death,
      models = models,
      tau = 1,
      hal_control = list(terms = list(death = ~ age))
    ),
    "no model has"
  )
})
