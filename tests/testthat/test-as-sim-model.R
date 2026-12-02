test_that("as_sim_model() takes types and limits from the fit", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  fit <- fixture.fit(80)
  model <- as_sim_model(fit, fixture.data(80))

  expect_named(model$processes, c("illness", "death", "censoring"))
  expect_equal(model$processes$illness$type, "transient")
  expect_equal(model$processes$illness$limit, 1)
  expect_equal(model$processes$death$type, "terminal")
  expect_equal(model$processes$censoring$type, "censoring")

  simulated <- simevent::simulate_events(model, n = 50, seed = 1)
  expect_true(all(table(simulated$id[simulated$event == "illness"]) == 1))
})

test_that("as_sim_model() gives a one-jump process without a limit limit 1", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  models <- illness.death.models
  models[[1]] <- illness ~ biomarker
  fit <- fit_initial(fixture.data(80), models = models, tau = 1)

  expect_equal(fit$processes$type[fit$processes$name == "illness"], "one_jump")
  model <- as_sim_model(fit, fixture.data(80))
  expect_equal(model$processes$illness$limit, 1)
})

test_that("as_sim_model() simulates the effects of a recurrent process", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  fit <- recurrent.fit(n = 80, track = 2)
  model <- as_sim_model(fit, simulate.recurrent(80, 1))

  expect_equal(model$processes$relapse$limit, Inf)
  froms <- vapply(
    Filter(function(effect) effect$to == "death", model$effects),
    `[[`,
    character(1),
    "from"
  )
  expect_setequal(
    froms,
    c("biomarker", "I(pmin(relapse, 2) == 1)", "I(pmin(relapse, 2) == 2)")
  )
  expect_s3_class(
    simevent::simulate_events(model, n = 50, seed = 1),
    "data.table"
  )
})

test_that("as_sim_model() rejects what simevent can't simulate", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  data <- fixture.data(40)

  at_risk <- illness.death.models
  at_risk[[2]] <- hazard_model(
    death ~ biomarker + illness,
    at_risk = ~ illness == 1
  )
  expect_error(
    as_sim_model(fit_initial(data, models = at_risk, tau = 1), data),
    "`at_risk` condition.*death"
  )

  timed <- fit_initial(
    data,
    models = list(
      hazard_model(illness ~ biomarker, limit = 1),
      death ~ biomarker + illness + I(event_time(illness) > 0.5),
      censoring ~ biomarker
    ),
    tau = 1
  )
  expect_error(
    as_sim_model(timed, data),
    "event_time() covariates",
    fixed = TRUE
  )
})

# n counts the relapses up to 2, and high is whether the biomarker is
# positive until the first relapse, and 1 after it.
state.variable.fit <- function(data) {
  fit_initial(
    data,
    models = list(
      relapse ~ biomarker + high,
      death ~ biomarker + n + high,
      censoring ~ biomarker
    ),
    tau = 1,
    state_variables = list(
      n = state_variable(start = 0, relapse = \(s) pmin(s + 1, 2)),
      high = state_variable(start = ~ I(biomarker > 0), relapse = 1)
    )
  )
}

test_that("as_sim_model() simulates state variables as marks", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  data <- simulate.recurrent(200, 1)
  fit <- state.variable.fit(data)
  model <- as_sim_model(fit, data)

  expect_s3_class(model$covariates$n, "sim_mark")
  expect_s3_class(model$covariates$high, "sim_mark")
  froms <- vapply(
    Filter(function(effect) effect$to == "death", model$effects),
    `[[`,
    character(1),
    "from"
  )
  expect_setequal(froms, c("biomarker", "n", "high"))

  simulated <- simevent::simulate_events(model, n = 200, seed = 2)
  expect_equal(simulated$n, pmin(simulated$relapse, 2))
  expect_equal(
    simulated$high,
    ifelse(simulated$relapse >= 1, 1, as.numeric(simulated$biomarker > 0))
  )

  # The simulated data, with its mark columns, can be fitted as is.
  simulated$event[simulated$event == "max_cens"] <- "censoring"
  refit <- state.variable.fit(simulated)
  expect_equal(
    refit$tmp_long$n,
    pmin(refit$tmp_long$relapse, 2)
  )
})

test_that("as_sim_model() recovers the effects of state variables", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  skip_on_cran()
  data <- simulate.recurrent(300, 1)
  fit <- state.variable.fit(data)
  model <- as_sim_model(fit, data)
  simulated <- simevent::simulate_events(model, n = 5000, seed = 3)
  simulated$event[simulated$event == "max_cens"] <- "censoring"
  refit <- state.variable.fit(simulated)

  for (process in c("relapse", "death")) {
    original <- coef(fit$cox_fits[[process]])
    recovered <- coef(refit$cox_fits[[process]])
    se <- sqrt(diag(vcov(refit$cox_fits[[process]])))
    expect_true(all(abs(recovered - original) < 4 * se))
  }
})

test_that("as_sim_model() rejects a state variable set only at the end", {
  skip_if_not_installed("simevent", minimum_version = "0.1.1.9002")
  data <- fixture.data(60)
  fit <- fit_initial(
    data,
    models = illness.death.models,
    tau = 1,
    state_variables = list(dead = state_variable(start = 0, death = 1))
  )
  expect_error(as_sim_model(fit, data), "only has rules for processes")
})
