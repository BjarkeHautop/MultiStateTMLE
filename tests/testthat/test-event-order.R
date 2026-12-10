test_that("event_order() checks its blocks", {
  expect_s3_class(event_order("a", c("b", "c")), "event_order")
  expect_error(event_order(), "at least one block")
  expect_error(event_order("a", c("a", "b")), "one block only")
  expect_error(event_order("a", unit = -1))
  expect_output(print(event_order("a", "b", unit = 1)), "1. a")
})

# Toy data on a day grid (time in days): individual 1 has loss of control
# and a treatment start on day 10, recorded start first; individual 2 has a
# start and death on day 20; individual 3 has no ties.
toy_ties <- function() {
  data.frame(
    id = c(1, 1, 1, 2, 2, 3, 3, 3),
    time = c(9.5, 9.6, 30.2, 19.3, 19.4, 5.5, 8.1, 40),
    event = c(
      "start", "poor", "censoring",
      "start", "death",
      "poor", "start", "censoring"
    ),
    x = 0
  )
}

test_that(".apply_event_order() orders and rounds events within a cell", {
  order <- event_order("poor", "death", "start", unit = 1)
  out <- .apply_event_order(
    toy_ties(),
    order,
    processes = c("poor", "start", "death", "censoring"),
    censoring = "censoring"
  )
  d <- as.data.table(out$data)
  # Individual 1: loss of control before the start, both in day 10.
  expect_equal(as.character(d[id == 1, event]), c("poor", "start", "censoring"))
  expect_equal(d[id == 1, time], c(9.25, 9.75, 31))
  # Individual 2: death first, the start on the same day dropped.
  expect_equal(as.character(d[id == 2, event]), "death")
  expect_equal(out$ties$dropped$event, "start")
  # Individual 3: only rounded up to the end of the day, by block.
  expect_equal(d[id == 3, time], c(5.25, 8.75, 40))
  # The pairs, in the order of data, and whether they were reordered.
  expect_setequal(
    paste(out$ties$pairs$first, out$ties$pairs$second, out$ties$pairs$reordered),
    c("start poor TRUE", "start death TRUE")
  )
})

test_that("without unit, only events at the same time are separated", {
  dt <- data.frame(
    id = c(1, 1, 1, 2, 2),
    time = c(1, 1, 3, 2, 4),
    event = c("start", "poor", "censoring", "poor", "censoring")
  )
  out <- .apply_event_order(
    dt,
    event_order("poor", "start"),
    processes = c("poor", "start", "censoring"),
    censoring = "censoring"
  )
  d <- as.data.table(out$data)
  expect_equal(as.character(d[id == 1, event]), c("poor", "start", "censoring"))
  # Smallest gap between distinct times is 1, so cells of width 0.5 and
  # three blocks: poor at 1 - 2/3 * 0.5, start at 1 - 1/3 * 0.5.
  expect_equal(d[id == 1, time], c(1 - 1 / 3, 1 - 1 / 6, 3))
  # The order of distinct times is kept.
  expect_equal(order(d$time[d$id == 2]), 1:2)
  expect_true(all(d[id == 2, time] > 1.5))
})

test_that(".apply_event_order() needs every process in a block", {
  expect_error(
    .apply_event_order(
      toy_ties(),
      event_order("poor", "start"),
      processes = c("poor", "start", "death", "censoring"),
      censoring = "censoring"
    ),
    "death is in none"
  )
  expect_error(
    .apply_event_order(
      toy_ties(),
      event_order("poor", "start", "death", "relapse"),
      processes = c("poor", "start", "death", "censoring"),
      censoring = "censoring"
    ),
    "without a model"
  )
})

test_that("fit_initial() refuses ties without event_order, and fits with it", {
  skip_if_not_installed("simevent")
  model <- simevent::sim_model(
    L0 = simevent::sim_covariate(function(N) rnorm(N)),
    poor = simevent::sim_process("transient", eta = 0.4, nu = 1, limit = 1),
    start = simevent::sim_process("transient", eta = 0.05, nu = 1, limit = 1),
    death = simevent::sim_process("terminal", eta = 0.1, nu = 1),
    censoring = simevent::sim_process("censoring", eta = 0.1, nu = 1),
    effects = list(
      simevent::sim_effect(start ~ poor, coef = 3),
      simevent::sim_effect(death ~ L0 + poor + start, coef = c(0.3, 0.5, -0.5))
    )
  )
  dt <- simevent::simulate_events(model, n = 300, seed = 3, max_cens = 4)
  dt[, event := as.character(event)]
  dt[event == "max_cens", event := "censoring"]
  # Visits every quarter year: many loss-of-control and starts share a time.
  coarse <- data.table::copy(dt)[, time := ceiling(time / 0.25) * 0.25]
  models <- list(
    hazard_model(poor ~ L0, limit = 1),
    hazard_model(start ~ poor, limit = 1),
    death ~ L0 + poor + start,
    censoring ~ L0
  )
  expect_error(
    fit_initial(coarse, models = models, tau = 3),
    "same time"
  )
  fit <- fit_initial(
    coarse,
    models = models,
    tau = 3,
    event_order = event_order("poor", "death", "start")
  )
  expect_true(sum(fit$ties$pairs$N) > 0)
  expect_output(print(fit), "Order of events")
  # A start at the visit where loss of control is recorded is in poor
  # control: the effect of poor on start is clearly positive.
  expect_gt(stats::coef(fit$cox_fits$start)[["poor"]], 1.5)
  est <- tmle_estimate(fit, risk(death))
  expect_true(is.finite(est$estimate$estimate[1]))
  # With the order unit = 0.25 rounds the original data to the same grid
  # and gives the same fit.
  fit2 <- fit_initial(
    dt,
    models = models,
    tau = 3,
    event_order = event_order("poor", "death", "start", unit = 0.25)
  )
  expect_equal(
    stats::coef(fit2$cox_fits$start),
    stats::coef(fit$cox_fits$start)
  )
})

test_that("data without ties fit as before when no event_order is given", {
  fit <- fit_initial(
    illness_death,
    models = list(
      hazard_model(illness ~ biomarker + treatment, limit = 1),
      death ~ biomarker + treatment + illness,
      censoring ~ biomarker
    ),
    tau = 1
  )
  expect_null(fit$ties)
})

test_that("with unit, no event crosses tau", {
  # Cells of width 1 and tau = 2.5: the cell (2, 3] is split at 2.5.
  dt <- data.frame(
    id = c(1, 1, 2, 2, 3),
    time = c(2.2, 2.4, 2.7, 2.9, 2.5),
    event = c("poor", "death", "poor", "death", "death")
  )
  out <- .apply_event_order(
    dt,
    event_order("poor", "death", unit = 1),
    processes = c("poor", "death", "censoring"),
    censoring = "censoring",
    tau = 2.5
  )
  d <- as.data.table(out$data)
  # Before tau: in (2, 2.5], blocks at 2.5 - (3 - k) / 3 * 0.5.
  expect_equal(d[id == 1, time], c(2.5 - 2 / 3 * 0.5, 2.5 - 1 / 3 * 0.5))
  expect_true(all(d[id %in% c(1, 3), time] <= 2.5))
  # After tau: in (2.5, 3], never moved to before tau.
  expect_true(all(d[id == 2, time] > 2.5))
  expect_equal(d[id == 2, time], c(3 - 2 / 3 * 0.5, 3 - 1 / 3 * 0.5))
  # Without tau, the death of individual 2 at 2.7 would fall before 2.5.
  out0 <- .apply_event_order(
    dt,
    event_order("poor", "death", unit = 1),
    processes = c("poor", "death", "censoring"),
    censoring = "censoring"
  )
  expect_true(any(as.data.table(out0$data)[id == 2, time] < 2.5))
})
