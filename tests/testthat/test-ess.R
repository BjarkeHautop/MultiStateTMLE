test_that(".effective_sample() takes each id's weight at its last row up to final.time", {
  tmp.long <- data.table::data.table(
    id = c(1, 1, 1, 2, 2, 3, 3, 3),
    time = c(0, 0.5, 1, 0, 0.4, 0, 0.3, 0.9),
    final.time = c(0.5, 0.5, 0.5, 0.4, 0.4, 1, 1, 1),
    clever.weight.alpha = c(1, 2, 99, 1, 0, 1, 1.5, 3),
    A0.obs = c(1, 1, 1, 0, 0, 1, 1, 1)
  )
  # Final weights: id 1 -> 2 (the row at 1 is after final.time), id 2 -> 0,
  # id 3 -> 3.
  w <- c(2, 0, 3)
  all <- MultiStateTMLE:::.effective_sample(tmp.long, NULL)
  expect_equal(
    all,
    c(n = 3, fraction = mean(w)^2 / mean(w^2), mean_weight = mean(w))
  )
  # In arm 1: ids 1 and 3.
  w1 <- c(2, 3)
  expect_equal(
    MultiStateTMLE:::.effective_sample(tmp.long, 1),
    c(n = 2, fraction = mean(w1)^2 / mean(w1^2), mean_weight = mean(w1))
  )
})

test_that("tmle_estimate() reports ess: 1 without an intervention, below 1 with one", {
  fit <- fixture.fit(100)
  n <- length(unique(fixture.data(100)$id))

  none <- tmle_estimate(fit, risk(death))
  expect_named(none$checks$ess, c("n", "fraction", "mean_weight"))
  expect_equal(unname(none$checks$ess), c(n, 1, 1))
  expect_equal(
    unname(tmle_estimate(fit, risk(death), scale_intensity(illness = 1))$checks$ess),
    c(n, 1, 1)
  )

  for (alpha in c(0, 0.5, 2)) {
    e <- tmle_estimate(fit, risk(death), scale_intensity(illness = alpha))$checks$ess
    expect_equal(e[["n"]], n)
    expect_gt(e[["fraction"]], 0)
    expect_lt(e[["fraction"]], 1)
    # The likelihood ratio has mean about 1.
    expect_gt(e[["mean_weight"]], 0.5)
    expect_lt(e[["mean_weight"]], 1.5)
  }
  # Removing the illness altogether loses more support than halving it.
  expect_lt(
    tmle_estimate(fit, risk(death), scale_intensity(illness = 0))$checks$ess[["fraction"]],
    tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))$checks$ess[["fraction"]]
  )
})

test_that("ess is counted within arm a", {
  fit <- fit_initial(
    fixture.data(100),
    models = illness.death.models,
    tau = 1,
    treatment_model = treatment ~ biomarker,
    arms = 0:1
  )
  d <- fixture.data(100)
  n.arm <- vapply(0:1, function(a) length(unique(d$id[d$treatment == a])), numeric(1))

  for (a in 0:1) {
    e <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5), a = a)$checks$ess
    expect_equal(e[["n"]], n.arm[a + 1])
    expect_gt(e[["fraction"]], 0)
    expect_lte(e[["fraction"]], 1)
  }
  expect_equal(unname(tmle_estimate(fit, risk(death), a = 1)$checks$ess[c("n", "fraction")]),
               c(n.arm[2], 1))
})

test_that("calibrated fits report the ess at the calibrated factor", {
  fit <- fixture.fit(100)
  cal <- tmle_estimate(fit, risk(death), calibrate(risk(illness), relative_change(0.8)))
  alpha_hat <- cal$calibration$estimate[1]
  expect_equal(
    cal$checks$ess,
    tmle_estimate(fit, risk(death), scale_intensity(illness = alpha_hat))$checks$ess
  )
})
