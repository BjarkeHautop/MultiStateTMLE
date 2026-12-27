# Years lost with block_size = 1 (the default) come from one backward
# recursion (years_lost_recursion() in .q_clever_columns()). It must give
# the same numbers as the blocks of .years_lost_columns() with one row per
# block, which options(MultiStateTMLE.years_lost_blocks = TRUE) still gives.

# The TMLE of `target` with the recursion and with blocks of one row agree to
# rounding: estimate, SE, EIC, initial estimate, iterations.
expect_yl_same <- function(fit, target, intervention = NULL, control = list(), a = NULL,
                           tol = 1e-9) {
  ctl <- utils::modifyList(list(block_size = 1), control)
  e0 <- withr::with_options(
    list(MultiStateTMLE.years_lost_blocks = TRUE),
    tmle_estimate(fit, target, intervention, a = a, control = ctl)
  )
  e1 <- withr::with_options(
    list(MultiStateTMLE.years_lost_blocks = FALSE),
    tmle_estimate(fit, target, intervention, a = a, control = ctl)
  )
  expect_equal(e1$estimate$estimate, e0$estimate$estimate, tolerance = tol)
  expect_equal(e1$estimate$se, e0$estimate$se, tolerance = tol)
  expect_equal(unlist(e1$eic), unlist(e0$eic), tolerance = tol)
  expect_equal(e1$initial_estimate, e0$initial_estimate, tolerance = tol)
  expect_equal(unname(e1$checks$iter), unname(e0$checks$iter))
  invisible(list(blocks = e0, recursion = e1))
}

test_that("years lost: the recursion gives the blocks of one row, in .q_clever_columns()", {
  # Two states (illness 0 and 1, a jump from 1 to 2), death terminal, rows of
  # three ids of different lengths, the target in every state and only in
  # state 1, with tau after the last row.
  states <- data.table::data.table(state = c(1L, 2L), illness = c(0, 1))
  space <- list(states = states, jumps = list(illness = c(2L, 2L)))
  dt <- data.table::data.table(
    id = c(1, 1, 1, 2, 2, 3, 3, 3, 3),
    time = c(0, 0.2, 0.5, 0, 0.4, 0, 0.1, 0.3, 0.6),
    at.risk = c(1, 1, 1, 1, 0, 1, 1, 1, 1),
    state = c(1L, 1L, 2L, 1L, 1L, 1L, 2L, 2L, 2L)
  )
  set.seed(1)
  hazards <- list(
    illness = cbind(runif(9, 0.05, 0.3), 0),
    death = cbind(runif(9, 0.02, 0.2), runif(9, 0.1, 0.4))
  )
  types <- list(illness = "one_jump", death = "terminal")
  both <- function(...) {
    args <- list(dt = dt, hazards = hazards, space = space, process_types = types,
                 get_years_lost = TRUE, years_lost_block_size = 1, years_lost_tau = 1, ...)
    list(
      blocks = withr::with_options(list(MultiStateTMLE.years_lost_blocks = TRUE),
                                   do.call(.q_clever_columns, args)),
      recursion = do.call(.q_clever_columns, args)
    )
  }
  for (case in list(
    list(parameter = "death"),
    list(parameter = "death", target_only = c(1, 0)),
    list(parameter = "illness")
  )) {
    r <- do.call(both, c(case, list(clever_by_state = TRUE, return_Q = TRUE)))
    for (nm in names(r$blocks)) {
      expect_equal(r$recursion[[nm]], r$blocks[[nm]], tolerance = 1e-12,
                   label = paste(case$parameter, nm))
    }
    expect_setequal(names(r$recursion), names(r$blocks))
  }
})

test_that("years lost: the recursion gives the blocks of one row (Cox fit)", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = 0.5))
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = 2), control = list(min_iter = 2))
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = 0))
  expect_yl_same(fit, years_lost(death), NULL)
  expect_yl_same(fit, years_lost(illness), scale_intensity(illness = 0.5))
  expect_yl_same(fit, years_lost(death, when = ~ illness == 0), scale_intensity(illness = 0.5))
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = ~ 0.5 + 0.5 * time))
})

test_that("years lost: the recursion gives the blocks of one row with targeting by state, lazy or not", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  for (lazy in c(FALSE, TRUE)) {
    expect_yl_same(fit, years_lost(death), scale_intensity(illness = 0.5),
                   control = list(target_by_state = TRUE, lazy_by_state = lazy, min_iter = 2))
    expect_yl_same(fit, years_lost(illness), scale_intensity(illness = 2),
                   control = list(target_by_state = TRUE, lazy_by_state = lazy, min_iter = 2))
  }
})

test_that("years lost: the recursion gives the blocks of one row in rate() and calibrate()", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_yl_same(fit, rate(illness), scale_intensity(illness = 0.7))
  expect_yl_same(fit, risk(death), calibrate(rate(illness), relative_change(0.8)))
  expect_yl_same(fit, years_lost(death), calibrate(risk(illness), relative_change(0.8)))
})

test_that("years lost: the recursion gives the blocks of one row with a HAL fit and event-time states", {
  skip_if_not_installed("glmnet")
  models <- list(
    hazard_model(illness ~ biomarker, limit = 1, fit = "hal"),
    hazard_model(death ~ biomarker + illness + event_time(illness), fit = "hal"),
    censoring ~ biomarker
  )
  fit <- fit_initial(fixture.data(200), models = models, tau = 1,
                     hal_control = list(seed = 1, v_folds = 3, cut_tk = 3))
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = 0.5), control = list(min_iter = 2))
  expect_yl_same(fit, years_lost(death), scale_intensity(illness = 0.5),
                 control = list(target_by_state = TRUE, min_iter = 2))
})

test_that("years lost: the recursion gives the blocks of one row for a recurrent process", {
  skip_if_not_installed("simevent")
  fit <- recurrent.fit(150, seed = 1)
  expect_yl_same(fit, years_lost(death), scale_intensity(relapse = 0.5))
})

test_that("years lost: block_size = 1 is the default, and other block sizes still use blocks", {
  expect_equal(MultiStateTMLE:::.tmle_control_defaults$block_size, 1)
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  iv <- scale_intensity(illness = 0.5)
  exact <- tmle_estimate(fit, years_lost(death), iv)
  b10 <- tmle_estimate(fit, years_lost(death), iv, control = list(block_size = 10))
  # the blocks approximate the integral: close to, not equal to, the exact one
  expect_lt(abs(b10$estimate$estimate - exact$estimate$estimate), 0.5 * exact$estimate$se)
})
