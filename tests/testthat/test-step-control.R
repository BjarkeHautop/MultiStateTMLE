## control$step_control: damping of the default targeting step when the mean
## of the efficient influence curve grows, and checks$unstable.

test_that("step_control: the same estimates as without it when the steps converge", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  for (alpha in c(0, 0.5, 2)) {
    on <- tmle_estimate(fit, risk(death), scale_intensity(illness = alpha))
    off <- tmle_estimate(fit, risk(death), scale_intensity(illness = alpha),
                         control = list(step_control = FALSE))
    expect_false(any(on$checks$unstable))
    expect_false(any(off$checks$unstable))
    expect_equal(on$estimate$estimate, off$estimate$estimate)
    expect_equal(on$checks$iter, off$checks$iter)
  }
})

test_that("step_control: the checks of combined targets and of calibrate() carry unstable", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  both <- tmle_estimate(fit, risk(death, illness), scale_intensity(illness = 0.5))
  expect_named(both$checks$unstable, c("death", "illness"))
  expect_false(any(both$checks$unstable))
  cal <- tmle_estimate(fit, risk(death), calibrate(risk(illness), relative_change(0.8)))
  expect_false(any(cal$checks$unstable))
})

test_that("step_control: a fit marked unstable has fallen back by state", {
  # The oscillation itself is not reproduced here (it was found in HAL fits
  # of LEADER-like trials, scripts diag-leader-cal*.R); this checks that an
  # unstable default step is never returned as it is.
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  for (alpha in c(0.05, 0.2, 5)) {
    e <- tmle_estimate(fit, risk(death), scale_intensity(illness = alpha))
    expect_true(is.logical(e$checks$unstable))
    if (isTRUE(any(e$checks$unstable))) {
      expect_false(is.null(e$checks$fallback))
    }
  }
})
