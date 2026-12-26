# control$lazy_by_state applies the targeting steps by state to the hazards
# where the recursion reads them. It must give the same numbers as building
# the state-specific clever covariates and new hazard matrices.

lazy.models.hal <- list(
  hazard_model(illness ~ biomarker, limit = 1, fit = "hal"),
  hazard_model(death ~ biomarker + illness, fit = "hal"),
  censoring ~ biomarker
)

# The TMLE by state with and without lazy_by_state agree to rounding.
expect_lazy_same <- function(fit, target, intervention = NULL, control = list(), a = NULL,
                             tol = 1e-9) {
  ctl <- utils::modifyList(list(target_by_state = TRUE, fallback_by_state = FALSE), control)
  e0 <- tmle_estimate(fit, target, intervention, a = a, control = ctl)
  e1 <- tmle_estimate(fit, target, intervention, a = a,
                      control = utils::modifyList(ctl, list(lazy_by_state = TRUE)))
  expect_equal(e1$estimate$estimate, e0$estimate$estimate, tolerance = tol)
  expect_equal(e1$estimate$se, e0$estimate$se, tolerance = tol)
  expect_equal(unname(e1$checks$iter), unname(e0$checks$iter))
  expect_equal(unlist(e1$eic), unlist(e0$eic), tolerance = tol)
  expect_equal(e1$initial_estimate, e0$initial_estimate, tolerance = tol)
  invisible(list(by_state = e0, lazy = e1))
}

test_that("lazy_by_state: same TMLE as by state, Cox fit, several interventions", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 0.5))
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 2))
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 0))
  expect_lazy_same(fit, risk(illness), scale_intensity(illness = 0.5))
  expect_lazy_same(fit, risk(death), NULL)
  # an intervention factor given as a formula (a full matrix from the start)
  expect_lazy_same(fit, risk(death), scale_intensity(illness = ~ 0.5 + 0.5 * time))
})

test_that("lazy_by_state: same with several targeting steps, many row blocks and a HAL fit", {
  skip_if_not_installed("glmnet")
  fit <- fit_initial(illness_death, models = lazy.models.hal, tau = 1,
                     hal_control = list(seed = 1, v_folds = 3))
  r <- expect_lazy_same(fit, risk(death), scale_intensity(illness = 0.5),
                        control = list(min_iter = 3))
  expect_gte(unname(r$lazy$checks$iter), 4)
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 2), control = list(chunk_rows = 60))
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 0.5),
                   control = list(min_iter = 2, chunk_rows = 60))
})

test_that("lazy_by_state: same with event-time states (jumps that depend on time)", {
  skip_if_not_installed("glmnet")
  models <- list(
    hazard_model(illness ~ biomarker, limit = 1, fit = "hal"),
    hazard_model(death ~ biomarker + illness + event_time(illness), fit = "hal"),
    censoring ~ biomarker
  )
  fit <- fit_initial(fixture.data(200), models = models, tau = 1,
                     hal_control = list(seed = 1, v_folds = 3, cut_tk = 3))
  expect_lazy_same(fit, risk(death), scale_intensity(illness = 0.5), control = list(min_iter = 2))
})

test_that("lazy_by_state: same when the cap (1 - exp(-x)) is needed", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  ctl <- list(target_by_state = TRUE, fallback_by_state = FALSE, min_iter = 2)
  # The first factor at which the TMLE by state runs and the cap is used
  # (its message "Transforming the hazard of ..."); a too large factor makes
  # the targeting step itself fail, with or without lazy_by_state.
  found <- NULL
  for (f in c(5, 10, 20, 40, 80)) {
    capped <- FALSE
    e0 <- tryCatch(
      withCallingHandlers(
        tmle_estimate(fit, risk(death), scale_intensity(illness = f), control = ctl, verbose = TRUE),
        message = function(m) {
          if (grepl("Transforming the hazard", conditionMessage(m))) capped <<- TRUE
          invokeRestart("muffleMessage")
        }
      ),
      error = function(e) NULL
    )
    if (!is.null(e0) && capped) {
      found <- f
      break
    }
  }
  skip_if(is.null(found), "no factor with the cap and a working TMLE in these data")
  expect_lazy_same(fit, risk(death), scale_intensity(illness = found), control = list(min_iter = 2))
})

test_that("lazy_by_state: same in a calibration, and years lost unchanged (not lazy)", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_lazy_same(fit, risk(death), calibrate(risk(illness), relative_change(0.8)))
  expect_lazy_same(fit, years_lost(death), scale_intensity(illness = 0.5))
})

test_that("lazy_by_state is a flag", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  expect_error(tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5),
                             control = list(lazy_by_state = "yes")), "lazy_by_state")
})
