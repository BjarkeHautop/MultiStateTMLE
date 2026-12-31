## hal_library(): the ready-made libraries at levels "glm", "cheap",
## "medium" and "rich"; settings for every variant; the reduced variants.

lib.models <- function() {
  list(
    hazard_model(illness ~ biomarker + treatment, limit = 1, fit = "hal"),
    hazard_model(death ~ biomarker + treatment + illness, fit = "hal"),
    censoring ~ biomarker
  )
}

test_that("hal_library(): the variants of each level", {
  expect_named(hal_library("glm"), "glm")
  expect_named(hal_library(), c("glm", "hal"))
  expect_named(hal_library("medium"), c("glm", "hal", "hal.fine"))
  expect_named(hal_library("rich"), c("glm", "hal", "hal.tw10", "hal.all", "hal.fine"))
  expect_named(hal_library("medium", glm = FALSE), c("hal", "hal.fine"))
  expect_error(hal_library("glm", glm = FALSE), "needs glm = TRUE")
  expect_error(hal_library("huge"))

  lib <- hal_library("rich")
  # the same settings as the learners they stand for
  expect_identical(lib$hal, hal_learner())
  expect_identical(lib$hal.all, hal_learner(two_way = "all"))
  expect_identical(lib$hal.fine, hal_learner(two_way = "all", cut_two_way = 20,
                                             screen_two_way = TRUE, cut_tk = 20))
  expect_identical(lib$glm, glm_learner(cut_one_way = 3, cut_time = 10))
  expect_equal(lib$glm$penalty, "none")
  expect_null(lib$glm$two_way)
  expect_equal(lib$hal.tw10$cut_two_way, 10)
})

test_that("hal_library(): settings in ... go to every variant and replace theirs", {
  lib <- hal_library("medium", cut_time = 7, max_count = 2)
  for (v in lib) {
    expect_equal(v$cut_time, 7)
    expect_equal(v$max_count, 2)
  }
  # a setting a variant has of its own is replaced
  expect_equal(hal_library("medium", cut_tk = 4)$hal.fine$cut_tk, 4)
  expect_error(hal_library("cheap", v_folds = 3), "belong to hal_control itself")
  expect_error(hal_library("cheap", TRUE, NULL, 3), "must be named")
})

test_that("hal_library(reduced = ): each variant also with the reduced terms", {
  lib <- hal_library("cheap", reduced = ~ biomarker)
  expect_named(lib, c("glm", "hal", "glm.reduced", "hal.reduced"))
  expect_equal(lib$hal.reduced$terms, ~ biomarker)
  expect_null(lib$hal$terms)
  by.process <- list(death = ~ biomarker + illness)
  expect_equal(hal_library("cheap", reduced = by.process)$glm.reduced$terms, by.process)
  expect_error(hal_library("cheap", reduced = "biomarker"), "one-sided formula")
})

test_that("hal_library() in fit_initial(): each process chooses one of its variants, and the estimator runs", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  for (level in c("glm", "cheap", "medium")) {
    lib <- hal_library(level)
    fit <- fit_initial(data, models = lib.models(), tau = 1,
                       hal_control = list(library = lib, seed = 1, v_folds = 3))
    for (p in c("illness", "death")) {
      expect_true(fit$hal_fits[[p]]$variant %in% names(lib))
    }
    e <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
    expect_true(is.finite(e$estimate$estimate[1]))
    expect_true(e$checks$converged)
  }
})

test_that("hal_library(reduced = ) in fit_initial(): the reduced variants are candidates", {
  skip_if_not_installed("glmnet")
  data <- fixture.data(200)
  lib <- hal_library("cheap", reduced = list(death = ~ biomarker + illness))
  fit <- fit_initial(data, models = lib.models(), tau = 1,
                     hal_control = list(library = lib, seed = 1, v_folds = 3))
  expect_true(fit$hal_fits$death$variant %in% names(lib))
  expect_true(is.finite(tmle_estimate(fit, risk(death))$estimate$estimate[1]))
})
