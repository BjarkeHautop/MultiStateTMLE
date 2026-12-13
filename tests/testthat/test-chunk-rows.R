test_that(".row_blocks() covers all rows once and keeps ids whole", {
  id <- rep(1:5, c(3, 1, 4, 2, 3))
  blocks <- .row_blocks(id, 4)
  expect_equal(unlist(blocks), seq_along(id))
  for (rows in blocks) {
    expect_equal(rows, which(id %in% unique(id[rows])))
  }
  expect_length(.row_blocks(id, Inf), 1)
  expect_length(.row_blocks(id, length(id)), 1)
  expect_length(.row_blocks(id, 1), 5)
  expect_equal(.row_blocks(integer(), 10), list())
})

test_that("the estimates do not depend on control$chunk_rows", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  interventions <- list(
    NULL,
    scale_intensity(illness = 0),
    scale_intensity(illness = 0.5),
    scale_intensity(illness = 2)
  )
  for (iv in interventions) {
    one <- tmle_estimate(fit, risk(death), iv, control = list(chunk_rows = Inf))
    many <- tmle_estimate(fit, risk(death), iv, control = list(chunk_rows = 50))
    expect_equal(many$estimate, one$estimate, tolerance = 1e-10)
    expect_equal(many$eic, one$eic, tolerance = 1e-10)
    expect_equal(many$checks$iter, one$checks$iter)
  }
})

test_that("a constant factor as a number (scaled where read) and as a formula (applied to the matrix) agree", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  for (alpha in c(0, 0.5, 2, 30)) {
    as.number <- tmle_estimate(fit, risk(death), .scale_one("illness", alpha))
    as.formula <- tmle_estimate(
      fit,
      risk(death),
      .scale_one("illness", stats::as.formula(paste("~", alpha)))
    )
    expect_equal(as.number$estimate, as.formula$estimate, tolerance = 1e-10)
    expect_equal(as.number$eic, as.formula$eic, tolerance = 1e-10)
  }
})

test_that("blocks from the memory budget control$chunk_gb give the same estimates", {
  fit <- fit_initial(illness_death, models = illness.death.models, tau = 1)
  one <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
  # a tiny budget: blocks of a few rows
  many <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5),
                        control = list(chunk_gb = 1e-6))
  expect_equal(many$estimate, one$estimate, tolerance = 1e-10)
  expect_equal(many$eic, one$eic, tolerance = 1e-10)
})
