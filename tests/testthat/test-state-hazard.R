test_that("a state_hazard behaves as the matrix it stands for", {
  mat <- matrix(c(0.1, 0.2, 0.3, 0.01, 0.02, 0.03), ncol = 2)
  col <- c(1L, 2L, 1L, 1L)
  h <- .state_hazard(mat, col)
  full <- mat[, col]
  expect_equal(dim(h), c(3L, 4L))
  expect_equal(nrow(h), 3L)
  expect_equal(ncol(h), 4L)
  expect_equal(h[2:3, , drop = FALSE], full[2:3, , drop = FALSE])
  expect_equal(h[, 3], full[, 3])
  expect_equal(h[2, 4], full[2, 4])
  expect_equal(h[, c(2, 4), drop = FALSE], full[, c(2, 4), drop = FALSE])
  expect_equal(as.matrix(h), full)
  expect_equal(h * 2, full * 2)
  expect_equal(1 - h, 1 - full)
  expect_equal(-h, -full)
  expect_equal(h > 0.05, full > 0.05)
  expect_equal(.column_max(h), apply(full, 2, max))
  h2 <- h
  h2[, 2] <- 0
  full2 <- full
  full2[, 2] <- 0
  expect_equal(h2, full2)
  h3 <- h
  h3[1:2, ] <- full[2:3, ]
  full3 <- full
  full3[1:2, ] <- full[2:3, ]
  expect_equal(h3, full3)
})

test_that("fit_initial() stores each hazard by its distinct columns, equal to the prediction in every state", {
  skip_if_not_installed("simevent")
  fit <- recurrent.fit(80, track = 3)
  states <- fit$state_space$states
  tl <- fit$tmp_long
  for (name in c("relapse", "death")) {
    h <- fit$hazards$observed[[name]]
    expect_s3_class(h, "state_hazard")
    expect_equal(dim(h), c(nrow(tl), nrow(states)))
    # the prediction in each state, as before: the state variables of the
    # state in every row
    direct <- vapply(seq_len(nrow(states)), function(s) {
      nd <- data.table::copy(tl)
      for (v in setdiff(names(states), "state")) {
        data.table::set(nd, j = v, value = states[[v]][s])
      }
      at.risk <- if (name %in% names(fit$at_risks)) fit$at_risks[[name]](states[s]) else TRUE
      .cox_increment(fit$cox_fits[[name]], nd, tl[[paste0("dhazard.", name)]], at.risk)
    }, numeric(nrow(tl)))
    direct <- .as_probabilities_by_state(list(x = direct), FALSE, FALSE)$x
    expect_equal(as.matrix(h), direct, tolerance = 1e-12, ignore_attr = TRUE)
  }
  # relapse does not depend on the state: one column for all states
  expect_equal(ncol(fit$hazards$observed$relapse$mat), 1L)
})
