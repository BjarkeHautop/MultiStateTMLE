# Rytgaard, Gerds & van der Laan (2022, Annals of Statistics) define Q as a
# backward recursion in conditional expectations, and the clever covariate
# for a process x as h_t^x = E[Y | jump] - E[Y | no jump] (their Eq. 16-18).

test_that(".compute_q_clever() reproduces the discrete-time cumulative incidence for a single terminal process", {
  # S = 1, single terminal process "D": Q_t = h_t + (1 - h_t) * Q_{t+1}
  # collapses to Q_t = 1 - prod_{s=t}^{T} (1 - h_s).
  h <- c(0.1, 0.2, 0.3)

  dt_id <- data.table::data.table(
    state = c(1L, 1L, 1L)
  )
  hazards <- list(D = matrix(h))

  states <- data.table::data.table(state = 1L)

  out <- .compute_q_clever(
    dt = dt_id,
    hazards = hazards,
    space = list(states = states),
    process_types = list(D = "terminal")
  )

  expected_Q <- rev(1 - cumprod(rev(1 - h)))

  expect_equal(out$Q, expected_Q)
})

test_that(".compute_q_clever(): clever covariates match the analytic recursion", {
  h <- c(0.1, 0.2, 0.3)

  dt_id <- data.table::data.table(
    state = c(1L, 1L, 1L)
  )
  hazards <- list(D = matrix(h))
  states <- data.table::data.table(state = 1L)

  out <- .compute_q_clever(
    dt = dt_id,
    hazards = hazards,
    space = list(states = states),
    process_types = list(D = "terminal")
  )

  Q <- rev(1 - cumprod(rev(1 - h)))

  expect_equal(out$clever.Q.D1, c(1, 1, 1))
  expect_equal(out$clever.Q.D0, c(Q[2], Q[3], Q[3]))
  expect_equal(out$clever.Q.D, out$clever.Q.D1 - out$clever.Q.D0)
})

test_that(".compute_q_clever(): clever covariate for a mediator process matches the jump-vs-no-jump formula", {
  # S = 2, for the state-transition path.
  # Process "Z" occurs and raises the hazard of terminal process "D".
  states <- data.table::data.table(
    state = c(1L, 2L),
    Z = c(0, 1)
  )
  jumps <- list(Z = c(2L, 2L))

  dt_id <- data.table::data.table(
    state = c(1L, 1L)
  )
  hazards <- list(
    Z = cbind(c(0.2, 0.2), c(0, 0)),
    D = cbind(c(0.1, 0.1), c(0.3, 0.3))
  )

  out <- .compute_q_clever(
    dt = dt_id,
    hazards = hazards,
    space = list(states = states, jumps = jumps),
    process_types = list(Z = "recurrent", D = "terminal"),
    parameter = "D"
  )

  # Q_2(state 1) = 0.1, Q_2(state 2) = 0.3 (terminal hazards).
  # Q_1(state 1) = 0.1 + 0.7 * 0.1 + 0.2 * 0.3 = 0.23
  expect_equal(out$Q, c(0.23, 0.10))

  # h^Z = Q(successor state 2) - Q(stay state 1) = 0.3 - 0.1 = 0.2
  expect_equal(out$clever.Q.Z1, c(0.3, 0.3))
  expect_equal(out$clever.Q.Z0, c(0.1, 0.1))
  expect_equal(out$clever.Q.Z, c(0.2, 0.2))
})

test_that(".compute_q_clever() returns Q = 0 with a warning when no hazard columns are found", {
  dt_id <- data.table::data.table(
    state = c(1L, 1L)
  )
  states <- data.table::data.table(state = 1L)

  expect_warning(
    out <- .compute_q_clever(
      dt = dt_id,
      hazards = list(),
      space = list(states = states)
    ),
    "No hazards given"
  )

  expect_equal(out$Q, c(0, 0))
})

test_that(".compute_q_clever() errors on empty input", {
  states <- data.table::data.table(state = 1L)
  dt_id <- data.table::data.table(
    state = integer(0)
  )

  expect_error(
    .compute_q_clever(
      dt = dt_id,
      hazards = list(D = matrix(numeric(0), ncol = 1)),
      space = list(states = states)
    ),
    "at least one row"
  )
})

test_that(".compute_q_clever() integrates the step-function risk up to tau", {
  # The risk is 0.5 from time 0.2 and 0.75 from time 0.5, so its integral
  # up to tau = 1 is 0.3 * 0.5 + 0.5 * 0.75.
  dt_id <- data.table::data.table(
    time = c(0.2, 0.5),
    at.risk = 1,
    state = 1L
  )
  hazards <- list(D = matrix(c(0.5, 0.5)))
  states <- data.table::data.table(state = 1L)
  years_lost <- function(...) {
    .compute_q_clever(
      dt = data.table::copy(dt_id),
      hazards = hazards,
      space = list(states = states),
      process_types = list(D = "terminal"),
      get_years_lost = TRUE,
      years_lost_block_size = 1,
      ...
    )$Q[1]
  }

  expect_equal(years_lost(years_lost_tau = 1), 0.3 * 0.5 + 0.5 * 0.75)
  # Without tau, the integral stops at the last time.
  expect_equal(years_lost(), 0.3 * 0.5)
})

test_that(".compute_q_clever() takes the jumps of each state for its clever covariates", {
  # Z moves between the two states, and D has a higher hazard in state 2.
  states <- data.table::data.table(
    state = c(1L, 2L),
    Z = c(0, 1)
  )
  jumps <- list(Z = c(2L, 1L))
  dt_id <- data.table::data.table(
    state = c(1L, 1L)
  )
  hazards <- list(
    Z = cbind(c(0.2, 0.2), c(0.2, 0.2)),
    D = cbind(c(0.1, 0.1), c(0.3, 0.3))
  )

  out <- .compute_q_clever(
    dt = dt_id,
    hazards = hazards,
    space = list(states = states, jumps = jumps),
    process_types = list(Z = "recurrent", D = "terminal"),
    parameter = "D",
    clever_by_state = TRUE
  )
  by_state <- .q_clever_columns(
    dt = dt_id,
    hazards = hazards,
    space = list(states = states, jumps = jumps),
    process_types = list(Z = "recurrent", D = "terminal"),
    parameter = "D",
    clever_by_state = TRUE
  )$by_state

  # At the first row, Q(state 1) = 0.1 and Q(state 2) = 0.3 at the next.
  # A jump of Z leads from state 1 to 2, and from state 2 to 1.
  expect_equal(by_state$Z[1, 1], 0.3 - 0.1)
  expect_equal(by_state$Z[1, 2], 0.1 - 0.3)
  expect_equal(out$clever.Q.Z[1], by_state$Z[1, 1])
})
