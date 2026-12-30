## Derived state variables: first_event(), first_is(), while_on() and
## count_since(). They are plain state_variable()s, so these tests check the
## rules, the values in the data against the event history (computed here
## directly, not with the rules), the state space and its jumps, the
## equivalence of first_event() and first_is(), HAL and simulation.

test_that("first_event() and first_is() are state variables with the right rules", {
  v <- first_event("A", "L", "M")
  expect_s3_class(v, "state_variable")
  expect_equal(v$start, 0)
  expect_named(v$rules, c("A", "L", "M"))
  # 0 -> the index of the process; once set, unchanged
  for (k in 1:3) {
    expect_equal(v$rules[[k]](c(0, 1, 2, 3)), c(k, 1, 2, 3))
  }
  expect_output(print(v), "after L: function ?\\(s\\) ifelse\\(s == 0, 2, s\\)")

  w <- first_is("L", among = c("A", "L"))
  expect_s3_class(w, "state_variable")
  expect_named(w$rules, c("A", "L"))
  expect_equal(w$rules$A(c(0, 1, -1)), c(-1, 1, -1))
  expect_equal(w$rules$L(c(0, 1, -1)), c(1, 1, -1))

  expect_error(first_event("A"), "at least two processes")
  expect_error(first_event("A", "A"), "more than once")
  expect_error(first_event("A", NA), "at least two processes")
  expect_error(first_is("B", among = c("A", "L")), "must be one of `among`")
  expect_error(first_is("A", among = "A"), "at least two processes")
})

# Data with A (at most one event; also "treatment start"), M (at most one
# event; "treatment stop"), L (any number) and death; the order of A, M and
# L is random.
order.data <- function(n = 200, seed = 1) {
  model <- simevent::sim_model(
    L0 = simevent::sim_covariate(function(N) runif(N)),
    censoring = simevent::sim_process("censoring", eta = 0.1, nu = 1.1),
    death = simevent::sim_process("terminal", eta = 0.05, nu = 1.1),
    A = simevent::sim_process("transient", eta = 0.3, nu = 1.1, limit = 1),
    L = simevent::sim_process("transient", eta = 0.3, nu = 1.1),
    M = simevent::sim_process("transient", eta = 0.15, nu = 1.1, limit = 1),
    effects = list(
      simevent::sim_effect(death ~ L0, coef = 1),
      simevent::sim_effect(A ~ L0, coef = 1)
    )
  )
  data <- simevent::simulate_events(model, n = n, max_cens = 4, seed = seed)
  data$event <- ifelse(data$event == "max_cens", "censoring", as.character(data$event))
  data
}
order.fit <- function(data, death.formula, state_variables, fit = "cox", tau = 3, ...) {
  fit_initial(
    data,
    models = list(
      hazard_model(death.formula, fit = fit),
      hazard_model(A ~ L0, limit = 1),
      L ~ L0,
      hazard_model(M ~ L0, limit = 1),
      censoring ~ L0
    ),
    tau = tau,
    state_variables = state_variables,
    ...
  )
}
# The first of A and L before time t of individual i, from the data.
first.before <- function(data, ids, times) {
  d <- data.table::as.data.table(data)
  tA <- d[event == "A", .(tA = min(time)), by = id]
  tL <- d[event == "L", .(tL = min(time)), by = id]
  x <- data.table::data.table(row = seq_along(ids), id = ids, time = times)
  x <- merge(x, tA, by = "id", all.x = TRUE)
  x <- merge(x, tL, by = "id", all.x = TRUE)
  x[is.na(tA), tA := Inf][is.na(tL), tL := Inf]
  x[, first := ifelse(pmin(tA, tL) >= time, 0, ifelse(tA < tL, 1, 2))]
  x[order(row)]$first
}

test_that("first_event(): the values in the data are those of the event history", {
  skip_if_not_installed("simevent")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(first == 1),
                   list(first = first_event("A", "L")))
  tmp <- data.table::as.data.table(fit$tmp_long)
  # each row has the value before its event: the first of A and L strictly
  # before the row's time
  expect_equal(tmp$first, first.before(data, tmp$id, tmp$time))
  expect_setequal(unique(tmp$first), c(0, 1, 2))
  # both orders occur in the data, and individuals with several L events
  # (whose later events must leave the value unchanged)
  d <- data.table::as.data.table(data)
  expect_gt(d[event == "L", .N, by = id][N >= 2, .N], 0)
})

test_that("first_event(): the state space splits only the states with both events, by their order", {
  skip_if_not_installed("simevent")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(first == 1),
                   list(first = first_event("A", "L")))
  states <- data.table::as.data.table(fit$state_space$states)
  jumps <- fit$state_space$jumps
  expect_true(all(c("A", "first") %in% names(states)))
  # first = 0 exactly when neither has happened; 1 needs A, 2 needs L
  has.L <- if ("L" %in% names(states)) states$L >= 1 else rep(NA, nrow(states))
  expect_true(all(states[first == 0]$A == 0))
  expect_true(all(states[first == 1]$A == 1))
  # (L's own column need not count L here: L has no limit and nothing uses
  # its count, so the order variable is what records whether L came first)
  expect_equal(nrow(states[first == 1 & A == 0]), 0)
  # the jumps: from "neither", A leads to first = 1 and L to first = 2; from
  # then on the value is kept
  start <- which(states$first == 0 & states$A == 0 & states$M == 0 &
                   (!"L" %in% names(states) | has.L %in% FALSE))
  expect_length(start, 1)
  jA <- if (is.matrix(jumps$A)) jumps$A[1, ] else jumps$A
  jL <- if (is.matrix(jumps$L)) jumps$L[1, ] else jumps$L
  expect_equal(states$first[jA[start]], 1)
  expect_equal(states$first[jL[start]], 2)
  expect_equal(states$first[jL[jA[start]]], 1)
  expect_equal(states$first[jA[jL[start]]], 2)
  # "A then L" and "L then A" are different states with the same counts
  s1 <- jL[jA[start]]
  s2 <- jA[jL[start]]
  expect_false(s1 == s2)
  common <- setdiff(names(states), c("state", "first"))
  expect_equal(unlist(states[s1, common, with = FALSE]), unlist(states[s2, common, with = FALSE]))

  # without the variable, the same model has fewer states, and the order
  # variable at most splits states in two (two processes)
  plain <- order.fit(data, death ~ L0 + A, list())
  expect_lt(nrow(plain$state_space$states), nrow(states))
  expect_lte(nrow(states), 3 * nrow(plain$state_space$states))
})

test_that("first_is() for each process is the same information as first_event()", {
  skip_if_not_installed("simevent")
  data <- order.data()
  a <- order.fit(data, death ~ L0 + A + I(first == 1),
                 list(first = first_event("A", "L")))
  b <- order.fit(data, death ~ L0 + A + I(A_first == 1),
                 list(A_first = first_is("A", among = c("A", "L"))))
  expect_equal(b$tmp_long$A_first,
               ifelse(a$tmp_long$first == 1, 1, ifelse(a$tmp_long$first == 2, -1, 0)))
  expect_equal(unname(coef(a$cox_fits$death)), unname(coef(b$cox_fits$death)))
  ea <- tmle_estimate(a, risk(death), scale_intensity(A = 2))
  eb <- tmle_estimate(b, risk(death), scale_intensity(A = 2))
  expect_equal(ea$estimate$estimate, eb$estimate$estimate, tolerance = 1e-8)
  expect_true(ea$checks$converged)
})

test_that("first_event() with HAL: the variable is used and the estimator runs", {
  skip_if_not_installed("simevent")
  skip_if_not_installed("glmnet")
  data <- order.data(150)
  fit <- order.fit(data, death ~ L0 + A + first, list(first = first_event("A", "L")),
                   fit = "hal", hal_control = list(seed = 1, v_folds = 3))
  h <- fit$hal_fits$death
  expect_true("first" %in% c(names(h$knots), as.character(h$columns$var1)))
  if ("first" %in% names(h$knots)) expect_true(all(h$knots$first %in% c(1, 2)))
  expect_true(is.finite(tmle_estimate(fit, risk(death))$estimate$estimate[1]))
})

test_that("first_event() can be simulated from the fit", {
  skip_if_not_installed("simevent")
  skip_if_not("marks" %in% names(formals(simevent::sim_model_from_fits)),
              "simevent without marks")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(first == 1),
                   list(first = first_event("A", "L")))
  sim <- as_sim_model(fit, data)
  new <- simevent::simulate_events(sim, n = 100, seed = 2)
  expect_true(all(c("A", "L", "death") %in% unique(as.character(new$event))))
})

test_that("while_on() and count_since() have the right rules and checks", {
  w <- while_on("L", on = "A", off = "M")
  expect_s3_class(w, "state_variable")
  expect_named(w$rules, c("A", "M", "L"))
  # s = on + 2 * flag
  expect_equal(w$rules$A(0:3), c(1, 1, 3, 3))
  expect_equal(w$rules$M(0:3), c(0, 0, 2, 2))
  expect_equal(w$rules$L(0:3), c(0, 3, 2, 3))
  expect_output(print(w), "after L: function")
  expect_equal(while_on("L", "A", "M", start = 1)$start, 1)
  expect_equal(while_on("L", "A", "M", start = ~A0)$start, ~A0)
  expect_error(while_on("L", on = "A", off = "A"), "different processes")
  expect_error(while_on("A", on = "A", off = "M"), "different processes")
  expect_error(while_on("L", "A", "M", start = 2), "must be 0, 1")

  k <- count_since("L", reset = c("A", "M"), cap = 2)
  expect_named(k$rules, c("L", "A", "M"))
  expect_equal(k$rules$L(0:2), c(1, 2, 2))
  expect_equal(k$rules$A, 0)
  expect_error(count_since("L", reset = "L"), "can't be one of")
  expect_error(count_since("L", reset = "A", cap = 0))
  expect_error(count_since("L", reset = character()), "distinct process names")
})

# From the data: the value before time t of while_on("L", on = "A", off =
# "M") (A and M at most once) and of count_since("L", reset = "A", cap).
history.before <- function(data, ids, times, cap) {
  d <- data.table::as.data.table(data)
  tA <- d[event == "A", .(tA = min(time)), by = id]
  tM <- d[event == "M", .(tM = min(time)), by = id]
  x <- data.table::data.table(row = seq_along(ids), id = ids, time = times)
  x <- merge(x, tA, by = "id", all.x = TRUE)
  x <- merge(x, tM, by = "id", all.x = TRUE)
  x[is.na(tA), tA := Inf][is.na(tM), tM := Inf]
  L <- d[event == "L", .(id, tL = time)]
  # on before t: A before t and not M after A before t
  x[, on := tA < time & !(tM > tA & tM < time)]
  # flag: an L while on, before t: tA < tL < min(stop, t)
  x[, flag := mapply(function(i, t, a, m) {
    stop.at <- if (m > a) m else Inf
    any(L$tL[L$id == i] > a & L$tL[L$id == i] < min(stop.at, t))
  }, id, time, tA, tM)]
  # count since: L events before t and after the last A before t
  x[, since := mapply(function(i, t, a) {
    from <- if (a < t) a else 0
    min(cap, sum(L$tL[L$id == i] > from & L$tL[L$id == i] < t))
  }, id, time, tA)]
  x <- x[order(row)]
  list(while_on = as.numeric(x$on) + 2 * as.numeric(x$flag), since = x$since)
}

test_that("while_on() and count_since(): the values in the data are those of the event history", {
  skip_if_not_installed("simevent")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(won >= 2) + since,
                   list(won = while_on("L", on = "A", off = "M"),
                        since = count_since("L", reset = "A", cap = 2)))
  tmp <- data.table::as.data.table(fit$tmp_long)
  ref <- history.before(data, tmp$id, tmp$time, cap = 2)
  expect_equal(tmp$won, ref$while_on)
  expect_equal(tmp$since, ref$since)
  # all four codes and the cap occur
  expect_setequal(unique(tmp$won), 0:3)
  expect_true(2 %in% tmp$since)
  expect_true(tmle_estimate(fit, risk(death))$checks$converged)
})

test_that("while_on() and count_since(): the jumps follow the rules, the state space stays small", {
  skip_if_not_installed("simevent")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(won >= 2) + since,
                   list(won = while_on("L", on = "A", off = "M"),
                        since = count_since("L", reset = "A", cap = 2)))
  states <- data.table::as.data.table(fit$state_space$states)
  jumps <- fit$state_space$jumps
  j <- function(p, from) {
    jp <- if (is.matrix(jumps[[p]])) jumps[[p]][1, ] else jumps[[p]]
    jp[from]
  }
  start <- which(states$won == 0 & states$since == 0 & states$A == 0 & states$M == 0)
  expect_length(start, 1)
  # while off, an L counts but sets no flag; A then starts treatment and
  # resets the count; an L on treatment sets the flag; M stops it
  s1 <- j("L", start)
  expect_equal(c(states$won[s1], states$since[s1]), c(0, 1))
  s2 <- j("A", s1)
  expect_equal(c(states$won[s2], states$since[s2]), c(1, 0))
  s3 <- j("L", s2)
  expect_equal(c(states$won[s3], states$since[s3]), c(3, 1))
  s4 <- j("L", s3)
  expect_equal(states$since[s4], 2)
  expect_equal(states$since[j("L", s4)], 2)            # the cap
  s5 <- j("M", s4)
  expect_equal(states$won[s5], 2)                       # off, flag kept
  expect_equal(states$won[j("L", s5)], 2)               # L while off: unchanged
  # M before A: off stays off, and A then starts treatment
  m1 <- j("M", start)
  expect_equal(states$won[m1], 0)
  expect_equal(states$won[j("A", m1)], 1)

  # the reachable states: the flag only with an A, "on" only with A and no
  # M after it (here: A and not M, as M after A is the only stop)
  expect_true(all(states[won >= 2]$A == 1))
  expect_true(all(states[won %% 2 == 1]$A == 1))
  # compared with the same model without the two variables
  plain <- order.fit(data, death ~ L0 + A, list())
  ratio <- nrow(states) / nrow(plain$state_space$states)
  expect_gt(ratio, 1)
  expect_lte(ratio, 4 * 3)   # at most (4 codes) x (cap + 1 = 3)
})

test_that("while_on() and count_since() can be simulated from the fit", {
  skip_if_not_installed("simevent")
  skip_if_not("marks" %in% names(formals(simevent::sim_model_from_fits)),
              "simevent without marks")
  data <- order.data()
  fit <- order.fit(data, death ~ L0 + A + I(won >= 2) + since,
                   list(won = while_on("L", on = "A", off = "M"),
                        since = count_since("L", reset = "A", cap = 2)))
  new <- simevent::simulate_events(as_sim_model(fit, data), n = 100, seed = 2)
  expect_true(all(c("A", "L", "M") %in% unique(as.character(new$event))))
})

# The rows of individuals whose events are all at distinct times after the
# ordering (two events of one block in one cell share a time; the reference
# functions above compare times strictly, so those individuals are left out).
distinct.ids <- function(d) {
  d <- data.table::as.data.table(d)
  setdiff(unique(d$id), d[duplicated(d[, .(id, time)]), unique(id)])
}

test_that("derived variables follow event_order(): the order and grid of the fit, not of the raw data", {
  skip_if_not_installed("simevent")
  data <- order.data(300)
  # L before A in a cell, so "A then L" recorded in one cell becomes "L first"
  ord <- event_order("L", "A", "M", "death", unit = 0.25)
  fit <- order.fit(data, death ~ L0 + A + I(first == 1) + I(won >= 2) + since,
                   list(first = first_event("A", "L"),
                        won = while_on("L", on = "A", off = "M"),
                        since = count_since("L", reset = "A", cap = 2)),
                   event_order = ord)
  # the data as fit_initial() sees them
  re <- .apply_event_order(data, ord, processes = c("death", "A", "L", "M", "censoring"),
                           censoring = "censoring", tau = 3)
  keep <- distinct.ids(re$data)
  expect_gt(length(keep), 200)
  tmp <- data.table::as.data.table(fit$tmp_long)[id %in% keep]
  expect_equal(tmp$first, first.before(re$data, tmp$id, tmp$time))
  ref <- history.before(re$data, tmp$id, tmp$time, cap = 2)
  expect_equal(tmp$won, ref$while_on)
  expect_equal(tmp$since, ref$since)
  # informative: some A and L recorded in one cell with A first were
  # reordered, so the raw data would give the other order
  p <- data.table::as.data.table(re$ties$pairs)
  expect_gt(p[first == "A" & second == "L" & reordered == TRUE, .N], 0)
  expect_true(tmle_estimate(fit, risk(death), scale_intensity(A = 2))$checks$converged)
})

test_that("derived variables with event_order(), calibrate() and intervention_curve()", {
  skip_if_not_installed("simevent")
  data <- order.data(300)
  n <- length(unique(data$id))
  fit <- fit_initial(
    data,
    models = list(
      death ~ L0 + A + I(first == 1),
      hazard_model(A ~ L0 + I(first == 2), limit = 1),
      L ~ L0,
      hazard_model(M ~ L0, limit = 1),
      censoring ~ L0
    ),
    tau = 3,
    state_variables = list(first = first_event("A", "L")),
    event_order = event_order("L", "A", "M", "death", unit = 0.1)
  )
  cal <- tmle_estimate(fit, risk(death), calibrate(risk(A), relative_change(0.8)))
  expect_true(cal$checks$calibration$converged)
  expect_true(is.finite(cal$estimate$estimate[1]))
  alpha_hat <- cal$calibration$estimate[1]
  expect_lt(alpha_hat, 1)
  # the risk of A at alpha-hat is 0.8 x the risk of A as observed
  zA <- tmle_estimate(fit, risk(A), scale_intensity(A = alpha_hat))$estimate$estimate[1]
  z1 <- tmle_estimate(fit, risk(A))$estimate$estimate[1]
  expect_lt(abs(zA - 0.8 * z1), 2 * n^(-1 / 2) / log(n))
  cv <- intervention_curve(fit, risk(death), exposure = risk(A), alpha = c(0.5, 1, 2))
  expect_true(all(is.finite(cv$estimate$estimate)))
})

test_that("derived variables with HAL on an event_order() grid", {
  skip_if_not_installed("simevent")
  skip_if_not_installed("glmnet")
  data <- order.data(150)
  fit <- order.fit(data, death ~ L0 + A + first + won,
                   list(first = first_event("A", "L"),
                        won = while_on("L", on = "A", off = "M")),
                   fit = "hal", hal_control = list(seed = 1, v_folds = 3),
                   event_order = event_order("L", "A", "M", "death", unit = 0.25))
  e <- tmle_estimate(fit, risk(death), scale_intensity(A = 2))
  expect_true(is.finite(e$estimate$estimate[1]))
  expect_true(e$checks$converged)
})
