## The knots of the HAL basis against what the settings and the data give,
## for every kind of variable (time, a continuous and a discrete baseline
## covariate, a binary one, a count, an event time) and their products with
## time, on a grid of settings below, at and above the number of distinct
## values and cut_one_way + 1. The expected numbers are derived here from
## the data, not from the knot code, so that a variable taking the wrong
## branch of the code (as the event times once did above cut_one_way + 1)
## or a setting that is ignored shows up.

knots.data <- function() {
  d <- as.data.frame(fixture.data(200))
  # A discrete baseline covariate with 4 equally frequent values 0, ..., 3
  d$grade <- d$id %% 4
  d
}

knots.models <- function() {
  list(
    hazard_model(illness ~ biomarker, limit = 1),
    hazard_model(death ~ treatment + biomarker + grade + illness + event_time(illness), fit = "hal"),
    censoring ~ biomarker
  )
}

# The fit with zero-order knots for every covariate (no first-order or
# unpenalized defaults), no support threshold (every basis column kept) and
# no reduction of the event-time intervals after the fit.
knots.fit <- function(d, settings) {
  fit_initial(
    d,
    models = knots.models(),
    tau = 1,
    hal_control = c(
      list(seed = 1, v_folds = 3, first_order = NULL, npenalize_vars = NULL,
           support = 0, reduce_states = FALSE),
      settings
    )
  )
}

# The numbers of knots the settings and the data give, derived from the data.
expected.knots <- function(d, s, tau = 1) {
  base <- d[!duplicated(d$id), ]
  deaths <- d$time[d$event == "death" & d$time <= tau]
  ill <- d[d$event == "illness" & d$time <= tau & d$time > 0, ]
  ill.times <- ill$time[!duplicated(ill$id)]
  # quantile knots of x: all distinct values but the smallest if few,
  # otherwise `n` (the test data have no ties among many values)
  q <- function(x, n) {
    u <- length(unique(x))
    if (u <= n + 1) u - 1 else n
  }
  n.time <- min(s$cut_time, max(1, floor(length(deaths) / 10)))
  list(
    time = q(deaths, n.time),
    treatment = q(base$treatment, s$cut_one_way),
    biomarker = q(base$biomarker, s$cut_one_way),
    grade = q(base$grade, s$cut_one_way),
    illness = min(5, 1),
    T.illness = min(s$cut_tk, length(unique(ill.times)) - 1)
  )
}

test_that("HAL knots follow the settings and the data for every kind of variable", {
  skip_if_not_installed("glmnet")
  d <- knots.data()
  base <- list(cut_one_way = 10, cut_tk = 5, cut_time = 10, cut_two_way = 3)
  grid <- c(
    list(base),
    lapply(c(2, 3, 15, 16, 17, 30), function(k) utils::modifyList(base, list(cut_one_way = k))),
    lapply(c(1, 16, 17), function(k) utils::modifyList(base, list(cut_tk = k))),
    lapply(c(1, 3, 30), function(k) utils::modifyList(base, list(cut_time = k))),
    lapply(c(1, 5, 20), function(k) utils::modifyList(base, list(cut_two_way = k)))
  )
  for (s in grid) {
    info <- paste(names(s), unlist(s), sep = " = ", collapse = ", ")
    warned <- character()
    fit <- withCallingHandlers(
      knots.fit(d, s),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_false(any(grepl("knot", warned)), info = info)
    h <- fit$hal_fits$death
    exp.k <- expected.knots(d, s)
    got.k <- vapply(names(exp.k), function(v) length(h$knots[[v]]), integer(1))
    expect_equal(got.k, unlist(exp.k)[names(got.k)], info = info)

    # The knots lie within the observed values (strictly above the smallest)
    b <- d[!duplicated(d$id), ]
    expect_true(all(h$knots$biomarker > min(b$biomarker) & h$knots$biomarker <= max(b$biomarker)), info = info)
    expect_true(all(h$knots$grade %in% 1:3), info = info)
    expect_true(all(h$knots$time > 0 & h$knots$time <= 1), info = info)
    expect_equal(h$knots$T.illness, seq_len(exp.k$T.illness), info = info)
    expect_equal(max(fit$tmp_long$T.illness), exp.k$T.illness, info = info)

    # The basis columns: every knot as a main term, and time x each other
    # variable with min(cut_two_way, knots) knots of each
    cols <- data.table::as.data.table(h$columns)
    main <- cols[is.na(var2)]
    expect_equal(nrow(main), sum(unlist(exp.k)), info = info)
    prod <- cols[!is.na(var2)]
    expect_true(all(prod$var1 == "time"), info = info)
    expect_setequal(unique(prod$var2), setdiff(names(exp.k), "time"))
    thin <- function(k) min(s$cut_two_way, k)
    expect_equal(
      nrow(prod),
      sum(vapply(setdiff(names(exp.k), "time"), function(v) thin(exp.k$time) * thin(exp.k[[v]]), numeric(1))),
      info = info
    )
    # and hal_basis_summary() reports the same
    bs <- hal_basis_summary(fit)[process == "death"]
    expect_equal(bs[match(names(exp.k), variable), knots], unname(unlist(exp.k)), info = info)
  }
})

test_that("the default HAL: continuous covariates first-order (no zero-order knots), the others as above", {
  skip_if_not_installed("glmnet")
  d <- knots.data()
  warned <- character()
  fit <- withCallingHandlers(
    fit_initial(d, models = knots.models(), tau = 1,
                hal_control = list(seed = 1, v_folds = 3, support = 0, reduce_states = FALSE)),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("knot", warned)))
  h <- fit$hal_fits$death
  expect_null(h$knots$biomarker)
  expect_length(h$knots$treatment, 1)
  expect_length(h$knots$illness, 1)
  s <- MultiStateTMLE:::.hal_control_defaults
  exp.k <- expected.knots(d, s)
  expect_equal(h$knots$T.illness, seq_len(exp.k$T.illness))
  expect_length(h$knots$time, exp.k$time)
})

test_that(".hal_check_knots() warns when an event time or a count gets fewer knots than it should", {
  settings <- list(cut_tk = 10, max_count = 5, .T_names = "T.illness", .count_names = "illness",
                   knots = list())
  d <- data.frame(T.illness = c(0, 3, 17, 17), illness = c(0, 1, 1, 2), biomarker = c(1, 2, 3, 4))
  vars <- c("T.illness", "illness", "biomarker")
  ok <- list(time = 0.5, T.illness = 1:10, illness = 1:2, biomarker = 2)
  expect_no_warning(MultiStateTMLE:::.hal_check_knots(ok, vars, d, settings, "death"))
  # as the old bug: an event time with 17 intervals got 2 knots
  bad <- utils::modifyList(ok, list(T.illness = 1:2))
  expect_warning(MultiStateTMLE:::.hal_check_knots(bad, vars, d, settings, "death"), "T.illness has 2 knots")
  bad <- utils::modifyList(ok, list(illness = 1L))
  expect_warning(MultiStateTMLE:::.hal_check_knots(bad, vars, d, settings, "death"), "illness has 1 knot ")
  # an event time that is not given zero-order knots, or has user knots: no check
  expect_no_warning(MultiStateTMLE:::.hal_check_knots(
    list(time = 0.5, biomarker = 2), vars, d,
    utils::modifyList(settings, list(knots = list(T.illness = 1, illness = 1))), "death"
  ))
})
