# Stochastic interventions on the baseline treatment in the baseline setting
# (survival and competing risks, hazards given baseline covariates only),
# for a continuous, zero-inflated or binary treatment.
#
# With pi(a | L) the density of the treatment A given the covariates L:
#   shift_treatment(delta, cap)  A -> A + delta(L) if that is at most cap(L),
#                                else A (Diaz Munoz and van der Laan, 2012;
#                                Diaz and van der Laan, 2018)
#   calibrate_treatment()        the tilt with delta solved from a summary
#   tilt_treatment(delta)        pi^delta(a | L) prop. to exp(delta a) pi(a | L)
#                                (incremental; for a binary treatment the odds
#                                are multiplied by exp(delta), Kennedy, 2019)
#
# The density is fitted by the package's hazard learners: the treatment is
# the time axis and everyone has the event, so the Poisson loss is minus the
# log density and cross-validation chooses among conditional densities.
#
# Targeting iterates, until both parts of the mean of the efficient influence
# curve (EIC) are solved, between
#   hazards: lambda_j exp(eps_j c_j), c_j the clever covariate at each (a, L),
#            with r(A, L) / S_c(t- | A, L) as a weight in the loss, where
#            r = pi^delta / pi;
#   density: pi exp(eps_A H) / normalizer, H the treatment part of the EIC.
# r, H and c_j are recomputed after every update.
#
# The risks are needed at many treatment values per individual (the nodes of
# the integral over a). They are computed for blocks of individuals, replaying
# the earlier steps, so that the nodes x times arrays stay within
# control$chunk_gb.

#' Stochastic interventions on the baseline treatment
#'
#' Interventions that change the distribution of the baseline treatment
#' instead of setting it to a fixed value, for the `a` argument of
#' [tmle_estimate()]. `shift_treatment()` is for a continuous treatment, also
#' with a point mass at 0; `tilt_treatment()` is for a continuous or a binary
#' treatment. Available in the baseline setting: terminal events and
#' censoring, with hazards that depend on baseline covariates only.
#'
#' `shift_treatment()` adds `delta` to everybody's treatment, unless that would
#' pass `cap`: then it is unchanged. With a point mass at 0, those with
#' treatment 0 stay at 0.
#'
#' `tilt_treatment()`, the incremental intervention, multiplies the density of
#' the treatment given the covariates by `exp(delta * a)` and renormalizes it.
#' For a binary treatment it multiplies the odds of treatment by `exp(delta)`.
#' `delta` is per unit of the treatment; the result gives the mean treatment
#' under the intervention.
#'
#' The estimate under a shift is doubly robust. Under a tilt the treatment
#' model is always needed, also when the hazards are correct.
#'
#' `calibrate_treatment()` is the tilt whose `delta` gives a summary of the
#' treatment a chosen value: its mean (`mean`), or the proportion with at least
#' some value (`at_least` and `share`). Both increase with `delta`, so there is
#' one solution for every value between the smallest and the largest possible.
#' `delta` is estimated, and the standard errors account for it; the estimate
#' of `delta` is in the result's `calibration`. For a binary treatment, `mean`
#' is the proportion treated.
#'
#' @param mean,share The value to attain: a number, or a change from the natural
#'   course given by [relative_change()] or [absolute_change()]. `share` goes
#'   with `at_least`.
#' @param at_least With `share`: the value the treatment should be at least.
#' @param delta For `shift_treatment()`, a number, or a one-sided formula of
#'   baseline covariates, at least 0. For `tilt_treatment()`, a number.
#' @param cap The largest treatment value to shift to: a number, or a
#'   one-sided formula of baseline covariates.
#' @return An object of class `treatment_intervention`.
#' @examples
#' shift_treatment(30, cap = 600)
#' shift_treatment(~ ifelse(age > 70, 15, 30), cap = 600)
#' tilt_treatment(log(2))
#' # 20% higher mean, and 60% with at least 150:
#' calibrate_treatment(mean = relative_change(1.2))
#' calibrate_treatment(at_least = 150, share = 0.6)
#' @name stochastic-treatment
NULL

#' @rdname stochastic-treatment
#' @export
shift_treatment <- function(delta, cap = Inf) {
  for (x in list(delta, cap)) {
    if (inherits(x, "formula")) {
      if (length(x) != 2) stop("`delta` and `cap` must be numbers or one-sided formulas.", call. = FALSE)
    } else {
      checkmate::assert_number(x, lower = 0)
    }
  }
  structure(list(type = "shift", delta = delta, cap = cap), class = "treatment_intervention")
}

#' @rdname stochastic-treatment
#' @export
tilt_treatment <- function(delta) {
  checkmate::assert_number(delta, finite = TRUE)
  structure(list(type = "tilt", delta = delta), class = "treatment_intervention")
}

#' @rdname stochastic-treatment
#' @export
calibrate_treatment <- function(mean = NULL, at_least = NULL, share = NULL) {
  if (is.null(mean) == is.null(share) || is.null(at_least) != is.null(share)) {
    stop("Give either `mean`, or `at_least` and `share`.", call. = FALSE)
  }
  rule <- if (is.null(mean)) share else mean
  if (is.numeric(rule)) {
    checkmate::assert_number(rule, finite = TRUE, .var.name = if (is.null(mean)) "share" else "mean")
    rule <- .calibration_rule("level", rule)
  }
  if (!inherits(rule, "calibration_rule")) {
    stop("The value to attain must be a number, relative_change() or absolute_change().", call. = FALSE)
  }
  checkmate::assert_number(at_least, finite = TRUE, null.ok = TRUE)
  structure(list(type = "calibrate", rule = rule, at_least = at_least), class = "treatment_intervention")
}

#' @export
format.treatment_intervention <- function(x, ...) {
  f <- function(v) if (inherits(v, "formula")) .deparse_one_line(v) else format(v, digits = 4)
  if (x$type == "calibrate") {
    return(paste0("calibrated(", if (is.null(x$at_least)) "mean" else paste0("share >= ", f(x$at_least)), ": ",
                  if (x$rule$rule == "level") f(x$rule$value) else format(x$rule), ")"))
  }
  if (x$type == "tilt") {
    return(if (x$delta == 0) "natural course" else paste0("tilt(", f(x$delta), ")"))
  }
  paste0("shift(", f(x$delta), if (!identical(x$cap, Inf)) paste0(", cap = ", f(x$cap)), ")")
}

#' @export
print.treatment_intervention <- function(x, ...) {
  cat("Intervention on the baseline treatment: ", format(x), "\n", sep = "")
  invisible(x)
}

#' The density of a continuous baseline treatment
#'
#' For `treatment_model` in [fit_initial()], when the baseline treatment is
#' continuous, or continuous with a point mass at 0. Its conditional density
#' given the covariates is then estimated for [shift_treatment()] and
#' [tilt_treatment()]. The treatment itself goes into the hazard models as a
#' covariate.
#'
#' The density is written through its hazard along the treatment axis,
#' piecewise constant on `bins` bins at quantiles of the treatment, and fitted
#' with the HAL and Poisson GLM learners. A point mass at 0 is fitted by
#' logistic regression on the same formula.
#'
#' In HAL hazard models a continuous treatment gets, by default, a first-order
#' spline and no products with other covariates, also with
#' `two_way = "all"`. Use `first_order = character(0)` in `hal_control` (or in
#' the learner) to let its effect vary with the covariates.
#'
#' @param formula A two-sided formula, `treatment ~ covariates`. The treatment
#'   must be non-negative.
#' @param fit `"library"` (default) chooses by cross-validation between
#'   `"glm"`, proportional hazards along the treatment axis, and `"hal"`, with
#'   products of the treatment axis and every covariate.
#' @param bins The number of bins.
#' @param zeros Whether there is a point mass at 0. `"auto"`: if more than 1%
#'   of the values are 0.
#' @param learners Optional: a named list of [hal_learner()]s and
#'   [glm_learner()]s to choose from, instead of `fit`.
#' @param v_folds,seed The number of cross-validation folds and their seed.
#' @return An object of class `density_model`.
#' @examples
#' density_model(activity ~ age + bmi)
#' @export
density_model <- function(formula, fit = c("library", "hal", "glm"), bins = 30,
                          zeros = "auto", learners = NULL, v_folds = 5, seed = 1) {
  checkmate::assert_formula(formula)
  if (length(formula) != 3 || !is.name(formula[[2]])) {
    stop("`formula` must be two-sided with the treatment on the left, e.g. activity ~ age + bmi.",
         call. = FALSE)
  }
  fit <- match.arg(fit)
  checkmate::assert_int(bins, lower = 2)
  if (!identical(zeros, "auto")) checkmate::assert_flag(zeros)
  checkmate::assert_list(learners, names = "unique", min.len = 1, null.ok = TRUE)
  checkmate::assert_int(v_folds, lower = 2)
  checkmate::assert_int(seed)
  structure(
    list(formula = formula, fit = fit, bins = bins, zeros = zeros, learners = learners,
         v_folds = v_folds, seed = seed),
    class = "density_model"
  )
}

#' @export
print.density_model <- function(x, ...) {
  cat("Density model of the baseline treatment: ", .deparse_one_line(x$formula), " (",
      if (is.null(x$learners)) x$fit else paste(names(x$learners), collapse = ", "), ", ",
      x$bins, " bins)\n", sep = "")
  invisible(x)
}

# A number, or a one-sided formula of baseline covariates, per individual.
.baseline_value <- function(x, base, what) {
  if (inherits(x, "formula")) x <- eval(x[[2]], base, environment(x))
  x <- as.numeric(x)
  if (!length(x) %in% c(1L, nrow(base)) || anyNA(x)) {
    stop("`", what, "` must give one value without NA per individual.", call. = FALSE)
  }
  rep_len(x, nrow(base))
}

# d(a, L) of a shift for a matrix of treatment values (individuals x values):
# shifted unless that passes the cap; a point mass at 0 stays.
.shift_map <- function(a, delta, cap, atom) {
  s <- a + delta
  out <- ifelse(s <= cap, s, a)
  if (atom) out[a == 0] <- 0
  out
}

# The first row of each individual, in the order `ids`.
.baseline_rows <- function(data, ids) {
  d <- data.table::as.data.table(data)
  d <- d[order(d[["time"]])]
  d <- d[!duplicated(d[["id"]])]
  d[match(as.character(ids), as.character(d[["id"]]))]
}

# The density of the treatment of `model` (a density_model()) on `base`, one
# row per individual.
.fit_treatment_density <- function(model, base, verbose = FALSE) {
  formula <- model$formula
  name <- as.character(formula[[2]])
  atom <- model$zeros
  A <- as.numeric(base[[name]])
  n <- nrow(base)
  if (any(!is.finite(A)) || min(A) < 0) {
    stop("density_model(): the treatment ", name, " must be finite and non-negative.", call. = FALSE)
  }
  if (identical(atom, "auto")) atom <- mean(A == 0) > 0.01
  pos <- if (atom) A > 0 else rep(TRUE, n)

  #-- P(A > 0 | L) if there is an atom at 0
  q <- rep(1, n)
  if (atom) {
    f0 <- stats::update(formula, .positive ~ .)
    positive.data <- data.table::copy(base)[, .positive := as.numeric(A > 0)]
    fit0 <- stats::glm(f0, data = positive.data, family = stats::binomial())
    q <- as.numeric(stats::predict(fit0, type = "response"))
  }

  #-- bins of the positive part, at its quantiles
  x <- A[pos]
  if (data.table::uniqueN(x) < 10) {
    stop("density_model(): ", name, " has fewer than 10 distinct values; it is for a continuous treatment. ",
         "For a binary treatment use a plain formula in treatment_model.", call. = FALSE)
  }
  bins <- model$bins
  lo <- if (atom) 0 else min(x) - 1e-8 * max(1, diff(range(x)))
  edges <- unique(c(lo, stats::quantile(x, seq_len(bins - 1) / bins, names = FALSE, type = 1), max(x)))
  G <- length(edges) - 1L
  width <- diff(edges)
  own <- pmin(findInterval(x, edges, left.open = TRUE, rightmost.closed = TRUE), G)

  #-- one row per individual and bin up to their own treatment value, with
  #-- the exact time at risk in the last bin: the likelihood is the density
  vars <- all.vars(formula[[3]])
  for (v in vars) {
    if (!is.numeric(base[[v]]) && !is.logical(base[[v]])) {
      stop("density_model(): the covariate ", v, " must be numeric; code factors as 0/1 variables.", call. = FALSE)
    }
  }
  ids <- base[["id"]][pos]
  long <- data.table::data.table(row = rep(seq_along(x), own), bin = sequence(own))
  long[, `:=`(id = ids[row], tstart = edges[bin], time = pmin(edges[bin + 1L], x[row]),
              time.obs = x[row], final.time = x[row])]
  long[, delta := as.numeric(bin == own[row])]
  # only the row of the own bin has time == time.obs and the event
  long[delta == 0, time.obs := -Inf]
  for (v in vars) data.table::set(long, j = v, value = as.numeric(base[[v]][pos])[long[["row"]]])
  learners <- model$learners
  if (is.null(learners)) {
    learners <- list(
      glm = glm_learner(first_order = vars, cut_one_way = 3, cut_time = 15),
      hal = hal_learner(two_way = "time", first_order = character(0), cut_two_way = 10)
    )
    if (model$fit != "library") learners <- learners[model$fit]
  }
  hal_control <- list(library = learners, v_folds = model$v_folds, seed = model$seed)
  fit <- .fit_hal_models(
    long, list(treatment = list(delta = 1, model = stats::update(formula, .event ~ .))),
    "treatment", list(), hal_control, NULL, character(), character(), verbose
  )[["treatment"]][["fit"]]

  #-- the rate of each individual in each bin, and the bin probabilities
  rate <- matrix(0, n, G)
  new <- base[, c("id", vars), with = FALSE]
  for (v in vars) data.table::set(new, j = v, value = as.numeric(new[[v]]))
  for (b in seq_len(G)) {
    new[, tstart := edges[b]]
    rate[, b] <- exp(.hal_lp(fit, new))
  }
  cum <- cbind(0, t(apply(sweep(rate, 2, width, "*"), 1, cumsum)))
  if (G == 1) cum <- cbind(0, rate[, 1] * width)
  surv <- exp(-cum)
  p <- surv[, seq_len(G), drop = FALSE] - surv[, seq_len(G) + 1L, drop = FALSE]
  p[, G] <- surv[, G]                       # the last bin takes the tail
  nodes <- as.numeric(tapply(x, factor(own, seq_len(G)), mean))
  nodes[is.na(nodes)] <- (edges[-1] - width / 2)[is.na(nodes)]
  p <- p * q
  if (atom) {
    p <- cbind(1 - q, p)
    nodes <- c(0, nodes)
  }

  out <- structure(
    list(model = model, name = name, id = base[["id"]], A = A, p = p, nodes = nodes, atom = atom,
         edges = edges, lower = lo, q = q, rate = rate, cum = cum, fit = fit),
    class = "treatment_density"
  )
  out$log_density <- mean(log(.density_at(out, A)))
  out
}

# The density at one value per individual (at a point mass: its probability).
.density_at <- function(x, a) {
  n <- length(x$A)
  b <- pmin(findInterval(a, x$edges, left.open = TRUE), length(x$edges) - 1L)
  out <- numeric(n)
  i <- which(b >= 1 & a > x$lower)
  r <- x$rate[cbind(i, b[i])]
  out[i] <- x$q[i] * r * exp(-(x$cum[cbind(i, b[i])] + r * (a[i] - x$edges[b[i]])))
  if (x$atom) out[a == 0] <- (1 - x$q)[a == 0]
  out
}

#' @export
print.treatment_density <- function(x, ...) {
  cat("Density of ", x$name, " given baseline covariates: ", length(x$nodes), " nodes",
      if (x$atom) paste0(", with an atom at 0 (mean probability ", signif(mean(x$p[, 1]), 3), ")"),
      "\n  learner chosen: ", if (is.null(x$fit$variant)) x$model$fit else x$fit$variant,
      "; mean log density ", signif(x$log_density, 4), "\n", sep = "")
  invisible(x)
}

# The hazard increments of each cause at the treatment values `a` (a matrix
# individuals x values) of the individuals `rows` of `base`, as a list by
# cause of matrices (individuals x values, stacked by value) x times.
.hazards_at <- function(x, a, rows) {
  E <- ncol(a)
  out <- lapply(x$causes, function(cause) {
    if (x$binary) {
      h <- matrix(0, length(rows) * E, x$K)
      for (e in seq_len(E)) {
        i <- (e - 1L) * length(rows) + seq_along(rows)
        for (aa in 0:1) {
          on <- a[, e] == aa
          if (any(on)) h[i[on], ] <- x$arm[[aa + 1L]][[cause]][rows[on], , drop = FALSE]
        }
      }
      return(h)
    }
    new <- x$base[rep(rows, E)]
    data.table::set(new, j = x$A.name, value = as.numeric(a))
    fit <- x$fits[[cause]]
    dh <- x$dhazard[[cause]]
    h <- if (inherits(fit, "hal_fit")) {
      # time enters through its knots only: one prediction per interval
      iv <- if (is.null(fit$knots[["time"]])) rep(0L, x$K) else findInterval(x$tstart, fit$knots[["time"]])
      u <- unique(iv)
      lp <- vapply(u, function(k) {
        data.table::set(new, j = "tstart", value = x$tstart[match(k, iv)])
        .hal_lp(fit, new)
      }, numeric(nrow(new)))
      dim(lp) <- c(nrow(new), length(u))
      sweep(exp(lp)[, match(iv, u), drop = FALSE], 2, dh, "*")
    } else {
      outer(exp(.linear_predictor(fit, new)), dh)
    }
    .as_probabilities(h, cause, FALSE, FALSE)
  })
  stats::setNames(out, x$causes)
}

# The risk of cause j by tau and the probability of it after each time given
# survival, from the hazard increments (rows x times) of the causes.
.risk_state <- function(P, j) {
  M <- nrow(P[[1]])
  K <- ncol(P[[1]])
  S <- F <- matrix(0, M, K)
  s <- rep(1, M)
  f <- numeric(M)
  for (k in seq_len(K)) {
    tot <- numeric(M)
    for (p in P) tot <- tot + p[, k]
    f <- f + s * P[[j]][, k]
    s <- s * pmax(1 - tot, 0)
    S[, k] <- s
    F[, k] <- f
  }
  after <- (f - F) / S
  after[S <= 0] <- 0
  list(risk = f, after = after)
}

# One targeting step of all causes: P_k exp(eps_k c_k), c_k = 1{k = j} - after.
.step_hazards <- function(P, j, eps, after = .risk_state(P, j)$after) {
  for (k in seq_along(P)) {
    if (eps[k] != 0) P[[k]] <- pmin(P[[k]] * exp(eps[k] * ((names(P)[k] == j) - after)), 1)
  }
  P
}

# The TMLE of the risk of `cause` by tau under one intervention.
.tmle_stochastic_one <- function(initial_fit, cause, intervention, control, verbose) {
  tl <- initial_fit$tmp_long
  n <- initial_fit$n
  K <- nrow(tl) / n
  times <- tl[["time"]][seq_len(K)]
  if (K != round(K) || !identical(rep(times, n), tl[["time"]])) {
    stop("Internal error: the time grid must be the same for all individuals.", call. = FALSE)
  }
  wide <- function(v) matrix(v, n, K, byrow = TRUE)
  types <- initial_fit$process_types
  causes <- names(types)[types == "terminal" & initial_fit$process_deltas != 0]
  j <- cause
  first <- seq(1, by = K, length.out = n)
  base <- data.table::copy(tl[first])
  binary <- !is.null(initial_fit$treatment_model)

  #-- what the observed data contribute: events, at risk, censoring weight
  dN <- lapply(stats::setNames(nm = causes), function(k) {
    wide(tl[["delta"]] == initial_fit$process_deltas[match(k, initial_fit$process_names)])
  })
  w.obs <- wide((tl[["time"]] <= tl[["final.time"]]) * (tl[["C.1"]] == 0) / tl[["surv.0.1"]])

  #-- the treatment: observed values, nodes and their probabilities
  x <- list(causes = causes, K = K, base = base, binary = binary,
            tstart = c(0, times[-K]))
  if (binary) {
    if (intervention$type == "shift") {
      stop("A shift needs a continuous treatment; use tilt_treatment() for a binary one.", call. = FALSE)
    }
    x$arm <- lapply(0:1, function(aa) lapply(stats::setNames(nm = causes), function(k)
      wide(initial_fit$hazards[[.arm_name(aa)]][[k]][, 1])))
    A <- base[["A0.obs"]]
    g <- base[["pi.A0.1"]]
    nodes <- c(0, 1)
    p <- cbind(1 - g, g)
    atom <- FALSE
  } else {
    density <- initial_fit$treatment_density
    x$A.name <- density$name
    x$fits <- c(initial_fit$cox_fits, initial_fit$hal_fits)
    x$dhazard <- lapply(stats::setNames(nm = causes), function(k) tl[[paste0("dhazard.", k)]][seq_len(K)])
    A <- density$A
    nodes <- density$nodes
    p <- density$p
    atom <- density$atom
  }
  G <- length(nodes)
  node.a <- matrix(nodes, n, G, byrow = TRUE)

  #-- the intervention: the ratio r at the observed value, and where the
  #-- risks are needed: at d(A) and d(nodes) for a shift, at the nodes for a
  #-- tilt
  if (intervention$type == "shift") {
    delta <- .baseline_value(intervention$delta, initial_fit$treatment_density$baseline, "delta")
    cap <- .baseline_value(intervention$cap, initial_fit$treatment_density$baseline, "cap")
    if (any(delta < 0)) stop("`delta` of shift_treatment() must be at least 0.", call. = FALSE)
    a.star <- .shift_map(cbind(A, node.a), delta, cap, atom)     # d(A), d(nodes)
    dens <- .density_at(density, A)
    back <- .density_at(density, ifelse(A - delta >= 0, A - delta, -1))
    if (atom) back[A - delta == 0] <- 0                          # the atom does not move
    moved <- ifelse(A <= cap & dens > 0, back / dens, 0)         # mass shifted to A
    if (atom) moved[A == 0] <- 0
    stay <- as.numeric(A > cap - delta | (atom & A == 0))        # mass that stays at A
    if (all(delta == 0)) { moved <- rep(1, n); stay <- rep(0, n) }
  } else {
    a.star <- cbind(A, node.a)
    if (intervention$type == "calibrate") {
      # the summary g(A) at the observed values and, averaged over each bin,
      # at the nodes; theta = ref E[g(A)] + add
      g <- function(a) if (is.null(intervention$at_least)) a else as.numeric(a >= intervention$at_least)
      g.A <- g(A)
      g.node <- g(nodes)
      if (!binary && !is.null(intervention$at_least)) {
        bin <- pmax(findInterval(A, density$edges, left.open = TRUE, all.inside = TRUE), 1) + atom
        if (atom) bin[A == 0] <- 1
        v <- as.numeric(tapply(g.A, factor(bin, seq_len(G)), mean))
        g.node[!is.na(v)] <- v[!is.na(v)]
      }
      rule <- intervention$rule
      ref <- switch(rule$rule, level = 0, absolute_change = 1, relative_change = rule$value)
      add <- if (rule$rule == "relative_change") 0 else rule$value
    }
  }

  #-- F_1(tau | a, L) at a.star, in blocks of individuals, after the
  #-- targeting steps `steps` (replayed from the initial hazards)
  per.id <- (G + 1) * K * 8 * (2 * length(causes) + 4) / 1024^3
  blocks <- split(seq_len(n), ceiling(seq_len(n) / max(1, floor(control$chunk_gb / per.id))))
  risks_at <- function(steps) {
    out <- matrix(0, n, G + 1)
    for (rows in blocks) {
      P <- .hazards_at(x, a.star[rows, , drop = FALSE], rows)
      for (eps in steps) P <- .step_hazards(P, j, eps)
      out[rows, ] <- .risk_state(P, j)$risk
    }
    out
  }

  #-- calibration: the delta at which the summary is theta, for the density p
  log.size <- max(abs(nodes - mean(A)))
  tilted_by <- function(p, delta) {
    u <- p * matrix(exp(delta * nodes - max(delta * nodes)), n, G, byrow = TRUE)
    u / rowSums(u)
  }
  solve_delta <- function(p) {
    theta <- ref * mean(p %*% g.node) + add
    f <- function(delta) mean(tilted_by(p, delta) %*% g.node) - theta
    lim <- 30 / log.size
    if (!(f(-lim) < 0 && f(lim) > 0)) {
      stop("calibrate_treatment(): the value ", signif(theta, 4), " cannot be attained by a tilt; it gives values ",
           "between about ", signif(f(-lim) + theta, 3), " and ", signif(f(lim) + theta, 3), ".", call. = FALSE)
    }
    stats::uniroot(f, c(-lim, lim), tol = 1e-10 / log.size)$root
  }

  #-- everything that depends on the current hazards and density
  state <- function(P.obs, risks, p, moved) {
    obs <- .risk_state(P.obs, j)
    if (intervention$type == "shift") {
      r <- moved + stay
      Q <- rowSums(p * risks[, -1, drop = FALSE])
      H.node <- risks[, -1, drop = FALSE] - Q
      H <- risks[, 1] - Q
    } else {
      delta <- if (intervention$type == "calibrate") solve_delta(p) else intervention$delta
      e.A <- exp(delta * (A - mean(A)))                          # centred: no overflow
      e.node <- exp(delta * (nodes - mean(A)))
      M <- as.numeric(p %*% e.node)
      r <- e.A / M
      r.node <- outer(1 / M, e.node)
      Q <- rowSums(p * r.node * risks[, -1, drop = FALSE])
      H.node <- r.node * (risks[, -1, drop = FALSE] - Q)
      H <- r * (risks[, 1] - Q)
    }
    D.T <- 0
    for (k in causes) D.T <- D.T + rowSums(w.obs * ((k == j) - obs$after) * (dN[[k]] - P.obs[[k]]))
    psi <- mean(Q)
    eic <- cbind(T = r * D.T, A = H, L = Q - psi)
    out <- list(obs = obs, r = r, Q = Q, H = H, H.node = H.node, psi = psi)
    if (intervention$type != "shift") {
      out$e.node <- e.node
    }
    if (intervention$type == "calibrate") {
      # the summary under the tilt minus theta: its EIC, in the treatment
      # part (H2, a score of the density) and the part of L
      pd <- p * r.node
      g1 <- as.numeric(pd %*% g.node)
      g0 <- as.numeric(p %*% g.node)
      out$H2 <- r * (g.A - g1) - ref * (g.A - g0)
      out$H2.node <- r.node * outer(-g1, g.node, "+") - ref * outer(-g0, g.node, "+")
      cal.L <- g1 - mean(g1) - ref * (g0 - mean(g0))
      # derivatives in delta: mean covariances under the tilt
      a1 <- as.numeric(pd %*% nodes)
      d.psi <- mean(as.numeric((pd * risks[, -1, drop = FALSE]) %*% nodes) - a1 * Q)
      d.g <- mean(as.numeric(pd %*% (g.node * nodes)) - a1 * g1)
      kappa <- d.psi / d.g
      eic[, "A"] <- eic[, "A"] - kappa * out$H2
      eic[, "L"] <- eic[, "L"] - kappa * cal.L
      out$calibration <- list(delta = delta, delta.eic = -(out$H2 + cal.L) / d.g, attained = mean(g1),
                              attained.eic = ref * (g.A - mean(g0)), natural = mean(g0), kappa = kappa)
      out$pn2 <- c(mean(out$H2), stats::sd(out$H2 + cal.L) / sqrt(n))
    }
    out$eic <- eic
    out$pn <- colMeans(eic)
    out$se <- sqrt(mean(rowSums(eic)^2) / n)
    out
  }
  # the root of a decreasing function of eps
  solve_eps <- function(f, size) {
    if (!is.finite(size) || size < 1e-10) return(0)
    lim <- 5 / size
    tryCatch(stats::uniroot(f, c(-lim, lim), extendInt = "downX", tol = 1e-12)$root,
             error = function(e) { warning("A targeting step failed: ", conditionMessage(e), call. = FALSE); 0 })
  }

  # the maximum likelihood step of the density along two directions (Newton)
  solve_eps2 <- function(p, H, H.node) {
    loglik <- function(e) {
      u <- e[1] * H.node[[1]] + e[2] * H.node[[2]]
      top <- apply(u, 1, max)
      w <- p * exp(u - top)
      s <- rowSums(w)
      list(value = sum(H %*% e) - sum(top + log(s)), p = w / s)
    }
    e <- c(0, 0)
    now <- loglik(e)
    for (k in 1:50) {
      m <- vapply(H.node, function(h) rowSums(now$p * h), numeric(n))
      score <- colSums(H - m)
      V <- matrix(0, 2, 2)
      for (a in 1:2) for (b in 1:2) V[a, b] <- sum(rowSums(now$p * H.node[[a]] * H.node[[b]]) - m[, a] * m[, b])
      size <- sqrt(pmax(diag(V), 1e-300))
      if (max(abs(score) / size) < 1e-9) break
      step <- tryCatch(solve(V, score), error = function(err) score / size^2 / 2)
      repeat {
        new <- loglik(e + step)
        if (is.finite(new$value) && new$value >= now$value - 1e-12 * abs(now$value)) break
        step <- step / 2
        if (max(abs(step) * size) < 1e-12) { new <- now; step <- c(0, 0); break }
      }
      e <- e + step
      now <- new
      if (all(step == 0)) break
    }
    now$p
  }

  P.obs <- .hazards_at(x, cbind(A), seq_len(n))
  steps <- list()
  risks <- risks_at(steps)
  if (intervention$type != "shift") moved <- NULL
  st <- st0 <- state(P.obs, risks, p, moved)
  # much smaller than the SE of the risk, since the contrasts with the natural
  # course can have a several times smaller SE
  tol <- 0.05 * control$conv_const / log(n)
  solved <- function(s) {
    all(abs(s$pn[c("T", "A")]) <= tol * st0$se) && (is.null(s$pn2) || abs(s$pn2[1]) <= tol * max(s$pn2[2], 1e-6 * stats::sd(A)))
  }
  path <- data.table::data.table(iter = 0L, estimate = st$psi, pn.T = st$pn[["T"]], pn.A = st$pn[["A"]], eps.A = NA_real_)
  it <- 0L
  while (!solved(st) && it < control$max_iter) {
    it <- it + 1L
    #-- 1. the hazards, each cause from its own score
    eps <- vapply(causes, function(k) {
      cl <- (k == j) - st$obs$after
      w <- st$r * w.obs * cl
      solve_eps(function(e) sum(w * (dN[[k]] - pmin(P.obs[[k]] * exp(e * cl), 1))), max(abs(cl)))
    }, numeric(1))
    P.obs <- .step_hazards(P.obs, j, eps, st$obs$after)
    steps <- c(steps, list(eps))
    risks <- risks_at(steps)
    st <- state(P.obs, risks, p, moved)
    #-- 2. the density, with H at the new hazards
    if (intervention$type == "calibrate") {
      p <- solve_eps2(p, cbind(st$H, st$H2), list(st$H.node, st$H2.node))
      eps.A <- NA_real_
    } else {
      tilted <- function(e) {
        u <- e * st$H.node
        u <- p * exp(u - apply(u, 1, max))
        u / rowSums(u)
      }
      eps.A <- solve_eps(function(e) sum(st$H - rowSums(tilted(e) * st$H.node)), max(abs(st$H.node)))
      p <- tilted(eps.A)
    }
    if (intervention$type == "shift") {
      # the ratio after the update: pi(A - delta) and pi(A) have moved
      # with H at d(A - delta) = A and at d(A)
      F.A <- .risk_state(P.obs, j)$risk
      moved <- moved * exp(eps.A * (F.A - risks[, 1]))
    }
    st <- state(P.obs, risks, p, moved)
    path <- rbind(path, data.table::data.table(iter = it, estimate = st$psi, pn.T = st$pn[["T"]],
                                               pn.A = st$pn[["A"]], eps.A = eps.A))
    if (verbose) message(sprintf("iteration %d: estimate %.5f, mean EIC %.1e (hazards), %.1e (density)",
                                 it, st$psi, st$pn[["T"]], st$pn[["A"]]))
  }
  converged <- solved(st)
  if (!converged) {
    if (control$not_converged == "error") {
      stop("The targeting did not converge for ", format(intervention), ".", call. = FALSE)
    }
    warning("The targeting did not solve the EIC equation for ", format(intervention), " in ", it,
            " iterations (mean in SE: ", signif(abs(sum(st$pn)) / st$se, 2), ").", call. = FALSE)
  }
  mean.a <- if (intervention$type == "shift") mean(rowSums(p * a.star[, -1, drop = FALSE])) else
    mean(as.numeric(p %*% (st$e.node * nodes)) / as.numeric(p %*% st$e.node))
  if (!converged && control$not_converged == "na") st$psi <- st$se <- NA_real_
  list(psi = st$psi, se = st$se, initial = st0$psi, eic = rowSums(st$eic), converged = converged,
       iter = it, path = path, components = rbind(initial = st0$pn, final = st$pn),
       mean_ratio = mean(st$r), max_ratio = max(st$r), ess = sum(st$r)^2 / sum(st$r^2) / n,
       mean_treatment = mean.a, calibration = st$calibration)
}

# tmle_estimate() with `a` a treatment_intervention or a list of them: the
# risks under each and under the natural course, and the contrasts.
.tmle_stochastic <- function(initial_fit, target, a, control, verbose) {
  .assert_baseline_fit(initial_fit, "A stochastic intervention on the baseline treatment")
  if (target$estimand != "risk" || !is.null(target$when) || target$only_first) {
    stop("Under a stochastic intervention on the treatment, the target must be risk() of one or ",
         "more terminal events.", call. = FALSE)
  }
  if (is.null(initial_fit$treatment_model) && is.null(initial_fit$treatment_density)) {
    stop("A stochastic intervention on the treatment needs a treatment_model in fit_initial(): ",
         "density_model() for a continuous treatment, a formula for a binary one.", call. = FALSE)
  }
  if (!is.null(initial_fit$treatment_model) && !all(0:1 %in% initial_fit$arms)) {
    stop("A stochastic intervention on a binary treatment needs both arms in fit_initial().", call. = FALSE)
  }
  if (inherits(a, "treatment_intervention")) a <- list(a)
  is.natural <- vapply(a, function(x) x$type == "tilt" && x$delta == 0, logical(1))
  a <- c(a[!is.natural], list(tilt_treatment(0)))
  labels <- vapply(a, format, character(1))
  given <- names(a)
  if (!is.null(given)) labels <- ifelse(given == "", labels, given)
  if (anyDuplicated(labels)) stop("The interventions in `a` must differ.", call. = FALSE)
  z <- stats::qnorm(0.975)
  fits <- lapply(stats::setNames(nm = target$processes), function(j) {
    stats::setNames(lapply(a, function(x) .tmle_stochastic_one(initial_fit, j, x, control, verbose)), labels)
  })
  natural <- length(a)
  estimate <- data.table::rbindlist(lapply(names(fits), function(j) {
    data.table::rbindlist(lapply(labels, function(l) {
      f <- fits[[j]][[l]]
      data.table::data.table(target = j, intervention = l, estimate = f$psi, se = f$se,
                             lower = f$psi - z * f$se, upper = f$psi + z * f$se,
                             initial = f$initial, converged = f$converged)
    }))
  }))
  contrasts <- data.table::rbindlist(lapply(names(fits), function(j) {
    data.table::rbindlist(lapply(labels[-natural], function(l) {
      f <- fits[[j]][[l]]
      f0 <- fits[[j]][[natural]]
      n <- length(f$eic)
      dif <- f$psi - f0$psi
      se <- sqrt(mean((f$eic - f0$eic)^2) / n)
      ratio <- f$psi / f0$psi
      se.log <- sqrt(mean((f$eic / f$psi - f0$eic / f0$psi)^2) / n)
      data.table::data.table(
        target = j, intervention = l, contrast = c("difference", "ratio"),
        estimate = c(dif, ratio), se = c(se, ratio * se.log),
        lower = c(dif - z * se, ratio * exp(-z * se.log)), upper = c(dif + z * se, ratio * exp(z * se.log))
      )
    }))
  }))
  calibration <- data.table::rbindlist(lapply(names(fits), function(j) {
    data.table::rbindlist(lapply(labels, function(l) {
      cal <- fits[[j]][[l]]$calibration
      if (is.null(cal)) return(NULL)
      se <- sqrt(mean(cal$delta.eic^2) / length(cal$delta.eic))
      data.table::data.table(target = j, intervention = l, delta = cal$delta, se = se,
                             lower = cal$delta - z * se, upper = cal$delta + z * se,
                             natural = cal$natural, attained = cal$attained,
                             attained_se = sqrt(mean(cal$attained.eic^2) / length(cal$attained.eic)))
    }))
  }))
  one <- fits[[1]]
  get <- function(what) vapply(one, `[[`, numeric(1), what)
  eic <- do.call(cbind, lapply(fits, function(f) vapply(f, `[[`, numeric(initial_fit$n), "eic")))
  colnames(eic) <- paste(rep(names(fits), each = length(a)), rep(labels, length(fits)), sep = ": ")
  structure(
    list(
      estimate = estimate, contrasts = contrasts, target = target, a = stats::setNames(a, labels),
      method = "tmle", eic = eic, calibration = if (nrow(calibration) > 0) calibration,
      checks = list(
        # the same for every target before targeting; here at the first one
        treatment = data.table::data.table(
          intervention = labels, mean_treatment = get("mean_treatment"), effective_fraction = get("ess"),
          max_ratio = get("max_ratio"), mean_ratio = get("mean_ratio")
        ),
        iter = lapply(fits, function(f) vapply(f, `[[`, numeric(1), "iter")),
        path = lapply(fits, function(f) lapply(f, `[[`, "path")),
        components = lapply(fits, function(f) lapply(f, `[[`, "components")),
        density = initial_fit$treatment_density
      )
    ),
    class = "tmle_stochastic"
  )
}

#' @export
print.tmle_stochastic <- function(x, ...) {
  cat("TMLE of ", format(x$target), " under stochastic interventions on the baseline treatment\n\n", sep = "")
  print(x$estimate)
  if (nrow(x$contrasts) > 0) {
    cat("\nAgainst the natural course:\n")
    print(x$contrasts)
  }
  if (!is.null(x$calibration)) {
    cat("\nCalibration (the summary of the treatment in the natural course and attained):\n")
    print(x$calibration)
  }
  cat("\nThe treatment under each intervention:\n")
  print(x$checks$treatment[, c("intervention", "mean_treatment", "effective_fraction", "max_ratio")])
  cat("\nTargeting: ", if (all(x$estimate$converged)) "converged" else "NOT converged",
      " (at most ", max(unlist(x$checks$iter)), " iterations)\n", sep = "")
  invisible(x)
}

#' @export
coef.tmle_stochastic <- function(object, ...) {
  stats::setNames(object$estimate$estimate, paste(object$estimate$target, object$estimate$intervention, sep = ": "))
}
