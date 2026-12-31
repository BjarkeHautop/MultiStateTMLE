#' Smooth functions of several targets, baseline means and rates
#'
#' Targets built from the ones [risk()] and [years_lost()] describe. Each
#' can be estimated by [tmle_estimate()], used as the exposure of
#' [calibrate()] and [intervention_curve()], and as the target of both.
#'
#' * `combine()`: a smooth function `fun` of several targets ("parts"),
#'   \eqn{\theta = g(\psi_1, \dots, \psi_K)}. Each part is estimated by its
#'   own TMLE under the same intervention and arm, and the estimate of
#'   \eqn{\theta} is `fun` of the part estimates. Its efficient influence
#'   curve is the delta method, \eqn{\sum_k \partial g / \partial\psi_k\,
#'   \phi_k}, with the gradient from `gradient` or by central differences.
#' * `baseline_mean()`: the mean of a function of the baseline covariates
#'   (and the initial state), with influence curve \eqn{x_i - \bar x}. It
#'   does not depend on the intervention or the arm.
#' * `rate()`: the rate of a process per year at risk of it,
#'   \eqn{E[N^z(\tau)] / E\int_0^\tau Y^z(t)\,dt}, where \eqn{Y^z(t)} is one
#'   while alive and in the risk set of the hazard model of `z` (its
#'   `at_risk` condition and `limit`). It is a `combine()` that the initial
#'   fit spells out: the numerator is `risk(z)`, and the time at risk is
#'   \eqn{\tau P(Y^z(0) = 1)} plus, for every process, the years lost to its
#'   jumps that enter the risk set minus those to its jumps that leave it
#'   (all jumps of a terminal process leave it). Which jumps enter or leave
#'   is read from the state space, so it holds for any risk set that the
#'   state space tracks.
#'
#' Under [calibrate()] or [intervention_curve()], the process whose
#' intensity is scaled is the one of `rate()`; for an exposure made by
#' `combine()` give it as `process` there, or here. A calibrated exposure
#' made by `combine()` may increase or decrease in the scaling; which, is
#' checked first.
#'
#' @param ... For `combine()`, the parts as named arguments, each a [risk()]
#'   or [years_lost()] of a single process or a `baseline_mean()`.
#' @param fun Function of the parts, with arguments named as them (or
#'   `...`), returning a number.
#' @param gradient Optional function with the same arguments as `fun`,
#'   returning its gradient in the order of the parts. Without it, central
#'   differences are used.
#' @param name The name of the combined target in the results.
#' @param process Optional name of the process whose intensity
#'   [calibrate()] and [intervention_curve()] scale, when this is their
#'   exposure.
#' @param formula One-sided formula of the baseline covariates, such as
#'   `~ 1 - z0` (the share not on insulin at baseline).
#' @param z The process of the rate, as a bare name or a string.
#'
#' @return `combine()` an object of class `tmle_combined`, `baseline_mean()`
#'   one of class `baseline_mean`, `rate()` one of class `tmle_rate`.
#'
#' @examples
#' fit <- fit_initial(
#'   illness_death,
#'   models = list(
#'     hazard_model(illness ~ biomarker + treatment, limit = 1),
#'     death ~ biomarker + treatment + illness,
#'     censoring ~ biomarker
#'   ),
#'   tau = 1
#' )
#'
#' # The rate of illness per year at risk of it (alive and not yet ill):
#' tmle_estimate(fit, rate(illness), scale_intensity(illness = 0.5))
#'
#' # The same written out with combine():
#' r <- combine(
#'   events = risk(illness),
#'   lost.illness = years_lost(illness),
#'   lost.death = years_lost(death, when = ~ illness == 0),
#'   fun = function(events, lost.illness, lost.death) {
#'     events / (1 - lost.illness - lost.death)
#'   },
#'   name = "rate.illness",
#'   process = "illness"
#' )
#' tmle_estimate(fit, r, scale_intensity(illness = 0.5))
#'
#' # Calibrate the intensity of illness so that its rate halves:
#' tmle_estimate(fit, risk(death), calibrate(rate(illness), relative_change(0.5)))
#' @name combined-targets
NULL

#' @rdname combined-targets
#' @export
combine <- function(..., fun, gradient = NULL, name = "combined", process = NULL) {
  parts <- list(...)
  if (length(parts) == 0) {
    stop("combine() needs at least one part.")
  }
  if (is.null(names(parts)) || any(names(parts) == "") || anyDuplicated(names(parts))) {
    stop(
      "The parts of combine() must have distinct names, ",
      "e.g. combine(events = risk(illness), ..., fun = ...)."
    )
  }
  for (k in names(parts)) {
    part <- parts[[k]]
    if (inherits(part, "tmle_target")) {
      if (length(part$processes) != 1) {
        stop(
          "Part `", k, "` of combine() has several processes; ",
          "give each process its own part."
        )
      }
    } else if (!inherits(part, "baseline_mean")) {
      stop(
        "Part `", k, "` of combine() must be given by risk(), years_lost() ",
        "or baseline_mean()."
      )
    }
  }
  checkmate::assert_function(fun)
  args <- names(formals(fun))
  if (!"..." %in% args && length(setdiff(names(parts), args)) > 0) {
    stop(
      "`fun` must have an argument for each part (or `...`); it lacks: ",
      paste(setdiff(names(parts), args), collapse = ", "),
      "."
    )
  }
  checkmate::assert_function(gradient, null.ok = TRUE)
  checkmate::assert_string(name, min.chars = 1)
  checkmate::assert_string(process, null.ok = TRUE)
  structure(
    list(
      parts = parts,
      fun = fun,
      gradient = gradient,
      name = name,
      process = process,
      estimand = "combined",
      label = NULL
    ),
    class = "tmle_combined"
  )
}

#' @rdname combined-targets
#' @export
baseline_mean <- function(formula) {
  checkmate::assert_formula(formula)
  if (length(formula) != 2) {
    stop("`formula` must be a one-sided formula, e.g. ~ 1 - z0.")
  }
  structure(
    list(formula = formula, values = NULL, estimand = "baseline_mean", label = NULL),
    class = "baseline_mean"
  )
}

#' @rdname combined-targets
#' @export
rate <- function(z) {
  if (missing(z)) {
    stop("rate() needs at least one process.")
  }
  process <- .process_names(substitute(list(z)), "rate")
  structure(list(process = process, estimand = "rate"), class = "tmle_rate")
}

#' @export
format.tmle_combined <- function(x, ...) {
  if (!is.null(x$label)) {
    return(x$label)
  }
  parts <- vapply(x$parts, format, character(1))
  paste0(
    "combine(",
    paste(paste(names(parts), "=", parts), collapse = ", "),
    ")"
  )
}

#' @export
print.tmle_combined <- function(x, ...) {
  cat("Target: ", x$name, " = ", format(x), "\n", sep = "")
  invisible(x)
}

#' @export
format.baseline_mean <- function(x, ...) {
  if (!is.null(x$label)) {
    return(x$label)
  }
  paste0("baseline_mean(", .deparse_one_line(x$formula), ")")
}

#' @export
print.baseline_mean <- function(x, ...) {
  cat("Target: ", format(x), "\n", sep = "")
  invisible(x)
}

#' @export
format.tmle_rate <- function(x, ...) {
  paste0("rate(", x$process, ")")
}

#' @export
print.tmle_rate <- function(x, ...) {
  cat("Target: ", format(x), "\n", sep = "")
  invisible(x)
}

# ---- internal: resolving, checking and fitting the new targets ----------

# Whether `x` is one of the targets of this file (not risk() or years_lost()).
.is_combined_kind <- function(x) {
  inherits(x, c("tmle_combined", "baseline_mean", "tmle_rate"))
}

# A rate() spelled out for `initial_fit` as a combine(); anything else as it is.
.resolve_parameter <- function(x, initial_fit) {
  if (inherits(x, "tmle_rate")) {
    return(.rate_combined(x$process, initial_fit))
  }
  x
}

# Check a target of any kind against `initial_fit`; risk() and years_lost()
# exactly as before.
.assert_parameter <- function(x, initial_fit, name = "target") {
  if (inherits(x, "tmle_combined")) {
    for (k in names(x$parts)) {
      if (inherits(x$parts[[k]], "tmle_target")) {
        .assert_target(x$parts[[k]], initial_fit, paste0(name, " part ", k))
      }
    }
    return(invisible(x))
  }
  if (inherits(x, "baseline_mean")) {
    return(invisible(x))
  }
  .assert_target(x, initial_fit, name)
}

# The single-quantity parameters of a target, named as in the results: one
# per process of risk() or years_lost(), the target itself otherwise.
.target_parameters <- function(target) {
  if (inherits(target, "tmle_combined")) {
    return(stats::setNames(list(target), target$name))
  }
  if (inherits(target, "baseline_mean")) {
    return(list(baseline_mean = target))
  }
  stats::setNames(
    lapply(target$processes, function(process) {
      parameter <- target
      parameter$processes <- process
      parameter
    }),
    target$processes
  )
}

# The process whose intensity calibrate() or intervention_curve() scale.
.scaled_process <- function(exposure, process = NULL) {
  if (!is.null(process)) {
    return(process)
  }
  if (inherits(exposure, "tmle_target")) {
    if (length(exposure$processes) != 1) {
      stop("`exposure` must be of a single process.")
    }
    return(exposure$processes)
  }
  if (inherits(exposure, "tmle_rate") || inherits(exposure, "tmle_combined")) {
    if (!is.null(exposure$process)) {
      return(exposure$process)
    }
  }
  stop(
    "Give `process`, the process whose intensity is scaled, for an exposure ",
    "made by combine() or baseline_mean().",
    call. = FALSE
  )
}

# The fit of a single parameter under a fixed intervention: .tmle_fixed()
# for risk() and years_lost() (as before), and the fits of this file for
# the others. All return estimate, initial_estimate, method, eic, checks and,
# with `derivative`, the derivative in the factor of that process.
.fit_parameter <- function(
  initial_fit,
  parameter,
  intervention,
  a,
  control,
  verbose,
  derivative = NULL
) {
  if (inherits(parameter, "tmle_combined")) {
    return(.fit_combined(
      initial_fit, parameter, intervention, a, control, verbose, derivative
    ))
  }
  if (inherits(parameter, "baseline_mean")) {
    return(.fit_baseline_mean(initial_fit, parameter, derivative))
  }
  .tmle_fixed(
    initial_fit,
    parameter$processes[1],
    parameter,
    intervention,
    a,
    control,
    verbose,
    derivative = derivative
  )
}

# The row of each individual's first interval in tmp_long (ordered by id
# and time), in the order of the influence curves.
.first_rows <- function(initial_fit) {
  initial_fit$tmp_long[, list(row = .I[1L]), by = "id"][["row"]]
}

# The values of a baseline_mean() for each individual.
.baseline_values <- function(initial_fit, parameter) {
  if (!is.null(parameter$values)) {
    return(as.numeric(parameter$values))
  }
  first <- initial_fit$tmp_long[.first_rows(initial_fit)]
  values <- tryCatch(
    eval(parameter$formula[[2]], first, environment(parameter$formula)),
    error = function(e) {
      stop(
        "baseline_mean(", .deparse_one_line(parameter$formula), ") could not ",
        "be evaluated in the baseline data: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
  values <- as.numeric(values)
  if (length(values) == 1) {
    values <- rep(values, nrow(first))
  }
  if (length(values) != nrow(first) || anyNA(values)) {
    stop(
      "baseline_mean(", .deparse_one_line(parameter$formula), ") must give ",
      "one non-missing number per individual.",
      call. = FALSE
    )
  }
  values
}

.fit_baseline_mean <- function(initial_fit, parameter, derivative = NULL) {
  x <- .baseline_values(initial_fit, parameter)
  n <- length(x)
  est <- mean(x)
  eic <- x - est
  se <- sqrt(mean(eic^2) / n)
  nm <- "baseline_mean"
  list(
    estimate = .wald_table(nm, est, se),
    initial_estimate = stats::setNames(est, nm),
    method = NULL,
    eic = stats::setNames(list(eic), nm),
    checks = list(
      iter = stats::setNames(0L, nm),
      eic_solved_at = stats::setNames(0, nm),
      se_initial = stats::setNames(se, nm),
      converged = stats::setNames(TRUE, nm)
    ),
    derivative = if (!is.null(derivative)) c(initial = 0, final = 0)
  )
}

# fun of the part values `values` (named by part), a finite number.
.combine_value <- function(parameter, values) {
  out <- do.call(parameter$fun, as.list(values))
  if (!is.numeric(out) || length(out) != 1 || !is.finite(out)) {
    stop(
      "`fun` of ", parameter$name, " must return a finite number; it returned ",
      paste(format(out), collapse = " "), " at ",
      paste(names(values), "=", signif(values, 4), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  as.numeric(out)
}

# The gradient of fun at `values`, from `gradient` or by central differences.
.combine_gradient <- function(parameter, values) {
  if (!is.null(parameter$gradient)) {
    g <- as.numeric(do.call(parameter$gradient, as.list(values)))
    if (length(g) != length(values) || any(!is.finite(g))) {
      stop(
        "`gradient` of ", parameter$name, " must return one finite number ",
        "per part.",
        call. = FALSE
      )
    }
    return(stats::setNames(g, names(values)))
  }
  vapply(
    stats::setNames(nm = names(values)),
    function(k) {
      h <- 1e-6 * max(1, abs(values[[k]]))
      up <- values
      down <- values
      up[[k]] <- up[[k]] + h
      down[[k]] <- down[[k]] - h
      (.combine_value(parameter, up) - .combine_value(parameter, down)) / (2 * h)
    },
    numeric(1)
  )
}

# The fit of a combine() under a fixed intervention: the TMLE of each part,
# fun of their estimates, and the delta-method influence curve. The checks
# are those of the parts together: converged if all are, the weight
# diagnostics of the first TMLE part, and a table of the parts.
.fit_combined <- function(
  initial_fit,
  parameter,
  intervention,
  a,
  control,
  verbose,
  derivative = NULL
) {
  fits <- lapply(parameter$parts, function(part) {
    .fit_parameter(
      initial_fit, part, intervention, a, control, verbose, derivative
    )
  })
  est <- vapply(fits, .point_estimate, numeric(1))
  ini <- vapply(fits, function(f) as.numeric(f$initial_estimate[1]), numeric(1))
  eics <- lapply(fits, .eic)
  n <- length(eics[[1]])
  if (any(lengths(eics) != n)) {
    stop("Internal error: the parts of ", parameter$name, " have influence ",
         "curves of different lengths.", call. = FALSE)
  }

  value <- .combine_value(parameter, est)
  grad <- .combine_gradient(parameter, est)
  eic <- Reduce(`+`, Map(function(g, e) g * e, grad, eics))
  se <- sqrt(mean(eic^2) / n)
  nm <- parameter$name

  tmle.parts <- Filter(function(f) !is.null(f$checks$weights), fits)
  checks <- if (length(tmle.parts) > 0) tmle.parts[[1]]$checks else list()
  part.check <- function(f, check, fun) fun(unlist(f$checks[[check]]))
  checks$iter <- stats::setNames(
    max(vapply(fits, part.check, numeric(1), check = "iter", fun = max)), nm
  )
  checks$eic_solved_at <- stats::setNames(
    max(vapply(fits, part.check, numeric(1), check = "eic_solved_at", fun = max)), nm
  )
  checks$converged <- stats::setNames(
    all(vapply(fits, function(f) isTRUE(all(f$checks$converged)), logical(1))), nm
  )
  checks$se_initial <- stats::setNames(se, nm)
  checks$unstable <- stats::setNames(
    any(vapply(fits, function(f) isTRUE(any(f$checks$unstable)), logical(1))), nm
  )
  fallback <- unlist(lapply(names(fits), function(k) {
    fb <- fits[[k]]$checks$fallback
    if (!is.null(fb)) paste0(k, ": ", fb)
  }))
  checks$fallback <- if (length(fallback) > 0) {
    stats::setNames(paste(fallback, collapse = "; "), nm)
  }
  checks$parts <- data.table(
    part = names(fits),
    target = vapply(parameter$parts, format, character(1)),
    estimate = est,
    se = vapply(fits, function(f) as.numeric(f$estimate$se[1]), numeric(1)),
    gradient = grad,
    converged = vapply(fits, function(f) isTRUE(all(f$checks$converged)), logical(1))
  )

  methods <- unlist(lapply(fits, function(f) f$method))

  out <- list(
    estimate = .wald_table(nm, value, se),
    initial_estimate = stats::setNames(.combine_value(parameter, ini), nm),
    method = if (length(methods) > 0) methods[[1]],
    eic = stats::setNames(list(eic), nm),
    checks = checks
  )
  if (!is.null(derivative)) {
    d <- function(which) {
      vapply(fits, function(f) as.numeric(f$derivative[[which]]), numeric(1))
    }
    out$derivative <- c(
      initial = sum(.combine_gradient(parameter, ini) * d("initial")),
      final = sum(grad * d("final"))
    )
  }
  out
}

# fit_at(alpha) of calibrate() for an exposure that decreases in alpha,
# turned into one that increases: estimate and influence curve negated.
.negate_fit <- function(fit) {
  fit$estimate <- copy(fit$estimate)
  set(fit$estimate, j = "estimate", value = -fit$estimate$estimate)
  fit$eic[[1]] <- -fit$eic[[1]]
  fit
}

# ---- rate() ---------------------------------------------------------------

# rate(z) for `initial_fit` as a combine(): risk(z) over the time at risk,
#   R = tau * P(Y(0)) + sum_p [years_lost(p | entering jumps)
#                              - years_lost(p | leaving jumps)],
# with Y the risk set of z, evaluated on the states. Censoring is not a
# process of the target and is left out.
.rate_combined <- function(z, initial_fit) {
  if (!z %in% initial_fit$process_names) {
    stop(
      "The process ", z, " in rate() is not in initial_fit, which has: ",
      paste(initial_fit$process_names, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  cens <- initial_fit$process_names[initial_fit$cens_process_id]
  if (z %in% cens) {
    stop("rate() of the censoring process is not a target.", call. = FALSE)
  }
  space <- initial_fit$state_space
  states <- space$states
  S <- nrow(states)
  at.risk <- initial_fit$at_risks[[z]]
  risk.set <- function(data) {
    if (is.null(at.risk)) {
      return(rep(TRUE, nrow(data)))
    }
    as.logical(at.risk(data))
  }
  y <- risk.set(states)
  if (length(y) != S || anyNA(y)) {
    stop("Internal error: the risk set of ", z, " on the states.", call. = FALSE)
  }
  y0 <- tryCatch(
    risk.set(initial_fit$tmp_long[.first_rows(initial_fit)]),
    error = function(e) {
      stop(
        "rate(", z, "): the risk set of ", z, " could not be evaluated at ",
        "time 0: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
  if (anyNA(y0)) {
    stop("rate(", z, "): the risk set of ", z, " at time 0 is missing for ",
         "some individuals.", call. = FALSE)
  }

  tau <- initial_fit$tau
  label <- function(what, p) {
    paste0("years_lost(", p, ", when = ", what, " the risk set of ", z, ")")
  }
  lost <- function(p, when.states, what) {
    part <- .tmle_target(p, "years_lost", NULL, FALSE)
    part$when_states <- when.states
    part$when_label <- label(what, p)
    part
  }

  events <- .tmle_target(z, "risk", NULL, FALSE)
  p0 <- baseline_mean(~ 1)
  p0$values <- as.numeric(y0)
  p0$label <- paste0("P(in the risk set of ", z, " at time 0)")
  parts <- list(events = events, at.risk.0 = p0)
  signs <- numeric()

  for (p in setdiff(initial_fit$process_names, cens)) {
    if (identical(initial_fit$process_types[[p]], "terminal")) {
      leave <- y
      enter <- rep(FALSE, S)
    } else if (p %in% names(space$jumps)) {
      jump <- space$jumps[[p]]
      if (is.matrix(jump)) {
        after <- matrix(y[jump], nrow = nrow(jump))
        varies <- apply(after, 2, function(col) any(col != col[1]))
        if (any(varies)) {
          stop(
            "rate(", z, "): whether a jump of ", p, " enters or leaves the ",
            "risk set of ", z, " depends on its time. Spell out the time at ",
            "risk with combine().",
            call. = FALSE
          )
        }
        y.after <- after[1, ]
      } else {
        y.after <- y[jump]
      }
      leave <- y & !y.after
      enter <- !y & y.after
    } else {
      # A process not in the state space does not change the state.
      next
    }
    if (any(leave)) {
      key <- paste0("lost.", p)
      parts[[key]] <- lost(p, leave, "leaving")
      signs[[key]] <- -1
    }
    if (any(enter)) {
      key <- paste0("gained.", p)
      parts[[key]] <- lost(p, enter, "entering")
      signs[[key]] <- 1
    }
  }

  time.keys <- names(signs)
  fun <- function(...) {
    v <- unlist(list(...))
    v[["events"]] / (tau * v[["at.risk.0"]] + sum(signs * v[time.keys]))
  }
  gradient <- function(...) {
    v <- unlist(list(...))
    R <- tau * v[["at.risk.0"]] + sum(signs * v[time.keys])
    rho <- v[["events"]] / R
    g <- stats::setNames(numeric(length(v)), names(v))
    g[["events"]] <- 1 / R
    g[["at.risk.0"]] <- -rho * tau / R
    g[time.keys] <- -rho * signs / R
    g
  }

  out <- combine(
    events = parts$events,
    at.risk.0 = parts$at.risk.0,
    fun = fun,
    gradient = gradient,
    name = paste0("rate.", z),
    process = z
  )
  # The time parts, added after the check of combine() (fun takes `...`).
  out$parts <- parts
  out$label <- paste0("rate(", z, ")")
  out
}
