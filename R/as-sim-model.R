#' Build a simulation model from an initial fit
#'
#' Turns the Cox models of an [fit_initial()] fit into a
#' [simevent::sim_model()], with [simevent::sim_model_from_fits()], so data
#' resembling the observed data can be simulated with
#' [simevent::simulate_events()], e.g. to check an estimator where the truth
#' is known. The process types and limits are taken from the fit.
#'
#' Covariates are resampled from `data`, one row per individual. A process
#' that a hazard depends on enters it as in the fit, through the terms of
#' its number of jumps so far. A process that jumps at most once in the data
#' (type `"one_jump"`) can jump at most once in the simulation too. Each of
#' the fit's `state_variables` becomes a [simevent::sim_mark()] that starts
#' at its `start` and is set by its rules, so the simulated data has a column
#' with its value after each event, which [fit_initial()] ignores.
#'
#' Fits with an `at_risk` condition in a [hazard_model()], or with
#' `event_time()` covariates, are not supported.
#'
#' @param fit An initial fit, as returned by [fit_initial()].
#' @param data The `data` that `fit` was fitted to, to resample covariates
#'   from.
#'
#' @return A [simevent::sim_model()].
#' @examples
#' \donttest{
#' if (requireNamespace("simevent", quietly = TRUE)) {
#'   fit <- fit_initial(
#'     illness_death,
#'     models = list(
#'       hazard_model(illness ~ biomarker + treatment, limit = 1),
#'       death ~ biomarker + treatment + illness,
#'       censoring ~ biomarker
#'     ),
#'     tau = 1
#'   )
#'   model <- as_sim_model(fit, illness_death)
#'   simulated <- simevent::simulate_events(model, n = 500, seed = 1)
#'   head(simulated)
#' }
#' }
#' @export
as_sim_model <- function(fit, data) {
  checkmate::assert_class(fit, "initial_fit")
  checkmate::assert_data_frame(data, min.rows = 1)
  if (!requireNamespace("simevent", quietly = TRUE)) {
    stop("as_sim_model() requires the simevent package.")
  }

  if (length(fit$hal_fits) > 0) {
    stop(
      "as_sim_model() needs Cox fits, but these processes are fitted ",
      "with fit = \"hal\": ",
      paste(names(fit$hal_fits), collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  processes <- fit$processes
  custom <- processes$name[vapply(
    fit$models[processes$name],
    function(model) !is.null(model$at_risk),
    logical(1)
  )]
  if (length(custom) > 0) {
    stop(
      "as_sim_model() can't simulate a process with an `at_risk` ",
      "condition, which simevent has no counterpart for: ",
      paste(custom, collapse = ", "),
      "."
    )
  }
  # Variables of the fits that are neither data columns nor processes are
  # the jump time variables T.<name> of event_time().
  fit_vars <- unique(unlist(lapply(
    fit$cox_fits,
    function(cox) all.vars(stats::delete.response(stats::terms(cox)))
  )))
  unknown <- setdiff(
    fit_vars,
    c(names(data), processes$name, names(fit$state_variables))
  )
  if (length(unknown) > 0) {
    stop(
      "as_sim_model() can't simulate a fit with event_time() covariates (",
      paste(unknown, collapse = ", "),
      "), which simevent has no counterpart for."
    )
  }

  censoring <- processes$name[fit$process_deltas == 0]
  types <- stats::setNames(
    ifelse(processes$type == "terminal", "terminal", "transient"),
    processes$name
  )
  types[censoring] <- "censoring"
  limits <- unlist(lapply(
    stats::setNames(nm = processes$name[types == "transient"]),
    function(name) {
      limit <- fit$models[[name]]$limit
      if (
        is.null(limit) && processes$type[processes$name == name] == "one_jump"
      ) {
        limit <- 1
      }
      limit
    }
  ))
  if (is.null(limits)) {
    limits <- numeric()
  }

  transient <- names(types)[types == "transient"]
  model <- simevent::sim_model_from_fits(
    lapply(fit$cox_fits, .factor_terms_as_indicators),
    data,
    types,
    limits,
    marks = Map(
      .state_variable_mark,
      fit$state_variables,
      names(fit$state_variables),
      MoreArgs = list(transient = transient)
    )
  )
  model
}

# The simevent::sim_mark() of state variable `variable` (named `name`):
# drawn at its start, and set by the rule of each process in `transient`
# that fires. Rules for terminal processes are left out, as follow-up ends
# at their events.
.state_variable_mark <- function(variable, name, transient) {
  update <- intersect(names(variable$rules), transient)
  if (length(update) == 0) {
    stop(
      "as_sim_model() can't simulate the state variable ",
      name,
      ", which only has rules for processes that end follow-up.",
      call. = FALSE
    )
  }
  draw <- function(value, event) {
    for (process in unique(event)) {
      jumps <- event == process
      value[jumps] <- .apply_rule(variable, name, process, value[jumps])
    }
    value
  }
  simevent::sim_mark(
    init = .state_variable_init(variable$start),
    update = update,
    draw = draw
  )
}

# A simevent::sim_mark() init function giving `start` for each of N
# individuals: a number, or a formula of covariates, which become the
# arguments of the function.
.state_variable_init <- function(start) {
  if (is.numeric(start)) {
    return(function(N) rep(start, N))
  }
  covariates <- all.vars(start)
  init <- function() NULL
  formals(init) <- c(
    alist(N = ),
    stats::setNames(rep(alist(x = ), length(covariates)), covariates)
  )
  body(init) <- bquote(rep_len(as.numeric(.(start[[2]])), N))
  environment(init) <- environment(start)
  init
}

# A Cox fit with the coefficients of each level of a factor term, such as
# `factor(pmin(relapse, 3))1`, named as the indicator of that level,
# `I(pmin(relapse, 3) == 1)`, which simevent can simulate.
.factor_terms_as_indicators <- function(fit) {
  term.vars <- rownames(attr(stats::terms(fit), "factors"))
  factors <- term.vars[grepl("^(as\\.)?factor\\(", term.vars)]
  if (length(factors) == 0) {
    return(fit)
  }
  rename <- function(part) {
    for (factor.term in factors) {
      if (startsWith(part, factor.term) && nchar(part) > nchar(factor.term)) {
        level <- substring(part, nchar(factor.term) + 1)
        value <- suppressWarnings(as.numeric(level))
        level.expr <- if (is.na(value)) deparse(level) else level
        inner <- .deparse_one_line(str2lang(factor.term)[[2]])
        return(paste0("I(", inner, " == ", level.expr, ")"))
      }
    }
    part
  }
  names(fit$coefficients) <- vapply(
    strsplit(names(fit$coefficients), ":", fixed = TRUE),
    function(parts) paste(vapply(parts, rename, character(1)), collapse = ":"),
    character(1)
  )
  fit
}
