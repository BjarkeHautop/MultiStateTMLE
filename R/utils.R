# Defaults for the `control` argument of fit_initial().
.fit_control_defaults <- list(
  use_exponential = FALSE,
  reduced_weights = "none",
  reduced_censoring = NULL,
  sl_library = c("SL.mean", "SL.glm", "SL.glm.interaction", "SL.gam"),
  treatment_sl_library = NULL,
  treatment_sl_folds = 10
)

# Defaults for the `control` argument of tmle_estimate().
.tmle_control_defaults <- list(
  one_step = FALSE,
  block_size = 1,
  target_by_state = NULL,
  fallback_by_state = TRUE,
  step_control = TRUE,
  lazy_by_state = TRUE,
  conv_const = 1,
  max_iter = 10,
  min_iter = 0,
  truncate_weights = Inf,
  reduced_weights = FALSE,
  chunk_rows = NULL,
  chunk_gb = 1,
  derivative = "finite_difference",
  targeting = "iterative",
  step_size = 0.1,
  max_steps = 500,
  weighted_norm = "Sigma",
  sigma_floor = 1e-3,
  not_converged = "warn",
  line_search = FALSE,
  skip_solved = FALSE,
  step_growth = 1.25,
  max_jump = 0.5,
  band_draws = 10000,
  min_nuisance = 1e-3,
  positivity_bound = NULL,
  calibration_tolerance = NULL,
  calibration_final_step = TRUE
)

# Validate the `control` argument of tmle_estimate() and fill in its
# defaults.
.tmle_control <- function(control) {
  checkmate::assert_list(control, names = "unique")
  checkmate::assert_subset(names(control), names(.tmle_control_defaults))
  control <- utils::modifyList(.tmle_control_defaults, control)
  checkmate::assert_flag(control$one_step, .var.name = "control$one_step")
  checkmate::assert_count(
    control$block_size,
    positive = TRUE,
    .var.name = "control$block_size"
  )
  checkmate::assert_flag(
    control$target_by_state,
    null.ok = TRUE,
    .var.name = "control$target_by_state"
  )
  checkmate::assert_flag(
    control$fallback_by_state,
    .var.name = "control$fallback_by_state"
  )
  checkmate::assert_flag(
    control$lazy_by_state,
    .var.name = "control$lazy_by_state"
  )
  checkmate::assert_number(
    control$conv_const,
    lower = .Machine$double.eps,
    finite = TRUE,
    .var.name = "control$conv_const"
  )
  checkmate::assert_count(
    control$max_iter,
    positive = TRUE,
    .var.name = "control$max_iter"
  )
  checkmate::assert_count(control$min_iter, .var.name = "control$min_iter")
  checkmate::assert_choice(
    control$derivative,
    c("finite_difference", "analytic", "both"),
    .var.name = "control$derivative"
  )
  checkmate::assert_choice(
    control$targeting,
    c("iterative", "one_step_tmle"),
    .var.name = "control$targeting"
  )
  checkmate::assert_number(control$step_size, lower = 1e-8, finite = TRUE,
                           .var.name = "control$step_size")
  checkmate::assert_count(control$max_steps, positive = TRUE,
                          .var.name = "control$max_steps")
  checkmate::assert_choice(control$weighted_norm, c("Sigma", "sigma", "none"),
                           .var.name = "control$weighted_norm")
  checkmate::assert_flag(control$line_search, .var.name = "control$line_search")
  checkmate::assert_flag(control$skip_solved, .var.name = "control$skip_solved")
  checkmate::assert_number(control$sigma_floor, lower = 0, upper = 1,
                           .var.name = "control$sigma_floor")
  checkmate::assert_choice(control$not_converged, c("warn", "error", "na"),
                           .var.name = "control$not_converged")
  checkmate::assert_number(control$step_growth, lower = 1, finite = TRUE,
                           .var.name = "control$step_growth")
  checkmate::assert_number(control$max_jump, lower = 0, .var.name = "control$max_jump")
  checkmate::assert_count(control$band_draws, positive = TRUE,
                          .var.name = "control$band_draws")
  checkmate::assert_number(control$min_nuisance, lower = 0, upper = 1,
                           .var.name = "control$min_nuisance")
  if (!is.null(control$positivity_bound) && !identical(control$positivity_bound, "adaptive")) {
    checkmate::assert_number(control$positivity_bound, lower = 0, upper = 1,
                             .var.name = "control$positivity_bound")
  }
  checkmate::assert_number(
    control$chunk_rows,
    lower = 1,
    null.ok = TRUE,
    .var.name = "control$chunk_rows"
  )
  checkmate::assert_number(
    control$chunk_gb,
    lower = 1e-6,
    finite = TRUE,
    .var.name = "control$chunk_gb"
  )
  checkmate::assert_number(
    control$truncate_weights,
    lower = .Machine$double.eps,
    .var.name = "control$truncate_weights"
  )
  checkmate::assert_flag(
    control$reduced_weights,
    .var.name = "control$reduced_weights"
  )
  checkmate::assert_number(
    control$calibration_tolerance,
    lower = .Machine$double.eps,
    finite = TRUE,
    null.ok = TRUE,
    .var.name = "control$calibration_tolerance"
  )
  checkmate::assert_flag(
    control$calibration_final_step,
    .var.name = "control$calibration_final_step"
  )
  control
}

# Defaults for the `hal_control` argument of fit_initial().
# See the HAL section of fit_initial() and R/fit-initial-hal.R.
.hal_control_defaults <- list(
  # basis
  cut_time = 20,
  events_per_time_knot = 10,
  cut_one_way = 15,
  knots = list(),
  two_way = "time",
  cut_two_way = 5,
  screen_two_way = FALSE,
  max_count = 5,
  cut_tk = 10,
  linear = NULL,
  first_order = "continuous",
  spline = NULL,
  terms = NULL,
  support = 0.01,
  reduce_states = TRUE,
  drop = NULL,
  # penalty
  penalty = "lasso",
  relax_states = FALSE,
  penalize_time = 0,
  penalize_treatment = FALSE,
  npenalize_vars = "states",
  standardize = TRUE,
  lambda = c(
    (9:1) / 10,
    (9:2) / 10^2,
    seq(1 / 10^2, 1 / 10^5, length = 100)
  ),
  maxit = 10000,
  max_gb = 8,
  # cross-validation
  v_folds = 10,
  event_dependent_cv = FALSE,
  reduce_seed_dependence = 1,
  seed = NULL,
  library = NULL
)

# Named HAL variants, usable as entries of hal_control$library (chosen by
# cross-validation for each process), after make.hal() of the old
# prepare.initial():
# * complexity levels of the one-way basis and the counts: "low", "medium",
#   "high" (the old components' complexity: 10, 20, 35 knots per covariate;
#   counts up to 1, 3, 10), with the default products (time x each variable);
# * the old named specifications: "default" (medium, with products of time
#   with the history and the treatment and of pairs of baseline covariates,
#   10 knots each: two_way = "history"), "no.interactions" (medium, no
#   products) and "baseline" (no basis from the counts: max_count = 0, no
#   products).
.hal_presets <- list(
  low = list(cut_one_way = 10, max_count = 1),
  medium = list(cut_one_way = 20, max_count = 3),
  high = list(cut_one_way = 35, max_count = 10),
  default = list(cut_one_way = 20, max_count = 3, two_way = "history", cut_two_way = 10),
  no.interactions = list(cut_one_way = 20, max_count = 3, two_way = NULL),
  baseline = list(cut_one_way = 20, max_count = 0, two_way = NULL)
)

# Bring one entry of .fit_initial_impl()'s `fit_types`,
# list(delta, model, fit, at_risk, limit), to the internal form
# list(delta, model, fit, at.risk), where `model` is the string
# "Surv(tstart,tstop,delta==<delta>)~<covariates>" without whitespace, as
# the string manipulations on it in fit_initial() expect.
.normalize_fit_type <- function(spec, name) {
  var_name <- paste0("fit_types[[\"", name, "\"]]")
  checkmate::assert_list(spec, names = "unique", .var.name = var_name)
  checkmate::assert_subset(
    names(spec),
    c("delta", "model", "fit", "at_risk", "limit"),
    .var.name = paste0("names(", var_name, ")")
  )
  checkmate::assert_int(
    spec$delta,
    lower = 0,
    .var.name = paste0(var_name, "$delta")
  )
  checkmate::assert_formula(spec$model, .var.name = paste0(var_name, "$model"))
  checkmate::assert_count(
    spec$limit,
    positive = TRUE,
    null.ok = TRUE,
    .var.name = paste0(var_name, "$limit")
  )
  if (length(spec$model) != 2) {
    stop(
      var_name,
      "$model must be a one-sided formula of the covariates, ",
      "e.g. ~ biomarker; the response is built from `delta`."
    )
  }
  spec$model <- .surv_formula(spec$model[[2]], spec$delta)
  if (is.null(spec$fit)) {
    spec$fit <- "cox"
  }
  checkmate::assert_choice(
    spec$fit,
    c("cox", "hal"),
    .var.name = paste0(var_name, "$fit")
  )
  if (!is.null(spec$at_risk)) {
    checkmate::assert_function(
      spec$at_risk,
      .var.name = paste0(var_name, "$at_risk")
    )
    spec$at.risk <- spec$at_risk
    spec$at_risk <- NULL
  }
  spec
}

# The number of mirai daemons the user has set with mirai::daemons(), or 1 if
# none, in which case the computations run sequentially.
.n_workers <- function() {
  if (!mirai::daemons_set()) {
    return(1L)
  }
  max(1L, mirai::status()$connections)
}

# lapply(X, FUN, ...) on the user's mirai daemons, in one chunk of X per
# daemon, or sequentially if none are set. The daemons run the installed
# MultiStateTMLE.
.parallel_lapply <- function(X, FUN, ...) {
  n <- .n_workers()
  if (n <= 1 || length(X) <= 1) {
    return(lapply(X, FUN, ...))
  }
  out <- mirai::collect_mirai(
    mirai::mirai_map(
      .chunks(X, n),
      .lapply_chunk,
      .args = list(FUN = FUN, ...)
    ),
    options = ".stop"
  )
  unlist(out, recursive = FALSE)
}

# `x` split into at most `n` runs of consecutive elements of about equal
# length, as an unnamed list.
.chunks <- function(x, n) {
  n <- max(1L, min(n, length(x)))
  unname(split(x, ceiling(seq_along(x) * n / length(x))))
}

.lapply_chunk <- function(chunk, FUN, ...) {
  lapply(chunk, FUN, ...)
}

# A language object, such as a formula, as a single string.
.deparse_one_line <- function(x) {
  paste(deparse(x, width.cutoff = 500L), collapse = "")
}

# The estimate table of the result objects: one row per target with the
# estimate, its standard error and a 95% Wald confidence interval.
.wald_table <- function(target, estimate, se) {
  z <- stats::qnorm(0.975)
  data.table(
    target = target,
    estimate = estimate,
    se = se,
    lower = estimate - z * se,
    upper = estimate + z * se
  )
}

# The point estimate of a tmle_estimate() or .tmle_fixed() fit.
.point_estimate <- function(fit) {
  as.numeric(fit[["estimate"]][["estimate"]][1])
}

# The efficient influence curve of a tmle_estimate() or .tmle_fixed() fit.
.eic <- function(fit) {
  fit[["eic"]][[1]]
}

# Print an object through message() so verbose output can be suppressed.
.message_print <- function(x) {
  message(paste(utils::capture.output(print(x)), collapse = "\n"))
}

# Whether a tmle_estimate() fit is under a calibrate() intervention.
.is_calibrated <- function(fit) {
  !is.null(fit$intervention) && fit$intervention$type == "calibrate"
}

# control$target_by_state NULL (the default): FALSE, the default step with
# the fallback by state (fallback_by_state), for Cox and HAL fits alike. (It
# was TRUE for HAL fits, for fear that the single factor exp(eps) converges
# to a degenerate fit; in simulations of three scenarios with the default
# and the early HAL settings, 200 replicates each, the default step agreed
# with targeting by state within 0.26 SE in every replicate, and the one
# that did not converge is what the fallback is for.)
.resolve_target_by_state <- function(control, initial_fit) {
  if (is.null(control$target_by_state)) {
    control$target_by_state <- FALSE
  }
  control
}
