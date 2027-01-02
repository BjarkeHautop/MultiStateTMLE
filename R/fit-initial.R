#' Fit the initial hazard models
#'
#' Fits the initial (nuisance) hazard model for each event process (Cox
#' models, or HAL), and the baseline treatment model if requested, and
#' expands the data to the grid of all observed event times up to `tau`. It
#' also builds the discrete product state space of the processes that other
#' processes' hazards depend on. The result is the input to
#' [tmle_estimate()] and [intervention_curve()].
#'
#' @param data A `data.frame` of observed event history data in long format,
#'   with one row per event and columns `id`, `time` and `event` (the name of
#'   the process that jumped), plus any baseline covariates used in
#'   `models`. This is the format of [simevent::simulate_events()].
#' @param models A list with the hazard model of each event process: a
#'   formula such as `death ~ biomarker + illness`, naming the process on the
#'   left and its covariates on the right, or a [hazard_model()] to also restrict
#'   when individuals are at risk of it. Other processes can be used as
#'   covariates by name, giving their number of events so far (see Counts),
#'   and the time of an event through an indicator such as
#'   `I(event_time(illness, 1) > 0.5)` (see [hazard_model()]), also in the
#'   censoring model. The `state_variables` can also be used by name. Every
#'   event in `data` needs a model, including the censoring process.
#' @param tau Positive number. Follow-up horizon; the target parameters are
#'   evaluated at `tau`.
#' @param censoring String. Name of the censoring process in `models`.
#' @param treatment_model Optional logistic regression model for the
#'   baseline treatment, a two-sided formula such as
#'   `treatment ~ biomarker`. Required when `arms` is given. For a continuous
#'   baseline treatment, a [density_model()], for [shift_treatment()] and
#'   [tilt_treatment()] in the baseline setting.
#' @param arms Integer vector of the baseline treatment values (`0`/`1`) to
#'   prepare interventional hazards and clever weights for. Each value can
#'   then be passed as `a` to [tmle_estimate()] and
#'   [intervention_curve()]. Defaults to both values, `0:1`, when
#'   `treatment_model` is given.
#' @param state_variables A named list of [state_variable()]s, variables
#'   tracked over the event history such as whether treatment is stopped.
#'   They can be used by name in `models`, in their `at_risk` conditions and
#'   in the `when` condition of a target in [tmle_estimate()].
#' @param control A named list of tuning settings:
#'   * `use_exponential` (`FALSE`): if `TRUE`, always transform the hazard
#'     increments `dH` to probabilities `1 - exp(-dH)`. Otherwise this is
#'     only done if some increments exceed 1.
#'   * `reduced_weights` (`"none"`): experimental. Also prepare reduced
#'     clever weights, for `control$reduced_weights` in [tmle_estimate()],
#'     see Reduced weights. `"regression"` or `"aj"`.
#'   * `reduced_censoring` (`NULL`): for `reduced_weights = "aj"`, the
#'     censoring model on the reduced state, a formula such as
#'     `censoring ~ treatment + illness` using only variables of the hazard
#'     models of the other processes.
#'   * `sl_library` (`c("SL.mean", "SL.glm", "SL.glm.interaction",
#'     "SL.gam")`): for `reduced_weights = "regression"`, the
#'     SuperLearner library, such as one with `"SL.hal9001"` added.
#'   * `treatment_sl_library` (`NULL`): a SuperLearner library, such as
#'     `c("SL.glm", "SL.glmnet", "SL.gam")`, to estimate the propensity score
#'     of the baseline treatment by super learning on the covariates of
#'     `treatment_model` (its variables, not its terms), instead of the
#'     logistic regression `treatment_model`. Cross-validated with
#'     `treatment_sl_folds` (10) folds, with a fixed seed (the global random
#'     numbers are left as they were). The weights and cross-validated risks
#'     are in the result's `treatment_fit`.
#' @param hal_control A named list of settings for processes fitted with
#'   `fit = "hal"`, see the HAL section. An entry named by a process, a list
#'   of settings, changes them for that process only.
#' @param event_order Optional [event_order()]: the order of the events of
#'   one individual at the same time, and optionally a grid of cells (such
#'   as days) to round the event times to. Required when an individual has
#'   several events at the same time, which the hazards and the recursion
#'   can't otherwise order. See Ties.
#' @param verbose Logical. If `TRUE`, print model fits and progress.
#'
#' @section Parallel computation:
#' The hazards in each state are predicted in parallel on the
#' [mirai::daemons()] set in the session, if any, such as
#' `mirai::daemons(4)` for 4 local processes.
#'
#' @section Ties:
#' The hazards and the backward recursion of [tmle_estimate()] assume that
#' an individual has at most one event at a time. When data record time in
#' days or visits, events of one individual can share a time, such as a
#' covariate measured at a visit and a treatment started at that visit. An
#' [event_order()] in `event_order` places them in a fixed order of blocks
#' of processes, the same for all individuals, as the order of covariates,
#' treatment and outcome within an interval in discrete time. Without it,
#' such data give an error that lists the processes at the same time. The
#' element `ties` of the result gives the pairs of processes that shared a
#' cell within an individual, whether the order changed them
#' (`reordered`), and the events dropped after a terminal event or
#' censoring.
#'
#' @section Counts:
#' A process used in a model or an `at_risk` condition enters as its number
#' of events so far. The hazards are computed in a finite state space, so
#' each count is tracked only up to the value beyond which no term using it
#' changes: 1 for `I(relapse >= 1)`, 3 for `pmin(relapse, 3)` or
#' `factor(pmin(relapse, 3))`, and `k` for `event_time(relapse, k)`. A
#' process that can happen at most once, by its `limit` or in the data, is
#' tracked up to 1. Terms that never stop changing, such as a plain
#' `relapse` of a recurrent process, a difference of counts such as
#' `I(stop - restart)`, or an `at_risk` condition such as
#' `~ stop == restart`, give an error. Use a capped term instead, or a
#' [state_variable()] for a quantity that depends on several processes. The
#' `tracked` column of `processes` gives the count tracked for each process.
#'
#' The state space holds the states that can be reached from the start
#' under the `at_risk` conditions, and those in the data.
#'
#' @section Marks:
#' A value recorded at each event of a process, such as a comorbidity score
#' recorded at each readmission, enters through one process per value, such
#' as `readmission_0` and `readmission_1` for a score of 0 and 1, each with
#' its own hazard model. A [state_variable()] gives the current value: it
#' starts at the baseline covariate and is set by each event, as in
#' `state_variable(start = ~ score, readmission_0 = 0, readmission_1 = 1)`.
#' The hazards can then use it by name. An intervention on the event scales
#' the hazards of all its processes, as in
#' `scale_intensity(readmission_0 = 0.5, readmission_1 = 0.5)`, and
#' `risk(readmission_0, readmission_1)` estimates the risk of each.
#'
#' Only values that change at the events of the modelled processes can be
#' used, as the state space holds the whole history the hazards depend on.
#'
#' @section Reduced weights:
#' The clever weight of the targeting step is the inverse probability of
#' remaining uncensored (times the inverse probability of the treatment arm
#' given `a` in [tmle_estimate()]). When the censoring hazard depends on
#' more than the hazards of the other processes do, the reduced weight
#' replaces it by its expectation given the reduced state, the history those
#' hazards depend on, which can be less variable. It is experimental, and
#' computed by:
#' * `"regression"`: a SuperLearner regression of the weight on the reduced
#'   state and the time, among the rows with a positive weight. Needs the
#'   SuperLearner package.
#' * `"aj"`: the ratio of the probabilities of each individual's reduced
#'   state without censoring and under the censoring model
#'   `reduced_censoring`, given their baseline covariates, by Aalen-Johansen
#'   propagation over the state space. Not supported with `fit = "hal"`.
#'
#' @section HAL:
#' A process with `hazard_model(..., fit = "hal")` gets a piecewise constant
#' intensity `exp(b0 + sum_j b_j phi_j(t, x))` in the highly adaptive lasso
#' basis of indicators `I(t >= s)` for time knots `s`, `I(x >= k)` for each
#' covariate `x` of its formula and knots `k`, and optionally products of two
#' of them. It is fitted by lasso-penalized Poisson regression (glmnet, which
#' must be installed) of the events on the expanded data, with the time at
#' risk as offset, and the penalty is chosen by cross-validation over
#' individuals with the Poisson log-likelihood loss. The formula can only use
#' plain names of numeric (or logical) covariates and `state_variables`,
#' names of processes (their counts, with basis `I(count >= k)`), and
#' `event_time()` terms: `event_time(illness)` itself is the time of the
#' event, with basis `I(time of the event >= knot)` (and 0 before it), and
#' any other `event_time()` term is used as for Cox. Time enters through the
#' knots. The state space then only keeps what the selected basis tells
#' apart: each count up to the largest selected `k` (and what other models,
#' at-risk conditions and `event_time()` terms need), and for
#' `event_time(illness)` one value per interval between the selected knots
#' (one value, if none is selected). Whether a process has happened is kept,
#' unless `drop` allows otherwise. This is experimental. `hal_control` settings, with defaults in parentheses:
#' * `cut_time` (20): number of time knots, quantiles of the event times of
#'   the process.
#' * `events_per_time_knot` (10): at most one time knot per this many
#'   events of the process (a process with 87 events gets 8 time knots), so
#'   that the unpenalized time steps of rare processes are not fitted to
#'   noise; `NULL` for `cut_time` knots regardless of the events. Not used
#'   with fixed `knots$time`.
#' * `cut_one_way` (15): number of knots of each covariate, quantiles of its
#'   values over individuals, or all its values but the smallest if there
#'   are at most `cut_one_way + 1`.
#' * `knots` (`list()`): knots to use instead, a list named by variable
#'   (`"time"` for the time knots).
#' * `two_way` (`"time"`): products of two basis functions: `"time"` for
#'   time with each variable (time-varying effects), `"all"` for all pairs,
#'   `"history"` for time with each history variable (counts, event times,
#'   covariates that change over time) and with the treatment, and all pairs
#'   of baseline covariates (the old `make.hal()` "default"), a list of
#'   pairs of variable names such as `list(c("time", "treatment"))`, or
#'   `NULL` for none; each pair with `cut_two_way` (5) knots of each.
#' * `screen_two_way` (`FALSE`): greedy screening of the products: a first
#'   fit with main terms only, and products only of the knots it selects.
#' * `max_count` (5): counts get the basis functions `I(count >= k)` for
#'   `k` up to this.
#' * `cut_tk` (10): number of knots of the time of an event in
#'   `event_time(<process>)`, quantiles of its observed times up to `tau`.
#'   In a `library`, variants may have different `cut_tk`: the knots are
#'   made at the largest, and a variant with a smaller one uses those nearest
#'   the quantiles its own `cut_tk` would give.
#' * `linear` (`NULL`): baseline covariates that enter as linear main terms
#'   (their value times a coefficient) instead of indicators at knots, and in
#'   no products, such as `linear = "age"`. Not for counts or event times.
#' * `first_order` (`"continuous"`): baseline covariates that enter as
#'   first-order splines (piecewise linear, as `smoothness_orders = 1` of
#'   hal9001): the value and `(x - k)+` at `cut_one_way` knots `k`
#'   (quantiles of the values over individuals), penalized, and in no
#'   products, such as `first_order = "age"`. A smooth effect then needs
#'   fewer basis functions than the zero-order indicators. `"continuous"`
#'   (the default): every baseline covariate with more than two values
#'   (not the treatment, and not in `linear` or `spline`); `NULL` for none
#'   (zero-order indicators). Not for counts or event
#'   times.
#' * `spline` (`NULL`): baseline covariates that enter as natural cubic
#'   splines (`splines::ns()`), as a named list of degrees of freedom such as
#'   `spline = list(age = 3)`; penalized unless in `npenalize_vars`, and in
#'   no products. Unpenalized (`penalty = "none"`), keep the degrees of
#'   freedom small. Not for counts or event times. See also [glm_learner()]
#'   and [hal_learner()] for library entries.
#' * `reduce_states` (`TRUE`): whether the state space is reduced to what the
#'   selected basis tells apart (a setting for all processes).
#' * `drop` (`NULL`): processes that may be dropped from the state space
#'   altogether when nothing needs their count: no selected HAL basis
#'   function, Cox model, `event_time()` term or at-risk condition other
#'   than their own (such as a covariate HAL finds irrelevant). They can then
#'   not be a target, exposure or intervention in [tmle_estimate()], which
#'   stops if asked. By default, whether each process has happened is kept.
#' * `max_gb` (8): fit_initial() stops before building a HAL design matrix
#'   larger than this (in GB).
#' * `support` (0.01): basis functions that are 1, or 0, in fewer than this
#'   share of the rows are dropped.
#' * `terms` (`NULL`): the terms of the model a variant uses, a subset of
#'   those in its `hazard_model()` formula, written as there: a one-sided
#'   formula for every HAL model, such as `~ L0 + L`, or a list of them by
#'   process, such as `list(A = ~ L0 + L + I(event_time(L, 1) > 1))`; a
#'   process not in the list uses all its terms. With `penalty = "none"` and
#'   several variants in `library`, cross-validation then chooses between
#'   Poisson GLMs with different terms, and between them and HAL.
#' * `penalty` (`"lasso"`): `"none"` fits the basis (and the `linear`
#'   terms) by unpenalized Poisson regression ([stats::glm.fit()]) instead
#'   of glmnet, without a lambda: a parametric model with a piecewise
#'   constant baseline intensity (the time knots), such as the correct model
#'   of a simulation, through the same path as HAL. Use few knots, as an
#'   unpenalized fit with many is unstable; a warning is given if it does
#'   not converge. Its cross-validated loss on the same folds lets a
#'   `library` choose between unpenalized and penalized variants.
#' * `relax_states` (`FALSE`): a second stage after the HAL fit: the main
#'   terms of state variables (counts and `event_time()` variables) that it
#'   selects are left unpenalized, the other basis functions penalized as
#'   before, and lambda is chosen again by cross-validation on the same
#'   folds. The selected history effects are then not shrunk, while those
#'   not selected stay out. `hal_fits$<process>$relaxed` lists the freed
#'   terms.
#' * `penalize_time` (0): the share of the time indicators that are
#'   penalized (0: none, an unpenalized baseline intensity; 1: all).
#' * `penalize_treatment` (`FALSE`): whether the main effect of the
#'   baseline treatment of `treatment_model` is penalized.
#' * `npenalize_vars` (`"states"`): variables whose main effects are not
#'   penalized. `"states"` (the default): the counts of the processes, i.e.
#'   the state of the history (the event-time knots, time-by-variable
#'   products and covariate knots stay penalized); `NULL` for none.
#' * `standardize` (`TRUE`): passed to [glmnet::glmnet()].
#' * `lambda`: the decreasing sequence of penalties, `NULL` for the path of
#'   glmnet, or a single value to skip the cross-validation.
#' * `maxit` (10000): passed to [glmnet::glmnet()].
#' * `v_folds` (10): number of cross-validation folds.
#' * `event_dependent_cv` (`FALSE`): folds stratified by the number of
#'   events of the process of each individual.
#' * `reduce_seed_dependence` (1): number of random fold splits the
#'   cross-validated loss is averaged over.
#' * `seed` (`NULL`): seed for the folds (the random number state is
#'   restored afterwards).
#' * `library` (`NULL`): a named list of variants, each a list of settings
#'   changed from the above, such as
#'   `list(main = list(), time_trt = list(two_way = list(c("time", "trt"))))`;
#'   for each process, the variant with the smallest cross-validated loss is
#'   used. Entries can also be the names of presets, as
#'   `library = c("low", "medium", "high")` or
#'   `library = list("default", wide = list(two_way = "all"))`:
#'   "low", "medium", "high" (10, 20, 35 knots per covariate, counts up to
#'   1, 3, 10, products of time with each variable), and as the old
#'   `make.hal()`: "default" (20 knots, counts up to 3, `two_way =
#'   "history"` with 10 knots per variable in products), "no.interactions"
#'   (as "default" without products) and "baseline" (no basis from the
#'   counts, no products). All variants use the same folds and are fitted
#'   one after the other; `max_gb` is checked for each.
#'
#' The fits are kept in `hal_fits`. With [mirai::daemons()] set, the
#' daemons need the installed version of the package that has HAL.
#'
#' @details
#' Columns of `data` named after a process or a state variable, such as the
#' event counts and marks that [simevent::simulate_events()] adds, are
#' ignored: their values are recomputed from `event`.
#'
#' @return An object of class `initial_fit`, a list with elements:
#'   * `n`: the number of individuals.
#'   * `tau`, `treatment_model` and `arms`: as given (`arms` with its
#'     default filled in).
#'   * `models`: the hazard models, as a list of [hazard_model()]s named by
#'     process.
#'   * `processes`: a `data.table` with one row per process and columns
#'     `name`, `type` (`"terminal"`, `"recurrent"` or `"one_jump"`, inferred
#'     from the data), `model`, `at_risk` (whether the process has a
#'     `limit` or `at_risk` condition) and `tracked` (the number of its
#'     events tracked in the state space, see Counts; `NA` if no hazard
#'     depends on it).
#'   * `cox_fits`: the fitted [survival::coxph()] model of each process
#'     with `fit = "cox"`, named by process. [as_sim_model()] builds a
#'     simulation model from them.
#'   * `hal_fits`: the HAL fit of each process with `fit = "hal"`, named by
#'     process: its knots, basis functions, coefficients and
#'     cross-validated losses.
#'   * `hal_dropped`: the processes dropped from the state space (see
#'     `drop` in the HAL section).
#'
#'   It also contains the internal elements used by [tmle_estimate()], among
#'   them `tmp_long` (the expanded data with fitted hazards and clever
#'   weights) and `state_space`: its `states`, one row per state with the
#'   values of the state variables, and `jumps`, the state after a jump of
#'   each process from each state.
#'
#' @examples
#' # Illness-death data: illness is an illness that can occur once, death ends
#' # follow-up, and so does censoring. One row per event:
#' head(illness_death)
#'
#' # One hazard model per process. The death hazard depends on whether the
#' # individual has fallen ill, and the illness can occur at most once:
#' fit <- fit_initial(
#'   illness_death,
#'   models = list(
#'     hazard_model(illness ~ biomarker + treatment, limit = 1),
#'     death ~ biomarker + treatment + illness,
#'     censoring ~ biomarker
#'   ),
#'   tau = 1
#' )
#' fit
#'
#' # The process types are inferred from the data, and the hazard models are
#' # kept for reference:
#' fit$processes
#' fit$models$death
#'
#' # With a baseline treatment, a treatment model prepares estimates under
#' # both arms, for `a` in tmle_estimate():
#' fit_treated <- fit_initial(
#'   illness_death,
#'   models = list(
#'     hazard_model(illness ~ biomarker + treatment, limit = 1),
#'     death ~ biomarker + treatment + illness,
#'     censoring ~ biomarker
#'   ),
#'   tau = 1,
#'   treatment_model = treatment ~ biomarker
#' )
#' fit_treated
#'
#' \donttest{
#' # Data simulated with simevent can be passed as is. Here relapse is
#' # recurrent, and the death hazard grows with the number of relapses so far.
#' # factor(pmin(relapse, 3)) gives an effect of each count up to 3, so 3
#' # relapses are tracked:
#' if (requireNamespace("simevent", quietly = TRUE)) {
#'   model <- simevent::sim_model(
#'     biomarker = simevent::sim_covariate(function(N) rnorm(N)),
#'     relapse = simevent::sim_process("transient", eta = 0.6, nu = 1),
#'     death = simevent::sim_process("terminal", eta = 0.2, nu = 1),
#'     censoring = simevent::sim_process("censoring", eta = 0.2, nu = 1),
#'     effects = list(
#'       simevent::sim_effect(relapse ~ biomarker, coef = 0.5),
#'       simevent::sim_effect(death ~ relapse, coef = 0.4)
#'     )
#'   )
#'   relapses <- simevent::simulate_events(model, n = 200, seed = 1)
#'
#'   fit_initial(
#'     relapses,
#'     models = list(
#'       relapse ~ biomarker,
#'       death ~ biomarker + factor(pmin(relapse, 3)),
#'       censoring ~ biomarker
#'     ),
#'     tau = 2
#'   )
#' }
#' }
#' @export
fit_initial <- function(
  data,
  models,
  tau,
  censoring = "censoring",
  treatment_model = NULL,
  arms = NULL,
  state_variables = list(),
  control = list(),
  hal_control = list(),
  event_order = NULL,
  verbose = FALSE
) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_names(
    names(data),
    must.include = c("id", "time", "event")
  )
  checkmate::assert_class(event_order, "event_order", null.ok = TRUE)
  models <- .as_hazard_models(models)
  checkmate::assert_string(censoring)
  # A continuous baseline treatment: its density is fitted at the end, and
  # the hazards are as without a treatment model.
  density.model <- NULL
  if (inherits(treatment_model, "density_model")) {
    density.model <- treatment_model
    treatment_model <- NULL
    if (!is.null(arms)) {
      stop("`arms` is for a binary treatment, not with density_model().", call. = FALSE)
    }
    absent <- setdiff(all.vars(density.model$formula), names(data))
    if (length(absent) > 0) {
      stop("density_model(): data has no column ", paste(absent, collapse = ", "), ".", call. = FALSE)
    }
  }
  if (!censoring %in% names(models)) {
    stop(
      "models has no model for the censoring process \"",
      censoring,
      "\"; give it one, or name the censoring process in `censoring`."
    )
  }

  events <- as.character(data[["event"]])
  if (anyNA(events)) {
    stop("The event column of data has missing values.")
  }
  unmodelled <- setdiff(unique(events), names(models))
  if (length(unmodelled) > 0) {
    stop(
      "data has events without a model in `models`: ",
      paste(unmodelled, collapse = ", "),
      "."
    )
  }

  # Events of one individual at the same time: ordered by event_order, or
  # an error.
  ties <- NULL
  if (!is.null(event_order)) {
    ordered <- .apply_event_order(
      data,
      event_order,
      processes = names(models),
      censoring = censoring,
      tau = tau
    )
    data <- ordered$data
    ties <- ordered$ties
    events <- as.character(data[["event"]])
  } else {
    pairs <- .tied_pairs(data)
    if (nrow(pairs) > 0) {
      .ties_error(pairs)
    }
  }

  # Integer codes for the internal `delta` column: 0 for censoring and
  # 1, 2, ... for the other processes, in the order of `models`.
  codes <- stats::setNames(integer(length(models)), names(models))
  others <- names(models) != censoring
  codes[others] <- seq_len(sum(others))

  # Process count and state variable columns, as added by simevent, are
  # recomputed from the events.
  data <- as.data.frame(data)
  data <- data[,
    setdiff(names(data), c(names(models), names(state_variables), "delta")),
    drop = FALSE
  ]
  data[["delta"]] <- unname(codes[events])
  data[["event"]] <- NULL
  .check_state_variables(
    state_variables,
    processes = names(models),
    censoring = censoring,
    columns = names(data),
    treatment = if (!is.null(treatment_model)) {
      all.vars(stats::as.formula(treatment_model)[[2]])
    }
  )

  # Missing values would be dropped by the Cox fits but carried forward in
  # the expanded data, so refuse them in the columns the models use.
  used <- unique(c(
    "id",
    "time",
    unlist(lapply(models, function(model) all.vars(model$formula[[3]]))),
    .state_variable_covariates(state_variables),
    if (!is.null(treatment_model)) all.vars(treatment_model),
    if (!is.null(density.model)) all.vars(density.model$formula)
  ))
  missing <- Filter(
    function(name) anyNA(data[[name]]),
    intersect(used, names(data))
  )
  if (length(missing) > 0) {
    stop(
      "data has missing values in ",
      paste(missing, collapse = ", "),
      ", which the models use; remove or impute them first."
    )
  }

  # event_time() terms become the jump time variables T.<name> of
  # .fit_initial_impl()'s `jump_specs`.
  # In HAL models, a plain event_time() term becomes the knot interval of
  # the event's time (see .hal_wrap_event_times()).
  hal.wrap <- .hal_wrap_event_times(models, hal_control, data, codes, tau)
  event_times <- .event_time_covariates(
    hal.wrap$models,
    times = data[["time"]],
    columns = c(names(data), names(state_variables))
  )
  event_times$jump_specs <- .hal_mark_jump_specs(
    event_times$jump_specs,
    hal.wrap$wrapped,
    data[["time"]]
  )
  fit_models <- models
  for (name in names(fit_models)) {
    fit_models[[name]]$formula <- event_times$formulas[[name]]
  }
  # `terms` of HAL variants, as written in the models, as the variables they
  # became (event_time() terms -> their jump time variables).
  hal_control <- .hal_resolve_terms(hal_control, models, event_times$formulas)

  fit_types <- Map(
    .hazard_model_to_fit_type,
    fit_models,
    codes,
    MoreArgs = list(state_vars = c(names(models), names(state_variables)))
  )

  fit <- .fit_initial_impl(
    data = data,
    fit_types = fit_types,
    tau = tau,
    treatment_model = treatment_model,
    arms = arms,
    jump_specs = event_times$jump_specs,
    state_variables = state_variables,
    control = control,
    hal_control = hal_control,
    verbose = verbose
  )
  fit$models <- models
  fit$state_variables <- state_variables
  fit$event_order <- event_order
  fit$ties <- ties
  fit$processes <- data.table(
    name = fit$processes$name,
    type = fit$processes$type,
    model = vapply(
      models,
      function(model) .deparse_one_line(model$formula),
      character(1),
      USE.NAMES = FALSE
    ),
    at_risk = fit$processes$at_risk,
    tracked = fit$processes$tracked
  )
  if (!is.null(density.model)) {
    .assert_baseline_fit(fit, "density_model()")
    base <- .baseline_rows(data, unique(fit$tmp_long[["id"]]))
    fit$treatment_density <- .fit_treatment_density(density.model, base, verbose)
    fit$treatment_density$baseline <- base
    .message_no_products(fit)
  }
  fit
}

# A note if a HAL hazard model has a continuous treatment but cannot use
# products of it with the covariates (the default first_order).
.message_no_products <- function(fit) {
  A <- fit$treatment_density$name
  for (name in names(fit$hal_fits)) {
    vars <- all.vars(fit$models[[name]]$formula[[3]])
    if (!A %in% vars || length(vars) < 2) next
    cols <- fit$hal_fits[[name]]$columns
    if (!any(!is.na(cols$var2) & (cols$var1 == A | cols$var2 == A))) {
      message("The HAL model of ", name, " has no products of ", A, " with other covariates. To allow them, use ",
              "two_way = \"all\" and first_order = character(0) in hal_control or the learner.")
    }
  }
}

# fit_initial() with the processes given as `fit_types`, a named list of
# list(delta, model, fit, at_risk, limit) for data with an integer `delta`
# column. The `state_variables` are checked by fit_initial().
.fit_initial_impl <- function(
  data,
  fit_types,
  tau,
  treatment_model = NULL,
  arms = NULL,
  jump_specs = list(),
  state_variables = list(),
  control = list(),
  hal_control = list(),
  verbose = FALSE
) {
  checkmate::assert_data_frame(data, min.rows = 1)
  checkmate::assert_names(
    names(data),
    must.include = c("id", "time", "delta")
  )
  checkmate::assert_list(state_variables, types = "state_variable")
  checkmate::assert_list(jump_specs, types = "list", names = "unique")
  checkmate::assert_list(fit_types, names = "unique", min.len = 1)
  checkmate::assert_number(tau, lower = .Machine$double.eps, finite = TRUE)
  checkmate::assert_formula(treatment_model, null.ok = TRUE)
  checkmate::assert_integerish(
    arms,
    lower = 0,
    upper = 1,
    any.missing = FALSE,
    unique = TRUE,
    null.ok = TRUE
  )
  checkmate::assert_list(control, names = "unique")
  checkmate::assert_subset(names(control), names(.fit_control_defaults))
  control <- utils::modifyList(.fit_control_defaults, control)
  checkmate::assert_flag(
    control$use_exponential,
    .var.name = "control$use_exponential"
  )
  use_exponential <- control$use_exponential
  reduced_weights <- control$reduced_weights
  checkmate::assert_character(
    control$treatment_sl_library,
    min.len = 1,
    any.missing = FALSE,
    null.ok = TRUE,
    .var.name = "control$treatment_sl_library"
  )
  checkmate::assert_int(
    control$treatment_sl_folds,
    lower = 2,
    .var.name = "control$treatment_sl_folds"
  )
  if (
    !is.null(control$treatment_sl_library) &&
      !requireNamespace("SuperLearner", quietly = TRUE)
  ) {
    stop(
      "control$treatment_sl_library needs the SuperLearner package.",
      call. = FALSE
    )
  }
  checkmate::assert_list(hal_control, names = "unique")
  checkmate::assert_flag(verbose)

  if (!is.null(treatment_model) && length(treatment_model) != 3) {
    stop("treatment_model must be a two-sided formula, e.g. treatment ~ L0.")
  }
  if (length(arms) > 0 && is.null(treatment_model)) {
    stop("A treatment_model is required when arms is given.")
  }
  if (length(arms) == 0 && !is.null(treatment_model)) {
    arms <- 0:1
  }

  # The inputs as given, to store in the result.
  inputs <- list(
    fit_types = fit_types,
    treatment_model = treatment_model,
    arms = arms
  )

  fit_types <- Map(.normalize_fit_type, fit_types, names(fit_types))

  dt <- copy(as.data.table(data))
  n <- uniqueN(dt[["id"]])

  #-- the processes
  process.names <- names(fit_types)
  process.deltas <- vapply(
    fit_types,
    function(fit.type) fit.type[["delta"]],
    numeric(1),
    USE.NAMES = FALSE
  )
  if (anyDuplicated(process.deltas)) {
    stop("Each process in fit_types must have its own delta code.")
  }
  if (sum(process.deltas == 0) != 1) {
    stop("Exactly one process in fit_types must have delta == 0 (censoring).")
  }
  cens.process.id <- which(process.deltas == 0)
  targets <- process.names[-cens.process.id]

  which.hal <- vapply(
    fit_types,
    function(fit.type) fit.type$fit == "hal",
    logical(1)
  )
  any.hal <- any(which.hal)
  hal.names <- process.names[which.hal]
  if (!is.null(hal_control$library)) {
    hal_control$library <- .hal_resolve_library(hal_control$library)
  }
  .check_hal_control(hal_control, hal.names)
  if (any.hal && !requireNamespace("glmnet", quietly = TRUE)) {
    stop("fit = \"hal\" requires the glmnet package.", call. = FALSE)
  }
  at.risks <- Filter(Negate(is.null), lapply(fit_types, `[[`, "at.risk"))
  process.types <- .process_types(dt, process.deltas, process.names)

  #-- the covariates, and the processes whose counts are covariates (state
  #-- variables); the jump time variables of jump_specs are added below.
  jump.specs <- jump_specs
  T.names <- names(jump.specs)
  # The processes of each jump time are state variables, so the state space
  # knows whether the jump has happened.
  T.processes <- unique(unlist(
    lapply(jump.specs, `[[`, "processes"),
    use.names = FALSE
  ))
  if (!all(T.processes %in% targets)) {
    stop(
      "jump_specs names jumps of ",
      paste(setdiff(T.processes, targets), collapse = ", "),
      ", which must be processes other than censoring.",
      call. = FALSE
    )
  }
  # HAL models take plain covariate names (checked here, before any fit).
  for (name in hal.names) {
    .hal_variables(fit_types[[name]][["model"]], name, T.names)
  }
  # The processes that state variables have rules for are state variables
  # too, so the state space knows the state after their jumps.
  state.var.names <- names(state_variables)
  rule.processes <- unique(unlist(
    lapply(state_variables, function(variable) names(variable$rules)),
    use.names = FALSE
  ))
  varnames <- union(
    setdiff(.model_variables(fit_types, at.risks), T.names),
    c(
      T.processes,
      rule.processes,
      state.var.names,
      .state_variable_covariates(state_variables)
    )
  )
  state.processes <- intersect(process.names, varnames)
  state.deltas <- process.deltas[match(state.processes, process.names)]

  A0.name <- NULL
  if (!is.null(treatment_model)) {
    A0.name <- all.vars(treatment_model[[2]])
    varnames <- unique(c(varnames, A0.name))
  }

  # The reduced state: the variables the hazards of the processes other
  # than censoring depend on, for the reduced clever weights.
  reduced.vars <- unique(c(
    setdiff(
      .model_variables(
        fit_types[targets],
        at.risks[intersect(names(at.risks), targets)]
      ),
      T.names
    ),
    T.processes,
    rule.processes,
    state.var.names,
    .state_variable_covariates(state_variables),
    T.names,
    A0.name
  ))
  .check_reduced_control(control, reduced.vars, process.names, any.hal)

  #-- the history of each individual at each event
  if (typeof(dt[["time"]]) != "double") {
    warning("The time column is not numeric and will be converted.")
    dt[, time := as.numeric(time)]
  }
  dt[, tstart := c(0, time[-.N]), by = "id"]
  dt[, tstop := time]
  dt <- .add_count_columns(dt, state.processes, state.deltas)
  process.codes <- stats::setNames(as.list(process.deltas), process.names)
  dt <- .add_jump_time_columns(dt, jump.specs, process.codes)
  state.values <- .add_state_variable_columns(
    dt,
    state_variables,
    process.codes,
    tau
  )
  varnames <- c(varnames, T.names)
  state.names <- c(state.processes, state.var.names, T.names)

  #-- the number of events of each process that the state space tracks
  count.upper <- .count_upper(
    state.processes,
    process.types,
    lapply(fit_types, `[[`, "limit")
  )
  needed <- .needed_counts(jump.specs, count.upper)
  # The counts used by the models, and by the reduced censoring model.
  count.models <- lapply(inputs$fit_types, `[[`, "model")
  if (reduced_weights == "aj") {
    count.models[[.reduced_censoring_name]] <- stats::as.formula(
      call("~", control$reduced_censoring[[length(control$reduced_censoring)]]),
      env = environment(control$reduced_censoring)
    )
  }
  # The HAL models' counts are tracked up to max_count before their fits
  # (their basis is I(N >= k), k <= max_count) and up to the largest k
  # selected after them; the other uses give the caps they need anyway.
  count.caps <- .count_caps(
    dt,
    state.processes,
    .count_uses(
      count.models[setdiff(names(count.models), hal.names)],
      at.risks,
      state.processes
    ),
    count.upper,
    observed = .max_counts(dt, state.processes, state.deltas),
    needed = needed
  )
  count.caps.fixed <- count.caps
  hal.count.processes <- character()
  for (name in hal.names) {
    used <- intersect(
      .hal_variables(fit_types[[name]][["model"]], name, T.names),
      state.processes
    )
    # The largest max_count over the library variants; at least 1, so that
    # the count is a column of the data even with max_count = 0 (no basis).
    max.count <- max(1, .hal_max_count(hal_control, name))
    for (p in used) {
      count.caps[[p]] <- as.integer(max(
        count.caps[[p]],
        min(count.upper[[p]], max.count)
      ))
    }
    hal.count.processes <- union(hal.count.processes, used)
  }

  #-- the initial fits
  dt[, idN := seq_len(.N), by = "id"]
  fit.A0 <- NULL
  if (!is.null(treatment_model)) {
    if (is.null(control$treatment_sl_library)) {
      fit.A0 <- glm(
        treatment_model,
        data = dt[idN == 1],
        family = binomial
      )
      if (verbose) .message_print(summary(fit.A0))
    } else {
      fit.A0 <- .fit_treatment_sl(
        treatment_model,
        dt[idN == 1],
        control$treatment_sl_library,
        control$treatment_sl_folds,
        verbose
      )
    }
  }
  # Cox fits of the processes with fit = "cox". The HAL fits come below, on
  # the expanded data; their "baseline hazards" are the widths of the time
  # grid (see R/fit-initial-hal.R), so both kinds give the hazard increment
  # dhazard * exp(lp).
  cox <- .fit_cox_models(
    dt,
    fit_types[!which.hal],
    at.risks,
    T.names,
    verbose
  )
  # The reduced censoring model is predicted in each state along with the
  # other processes, and its columns removed once the weights are computed.
  reduced.cens <- list()
  if (reduced_weights == "aj") {
    reduced.cens <- .fit_reduced_censoring(
      dt,
      control$reduced_censoring,
      verbose
    )
  }

  #-- the data expanded to all event times up to tau
  unique.times <- sort(unique(dt[["time"]]))
  unique.times <- unique.times[unique.times <= tau]
  tmp.long <- .expand_to_grid(
    dt,
    c(
      lapply(cox, `[[`, "hazard"),
      .hal_hazard_tables(hal.names, unique.times),
      lapply(reduced.cens, `[[`, "hazard")
    ),
    varnames,
    unique.times
  )
  tmp.long <- .add_count_columns(tmp.long, state.processes, state.deltas)
  .add_state_variable_columns(tmp.long, state_variables, process.codes, tau)
  tmp.long[, tstart := c(0, time[-.N]), by = "id"]
  tmp.long <- .add_jump_time_columns(tmp.long, jump.specs, process.codes)
  if (length(arms) > 0) {
    tmp.long[["pi.A0.1"]] <- if (inherits(fit.A0, "treatment_sl")) {
      # baseline covariates only: the prediction of each individual
      fit.A0$pred[match(tmp.long[["id"]], fit.A0$id)]
    } else {
      predict(fit.A0, newdata = tmp.long, type = "response")
    }
  }

  tmp.long <- tmp.long[time <= tau]

  #-- the HAL fits, on the expanded data up to tau
  hal <- list()
  hal.dropped <- character()
  unknown.drop <- setdiff(hal_control$drop, process.names)
  if (length(unknown.drop) > 0) {
    stop(
      "hal_control$drop names ",
      paste(unknown.drop, collapse = ", "),
      ", which are not processes.",
      call. = FALSE
    )
  }
  if (any.hal) {
    hal <- .fit_hal_models(
      tmp.long,
      fit_types,
      hal.names,
      at.risks,
      hal_control,
      A0.name,
      T.names,
      state.processes,
      verbose,
      censoring = process.names[cens.process.id],
      tau = tau
    )
    # The state space only needs what the selected basis tells apart: the
    # counts up to the largest selected k, and the jump time intervals of
    # the selected knots. The HAL predictions are the same in the merged
    # states.
    if (!isFALSE(hal_control$reduce_states)) {
      selected <- .hal_selected_knots(hal)
      count.caps <- .hal_reduce_counts(
        count.caps.fixed,
        hal.count.processes,
        selected,
        count.upper
      )
      cox.vars <- unique(unlist(lapply(
        fit_types[setdiff(process.names, hal.names)],
        function(ft) all.vars(ft[["model"]][[3]])
      )))
      reduced <- .hal_reduce_jump_times(
        jump.specs,
        tmp.long,
        selected,
        fixed = cox.vars
      )
      jump.specs <- reduced$specs
      tmp.long <- reduced$tmp.long
    }
    # Processes that hal_control$drop allows to be dropped: not tracked at
    # all if nothing needs their count, i.e. no selected HAL basis function,
    # Cox model, jump time, or at-risk condition other than their own.
    drop <- intersect(hal_control$drop, state.processes)
    if (length(drop) > 0) {
      caps.without.own <- .count_caps(
        dt,
        state.processes,
        .count_uses(
          count.models[setdiff(names(count.models), hal.names)],
          at.risks[setdiff(names(at.risks), drop)],
          state.processes
        ),
        count.upper,
        observed = .max_counts(dt, state.processes, state.deltas),
        needed = needed
      )
      selected <- .hal_selected_knots(hal)
      for (p in drop) {
        if (caps.without.own[[p]] == 0 && length(selected[[p]]) == 0) {
          count.caps[[p]] <- 0L
          hal.dropped <- c(hal.dropped, p)
        }
      }
    }
  }
  # All hazard fits, by process: list(fit) with a Cox or HAL fit.
  fits <- c(cox, hal)[process.names]

  #-- the observed hazard increments P.<process>, and the censoring survival
  for (name in process.names) {
    if (name %in% names(at.risks)) {
      tmp.long[, (paste0("at.risk.", name)) := at.risks[[name]](tmp.long)]
    }
    P <- paste0("P.", name)
    tmp.long[,
      (P) := .cox_increment(
        fits[[name]][["fit"]],
        tmp.long,
        tmp.long[[paste0("dhazard.", name)]],
        if (name %in% names(at.risks)) tmp.long[[paste0("at.risk.", name)]]
      )
    ]
    if (name == process.names[cens.process.id]) {
      tmp.long[, surv.0 := exp(-cumsum(get(P))), by = "id"]
      tmp.long[, surv.0.1 := c(1, surv.0[-.N]), by = "id"]
    }
  }

  #-- the state space of the state variables
  if (length(state.names) == 0) {
    states <- data.table(state = 1L)
  } else {
    states <- .state_grid(
      tmp.long,
      state.names,
      count.caps,
      state.values,
      jump.specs,
      unique.times
    )
    states <- .drop_impossible_jump_times(states, jump.specs)
    states <- .reachable_states(
      states,
      observed = .observed_states(tmp.long, state.names, count.caps),
      processes = intersect(state.processes, targets),
      count.caps = count.caps,
      state_variables = state_variables,
      at.risks = at.risks,
      free = T.names
    )
    states[, state := seq_len(.N)]
    setcolorder(states, "state")
  }

  #-- clever weights, and the hazards in each state under each arm
  intervene.A0 <- length(arms) > 0
  if (intervene.A0) {
    setnames(tmp.long, A0.name, "A0.obs")
  }
  tmp.long[,
    C := cumsum(1 * (time == time.obs & delta == 0 & time %in% dt[["time"]])),
    by = "id"
  ]
  tmp.long[, C.1 := c(0, C[-.N]), by = "id"]
  tmp.long[, clever.weight := (C.1 == 0) / surv.0.1]
  tmp.long[, state := .match_states(tmp.long, states, state.names, count.caps)]

  # The hazards in each state, by arm: under each baseline treatment
  # `a<aa>` with a treatment model, else as `observed`.
  hazards <- list()
  for (aa in if (intervene.A0) arms else 1) {
    if (intervene.A0) {
      tmp.long[, (A0.name) := aa]
      tmp.long[,
        (paste0("clever.weight.a", aa)) := clever.weight *
          (A0.obs == aa) /
          (pi.A0.1^(A0.obs == 1) * (1 - pi.A0.1)^(A0.obs == 0))
      ]
    }
    hazards[[.arm_name(if (intervene.A0) aa)]] <- .predict_states(
      tmp.long,
      c(targets, names(reduced.cens)),
      c(fits, reduced.cens),
      at.risks,
      states,
      varnames,
      verbose
    )
  }

  #-- the reduced clever weights by regression
  if (reduced_weights == "regression") {
    features <- .reduced_state_features(
      tmp.long,
      reduced.vars,
      count.caps,
      A0.name
    )
    for (aa in if (intervene.A0) arms) {
      tmp.long <- .reduced_weights_regression(
        tmp.long,
        paste0("clever.weight.a", aa),
        .reduced_weight_column(aa),
        features,
        control$sl_library,
        verbose
      )
    }
    if (!intervene.A0) {
      tmp.long <- .reduced_weights_regression(
        tmp.long,
        "clever.weight",
        .reduced_weight_column(),
        features,
        control$sl_library,
        verbose
      )
    }
  }

  for (name.P in paste0("P.", process.names)) {
    set(
      tmp.long,
      j = name.P,
      value = .as_probabilities(
        tmp.long[[name.P]],
        name.P,
        use_exponential,
        verbose
      )
    )
  }
  hazards <- lapply(
    hazards,
    .as_probabilities_by_state,
    use_exponential,
    verbose
  )

  #-- the state after a jump of each process in the state space
  state.space <- list(
    states = states,
    jumps = .state_jumps(
      states,
      intersect(process.names, names(states)),
      jump.specs,
      state_variables,
      count.caps,
      unique.times
    ),
    times = unique.times
  )

  #-- the reduced clever weights by Aalen-Johansen propagation
  if (reduced_weights == "aj") {
    for (aa in if (intervene.A0) arms else 1) {
      tmp.long <- .reduced_weights_aj(
        tmp.long,
        state.space,
        hazards[[.arm_name(if (intervene.A0) aa)]],
        targets,
        process.types,
        aa,
        intervene.A0,
        .reduced_weight_column(if (intervene.A0) aa)
      )
    }
    tmp.long[,
      (paste0(c("dhazard.", "hazard."), .reduced_censoring_name)) := NULL
    ]
    for (arm in names(hazards)) {
      hazards[[arm]][[.reduced_censoring_name]] <- NULL
    }
  }

  processes <- data.table(
    name = process.names,
    delta = process.deltas,
    type = unlist(process.types, use.names = FALSE),
    model = vapply(
      inputs$fit_types,
      function(spec) .deparse_one_line(spec$model),
      character(1),
      USE.NAMES = FALSE
    ),
    at_risk = process.names %in% names(at.risks),
    tracked = unname(count.caps[process.names])
  )

  structure(
    list(
      n = n,
      tau = tau,
      processes = processes,
      treatment_model = inputs$treatment_model,
      treatment_fit = if (inherits(fit.A0, "treatment_sl")) {
        fit.A0[c("library", "coef", "cv_risk")]
      } else if (!is.null(fit.A0)) {
        stats::coef(fit.A0)
      },
      arms = inputs$arms,
      tmp_long = tmp.long,
      state_space = state.space,
      hazards = hazards,
      process_names = process.names,
      process_deltas = process.deltas,
      process_types = process.types,
      cens_process_id = cens.process.id,
      at_risks = at.risks,
      count_caps = count.caps,
      count_upper = count.upper,
      reduced_weights = reduced_weights,
      cox_fits = lapply(cox, function(x) .detach_cox_env(x$fit)),
      hal_fits = lapply(hal, `[[`, "fit"),
      hal_dropped = hal.dropped
    ),
    class = "initial_fit"
  )
}

# The propensity score of the baseline treatment by super learning: a
# SuperLearner fit (binomial) of the treatment on the variables of the right
# side of `treatment_model`, one row per individual, cross-validated with
# `folds` folds under a fixed seed (the global random numbers are left as
# they were). Returns the fitted probabilities of treatment 1 by id, the
# library, the weights (coef) and the cross-validated risks.
.fit_treatment_sl <- function(treatment_model, baseline, sl_library, folds, verbose) {
  A.name <- all.vars(treatment_model[[2]])
  vars <- all.vars(treatment_model[[3]])
  X <- as.data.frame(baseline[, vars, with = FALSE])
  Y <- baseline[[A.name]]
  if (!all(Y %in% c(0, 1))) {
    stop("The treatment ", A.name, " must be 0/1 for control$treatment_sl_library.",
         call. = FALSE)
  }
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  })
  set.seed(1)
  fit <- SuperLearner::SuperLearner(
    Y = Y,
    X = X,
    family = stats::binomial(),
    SL.library = sl_library,
    cvControl = list(V = folds),
    env = asNamespace("SuperLearner")
  )
  if (verbose) .message_print(fit)
  structure(
    list(
      id = baseline[["id"]],
      pred = as.numeric(fit$SL.predict),
      library = sl_library,
      coef = fit$coef,
      cv_risk = fit$cvRisk
    ),
    class = "treatment_sl"
  )
}
