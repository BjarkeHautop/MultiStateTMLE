#' Targeted estimation under a stochastic intensity intervention
#'
#' Estimates a target parameter, such as the risk of death by the horizon
#' `tau` of the initial fit, under a stochastic intensity intervention,
#' optionally combined with an intervention `a` on the baseline treatment.
#' The initial fit from [fit_initial()] is updated by iterative targeted
#' maximum likelihood estimation (TMLE).
#'
#' The intervention is either a fixed intensity scaling,
#' [scale_intensity()], or a calibrated one, [calibrate()], whose scaling
#' is chosen to bring an exposure to a given value. Under a calibrated
#' intervention the target is a composite parameter, and its standard error
#' accounts for the scaling being estimated.
#'
#' @param initial_fit An initial fit, as returned by [fit_initial()].
#' @param target The target parameter: [risk()] or [years_lost()] of one or
#'   more processes, each estimated separately under the same intervention.
#' @param intervention The intervention: [scale_intensity()],
#'   [calibrate()], or `NULL` (default) for none.
#' @param a Optional baseline treatment value (`0` or `1`) to intervene on.
#'   Must be one of the `arms` prepared by [fit_initial()]. Without it, each
#'   individual keeps their observed treatment.
#'   In the baseline setting (see Baseline setting), `a = c(1, 0)` estimates
#'   both arms together, with their risk difference and risk ratio. There it
#'   can also be a stochastic intervention on a continuous or binary
#'   treatment, [shift_treatment()], [tilt_treatment()] or
#'   [calibrate_treatment()], or a list of them;
#'   they are compared with the natural course of the treatment.
#' @param control A named list of settings for how the estimate is
#'   computed:
#'   * `one_step` (`FALSE`): if `TRUE`, return the one-step estimator
#'     instead of iterating the TMLE update.
#'   * `block_size` (`1`): positive integer. For [years_lost()] (and the
#'     time at risk of [rate()]), `1` gives the exact integral of the
#'     estimated risk, from one backward recursion (an event at time t counts
#'     tau - t), about as fast as a [risk()]. A larger `block_size`
#'     approximates the integral by the risk once per block of `block_size`
#'     consecutive time points, with a recursion per block (slower on a fine
#'     time grid; the default before was 10).
#'   * `target_by_state` (`NULL`): if `TRUE`, use state-specific clever
#'     covariates in the targeting step (hazards times exp(eps * clever),
#'     whose score is monotone in eps) from the start. `NULL` (as `FALSE`):
#'     the default step, and the state-specific one only as its fallback
#'     (`fallback_by_state`), for Cox and HAL fits alike.
#'   * `lazy_by_state` (`TRUE`): when targeting by state (`target_by_state`
#'     or the fallback), apply each targeting step to the hazards where the
#'     recursion reads them, instead of making the state-specific clever
#'     covariates and new hazard matrices for every state and row. The same
#'     estimates, with memory of about one rows x states matrix per
#'     targeting step instead of two per process (for years lost, the clever
#'     covariates summed over the blocks of time). `FALSE` makes the
#'     matrices.
#'   * `fallback_by_state` (`TRUE`): if the default targeting step fails
#'     (an error, no convergence in `max_iter` steps, or a degenerate jump:
#'     the standard error grows more than 3-fold over the targeting, or the
#'     estimate moves more than 5 initial standard errors), redo the TMLE with
#'     `target_by_state = TRUE` and keep it, unless it fails too and solves
#'     the efficient influence curve equation worse. The default step multiplies the hazards
#'     by one factor exp(eps), solved in closed form from a sum that contains
#'     the signed clever covariate, which can be near zero; the state-specific
#'     step exp(eps * clever) has a score that is monotone in eps. Not used
#'     with `derivative = "analytic"`. `checks$fallback` records when the
#'     fallback was used.
#'   * `step_control` (`TRUE`): in the default targeting step, each process
#'     gets its own eps and all are applied at once, which can overshoot
#'     and oscillate when the sums that give eps are small. With
#'     `step_control`, the steps are halved each time the mean of the
#'     efficient influence curve grows from one iteration to the next, and
#'     the fit is marked `checks$unstable` if it more than doubles; an
#'     unstable fit counts as failed for `fallback_by_state`. It uses only
#'     the iterations' own means, so it costs nothing when the steps
#'     converge. `FALSE` gives the targeting without step control.
#'   * `chunk_gb` (`1`): without parallel workers, the backward recursion
#'     runs over blocks of whole individuals, one after the other, so that
#'     its working memory does not grow with the sample size: blocks of
#'     about as many rows of the long data as keep its working matrices
#'     (rows x states) at about this many GB in all. The estimates do not
#'     depend on it.
#'   * `chunk_rows` (`NULL`): the block size in rows instead, if given;
#'     `Inf` runs all rows at once.
#'   * `derivative` (`"finite_difference"`): how [intervention_curve()] and
#'     [calibrate()] estimate the derivative of a risk in the factor alpha:
#'     `"finite_difference"` (two more fits at alpha +- h), `"analytic"`
#'     (from the fit itself, by a second backward recursion), or `"both"`
#'     (finite differences used, the analytic ones also reported in the
#'     checks, to compare). Test version.
#'   * `calibration_tolerance` (`NULL`): when [calibrate()] stops searching
#'     for the scaling. `NULL`: once the exposure is within `n^(-1/2)/log(n)`
#'     of `theta`, on the exposure's own scale. A positive number `k`: once
#'     it is within `k * se / log(n)`, with `se` the standard error of the
#'     exposure at alpha = 1, as `conv_const` for the TMLE iterations (free
#'     of the exposure's scale, e.g. for a rate()). Test version.
#'   * `calibration_final_step` (`TRUE`): [calibrate()] ends its search with
#'     one more fit, at the linear interpolation at `theta` between the
#'     nearest evaluated scalings on either side, kept if it is closer to
#'     `theta`. The search stops as soon as it is within the tolerance,
#'     mostly from one side, so without this step the scaling misses `theta`
#'     with a sign (a bias of the scaling of 0.1-0.25 of its SD in
#'     simulations). `FALSE` gives the search without it.
#'   * `conv_const` (`1`): positive number. The TMLE iterations stop when the
#'     absolute mean of the efficient influence curve falls below
#'     `conv_const * se / log(n)`.
#'   * `max_iter` (`10`): maximum number of TMLE iterations.
#'   * `min_iter` (`0`): minimum number of TMLE iterations before checking
#'     convergence.
#'   * `truncate_weights` (`Inf`): positive number at which the clever
#'     weights of the intervention are truncated. `Inf` is no truncation.
#'   * `reduced_weights` (`FALSE`): experimental. If `TRUE`, use the reduced
#'     clever weights prepared by [fit_initial()] with its
#'     `control$reduced_weights` (see Reduced weights there) in place of the
#'     censoring and treatment weights. With a `treatment_model`, needs `a`.
#'   * `targeting` (`"iterative"`): `"one_step_tmle"` targets all risks of
#'     `target` (each cause, and each of `times`) together, along the
#'     universal least favorable submodel in small steps (Rytgaard and van
#'     der Laan). Only in the baseline setting (see Baseline setting).
#'   * `step_size` (`0.1`), `max_steps` (`500`): the first step and the most
#'     steps of `"one_step_tmle"`. A step that does not lower the norm of
#'     the means of the efficient influence curves, or that moves any
#'     estimate by more than `max_jump` (`0.5`) initial standard errors, is
#'     halved; after a step that is taken, the next is `step_growth`
#'     (`1.25`) times larger, up to 10 x `step_size`.
#'   * `line_search` (`FALSE`): if `TRUE`, `"one_step_tmle"` takes, along
#'     each direction, the step that minimizes the norm (with
#'     [stats::optimize()], at most 10 x `step_size` and within
#'     `max_jump`) and then recomputes the direction, instead of small
#'     steps. `max_steps` then bounds the number of evaluations of the
#'     norm; `checks$evaluations` reports how many were used.
#'   * `skip_solved` (`FALSE`): if `TRUE`, `"one_step_tmle"` moves only in
#'     the directions of the targets not yet solved: the solved ones get a
#'     zero mean in the direction (Appendix D of Rytgaard and van der Laan),
#'     while each step must still lower the norm over all targets.
#'   * `weighted_norm` (`"Sigma"`): the norm of `"one_step_tmle"`:
#'     `"Sigma"`, weighted by the inverse covariance of the initial
#'     efficient influence curves (as `weighted.norm = "Sigma"` of the
#'     web-appendix code), so that targets with small variance do not
#'     steer the direction; `"sigma"`, each target weighted by its inverse
#'     variance; `"none"`, the Euclidean norm. `checks$moved_se` gives how
#'     far each estimate moved from the initial one, in initial standard
#'     errors.
#'   * `sigma_floor` (`1e-3`): with `weighted_norm = "Sigma"`, the
#'     eigenvalues of the correlation matrix of the initial efficient
#'     influence curves are bounded below by `sigma_floor` times the
#'     largest before inverting, so that nearly identical targets (a cause
#'     with no events between two of `times`) do not make the norm steer by
#'     their tiny differences. `0` is the plain inverse.
#'     `checks$norm_condition` gives the condition number and how many
#'     eigenvalues were bounded.
#'   * `not_converged` (`"warn"`): in the baseline setting, what to do when
#'     the targeting does not solve the efficient influence curve equation
#'     of a target: `"warn"`, a warning; `"error"`, stop; `"na"`, a warning
#'     and `NA` for its estimate, standard error and intervals (and for the
#'     contrasts of that target). The estimate table always has the columns
#'     `converged` and `unsolved_se`, the mean of the efficient influence
#'     curve in standard errors: to first order how far the estimate can be
#'     off because the equation is not solved.
#'   * `positivity_bound` (`NULL`): in the baseline setting, a lower bound
#'     on the product g S_c of the propensity score and the censoring
#'     survival in the weights (each is also bounded by `min_nuisance`);
#'     `"adaptive"` is 5 / (sqrt(n) log n). A warning is given when the
#'     weights are bounded for more than 1% of the rows at risk, and
#'     `checks$truncated` gives the shares.
#'   * `band_draws` (`10000`): draws for the simultaneous intervals over the
#'     targets in the baseline setting.
#'   * `min_nuisance` (`1e-3`): in the baseline setting, the propensity
#'     score and the censoring survival are each bounded below by this (as
#'     `cut.off.cens` of the web-appendix code), so that the weights stay
#'     finite; the shares of rows bounded are in `checks$truncated`. `0`:
#'     no bound.
#' @param verbose Logical. If `TRUE`, print progress.
#' @param times Optional increasing time points in `(0, tau]` at which to
#'   estimate the risks of `target` together, in the baseline setting (see
#'   Baseline setting). `NULL` (default): at `tau`, as before.
#'
#' @section Baseline setting:
#' With only terminal events and censoring, and hazards that depend only on
#' baseline covariates and treatment (no state variables, intermediate or
#' recurrent processes, or processes as covariates), the risks have closed
#' forms. `times` and `control$targeting = "one_step_tmle"` use them: the
#' risks of all causes in `target` at all `times` come from one fit,
#' targeted one by one (`"iterative"`) or together (`"one_step_tmle"`), with
#' pointwise and simultaneous 95% intervals (`lower_band`, `upper_band`).
#' The result is a `tmle_baseline` object: `estimate` (a row per cause and
#' time), `initial_estimate`, `eic` (individuals x targets) and `checks`.
#' With `a = c(1, 0)`, both arms are estimated (the one-step TMLE moves the
#' hazards of both arms with one norm over all their targets) and
#' `contrasts` holds the risk difference and risk ratio (first minus, or
#' over, second arm) for each cause and time, with standard errors from the
#' EICs (delta method for the ratio) and simultaneous 95% intervals over
#' the causes and times of each contrast.
#' Without `times` or `a = c(1, 0)` and with the default targeting,
#' tmle_estimate() is unchanged.
#'
#' @section Parallel computation:
#' The per-individual computations run in parallel on the
#' [mirai::daemons()] set in the session, if any, such as
#' `mirai::daemons(4)` for 4 local processes.
#'
#' @return An object of class `tmle_estimate`, a list with elements:
#'   * `estimate`: a `data.table` with one row per target process and
#'     columns `target`, `estimate`, its standard error `se`, and the bounds
#'     `lower` and `upper` of a 95% Wald confidence interval. Under a
#'     calibrated intervention, `se_crude` is the standard error that treats
#'     the scaling as known.
#'   * `target`, `intervention` and `a`: as given.
#'   * `method`: `"tmle"`, or `"one_step"` if `control$one_step = TRUE`.
#'   * `eic`: a list, named by target process, with the efficient influence
#'     curve, one value per individual.
#'   * `checks`: a list of diagnostics:
#'     * `iter`, `eic_solved_at`, `se_initial` (the standard error at the
#'       first targeting step) and `converged`: vectors, named by target
#'       process, of the number of iterations, the absolute mean of the
#'       efficient influence curve, and whether the iterations converged. A
#'       warning is given if they did not. Each iteration checks convergence
#'       before updating, so a converged fit made `iter - 1` targeting steps:
#'       `iter = 1` means the initial fit already met the criterion and was
#'       not updated.
#'     * `weights`: a matrix with the quantiles (columns `q50`, `q90`, `q99`
#'       and `q100`) over individuals of each individual's maximal
#'       `intervention`, `censoring` and `treatment` weight, and of their
#'       product `total`, the weight entering the targeting step (rows), as
#'       a positivity diagnostic. The intervention weights are those after
#'       truncation, and the treatment weights are 1 when `a` is not given.
#'       With `control$reduced_weights`, `total` is the product of the
#'       intervention and reduced weights.
#'     * `n_truncated`: the number of individuals whose initial intervention
#'       weight was truncated (0 if `control$truncate_weights = Inf`).
#'     * `ess`: the effective sample size of the intervention, from each
#'       individual's intervention weight \eqn{W} at the end of their
#'       follow-up (the likelihood ratio of the intervened to the observed
#'       processes up to then, after truncation): `n`, the number of
#'       individuals (in arm `a` when `a` is given), `fraction`, the
#'       effective sample fraction \eqn{(\bar W)^2 / \overline{W^2}}
#'       (1 without an intervention; `fraction * n` is the effective sample
#'       size), and `mean_weight`, \eqn{\bar W}, which should be close to 1.
#'
#'     `weights`, `n_truncated` and `ess` are those of the first target
#'     process.
#'
#'   Without a calibrated intervention it also has `initial_estimate`, the
#'   initial plug-in estimates before targeting, named by target process.
#'   With one, it has:
#'   * `calibration`: a `data.table` with the estimated scaling `alpha` and
#'     the exposure `theta` it attains, with standard errors and confidence
#'     intervals.
#'   * `eic_alpha_known`: as `eic`, treating the scaling as known.
#'   * `alpha_eic`: the efficient influence curve of the scaling.
#'   * `checks$calibration`: a list with `converged` (whether a scaling
#'     attaining `theta` was found), `dist` (how far from `theta` it is),
#'     `difference` (the exposure at the scaling minus `theta`, signed),
#'     `alpha_before_final_step` (with `calibration_final_step`),
#'     `c_n` (the tolerance), and the estimated derivatives with respect to
#'     the scaling of the exposure, `derivative_exposure`, and of the
#'     targets, `derivative_target`.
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
#' # The risk of death by tau = 1 without intervention, and if the intensity
#' # of illness were halved:
#' observed <- tmle_estimate(fit, risk(death))
#' halved <- tmle_estimate(fit, risk(death), scale_intensity(illness = 0.5))
#' observed
#' halved
#'
#' # Several targets at once, here the risks of death and of illness themselves:
#' both <- tmle_estimate(
#'   fit,
#'   risk(death, illness),
#'   scale_intensity(illness = 0.5)
#' )
#' both$estimate
#'
#' # The expected years lost before tau rather than the risk:
#' coef(tmle_estimate(fit, years_lost(death), scale_intensity(illness = 0.5)))
#'
#' # Diagnostics: the quantiles over individuals of the largest weights, as a
#' # check of positivity.
#' halved$checks$weights
#'
#' \donttest{
#' # A calibrated intervention: the risk of death if the risk of illness fell
#' # to 80% of its observed value. The first table gives the scaling alpha that
#' # achieves it and the risk of illness, theta, it attains:
#' cal <- tmle_estimate(
#'   fit,
#'   risk(death),
#'   calibrate(risk(illness), relative_change(0.8))
#' )
#' cal
#'
#' # Its standard error accounts for alpha being estimated; se_crude treats
#' # alpha as known:
#' cal$estimate[, c("target", "estimate", "se", "se_crude")]
#' }
#' @export
tmle_estimate <- function(
  initial_fit,
  target,
  intervention = NULL,
  a = NULL,
  control = list(),
  verbose = FALSE,
  times = NULL
) {
  .assert_initial_fit(initial_fit)
  target <- .resolve_parameter(target, initial_fit)
  .assert_parameter(target, initial_fit)
  .assert_intervention(intervention, initial_fit)
  # Stochastic interventions on the baseline treatment.
  if (inherits(a, "treatment_intervention") ||
        (is.list(a) && length(a) > 0 && all(vapply(a, inherits, logical(1), "treatment_intervention")))) {
    control <- .tmle_control(control)
    checkmate::assert_flag(verbose)
    if (!is.null(intervention) || !is.null(times) || control$targeting != "iterative" || control$one_step) {
      stop("shift_treatment() and tilt_treatment() are for the risk at tau by iterative targeting: without ",
           "`intervention`, `times`, control$one_step or control$targeting = \"one_step_tmle\".", call. = FALSE)
    }
    return(.tmle_stochastic(initial_fit, target, a, control, verbose))
  }
  if (length(a) == 2) {
    # both arms together, in the baseline setting (see below)
    for (aa in a) .assert_a(aa, initial_fit)
    if (a[1] == a[2]) stop("The two values of `a` must differ.", call. = FALSE)
  } else {
    .assert_a(a, initial_fit)
  }
  control <- .resolve_target_by_state(.tmle_control(control), initial_fit)
  .assert_reduced_weights(control, initial_fit, a[1])
  checkmate::assert_flag(verbose)

  # The baseline setting (survival and competing risks with baseline
  # covariates only), for several time points, the one-step TMLE or both
  # arms with their contrasts; all other calls are as before.
  if (!is.null(times) || control$targeting == "one_step_tmle" || length(a) == 2) {
    if (!is.null(intervention)) {
      stop("`times`, control$targeting = \"one_step_tmle\" and `a = c(1, 0)` are for ",
           "baseline treatment effects (`a`) without an intervention on processes.",
           call. = FALSE)
    }
    return(.tmle_baseline(initial_fit, target, times, a, control, verbose))
  }

  if (!is.null(intervention) && intervention$type == "calibrate") {
    return(.tmle_calibrated(
      initial_fit,
      target,
      intervention,
      a,
      control,
      verbose
    ))
  }

  if (.is_combined_kind(target)) {
    # combine(), rate() or baseline_mean(): one fit of the whole target.
    fits <- lapply(.target_parameters(target), function(parameter) {
      .fit_parameter(initial_fit, parameter, intervention, a, control, verbose)
    })
  } else {
    fits <- lapply(target$processes, function(process) {
      .tmle_fixed(
        initial_fit,
        process,
        target,
        intervention,
        a,
        control,
        verbose
      )
    })
  }
  out <- .combine_targets(unname(fits))
  out$target <- target
  out$intervention <- intervention
  out$a <- a
  structure(
    out[c(
      "estimate",
      "initial_estimate",
      "target",
      "intervention",
      "a",
      "method",
      "eic",
      "checks"
    )],
    class = "tmle_estimate"
  )
}

# The TMLE of `target` for the single target process `process` under the
# fixed intervention `intervention` (scale_intensity() or NULL), with the
# fallback of control$fallback_by_state: if the default targeting step
# fails (an error, no convergence, or a degenerate jump of the estimate or
# its standard error), the TMLE is redone with target_by_state = TRUE and
# kept unless it fails too and solves the equation worse. The warnings of
# the attempt that is not kept are dropped.
.tmle_fixed <- function(
  initial_fit,
  process,
  target,
  intervention,
  a,
  control,
  verbose,
  derivative = NULL
) {
  attempt <- function(ctl) {
    warns <- list()
    fit <- tryCatch(
      withCallingHandlers(
        .tmle_fixed_once(
          initial_fit, process, target, intervention, a, ctl, verbose,
          derivative
        ),
        warning = function(w) {
          warns[[length(warns) + 1]] <<- w
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    list(fit = fit, warnings = warns)
  }
  failed <- function(fit) {
    if (inherits(fit, "error")) {
      return(TRUE)
    }
    if (!isTRUE(control$one_step) && !all(fit$checks$converged)) {
      return(TRUE)
    }
    # The default step oscillated: the mean of the EIC more than doubled
    # from one iteration to the next (control$step_control).
    if (isTRUE(any(fit$checks$unstable))) {
      return(TRUE)
    }
    # A degenerate jump: the targeting moved far from where it started.
    se0 <- fit$checks$se_initial
    if (is.null(se0) || !all(is.finite(se0)) || any(se0 <= 0)) {
      return(FALSE)
    }
    se1 <- fit$estimate$se
    moved <- abs(fit$estimate$estimate - fit$initial_estimate)
    any(!is.finite(se1)) || any(se1 > 3 * se0) || any(moved > 5 * se0)
  }
  emit <- function(res) {
    for (w in res$warnings) warning(w)
    if (inherits(res$fit, "error")) stop(res$fit)
    res$fit
  }
  first <- attempt(control)
  if (!failed(first$fit) || isTRUE(control$target_by_state) ||
    !isTRUE(control$fallback_by_state) || !is.null(derivative)) {
    return(emit(first))
  }
  if (verbose) {
    message("Default targeting step failed; redoing with target_by_state = TRUE.")
  }
  second <- attempt(utils::modifyList(control, list(target_by_state = TRUE)))
  # Keep the second unless it fails too and solves the equation worse.
  keep.second <- !inherits(second$fit, "error") && (
    inherits(first$fit, "error") || !failed(second$fit) ||
      max(second$fit$checks$eic_solved_at) < max(first$fit$checks$eic_solved_at)
  )
  if (!keep.second) {
    return(emit(first))
  }
  second$fit$checks$fallback <- stats::setNames(
    paste0(
      "target_by_state (default step ",
      if (inherits(first$fit, "error")) {
        paste0("failed: ", conditionMessage(first$fit))
      } else {
        paste0(
          "did not converge or jumped; mean of the EIC ",
          signif(max(first$fit$checks$eic_solved_at), 3),
          ", SE ", signif(max(first$fit$estimate$se), 3)
        )
      },
      ")"
    ),
    process
  )
  emit(second)
}

.tmle_fixed_once <- function(
  initial_fit,
  process,
  target,
  intervention,
  a,
  control,
  verbose,
  derivative = NULL
) {
  alpha <- if (is.null(intervention)) list() else intervention$alpha

  one_step <- control$one_step
  block_size <- control$block_size
  target_by_state <- isTRUE(control$target_by_state)
  # The targeting steps by state applied where the hazards are read, without
  # new matrices (for years lost from the sum over the blocks of time).
  lazy <- target_by_state && isTRUE(control$lazy_by_state)
  steps <- list()
  conv_const <- control$conv_const
  max_iter <- control$max_iter
  min_iter <- control$min_iter
  truncate_weights <- control$truncate_weights

  tmp.long <- copy(initial_fit$tmp_long)
  space <- initial_fit$state_space
  states <- space$states
  S <- nrow(states)
  if (is.unsorted(order(tmp.long[["id"]], tmp.long[["time"]]))) {
    stop(
      "Internal error: tmp_long is not ordered by id and time.",
      call. = FALSE
    )
  }
  # The hazards in each state, a list named by process of matrices with a
  # row per row of tmp.long and a column per state.
  hazards <- .arm_hazards(initial_fit, a, tmp.long)
  .set_treatment(tmp.long, initial_fit, a)

  n <- length(unique(tmp.long[["id"]]))

  process.names <- initial_fit$process_names
  process.deltas <- initial_fit$process_deltas
  process.types <- initial_fit$process_types

  at.risks <- initial_fit$at_risks
  # The number of events of each process that the state space tracks.
  count.caps <- initial_fit$count_caps
  if (is.null(count.caps)) {
    count.names <- intersect(process.names, names(states))
    count.caps <- vapply(
      stats::setNames(nm = count.names),
      function(name) max(states[[name]]),
      numeric(1)
    )
  }

  target.name <- process
  z.present <- length(alpha) > 0

  #--------------------------------
  #-- initialization step:

  # Only the first event of a recurrent target counts: as a one-jump target,
  # its Q is 1 in every state after its first event, so the rows there add
  # nothing to the clever covariates. They are kept, since the Q recursion
  # of each individual runs over all their rows up to tau.
  if (target$only_first && process.types[[target.name]] == "recurrent") {
    if (!target.name %in% names(tmp.long)) {
      stop(
        "only_first needs the number of events of ",
        target.name,
        " in the state space; use it as a covariate in a hazard model.",
        call. = FALSE
      )
    }
    process.types[[target.name]] <- "one_jump"
  }

  tmp.long[, at.risk := (time <= final.time)]

  if (target.name %in% names(at.risks)) {
    if (process.types[target.name] == "one_jump") {
      # Each individual is at risk up to and including the row of the
      # target's event, including periods where the target is not yet
      # possible.
      target.delta <- process.deltas[match(target.name, process.names)]
      tmp.long[,
        at.risk := at.risk *
          (cumsum(shift(delta == target.delta, fill = FALSE)) == 0),
        by = "id"
      ]
    }
  }

  target.only <- NULL
  if (!is.null(target$when)) {
    when <- .state_function(
      target$when[[2]],
      setdiff(names(states), "state"),
      environment(target$when),
      "`when`"
    )
    .check_beyond_caps(
      when,
      states,
      count.caps,
      initial_fit$count_upper,
      paste0("The `when` condition ", .deparse_one_line(target$when[[2]]))
    )
    target.only <- when(states)
  }
  # A condition given directly on the states (rate() sets it: the jumps
  # that enter or leave a risk set).
  if (!is.null(target$when_states)) {
    if (length(target$when_states) != nrow(states)) {
      stop("Internal error: `when_states` must have one value per state.", call. = FALSE)
    }
    target.only <- as.logical(target$when_states)
  }

  for (process.name in process.names[!(process.names %in% names(at.risks))]) {
    tmp.long[, (paste0("at.risk.", process.name)) := at.risk]
  }

  for (name.kk in names(alpha)) {
    if (
      !name.kk %in% names(tmp.long) &&
        process.types[[name.kk]] != "terminal"
    ) {
      stop(
        "To intervene on ",
        name.kk,
        ", its number of events must be in the state space; use it as a ",
        "covariate in a hazard model.",
        call. = FALSE
      )
    }
  }

  # The factor at the observed counts, for the weights and scores, with the
  # counts capped as in the state space so that it matches the factor of
  # the observed state below. A factor that changes beyond the caps would
  # differ between the two.
  data.observed <- as.list(tmp.long)
  for (count.name in intersect(names(count.caps), names(data.observed))) {
    data.observed[[count.name]] <- pmin(
      data.observed[[count.name]],
      count.caps[[count.name]]
    )
  }
  for (name.kk in names(alpha)) {
    if (inherits(alpha[[name.kk]], "formula")) {
      .check_beyond_caps(
        function(data) .alpha_values(alpha[[name.kk]], data, name.kk),
        data.observed,
        count.caps,
        initial_fit$count_upper,
        paste0(
          "The factor of ",
          name.kk,
          " in the intervention, ",
          .deparse_one_line(alpha[[name.kk]][[2]]),
          ","
        )
      )
    }
    tmp.long[,
      (paste0("alpha.", name.kk)) := .alpha_values(
        alpha[[name.kk]],
        data.observed,
        name.kk
      )
    ]
  }

  #--------------------------------
  #-- compute clever weights:

  # Recompute the intervention's clever weights from the current hazards,
  # truncated at truncate_weights. Returns the number of individuals whose
  # weight was truncated.
  update_weights <- function() {
    .update_alpha_weights(tmp.long, names(alpha))
    if (is.infinite(truncate_weights)) {
      return(0)
    }
    truncated <- tmp.long[["time"]] <= tmp.long[["final.time"]] &
      tmp.long[["clever.weight.alpha"]] > truncate_weights
    tmp.long[truncated, clever.weight.alpha := truncate_weights]
    length(unique(tmp.long[["id"]][truncated]))
  }

  if (z.present) {
    n.truncated <- update_weights()
  } else {
    tmp.long[, clever.weight.alpha := 1]
    n.truncated <- 0
  }

  # Quantiles over individuals of each individual's maximal weight up to
  # their final time, as a positivity diagnostic.
  weight_quantiles <- function(w) {
    keep <- tmp.long[["time"]] <= tmp.long[["final.time"]]
    per_id <- tapply(w[keep], tmp.long[["id"]][keep], max)
    quantile(per_id, c(0.5, 0.9, 0.99, 1), names = FALSE)
  }

  # Taken before clever.weight is overwritten by the combined censoring and
  # treatment weight below.
  cens.weights <- weight_quantiles(tmp.long[["clever.weight"]])

  if (length(a) > 0) {
    a.weight.col <- paste0("clever.weight.a", a)
    a.weights <- weight_quantiles(tmp.long[,
      (A0.obs == a) / (pi.A0.1^(A0.obs == 1) * (1 - pi.A0.1)^(A0.obs == 0))
    ])
    tmp.long[, clever.weight := tmp.long[[a.weight.col]]]
  } else {
    a.weights <- rep(1, 4)
  }
  if (control$reduced_weights) {
    tmp.long[, clever.weight := tmp.long[[.reduced_weight_column(a)]]]
  }

  weights <- rbind(
    intervention = weight_quantiles(tmp.long[["clever.weight.alpha"]]),
    censoring = cens.weights,
    treatment = a.weights,
    total = weight_quantiles(
      tmp.long[["clever.weight"]] * tmp.long[["clever.weight.alpha"]]
    )
  )
  colnames(weights) <- c("q50", "q90", "q99", "q100")
  ess <- .effective_sample(tmp.long, a)

  #--------------------------------
  #-- counterfactual hazards of the intervened processes:

  # The hazard of state s is scaled by the factor evaluated at the state
  # variables of state s, not at the observed ones, since the Q recursion
  # moves through all states.
  state.cols <- setdiff(names(states), "state")
  # A factor per process that the recursion multiplies the hazards by where
  # it reads them (.q_clever_columns()): a constant intervention factor and
  # the targeting steps change it instead of the matrices, which are then
  # never copied. A factor given as a formula, which can differ by state and
  # row, is still applied to the matrix.
  hazard.scale <- stats::setNames(rep(1, length(hazards)), names(hazards))
  for (name.kk in names(alpha)) {
    h <- hazards[[name.kk]]
    if (is.null(h)) {
      next
    }
    if (!inherits(alpha[[name.kk]], "formula") && length(alpha[[name.kk]]) == 1) {
      hazard.scale[[name.kk]] <- hazard.scale[[name.kk]] * as.numeric(alpha[[name.kk]])
      next
    }
    data.kk <- as.list(tmp.long)
    for (state.kk in seq_len(S)) {
      for (col in state.cols) {
        data.kk[[col]] <- rep(states[[col]][state.kk], nrow(tmp.long))
      }
      h[, state.kk] <- .alpha_values(alpha[[name.kk]], data.kk, name.kk) *
        h[, state.kk]
    }
    hazards[[name.kk]] <- h
  }

  # As .as_probabilities_by_state() after each targeting step: a process
  # whose hazard (with its factor) is above 1 in some state is materialized
  # with its factor and transformed with 1 - exp(-x) in those states, as
  # before; without values above 1 nothing is done. The largest value in
  # each state (column) is computed only when it can matter: the matrices
  # of fit_initial() are at most 1, so a process with factor at most 1 that
  # has not been rewritten here (`modified`) is skipped.
  col.max <- stats::setNames(vector("list", length(hazards)), names(hazards))
  modified <- stats::setNames(rep(FALSE, length(hazards)), names(hazards))
  column_max <- .column_max
  for (name.kk in intersect(names(alpha), names(hazards))) {
    # rewritten above unless the factor is a single number
    modified[[name.kk]] <- inherits(alpha[[name.kk]], "formula") || length(alpha[[name.kk]]) != 1
  }
  max.rows <- if (is.null(control$chunk_rows)) {
    max(1, floor(control$chunk_gb * 1024^3 / (8 * max(1, S) * 4)))
  } else {
    control$chunk_rows
  }
  apply_cap <- function() {
    for (name in names(hazards)) {
      sc <- hazard.scale[[name]]
      if (sc <= 1 && !modified[[name]]) {
        next
      }
      if (is.null(col.max[[name]])) {
        col.max[[name]] <<- if (lazy && length(steps) > 0) {
          lazy_column_max(name)
        } else {
          column_max(hazards[[name]])
        }
      }
      if (!any(col.max[[name]] * sc > 1)) {
        next
      }
      if (lazy) {
        # As below, as one more operation of the last step: the hazards
        # times sc, and 1 - exp(-x) in the states with a value above 1.
        cols <- which(col.max[[name]] * sc > 1)
        if (length(steps) == 0) {
          steps[[1]] <<- list(Q = NULL, nxt = NULL, ops = list())
        }
        k <- length(steps)
        op <- steps[[k]]$ops[[name]]
        if (is.null(op)) {
          op <- list(scale = sc, eps = 0, cap = cols)
        } else {
          op$cap <- cols
          if (sc != 1) {
            stop("Internal error: a scale after a lazy targeting step.", call. = FALSE)
          }
        }
        steps[[k]]$ops[[name]] <<- op
        hazard.scale[[name]] <<- 1
        modified[[name]] <<- TRUE
        m <- col.max[[name]] * sc
        m[cols] <- 1 - exp(-m[cols])
        col.max[[name]] <<- m
        next
      }
      h <- hazards[[name]] * sc
      hazard.scale[[name]] <<- 1
      h <- .as_probabilities_by_state(stats::setNames(list(h), name), FALSE, verbose)[[name]]
      hazards[[name]] <<- h
      modified[[name]] <<- TRUE
      col.max[[name]] <<- column_max(h)
    }
    invisible(NULL)
  }

  # The analytic derivative in the factor of process `derivative` (see
  # .q_clever_columns()): its factor alpha must be a single number (1 if it
  # is not intervened on). The hazard of z without alpha is its hazards
  # times hazard.scale / alpha, or, for alpha = 0, times the product of its
  # targeting steps fluct.z.
  if (!is.null(derivative)) {
    if (target_by_state) {
      stop("The analytic derivative is not available with target_by_state.", call. = FALSE)
    }
    if (is.null(hazards[[derivative]])) {
      stop("The analytic derivative needs the hazards of ", derivative, ".", call. = FALSE)
    }
    alpha.z <- if (derivative %in% names(alpha)) alpha[[derivative]] else 1
    if (inherits(alpha.z, "formula") || length(alpha.z) != 1) {
      stop(
        "The analytic derivative needs a single number as the factor of ",
        derivative,
        ".",
        call. = FALSE
      )
    }
    alpha.z <- as.numeric(alpha.z)
    fluct.z <- 1
    deriv.init <- NA_real_
    deriv.final <- NA_real_
  }

  #--------------------------------
  #-- tmle iterations:

  converged <- FALSE
  # Step control of the default targeting step (control$step_control): the
  # norm |mean(EIC)| of the previous iteration, the factor the steps are
  # multiplied by (halved each time the norm grows), and whether it ever
  # more than doubled (checks$unstable; .tmle_fixed() then falls back).
  step.control <- !target_by_state && !isFALSE(control$step_control)
  prev.norm <- Inf
  damp <- 1
  unstable <- FALSE
  years_lost <- target$estimand == "years_lost"
  clever.Q.label <- if (years_lost) {
    "clever.Q.years.lost."
  } else {
    "clever.Q."
  }

  # The intervention's factor on the score of process number jj: its alpha
  # for the intervened processes, else 1.
  alpha.factor <- function(jj) {
    name.jj <- process.names[jj]
    if (name.jj %in% names(alpha)) {
      return(tmp.long[[paste0("alpha.", name.jj)]])
    }
    1
  }

  # Per-individual score of process jj.
  score <- function(jj) {
    name.jj <- process.names[jj]
    s <- alpha.factor(jj) *
      tmp.long[["clever.weight"]] *
      tmp.long[["clever.weight.alpha"]] *
      tmp.long[[paste0(clever.Q.label, name.jj)]] *
      ((tmp.long[["delta"]] == process.deltas[jj]) -
        tmp.long[[paste0("at.risk.", name.jj)]] *
          tmp.long[[paste0("P.", name.jj)]])
    keep <- tmp.long[["at.risk"]] == 1
    rowsum(s[keep], tmp.long[["id"]][keep], reorder = FALSE)[, 1]
  }

  # The eps at which the mean score of process jj is zero once its hazards
  # are multiplied by fluct = exp(eps), or exp(eps * clever) if
  # target_by_state. Summed over the rows the score is
  # sum(w * (dN - dLambda * fluct)): with the same fluct in every row its
  # root is log(sum(w * dN) / sum(w * dLambda)), else it is solved for
  # numerically.
  solve_eps <- function(jj) {
    name.jj <- process.names[jj]
    keep <- tmp.long[["at.risk"]] == 1
    clever <- tmp.long[[paste0(clever.Q.label, name.jj)]][keep]
    w <- (alpha.factor(jj) *
      tmp.long[["clever.weight"]] *
      tmp.long[["clever.weight.alpha"]])[keep] *
      clever
    d.n <- (tmp.long[["delta"]] == process.deltas[jj])[keep]
    d.lambda <- (tmp.long[[paste0("at.risk.", name.jj)]] *
      tmp.long[[paste0("P.", name.jj)]])[keep]
    if (!target_by_state) {
      ratio <- sum(w * d.n) / sum(w * d.lambda)
      if (is.finite(ratio) && ratio > 0) {
        return(log(ratio))
      }
    }
    n.ids <- length(unique(tmp.long[["id"]][keep]))
    nleqslv(0, function(eps) {
      fluct <- if (target_by_state) exp(eps * clever) else exp(eps)
      sum(w * (d.n - d.lambda * fluct)) / n.ids
    })$x
  }

  # For the lazy steps: each row's next row within its individual (itself
  # at the last), and the largest hazard of a process in each state with
  # the steps so far (block by block, without new matrices).
  if (lazy) {
    ids.all <- tmp.long[["id"]]
    n.all <- length(ids.all)
    nxt.global <- seq_len(n.all)
    not.last <- c(ids.all[-1L] == ids.all[-n.all], FALSE)
    nxt.global[not.last] <- nxt.global[not.last] + 1L
    lazy_column_max <- function(name) {
      inputs <- tmp.long[, .q_clever_inputs(tmp.long), with = FALSE]
      mx <- NULL
      for (rows in .row_blocks(inputs[["id"]], max.rows)) {
        r <- .q_clever_columns(
          dt = if (length(rows) == nrow(inputs)) inputs else inputs[rows],
          hazards = hazards, space = space, process_types = process.types,
          parameter = target.name, target_only = target.only,
          hazard_rows = rows, lazy_steps = steps, column_max_of = name
        )
        mx <- if (is.null(mx)) r$col_max[[name]] else pmax(mx, r$col_max[[name]])
      }
      mx
    }
  }

  for (iter in 1:max_iter) {
    if (verbose) {
      message("TMLE iteration ", iter)
    }

    inputs <- tmp.long[, .q_clever_inputs(tmp.long), with = FALSE]
    q.args <- list(
      space = space,
      process_types = process.types,
      parameter = target.name,
      target_only = target.only,
      get_years_lost = years_lost,
      years_lost_block_size = block_size,
      years_lost_tau = initial_fit$tau,
      clever_by_state = target_by_state && !lazy,
      hazard_scale = hazard.scale,
      return_Q = lazy
    )
    if (!is.null(derivative)) {
      q.args$derivative_of <- derivative
      q.args$derivative_scale <- if (alpha.z > 0) {
        hazard.scale[[derivative]] / alpha.z
      } else {
        fluct.z
      }
    }
    if (.n_workers() <= 1) {
      # Without workers: blocks of whole ids of about max.rows rows (from
      # control$chunk_rows, or else from control$chunk_gb: about four rows x
      # states matrices of doubles live in the recursion of a block),
      # one after the other, reading the hazard matrices by row (no copies),
      # so that the recursion's working matrices scale with the block.
      q.cols <- lapply(.row_blocks(inputs[["id"]], max.rows), function(rows) {
        do.call(.q_clever_columns, c(
          list(dt = if (length(rows) == nrow(inputs)) inputs else inputs[rows],
               hazards = hazards, hazard_rows = rows, lazy_steps = steps),
          q.args
        ))
      })
    } else {
      # One chunk of consecutive ids per worker, with only the columns and
      # hazards the recursion reads.
      id.chunks <- .chunks(unique(inputs[["id"]]), .n_workers())
      chunks <- lapply(id.chunks, function(ids) {
        rows <- which(inputs[["id"]] %in% ids)
        list(
          dt = inputs[rows],
          hazards = lapply(hazards, function(h) h[rows, , drop = FALSE]),
          # the steps for these rows only, with their next rows among them
          lazy_steps = lapply(steps, function(st) {
            if (is.null(st$Q) && is.null(st$A)) {
              return(st)
            }
            if (!is.null(st$A)) {
              st$A <- st$A[rows, , drop = FALSE]
              st$W <- st$W[rows]
              return(st)
            }
            st$Q <- st$Q[rows, , drop = FALSE]
            st$nxt <- match(st$nxt[rows], rows)
            st
          })
        )
      })
      q.cols <- do.call(.parallel_lapply, c(list(chunks, .q_clever_chunk), q.args))
      rm(chunks)
    }
    rm(inputs)
    if (lazy && years_lost) {
      A.full <- do.call(rbind, lapply(q.cols, `[[`, "A_mat"))
      W.full <- unlist(lapply(q.cols, `[[`, "W"), use.names = FALSE)
    } else if (lazy) {
      Q.full <- do.call(rbind, lapply(q.cols, `[[`, "Q_mat"))
    }
    for (name in setdiff(names(q.cols[[1]]), c("by_state", "Q_mat", "A_mat", "W"))) {
      set(
        tmp.long,
        j = name,
        value = unlist(lapply(q.cols, `[[`, name), use.names = FALSE)
      )
    }
    # The clever covariates in each state, as the hazards.
    clever.by.state <- if (target_by_state) {
      lapply(
        stats::setNames(nm = names(q.cols[[1]]$by_state)),
        function(name) {
          do.call(rbind, lapply(q.cols, function(q) q$by_state[[name]]))
        }
      )
    }
    rm(q.cols)

    #-- current estimator for target parameter:
    target.est <- mean(tmp.long[, Q[1], by = "id"][[2]])
    if (!is.null(derivative)) {
      deriv.final <- mean(tmp.long[, dQ[1], by = "id"][[2]])
      if (iter == 1) {
        deriv.init <- deriv.final
      }
    }

    if (iter == 1) {
      g.est <- target.est
    }

    # Q at baseline for every individual; the scores, over the at-risk rows
    # only, are added by id.
    eic.dt <- tmp.long[, .(eic = Q[1] - target.est), by = "id"]
    eic <- eic.dt[["eic"]]
    eic.ids <- as.character(eic.dt[["id"]])

    clever.ids <- which(vapply(
      process.names,
      function(process.name) {
        paste0(clever.Q.label, process.name) %in% names(tmp.long)
      },
      logical(1)
    ))

    for (process.jj in clever.ids) {
      s <- score(process.jj)
      idx <- match(names(s), eic.ids)
      eic[idx] <- eic[idx] + s
    }

    if (iter == 1) {
      se.init <- sqrt(mean(eic^2 / n))

      # In practice much more stable:
      target.se <- sqrt(mean(eic^2 / n))
    }

    if (one_step) {
      one.step.est <- mean(eic + target.est)
      break
    }

    if (verbose) {
      message("Mean of the efficient influence curve: ", abs(mean(eic)))
    }
    if (step.control) {
      norm.now <- abs(mean(eic))
      if (is.finite(prev.norm) && norm.now > prev.norm) {
        if (norm.now > 2 * prev.norm) {
          unstable <- TRUE
        }
        damp <- damp / 2
        if (verbose) {
          message("The mean of the EIC grew: the next steps are multiplied by ", damp, ".")
        }
      }
      prev.norm <- norm.now
    }

    if (iter > min_iter) {
      # se.init (fixed at iteration 1) keeps this threshold stable rather
      # than moving with each iteration's eic.
      if (abs(mean(eic)) <= conv_const * se.init / (log(n))) {
        converged <- TRUE
        if (verbose) {
          message("Converged after ", iter - 1, " targeting step(s).")
        }
        break
      }
    }

    new.ops <- list()
    for (process.jj in clever.ids) {
      name.jj <- process.names[process.jj]
      eps.jj <- solve_eps(process.jj)
      if (step.control) {
        eps.jj <- damp * eps.jj
      }
      if (verbose) {
        message("eps.", name.jj, " = ", eps.jj)
      }
      col <- paste0("P.", name.jj)
      if (target_by_state) {
        tmp.long[,
          (col) := get(col) *
            exp(eps.jj * get(paste0(clever.Q.label, name.jj)))
        ]
        if (!is.null(hazards[[name.jj]]) && lazy) {
          new.ops[[name.jj]] <- list(scale = hazard.scale[[name.jj]], eps = eps.jj, cap = integer())
          hazard.scale[[name.jj]] <- 1
          modified[[name.jj]] <- TRUE
          col.max[name.jj] <- list(NULL)
        } else if (!is.null(hazards[[name.jj]])) {
          hazards[[name.jj]] <- hazards[[name.jj]] * hazard.scale[[name.jj]] *
            exp(eps.jj * clever.by.state[[name.jj]])
          hazard.scale[[name.jj]] <- 1
          modified[[name.jj]] <- TRUE
          col.max[name.jj] <- list(NULL)
        }
      } else {
        tmp.long[, (col) := get(col) * exp(eps.jj)]
        if (!is.null(hazards[[name.jj]])) {
          hazard.scale[[name.jj]] <- hazard.scale[[name.jj]] * exp(eps.jj)
        }
        if (!is.null(derivative) && name.jj == derivative) {
          fluct.z <- fluct.z * exp(eps.jj)
        }
      }
    }

    if (lazy && length(new.ops) > 0) {
      steps[[length(steps) + 1]] <- if (years_lost) {
        list(A = A.full, W = W.full, ops = new.ops)
      } else {
        list(Q = Q.full, nxt = nxt.global, ops = new.ops)
      }
    }
    if (lazy && years_lost) {
      rm(A.full, W.full)
    } else if (lazy) {
      rm(Q.full)
    }

    if (z.present) {
      update_weights()
    }

    for (name.P in paste0("P.", process.names)) {
      set(
        tmp.long,
        j = name.P,
        value = .as_probabilities(tmp.long[[name.P]], name.P, FALSE, verbose)
      )
    }
    apply_cap()
  }

  if (!one_step && !converged) {
    warning(
      "TMLE for target '",
      target.name,
      "' did not converge in control$max_iter = ",
      max_iter,
      " iterations; the mean of the efficient influence curve is ",
      signif(abs(mean(eic)), 3),
      "."
    )
  }

  list(
    estimate = .wald_table(
      target.name,
      if (one_step) one.step.est else target.est,
      target.se
    ),
    initial_estimate = stats::setNames(g.est, target.name),
    method = if (one_step) "one_step" else "tmle",
    eic = stats::setNames(list(eic), target.name),
    checks = list(
      iter = stats::setNames(iter, target.name),
      eic_solved_at = stats::setNames(abs(mean(eic)), target.name),
      se_initial = stats::setNames(se.init, target.name),
      converged = stats::setNames(converged, target.name),
      unstable = stats::setNames(unstable, target.name),
      weights = weights,
      n_truncated = n.truncated,
      ess = ess
    ),
    # d estimate / d alpha of the plug-in at the initial and at the final
    # (targeted) hazards, with `derivative`
    derivative = if (!is.null(derivative)) {
      c(initial = deriv.init, final = deriv.final)
    }
  )
}

# Combine single-process .tmle_fixed() fits under the same intervention into
# one. The weight diagnostics are those of the first process.
.combine_targets <- function(fits) {
  out <- fits[[1]]
  out$estimate <- rbindlist(lapply(fits, function(fit) fit$estimate))
  out$initial_estimate <- unlist(lapply(fits, function(fit) {
    fit$initial_estimate
  }))
  out$eic <- unlist(lapply(fits, function(fit) fit$eic), recursive = FALSE)
  for (check in c("iter", "eic_solved_at", "se_initial", "converged", "unstable", "fallback")) {
    out$checks[[check]] <- unlist(lapply(fits, function(fit) {
      fit$checks[[check]]
    }))
  }
  out
}

# The factor `alpha` of scale_intensity() on process `name`, one value per
# row of `data` (a data.table or a list of equal-length columns): a number,
# or a one-sided formula evaluated in the columns of `data`.
.alpha_values <- function(alpha, data, name) {
  n.rows <- length(data[["time"]])
  if (!inherits(alpha, "formula")) {
    return(rep(alpha, n.rows))
  }
  values <- tryCatch(
    eval(alpha[[2]], data, environment(alpha)),
    error = function(e) {
      stop(
        "Could not evaluate the factor of ",
        name,
        " in scale_intensity(), ",
        .deparse_one_line(alpha),
        ": ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  if (length(values) == 1) {
    values <- rep(values, n.rows)
  }
  if (
    !is.numeric(values) ||
      length(values) != n.rows ||
      anyNA(values) ||
      any(values < 0)
  ) {
    stop(
      "The factor of ",
      name,
      " in scale_intensity() must give one non-negative number per row.",
      call. = FALSE
    )
  }
  values
}

# Clever weight of the intervention on the processes `names`, each with its
# factor in the column alpha.<name>: the likelihood ratio of the intervened
# to the observed process up to t-, the product over them and over earlier
# rows of alpha^dN * exp(-(alpha - 1) * dLambda). dN is read off the count
# column of the process; a terminal process without one has no event while
# follow-up continues.
.update_alpha_weights <- function(tmp.long, names) {
  id <- tmp.long[["id"]]
  n.rows <- length(id)
  # The last row of each id, whose ratio is not used.
  last <- c(id[-1L] != id[-n.rows], TRUE)
  weight <- rep(1, n.rows)
  for (name.kk in names) {
    alpha.kk <- tmp.long[[paste0("alpha.", name.kk)]]
    d.lambda <- tmp.long[[paste0("at.risk.", name.kk)]] *
      tmp.long[[paste0("P.", name.kk)]]
    if (name.kk %in% names(tmp.long)) {
      count <- tmp.long[[name.kk]]
      d.n <- c(count[-1L] - count[-n.rows], 0)
      d.n[last] <- 0
    } else {
      d.n <- 0
    }
    ratio <- alpha.kk^d.n * exp(-(alpha.kk - 1) * d.lambda)
    # The product over the earlier rows of the id: the cumulative product
    # of the ratios shifted down one row, restarting at 1 at each id.
    shifted <- c(1, ratio[-n.rows])
    shifted[c(TRUE, last[-n.rows])] <- 1
    weight <- weight *
      unlist(
        lapply(split(shifted, cumsum(c(TRUE, last[-n.rows]))), cumprod),
        use.names = FALSE
      )
  }
  set(tmp.long, j = "clever.weight.alpha", value = weight)
  invisible(tmp.long)
}

# Effective sample size of the intervention: each individual's intervention
# weight at the end of their follow-up, the clever.weight.alpha of their last
# row up to final.time (rows are in time order within id), restricted to
# arm `a` when it is given. Returns n, the effective sample fraction
# mean(W)^2 / mean(W^2) and mean(W).
.effective_sample <- function(tmp.long, a) {
  keep <- tmp.long[["time"]] <= tmp.long[["final.time"]]
  id <- tmp.long[["id"]][keep]
  last <- c(id[-1L] != id[-length(id)], TRUE)
  w <- tmp.long[["clever.weight.alpha"]][keep][last]
  if (length(a) > 0) {
    w <- w[tmp.long[["A0.obs"]][keep][last] == a]
  }
  c(n = length(w), fraction = mean(w)^2 / mean(w^2), mean_weight = mean(w))
}

# A scale_intensity() of process `name` by the number `alpha`.
.scale_one <- function(name, alpha) {
  do.call(scale_intensity, stats::setNames(list(alpha), name))
}

# The rows 1..length(id) in blocks of whole ids (the rows of an id are
# consecutive) of about `max_rows` rows each: an id goes to the block of
# its first row, so a block can exceed max_rows by the rows of its last id.
# One block with all rows if max_rows is at least their number.
.row_blocks <- function(id, max_rows) {
  n <- length(id)
  if (n == 0L) {
    return(list())
  }
  if (!is.finite(max_rows) || n <= max_rows) {
    return(list(seq_len(n)))
  }
  first <- which(c(TRUE, id[-1L] != id[-n]))
  block <- (first - 1L) %/% max_rows
  block <- rep(block, diff(c(first, n + 1L)))
  unname(split(seq_len(n), block))
}

.assert_initial_fit <- function(initial_fit) {
  checkmate::assert_class(initial_fit, "initial_fit")
}

# The hazards in each state of `initial_fit` under baseline treatment `a`,
# or, without `a`, under the observed treatment: those of each individual's
# observed arm (in the column A0.obs of tmp.long), so that the estimate is
# as for a fit without a treatment_model.
.arm_hazards <- function(initial_fit, a, tmp.long) {
  hazards <- initial_fit$hazards
  if (is.null(initial_fit$treatment_model)) {
    return(hazards[[.arm_name()]])
  }
  if (!is.null(a)) {
    return(hazards[[.arm_name(a)]])
  }
  if (!setequal(initial_fit$arms, 0:1)) {
    stop(
      "Without a, tmle_estimate() estimates under the observed treatment, ",
      "which needs fit_initial() to prepare both arms, but it prepared only ",
      "a = ",
      paste(initial_fit$arms, collapse = ", "),
      ". Give a, or refit with arms = c(0, 1).",
      call. = FALSE
    )
  }
  treated <- which(tmp.long[["A0.obs"]] == 1)
  mixed <- hazards[[.arm_name(0)]]
  for (name in names(mixed)) {
    mixed[[name]][treated, ] <- hazards[[.arm_name(1)]][[name]][treated, ]
  }
  mixed
}

# With a treatment_model, fit_initial() keeps the observed treatment in
# A0.obs and leaves the treatment column at the last arm. Set the treatment
# column to `a`, or, without `a`, to the observed treatment.
.set_treatment <- function(tmp.long, initial_fit, a) {
  if (is.null(initial_fit$treatment_model)) {
    return(invisible(tmp.long))
  }
  treatment.name <- all.vars(initial_fit$treatment_model[[2]])
  set(
    tmp.long,
    j = treatment.name,
    value = if (is.null(a)) tmp.long[["A0.obs"]] else a
  )
  invisible(tmp.long)
}

# A baseline treatment value `a` must be one that fit_initial() prepared.
.assert_a <- function(a, initial_fit, var_name = "a") {
  checkmate::assert_int(
    a,
    lower = 0,
    upper = 1,
    null.ok = TRUE,
    .var.name = var_name
  )
  if (is.null(a) || a %in% initial_fit$arms) {
    return(invisible(a))
  }
  if (length(initial_fit$arms) == 0) {
    stop(
      var_name,
      " requires a treatment_model in fit_initial().",
      call. = FALSE
    )
  }
  stop(
    var_name,
    " must be one of the values prepared by fit_initial(): ",
    paste(initial_fit$arms, collapse = ", "),
    ".",
    call. = FALSE
  )
}
