#' Trace the intervention curve over a grid of intensity scalings
#'
#' For each scaling `alpha` of the intensity of the exposure process,
#' estimates the exposure and the target under [scale_intensity()] with
#' that `alpha`. Plotting the target estimates against the exposure
#' estimates traces out how the target responds to changes in the exposure
#' on its own scale, such as its risk. The standard errors of the target
#' estimates account for calibrating to the estimated exposure rather than
#' to `alpha`, as in [calibrate()].
#'
#' @inheritParams tmle_estimate
#' @param target The target parameter: [risk()] or [years_lost()] of one or
#'   more processes.
#' @param exposure The exposure: [risk()] or [years_lost()] of the single
#'   process whose intensity is scaled.
#' @param alpha Non-negative numeric vector. The scalings to evaluate.
#' @param process Optional name of the process scaled by `alpha`, for an
#'   exposure made by [combine()] without its own `process`.
#' @param fixed Optional [scale_intensity()] of other processes, applied with
#'   known factors at every alpha, such as `scale_intensity(stop_treatment = 0)`
#'   for the curve under sustained treatment. It must not include the
#'   exposure process.
#'
#' @return An object of class `intervention_curve`, a list with elements:
#'   * `estimate`: a `data.table` with one row per value of `alpha` and
#'     target process, and columns `alpha`, `target`, the exposure
#'     (`exposure_estimate`, with standard error `exposure_se`), and the
#'     target (`estimate`, with standard error `se` and the bounds `lower`
#'     and `upper` of a 95% Wald confidence interval).
#'   * `target`, `exposure` and `a`: as given.
#'   * `checks`: a `data.table` with the estimated derivatives with respect
#'     to `alpha` of the exposure (`derivative_exposure`) and target
#'     (`derivative_target`) estimates, per `alpha` and target process.
#'   * `eic`: a list with, per value of `alpha`, the influence curves of the
#'     exposure estimate (`exposure_eic`), of `alpha` calibrated to it
#'     (`alpha_eic`), and lists named by target process of the target
#'     estimates accounting for its calibration (`eic`) and treating `alpha`
#'     as known (`eic_alpha_known`), as in [tmle_estimate()].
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
#' \donttest{
#' # How the risk of death responds to the risk of illness, as the intensity
#' # of illness is scaled from 0 (no illness) to 2 (twice the observed
#' # intensity):
#' curve <- intervention_curve(
#'   fit,
#'   risk(death),
#'   exposure = risk(illness),
#'   alpha = c(0, 0.5, 1, 2)
#' )
#' curve
#'
#' # Plot the risk of death against the risk of illness, with 95% confidence
#' # intervals:
#' est <- curve$estimate
#' plot(
#'   est$exposure_estimate,
#'   est$estimate,
#'   type = "b",
#'   ylim = range(est$lower, est$upper),
#'   xlab = "Risk of illness by time 1",
#'   ylab = "Risk of death by time 1"
#' )
#' arrows(
#'   est$exposure_estimate,
#'   est$lower,
#'   est$exposure_estimate,
#'   est$upper,
#'   angle = 90,
#'   code = 3,
#'   length = 0.03
#' )
#' }
#' @export
intervention_curve <- function(
  initial_fit,
  target,
  exposure,
  alpha = seq(0, 5, length.out = 10),
  a = NULL,
  control = list(),
  verbose = FALSE,
  fixed = NULL,
  process = NULL
) {
  .assert_initial_fit(initial_fit)
  target <- .resolve_parameter(target, initial_fit)
  .assert_parameter(target, initial_fit)
  exposure <- .resolve_parameter(exposure, initial_fit)
  .assert_parameter(exposure, initial_fit, "exposure")
  checkmate::assert_string(process, null.ok = TRUE)
  # The process scaled by alpha: the exposure's own for risk(), years_lost()
  # and rate(); for combine() its `process` or `process` here.
  z_name <- .scaled_process(exposure, process)
  combined.exposure <- .is_combined_kind(exposure)
  if (!is.null(fixed)) {
    if (!inherits(fixed, "tmle_intervention") || fixed$type != "scale_intensity") {
      stop("`fixed` must be given by scale_intensity().")
    }
    if (z_name %in% names(fixed$alpha)) {
      stop(
        "`fixed` must not scale the exposure process ",
        z_name,
        ", which the curve scales by alpha."
      )
    }
    .assert_intervention(fixed, initial_fit)
  }
  checkmate::assert_numeric(
    alpha,
    lower = 0,
    finite = TRUE,
    any.missing = FALSE,
    min.len = 1
  )
  .assert_a(a, initial_fit)
  control <- .resolve_target_by_state(.tmle_control(control), initial_fit)
  .assert_reduced_weights(control, initial_fit, a)
  checkmate::assert_flag(verbose)

  n <- initial_fit$n
  alpha_grid <- alpha

  # control$derivative: "finite_difference" (two more fits at alpha +- h
  # per derivative), "analytic" (from the fit itself, see
  # .q_clever_columns()), or "both" (finite differences in the influence
  # curve, the analytic ones in the checks, to compare).
  use.fd <- control$derivative %in% c("finite_difference", "both")
  use.an <- control$derivative %in% c("analytic", "both")
  fit_at <- function(alpha, parameter, derivative = NULL) {
    .fit_parameter(
      initial_fit,
      parameter,
      .scale_with_fixed(z_name, alpha, fixed),
      a,
      control,
      verbose,
      derivative = derivative
    )
  }
  derivative_of <- function(fit, alpha, parameter, h) {
    an <- if (use.an) fit$derivative[["final"]] else NA_real_
    fd <- if (use.fd) {
      estimate_derivative(fit_at, alpha = alpha, h = h, parameter = parameter)
    } else {
      NA_real_
    }
    list(value = if (control$derivative == "analytic") an else fd, analytic = an)
  }

  alpha.out <- lapply(alpha_grid, function(alpha) {
    if (alpha > 0) {
      exposure.est <- fit_at(alpha = alpha, parameter = exposure,
                             derivative = if (use.an) z_name)

      h <- 0.3 * n^(-1 / 6) * sqrt(mean(.eic(exposure.est)^2))

      d.exposure <- derivative_of(exposure.est, alpha, exposure, h)
      est.deriv.exposure <- d.exposure$value

      alpha.eic <- (1 / est.deriv.exposure) * (0 - .eic(exposure.est))
    } else {
      # At alpha = 0 the exposure is known for risk() and years_lost() (0);
      # a combined one is estimated.
      exposure.est <- if (combined.exposure) {
        fit_at(alpha = 0, parameter = exposure)
      } else {
        list(
          estimate = data.table(estimate = 0, se = 0),
          eic = list(0)
        )
      }
      alpha.eic <- 0
      est.deriv.exposure <- Inf
      d.exposure <- list(value = Inf, analytic = Inf)
    }

    parameters <- .target_parameters(target)
    out.target <- lapply(parameters, function(parameter) {
      target.est <- fit_at(alpha = alpha, parameter = parameter,
                           derivative = if (use.an && alpha > 0) z_name)

      if (alpha > 0) {
        d.target <- derivative_of(target.est, alpha, parameter, h)
        est.deriv.target <- d.target$value
        eic <- .eic(target.est) + est.deriv.target * alpha.eic
      } else {
        d.target <- list(value = Inf, analytic = Inf)
        est.deriv.target <- Inf
        eic <- .eic(target.est)
      }

      list(
        target.est = target.est,
        est.deriv.target = est.deriv.target,
        est.deriv.target.analytic = d.target$analytic,
        eic = eic
      )
    })
    names(out.target) <- names(parameters)

    per_target <- function(f) vapply(out.target, f, numeric(1))

    estimate <- cbind(
      data.table(
        alpha = alpha,
        exposure_estimate = .point_estimate(exposure.est),
        exposure_se = exposure.est$estimate$se[1]
      ),
      .wald_table(
        names(parameters),
        per_target(function(x) .point_estimate(x$target.est)),
        per_target(function(x) sqrt(mean(x$eic^2) / n))
      )
    )
    setcolorder(estimate, c("alpha", "target"))

    checks <- data.table(
      alpha = alpha,
      target = names(parameters),
      derivative_exposure = est.deriv.exposure,
      derivative_target = per_target(function(x) x$est.deriv.target)
    )
    if (control$derivative == "both") {
      checks[, derivative_exposure_analytic := d.exposure$analytic]
      checks[, derivative_target_analytic := per_target(function(x) x$est.deriv.target.analytic)]
    }

    eic <- list(
      exposure_eic = .eic(exposure.est),
      alpha_eic = alpha.eic,
      eic = lapply(out.target, function(x) x$eic),
      eic_alpha_known = lapply(out.target, function(x) .eic(x$target.est))
    )

    list(estimate = estimate, checks = checks, eic = eic)
  })

  out <- list(
      estimate = rbindlist(lapply(alpha.out, function(x) x$estimate)),
      target = target,
      exposure = exposure,
      a = a,
      checks = rbindlist(lapply(alpha.out, function(x) x$checks)),
      eic = stats::setNames(
        lapply(alpha.out, function(x) x$eic),
        paste0("alpha = ", alpha_grid)
      )
    )
  # The scaled process, kept only for a combined exposure (otherwise it is
  # the exposure's own, as before).
  if (combined.exposure) {
    out$process <- z_name
  }
  structure(out, class = "intervention_curve")
}
