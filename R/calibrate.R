# tmle_estimate() under a calibrate() intervention: solve for the scaling
# alpha of the exposure process at which the exposure attains theta, given
# by the calibration rule, and estimate the targets under it, with
# influence curves accounting for alpha being estimated.
.tmle_calibrated <- function(
  initial_fit,
  target,
  intervention,
  a,
  control,
  verbose
) {
  exposure <- .resolve_parameter(intervention$exposure, initial_fit)
  .assert_parameter(exposure, initial_fit, "exposure")
  # A combine(), rate() or baseline_mean() exposure: may decrease in alpha,
  # and need not be positive. risk() and years_lost() as before.
  combined.exposure <- .is_combined_kind(exposure)
  z_name <- .scaled_process(exposure, intervention$process)
  rule <- intervention$toward
  reference_a <- if (is.null(intervention$reference_a)) {
    a
  } else {
    intervention$reference_a
  }
  n <- initial_fit$n
  a_fixed <- a
  fixed <- intervention$fixed

  # The fit of `parameter` (a tmle_target, the exposure by default, as
  # solve_alpha() needs) for its first process, under scaling alpha of the
  # exposure process together with the known factors of `fixed`, if any.
  fit_at <- function(alpha, parameter = exposure, a = a_fixed, derivative = NULL) {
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
  # control$derivative as in intervention_curve(): "finite_difference",
  # "analytic" (one fit at alpha-hat for the exposure, none extra for the
  # targets), or "both" (finite differences used, analytic ones in checks).
  use.fd <- control$derivative %in% c("finite_difference", "both")
  use.an <- control$derivative %in% c("analytic", "both")
  deriv.exposure.analytic <- NA_real_

  if (rule$rule == "level") {
    theta <- rule$value
    theta.eic <- 0
  } else {
    reference <- fit_at(alpha = 1, a = reference_a)
    if (rule$rule == "relative_change") {
      theta <- rule$value * .point_estimate(reference)
      theta.eic <- rule$value * .eic(reference)
    } else {
      theta <- rule$value + .point_estimate(reference)
      theta.eic <- .eic(reference)
    }
  }

  theta.se <- sqrt(mean(theta.eic^2) / n)

  if (!combined.exposure && theta < 0) {
    stop("Inadmissible calibration target: theta = ", theta, ".")
  }

  # Whether to solve for alpha: always for a combined exposure, otherwise
  # unless theta is 0 (then alpha is 0).
  do.solve <- combined.exposure || theta > 0

  # A combined exposure that decreases in alpha is solved as its negative,
  # which increases (solve_alpha() assumes an increasing exposure).
  direction <- 1
  if (combined.exposure) {
    psi.1 <- .point_estimate(fit_at(alpha = 1))
    psi.2 <- .point_estimate(fit_at(alpha = 2))
    if (psi.2 == psi.1) {
      stop(
        "The exposure ", format(intervention$exposure), " does not change ",
        "with the scaling of ", z_name, ".",
        call. = FALSE
      )
    }
    direction <- sign(psi.2 - psi.1)
  }

  # The tolerance of the search: n^(-1/2)/log(n) on the exposure's scale
  # (default), or control$calibration_tolerance * se / log(n) with se the
  # standard error of the exposure at alpha = 1 (free of its scale).
  c.n <- n^(-1 / 2) / log(n)
  if (do.solve && !is.null(control$calibration_tolerance)) {
    exposure.se <- sqrt(mean(.eic(fit_at(alpha = 1))^2) / n)
    c.n <- control$calibration_tolerance * exposure.se / log(n)
  }

  if (do.solve) {
    est.alpha <- if (direction > 0) {
      solve_alpha(
        fun = fit_at,
        theta = theta,
        c_n = c.n,
        verbose = verbose,
        final_step = control$calibration_final_step
      )
    } else {
      neg <- solve_alpha(
        fun = function(alpha) .negate_fit(fit_at(alpha = alpha)),
        theta = -theta,
        c_n = c.n,
        verbose = verbose,
        final_step = control$calibration_final_step
      )
      neg$eic <- -neg$eic
      neg$grid$psi <- -neg$grid$psi
      neg
    }

    if (!isTRUE(est.alpha$converged)) {
      stop(
        "Calibration failed to converge: no alpha achieves theta = ",
        theta,
        " (closest achieved: ",
        est.alpha$grid$psi[which.min(abs(est.alpha$grid$psi - theta))],
        ", dist = ",
        est.alpha$dist,
        "); theta may exceed L(P), the achievable ceiling of Psi_z^alpha(P)."
      )
    }

    h <- 0.3 * n^(-1 / 6) * sqrt(mean(est.alpha$eic^2))

    if (use.an) {
      deriv.exposure.analytic <- fit_at(
        alpha = est.alpha$alpha_hat,
        derivative = z_name
      )$derivative[["final"]]
    }
    est.deriv.exposure <- if (use.fd) {
      estimate_derivative(
        fit_at,
        alpha = est.alpha$alpha_hat,
        h = h
      )
    } else {
      deriv.exposure.analytic
    }

    alpha.eic <- (1 / est.deriv.exposure) * (theta.eic - est.alpha$eic)
  } else {
    est.alpha <- list(
      alpha_hat = 0,
      eic = 0,
      converged = TRUE,
      dist = 0,
      c_n = 0,
      grid = data.frame(alpha = 0, psi = 0)
    )
    alpha.eic <- 0
    est.deriv.exposure <- Inf
  }

  alpha.se <- sqrt(mean(alpha.eic^2) / n)

  parameters <- .target_parameters(target)
  out.target <- lapply(parameters, function(parameter) {
    target.est <- fit_at(
      alpha = est.alpha$alpha_hat,
      parameter = parameter,
      derivative = if (use.an && do.solve) z_name
    )
    deriv.analytic <- NA_real_
    if (do.solve) {
      if (use.an) {
        deriv.analytic <- target.est$derivative[["final"]]
      }
      est.deriv.target <- if (use.fd) {
        estimate_derivative(
          fit_at,
          alpha = est.alpha$alpha_hat,
          h = h,
          parameter = parameter
        )
      } else {
        deriv.analytic
      }
      eic <- .eic(target.est) + est.deriv.target * alpha.eic
    } else {
      est.deriv.target <- Inf
      eic <- .eic(target.est)
    }
    list(
      target.est = target.est,
      est.deriv.target = est.deriv.target,
      est.deriv.target.analytic = deriv.analytic,
      eic = eic
    )
  })
  names(out.target) <- names(parameters)
  fits <- lapply(out.target, function(x) x$target.est)

  per_target <- function(f) vapply(out.target, f, numeric(1))

  estimate <- .wald_table(
    names(parameters),
    per_target(function(x) .point_estimate(x$target.est)),
    per_target(function(x) sqrt(mean(x$eic^2) / n))
  )
  set(
    estimate,
    j = "se_crude",
    value = per_target(function(x) x$target.est[["estimate"]][["se"]])
  )

  calibration <- .wald_table(
    c("alpha", "theta"),
    c(est.alpha$alpha_hat, theta),
    c(alpha.se, theta.se)
  )
  setnames(calibration, "target", "quantity")

  checks <- .combine_targets(unname(fits))$checks
  checks$calibration <- list(
    converged = est.alpha$converged,
    dist = est.alpha$dist,
    difference = if (do.solve) {
      est.alpha$grid$psi[match(est.alpha$alpha_hat, est.alpha$grid$alpha)] - theta
    } else {
      0
    },
    c_n = est.alpha$c_n,
    alpha_before_final_step = est.alpha$alpha_before_final_step,
    derivative_exposure = est.deriv.exposure,
    derivative_target = per_target(function(x) x$est.deriv.target)
  )
  if (control$derivative == "both") {
    checks$calibration$derivative_exposure_analytic <- deriv.exposure.analytic
    checks$calibration$derivative_target_analytic <-
      per_target(function(x) x$est.deriv.target.analytic)
  }

  structure(
    list(
      estimate = estimate,
      calibration = calibration,
      target = target,
      intervention = intervention,
      a = a,
      method = fits[[1]]$method,
      eic = lapply(out.target, function(x) x$eic),
      eic_alpha_known = lapply(out.target, function(x) .eic(x$target.est)),
      alpha_eic = alpha.eic,
      checks = checks
    ),
    class = "tmle_estimate"
  )
}
