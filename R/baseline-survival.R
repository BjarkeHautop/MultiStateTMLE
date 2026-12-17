# TMLE in the baseline setting: survival and competing risks with only
# baseline covariates (and a baseline treatment). The processes are terminal
# events and censoring, and the state space has a single state (alive), so
# the risks and clever covariates have closed forms on the time grid of each
# individual (Rytgaard, Eriksson and van der Laan; Rytgaard and van der
# Laan, one-step TMLE):
#
#   S(t)      = prod_{s <= t} (1 - sum_k dLambda_k(s)),
#   F_j(t)    = sum_{s <= t} S(s-) dLambda_j(s),
#   clever of process k for the risk of cause j by tau, at time t <= tau:
#               1{k = j} - (F_j(tau) - F_j(t)) / S(t).
#
# tmle_estimate() calls .tmle_baseline() only when asked for several time
# points (`times`) or for control$targeting = "one_step_tmle"; everything
# else goes through the general recursion as before.
#
# Targeting: the hazard increment dLambda_k of each cause k is fluctuated as
# dLambda_k exp(eps h c_k), with h(t, a, W) = 1 / (g(a | W) S_c(t- | a, W))
# the treatment and censoring weight under arm a (for every individual, also
# those with another treatment, whose risks under a enter the estimate) and
# c_k the clever covariate.
#   * "iterative": each target (cause j, time tau) on its own, one eps per
#     cause, solved from its score, until the efficient influence curve (EIC)
#     equation is solved (as the default targeting of tmle_estimate());
#   * "one_step_tmle": all targets together along the universal least
#     favorable submodel, in small steps eps in the direction
#     sum_t c_{k,t} P_n D*_t / ||P_n D*||, until P_n D*_t is solved for
#     every target t (Rytgaard and van der Laan, Biometrika).

# TRUE if the initial fit is in the baseline setting: only terminal events
# and censoring, and a single state.
.is_baseline_fit <- function(initial_fit) {
  types <- initial_fit$process_types
  states <- initial_fit$state_space$states
  all(types %in% c("terminal", "censoring")) &&
    (is.null(states) || nrow(states) <= 1)
}

.assert_baseline_fit <- function(initial_fit, why) {
  if (!.is_baseline_fit(initial_fit)) {
    stop(
      why,
      " is available only in the baseline setting: terminal events and ",
      "censoring with no state variables, intermediate or recurrent ",
      "processes, or processes as covariates.",
      call. = FALSE
    )
  }
  invisible(initial_fit)
}

# Cumulative sums and products within runs of rows (`start`: the first row
# of each row's run).
.run_cumsum <- function(x, start) {
  cs <- cumsum(x)
  cs - c(0, cs)[start]
}
.run_cumprod <- function(x, run) {
  data.table(x = x, run = run)[, list(v = cumprod(x)), by = "run"][["v"]]
}

# The rows and quantities of the baseline setting under arm `a`: per row of
# tmp_long, the hazard increments P (rows x causes) under a, the events dN
# (rows x causes), the at-risk indicator, the weight h under a and the
# observed weight w = 1{A = a} 1{uncensored} h.
.baseline_setup <- function(initial_fit, a, control) {
  tl <- copy(initial_fit$tmp_long)
  hz <- .arm_hazards(initial_fit, a, tl)
  .set_treatment(tl, initial_fit, a)
  types <- initial_fit$process_types
  cens.name <- if (length(initial_fit$cens_process_id) == 1 && !is.na(initial_fit$cens_process_id)) {
    initial_fit$process_names[initial_fit$cens_process_id]
  }
  causes <- setdiff(intersect(names(types)[types == "terminal"], names(hz)), cens.name)
  if (length(causes) == 0) {
    stop("No terminal events with hazards in the initial fit.", call. = FALSE)
  }
  N <- nrow(tl)
  P <- matrix(0, N, length(causes), dimnames = list(NULL, causes))
  dN <- P
  deltas <- initial_fit$process_deltas[match(causes, initial_fit$process_names)]
  for (k in seq_along(causes)) {
    P[, k] <- hz[[causes[k]]][, 1]
    dN[, k] <- as.numeric(tl[["delta"]] == deltas[k])
  }

  run <- tl[["id"]]
  first <- c(TRUE, run[-1L] != run[-N])
  start <- cummax(ifelse(first, seq_len(N), 0L))
  last <- c(run[-1L] != run[-N], TRUE)

  # The censoring survival just before each time, under a.
  cens.id <- initial_fit$cens_process_id
  surv.c <- rep(1, N)
  if (length(cens.id) == 1 && !is.na(cens.id)) {
    cens <- initial_fit$process_names[cens.id]
    fit <- if (cens %in% names(initial_fit$hal_fits)) {
      initial_fit$hal_fits[[cens]]
    } else {
      initial_fit$cox_fits[[cens]]
    }
    if (!is.null(fit)) {
      # under arm a; if the stored fit cannot predict, the observed
      # increments (the same for those treated with a)
      pc <- tryCatch(
        .cox_increment(fit, tl, tl[[paste0("dhazard.", cens)]]),
        error = function(e) {
          warning("Censoring hazards under a could not be predicted (", conditionMessage(e),
                  "); using the observed ones.", call. = FALSE)
          tl[[paste0("P.", cens)]]
        }
      )
      surv.c <- exp(-.run_cumsum(pc, start))
      surv.c <- c(1, surv.c[-N])
      surv.c[first] <- 1
    }
  }
  g.a <- rep(1, N)
  observed.a <- rep(TRUE, N)
  if (!is.null(initial_fit$treatment_model) && !is.null(a)) {
    p1 <- tl[["pi.A0.1"]]
    g.a <- if (a == 1) p1 else 1 - p1
    observed.a <- tl[["A0.obs"]] == a
  }
  h <- 1 / (g.a * surv.c)
  if (is.finite(control$truncate_weights)) {
    h <- pmin(h, control$truncate_weights)
  }
  uncensored <- if ("C.1" %in% names(tl)) tl[["C.1"]] == 0 else rep(TRUE, N)
  list(
    id = run, time = tl[["time"]], first = first, last = last, start = start,
    at.risk = as.numeric(tl[["time"]] <= tl[["final.time"]]),
    P = P, dN = dN, causes = causes, h = h,
    w = as.numeric(observed.a & uncensored) * h,
    n = length(unique(run)), tau = initial_fit$tau
  )
}

# The row, within each individual's rows, of the last time at or before
# each of `times` (NA if none): a rows x times matrix of row indices.
.baseline_time_rows <- function(setup, times) {
  N <- length(setup$id)
  out <- matrix(NA_integer_, N, length(times))
  for (m in seq_along(times)) {
    ok <- setup$time <= times[m]
    idx <- ifelse(ok, seq_len(N), 0L)
    # the last ok row of each run, carried to all rows of the run
    best <- data.table(idx = idx, run = setup$id)[, list(v = max(idx)), by = "run"]
    v <- best[["v"]][match(setup$id, best[["run"]])]
    v[v == 0L] <- NA_integer_
    out[, m] <- v
  }
  out
}

# The risks, clever covariates and EICs of all targets (cause j, time m) at
# the current hazard increments P. Returns per target: the risk per
# individual (F, at the first row of each individual), the clever covariate
# of each cause (rows x causes) and the EIC per individual.
.baseline_state <- function(setup, P, targets, time.rows) {
  N <- length(setup$id)
  stay <- pmax(1 - rowSums(P), 0)
  S <- .run_cumprod(stay, setup$id)
  S.prev <- c(1, S[-N])
  S.prev[setup$first] <- 1
  K <- ncol(P)
  F <- matrix(0, N, K, dimnames = list(NULL, colnames(P)))
  for (k in seq_len(K)) {
    F[, k] <- .run_cumsum(S.prev * P[, k], setup$start)
  }
  ids <- setup$id[setup$first]
  out <- vector("list", nrow(targets))
  for (t in seq_len(nrow(targets))) {
    j <- match(targets$cause[t], colnames(P))
    m <- targets$m[t]
    r <- time.rows[, m]
    F.tau <- ifelse(is.na(r), 0, F[cbind(ifelse(is.na(r), 1L, r), j)])
    in.window <- !is.na(r) & seq_len(N) <= r
    # P(cause j in (t, tau] | alive after t); at the last row of an
    # individual at tau, the convention of the general recursion (its Q
    # there, the hazard of j) keeps the two identical.
    cont <- ifelse(S > 0, (F.tau - F[, j]) / S, 0)
    at.tau.end <- setup$last & !is.na(r) & r == seq_len(N)
    cont[at.tau.end] <- P[at.tau.end, j]
    cont[!in.window] <- 0
    clever <- matrix(0, N, K)
    for (k in seq_len(K)) {
      clever[, k] <- ((k == j) - cont) * in.window
    }
    risk.i <- F.tau[setup$first]
    psi <- mean(risk.i)
    s <- setup$at.risk * setup$w * rowSums(clever * (setup$dN - P))
    score.i <- rowsum(s, setup$id, reorder = FALSE)[, 1]
    eic <- risk.i - psi + score.i[match(as.character(ids), names(score.i))]
    eic[is.na(eic)] <- (risk.i - psi)[is.na(eic)]
    out[[t]] <- list(psi = psi, clever = clever, eic = eic)
  }
  out
}

# The hazard increments after multiplying by exp(x) (rows x causes),
# kept in [0, 1].
.baseline_fluctuate <- function(P, x) {
  pmin(P * exp(x), 1)
}

.tmle_baseline <- function(initial_fit, target, times, a, control, verbose) {
  .assert_baseline_fit(
    initial_fit,
    if (identical(control$targeting, "one_step_tmle")) {
      "control$targeting = \"one_step_tmle\""
    } else {
      "Several time points (`times`)"
    }
  )
  if (target$estimand != "risk" || !is.null(target$when) || target$only_first) {
    stop("In the baseline setting, the target must be risk() of one or more terminal events.",
         call. = FALSE)
  }
  tau <- initial_fit$tau
  if (is.null(times)) {
    times <- tau
  }
  checkmate::assert_numeric(times, lower = 0, upper = tau, any.missing = FALSE,
                            min.len = 1, unique = TRUE, sorted = TRUE)
  setup <- .baseline_setup(initial_fit, a, control)
  bad <- setdiff(target$processes, setup$causes)
  if (length(bad) > 0) {
    stop("Not terminal events of the initial fit: ", paste(bad, collapse = ", "), ".",
         call. = FALSE)
  }
  targets <- CJ(cause = target$processes, m = seq_along(times), sorted = FALSE)
  targets[, time := times[m]]
  targets[, label := if (length(times) > 1) paste0(cause, "@", signif(time, 4)) else cause]
  time.rows <- .baseline_time_rows(setup, times)
  n <- setup$n
  P0 <- setup$P

  st <- .baseline_state(setup, P0, targets, time.rows)
  psi.init <- vapply(st, `[[`, numeric(1), "psi")
  se.init <- vapply(st, function(x) sqrt(mean(x$eic^2) / n), numeric(1))
  crit <- control$conv_const * se.init / log(n)
  solved <- function(st) abs(vapply(st, function(x) mean(x$eic), numeric(1)))

  if (identical(control$targeting, "one_step_tmle")) {
    #-- all targets together, in small steps along the universal least
    #-- favorable submodel
    P <- P0
    step <- control$step_size
    norm_of <- function(st) sqrt(sum(vapply(st, function(x) mean(x$eic), numeric(1))^2))
    norm <- norm_of(st)
    steps <- 0L
    converged <- all(solved(st) <= crit)
    while (!converged && steps < control$max_steps) {
      pn <- vapply(st, function(x) mean(x$eic), numeric(1))
      direction <- Reduce(`+`, lapply(seq_along(st), function(t) st[[t]]$clever * pn[t])) / norm
      P.new <- .baseline_fluctuate(P, step * setup$h * direction)
      st.new <- .baseline_state(setup, P.new, targets, time.rows)
      norm.new <- norm_of(st.new)
      steps <- steps + 1L
      if (norm.new > norm) {
        # overshot: a smaller step from the same point
        step <- step / 2
        if (step < 1e-8) break
        next
      }
      P <- P.new; st <- st.new; norm <- norm.new
      converged <- all(solved(st) <= crit)
      if (verbose && steps %% 10 == 0) {
        message("one-step TMLE, step ", steps, ": ||P_n D*|| = ", signif(norm, 3))
      }
    }
    iter <- stats::setNames(rep(steps, nrow(targets)), targets$label)
    conv <- stats::setNames(rep(converged, nrow(targets)), targets$label)
    method <- "one_step_tmle"
  } else {
    #-- each target on its own: one eps per cause from its score
    conv <- iter <- stats::setNames(rep(NA, nrow(targets)), targets$label)
    st.final <- st
    for (t in seq_len(nrow(targets))) {
      P <- P0
      st.t <- st[t]
      one <- targets[t]
      it <- 0L
      ok <- abs(mean(st.t[[1]]$eic)) <= crit[t]
      while (!ok && it < control$max_iter) {
        it <- it + 1L
        for (k in seq_len(ncol(P))) {
          x <- setup$h * st.t[[1]]$clever[, k]
          wk <- setup$at.risk * setup$w * st.t[[1]]$clever[, k]
          if (all(abs(wk) < 1e-15) || all(abs(x) < 1e-15)) next
          eps <- tryCatch(stats::uniroot(function(e) {
            sum(wk * (setup$dN[, k] - pmin(P[, k] * exp(e * x), 1)))
          }, c(-10, 10), extendInt = "yes", tol = 1e-10)$root,
          error = function(e) 0)
          P[, k] <- pmin(P[, k] * exp(eps * x), 1)
        }
        st.t <- .baseline_state(setup, P, one, time.rows)
        ok <- abs(mean(st.t[[1]]$eic)) <= crit[t]
      }
      st.final[[t]] <- st.t[[1]]
      iter[t] <- it
      conv[t] <- ok
    }
    st <- st.final
    method <- "tmle"
  }
  if (!all(conv)) {
    warning("The targeting did not solve the efficient influence curve equation for: ",
            paste(names(conv)[!conv], collapse = ", "), ".", call. = FALSE)
  }

  psi <- vapply(st, `[[`, numeric(1), "psi")
  eic <- do.call(cbind, lapply(st, `[[`, "eic"))
  colnames(eic) <- targets$label
  se <- sqrt(colMeans(eic^2) / n)
  z <- stats::qnorm(0.975)
  band <- .simultaneous_quantile(eic, control$band_draws)
  est <- data.table(
    target = targets$label, cause = targets$cause, time = targets$time,
    estimate = psi, se = se, lower = psi - z * se, upper = psi + z * se,
    lower_band = psi - band * se, upper_band = psi + band * se
  )
  structure(
    list(
      estimate = est,
      initial_estimate = stats::setNames(psi.init, targets$label),
      target = target,
      times = times,
      a = a,
      method = method,
      eic = eic,
      checks = list(
        iter = iter,
        converged = conv,
        eic_solved_at = stats::setNames(solved(st), targets$label),
        se_initial = stats::setNames(se.init, targets$label),
        band_quantile = band
      )
    ),
    class = "tmle_baseline"
  )
}

# The quantile of max_t |Z_t| for Z normal with the correlation of the EICs,
# for simultaneous 95% intervals over the targets; drawn with a fixed seed
# so that the bands do not change between calls (the global random numbers
# are left as they were).
.simultaneous_quantile <- function(eic, draws, level = 0.95) {
  T <- ncol(eic)
  if (T == 1) {
    return(stats::qnorm(1 - (1 - level) / 2))
  }
  R <- stats::cov2cor(crossprod(eic) / nrow(eic))
  ev <- eigen(R, symmetric = TRUE)
  root <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), T)
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()))
  set.seed(1)
  Z <- matrix(stats::rnorm(draws * T), draws, T) %*% t(root)
  unname(stats::quantile(apply(abs(Z), 1, max), level))
}

#' @export
print.tmle_baseline <- function(x, ...) {
  cat(
    if (x$method == "one_step_tmle") "One-step TMLE" else "TMLE",
    " of ", format(x$target),
    if (length(x$times) > 1) paste0(" at ", length(x$times), " time points"),
    if (!is.null(x$a)) paste0(", with a = ", x$a), "\n",
    "(baseline setting; lower_band/upper_band: simultaneous 95% intervals)\n\n",
    sep = ""
  )
  print(x$estimate)
  cat("\nTargeting: ", if (all(x$checks$converged)) "converged" else "NOT converged",
      " (", if (x$method == "one_step_tmle") paste(x$checks$iter[1], "steps") else
        paste("at most", max(x$checks$iter), "iterations"), ")\n", sep = "")
  invisible(x)
}

#' @export
coef.tmle_baseline <- function(object, ...) {
  stats::setNames(object$estimate$estimate, object$estimate$target)
}
