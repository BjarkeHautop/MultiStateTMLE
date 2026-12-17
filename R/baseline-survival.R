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
# points (`times`), for control$targeting = "one_step_tmle" or for both arms
# (`a = c(1, 0)`, with risk differences and ratios); everything else goes
# through the general recursion as before.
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
  # The propensity score and the censoring survival are each bounded below
  # by control$min_nuisance (as contmle()'s cut.off.cens), so that h stays
  # finite also when a fitted censoring hazard explodes.
  m <- control$min_nuisance
  surv.c[is.nan(surv.c)] <- 0   # an infinite hazard times a zero increment
  # optionally also the product g S_c, by positivity_bound: a number, or
  # "adaptive" for 5 / (sqrt(n) log n)
  n.id <- length(unique(run))
  pb <- control$positivity_bound
  if (identical(pb, "adaptive")) pb <- 5 / (sqrt(n.id) * log(n.id))
  if (is.null(pb)) pb <- 0
  denom <- pmax(g.a, m) * pmax(surv.c, m)
  bounded <- g.a < m | surv.c < m | denom < pb
  truncated <- c(g = mean(g.a < m), surv_c = mean(surv.c < m), product = mean(denom < pb))
  h <- 1 / pmax(denom, pb)
  if (is.finite(control$truncate_weights)) {
    h <- pmin(h, control$truncate_weights)
  }
  uncensored <- if ("C.1" %in% names(tl)) tl[["C.1"]] == 0 else rep(TRUE, N)
  list(
    id = run, time = tl[["time"]], first = first, last = last, start = start,
    at.risk = as.numeric(tl[["time"]] <= tl[["final.time"]]),
    P = P, dN = dN, causes = causes, h = h,
    w = ifelse(observed.a & uncensored, h, 0),
    truncated = truncated, bounded = bounded, positivity_bound = pb,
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
# A zero increment stays zero also where exp(x) overflows (0 * Inf would
# be NaN): with large weights h (a bounded censoring survival) the
# exponent can exceed what exp() can represent.
.baseline_fluctuate <- function(P, x) {
  out <- pmin(P * exp(x), 1)
  out[P == 0] <- 0
  out
}

.tmle_baseline <- function(initial_fit, target, times, a, control, verbose) {
  .assert_baseline_fit(
    initial_fit,
    if (length(a) > 1) {
      "Both arms together (`a = c(1, 0)`)"
    } else if (identical(control$targeting, "one_step_tmle")) {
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
  arms <- if (is.null(a)) list(NULL) else as.list(a)
  setups <- lapply(arms, function(aa) .baseline_setup(initial_fit, aa, control))
  setup <- setups[[1]]
  #-- positivity: weights bounded for more than 1% of the rows at risk
  #-- (of all individuals, since every hazard is updated with its weight)
  for (k in seq_along(setups)) {
    su <- setups[[k]]
    share <- mean(su$bounded[su$at.risk > 0])
    if (share > 0.01) {
      warning(sprintf(paste0(
        "%sThe weights 1/(g S_c) were bounded for %.1f%% of the rows at risk (largest weight %.0f): ",
        "a positivity problem, e.g. a censoring model with an infinite coefficient. The targeting ",
        "can then move estimates too far; consider a smaller censoring model or ",
        "control$positivity_bound = \"adaptive\"."),
        if (length(setups) > 1) paste0("a = ", a[k], ": ") else "", 100 * share, max(su$h)),
        call. = FALSE)
    }
  }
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
  K <- length(setups)

  st <- lapply(setups, function(su) .baseline_state(su, su$P, targets, time.rows))
  pn_of <- function(s) vapply(s, function(x) mean(x$eic), numeric(1))
  psi.init <- lapply(st, function(s) vapply(s, `[[`, numeric(1), "psi"))
  se.init <- lapply(st, function(s) vapply(s, function(x) sqrt(mean(x$eic^2) / n), numeric(1)))
  crit <- lapply(se.init, function(se) control$conv_const * se / log(n))
  solved_all <- function(st) all(unlist(lapply(seq_len(K), function(k) abs(pn_of(st[[k]])) <= crit[[k]])))

  if (identical(control$targeting, "one_step_tmle")) {
    #-- all targets (of all arms) together, in small steps along the
    #-- universal least favorable submodel; one norm over all arms, each
    #-- arm's hazards moved in the direction of its own targets.
    #-- Norm: with weighted_norm = "Sigma" (default), sqrt(Pn' S^-1 Pn) with
    #-- S the covariance of the initial EICs, so that targets with small
    #-- variance (rare causes, early times) do not steer the direction
    #-- (contmle's weighted.norm = "Sigma"); "sigma": each Pn divided by its
    #-- variance; "none": the Euclidean norm.
    P <- lapply(setups, `[[`, "P")
    step <- control$step_size
    eic0 <- do.call(cbind, lapply(st, function(s) do.call(cbind, lapply(s, `[[`, "eic"))))
    W <- switch(control$weighted_norm,
                none = diag(ncol(eic0)),
                sigma = diag(1 / pmax(colMeans(eic0^2), 1e-12), ncol(eic0)),
                Sigma = {
                  #-- the inverse covariance, with the eigenvalues of the
                  #-- correlation matrix bounded below by sigma_floor times
                  #-- the largest: targets whose EICs are nearly identical
                  #-- (e.g. a cause with no events between two times) would
                  #-- otherwise make the norm steer by their tiny differences
                  S <- crossprod(eic0) / n
                  d <- sqrt(pmax(diag(S), 1e-24))
                  ev <- eigen(S / outer(d, d), symmetric = TRUE)
                  vals <- pmax(ev$values, max(control$sigma_floor, 1e-12) * max(ev$values))
                  floored <- sum(ev$values < control$sigma_floor * max(ev$values))
                  sweep(sweep(ev$vectors %*% (t(ev$vectors) / vals), 1, d, "/"), 2, d, "/")
                })
    norm.condition <- if (identical(control$weighted_norm, "Sigma")) {
      c(condition = max(ev$values) / max(min(ev$values), 1e-300), floored = floored)
    }
    pn_all <- function(st) unlist(lapply(st, pn_of))
    norm_of <- function(st) { p <- pn_all(st); sqrt(max(0, sum(p * (W %*% p)))) }
    psi_all <- function(st) unlist(lapply(st, function(s) vapply(s, `[[`, numeric(1), "psi")))
    se0 <- unlist(se.init)
    #-- the direction of each arm at the current state, and the state after
    #-- a step eps along it (with the norm and the largest move of an
    #-- estimate, in initial SEs)
    #-- With skip_solved (Appendix D of the one-step paper), the targets
    #-- already solved get a zero mean in the direction, so that only the
    #-- unsolved ones steer it; the norm that each step must lower is the
    #-- full one.
    crit_all <- unlist(crit)
    directions <- function(st, norm) {
      p <- pn_all(st)
      if (isTRUE(control$skip_solved)) {
        p[abs(p) <= crit_all] <- 0
      }
      wp <- as.numeric(W %*% p)
      offset <- 0L
      lapply(seq_len(K), function(k) {
        idx <- offset + seq_along(st[[k]])
        offset <<- offset + length(st[[k]])
        Reduce(`+`, lapply(seq_along(st[[k]]), function(t) st[[k]][[t]]$clever * wp[idx[t]])) / norm
      })
    }
    move <- function(P, st, dirs, eps) {
      P.new <- lapply(seq_len(K), function(k) .baseline_fluctuate(P[[k]], eps * setups[[k]]$h * dirs[[k]]))
      st.new <- lapply(seq_len(K), function(k) .baseline_state(setups[[k]], P.new[[k]], targets, time.rows))
      evaluations <<- evaluations + 1L
      list(P = P.new, st = st.new, norm = norm_of(st.new), eps = eps,
           jump = max(abs(psi_all(st.new) - psi_all(st)) / pmax(se0, 1e-12)))
    }
    ok <- function(r, norm) is.finite(r$norm) && r$norm < norm && r$jump <= control$max_jump
    norm <- norm_of(st)
    steps <- 0L
    evaluations <- 0L
    converged <- solved_all(st)
    if (isTRUE(control$line_search)) {
      #-- line search: along the current direction, the step in [0, hi]
      #-- that minimizes the norm (optimize()), hi the largest step within
      #-- max_jump; then a new direction
      while (!converged && evaluations < control$max_steps) {
        dirs <- directions(st, norm)
        hi <- 10 * control$step_size
        r.hi <- move(P, st, dirs, hi)
        while (!(is.finite(r.hi$norm) && r.hi$jump <= control$max_jump) && hi > 1e-8) {
          hi <- hi / 2
          r.hi <- move(P, st, dirs, hi)
        }
        if (hi <= 1e-8) break
        tried <- list(r.hi)
        f <- function(e) {
          r <- move(P, st, dirs, e)
          tried[[length(tried) + 1]] <<- r
          if (!is.finite(r$norm) || r$jump > control$max_jump) Inf else r$norm
        }
        stats::optimize(f, c(0, hi), tol = hi * 0.02)
        best <- tried[[which.min(vapply(tried, function(r)
          if (is.finite(r$norm) && r$jump <= control$max_jump) r$norm else Inf, numeric(1)))]]
        if (!ok(best, norm)) break
        P <- best$P; st <- best$st; norm <- best$norm
        steps <- steps + 1L
        converged <- solved_all(st)
        if (verbose) {
          message("one-step TMLE, line search ", steps, ": norm ", signif(norm, 3),
                  ", step ", signif(best$eps, 3), " (", evaluations, " evaluations)")
        }
      }
    } else {
      #-- small steps: halved when they do not lower the norm or move an
      #-- estimate too far, somewhat larger after a step that is taken
      step <- control$step_size
      while (!converged && evaluations < control$max_steps) {
        r <- move(P, st, directions(st, norm), step)
        if (!ok(r, norm)) {
          step <- step / 2
          if (step < 1e-8) break
          next
        }
        P <- r$P; st <- r$st; norm <- r$norm
        steps <- steps + 1L
        converged <- solved_all(st)
        step <- min(step * control$step_growth, 10 * control$step_size)
        if (verbose && steps %% 10 == 0) {
          message("one-step TMLE, step ", steps, ": norm ", signif(norm, 3), ", step size ", signif(step, 3))
        }
      }
    }
    iter <- lapply(seq_len(K), function(k) stats::setNames(rep(steps, nrow(targets)), targets$label))
    conv <- lapply(seq_len(K), function(k) {
      stats::setNames(abs(pn_of(st[[k]])) <= crit[[k]], targets$label)
    })
    method <- "one_step_tmle"
  } else {
    #-- each target on its own: one eps per cause from its score
    iter <- conv <- vector("list", K)
    for (k in seq_len(K)) {
      su <- setups[[k]]
      it.k <- conv.k <- stats::setNames(rep(NA, nrow(targets)), targets$label)
      st.final <- st[[k]]
      for (t in seq_len(nrow(targets))) {
        P <- su$P
        st.t <- st[[k]][t]
        one <- targets[t]
        it <- 0L
        ok <- abs(mean(st.t[[1]]$eic)) <= crit[[k]][t]
        while (!ok && it < control$max_iter) {
          it <- it + 1L
          for (j in seq_len(ncol(P))) {
            x <- su$h * st.t[[1]]$clever[, j]
            wk <- su$at.risk * su$w * st.t[[1]]$clever[, j]
            if (all(abs(wk) < 1e-15) || all(abs(x) < 1e-15)) next
            #-- the interval scaled to the weights, so that exp() does not
            #-- overflow at its ends; a failed search is reported, not
            #-- silently taken as no update
            lim <- 10 / max(1, max(abs(x)))
            eps <- tryCatch(stats::uniroot(function(e) {
              sum(wk * (su$dN[, j] - .baseline_fluctuate(P[, j], e * x)))
            }, c(-lim, lim), extendInt = "yes", tol = 1e-12)$root,
            error = function(e) {
              warning("The targeting step for ", targets$label[t], " failed: ", conditionMessage(e),
                      call. = FALSE)
              0
            })
            P[, j] <- .baseline_fluctuate(P[, j], eps * x)
          }
          st.t <- .baseline_state(su, P, one, time.rows)
          ok <- abs(mean(st.t[[1]]$eic)) <= crit[[k]][t]
        }
        st.final[[t]] <- st.t[[1]]
        it.k[t] <- it
        conv.k[t] <- ok
      }
      st[[k]] <- st.final
      iter[[k]] <- it.k
      conv[[k]] <- conv.k
    }
    method <- "tmle"
  }

  arm.names <- if (is.null(a)) "" else paste0("a=", a)
  prefix <- function(k) if (K > 1) paste0(arm.names[k], ":") else ""
  all.conv <- unlist(lapply(seq_len(K), function(k) stats::setNames(conv[[k]], paste0(prefix(k), names(conv[[k]])))))
  #-- how far each target is from solved: |Pn D*| in standard errors, which
  #-- to first order is how far its estimate can be off because of it
  unsolved <- lapply(seq_len(K), function(k) {
    e <- do.call(cbind, lapply(st[[k]], `[[`, "eic"))
    abs(colMeans(e)) / pmax(sqrt(colMeans(e^2) / n), 1e-300)
  })
  all.unsolved <- unlist(unsolved)
  if (!all(all.conv)) {
    msg <- paste0("The targeting did not solve the efficient influence curve equation for: ",
                  paste0(names(all.conv)[!all.conv], " (", signif(all.unsolved[!all.conv], 2), " SE)",
                         collapse = ", "),
                  ". Their estimates can be off by about that much; ",
                  "see the columns converged and unsolved_se.")
    switch(control$not_converged,
           warn = warning(msg, call. = FALSE),
           error = stop(msg, call. = FALSE),
           na = warning(msg, " Their estimates are set to NA (control$not_converged = \"na\").",
                        call. = FALSE))
  }

  z <- stats::qnorm(0.975)
  psi <- lapply(st, function(s) vapply(s, `[[`, numeric(1), "psi"))
  eic <- lapply(seq_len(K), function(k) {
    e <- do.call(cbind, lapply(st[[k]], `[[`, "eic"))
    colnames(e) <- paste0(prefix(k), targets$label)
    e
  })
  eic.all <- do.call(cbind, eic)
  se.all <- sqrt(colMeans(eic.all^2) / n)
  band <- .simultaneous_quantile(eic.all, control$band_draws)
  est <- rbindlist(lapply(seq_len(K), function(k) {
    out <- data.table(
      target = targets$label, cause = targets$cause, time = targets$time,
      estimate = psi[[k]], se = sqrt(colMeans(eic[[k]]^2) / n),
      converged = unname(conv[[k]]), unsolved_se = unname(unsolved[[k]])
    )
    if (K > 1) out[, a := a[k]]
    out
  }))
  if (K > 1) setcolorder(est, "a")
  est[, `:=`(lower = estimate - z * se, upper = estimate + z * se,
             lower_band = estimate - band * se, upper_band = estimate + band * se)]

  #-- contrasts between the two arms: risk difference and risk ratio, with
  #-- their EICs (delta method) and simultaneous intervals over the targets
  contrasts <- NULL
  if (K == 2) {
    one.contrast <- function(name, value, ic) {
      se <- sqrt(colMeans(ic^2) / n)
      q <- .simultaneous_quantile(ic, control$band_draws)
      data.table(contrast = name, target = targets$label, cause = targets$cause,
                 time = targets$time, estimate = value, se = se,
                 lower = value - z * se, upper = value + z * se,
                 lower_band = value - q * se, upper_band = value + q * se)
    }
    p1 <- psi[[1]]; p0 <- psi[[2]]
    ic.rd <- eic[[1]] - eic[[2]]
    ic.rr <- sweep(eic[[1]], 2, p0, "/") - sweep(eic[[2]], 2, p1 / p0^2, "*")
    contrasts <- rbind(
      one.contrast(paste0("risk difference (", arm.names[1], " - ", arm.names[2], ")"), p1 - p0, ic.rd),
      one.contrast(paste0("risk ratio (", arm.names[1], " / ", arm.names[2], ")"), p1 / p0, ic.rr)
    )
  }

  #-- not_converged = "na": no numbers for the targets not solved (in a
  #-- contrast, if not solved in either arm)
  if (!all(all.conv) && identical(control$not_converged, "na")) {
    num <- c("estimate", "se", "lower", "upper", "lower_band", "upper_band")
    est[converged == FALSE, (num) := NA_real_]
    if (!is.null(contrasts)) {
      bad <- targets$label[!(conv[[1]] & conv[[2]])]
      contrasts[target %in% bad, (num) := NA_real_]
    }
  }

  pick <- function(x) if (K > 1) stats::setNames(unlist(x), colnames(eic.all)) else
    stats::setNames(x[[1]], targets$label)
  structure(
    list(
      estimate = est,
      contrasts = contrasts,
      initial_estimate = pick(psi.init),
      target = target,
      times = times,
      a = a,
      method = method,
      eic = if (K > 1) eic.all else eic[[1]],
      checks = list(
        iter = pick(iter),
        converged = pick(conv),
        eic_solved_at = pick(lapply(st, function(s) abs(pn_of(s)))),
        se_initial = pick(se.init),
        evaluations = if (identical(control$targeting, "one_step_tmle")) evaluations else NULL,
        norm_condition = if (identical(control$targeting, "one_step_tmle")) norm.condition else NULL,
        moved_se = pick(lapply(seq_len(K), function(k) (psi[[k]] - psi.init[[k]]) / se.init[[k]])),
        band_quantile = band,
        truncated = stats::setNames(lapply(setups, `[[`, "truncated"),
                                    if (K > 1) arm.names else NULL)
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
  if (!is.null(x$contrasts)) {
    cat("\nContrasts:\n")
    print(x$contrasts)
  }
  cat("\nTargeting: ", if (all(x$checks$converged)) "converged" else "NOT converged",
      " (", if (x$method == "one_step_tmle") paste(x$checks$iter[1], "steps") else
        paste("at most", max(x$checks$iter), "iterations"), ")\n", sep = "")
  if (!all(x$checks$converged)) {
    bad <- !x$checks$converged
    cat("  NOT SOLVED: ", paste0(names(x$checks$converged)[bad], " (",
                                 signif(x$estimate$unsolved_se[bad], 2), " SE)", collapse = ", "),
        "\n  Their estimates can be off by about that many standard errors.\n", sep = "")
  }
  invisible(x)
}

#' @export
coef.tmle_baseline <- function(object, ...) {
  stats::setNames(object$estimate$estimate, object$estimate$target)
}
