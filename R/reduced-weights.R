# Reduced clever weights: the clever weight w_t (censoring, and treatment
# under an arm) projected onto the reduced state S_{t-}, the history that
# the hazards of the processes other than censoring depend on,
#
#   w.bar_t = E[w_t | S_{t-}].
#
# The censoring hazard can depend on more than S, and w.bar_t then replaces
# w_t in the targeting step. Two methods:
#   * "regression": a SuperLearner regression of w_t on S_{t-} and t.
#   * "aj": per individual, w.bar_t = R0 * p*_t(S_{t-}) / p_t(S_{t-}), with
#     p the law of S under the hazards and a censoring hazard that depends on
#     S only (`reduced_censoring`), and p* the law without censoring, both
#     by forward Aalen-Johansen propagation over the states and given the
#     individual's baseline covariates. R0 is the treatment weight.

# The process name of the reduced censoring model in the hazard columns.
.reduced_censoring_name <- "reduced_censoring"

# The column of the reduced clever weight under arm `aa` (NULL for none).
.reduced_weight_column <- function(aa = NULL) {
  if (is.null(aa)) {
    "clever.weight.reduced"
  } else {
    paste0("clever.weight.reduced.a", aa)
  }
}

# Check the reduced-weight settings of fit_initial()'s `control`. The
# variables of the `reduced_censoring` model must be among `reduced.vars`,
# and no process may have the name of the reduced censoring model.
.check_reduced_control <- function(
  control,
  reduced.vars,
  process.names,
  any.hal
) {
  checkmate::assert_choice(
    control$reduced_weights,
    c("none", "regression", "aj"),
    .var.name = "control$reduced_weights"
  )
  checkmate::assert_character(
    control$sl_library,
    min.len = 1,
    any.missing = FALSE,
    .var.name = "control$sl_library"
  )
  checkmate::assert_formula(
    control$reduced_censoring,
    null.ok = TRUE,
    .var.name = "control$reduced_censoring"
  )
  if (
    control$reduced_weights == "regression" &&
      !requireNamespace("SuperLearner", quietly = TRUE)
  ) {
    stop(
      "control$reduced_weights = \"regression\" needs the SuperLearner ",
      "package.",
      call. = FALSE
    )
  }
  if (control$reduced_weights != "aj") {
    return(invisible(control))
  }
  if (any.hal) {
    stop(
      "control$reduced_weights = \"aj\" is not supported with fit = \"hal\".",
      call. = FALSE
    )
  }
  if (.reduced_censoring_name %in% process.names) {
    stop(
      "control$reduced_weights = \"aj\" can't be used with a process named ",
      .reduced_censoring_name,
      "; rename it.",
      call. = FALSE
    )
  }
  formula <- control$reduced_censoring
  if (is.null(formula)) {
    stop(
      "control$reduced_weights = \"aj\" needs control$reduced_censoring, a ",
      "censoring model on the reduced state only, e.g. ",
      "censoring ~ treatment + illness.",
      call. = FALSE
    )
  }
  rhs <- formula[[length(formula)]]
  if ("event_time" %in% all.names(rhs)) {
    stop(
      "event_time() is not supported in control$reduced_censoring.",
      call. = FALSE
    )
  }
  outside <- setdiff(all.vars(rhs), reduced.vars)
  if (length(outside) > 0) {
    stop(
      "control$reduced_censoring uses ",
      paste(outside, collapse = ", "),
      ", which the hazards of the processes other than censoring do not ",
      "depend on. Use only ",
      paste(reduced.vars, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  invisible(control)
}

# The Cox fit of the reduced censoring model `formula` on `dt`, as an
# element of .fit_cox_models().
.fit_reduced_censoring <- function(dt, formula, verbose) {
  rhs <- .deparse_one_line(formula[[length(formula)]])
  fit_types <- list(list(model = paste0("Surv(tstart,tstop,delta==0)~", rhs)))
  names(fit_types) <- .reduced_censoring_name
  .fit_cox_models(dt, fit_types, list(), list(), verbose)
}

# The reduced state of each row of tmp.long as regressors: the variables
# `reduced.vars`, with each count of `count.caps` capped and split into the
# indicators that it is at least 1, ..., its cap, and the treatment `A0.name`
# by its observed value.
.reduced_state_features <- function(
  tmp.long,
  reduced.vars,
  count.caps,
  A0.name
) {
  features <- list()
  for (name in reduced.vars) {
    if (name %in% names(count.caps)) {
      count <- pmin(tmp.long[[name]], count.caps[[name]])
      for (k in seq_len(count.caps[[name]])) {
        features[[paste0(name, ".", k)]] <- as.numeric(count >= k)
      }
    } else if (identical(name, A0.name)) {
      features[["A0.obs"]] <- tmp.long[["A0.obs"]]
    } else {
      features[[name]] <- tmp.long[[name]]
    }
  }
  features[["time"]] <- tmp.long[["time"]]
  as.data.frame(features)
}

# The reduced weights by regression: a SuperLearner fit of the weight in
# column `weight.col` on the reduced state `features` and the time, among the
# rows up to the final time with a positive weight, predicted there, and 0
# in the other rows. Added to tmp.long as column `out.col`.
.reduced_weights_regression <- function(
  tmp.long,
  weight.col,
  out.col,
  features,
  sl_library,
  verbose
) {
  among <- which(
    tmp.long[["time"]] <= tmp.long[["final.time"]] &
      tmp.long[[weight.col]] > 0
  )
  X <- features[among, , drop = FALSE]
  fit <- SuperLearner::SuperLearner(
    Y = tmp.long[[weight.col]][among],
    X = X,
    SL.library = sl_library,
    id = tmp.long[["id"]][among],
    env = asNamespace("SuperLearner")
  )
  if (verbose) {
    .message_print(fit)
  }
  w <- numeric(nrow(tmp.long))
  w[among] <- stats::predict(fit, newdata = X, onlySL = TRUE)$pred
  set(tmp.long, j = out.col, value = w)
  invisible(tmp.long)
}

# The reduced weights by Aalen-Johansen propagation (see the top of this
# file) under arm `aa` (if `intervene.A0`), added to tmp.long as column
# `out.col`. Uses the hazards `P[.a<aa>].<process>.<state>` in each state of
# the processes `targets` and of the reduced censoring model, the links
# `s.<process>` between the states of `depend.matrix` and the state of each
# row of tmp.long.
.reduced_weights_aj <- function(
  tmp.long,
  depend.matrix,
  targets,
  process.types,
  aa,
  intervene.A0,
  out.col
) {
  prefix <- if (intervene.A0) paste0("P.a", aa, ".") else "P."
  setorder(tmp.long, id, time)
  K.by.id <- tmp.long[, .N, by = "id"][["N"]]
  if (length(unique(K.by.id)) != 1) {
    stop(
      "Internal error: the individuals do not share a common time grid.",
      call. = FALSE
    )
  }
  K <- K.by.id[1]
  n <- length(K.by.id)

  states <- sort(unique(depend.matrix[["state"]]))
  J <- length(states)
  movers <- intersect(targets, names(depend.matrix))
  terminal <- targets[unlist(process.types[targets]) == "terminal"]

  # K x n matrices: a row per time, a column per individual.
  as.grid <- function(x) matrix(x, nrow = K, ncol = n)
  hazards <- function(name) {
    lapply(states, function(state.jj) {
      col <- paste0(prefix, name, ".", state.jj)
      if (col %in% names(tmp.long)) as.grid(tmp.long[[col]]) else NULL
    })
  }
  dL <- lapply(stats::setNames(nm = targets), hazards)
  dC <- hazards(.reduced_censoring_name)

  # The state after a jump of each process in `movers`, from each state and
  # for each combination of the values of the jump time columns `time.*` in
  # the grid (the same for all individuals).
  time.vars <- grep("^time\\.", names(depend.matrix), value = TRUE)
  grid1 <- tmp.long[id == id[1]]
  if (length(time.vars) > 0) {
    combo <- unique(grid1[, time.vars, with = FALSE])
    combo[, combo.id := .I]
    combo.r <- combo[grid1[, time.vars, with = FALSE], on = time.vars][[
      "combo.id"
    ]]
  } else {
    combo <- data.table(combo.id = 1L)
    combo.r <- rep(1L, K)
  }
  dest <- lapply(stats::setNames(nm = movers), function(process) {
    matrix(
      vapply(
        seq_len(nrow(combo)),
        function(cc) {
          vapply(
            states,
            function(state.jj) {
              rows <- depend.matrix[depend.matrix[["state"]] == state.jj]
              for (tv in time.vars) {
                keep <- is.infinite(rows[[tv]]) | rows[[tv]] == combo[[tv]][cc]
                if (any(keep)) rows <- rows[keep]
              }
              to <- match(rows[[paste0("s.", process)]][1], states)
              if (is.na(to)) match(state.jj, states) else to
            },
            integer(1)
          )
        },
        integer(J)
      ),
      nrow = J
    )
  })

  st <- as.grid(match(tmp.long[["state"]], states))
  if (anyNA(st)) {
    stop("Internal error: rows of the data in no state.", call. = FALSE)
  }

  # The laws p (observed) and ps (without censoring), each a point mass at
  # the first state of the individual.
  p <- matrix(0, n, J)
  p[cbind(seq_len(n), st[1, ])] <- 1
  ps <- p
  w <- matrix(NA_real_, K, n)

  for (r in seq_len(K)) {
    # Predictable: the weight at time r is before the events at r.
    own <- cbind(seq_len(n), st[r, ])
    w[r, ] <- ifelse(p[own] > 0, ps[own] / p[own], 0)

    stay.p <- p
    stay.ps <- ps
    in.p <- matrix(0, n, J)
    in.ps <- matrix(0, n, J)
    for (j in seq_len(J)) {
      for (process in targets) {
        dL.j <- dL[[process]][[j]]
        if (is.null(dL.j)) {
          next
        }
        inc <- dL.j[r, ]
        if (!any(inc != 0)) {
          next
        }
        stay.p[, j] <- stay.p[, j] - p[, j] * inc
        stay.ps[, j] <- stay.ps[, j] - ps[, j] * inc
        if (process %in% terminal) {
          next
        }
        to <- if (process %in% movers) dest[[process]][j, combo.r[r]] else j
        in.p[, to] <- in.p[, to] + p[, j] * inc
        in.ps[, to] <- in.ps[, to] + ps[, j] * inc
      }
      # Censoring removes mass under the observed law only.
      if (!is.null(dC[[j]])) {
        stay.p[, j] <- stay.p[, j] - p[, j] * dC[[j]][r, ]
      }
    }
    p <- pmax(stay.p, 0) + in.p
    ps <- pmax(stay.ps, 0) + in.ps
  }

  R0 <- 1
  if (intervene.A0) {
    R0 <- tmp.long[,
      (A0.obs == aa) / (pi.A0.1^(aa == 1) * (1 - pi.A0.1)^(aa == 0))
    ]
  }
  set(
    tmp.long,
    j = out.col,
    value = R0 * as.vector(w) * (tmp.long[["time"]] <= tmp.long[["final.time"]])
  )
  invisible(tmp.long)
}

# tmle_estimate()'s `control$reduced_weights` needs the reduced weights from
# fit_initial(), and with a treatment model, an arm `a`, as they are
# prepared under each arm only.
.assert_reduced_weights <- function(control, initial_fit, a) {
  if (!control$reduced_weights) {
    return(invisible(control))
  }
  method <- initial_fit$reduced_weights
  if (is.null(method) || method == "none") {
    stop(
      "control$reduced_weights needs reduced weights from fit_initial(); ",
      "refit with control = list(reduced_weights = \"regression\") or ",
      "\"aj\".",
      call. = FALSE
    )
  }
  if (!is.null(initial_fit$treatment_model) && is.null(a)) {
    stop(
      "control$reduced_weights needs `a` when fit_initial() has a ",
      "treatment_model, as the reduced weights are prepared under each arm.",
      call. = FALSE
    )
  }
  invisible(control)
}
