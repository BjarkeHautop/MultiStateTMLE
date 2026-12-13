# The discrete state space of fit_initial(): the states, the hazards
# predicted in each state, and the state after a jump from each state.
#
# fit_initial() returns it as `state_space`, a list of
# * `states`: one row per state, with its index `state` (its row number) and
#   the values of the state variables;
# * `jumps`: the state after a jump of each process in the state space,
#   named by process (see .state_jumps());
# * `times`: the grid of times, the rows of the jumps that depend on the time.

# All combinations of the values of the state variables: the counts 0 to
# `count.caps` of each process, and the values in `values` of each of
# fit_initial()'s `state_variables`. A jump time variable T.<name> of `specs`
# (see .event_time_covariates()) takes the values it has in the data and those
# it would get from a jump at any of `times`.
.state_grid <- function(
  tmp.long,
  state.names,
  count.caps,
  values = list(),
  specs = list(),
  times = numeric()
) {
  grid.list <- lapply(state.names, function(varname) {
    if (varname %in% names(values)) {
      return(values[[varname]])
    }
    if (varname %in% names(count.caps)) {
      return(0:count.caps[[varname]])
    }
    sort(unique(c(
      tmp.long[[varname]],
      as.numeric(specs[[varname]]$fun(times))
    )))
  })
  states <- as.data.table(do.call(expand.grid, grid.list))
  setnames(states, state.names)
  states
}

# Drop the states in which the jump time variable of the kth jump of its
# processes (`specs`, see .event_time_covariates()) differs from its value
# before the jump, its function at 0, while the processes have made fewer than k
# jumps.
.drop_impossible_jump_times <- function(states, specs) {
  for (T.var in names(specs)) {
    spec <- specs[[T.var]]
    before <- as.numeric(spec$fun(0))
    states <- states[
      !(.jump_count(states, spec) <= spec$k - 1 &
        states[[T.var]] != before)
    ]
  }
  states
}

# The state variables of each row of `x` as they are in the state space:
# the counts capped at `count.caps`, the other variables as they are.
.capped_states <- function(x, state.names, count.caps) {
  as.data.table(lapply(
    stats::setNames(nm = state.names),
    function(name) {
      value <- as.numeric(x[[name]])
      if (name %in% names(count.caps)) {
        value <- pmin(value, count.caps[[name]])
      }
      value
    }
  ))
}

# The distinct states of the rows of tmp.long.
.observed_states <- function(tmp.long, state.names, count.caps) {
  unique(.capped_states(tmp.long, state.names, count.caps))
}

# The state of each row of tmp.long, matched exactly by its state
# variables in the state space `states` (one row per state).
.match_states <- function(tmp.long, states, state.names, count.caps) {
  if (length(state.names) == 0) {
    return(rep(1L, nrow(tmp.long)))
  }
  observed <- .capped_states(tmp.long, state.names, count.caps)
  capped <- .capped_states(states, state.names, count.caps)
  capped[, state := states[["state"]]]
  matched <- capped[observed, on = state.names, state, mult = "first"]
  if (anyNA(matched)) {
    stop(
      "Internal error: rows of the data in no state of the state space.",
      call. = FALSE
    )
  }
  matched
}

# Keep the states of `states` that can be reached from the start (no
# events, and each state variable at its start), or from those `observed`.
# From a state, each of `processes` at risk in it (by `at.risks`) leads to
# the state with its count one more (capped at `count.caps`) and the state
# variables with a rule for it set by the rule. The variables in `free` (the
# jump time variables) are left out: all their values are kept for the
# states reached.
.reachable_states <- function(
  states,
  observed,
  processes,
  count.caps,
  state_variables,
  at.risks,
  free = character()
) {
  key.names <- setdiff(names(states), c("state", free))
  if (length(key.names) == 0) {
    return(states)
  }
  as.key <- function(x) {
    columns <- lapply(key.names, function(name) as.numeric(x[[name]]))
    do.call(paste, c(columns, sep = "|"))
  }
  grid <- unique(states[, key.names, with = FALSE])
  grid.keys <- as.key(grid)

  # A state variable starting at a covariate starts at the value of each
  # individual, so the start states are those observed at time 0, which are
  # in `observed`.
  reached <- as.key(observed)
  starts <- lapply(
    state_variables[intersect(key.names, names(state_variables))],
    `[[`,
    "start"
  )
  if (all(vapply(starts, is.numeric, logical(1)))) {
    start <- as.list(stats::setNames(numeric(length(key.names)), key.names))
    start[names(starts)] <- starts
    reached <- unique(c(as.key(start), reached))
  }
  frontier <- grid[grid.keys %in% reached]
  while (nrow(frontier) > 0) {
    next.keys <- character()
    for (process in processes) {
      at.risk <- rep(TRUE, nrow(frontier))
      if (process %in% names(at.risks)) {
        at.risk <- rep_len(
          as.logical(at.risks[[process]](frontier)),
          nrow(frontier)
        )
      }
      if (!any(at.risk)) {
        next
      }
      before <- frontier[at.risk]
      after <- copy(before)
      if (process %in% key.names) {
        set(
          after,
          j = process,
          value = pmin(after[[process]] + 1, count.caps[[process]])
        )
      }
      for (name in names(state_variables)) {
        if (process %in% names(state_variables[[name]]$rules)) {
          value <- .apply_rule(
            state_variables[[name]],
            name,
            process,
            after[[name]]
          )
          set(after, j = name, value = value)
        }
      }
      after.keys <- as.key(after)
      outside <- which(!after.keys %in% grid.keys)
      if (length(outside) > 0) {
        .stop_outside_states(
          before[outside[1]],
          after[outside[1]],
          process,
          state_variables
        )
      }
      next.keys <- c(next.keys, after.keys)
    }
    new.keys <- setdiff(unique(next.keys), reached)
    reached <- c(reached, new.keys)
    frontier <- grid[grid.keys %in% new.keys]
  }
  states[as.key(states) %in% reached]
}

# The error for a jump of `process` from state `before` to `after` outside
# the state space, as a state variable's rule sets it to a value it does not
# take in the data up to tau.
.stop_outside_states <- function(before, after, process, state_variables) {
  for (name in names(state_variables)) {
    if (!identical(as.numeric(before[[name]]), as.numeric(after[[name]]))) {
      stop(
        "The rule for ",
        process,
        " of the state variable ",
        name,
        " takes it from ",
        format(before[[name]]),
        " to ",
        format(after[[name]]),
        ", which it does not take in the data up to tau, in a state ",
        "where ",
        process,
        " is at risk. Restrict the rule to the values in the data, ",
        "e.g. with pmin(), or the process with an at_risk condition.",
        call. = FALSE
      )
    }
  }
  stop(
    "Internal error: a jump of ",
    process,
    " leaves the state space.",
    call. = FALSE
  )
}

# The states to report progress for when verbose.
.states_to_report <- function(states) {
  n <- length(states)
  if (n <= 10) {
    return(states)
  }
  floor(seq(1, n, length = n / if (n < 25) 3 else 10))
}

# Predict the hazard increments of the processes `targets` in every state
# of `states`, at each row of tmp.long: a list named by process of the
# rows x states matrices, each stored by its distinct columns (see
# .state_hazard()): the hazard of a process is predicted once for each
# combination of the state variables its model uses and its at-risk
# indicator, not once per state.
.predict_states <- function(
  tmp.long,
  targets,
  cox,
  at.risks,
  states,
  varnames,
  verbose
) {
  keep <- unique(c("id", "time", "tstart", "delta", varnames))
  tmp.state <- tmp.long[, names(tmp.long) %in% keep, with = FALSE]
  dhazards <- lapply(
    stats::setNames(nm = targets),
    function(name) tmp.long[[paste0("dhazard.", name)]]
  )
  state.ids <- states[["state"]]
  # One task per worker, each with a run of consecutive states.
  chunks <- .chunks(state.ids, .n_workers())

  outs <- .parallel_lapply(
    chunks,
    .predict_state_chunk,
    tmp.state = tmp.state,
    states = states,
    targets = targets,
    cox = cox,
    at.risks = at.risks,
    dhazards = dhazards,
    report = if (verbose) .states_to_report(state.ids) else integer(),
    n.states = length(state.ids)
  )
  # Join the chunks: their distinct columns, without the ones a later chunk
  # shares with an earlier one, and the column of each state.
  lapply(stats::setNames(nm = targets), function(name) {
    parts <- lapply(outs, `[[`, name)
    keys <- unlist(lapply(parts, `[[`, "keys"))
    mat <- do.call(cbind, lapply(parts, `[[`, "mat"))
    first <- !duplicated(keys)
    if (!all(first)) {
      mat <- mat[, first, drop = FALSE]
    }
    state.keys <- unlist(lapply(parts, `[[`, "state_keys"))
    .state_hazard(mat, match(state.keys, keys[first]))
  })
}

# The hazard increments of .predict_states() in the states `chunk`, for each
# row of `tmp.state` with its state variables set to those of the state: a
# list named by process of `mat`, a matrix with a column per distinct
# prediction, `keys`, what each column of `mat` was predicted for (the
# at-risk indicator and the values of the state variables the model uses),
# and `state_keys`, the key of each state of `chunk`. Progress is reported
# for the states in `report` (only shown when not run on a worker).
.predict_state_chunk <- function(
  chunk,
  tmp.state,
  states,
  targets,
  cox,
  at.risks,
  dhazards,
  report,
  n.states
) {
  state.vars <- setdiff(names(states), "state")
  # The key of each process in each state of the chunk: its at-risk
  # indicator and the values of the state variables its model uses. States
  # with the same key have the same predictions.
  used <- lapply(stats::setNames(nm = targets), function(name) {
    .model_state_vars(cox[[name]][["fit"]], state.vars)
  })
  at.risk.of <- lapply(stats::setNames(nm = targets), function(name) {
    vapply(chunk, function(state.jj) {
      if (name %in% names(at.risks)) {
        a <- as.logical(at.risks[[name]](states[state.jj]))
        if (length(a) != 1 || is.na(a)) NA else a
      } else {
        TRUE
      }
    }, logical(1))
  })
  state.keys <- lapply(stats::setNames(nm = targets), function(name) {
    vals <- lapply(used[[name]], function(v) format(states[[v]][chunk], digits = 17))
    # an at-risk condition that does not give one value per state: no
    # sharing (every state its own column)
    risk <- at.risk.of[[name]]
    risk.key <- ifelse(is.na(risk), paste0("state", chunk), as.character(risk))
    do.call(paste, c(list(risk.key), vals, sep = "|"))
  })
  first.of <- lapply(state.keys, function(k) !duplicated(k))
  out <- lapply(stats::setNames(nm = targets), function(name) {
    list(
      mat = matrix(0, nrow = nrow(tmp.state), ncol = sum(first.of[[name]])),
      keys = state.keys[[name]][first.of[[name]]],
      state_keys = state.keys[[name]]
    )
  })
  for (jj in seq_along(chunk)) {
    state.jj <- chunk[jj]
    if (state.jj %in% report) {
      message("State ", state.jj, "/", n.states)
    }
    todo <- targets[vapply(targets, function(name) first.of[[name]][jj], logical(1))]
    if (length(todo) == 0) {
      next
    }
    row <- states[state.jj]
    for (varname in state.vars) {
      tmp.state[[varname]] <- row[[varname]]
    }
    for (name in todo) {
      at.risk <- if (name %in% names(at.risks)) at.risks[[name]](row) else TRUE
      out[[name]]$mat[, sum(first.of[[name]][seq_len(jj)])] <- .cox_increment(
        cox[[name]][["fit"]],
        tmp.state,
        dhazards[[name]],
        at.risk
      )
    }
  }
  out
}

# The state after a jump of each of `processes` from each state of `states` (one
# row per state, the row number its index), as a list named by process. A jump
# adds one to the count of its process, capped at `count.caps`, and sets each of
# the `state_variables` with a rule for its process by the rule. A jump that is
# the kth event of the processes of a jump time variable in `specs` (see
# .event_time_covariates()) sets the variable to its function at the time of the
# jump, so the state after it depends on that time. The state after a jump is
# then a matrix with a row per time of `times` and a column per state; otherwise
# a vector over the states. A jump to a state not in `states`, which the process
# is not at risk of, is a jump to the same state.
.state_jumps <- function(
  states,
  processes,
  specs,
  state_variables,
  count.caps,
  times
) {
  var.names <- setdiff(names(states), "state")
  S <- nrow(states)
  lookup <- as.data.table(lapply(
    stats::setNames(nm = var.names),
    function(name) as.numeric(states[[name]])
  ))
  lookup[, state := seq_len(S)]
  find <- function(after) {
    to <- lookup[after, on = var.names, state, mult = "first"]
    to[is.na(to)] <- which(is.na(to))
    as.integer(to)
  }

  jumps <- lapply(stats::setNames(nm = processes), function(process) {
    after <- lookup[, var.names, with = FALSE]
    cap <- if (process %in% names(count.caps)) {
      count.caps[[process]]
    } else {
      max(after[[process]])
    }
    set(after, j = process, value = pmin(after[[process]] + 1, cap))
    for (name in names(state_variables)) {
      variable <- state_variables[[name]]
      if (process %in% names(variable$rules)) {
        set(
          after,
          j = name,
          value = .apply_rule(variable, name, process, after[[name]])
        )
      }
    }

    # The jump time variables this jump sets: those whose kth event it is,
    # in the states with k - 1 of their events.
    timed <- Filter(
      function(spec) process %in% spec$processes,
      specs
    )
    sets <- lapply(timed, function(spec) {
      .jump_count(states, spec) == spec$k - 1
    })
    timed <- timed[vapply(sets, any, logical(1))]
    if (length(timed) == 0) {
      return(find(after))
    }
    sets <- sets[names(timed)]
    values <- lapply(timed, function(spec) as.numeric(spec$fun(times)))
    combo <- do.call(paste, c(unname(values), sep = "|"))
    out <- matrix(NA_integer_, nrow = length(times), ncol = S)
    for (key in unique(combo)) {
      at <- which(combo == key)
      for (T.var in names(timed)) {
        value <- after[[T.var]]
        value[sets[[T.var]]] <- values[[T.var]][at[1]]
        set(after, j = T.var, value = value)
      }
      out[at, ] <- rep(find(after), each = length(at))
    }
    out
  })
  jumps
}

# The name of the hazards in each state of fit_initial()'s `hazards` under
# baseline treatment `aa`: "a<aa>", or "observed" without a treatment model.
.arm_name <- function(aa = NULL) {
  if (is.null(aa)) "observed" else paste0("a", aa)
}

# Hazard increments `x` as probabilities: transformed by 1 - exp(-x) with
# `use_exponential`, or when any of them is above 1. `what` names them in
# the message when `verbose`.
.as_probabilities <- function(x, what, use_exponential, verbose) {
  if (!use_exponential && !any(x > 1)) {
    return(x)
  }
  if (!use_exponential && verbose) {
    message("Transforming ", what, " with 1 - exp(-x) to avoid values > 1.")
  }
  1 - exp(-x)
}

# .as_probabilities() for the hazards in each state, a list named by process
# of matrices with a column per state, by state.
.as_probabilities_by_state <- function(hazards, use_exponential, verbose) {
  for (name in names(hazards)) {
    h <- hazards[[name]]
    if (inherits(h, "state_hazard")) {
      # the transform is by column: apply it to the distinct columns
      m <- h$mat
      above.u <- if (use_exponential) {
        seq_len(ncol(m))
      } else {
        which(colSums(m > 1) > 0)
      }
      if (length(above.u) == 0) {
        next
      }
      if (!use_exponential && verbose) {
        message(
          "Transforming the hazard of ",
          name,
          " in state ",
          paste(which(h$col %in% above.u), collapse = ", "),
          " with 1 - exp(-x) to avoid values > 1."
        )
      }
      m[, above.u] <- 1 - exp(-m[, above.u])
      h$mat <- m
      hazards[[name]] <- h
      next
    }
    above <- if (use_exponential) {
      seq_len(ncol(h))
    } else {
      which(colSums(h > 1) > 0)
    }
    if (length(above) == 0) {
      next
    }
    if (!use_exponential && verbose) {
      message(
        "Transforming the hazard of ",
        name,
        " in state ",
        paste(above, collapse = ", "),
        " with 1 - exp(-x) to avoid values > 1."
      )
    }
    h[, above] <- 1 - exp(-h[, above])
    hazards[[name]] <- h
  }
  hazards
}
