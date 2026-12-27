# Compute Q and clever covariates for one or more ids via a discrete-state
# backward recursion.
#
# `dt` holds the rows of one or more ids, the rows of each id together and
# in time order (an `id` column tells the ids apart; without one, all rows
# are of one id), with their `state`. `hazards` are the hazard increments of
# the processes in each state, a list named by process of matrices with a
# row per row of `dt` and a column per state (as one arm of fit_initial()'s
# `hazards`). `space` is the state space as fit_initial()'s `state_space`: its
# `states` (one row per state, with a column per state variable) and
# `jumps`, the state after a jump of each process from each state, a vector
# over the states, or a matrix with a row per time of `space$times` (then
# `dt` needs a `time` column). A process in `states` without `jumps` stays
# in its state. Returns `dt` with `Q` and `clever.Q.<name>[0|1]` columns
# added (or `clever.Q.years.lost.<name>` when `get_years_lost`, with the
# integral of the risk taken up to `years_lost_tau`, by default the last
# time of each id).
.compute_q_clever <- function(dt, hazards, space, ...) {
  out <- copy(dt)
  cols <- .q_clever_columns(dt, hazards, space, ...)
  cols$by_state <- NULL
  for (name in names(cols)) {
    set(out, j = name, value = cols[[name]])
  }
  out[]
}

# The columns of dt that .q_clever_columns() reads.
.q_clever_inputs <- function(dt) {
  intersect(c("id", "time", "at.risk", "state"), names(dt))
}

# .q_clever_columns() of a `chunk` of rows, list(dt, hazards).
.q_clever_chunk <- function(chunk, ...) {
  .q_clever_columns(chunk$dt, chunk$hazards, lazy_steps = chunk$lazy_steps, ...)
}

# The columns that .compute_q_clever() adds to `dt`, as a named list. A
# `when` condition of the target is `target_only`, whether the target counts
# in each state (NULL for all). With `clever_by_state`, the list also has
# `by_state`, the clever covariates of each process in each state, a list
# named by process of matrices with a column per state.
#
# The recursion runs backwards over the rows of all ids at once: step k
# updates the row k rows before the last of each id that has more than k
# rows.
#
# `hazard_rows` (NULL: the rows of dt) are the rows of the hazard matrices
# that the rows of dt correspond to, so that a block of ids can be run on
# the full matrices without copying them. `hazard_scale` is a factor per
# process (named; missing processes 1) that the hazards are multiplied by
# where they are read, so that a scaling of a whole process (a constant
# intervention factor, a targeting step) needs no new matrix.
#
# `lazy_steps` (with clever_by_state targeting in tmle_estimate(),
# control$lazy_by_state) are the targeting steps so far, applied to the
# hazards where they are read instead of to new matrices: a list of steps,
# each with `Q` and `nxt` (Q in each state at every row of the hazard
# matrices, and each row's next row, of the recursion of that step) and
# `ops`, named by process, each list(scale, eps, cap): the hazards are
# multiplied by scale * exp(eps * clever), clever the state-specific clever
# covariate of that step (Q after a jump of the process, or after the event,
# minus Q, at the next row), and then 1 - exp(-x) is taken in the states
# (columns) `cap`. The same numbers as the matrices tmle_estimate() made
# before, without them. A step of years lost has `A` and `W` in place of
# `Q` and `nxt`: its clever covariate sums those of the blocks of time with
# weights that depend on the row only (.years_lost_columns()), so it is
# A[row, after the jump] - A[row, state] with A[row, ] the weighted sum of
# the blocks' Q at the next row, and W[row] the sum of the weights, which
# multiplies the constant parts (the event of a terminal process, the 1 of
# a recurrent one). With `return_Q`, the list also has `Q_mat`, Q in
# each state at each row of dt (for years lost: `A_mat` and `W`). With `column_max_of`, process names, only
# the largest hazard of each of them in each state (at the rows of dt, with
# the steps, without hazard_scale) is returned, as list(col_max).
#
# With `derivative_of`, the name of a process in the state space whose
# hazard is scaled by alpha, the list also has `dQ`: d Q / d alpha at each
# row in its state, from a second backward recursion with the same
# transitions and the reward h_z * (Q after a jump of z - Q without), where
# h_z is the hazard of z without alpha (its hazards times
# `derivative_scale`). Averaged over the first rows of the ids, it is the
# derivative of the plug-in estimate in alpha.
.q_clever_columns <- function(
  dt,
  hazards,
  space,
  process_types = NULL,
  parameter = "target",
  target_only = NULL,
  compute_clever = TRUE,
  get_years_lost = FALSE,
  years_lost_block_size = 10,
  years_lost_tau = NULL,
  clever_by_state = FALSE,
  hazard_rows = NULL,
  hazard_scale = NULL,
  derivative_of = NULL,
  derivative_scale = 1,
  lazy_steps = NULL,
  return_Q = FALSE,
  column_max_of = NULL
) {
  states <- space$states
  if (is.null(states) || nrow(states) == 0) {
    states <- data.table(state = 1L)
  }
  S <- nrow(states)

  N <- nrow(dt)
  if (N < 1) {
    stop("dt must have at least one row (time-ordered)")
  }

  # The ids as runs of consecutive rows.
  ids <- if ("id" %in% names(dt)) dt[["id"]] else rep(1L, N)
  id_last <- c(ids[-1L] != ids[-N], TRUE)
  id_end <- which(id_last)
  id_len <- diff(c(0L, id_end))
  id_start <- id_end - id_len + 1L

  # The state variables that are counts of processes; the others (state
  # variables and jump time variables) only change along with them.
  state_cols_all <- setdiff(names(states), "state")
  state_processes <- intersect(state_cols_all, names(process_types))

  is_target_only_in_state <- !is.null(target_only)

  # If the declared target is recurrent but not in states, ensure loops still consider it
  if (
    !is.null(process_types) &&
      !is.null(parameter) &&
      parameter %in% names(process_types) &&
      identical(process_types[[parameter]], "recurrent") &&
      !(parameter %in% state_processes)
  ) {
    state_processes <- c(parameter, state_processes)
  }
  stateful_in_states <- intersect(state_processes, state_cols_all)

  if (length(hazards) == 0L) {
    warning("No hazards given. Returning Q=0")
    return(list(Q = rep(0, N)))
  }
  found_names <- names(hazards)
  if (is.null(hazard_rows)) {
    hazard_rows <- seq_len(N)
    identity_rows <- TRUE
  } else {
    if (length(hazard_rows) != N) {
      stop("Internal error: hazard_rows must have one entry per row of dt.", call. = FALSE)
    }
    identity_rows <- FALSE
  }
  hazard_mats <- lapply(hazards, function(h) {
    ok <- if (identity_rows) identical(dim(h), c(N, S)) else
      ncol(h) == S && nrow(h) >= max(hazard_rows)
    if (!ok) {
      stop(
        "Internal error: hazards must be one row per row of dt and one column per state.",
        call. = FALSE
      )
    }
    h
  })
  scale_of <- vapply(found_names, function(name) {
    if (!is.null(hazard_scale) && name %in% names(hazard_scale)) {
      as.numeric(hazard_scale[[name]])
    } else {
      1
    }
  }, numeric(1))
  # The hazards of process `name` at the rows `rows` of dt, as a
  # length(rows) x S matrix, with its factor.
  hz <- function(name, rows) {
    h <- hazard_mats[[name]][if (identity_rows) rows else hazard_rows[rows], , drop = FALSE]
    sc <- scale_of[[name]]
    if (sc != 1) h <- h * sc
    h
  }

  # Partition discovered names into stateful (those in state_processes) and terminal (the rest)
  stateful_names <- intersect(found_names, state_processes)
  terminal_names <- setdiff(found_names, stateful_names)
  # Optionally restrict terminal_names to those declared terminal in process_types
  if (!is.null(process_types)) {
    declared_terminal <- names(process_types)[vapply(
      process_types,
      function(x) identical(x, "terminal"),
      logical(1)
    )]
    if (length(declared_terminal) > 0L) {
      terminal_names <- intersect(terminal_names, declared_terminal)
    }
  }
  stateful_names <- sort(stateful_names)
  terminal_names <- sort(terminal_names)

  # ---- the state after a jump of each of state_processes: a vector over
  # the states, or a matrix over the times (rows) and states (columns).
  M <- length(state_processes)
  jumps <- lapply(state_processes, function(name) {
    jump <- space$jumps[[name]]
    if (is.null(jump)) seq_len(S) else jump
  })
  timed <- vapply(jumps, is.matrix, logical(1))
  if (any(timed)) {
    time_idx <- match(dt[["time"]], space$times)
    if (anyNA(time_idx)) {
      stop("Internal error: rows at times not in the grid.", call. = FALSE)
    }
  }

  # ---- classify target
  target_name <- parameter
  if (identical(parameter, "target")) {
    # choose default: first terminal found, else first found name
    if (length(terminal_names) > 0L) {
      target_name <- terminal_names[1L]
    } else {
      target_name <- found_names[1L]
    }
  }
  if (!(target_name %in% c(found_names, state_processes))) {
    stop(
      "parameter must be one of discovered names or a recurrent target declared. Found: ",
      paste(c(found_names, state_processes), collapse = ", ")
    )
  }
  if (!is.null(process_types) && target_name %in% names(process_types)) {
    target_type <- process_types[[target_name]]
  } else {
    target_type <- if (target_name %in% terminal_names) {
      "terminal"
    } else if (target_name %in% stateful_in_states) {
      "recurrent"
    } else {
      "one_jump"
    }
  }
  target_one_jump <- identical(target_type, "one_jump")
  target_terminal <- identical(target_type, "terminal")
  target_recurrent <- identical(target_type, "recurrent")
  target_terminal_or_recurrent <- target_terminal | target_recurrent
  target_name_in_states <- target_name %in% names(states)
  has_target_hazard <- !is.null(hazard_mats[[target_name]])

  is_recurrent_state_processes <-
    target_recurrent * (state_processes == target_name)

  # States in which a one-jump target has already happened, where Q is 1.
  already_idx <- if (target_one_jump && target_name_in_states) {
    which(as.integer(states[[target_name]]) >= 1)
  } else {
    integer()
  }

  # Immediate reward of terminal and recurrent targets: the target's hazard,
  # in the states where it counts.
  reward <- function(rows) {
    h <- hz(target_name, rows)
    if (is_target_only_in_state) {
      h <- h * rep(target_only, each = length(rows))
    }
    h
  }

  if (!target_recurrent && target_name_in_states) {
    target_observed_by_state <- as.integer(states[[target_name]] >= 1)
  } else {
    target_observed_by_state <- integer(S)
  }

  # ---- the targeting steps applied where the hazards are read (lazy_steps)
  if (length(lazy_steps) > 0L) {
    # The state-specific clever covariate of process `name` at the rows
    # `rows` of dt, from the recursion of `step`, as in clever_fun() for
    # every state at once.
    lazy_clever <- function(step, name, rows) {
      idx <- if (identity_rows) rows else hazard_rows[rows]
      n <- length(rows)
      if (is.null(step$A)) {
        Qn <- step$Q[step$nxt[idx], , drop = FALSE]
        Wn <- 1
      } else {
        Qn <- step$A[idx, , drop = FALSE]
        Wn <- step$W[idx]
      }
      j <- match(name, state_processes)
      if (!is.na(j)) {
        if (timed[j]) {
          succ <- jumps[[j]][time_idx[rows], , drop = FALSE]
          c1 <- matrix(Qn[cbind(rep(seq_len(n), S), as.vector(succ))], ncol = S)
        } else {
          c1 <- Qn[, jumps[[j]], drop = FALSE]
        }
        if (is_recurrent_state_processes[j] != 0) {
          counts <- if (is_target_only_in_state) target_only else rep(1, S)
          c1 <- c1 + Wn * rep(counts, each = n) * is_recurrent_state_processes[j]
        }
      } else {
        v <- target_observed_by_state
        if (target_terminal && identical(name, target_name)) {
          v <- if (is_target_only_in_state) target_only else rep(1, S)
        }
        c1 <- Wn * matrix(rep(as.numeric(v), each = n), nrow = n)
      }
      c1 - Qn
    }
    hz <- function(name, rows) {
      h <- hazard_mats[[name]][if (identity_rows) rows else hazard_rows[rows], , drop = FALSE]
      for (step in lazy_steps) {
        op <- step$ops[[name]]
        if (is.null(op)) {
          next
        }
        if (op$eps != 0) {
          h <- h * op$scale * exp(op$eps * lazy_clever(step, name, rows))
        } else if (op$scale != 1) {
          h <- h * op$scale
        }
        if (length(op$cap) > 0L) {
          h[, op$cap] <- 1 - exp(-h[, op$cap])
        }
      }
      sc <- scale_of[[name]]
      if (sc != 1) h <- h * sc
      h
    }
  }
  if (!is.null(column_max_of)) {
    rows <- seq_len(N)
    return(list(col_max = lapply(stats::setNames(nm = column_max_of), function(name) {
      h <- hz(name, rows)
      vapply(seq_len(ncol(h)), function(k) max(h[, k]), numeric(1))
    })))
  }

  # ---- backward recursion

  ## The probability of no jump in each state at each row of dt. dt is one
  ## block of ids (see .row_blocks() in tmle_estimate()), so this is a
  ## matrix of the size of the block, computed once per call; each step then
  ## reads its rows, as before the blocks.
  P_stay <- matrix(1, nrow = N, ncol = S)
  for (name in c(terminal_names, stateful_names)) {
    P_stay <- P_stay - hz(name, seq_len(N))
  }
  jump_procs <- which(state_processes %in% names(hazard_mats))

  s_vec <- as.integer(dt[["state"]])

  all_names <- sort(unique(c(state_processes, terminal_names)))

  # Q of each state at the rows `rows` (the first rows of some ids, up to
  # the `len` rows of each), as a length(rows) x S matrix, with the next
  # row `nxt` (each row's successor within its id, or itself at the last).
  q_recursion <- function(rows, len) {
    n <- length(rows)
    end <- cumsum(len)

    Q_mat <- matrix(0, nrow = n, ncol = S)
    rows_end <- rows[end]
    if (has_target_hazard) {
      Q_mat[end, ] <- reward(rows_end)
    }
    Q_mat[end, already_idx] <- 1

    for (k in seq_len(max(len) - 1L)) {
      has <- len > k
      l <- end[has] - k
      g <- rows[l]
      Qn <- Q_mat[l + 1L, , drop = FALSE]

      Qt <- P_stay[g, , drop = FALSE] * Qn
      for (j in jump_procs) {
        if (timed[j]) {
          succ <- jumps[[j]][time_idx[g], , drop = FALSE]
          Qn_jump <- matrix(
            Qn[cbind(rep(seq_along(l), S), as.vector(succ))],
            ncol = S
          )
        } else {
          Qn_jump <- Qn[, jumps[[j]], drop = FALSE]
        }
        Qt <- Qt + hz(state_processes[j], g) * Qn_jump
      }

      if (target_terminal_or_recurrent && has_target_hazard) {
        Qt <- Qt + reward(g)
      }
      Qt[, already_idx] <- 1

      Q_mat[l, ] <- Qt
    }

    nxt <- seq_len(n)
    nxt[-end] <- nxt[-end] + 1L
    list(Q_mat = Q_mat, nxt = nxt)
  }

  # The matrix of `Mn` (rows of the next times) after a jump of the state
  # process number j, at the rows `g` of dt (local rows `l`).
  after_jump <- function(Mn, l, g, j) {
    if (timed[j]) {
      succ <- jumps[[j]][time_idx[g], , drop = FALSE]
      matrix(Mn[cbind(rep(seq_along(l), S), as.vector(succ))], ncol = S)
    } else {
      Mn[, jumps[[j]], drop = FALSE]
    }
  }

  # d Q / d alpha for the hazard of state process number jz scaled by
  # alpha, at the rows `rows` (as in q_recursion()), from its Q_mat. The
  # derivative of the step of q_recursion() in alpha: the same transitions
  # applied to D, plus h_z (without alpha) times (Q after a jump of z - Q).
  # Zero at the last row of each id (no later jump can change its Q) and in
  # the states where a one-jump target has happened.
  d_recursion <- function(rows, len, Q_mat, jz) {
    n <- length(rows)
    end <- cumsum(len)
    D_mat <- matrix(0, nrow = n, ncol = S)
    z_name <- state_processes[jz]
    for (k in seq_len(max(len) - 1L)) {
      has <- len > k
      l <- end[has] - k
      g <- rows[l]
      Qn <- Q_mat[l + 1L, , drop = FALSE]
      Dn <- D_mat[l + 1L, , drop = FALSE]
      Dt <- P_stay[g, , drop = FALSE] * Dn
      for (j in jump_procs) {
        Dt <- Dt + hz(state_processes[j], g) * after_jump(Dn, l, g, j)
        if (j == jz) {
          h_base <- hazard_mats[[z_name]][if (identity_rows) g else hazard_rows[g], , drop = FALSE] *
            derivative_scale
          Dt <- Dt + h_base * (after_jump(Qn, l, g, j) - Qn)
        }
      }
      Dt[, already_idx] <- 0
      D_mat[l, ] <- Dt
    }
    D_mat
  }

  # The clever covariates (Q after a jump of each process, clever1, minus Q
  # without one, clever0) at the rows `rows` of a q_recursion() `rec`, with
  # each row in the state `s`.
  clever_fun <- function(rec, rows, s) {
    Q_mat <- rec$Q_mat
    nxt <- rec$nxt
    n <- length(rows)
    clever0 <- Q_mat[cbind(nxt, s)]
    clever1 <- matrix(
      NA_real_,
      nrow = n,
      ncol = length(all_names),
      dimnames = list(NULL, all_names)
    )

    if (length(terminal_names) > 0L) {
      clever1[, terminal_names] <- target_observed_by_state[s]
      if (target_terminal && target_name %in% terminal_names) {
        clever1[, target_name] <- if (is_target_only_in_state) {
          target_only[s]
        } else {
          1
        }
      }
    }

    if (M > 0L) {
      # A jump of a recurrent target adds 1, but only in the states where
      # it counts.
      counts_in_state <- if (is_target_only_in_state) {
        target_only[s]
      } else {
        1
      }
      for (j in seq_len(M)) {
        succ <- if (timed[j]) {
          jumps[[j]][cbind(time_idx[rows], s)]
        } else {
          jumps[[j]][s]
        }
        clever1[, state_processes[j]] <- Q_mat[cbind(nxt, succ)] +
          counts_in_state * is_recurrent_state_processes[j]
      }
    }

    list(clever1 = clever1, clever0 = clever0)
  }

  # Years lost with blocks of one row (the exact integral of the step
  # function risk), in ONE backward recursion instead of one per row.
  #
  # The integral sum_m D_m F(t_m) (D_m the length of the interval after row
  # m, F(t_m) the risk by the m-th row) equals the expected number of target
  # events with each event at row j counted c_j = sum_{m >= j} D_m = tau -
  # t_j: Y_k = sum_{m >= k} D_m Q^(m)_k, with Q^(m) the risk recursion up to
  # row m, solves the same recursion as Q with these weights:
  #   Y_k = D_k E_k + P_stay Y_{k+1} + sum_j h_j Y_{k+1}(after a jump of j)
  #         + c_{k+1} R_k,   and c_k in the states where a one-jump target
  #         has happened,
  # with E_k = Q^(k)_k (the last row of the recursion up to row k: the
  # target's hazard, 1 where a one-jump target has happened) and R_k the
  # target's hazard where it is added at every row (terminal and recurrent
  # targets). Its clever covariates and, for lazy targeting steps, A and W
  # are those of .years_lost_columns() with block_size = 1, in closed form:
  # the sum over m > k uses the next row (Y_{k+1}, constants times c_{k+1}),
  # and the term m = k the row itself (E_k, constants times D_k), as
  # clever_fun() does at the last row of a recursion.
  # options(MultiStateTMLE.years_lost_blocks = TRUE) gives the blocks of
  # .years_lost_columns() instead (for the tests).
  years_lost_recursion <- function() {
    rows_all <- seq_len(N)
    n_ids <- length(id_len)
    id_of_row <- rep(seq_len(n_ids), id_len)
    times <- dt[["time"]]
    tau_id <- if (is.null(years_lost_tau)) times[id_end] else rep_len(years_lost_tau, n_ids)
    delta <- c(times[-1L], NA) - times
    delta[id_end] <- tau_id - times[id_end]
    cw <- tau_id[id_of_row] - times
    cw_next <- cw - delta
    cw_next[id_end] <- 0

    R_mat <- if (has_target_hazard) reward(rows_all) else matrix(0, nrow = N, ncol = S)
    E_mat <- R_mat
    E_mat[, already_idx] <- 1
    add_R <- target_terminal_or_recurrent && has_target_hazard

    Y <- matrix(0, nrow = N, ncol = S)
    Y[id_end, ] <- delta[id_end] * E_mat[id_end, , drop = FALSE]
    for (k in seq_len(max(id_len) - 1L)) {
      l <- id_end[id_len > k] - k
      Yn <- Y[l + 1L, , drop = FALSE]
      Tt <- P_stay[l, , drop = FALSE] * Yn
      for (j in jump_procs) {
        Tt <- Tt + hz(state_processes[j], l) * after_jump(Yn, l, l, j)
      }
      if (add_R) {
        Tt <- Tt + cw_next[l] * R_mat[l, , drop = FALSE]
      }
      Tt[, already_idx] <- cw_next[l]
      Y[l, ] <- delta[l] * E_mat[l, , drop = FALSE] + Tt
    }

    # Y at the next row of the same id (0 after the last row).
    Y_next <- matrix(0, nrow = N, ncol = S)
    not_end <- which(!id_last)
    Y_next[not_end, ] <- Y[not_end + 1L, , drop = FALSE]
    at_risk <- dt[["at.risk"]]

    # The clever covariates of years lost with each row in the state `s`.
    clever_yl <- function(s) {
      cl <- matrix(0, nrow = N, ncol = length(all_names), dimnames = list(NULL, all_names))
      y0 <- Y_next[cbind(rows_all, s)]
      e0 <- E_mat[cbind(rows_all, s)]
      for (nm in terminal_names) {
        v <- as.numeric(target_observed_by_state[s])
        if (target_terminal && identical(nm, target_name)) {
          v <- if (is_target_only_in_state) target_only[s] else rep(1, N)
        }
        cl[, nm] <- cw_next * v - y0 + delta * (v - e0)
      }
      counts_in_state <- if (is_target_only_in_state) target_only[s] else rep(1, N)
      for (j in seq_len(M)) {
        succ <- if (timed[j]) jumps[[j]][cbind(time_idx, s)] else jumps[[j]][s]
        add <- counts_in_state * is_recurrent_state_processes[j]
        cl[, state_processes[j]] <- Y_next[cbind(rows_all, succ)] + cw_next * add - y0 +
          delta * (E_mat[cbind(rows_all, succ)] + add - e0)
      }
      at_risk * cl
    }

    res <- list(Q = Y[cbind(id_start, s_vec[id_start])][id_of_row])
    cl <- clever_yl(s_vec)
    for (nm in all_names) {
      res[[paste0("clever.Q.years.lost.", nm)]] <- cl[, nm]
    }
    if (clever_by_state) {
      by <- lapply(seq_len(S), function(s) clever_yl(rep(s, N)))
      res$by_state <- lapply(stats::setNames(nm = all_names), function(nm) {
        matrix(vapply(by, function(m) m[, nm], numeric(N)), nrow = N)
      })
    }
    if (return_Q) {
      res$A_mat <- at_risk * (Y_next + delta * E_mat)
      res$W <- at_risk * cw
    }
    res
  }

  all_rows <- seq_len(N)
  rec <- q_recursion(all_rows, id_len)
  out <- list(Q = rec$Q_mat[cbind(all_rows, s_vec)])
  if (return_Q && !get_years_lost) {
    out$Q_mat <- rec$Q_mat
  }

  if (!is.null(derivative_of)) {
    if (get_years_lost) {
      stop("The analytic derivative is not available for years lost.", call. = FALSE)
    }
    jz <- match(derivative_of, state_processes)
    if (is.na(jz) || !(jz %in% jump_procs)) {
      stop(
        "The analytic derivative needs the number of events of ",
        derivative_of,
        " in the state space and its hazards.",
        call. = FALSE
      )
    }
    out$dQ <- d_recursion(all_rows, id_len, rec$Q_mat, jz)[cbind(all_rows, s_vec)]
  }

  if (compute_clever) {
    clever_obs <- clever_fun(rec, all_rows, s_vec)
    for (nm in all_names) {
      out[[paste0("clever.Q.", nm, "0")]] <- clever_obs$clever0
      out[[paste0("clever.Q.", nm, "1")]] <- clever_obs$clever1[, nm]
      out[[paste0("clever.Q.", nm)]] <- clever_obs$clever1[, nm] -
        clever_obs$clever0
    }
    if (clever_by_state && !get_years_lost) {
      out$by_state <- lapply(stats::setNames(nm = all_names), function(nm) {
        matrix(0, nrow = N, ncol = S)
      })
      for (s in seq_len(S)) {
        cl <- clever_fun(rec, all_rows, rep(s, N))
        for (nm in all_names) {
          out$by_state[[nm]][, s] <- cl$clever1[, nm] - cl$clever0
        }
      }
    }
  }

  if (get_years_lost && years_lost_block_size == 1 &&
      !isTRUE(getOption("MultiStateTMLE.years_lost_blocks", FALSE))) {
    out <- c(out[names(out) != "Q"], years_lost_recursion())
  } else if (get_years_lost) {
    out <- c(
      out[names(out) != "Q"],
      .years_lost_columns(
        dt,
        rec_fun = q_recursion,
        clever_fun = clever_fun,
        s_vec = s_vec,
        S = S,
        all_names = all_names,
        id_start = id_start,
        id_len = id_len,
        block_size = years_lost_block_size,
        tau = years_lost_tau,
        clever_by_state = clever_by_state,
        return_A = return_Q
      )
    )
  }

  out
}

# The integral of the risk up to `tau` (by default the last time of each
# id) for .q_clever_columns(): `Q`, the integral per id repeated over its
# rows, its clever covariates `clever.Q.years.lost.<name>`, and with
# `clever_by_state`, those in each state as `by_state` (see
# .q_clever_columns()).
#
# The risk is a step function of time, constant from each time of dt to the
# next (or to tau), so its integral weights the risk at each time by the
# length of the interval that follows it. Each id's rows are cut into blocks
# of `block_size` rows, and the risk at all times of a block is
# approximated by the risk at the middle row of the block, from a
# recursion up to that row.
.years_lost_columns <- function(
  dt,
  rec_fun,
  clever_fun,
  s_vec,
  S,
  all_names,
  id_start,
  id_len,
  block_size,
  tau,
  clever_by_state,
  return_A = FALSE
) {
  N <- nrow(dt)
  n_ids <- length(id_len)
  id_of_row <- rep(seq_len(n_ids), id_len)
  pos <- sequence(id_len)

  # The blocks of each distinct number of rows: their first and middle rows.
  blocks <- lapply(
    stats::setNames(nm = unique(id_len)),
    function(Tn) {
      starts <- unique(c(seq(1L, Tn, by = block_size), Tn))
      ends <- pmin(starts + block_size - 1L, Tn)
      list(starts = starts, mid = floor((starts + ends) / 2))
    }
  )
  id_blocks <- blocks[as.character(id_len)]
  n_blocks <- vapply(id_blocks, function(b) length(b$starts), integer(1))
  block_of <- unlist(lapply(seq_len(n_ids), function(i) {
    findInterval(seq_len(id_len[i]), id_blocks[[i]]$starts)
  }))

  # Length of the interval after each row, and its sum over the rest of
  # the row's block.
  times <- dt[["time"]]
  id_end <- id_start + id_len - 1L
  if (is.null(tau)) {
    tau <- times[id_end]
  }
  dt_vec <- c(times[-1L], NA) - times
  dt_vec[id_end] <- tau - times[id_end]
  rest_of_block <- stats::ave(
    dt_vec,
    id_of_row,
    block_of,
    FUN = function(x) rev(cumsum(rev(x)))
  )

  at_risk <- dt[["at.risk"]]
  Q_years_lost <- numeric(n_ids)
  clever <- matrix(
    0,
    nrow = N,
    ncol = length(all_names),
    dimnames = list(NULL, all_names)
  )
  if (clever_by_state) {
    clever_list <- lapply(seq_len(S), function(s) clever)
  }
  # With return_A (lazy targeting steps): the weighted sum over the blocks
  # of Q in each state at the next row, and the sum of the weights, from
  # which the clever covariate in every state follows (see lazy_steps in
  # .q_clever_columns()).
  if (return_A) {
    A_mat <- matrix(0, nrow = N, ncol = S)
    W_sum <- numeric(N)
  }

  for (b in seq_len(max(n_blocks))) {
    ids_b <- which(n_blocks >= b)
    start_b <- vapply(id_blocks[ids_b], function(x) x$starts[b], numeric(1))
    mid_b <- vapply(id_blocks[ids_b], function(x) x$mid[b], numeric(1))
    rows <- rep(id_start[ids_b], mid_b) - 1L + sequence(mid_b)
    rec <- rec_fun(rows, mid_b)

    # The risk at the first row of each id, weighted by its block's length.
    first <- c(1L, cumsum(mid_b)[-length(mid_b)] + 1L)
    Q_years_lost[ids_b] <- Q_years_lost[ids_b] +
      rest_of_block[id_start[ids_b] + start_b - 1L] *
        rec$Q_mat[cbind(first, s_vec[rows[first]])]

    # A row before the block counts the whole block, and a row in it the
    # rest of the block from it on.
    weight <- at_risk[rows] *
      rest_of_block[rows - pos[rows] + pmax(pos[rows], rep(start_b, mid_b))]

    cl <- clever_fun(rec, rows, s_vec[rows])
    clever[rows, ] <- clever[rows, ] + weight * (cl$clever1 - cl$clever0)
    if (return_A) {
      A_mat[rows, ] <- A_mat[rows, ] + weight * rec$Q_mat[rec$nxt, , drop = FALSE]
      W_sum[rows] <- W_sum[rows] + weight
    }
    if (clever_by_state) {
      for (s in seq_len(S)) {
        cl <- clever_fun(rec, rows, rep(s, length(rows)))
        clever_list[[s]][rows, ] <- clever_list[[s]][rows, ] +
          weight * (cl$clever1 - cl$clever0)
      }
    }
  }

  out <- list(Q = Q_years_lost[id_of_row])
  for (nm in all_names) {
    out[[paste0("clever.Q.years.lost.", nm)]] <- clever[, nm]
  }
  if (clever_by_state) {
    out$by_state <- lapply(stats::setNames(nm = all_names), function(nm) {
      matrix(vapply(clever_list, function(cl) cl[, nm], numeric(N)), nrow = N)
    })
  }
  if (return_A) {
    out$A_mat <- A_mat
    out$W <- W_sum
  }
  out
}
