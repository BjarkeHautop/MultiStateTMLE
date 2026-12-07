# Compute Q and clever covariates for one or more ids via a discrete-state
# backward recursion.
#
# `dt` holds the rows of one or more ids, the rows of each id together and
# in time order (an `id` column tells the ids apart; without one, all rows
# are of one id), with hazard columns named `<p_prefix><name>.<s>` for each
# process `<name>` and state index `s` in 1..S. `states` is the product
# state space (one column per stateful process, plus `state`), used to map
# state indices and build successor mappings. Returns `dt` with `Q`, `Q.<s>`
# and `clever.Q.<name>[0|1]` columns added (or `clever.Q.years.lost.<name>`
# when `get_years_lost`, with the integral of the risk taken up to
# `years_lost_tau`, by default the last time of each id).
.compute_q_clever <- function(dt, states, ...) {
  out <- copy(dt)
  cols <- .q_clever_columns(dt, states, ...)
  for (name in names(cols)) {
    set(out, j = name, value = cols[[name]])
  }
  out[]
}

# The columns of dt that .q_clever_columns() reads.
.q_clever_inputs <- function(dt, states, p_prefix = "P.") {
  intersect(
    c(
      "id",
      "time",
      "at.risk",
      "state",
      "state.row.index",
      grep(paste0("^", p_prefix, "[^\\.]+\\.[0-9]+$"), names(dt), value = TRUE),
      grep("^time[.]", names(states), value = TRUE)
    ),
    names(dt)
  )
}

# The columns that .compute_q_clever() adds to `dt`, as a named list.
#
# The recursion runs backwards over the rows of all ids at once: step k
# updates the row k rows before the last of each id that has more than k
# rows.
.q_clever_columns <- function(
  dt,
  states,
  process_types = NULL,
  p_prefix = "P.",
  state_idx_col = "state",
  parameter = "target",
  compute_clever = TRUE,
  get_years_lost = FALSE,
  years_lost_block_size = 10,
  years_lost_tau = NULL,
  clever_by_state = FALSE
) {
  if (is.null(states) || nrow(states) == 0) {
    states <- data.table(state = 1L)
  }
  S <- length(unique(states[[state_idx_col]]))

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

  # state columns (exclude 'at.risk', the state index and successor columns)
  sstates <- names(states)[startsWith(names(states), "s.")]
  state_cols_all <- setdiff(
    names(states),
    c("at.risk", state_idx_col, "target.only.in.state", sstates)
  )
  state_processes <- state_cols_all

  time_var_match <- names(states)[startsWith(names(states), "time.")]

  derived_processes <- state_processes[
    !(state_processes %in% names(process_types))
  ]
  state_processes <- setdiff(state_processes, derived_processes)

  states1 <- unique(states, by = state_idx_col)

  is_target_only_in_state <- "target.only.in.state" %in% names(states)
  if (is_target_only_in_state) {
    target_only_in_state <- states1[["target.only.in.state"]]
  }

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
  # Track which processes actually have columns in 'states'
  stateful_in_states <- intersect(state_processes, state_cols_all)

  # Parse hazard columns in dt
  pcols <- grep(
    paste0("^", p_prefix, "[^\\.]+\\.[0-9]+$"),
    names(dt),
    value = TRUE
  )
  if (length(pcols) == 0L) {
    warning(
      "No hazard columns found with prefix '",
      p_prefix,
      "'. Returning Q=0"
    )
    return(list(Q = rep(0, N)))
  }
  re <- paste0("^", p_prefix, "([^\\.]+)\\.(\\d+)$")
  regs <- regmatches(pcols, regexec(re, pcols))
  found_names <- unique(vapply(regs, `[`, "", 2L))

  # Hazard matrices (N x S), one per process.
  hazard_mats <- lapply(stats::setNames(nm = found_names), function(nm) {
    matrix(0, nrow = N, ncol = S)
  })
  for (r in regs) {
    sidx <- as.integer(r[3])
    if (sidx >= 1L && sidx <= S) {
      hazard_mats[[r[2]]][, sidx] <- as.numeric(dt[[r[1]]])
    }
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

  # ---- successor mappings
  # Stay mapping: maps row -> state index
  gamma_stay_idx <- unique(states[[state_idx_col]])
  # Jump mapping, aligned with state_processes: read from the s.<process>
  # successor columns of states where present, identity otherwise. One
  # column per process, one row per row of states.
  M <- length(state_processes)
  gamma_jump_idx_mat <- matrix(NA_integer_, nrow = nrow(states), ncol = M)
  for (j in seq_len(M)) {
    procj_name <- state_processes[j]
    procj_name_s <- grep(procj_name, sstates, value = TRUE)
    if (procj_name %in% stateful_in_states && length(procj_name_s) > 0) {
      gamma_jump_idx_mat[, j] <- states[[procj_name_s]]
    } else {
      gamma_jump_idx_mat[, j] <- seq_len(S)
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
  target_hazard <- hazard_mats[[target_name]]

  is_recurrent_state_processes <-
    target_recurrent * (state_processes == target_name)

  # States in which a one-jump target has already happened, where Q is 1.
  already_idx <- if (target_one_jump && target_name_in_states) {
    which(as.integer(states1[[target_name]]) >= 1)
  } else {
    integer()
  }

  # Immediate reward of terminal and recurrent targets: the target's hazard,
  # in the states where it counts.
  reward <- function(rows) {
    h <- target_hazard[rows, , drop = FALSE]
    if (is_target_only_in_state) {
      h <- h * rep(target_only_in_state, each = length(rows))
    }
    h
  }

  # ---- backward recursion

  ## Precompute hazard sums
  P_out <- Reduce(
    `+`,
    hazard_mats[c(terminal_names, stateful_names)],
    init = matrix(0, nrow = N, ncol = S)
  )
  P_stay <- 1 - P_out
  rm(P_out)
  jump_procs <- which(state_processes %in% names(hazard_mats))

  s_vec <- as.integer(dt[[state_idx_col]])
  s_vec_row_index <- as.integer(dt[[paste0(state_idx_col, ".row.index")]])

  all_names <- sort(unique(c(state_processes, terminal_names)))

  if (length(time_var_match) > 0) {
    # For each distinct combination of time.* values in dt, the rows of
    # states compatible with it (a matching time, or Inf for "not yet"):
    # one per state.
    state_times <- states[, time_var_match, with = FALSE]
    uniq_time <- unique(dt[, time_var_match, with = FALSE])[, row := 1:.N]
    tt_time <- uniq_time[dt, on = time_var_match][["row"]]

    # In blocks of combinations, to bound the size of the comparisons.
    block <- max(1L, floor(1e7 / nrow(states)))
    rows_by_time <- matrix(NA_integer_, nrow = nrow(uniq_time), ncol = S)
    for (from in seq(1L, nrow(uniq_time), by = block)) {
      tms <- from:min(from + block - 1L, nrow(uniq_time))
      compatible <- Reduce(
        `&`,
        lapply(time_var_match, function(time_var) {
          outer(state_times[[time_var]], uniq_time[[time_var]][tms], "==") |
            is.infinite(state_times[[time_var]])
        })
      )
      rows_by_time[tms, ] <- matrix(
        row(compatible)[compatible],
        ncol = S,
        byrow = TRUE
      )
    }
    # For each process, its successor states (columns) of each state by
    # combination (rows).
    jump_by_time <- lapply(seq_len(M), function(j) {
      matrix(gamma_jump_idx_mat[rows_by_time, j], ncol = S)
    })
  }

  # Q of each state at the rows `rows` (the first rows of some ids, up to
  # the `len` rows of each), as a length(rows) x S matrix, with the next
  # row `nxt` (each row's successor within its id, or itself at the last).
  q_recursion <- function(rows, len) {
    n <- length(rows)
    end <- cumsum(len)

    Q_mat <- matrix(0, nrow = n, ncol = S)
    rows_end <- rows[end]
    if (!is.null(target_hazard)) {
      Q_mat[end, ] <- reward(rows_end)
    }
    Q_mat[end, already_idx] <- 1

    for (k in seq_len(max(len) - 1L)) {
      has <- len > k
      l <- end[has] - k
      g <- rows[l]
      Qn <- Q_mat[l + 1L, , drop = FALSE]

      Qt <- P_stay[g, , drop = FALSE] * Qn[, gamma_stay_idx, drop = FALSE]
      for (j in jump_procs) {
        if (length(time_var_match) > 0L) {
          succ <- jump_by_time[[j]][tt_time[g], , drop = FALSE]
          Qn_jump <- matrix(
            Qn[cbind(rep(seq_along(l), S), as.vector(succ))],
            ncol = S
          )
        } else {
          Qn_jump <- Qn[, gamma_jump_idx_mat[, j], drop = FALSE]
        }
        Qt <- Qt +
          hazard_mats[[state_processes[j]]][g, , drop = FALSE] *
            Qn_jump
      }

      if (target_terminal_or_recurrent && !is.null(target_hazard)) {
        Qt <- Qt + reward(g)
      }
      Qt[, already_idx] <- 1

      Q_mat[l, ] <- Qt
    }

    nxt <- seq_len(n)
    nxt[-end] <- nxt[-end] + 1L
    list(Q_mat = Q_mat, nxt = nxt)
  }

  if (!target_recurrent && target_name_in_states) {
    target_observed_by_state <- as.integer(states1[[target_name]] >= 1)
  } else {
    target_observed_by_state <- integer(S)
  }

  # The clever covariates (Q after a jump of each process, clever1, minus Q
  # without one, clever0) at the rows `rows` of a q_recursion() `rec`, with
  # each row in the state `s`.
  clever_fun <- function(rec, rows, s) {
    Q_mat <- rec$Q_mat
    nxt <- rec$nxt
    n <- length(rows)
    clever0 <- Q_mat[cbind(nxt, gamma_stay_idx[s])]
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
          target_only_in_state[s]
        } else {
          1
        }
      }
    }

    if (M > 0L) {
      succ <- if (length(time_var_match) > 0L) {
        vapply(
          seq_len(M),
          function(j) jump_by_time[[j]][cbind(tt_time[rows], s)],
          integer(n)
        )
      } else {
        gamma_jump_idx_mat[s, , drop = FALSE]
      }
      succ <- matrix(succ, nrow = n, ncol = M)
      # A jump of a recurrent target adds 1, but only in the states where
      # it counts.
      counts_in_state <- if (is_target_only_in_state) {
        target_only_in_state[s]
      } else {
        1
      }
      for (j in seq_len(M)) {
        clever1[, state_processes[j]] <- Q_mat[cbind(nxt, succ[, j])] +
          counts_in_state * is_recurrent_state_processes[j]
      }
    }

    list(clever1 = clever1, clever0 = clever0)
  }

  all_rows <- seq_len(N)
  rec <- q_recursion(all_rows, id_len)
  out <- list(Q = rec$Q_mat[cbind(all_rows, s_vec)])

  if (compute_clever) {
    clever_obs <- clever_fun(rec, all_rows, s_vec)
    if (clever_by_state) {
      clever_s <- lapply(seq_len(S), function(s) {
        clever_fun(rec, all_rows, rep(s, N))
      })
    }
    for (nm in all_names) {
      out[[paste0("clever.Q.", nm, "0")]] <- clever_obs$clever0
      out[[paste0("clever.Q.", nm, "1")]] <- clever_obs$clever1[, nm]
      out[[paste0("clever.Q.", nm)]] <- clever_obs$clever1[, nm] -
        clever_obs$clever0
      if (clever_by_state) {
        for (s in seq_len(S)) {
          out[[paste0("clever.Q.", nm, ".", s)]] <-
            clever_s[[s]]$clever1[, nm] - clever_s[[s]]$clever0
        }
      }
    }
    for (s in seq_len(S)) {
      out[[paste0("Q.", s)]] <- rec$Q_mat[, s]
    }
  }

  if (get_years_lost) {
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
        clever_by_state = clever_by_state
      )
    )
  }

  out
}

# The integral of the risk up to `tau` (by default the last time of each
# id) for .q_clever_columns(): `Q`, the integral per id repeated over its
# rows, and its clever covariates `clever.Q.years.lost.<name>[.<s>]`.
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
  clever_by_state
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
    if (clever_by_state) {
      for (s in seq_len(S)) {
        out[[paste0("clever.Q.years.lost.", nm, ".", s)]] <-
          clever_list[[s]][, nm]
      }
    }
  }
  out
}
