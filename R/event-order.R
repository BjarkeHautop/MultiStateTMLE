#' Order events that happen at the same time
#'
#' Describes how [fit_initial()] orders the events of one individual that
#' happen at the same time, such as a covariate measured at a visit and a
#' treatment started at the same visit, and optionally the grid of cells
#' (such as days) event times are rounded to. Pass it to [fit_initial()] in
#' `event_order`.
#'
#' The hazards and the backward recursion of [tmle_estimate()] assume that
#' an individual has at most one event at a time. Within a cell, `...` gives
#' the order: the events of the first block come first, then those of the
#' second, and so on. An event of a later block thus sees the state after
#' the events of the earlier blocks of the same cell: a treatment started
#' at the visit where loss of control is recorded is started in poor
#' control. The order applies to all individuals, so it is part of the
#' model, as the order of covariates, treatment and outcome within an
#' interval is in discrete time.
#'
#' The events of block `k` of `K` in a cell ending at time `t` are placed at
#' `t - (K - k) / K * width`, with `width` the cell width. With `unit`, the
#' cells are `((d - 1) * unit, d * unit]`, and each event time is first
#' rounded up to the end of its cell. Without it, each distinct event time
#' is a cell, of width half the smallest gap between distinct times, so the
#' order of distinct times is kept and only events at the same time are
#' separated. Two events of the same block in the same cell of one
#' individual keep their order in `data`. Events after an individual's first
#' terminal event or censoring, in the new order, are dropped, such as a
#' treatment started on the day of death when death comes first.
#'
#' With `unit`, the time horizon `tau` of [fit_initial()] is also a cell
#' boundary: the cell containing `tau` is split there, so that rounding
#' never moves an event from after `tau` to before it, or the reverse.
#'
#' @param ... The blocks, in order: character vectors of process names. Each
#'   process of `models` in [fit_initial()] must be in exactly one block,
#'   except the censoring process, which is placed last if not given.
#' @param unit Optional positive number: the width of the cells, in the time
#'   unit of `data`, such as `1 / 365.25` for days when time is in years.
#'
#' @return An object of class `event_order`.
#'
#' @examples
#' # Within a day: a covariate change first, then death, then the start or
#' # stop of treatment, then censoring (placed last by default):
#' event_order("poor_control", "death", c("start", "stop"), unit = 1 / 365.25)
#'
#' # Without rounding: only events at exactly the same time are ordered.
#' event_order("illness", "death")
#' @export
event_order <- function(..., unit = NULL) {
  blocks <- list(...)
  if (length(blocks) == 0) {
    stop("event_order() needs at least one block of processes.", call. = FALSE)
  }
  for (block in blocks) {
    checkmate::assert_character(
      block,
      min.len = 1,
      any.missing = FALSE,
      .var.name = "each block of event_order()"
    )
  }
  procs <- unlist(blocks, use.names = FALSE)
  if (anyDuplicated(procs)) {
    stop(
      "A process can be in one block only, but ",
      paste(unique(procs[duplicated(procs)]), collapse = ", "),
      " is in several.",
      call. = FALSE
    )
  }
  checkmate::assert_number(
    unit,
    lower = .Machine$double.eps,
    finite = TRUE,
    null.ok = TRUE
  )
  structure(list(blocks = blocks, unit = unit), class = "event_order")
}

#' @export
print.event_order <- function(x, ...) {
  cat(
    "Order of events at the same time",
    if (!is.null(x$unit)) paste0(" (cells of width ", format(x$unit), ")"),
    ":\n",
    sep = ""
  )
  for (k in seq_along(x$blocks)) {
    cat("  ", k, ". ", paste(x$blocks[[k]], collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

# The pairs of processes that occur at the same time within an individual
# in `dt` (columns id, time, event; times as given), as a data.table with
# columns first, second (in the order of the rows of `dt`) and N.
.tied_pairs <- function(dt) {
  x <- as.data.table(dt)[, list(id, time, event = as.character(event))]
  x[, row := seq_len(.N)]
  x[, n.at := .N, by = c("id", "time")]
  tied <- x[n.at > 1]
  if (nrow(tied) == 0) {
    return(data.table(first = character(), second = character(), N = integer()))
  }
  pairs <- tied[,
    {
      e <- event[order(row)]
      p <- utils::combn(length(e), 2)
      list(first = e[p[1, ]], second = e[p[2, ]])
    },
    by = c("id", "time")
  ]
  pairs[, list(N = .N), by = c("first", "second")]
}

# The processes that never occur before the last time of an individual in
# `dt` (columns id, time, event): the terminal processes, as in
# .process_types().
.terminal_processes <- function(dt) {
  x <- as.data.table(dt)[, list(id, time, event = as.character(event))]
  x[, before.end := time < max(time), by = "id"]
  setdiff(unique(x$event), unique(x[before.end == TRUE, event]))
}

# Apply event order `order` to `data` (a data.frame with id, time, event).
# `processes` are the names of the modelled processes, `censoring` the
# censoring process, `tau` (optional) the time horizon, which is made a cell
# boundary. Returns list(data, ties): `data` with the new times
# and without the dropped events, in the order of id and time, and `ties`,
# list(pairs, reordered, dropped): the pairs of processes in one cell of one
# individual (in the order of `data`), and the events dropped, by process.
.apply_event_order <- function(data, order, processes, censoring, tau = NULL) {
  blocks <- order$blocks
  procs <- unlist(blocks, use.names = FALSE)
  unknown <- setdiff(procs, processes)
  if (length(unknown) > 0) {
    stop(
      "event_order names processes without a model in `models`: ",
      paste(unknown, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!censoring %in% procs) {
    blocks <- c(blocks, list(censoring))
    procs <- c(procs, censoring)
  }
  missing <- setdiff(processes, procs)
  if (length(missing) > 0) {
    stop(
      "event_order must place every process in a block, but ",
      paste(missing, collapse = ", "),
      " is in none.",
      call. = FALSE
    )
  }
  K <- length(blocks)
  block.of <- stats::setNames(rep(seq_len(K), lengths(blocks)), procs)

  x <- as.data.table(data)
  x[, .event.chr := as.character(event)]
  x[, .row := seq_len(.N)]
  terminal <- .terminal_processes(x[, list(id, time, event = .event.chr)])

  # The cells: the end of each event's cell, and the cell width.
  if (!is.null(order$unit)) {
    unit <- order$unit
    x[, .cell := pmax(1, ceiling(time / unit - 1e-9)) * unit]
    x[, .width := unit]
    # tau is a cell boundary: the cell containing it is split there, so no
    # event crosses tau.
    if (!is.null(tau)) {
      split <- x$.cell - unit < tau & x$.cell > tau
      before <- split & x$time <= tau
      after <- split & x$time > tau
      x[before, `:=`(.width = tau - (.cell - unit), .cell = tau)]
      x[after, .width := .cell - tau]
    }
  } else {
    x[, .cell := time]
    gaps <- diff(sort(unique(c(0, x$time))))
    x[, .width := if (length(gaps) > 0) min(gaps[gaps > 0]) / 2 else 1]
  }

  # The pairs of processes in one cell of one individual.
  pairs <- .tied_pairs(x[, list(id, time = .cell, event = .event.chr)])
  if (nrow(pairs) > 0) {
    pairs[,
      reordered := block.of[first] > block.of[second]
    ]
  } else {
    pairs[, reordered := logical()]
  }

  # Block k of K in the cell ending at t at t - (K - k) / K * width; within
  # a block, the order of the rows of data, at sub-times between.
  x[, .block := block.of[.event.chr]]
  setorderv(x, c("id", ".cell", ".block", ".row"))
  x[, `:=`(.r = seq_len(.N), .R = .N), by = c("id", ".cell", ".block")]
  x[, time := .cell - (K - .block + 1 - .r / .R) / K * .width]

  # Drop everything after the first terminal or censoring event.
  setorderv(x, c("id", "time"))
  x[, .end := .event.chr %in% c(terminal, censoring)]
  x[, .after := cumsum(shift(.end, fill = FALSE)) > 0, by = "id"]
  dropped <- x[.after == TRUE, list(N = .N), by = list(event = .event.chr)]
  x <- x[.after == FALSE]

  x[, c(".event.chr", ".row", ".cell", ".width", ".block", ".r", ".R", ".end", ".after") := NULL]
  list(
    data = as.data.frame(x),
    ties = list(pairs = pairs[], dropped = dropped[])
  )
}

# The error for data with events at the same time and no event_order.
.ties_error <- function(pairs) {
  shown <- utils::head(pairs[order(-N)], 5)
  stop(
    "data has events of one individual at the same time, which the ",
    "hazards and the recursion can't order:\n",
    paste0(
      "  ",
      shown$first,
      " and ",
      shown$second,
      ": ",
      shown$N,
      " time",
      ifelse(shown$N > 1, "s", ""),
      collapse = "\n"
    ),
    if (nrow(pairs) > 5) paste0("\n  (", nrow(pairs) - 5, " more pairs)"),
    "\nGive their order in `event_order`, e.g. event_order(\"",
    shown$first[1],
    "\", \"",
    shown$second[1],
    "\") if ",
    shown$first[1],
    " comes first; see ?event_order.",
    call. = FALSE
  )
}
