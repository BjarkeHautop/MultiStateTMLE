#' Derived state variables: order of events, events while on treatment,
#' counts since an event
#'
#' Ready-made [state_variable()]s for which of several processes had an event
#' first (`first_event()`, `first_is()`), whether an event happened while on
#' treatment (`while_on()`), and the number of events since another event
#' (`count_since()`). They change only at events, so they enter the state space like any
#' state variable: no extra intensities are needed, and a state in which
#' several of the processes have had an event is split only by which came
#' first.
#'
#' `first_event()` is one variable for the first of the processes in `...`:
#' 0 before any of them has had an event, and k once the kth of them has had
#' the first event. Later events of any of them leave it unchanged.
#'
#' `first_is()` is an indicator for `process` being the first of `among`: 0
#' before any of them has had an event, 1 if `process` had the first event,
#' and -1 if another of `among` did. `first_is(x, among)` for each `x` of
#' `among` carries the same information as `first_event()` of `among`, as
#' one variable per process.
#'
#' Pass them to [fit_initial()] in `state_variables`, named, and use the names
#' in the model formulas, for example `I(first == 2)` or `I(A_first == 1)`.
#' For HAL, whose knots of a state variable are at its values, the levels
#' enter as indicators of the variable at or above each value.
#'
#' As for any state variable, [fit_initial()] stops if a value a variable
#' can be set to never occurs in the data up to `tau` (for example if one
#' of the processes is never the first): leave that process out of the
#' variable.
#'
#' @param ... The names of the processes, as strings (at least two,
#'   distinct). They must have models in [fit_initial()]; the censoring
#'   process can't be one of them.
#' @param process The name of the process the indicator is for.
#' @param among The names of the processes it is compared with, `process`
#'   among them (at least two, distinct).
#'
#' @return A [state_variable()].
#'
#' @examples
#' # Which of A and L came first: 0 neither yet, 1 A, 2 L
#' first_event("A", "L")
#'
#' # Whether A came before L: 0 neither yet, 1 A first, -1 L first
#' first_is("A", among = c("A", "L"))
#'
#' # In fit_initial():
#' # fit_initial(data, models = list(
#' #     death ~ L0 + A + L + I(first == 1), ...),
#' #   state_variables = list(first = first_event("A", "L")), ...)
#' `while_on()` tracks a treatment (on after an event of `on`, off after an
#' event of `off`) and whether `process` has had an event while on it, in
#' one variable: on + 2 * flag, that is 0 off and no such event yet, 1 on and
#' none yet, 2 off after one, 3 on after one. In the formulas, `I(v >= 2)` is
#' "had an event of `process` while on" and `I(v %% 2 == 1)` "on now". An
#' event of `process` while off leaves it unchanged. `start` is the
#' treatment at entry: 0, 1 or a one-sided formula of baseline covariates
#' giving 0/1 (such as `~ A0`).
#'
#' `count_since()` counts the events of `process` since the last event of
#' `reset` (any of them), up to `cap`; before the first event of `reset` it
#' counts from the start of follow-up. It is 0 right after an event of
#' `reset`.
#'
#' In the state space, `first_event()` splits only the states in which
#' several of its processes have had an event (by which came first),
#' `while_on()` adds the flag to the states after an event while on (at most
#' doubling them), and `count_since()` adds up to `cap` + 1 values to the
#' states after an event of `reset` (before it, it is the count of `process`
#' up to `cap`).
#'
#' @param on,off For `while_on()`: the processes whose events start and stop
#'   the treatment (distinct, and not `process`).
#' @param start For `while_on()`: the treatment at entry (0, 1 or a formula).
#' @param reset For `count_since()`: the processes whose events set the count
#'   to 0 (not `process`).
#' @param cap For `count_since()`: the largest value (a positive whole
#'   number; small values keep the state space small).
#' @examples
#' # An event of L while on A (started by A, stopped by M)
#' while_on("L", on = "A", off = "M")
#'
#' # Events of L since the last A, up to 2
#' count_since("L", reset = "A", cap = 2)
#' @name first_event
NULL

#' @rdname first_event
#' @export
first_event <- function(...) {
  processes <- .first_event_processes(c(...), "first_event()")
  rules <- lapply(seq_along(processes), function(k) .first_rule(k))
  names(rules) <- processes
  do.call(state_variable, c(list(start = 0), rules))
}

#' @rdname first_event
#' @export
first_is <- function(process, among) {
  checkmate::assert_string(process, min.chars = 1)
  among <- .first_event_processes(among, "first_is()")
  if (!process %in% among) {
    stop(
      "first_is(): `process` (", process, ") must be one of `among`.",
      call. = FALSE
    )
  }
  rules <- lapply(among, function(p) .first_rule(if (p == process) 1 else -1))
  names(rules) <- among
  do.call(state_variable, c(list(start = 0), rules))
}

# The process names for first_event() and first_is(): at least two distinct
# non-empty strings.
.first_event_processes <- function(processes, what) {
  if (
    !is.character(processes) ||
      length(processes) < 2 ||
      anyNA(processes) ||
      any(processes == "")
  ) {
    stop(what, " needs the names of at least two processes, as strings.", call. = FALSE)
  }
  if (anyDuplicated(processes)) {
    stop(
      what, " has ", paste(unique(processes[duplicated(processes)]), collapse = ", "),
      " more than once.",
      call. = FALSE
    )
  }
  processes
}

# The rule that sets a variable still at 0 to `value` and leaves it
# unchanged otherwise, with `value` written into it (so that it prints).
.first_rule <- function(value) {
  value <- as.numeric(value)
  rule <- eval(bquote(function(s) ifelse(s == 0, .(value), s)), baseenv())
  rule
}

#' @rdname first_event
#' @export
while_on <- function(process, on, off, start = 0) {
  checkmate::assert_string(process, min.chars = 1)
  on <- .derived_processes(on, "while_on(): `on`")
  off <- .derived_processes(off, "while_on(): `off`")
  if (length(intersect(on, off)) > 0 || process %in% c(on, off)) {
    stop(
      "while_on(): `process`, `on` and `off` must be different processes.",
      call. = FALSE
    )
  }
  if (is.numeric(start) && !(length(start) == 1 && start %in% c(0, 1))) {
    stop("while_on(): `start` must be 0, 1 or a one-sided formula.", call. = FALSE)
  }
  rule.on <- function(s) ifelse(s %% 2 == 0, s + 1, s)
  rule.off <- function(s) ifelse(s %% 2 == 1, s - 1, s)
  rule.event <- function(s) ifelse(s %% 2 == 1, 3, s)
  rules <- c(
    stats::setNames(rep(list(.plain_rule(rule.on)), length(on)), on),
    stats::setNames(rep(list(.plain_rule(rule.off)), length(off)), off),
    stats::setNames(list(.plain_rule(rule.event)), process)
  )
  do.call(state_variable, c(list(start = start), rules))
}

#' @rdname first_event
#' @export
count_since <- function(process, reset, cap = 1) {
  checkmate::assert_string(process, min.chars = 1)
  reset <- .derived_processes(reset, "count_since(): `reset`")
  if (process %in% reset) {
    stop("count_since(): `process` can't be one of `reset`.", call. = FALSE)
  }
  checkmate::assert_count(cap, positive = TRUE)
  rules <- c(
    stats::setNames(list(eval(bquote(function(s) pmin(s + 1, .(cap))), baseenv())), process),
    stats::setNames(rep(list(0), length(reset)), reset)
  )
  do.call(state_variable, c(list(start = 0), rules))
}

# One or more distinct non-empty process names.
.derived_processes <- function(processes, what) {
  if (!is.character(processes) || length(processes) < 1 || anyNA(processes) ||
      any(processes == "") || anyDuplicated(processes)) {
    stop(what, " must be distinct process names, as strings.", call. = FALSE)
  }
  processes
}

# A rule function with the base environment (nothing captured), so that it
# prints as written.
.plain_rule <- function(rule) {
  environment(rule) <- baseenv()
  rule
}
