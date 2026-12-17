# The hazards of one process in every state, stored by their distinct
# columns: a process's hazard depends on the state only through the state
# variables its model uses and whether it is at risk there, so most states
# share a column. `mat` holds the distinct columns (a row per row of
# tmp_long), `col` the column of `mat` of each state (in the order of the
# states). It behaves as the rows x states matrix it stands for where the
# package reads it: dim(), x[i, j] (a plain matrix or vector), and
# arithmetic or assignment, which give the full matrix.
.state_hazard <- function(mat, col) {
  structure(list(mat = mat, col = as.integer(col)), class = "state_hazard")
}

# The full rows x states matrix.
.expand_hazard <- function(x) {
  if (inherits(x, "state_hazard")) x$mat[, x$col, drop = FALSE] else x
}

#' @export
dim.state_hazard <- function(x) {
  c(nrow(x$mat), length(x$col))
}

#' @export
`[.state_hazard` <- function(x, i, j, ..., drop = TRUE) {
  cols <- if (missing(j)) x$col else x$col[j]
  if (missing(i)) {
    x$mat[, cols, drop = drop]
  } else {
    x$mat[i, cols, drop = drop]
  }
}

#' @export
`[<-.state_hazard` <- function(x, i, j, value) {
  m <- .expand_hazard(x)
  if (missing(i) && missing(j)) {
    m[] <- value
  } else if (missing(i)) {
    m[, j] <- value
  } else if (missing(j)) {
    m[i, ] <- value
  } else {
    m[i, j] <- value
  }
  m
}

#' @export
Ops.state_hazard <- function(e1, e2) {
  e1 <- .expand_hazard(e1)
  if (missing(e2)) {
    return(get(.Generic)(e1))
  }
  get(.Generic)(e1, .expand_hazard(e2))
}

#' @export
as.matrix.state_hazard <- function(x, ...) {
  .expand_hazard(x)
}

# The largest value in each state (column), from the distinct columns.
.column_max <- function(h) {
  if (inherits(h, "state_hazard")) {
    m <- h$mat
    mx <- vapply(seq_len(ncol(m)), function(j) max(m[, j]), numeric(1))
    return(mx[h$col])
  }
  vapply(seq_len(ncol(h)), function(j) max(h[, j]), numeric(1))
}

# The state variables (of `state.vars`) that the predictions of `fit`
# depend on: the variables of its terms. NULL (all of them) if the terms
# can't be read.
.model_state_vars <- function(fit, state.vars) {
  if (inherits(fit, "hal_fit")) {
    return(.hal_state_vars(fit, state.vars))
  }
  vars <- tryCatch(
    all.vars(stats::delete.response(stats::terms(fit))),
    error = function(e) NULL
  )
  if (is.null(vars)) {
    return(state.vars)
  }
  intersect(state.vars, vars)
}
