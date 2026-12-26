#' The basis of the HAL fits: knots and columns per variable
#'
#' For each process fitted with `fit = "hal"`, and each variable of its
#' model, the number of knots in the HAL basis, the number of basis columns
#' it enters (main terms and products with another variable) and how many
#' of them have a non-zero coefficient. With it one can check that the
#' basis is what the settings ask for, such as `cut_tk` knots for an event
#' time (`T.<process>`) or `cut_one_way` for a covariate.
#'
#' @param initial_fit An object from [fit_initial()].
#' @return A data.table with columns `process`, `variable`, `knots`,
#'   `main` and `main_nonzero` (main-term columns), `products` and
#'   `products_nonzero` (product columns the variable is part of). Empty if
#'   no process was fitted with HAL.
#' @export
hal_basis_summary <- function(initial_fit) {
  .assert_initial_fit(initial_fit)
  fits <- initial_fit$hal_fits
  if (length(fits) == 0) {
    return(data.table::data.table(
      process = character(), variable = character(), knots = integer(),
      main = integer(), main_nonzero = integer(),
      products = integer(), products_nonzero = integer()
    ))
  }
  data.table::rbindlist(lapply(names(fits), function(p) {
    .hal_basis_summary_one(fits[[p]], p)
  }))
}

.hal_basis_summary_one <- function(fit, process) {
  cols <- fit$columns
  if (is.null(cols) || nrow(cols) == 0) {
    return(NULL)
  }
  nz <- if (length(fit$beta) == nrow(cols)) fit$beta != 0 else rep(NA, nrow(cols))
  vars <- unique(c(names(fit$knots), cols$var1, stats::na.omit(cols$var2)))
  data.table::rbindlist(lapply(vars, function(v) {
    main <- cols$var1 == v & is.na(cols$var2)
    prod <- (cols$var1 == v | (!is.na(cols$var2) & cols$var2 == v)) & !is.na(cols$var2)
    data.table::data.table(
      process = process, variable = v,
      knots = length(fit$knots[[v]]),
      main = sum(main), main_nonzero = sum(nz[main]),
      products = sum(prod), products_nonzero = sum(nz[prod])
    )
  }))
}
