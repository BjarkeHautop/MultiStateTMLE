#' A ready-made library of HAL and Poisson GLM learners
#'
#' Returns a `library` for `hal_control` in [fit_initial()] at one of a few
#' levels of flexibility and cost, so that cross-validation chooses, for
#' each process with `fit = "hal"`, between a cheap parametric fit and more
#' flexible HAL fits. All variants are fitted on the same folds; their cost
#' is mostly the penalized regression, so a library of `k` variants costs
#' about `k` times the regression part of one fit, with the memory of the
#' largest variant (they are fitted one after the other).
#'
#' The variants:
#' * `glm`: an unpenalized Poisson regression ([glm_learner()]): counts and
#'   event times as indicators, continuous baseline covariates as
#'   first-order splines with `cut_one_way = 3` knots, no products, a
#'   piecewise constant baseline intensity with at most `cut_time = 10` time
#'   knots. The analogue of a Cox model with main terms.
#' * `hal`: the default HAL ([hal_learner()]): main terms and products of
#'   time with each variable.
#' * `hal.tw10`: as `hal`, with 10 knots per variable in the products.
#' * `hal.all`: all two-way products, 5 knots each, not screened.
#' * `hal.fine`: all two-way products with 20 knots each, screened (products
#'   only of the knots a first fit with main terms selects), and 20 knots for
#'   the times of earlier events (`event_time()` terms).
#'
#' The levels:
#' * `"glm"`: `glm` only;
#' * `"cheap"`: `glm`, `hal`;
#' * `"medium"`: `glm`, `hal`, `hal.fine`;
#' * `"rich"`: `glm`, `hal`, `hal.tw10`, `hal.all`, `hal.fine`.
#'
#' @param level One of `"cheap"` (the default), `"medium"`, `"rich"` or
#'   `"glm"`.
#' @param glm Whether to include the `glm` variant (for the levels other than
#'   `"glm"`).
#' @param reduced Optional `terms` setting (see [fit_initial()]): a smaller
#'   set of the terms of the models, as a one-sided formula or a list of them
#'   by process. Each variant is then also included with only these terms,
#'   named `<variant>.reduced`, so that cross-validation also chooses whether
#'   the other terms are used, such as a derived state variable
#'   ([first_event()]) or the time of an earlier event.
#' @param ... Further settings of `hal_control` for every variant, such as
#'   `cut_time` or `max_count`; they replace the settings of the variants
#'   above.
#'
#' @return A named list of learners, for `hal_control$library`.
#' @seealso [hal_learner()], [glm_learner()]
#' @examples
#' names(hal_library("medium"))
#' fit <- fit_initial(
#'   illness_death,
#'   models = list(
#'     hazard_model(illness ~ biomarker + treatment, limit = 1, fit = "hal"),
#'     hazard_model(death ~ biomarker + treatment + illness, fit = "hal"),
#'     censoring ~ biomarker
#'   ),
#'   tau = 1,
#'   hal_control = list(library = hal_library("cheap"), seed = 1, v_folds = 3)
#' )
#' fit$hal_fits$death$variant
#' @export
hal_library <- function(level = c("cheap", "medium", "rich", "glm"), glm = TRUE,
                        reduced = NULL, ...) {
  level <- match.arg(level)
  checkmate::assert_flag(glm)
  extra <- list(...)
  if (length(extra) > 0 && (is.null(names(extra)) || any(names(extra) == ""))) {
    stop("Further settings in `...` must be named.", call. = FALSE)
  }
  if (!is.null(reduced) && !inherits(reduced, "formula") && !is.list(reduced)) {
    stop("`reduced` must be a one-sided formula or a list of them by process.", call. = FALSE)
  }
  specs <- list(
    glm = list(fun = glm_learner, args = list(cut_one_way = 3, cut_time = 10)),
    hal = list(fun = hal_learner, args = list()),
    hal.tw10 = list(fun = hal_learner, args = list(cut_two_way = 10)),
    hal.all = list(fun = hal_learner, args = list(two_way = "all")),
    hal.fine = list(fun = hal_learner, args = list(two_way = "all", cut_two_way = 20,
                                                   screen_two_way = TRUE, cut_tk = 20))
  )
  members <- switch(level,
    glm = "glm",
    cheap = c("glm", "hal"),
    medium = c("glm", "hal", "hal.fine"),
    rich = c("glm", "hal", "hal.tw10", "hal.all", "hal.fine")
  )
  if (!glm) {
    if (level == "glm") stop("level = \"glm\" needs glm = TRUE.", call. = FALSE)
    members <- setdiff(members, "glm")
  }
  out <- lapply(members, function(m) {
    do.call(specs[[m]]$fun, utils::modifyList(specs[[m]]$args, extra, keep.null = TRUE))
  })
  names(out) <- members
  if (!is.null(reduced)) {
    red <- lapply(out, function(x) {
      x["terms"] <- list(reduced)
      x
    })
    names(red) <- paste0(members, ".reduced")
    out <- c(out, red)
  }
  out
}
