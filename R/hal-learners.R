#' Learners for a library of HAL and Poisson GLM hazard models
#'
#' Helpers that build the entries of `hal_control$library` (see
#' [fit_initial()]): each returns the list of settings of one learner. In a
#' library the learner with the smallest cross-validated Poisson loss
#' (over individuals) is chosen for each process with `fit = "hal"`. The
#' learners span the range from a Poisson GLM to the full HAL, on the same
#' piecewise constant intensity in time:
#'
#' * `glm_learner()`: an unpenalized Poisson regression. Baseline
#'   covariates enter as linear terms (`linear`) or as natural cubic splines
#'   with few degrees of freedom (`spline`); products only as given in
#'   `interactions`; event times (`event_time()` terms) as indicators at
#'   `cut_tk` knots, counts of processes as indicators I(N >= k).
#' * `hal_learner()`: the lasso-penalized HAL. Baseline covariates as
#'   zero-order indicators (the default), first-order splines
#'   (`first_order`), linear terms or natural cubic splines; products with
#'   time (`two_way = "time"`, the default), all pairs (`"all"`), given
#'   pairs, or none; main effects in `npenalize` left unpenalized.
#'
#' Both take any further setting of `hal_control` in `...` (such as
#' `cut_one_way`, `cut_time`, `max_count` or `terms`). A variant's `cut_tk`
#' may differ from the others': the event-time knots are made at the
#' largest `cut_tk` in the library, and a learner with a smaller one uses
#' those nearest the quantiles that its own `cut_tk` would give. Natural cubic splines and linear terms are
#' for baseline covariates only; they do not enter products.
#'
#' @param linear Baseline covariates as linear terms.
#' @param spline Natural cubic splines of baseline covariates: a named list
#'   or vector of degrees of freedom, e.g. `list(age = 3)` (df 1 is linear).
#'   Without a penalty, keep the degrees of freedom small (3 or 4): an
#'   unpenalized spline with many knots overfits.
#' @param interactions Products of the basis functions: `NULL` (none), a
#'   list of pairs of variable names such as `list(c("A", "time"))`, or
#'   `"time"` or `"all"` as `two_way` of [fit_initial()].
#' @param first_order Baseline covariates as first-order splines (x and
#'   (x - k)+ at `cut_one_way` knots).
#' @param npenalize Variables whose main effects are not penalized (for
#'   `hal_learner()`; the counts of processes, the event times or baseline
#'   covariates).
#' @param two_way Products, as `interactions`.
#' @param cut_tk Number of knots of each event time, or `NULL` for the
#'   setting of `hal_control`.
#' @param ... Further settings of `hal_control`.
#'
#' @return A named list of settings, for `hal_control$library`.
#' @examples
#' library <- list(
#'   glm.linear = glm_learner(linear = "biomarker"),
#'   glm.spline = glm_learner(spline = list(biomarker = 3)),
#'   hal.fo     = hal_learner(first_order = "biomarker", npenalize = "illness"),
#'   hal.all    = hal_learner(first_order = "biomarker", two_way = "all")
#' )
#' fit <- fit_initial(
#'   illness_death,
#'   models = list(
#'     hazard_model(illness ~ biomarker + treatment, limit = 1, fit = "hal"),
#'     hazard_model(death ~ biomarker + treatment + illness, fit = "hal"),
#'     censoring ~ biomarker
#'   ),
#'   tau = 1,
#'   hal_control = list(library = library, seed = 1)
#' )
#' fit$hal_fits
#' @name hal-learners
NULL

#' @rdname hal-learners
#' @export
glm_learner <- function(linear = NULL, spline = NULL, interactions = NULL,
                        first_order = NULL, cut_tk = NULL, ...) {
  out <- .hal_learner_settings(
    list(penalty = "none", linear = linear, spline = spline,
         first_order = first_order, cut_tk = cut_tk),
    list(...)
  )
  # two_way = NULL (no products) must stay in the list: in modifyList() a
  # missing entry would keep the default ("time").
  out["two_way"] <- list(interactions)
  out
}

#' @rdname hal-learners
#' @export
hal_learner <- function(first_order = NULL, linear = NULL, spline = NULL,
                        npenalize = NULL, two_way = "time", cut_tk = NULL, ...) {
  out <- .hal_learner_settings(
    list(penalty = "lasso", first_order = first_order, linear = linear, spline = spline,
         npenalize_vars = npenalize, cut_tk = cut_tk),
    list(...)
  )
  out["two_way"] <- list(two_way)
  out
}

# The settings of a learner: the given ones (NULL entries left out, so that
# the defaults of hal_control apply), then `extra`; all must be known
# settings of a library variant.
.hal_learner_settings <- function(given, extra) {
  given <- given[!vapply(given, is.null, logical(1))]
  if (!is.null(given$spline)) {
    given$spline <- as.list(given$spline)
    if (is.null(names(given$spline)) || any(names(given$spline) == "")) {
      stop("`spline` must be named by the covariates, e.g. list(age = 3).", call. = FALSE)
    }
  }
  if (length(extra) > 0 && (is.null(names(extra)) || any(names(extra) == ""))) {
    stop("Further settings in `...` must be named.", call. = FALSE)
  }
  allowed <- setdiff(names(.hal_control_defaults), c("library", "v_folds",
    "event_dependent_cv", "reduce_seed_dependence", "seed"))
  unknown <- setdiff(names(extra), allowed)
  if (length(unknown) > 0) {
    stop("Unknown setting(s) for a learner: ", paste(unknown, collapse = ", "),
         ". Settings such as seed and v_folds belong to hal_control itself.", call. = FALSE)
  }
  utils::modifyList(given, extra, keep.null = TRUE)
}
