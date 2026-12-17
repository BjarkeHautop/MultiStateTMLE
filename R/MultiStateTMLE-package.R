#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @import data.table
#' @importFrom Matrix Matrix
#' @importFrom nleqslv nleqslv
#' @importFrom parallel detectCores
#' @importFrom stats as.formula binomial coef confint formula glm lm median
#'   model.matrix predict quantile sd setNames
#' @importFrom survival basehaz coxph coxph.control Surv
#' @importFrom utils combn
## usethis namespace: end
NULL

# Column names used via data.table's non-standard evaluation (e.g. `dt[, .(x)]`),
# and fit.hal(), which HAL fits expect on the search path. Listed here only to
# silence `R CMD check`'s static analysis.
utils::globalVariables(c(
  ".",
  "A0.obs",
  ".after",
  "at.risk",
  "before.end",
  ".block",
  "C",
  "C.1",
  "cause",
  ".cell",
  "clever.weight",
  "clever.weight.alpha",
  "cum.hazard.z",
  "cum.hazard.z.1",
  "D",
  "delta",
  "derivative_exposure_analytic",
  "derivative_target_analytic",
  "dhazard",
  "dQ",
  "dt",
  ".end",
  "estimate",
  "event",
  ".event.chr",
  "final.time",
  "fit.hal",
  "grid.period",
  "grid.time",
  "Haz",
  "hazard",
  "i.pat",
  "id",
  "idN",
  "label",
  "m",
  "N",
  "n",
  "n.at",
  "pat",
  "pi.A0.1",
  "Q",
  ".R",
  ".r",
  "reordered",
  "risk.time",
  "row_id",
  "RT",
  "rt",
  "se",
  "state",
  "surv.0",
  "surv.0.1",
  "time",
  "time.obs",
  "tstart",
  "tstop",
  ".width",
  "x"
))
