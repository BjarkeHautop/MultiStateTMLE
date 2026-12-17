# Cox hazard models for fit_initial().

# Fit the Cox model of each process on `dt`, restricted to the rows at risk
# when the process has an at-risk condition. Returns a list named by process
# of list(fit, hazard), where `hazard` holds the positive baseline hazard
# increments `dhazard.<process>` (and the cumulative `hazard.<process>`) at
# each time.
.fit_cox_models <- function(
  dt,
  fit_types,
  at.risks,
  T.vars,
  verbose
) {
  fits <- lapply(names(fit_types), function(name) {
    # In this environment, model.frame() on the fit finds `data`.
    formula <- .cox_formula(
      fit_types[[name]][["model"]],
      T.vars
    )
    environment(formula) <- environment()
    data <- if (name %in% names(at.risks)) dt[at.risks[[name]](dt)] else dt
    fit <- coxph(
      formula,
      data = data,
      control = coxph.control(timefix = FALSE)
    )
    if (verbose) {
      message("------------------------------")
      message(paste0("fit.type = ", name))
      .message_print(fit)
    }
    dhazard <- paste0("dhazard.", name)
    hazard <- suppressWarnings(setDT(basehaz(fit, centered = TRUE)))
    hazard[, (dhazard) := c(hazard[1], diff(hazard))]
    setnames(hazard, "hazard", paste0("hazard.", name))
    setcolorder(hazard, c("time", dhazard))
    list(fit = fit, hazard = hazard[hazard[[dhazard]] > 0])
  })
  stats::setNames(fits, names(fit_types))
}

# The model formula of a process with each term that is one of the jump time
# variables `T.vars` made a factor, as each value of the variable is a state.
.cox_formula <- function(model, T.vars) {
  replacements <- list()
  for (T.var in T.vars) {
    replacements[[T.var]] <- call("as.factor", as.name(T.var))
  }
  model[[3]] <- .replace_terms(model[[3]], replacements)
  model
}

# The Cox model formula Surv(tstart, tstop, delta == <delta>) ~ <rhs> of the
# process with code `delta` and covariates `rhs`.
.surv_formula <- function(rhs, delta) {
  stats::as.formula(call(
    "~",
    call(
      "Surv",
      as.name("tstart"),
      as.name("tstop"),
      call("==", as.name("delta"), delta)
    ),
    rhs
  ))
}

# `expr`, a formula's right-hand side, with each term that is a name in
# `replacements` replaced by its value, looking into the formula operators
# that combine terms but not into other calls.
.replace_terms <- function(expr, replacements) {
  if (is.name(expr)) {
    replacement <- replacements[[as.character(expr)]]
    return(if (is.null(replacement)) expr else replacement)
  }
  operators <- c("+", "-", ":", "*", "/", "^", "%in%", "(")
  if (is.call(expr) && as.character(expr[[1]])[1] %in% operators) {
    for (i in seq_along(expr)[-1]) {
      expr[[i]] <- .replace_terms(expr[[i]], replacements)
    }
  }
  expr
}

# The hazard increments of the Cox fit `fit` on the data.table `newdata`:
# the baseline increments `dhazard` times the relative risk, in the rows
# `at.risk` (recycled; NULL for all), and 0 in the others. The rows not at
# risk are not predicted, as they can have covariate values the fit never
# saw, such as a factor level that only occurs where the process is not at
# risk.
.cox_increment <- function(fit, newdata, dhazard, at.risk = NULL) {
  if (is.null(at.risk)) {
    at.risk <- TRUE
  }
  at.risk <- rep_len(as.logical(at.risk), length(dhazard))
  if (anyNA(at.risk)) {
    stop("Internal error: missing at-risk indicators.", call. = FALSE)
  }
  out <- numeric(length(dhazard))
  rows <- which(at.risk)
  if (length(rows) > 0) {
    lp <- .linear_predictor(fit, newdata[rows, ])
    out[rows] <- dhazard[rows] * exp(lp)
  }
  out
}

# The linear predictor of a hazard fit on `newdata`: the Cox linear
# predictor, or the log-intensity of a HAL fit (whose dhazard is the width
# of the time grid).
.linear_predictor <- function(fit, newdata) {
  if (inherits(fit, "hal_fit")) {
    return(.hal_lp(fit, newdata))
  }
  predict(fit, newdata = newdata, type = "lp")
}

# A Cox fit without the environment its formula was built in, which holds
# all of the fitting data and would be saved along with the fit. It keeps its
# model frame instead (only the rows and variables used), which is what
# survfit() and basehaz() need, e.g. in simevent::sim_model_from_fits().
.detach_cox_env <- function(fit) {
  fit$model <- stats::model.frame(fit)
  attr(attr(fit$model, "terms"), ".Environment") <- topenv()
  environment(fit$formula) <- topenv()
  attr(fit$terms, ".Environment") <- topenv()
  fit
}
