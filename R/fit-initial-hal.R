# Highly adaptive lasso (HAL) hazard models for fit_initial().
#
# A process with fit = "hal" gets a piecewise constant intensity
#
#   lambda(t | x) = exp(b0 + sum_j b_j phi_j(t, x)),
#
# where the phi_j are zero-order spline (indicator) basis functions:
# I(tstart >= s) for time knots s, I(x_v >= k) for each covariate v and its
# knots k, and optionally products of two of them. It is fitted by
# lasso-penalized Poisson regression (glmnet) on the expanded data
# `tmp_long`: each row (tstart, time] of an individual at risk contributes
# its event indicator and its time at risk time - tstart. This is the HAL of
# the earlier MultiStateTMLE (fit.hal(), cv.fun() and lebesgue.loss.fun()),
# rewritten for the current fit_initial():
#
# * Rows are collapsed to the distinct basis patterns, which is exact for a
#   Poisson likelihood: a pattern is the knot interval of each variable,
#   found with findInterval(), so no hashing of design rows is needed.
# * The penalty is chosen by cross-validation over individuals, with the
#   Poisson log-likelihood loss on the held-out individuals' rows, as
#   cv.fun() and lebesgue.loss.fun(). Folds run one after the other.
# * The fit is stored as knots and coefficients (a "hal_fit"), and its
#   log-intensity is computed for any data, such as each state of the state
#   space, with cumulative sums of coefficients: no design matrix is built
#   for prediction.
#
# The hazard increment of a row is then exp(lp) * (time - tstart): the
# "baseline hazard" column dhazard.<process> of a HAL process holds the
# widths of the time grid, so the rest of fit_initial() treats HAL and Cox
# fits alike (dhazard * exp(lp)).

# The settings of the HAL fit of process `name`: the defaults, modified by
# hal_control, and by hal_control[[name]] if given.
.hal_settings <- function(hal_control, name) {
  per.process <- hal_control[[name]]
  common <- hal_control[setdiff(names(hal_control), .hal_process_entries(hal_control))]
  out <- utils::modifyList(.hal_control_defaults, common)
  if (!is.null(per.process)) {
    out <- utils::modifyList(out, per.process)
  }
  out
}

# The symbolic defaults, resolved for the variables `vars` of a process
# (with its data `d`):
# * first_order = "continuous": the baseline covariates (not the counts,
#   the event times or the treatment, and not in `linear` or `spline`) with
#   more than two values enter as first-order splines;
# * npenalize_vars = "states": the main effects of the counts of processes
#   (the state of the history) are not penalized.
# Any other value is used as given; NULL (or character(0)) gives none.
.hal_resolve_defaults <- function(settings, vars, d) {
  if (identical(settings$first_order, "continuous")) {
    baseline <- setdiff(vars, c(settings$.count_names, settings$.T_names, settings$.A0_name,
                                settings$linear, names(settings$spline)))
    settings$first_order <- baseline[vapply(baseline, function(v) {
      length(unique(d[[v]][!duplicated(d$id)])) > 2
    }, logical(1))]
  }
  if (identical(settings$npenalize_vars, "states")) {
    settings$npenalize_vars <- intersect(vars, settings$.count_names)
  }
  settings
}

# The entries of hal_control that are settings for one process (lists named
# by a process), as opposed to common settings.
.hal_process_entries <- function(hal_control) {
  setdiff(names(hal_control), names(.hal_control_defaults))
}

# hal_control with the `terms` of its library variants (and its common
# `terms`) given as the variables of each process's model: `terms` is a
# one-sided formula of terms as written in the models (`models`, the
# hazard_model()s), or a list of them by process; the terms of the model
# of each process become the variables in `formulas` (the same models with
# event_time() terms replaced by their jump time variables), term by term.
# Returns hal_control with each `terms` a list of variable names by process.
.hal_resolve_terms <- function(hal_control, models, formulas) {
  labels.of <- function(f) attr(stats::terms(f), "term.labels")
  resolve <- function(given, where) {
    if (is.null(given)) {
      return(NULL)
    }
    if (inherits(given, "formula")) {
      given <- stats::setNames(rep(list(given), length(models)), names(models))
      strict <- FALSE
    } else {
      checkmate::assert_list(given, types = "formula", names = "unique", .var.name = where)
      unknown <- setdiff(names(given), names(models))
      if (length(unknown) > 0) {
        stop(where, " names ", paste(unknown, collapse = ", "),
             ", which are not processes.", call. = FALSE)
      }
      strict <- TRUE
    }
    all.given <- unique(unlist(lapply(given, labels.of)))
    in.some <- unique(unlist(lapply(models, function(m) labels.of(m$formula))))
    missing <- setdiff(all.given, in.some)
    if (length(missing) > 0) {
      stop(where, " has terms that no model has: ", paste(missing, collapse = ", "),
           ". Write them as in the hazard_model() formulas.", call. = FALSE)
    }
    out <- lapply(stats::setNames(nm = names(given)), function(name) {
      orig <- labels.of(models[[name]]$formula)
      new <- labels.of(formulas[[name]])
      g <- labels.of(given[[name]])
      if (strict && length(setdiff(g, orig)) > 0) {
        stop(where, "$", name, " has terms that the model of ", name, " does not have: ",
             paste(setdiff(g, orig), collapse = ", "), ".", call. = FALSE)
      }
      new[orig %in% g]
    })
    out
  }
  if (!is.null(hal_control$terms)) {
    hal_control$terms <- resolve(hal_control$terms, "hal_control$terms")
  }
  # Settings for one process: its terms as a list with that process.
  for (name in intersect(names(hal_control), names(models))) {
    if (is.list(hal_control[[name]]) && inherits(hal_control[[name]]$terms, "formula")) {
      hal_control[[name]]$terms <- resolve(
        stats::setNames(list(hal_control[[name]]$terms), name),
        paste0("hal_control$", name, "$terms")
      )
    }
  }
  if (!is.null(hal_control$library) && is.list(hal_control$library)) {
    for (i in seq_along(hal_control$library)) {
      entry <- hal_control$library[[i]]
      if (is.list(entry) && !is.null(entry$terms)) {
        hal_control$library[[i]]$terms <- resolve(
          entry$terms,
          paste0("hal_control$library[[", i, "]]$terms")
        )
      }
    }
  }
  hal_control
}

# hal_control$library with its named presets (.hal_presets) replaced by
# their settings: the library may be a character vector of preset names or
# a list whose entries are preset names or lists of settings. Entries are
# named by their names, else by the preset name, else by their position.
.hal_resolve_library <- function(library) {
  if (is.null(library)) {
    return(NULL)
  }
  if (is.character(library)) {
    library <- as.list(library)
  }
  checkmate::assert_list(library, min.len = 1, .var.name = "hal_control$library")
  given <- names(library)
  if (is.null(given)) {
    given <- rep("", length(library))
  }
  out <- lapply(library, function(entry) {
    if (is.character(entry)) {
      if (length(entry) != 1 || !entry %in% names(.hal_presets)) {
        stop(
          "Unknown HAL preset in hal_control$library: ",
          paste(entry, collapse = ", "), ". The presets are ",
          paste(names(.hal_presets), collapse = ", "), ".",
          call. = FALSE
        )
      }
      return(.hal_presets[[entry]])
    }
    entry
  })
  names(out) <- vapply(seq_along(library), function(i) {
    if (nzchar(given[i])) {
      given[i]
    } else if (is.character(library[[i]])) {
      library[[i]]
    } else {
      as.character(i)
    }
  }, character(1))
  out
}

# The largest max_count of the HAL fit of process `name` over its library
# variants (or its settings without a library): the counts must be tracked
# that far before the fits.
.hal_max_count <- function(hal_control, name) {
  settings <- .hal_settings(hal_control, name)
  variants <- hal_control$library
  if (is.null(variants)) {
    return(settings$max_count)
  }
  max(vapply(variants, function(changes) {
    utils::modifyList(settings, changes)$max_count
  }, numeric(1)))
}

# Check hal_control: common settings must be known, and entries named by a
# process must be lists of known settings.
.check_hal_control <- function(hal_control, hal.processes) {
  checkmate::assert_list(hal_control, names = "unique")
  extra <- .hal_process_entries(hal_control)
  unknown <- setdiff(extra, hal.processes)
  if (length(unknown) > 0) {
    stop(
      "hal_control has entries that are neither settings nor processes ",
      "fitted with fit = \"hal\": ",
      paste(unknown, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  if (!is.null(hal_control$library)) {
    checkmate::assert_list(
      hal_control$library,
      types = "list",
      min.len = 1,
      .var.name = "hal_control$library"
    )
    for (variant in hal_control$library) {
      checkmate::assert_subset(
        names(variant),
        setdiff(names(.hal_control_defaults), c("library", "v_folds",
          "event_dependent_cv", "reduce_seed_dependence", "seed")),
        .var.name = "names of a hal_control$library variant"
      )
    }
  }
  for (name in extra) {
    checkmate::assert_list(
      hal_control[[name]],
      names = "unique",
      .var.name = paste0("hal_control$", name)
    )
    checkmate::assert_subset(
      names(hal_control[[name]]),
      setdiff(names(.hal_control_defaults), "library"),
      .var.name = paste0("names(hal_control$", name, ")")
    )
  }
  invisible(TRUE)
}

# The covariates of a HAL hazard model: its terms, which must be plain
# variable names (the basis functions are built from each variable).
.hal_variables <- function(model, name, T.names) {
  labels <- attr(stats::terms(model), "term.labels")
  plain <- vapply(
    labels,
    function(label) is.name(str2lang(label)),
    logical(1)
  )
  if (!all(plain)) {
    stop(
      "The HAL model of ", name, " can only use plain covariate names, as ",
      "its basis functions are built from each variable; it has: ",
      paste(labels[!plain], collapse = ", "),
      ". Use the variable itself: a process for its count (basis ",
      "I(count >= k)), or event_time(<process>) for the time of its event ",
      "(basis I(time of the event >= knot)).",
      call. = FALSE
    )
  }
  if (any(labels %in% c("time", "tstart"))) {
    stop(
      "The HAL model of ", name, " can't use ",
      paste(intersect(labels, c("time", "tstart")), collapse = ", "),
      "; time enters through the time knots.",
      call. = FALSE
    )
  }
  unname(labels)
}

# event_time() terms of HAL models. A term that is an event_time() call
# itself, as event_time(illness), becomes findInterval(event_time(illness),
# knots): the knot interval of the time of the event, with cut_tk knots at
# quantiles of its observed times up to tau. It is then a jump time variable
# with values 0, 1, ..., as any event_time() term (see R/event-time.R), and
# HAL's indicators I(T >= k) of it are I(time of the event >= kth knot).
# After the fit, the state space only keeps the intervals of the knots that
# HAL selects (.hal_reduce_jump_times()). `data` has columns id, time and
# delta (the codes `codes` of the processes). Returns list(models, wrapped):
# the models with their HAL formulas changed, and for each changed term
# list(processes, k, knots).
.hal_wrap_event_times <- function(models, hal_control, data, codes, tau) {
  wrapped <- list()
  for (name in names(models)) {
    model <- models[[name]]
    if (!identical(model$fit, "hal")) {
      next
    }
    settings <- .hal_settings(hal_control, name)
    # The event-time knots are made at the largest cut_tk of the process's
    # settings and its library variants; a variant with a smaller cut_tk
    # uses an evenly spread subset of them (.hal_basis()).
    cut.tk <- .hal_max_cut_tk(settings, hal_control$library)
    env <- environment(model$formula)
    wrap <- function(expr) {
      if (!is.call(expr)) {
        return(expr)
      }
      if (as.character(expr[[1]])[1] %in% c("+", "(")) {
        for (i in seq_along(expr)[-1]) {
          expr[[i]] <- wrap(expr[[i]])
        }
        return(expr)
      }
      if (!identical(expr[[1]], as.name("event_time"))) {
        return(expr)
      }
      jump <- .parse_event_time(
        expr,
        names(models),
        env,
        paste0("The term ", .deparse_one_line(expr), " in the model of ", name)
      )
      d <- data[data$delta %in% codes[jump$processes], c("id", "time")]
      d <- d[order(d$id, d$time), ]
      nth <- stats::ave(d$time, d$id, FUN = seq_along)
      times <- d$time[nth %in% jump$k & d$time <= tau & d$time > 0]
      knots <- .hal_knots_of(times, cut.tk)
      wrapped[[length(wrapped) + 1]] <<- list(
        processes = jump$processes,
        k = jump$k,
        knots = knots
      )
      call("findInterval", expr, knots)
    }
    models[[name]]$formula[[3]] <- wrap(model$formula[[3]])
  }
  list(models = models, wrapped = wrapped)
}

# Mark the jump time variables of `specs` that come from
# .hal_wrap_event_times() (`wrapped`), by adding their knots as `hal_knots`.
.hal_mark_jump_specs <- function(specs, wrapped, times) {
  for (T.var in names(specs)) {
    spec <- specs[[T.var]]
    for (w in wrapped) {
      if (!identical(spec$processes, w$processes) || !spec$k %in% w$k) {
        next
      }
      check <- sort(unique(c(0, w$knots, times)))
      if (identical(
        as.numeric(spec$fun(check)),
        as.numeric(findInterval(check, w$knots))
      )) {
        specs[[T.var]]$hal_knots <- w$knots
        break
      }
    }
  }
  specs
}

# For each variable of the HAL fits `fits` (list of list(fit)), the knots
# (values) of its basis functions with a non-zero coefficient in any fit,
# as main term or in a product.
.hal_selected_knots <- function(fits) {
  out <- list()
  for (entry in fits) {
    fit <- entry$fit
    cols <- fit$columns
    used <- which(fit$beta != 0)
    for (i in used) {
      for (side in 1:2) {
        v <- cols[[paste0("var", side)]][i]
        if (is.na(v)) {
          next
        }
        k <- fit$knots[[v]][cols[[paste0("k", side)]][i]]
        out[[v]] <- sort(unique(c(out[[v]], k)))
      }
    }
  }
  out
}

# Coarsen the jump time variables of HAL event_time() terms to the knots
# HAL selected: values 0, 1, ..., m (the knot interval) are mapped to the
# largest selected knot position at or below them (0 below all), so the
# state space has one value per selected interval and the HAL predictions
# do not change. Only variables that no Cox model uses (`fixed`). Returns
# list(specs, tmp.long).
.hal_reduce_jump_times <- function(specs, tmp.long, selected, fixed) {
  for (T.var in names(specs)) {
    spec <- specs[[T.var]]
    if (is.null(spec$hal_knots) || T.var %in% fixed) {
      next
    }
    sel <- selected[[T.var]]
    if (is.null(sel)) {
      sel <- numeric()
    }
    coarse <- .hal_coarsener(sel)
    specs[[T.var]]$fun <- .hal_compose(coarse, spec$fun)
    set(tmp.long, j = T.var, value = coarse(tmp.long[[T.var]]))
  }
  list(specs = specs, tmp.long = tmp.long)
}

# The function mapping a knot position to the largest of `sel` at or below
# it (0 below all).
.hal_coarsener <- function(sel) {
  force(sel)
  function(x) c(0, sel)[findInterval(x, sel) + 1L]
}

# f(g(time)).
.hal_compose <- function(f, g) {
  force(f)
  force(g)
  function(time) f(g(time))
}

# The count caps of the processes after the HAL fits: at least `fixed` (what
# the Cox models, at-risk conditions and jump times need), the largest count
# k of a selected basis function I(N >= k) of the HAL fits, and 1 (unless
# the process can't happen, `upper` 0), so that whether a process has
# happened stays known, e.g. for its risk as a target of tmle_estimate().
.hal_reduce_counts <- function(fixed, hal.count.processes, selected, upper) {
  caps <- fixed
  for (p in hal.count.processes) {
    caps[[p]] <- as.integer(max(
      fixed[[p]],
      selected[[p]],
      min(1, upper[[p]])
    ))
  }
  caps
}

# A covariate as numeric, for the basis functions.
.hal_numeric <- function(x, var, name) {
  if (is.logical(x)) {
    return(as.numeric(x))
  }
  if (!is.numeric(x)) {
    stop(
      "The HAL model of ", name, " needs numeric covariates, but ", var,
      " is ", class(x)[1], "; code it as numeric (0/1 columns for the levels ",
      "of a factor).",
      call. = FALSE
    )
  }
  as.numeric(x)
}

# The knots of a covariate from its values `x`: all values but the smallest
# if there are at most n_knots + 1 of them (such as 0/1 or a capped count),
# else n_knots quantiles (type 1, so observed values) strictly above the
# smallest value.
.hal_knots_of <- function(x, n_knots) {
  x <- x[is.finite(x)]
  u <- sort(unique(x))
  if (length(u) <= 1 || n_knots < 1) {
    return(numeric())
  }
  if (length(u) <= n_knots + 1) {
    return(u[-1])
  }
  probs <- seq(0, 1, length.out = n_knots + 2)[-c(1, n_knots + 2)]
  k <- unique(stats::quantile(x, probs = probs, type = 1, names = FALSE))
  sort(k[k > u[1]])
}

# `knots` thinned to at most `n` evenly spread ones, by position.
.hal_thin <- function(knots, n) {
  if (length(knots) <= n) {
    return(seq_along(knots))
  }
  unique(round(seq(1, length(knots), length.out = n)))
}

# The basis of the HAL fit of one process: its knots (named list with
# "time" first), and its columns, as a data.table with one row per basis
# function: `var1`, `k1` (the knot's position among var1's knots), and for
# products `var2`, `k2` (NA for main terms).
.hal_basis <- function(d, vars, events, settings, name) {
  knots <- list()
  user <- settings$knots
  # Time: quantiles of the event times of the process.
  knots[["time"]] <- if (!is.null(user[["time"]])) {
    sort(unique(user[["time"]]))
  } else {
    # At most one time knot per events_per_time_knot events of the process,
    # so that the unpenalized time steps of a rare process do not follow
    # the noise of a few events (as use.times of the old fit.hal()).
    n.time <- settings$cut_time
    if (!is.null(settings$events_per_time_knot)) {
      n.time <- min(n.time, max(1, floor(sum(events) / settings$events_per_time_knot)))
    }
    .hal_knots_of(d$time[events], n.time)
  }
  # Covariates: their values over individuals (the first at-risk row of
  # each), or all values at risk if they are few. Counts of processes:
  # 1, ..., max_count (up to the largest count at risk), I(N >= k).
  first <- !duplicated(d$id)
  # Variables in `linear` enter as linear main terms only, and those in
  # `first_order` as first-order splines (no zero-order knots, no products),
  # see .hal_fit_one().
  for (v in setdiff(vars, c(settings$linear, settings$first_order, names(settings$spline)))) {
    knots[[v]] <- if (!is.null(user[[v]])) {
      sort(unique(user[[v]]))
    } else if (v %in% settings$.count_names) {
      seq_len(min(settings$max_count, max(c(0, d[[v]]))))
    } else if (v %in% settings$.T_names) {
      # An event time enters as the index of its interval between the
      # event-time knots (.hal_wrap_event_times()): every index is a knot
      # (thinned to cut_tk below). Not the quantiles of its values at risk,
      # which are mostly 0 (before the event), so that with more than
      # cut_one_way + 1 values the knots collapsed to one or two.
      seq_len(max(c(0, d[[v]])))
    } else {
      x <- d[[v]]
      if (length(unique(x)) <= settings$cut_one_way + 1) {
        .hal_knots_of(x, settings$cut_one_way)
      } else if (length(unique(x[first])) < length(unique(x))) {
        # A variable that changes over time (such as a jump time): its
        # values over all rows at risk.
        .hal_knots_of(x, settings$cut_one_way)
      } else {
        .hal_knots_of(x[first], settings$cut_one_way)
      }
    }
  }
  # Event times (jump time variables) with more knots than this variant's
  # cut_tk: an evenly spread subset of them (the knots are made at the
  # largest cut_tk of the library, .hal_wrap_event_times()).
  if (!is.null(settings$cut_tk)) {
    for (v in intersect(names(knots), settings$.T_names)) {
      if (is.null(user[[v]]) && length(knots[[v]]) > settings$cut_tk) {
        knots[[v]] <- knots[[v]][.hal_quantile_positions(length(knots[[v]]), settings$cut_tk)]
      }
    }
  }
  .hal_check_knots(knots, vars, d, settings, name)
  knots <- knots[lengths(knots) > 0]

  main <- data.table(
    var1 = as.character(rep(names(knots), lengths(knots))),
    k1 = as.integer(unlist(lapply(knots, seq_along), use.names = FALSE)),
    var2 = NA_character_,
    k2 = NA_integer_
  )
  if (length(knots) == 0) {
    main <- main[0]
  }

  # The kind of each variable, for two_way = "history": the treatment,
  # history (counts, event times, covariates that change within an
  # individual) or baseline.
  first.row <- match(d$id, d$id)
  kinds <- vapply(names(knots), function(v) {
    if (v == "time") {
      "time"
    } else if (v %in% settings$.A0_name) {
      "treatment"
    } else if (v %in% settings$.count_names ||
      isTRUE(any(d[[v]] != d[[v]][first.row]))) {
      "history"
    } else {
      "baseline"
    }
  }, character(1))
  pairs <- .hal_pairs(settings$two_way, names(knots), name, kinds)
  # The knots of a variable in products: evenly spread ones, among those
  # selected in the first fit with screening (screen_two_way).
  product.knots <- function(v) {
    candidates <- seq_along(knots[[v]])
    if (!is.null(settings$.screen)) {
      candidates <- intersect(candidates, settings$.screen[[v]])
    }
    candidates[.hal_thin(candidates, settings$cut_two_way)]
  }
  two <- rbindlist(lapply(pairs, function(pair) {
    k1 <- product.knots(pair[1])
    k2 <- product.knots(pair[2])
    if (length(k1) == 0 || length(k2) == 0) {
      return(NULL)
    }
    grid <- CJ(k1 = k1, k2 = k2)
    data.table(var1 = pair[1], k1 = grid$k1, var2 = pair[2], k2 = grid$k2)
  }))
  list(knots = knots, columns = rbind(main, two))
}

# A check of the knot placement of .hal_basis() where it is determined by
# the settings alone: an event time (jump time variable T.<process>) has
# every index of its intervals as a knot, up to cut_tk, and a count of a
# process every count up to max_count. Fewer means a bug in the knot code
# (as once with more than cut_one_way + 1 event-time intervals, which gave
# 1 or 2 knots instead of cut_tk): a warning, so that it is seen in use and
# not only in the tests. Covariates and time get quantiles, which ties can
# legitimately make fewer; they are checked in the tests.
.hal_check_knots <- function(knots, vars, d, settings, name) {
  user <- settings$knots
  zero.order <- setdiff(vars, c(settings$linear, settings$first_order, names(settings$spline)))
  for (v in intersect(zero.order, c(settings$.T_names, settings$.count_names))) {
    if (!is.null(user[[v]]) || !v %in% names(d)) {
      next
    }
    m <- max(c(0, d[[v]]), na.rm = TRUE)
    expected <- if (v %in% settings$.T_names) {
      if (is.null(settings$cut_tk)) m else min(settings$cut_tk, m)
    } else {
      min(settings$max_count, m)
    }
    got <- length(knots[[v]])
    if (got < expected) {
      warning(
        "HAL model of ", name, ": ", v, " has ", got, " knot", if (got != 1) "s",
        " where its settings and data give ", expected,
        " (", if (v %in% settings$.T_names) "cut_tk" else "max_count",
        " and the largest value at risk). This is a bug in the knot placement; please report it.",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

# The pairs of variables of the two-way products: `two_way` is NULL, "all"
# (all pairs of the variables with knots, time included), or a list of
# pairs of names. Pairs with a variable the model does not have are
# dropped with a message.
.hal_pairs <- function(two_way, vars, name, kinds = NULL) {
  if (is.null(two_way) || length(two_way) == 0) {
    return(list())
  }
  if (identical(two_way, "history")) {
    # As the old make.hal() "default": time x each history variable (counts,
    # event times, time-varying covariates) and the treatment, and all
    # pairs of baseline covariates.
    if (is.null(kinds)) {
      kinds <- stats::setNames(rep("baseline", length(vars)), vars)
    }
    with.time <- if ("time" %in% vars) {
      lapply(vars[kinds[vars] %in% c("history", "treatment")], function(v) c("time", v))
    } else {
      list()
    }
    baseline <- vars[kinds[vars] %in% "baseline"]
    among <- if (length(baseline) >= 2) utils::combn(baseline, 2, simplify = FALSE) else list()
    return(c(with.time, among))
  }
  if (identical(two_way, "all")) {
    if (length(vars) < 2) {
      return(list())
    }
    return(utils::combn(vars, 2, simplify = FALSE))
  }
  if (identical(two_way, "time")) {
    # (not list()[TRUE], which is list(NULL) when time is the only variable)
    if (!"time" %in% vars) {
      return(list())
    }
    return(lapply(setdiff(vars, "time"), function(v) c("time", v)))
  }
  checkmate::assert_list(two_way, types = "character")
  ok <- vapply(
    two_way,
    function(pair) length(pair) == 2 && all(pair %in% vars) && pair[1] != pair[2],
    logical(1)
  )
  if (any(!ok)) {
    message(
      "HAL model of ", name, ": two_way pairs not used (a variable without ",
      "knots in this model): ",
      paste(vapply(two_way[!ok], paste, character(1), collapse = ":"), collapse = ", ")
    )
  }
  unique(lapply(two_way[ok], function(pair) pair))
}

# The knot interval of each basis variable in each row of `data`: the
# number of its knots at or below the value, as integer columns named by
# the variables. Time is read from `tstart`.
.hal_intervals <- function(knots, data) {
  out <- lapply(names(knots), function(v) {
    x <- if (v == "time") data[["tstart"]] else as.numeric(data[[v]])
    findInterval(x, knots[[v]])
  })
  stats::setNames(out, names(knots))
}

# The design matrix of the basis `columns` for patterns `pat`, a list of
# knot intervals as from .hal_intervals(): a sparse matrix with a row per
# pattern and a column per basis function.
.hal_design <- function(columns, pat) {
  n <- length(pat[[1]])
  rows <- lapply(seq_len(nrow(columns)), function(j) {
    on <- pat[[columns$var1[j]]] >= columns$k1[j]
    if (!is.na(columns$var2[j])) {
      on <- on & pat[[columns$var2[j]]] >= columns$k2[j]
    }
    which(on)
  })
  Matrix::sparseMatrix(
    i = unlist(rows, use.names = FALSE),
    j = rep(seq_len(nrow(columns)), lengths(rows)),
    x = 1,
    dims = c(n, nrow(columns))
  )
}

# Column names for the basis, as "biomarker>=0.31" and
# "time>=0.5:treatment>=1".
.hal_column_names <- function(columns, knots) {
  # "v>=knot" for each pair of a variable `v[i]` and knot position `k[i]`.
  one <- function(v, k) {
    value <- vapply(
      seq_along(v),
      function(i) knots[[v[i]]][k[i]],
      numeric(1)
    )
    paste0(v, ">=", signif(value, 4))
  }
  main <- one(columns$var1, columns$k1)
  two <- !is.na(columns$var2)
  main[two] <- paste0(main[two], ":", one(columns$var2[two], columns$k2[two]))
  main
}

# The penalty factor of each basis function: 0 (unpenalized) for the main
# terms of the treatment (unless penalize_treatment) and of `npenalize_vars`,
# and for a share 1 - penalize_time of the time main terms, evenly spread.
.hal_penalty <- function(columns, settings, A0.name) {
  pf <- rep(1, nrow(columns))
  main <- is.na(columns$var2)
  if (length(A0.name) > 0 && !isTRUE(settings$penalize_treatment)) {
    pf[main & columns$var1 %in% A0.name] <- 0
  }
  if (length(settings$npenalize_vars) > 0) {
    pf[main & columns$var1 %in% settings$npenalize_vars] <- 0
  }
  # relax_states, second stage: the main terms of state variables selected
  # by the first stage are unpenalized (settings$.free: var1, k1).
  if (!is.null(settings$.free) && nrow(settings$.free) > 0) {
    key <- paste(columns$var1, columns$k1)
    pf[main & key %in% paste(settings$.free$var1, settings$.free$k1)] <- 0
  }
  share <- settings$penalize_time
  time <- which(main & columns$var1 == "time")
  if (share < 1 && length(time) > 0) {
    n.free <- round(length(time) * (1 - share))
    if (n.free > 0) {
      free <- time[unique(round(seq(1, length(time), length.out = n.free)))]
      pf[free] <- 0
    }
  }
  pf
}

# Fold of each individual in `ids` (V folds); stratified by `strata` (one
# value per individual) if given, as cv.fun(event.dependent.cv = TRUE).
.hal_folds <- function(ids, V, strata = NULL) {
  n <- length(ids)
  V <- min(V, n)
  fold <- integer(n)
  if (is.null(strata)) {
    fold <- sample(rep_len(seq_len(V), n))
  } else {
    order <- order(strata, stats::runif(n))
    fold[order] <- rep_len(sample(seq_len(V)), n)
  }
  stats::setNames(fold, ids)
}

# glmnet Poisson fit with fallbacks, as fit.hal(): more iterations, then
# a small penalty on the unpenalized terms. Returns list(fit, fallback),
# fallback 0 if none was needed, NULL fit if all failed.
.hal_glmnet <- function(X, D, RT, penalty, lambda, settings) {
  try.fit <- function(pf, maxit) {
    fit <- tryCatch(
      suppressWarnings(glmnet::glmnet(
        x = X,
        y = D,
        offset = log(RT),
        family = "poisson",
        penalty.factor = pf,
        lambda = lambda,
        standardize = settings$standardize,
        maxit = maxit
      )),
      error = function(e) NULL
    )
    if (is.null(fit) || all(!is.finite(fit$lambda))) NULL else fit
  }
  # With many unpenalized columns (the nested time steps and the main terms
  # in npenalize_vars), coordinate descent can need far more iterations at
  # the first lambda, where it starts from zero: more iterations come before
  # any penalty on the unpenalized terms (fallback 2).
  attempts <- list(
    list(pf = penalty, maxit = settings$maxit),
    list(pf = penalty, maxit = 10 * settings$maxit),
    list(pf = penalty, maxit = 100 * settings$maxit),
    list(pf = pmax(penalty, 1e-3), maxit = settings$maxit),
    list(pf = pmax(penalty, 1e-2), maxit = settings$maxit)
  )
  for (i in seq_along(attempts)) {
    fit <- try.fit(attempts[[i]]$pf, attempts[[i]]$maxit)
    if (!is.null(fit)) {
      return(list(fit = fit, fallback = i - 1L))
    }
  }
  list(fit = NULL, fallback = NA_integer_)
}

# Unpenalized Poisson regression of the events D with offset log(RT) on
# the columns of X (and an intercept), by glm.fit(): list(coef, converged),
# with coefficients 0 for columns that are aliased (linearly dependent on
# the others); NULL if the fit fails.
.hal_glm <- function(X, D, RT, maxit) {
  x <- cbind(1, as.matrix(X))
  fit <- tryCatch(
    suppressWarnings(stats::glm.fit(
      x = x,
      y = D,
      offset = log(RT),
      family = stats::poisson(),
      control = stats::glm.control(maxit = min(maxit, 1000))
    )),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(NULL)
  }
  coef <- fit$coefficients
  coef[is.na(coef)] <- 0
  list(coef = unname(coef), converged = isTRUE(fit$converged))
}

# Poisson log-likelihood loss -sum(D * lp - exp(lp) * RT) for each column
# of lp (one per lambda).
.hal_loss <- function(lp, D, RT) {
  -colSums(D * lp - exp(lp) * RT)
}

# Fit one HAL variant (settings) of process `name` on its at-risk rows `d`
# (columns id, time, tstart, event, rt and the covariates), with the folds
# `folds` (one list of fold vectors per repetition). Returns a "hal_fit".
.hal_fit_one <- function(d, vars, settings, A0.name, folds, name, verbose) {
  # Greedy screening of products, as in the HAL slides of van der Laan: a
  # first fit with main terms only; products are then formed only from the
  # knots it selected.
  if (isTRUE(settings$screen_two_way) && !is.null(settings$two_way)) {
    first <- .hal_fit_one(
      d,
      vars,
      utils::modifyList(settings, list(two_way = NULL, screen_two_way = FALSE)),
      A0.name,
      folds,
      name,
      verbose = FALSE
    )
    used <- first$beta != 0
    settings$.screen <- lapply(stats::setNames(nm = names(first$knots)), function(v) {
      first$columns$k1[used & first$columns$var1 == v & is.na(first$columns$var2)]
    })
    settings$screen_two_way <- FALSE
  }
  basis <- .hal_basis(d, vars, d$event, settings, name)
  knots <- basis$knots
  columns <- basis$columns

  # Variables that enter linearly (their values, not knot intervals, make
  # the patterns), and first-order splines: x and (x - k)+ at knots k of
  # the variable (quantiles of its values over individuals, as for
  # zero-order knots), as smoothness_orders = 1 of hal9001.
  first.order <- intersect(settings$first_order, vars)
  linear <- union(intersect(settings$linear, vars), first.order)
  first.row <- !duplicated(d$id)
  hinges <- rbindlist(lapply(first.order, function(v) {
    x <- as.numeric(d[[v]][first.row])
    k <- .hal_knots_of(x, settings$cut_one_way)
    # a knot at or below the smallest value gives x - k, linear in x
    k <- k[k > min(x)]
    if (length(k) == 0) return(NULL)
    data.table(var = v, knot = k)
  }))
  if (nrow(hinges) == 0) {
    hinges <- data.table(var = character(), knot = numeric())
  }
  # Natural cubic splines (spline = list(<variable> = <df>)): the basis of
  # splines::ns() with df degrees of freedom, its knots at quantiles of the
  # variable over individuals; penalized unless in npenalize_vars.
  splines <- .hal_spline_specs(d, intersect(names(settings$spline), vars), settings$spline, first.row)

  # Collapse to (individual, pattern) and to patterns.
  value.vars <- union(linear, names(splines))
  pat.vars <- c(names(knots), value.vars)
  iv <- data.table(id = d$id, D = as.numeric(d$event), RT = d$rt)
  if (length(knots) > 0) {
    iv[, (names(knots)) := .hal_intervals(knots, d)]
  }
  for (v in value.vars) {
    set(iv, j = v, value = as.numeric(d[[v]]))
  }
  by.id <- iv[, list(D = sum(D), RT = sum(RT)), by = c("id", pat.vars)]
  if (length(pat.vars) > 0) {
    patterns <- unique(by.id[, pat.vars, with = FALSE])
    patterns[, pat := .I]
    by.id[patterns, pat := i.pat, on = pat.vars]
  } else {
    patterns <- data.table(pat = 1L)
    by.id[, pat := 1L]
  }
  n.events <- sum(by.id$D)
  if (n.events == 0) {
    stop("The HAL model of ", name, " has no events to fit.", call. = FALSE)
  }

  # Memory guard: the design matrix has at most patterns x columns entries
  # (12 bytes each in a sparse matrix), and each fold holds a copy of part
  # of it.
  design.gb <- nrow(patterns) * nrow(columns) * 12 * 2 / 1024^3
  if (design.gb > settings$max_gb) {
    stop(
      "The HAL design of ", name, " would need about ", signif(design.gb, 2),
      " GB (", nrow(patterns), " patterns x ", nrow(columns), " basis ",
      "functions), more than hal_control$max_gb = ", settings$max_gb,
      ". Use fewer knots (cut_time, cut_one_way, cut_two_way), fewer ",
      "products (two_way, screen_two_way = TRUE), or raise max_gb.",
      call. = FALSE
    )
  }
  X <- if (length(knots) > 0 && nrow(columns) > 0) {
    .hal_design(columns, as.list(patterns[, names(knots), with = FALSE]))
  } else {
    Matrix::Matrix(0, nrow(patterns), 0, sparse = TRUE)
  }
  # Support: drop basis functions that are 1 (or 0) in fewer than a share
  # `support` of the (individual, pattern) rows, as fit.hal().
  if (nrow(columns) > 0 && settings$support > 0) {
    w <- tabulate(by.id$pat, nbins = nrow(patterns))
    share <- as.numeric(Matrix::crossprod(X, w)) / sum(w)
    keep <- share >= settings$support & share <= 1 - settings$support
    columns <- columns[which(keep)]
    X <- X[, keep, drop = FALSE]
  }
  penalty <- .hal_penalty(columns, settings, A0.name)
  # The linear terms after the basis functions: their values in each
  # pattern; penalized unless in npenalize_vars.
  n.basis <- ncol(X)
  if (length(linear) > 0) {
    X <- cbind(X, Matrix::Matrix(as.matrix(patterns[, linear, with = FALSE]), sparse = TRUE))
    penalty <- c(penalty, ifelse(linear %in% settings$npenalize_vars, 0, 1))
  }
  # The first-order splines (x - k)+ after them, penalized.
  if (nrow(hinges) > 0) {
    H <- vapply(seq_len(nrow(hinges)), function(j)
      pmax(as.numeric(patterns[[hinges$var[j]]]) - hinges$knot[j], 0), numeric(nrow(patterns)))
    X <- cbind(X, Matrix::Matrix(matrix(H, nrow = nrow(patterns)), sparse = TRUE))
    penalty <- c(penalty, rep(1, nrow(hinges)))
  }
  # The natural cubic splines after them.
  n.spline <- vapply(splines, function(sp) length(sp$knots) + 1L, integer(1))
  for (v in names(splines)) {
    X <- cbind(X, Matrix::Matrix(.hal_spline_basis(splines[[v]], patterns[[v]]), sparse = TRUE))
    penalty <- c(penalty, rep(if (v %in% settings$npenalize_vars) 0 else 1, n.spline[[v]]))
  }
  # The coefficients of the basis functions and of the linear terms, from
  # those of the columns of X.
  split.beta <- function(b) {
    beta <- b[seq_len(n.basis)]
    names(beta) <- .hal_column_names(columns, knots)
    beta.linear <- stats::setNames(b[n.basis + seq_along(linear)], linear)
    beta.hinge <- b[n.basis + length(linear) + seq_len(nrow(hinges))]
    start <- n.basis + length(linear) + nrow(hinges)
    beta.spline <- list()
    for (v in names(splines)) {
      beta.spline[[v]] <- unname(b[start + seq_len(n.spline[[v]])])
      start <- start + n.spline[[v]]
    }
    list(beta = beta, beta_linear = beta.linear, beta_hinge = beta.hinge,
         beta_spline = beta.spline)
  }

  # The patterns of the rows `rows` of by.id, with their events and time
  # at risk.
  collapse <- function(rows) {
    by.id[rows, list(D = sum(D), RT = sum(RT)), by = "pat"][RT > 0]
  }

  # No penalty: Poisson regression on the same basis (and linear terms),
  # by glm.fit(); its cross-validated loss on the same folds, for the
  # choice between variants.
  if (identical(settings$penalty, "none") && ncol(X) > 0) {
    all <- collapse(seq_len(nrow(by.id)))
    full <- .hal_glm(X[all$pat, , drop = FALSE], all$D, all$RT, settings$maxit)
    if (is.null(full)) {
      stop("The unpenalized Poisson fit (penalty = \"none\") failed for the HAL model of ",
           name, ".", call. = FALSE)
    }
    if (!full$converged) {
      warning("The unpenalized Poisson fit (penalty = \"none\") of the HAL model of ", name,
              " did not converge; use fewer knots.", call. = FALSE)
    }
    ids <- unique(by.id$id)
    losses <- vapply(folds, function(fold) {
      loss <- 0
      for (v in sort(unique(fold))) {
        test <- by.id$id %in% ids[fold == v]
        train <- collapse(which(!test))
        fit.v <- .hal_glm(X[train$pat, , drop = FALSE], train$D, train$RT, settings$maxit)
        test.rows <- by.id[which(test & by.id$RT > 0)]
        if (is.null(fit.v)) {
          loss <- loss + 1e6
          next
        }
        if (nrow(test.rows) == 0) next
        lp <- fit.v$coef[1] + as.numeric(X[test.rows$pat, , drop = FALSE] %*% fit.v$coef[-1])
        loss <- loss + .hal_loss(cbind(lp), test.rows$D, test.rows$RT) / sum(fold == v)
      }
      loss
    }, numeric(1))
    b <- split.beta(full$coef[-1])
    if (verbose) {
      message(
        "HAL model of ", name, ": ", nrow(columns), " basis functions and ",
        length(linear), " linear terms on ", nrow(patterns), " patterns, unpenalized"
      )
    }
    out <- list(
      name = name,
      vars = vars,
      knots = knots,
      columns = columns,
      intercept = unname(full$coef[1]),
      beta = b$beta,
      linear = linear,
      beta_linear = b$beta_linear,
      hinges = hinges,
      beta_hinge = b$beta_hinge,
      splines = splines,
      beta_spline = b$beta_spline,
      lambda = 0,
      lambda_cv = NA_real_,
      cv = data.table(lambda = 0, cv_loss = mean(losses)),
      cv_loss = mean(losses),
      fallback = 0L,
      converged = full$converged,
      n_patterns = nrow(patterns),
      n_events = n.events,
      settings = settings
    )
    return(structure(out, class = "hal_fit"))
  }

  # glmnet needs at least two columns, and at least one penalized one (it
  # rescales the penalty factors to sum to the number of columns): pad with
  # an empty penalized column, whose coefficient stays 0.
  pad <- ncol(X) == 1 || (ncol(X) > 0 && all(penalty == 0))
  if (pad) {
    X <- cbind(X, Matrix::Matrix(0, nrow(X), 1, sparse = TRUE))
    penalty <- c(penalty, 1)
  }

  if (ncol(X) == 0) {
    # No basis functions: a constant intensity.
    rate <- n.events / sum(by.id$RT)
    out <- list(
      name = name,
      vars = vars,
      knots = knots,
      columns = columns,
      intercept = log(rate),
      beta = numeric(),
      linear = character(),
      beta_linear = numeric(),
      lambda = NA_real_,
      lambda_cv = NA_real_,
      cv = data.table(lambda = numeric(), cv_loss = numeric()),
      cv_loss = NA_real_,
      fallback = 0L,
      n_patterns = nrow(patterns),
      n_events = n.events,
      settings = settings
    )
    return(structure(out, class = "hal_fit"))
  }

  all <- collapse(seq_len(nrow(by.id)))
  lambda <- settings$lambda
  if (!is.null(lambda)) {
    lambda <- sort(unique(lambda), decreasing = TRUE)
  }
  full <- .hal_glmnet(
    X[all$pat, , drop = FALSE],
    all$D,
    all$RT,
    penalty,
    lambda,
    settings
  )
  if (is.null(full$fit)) {
    stop("glmnet failed for the HAL model of ", name, ".", call. = FALSE)
  }
  lambda <- full$fit$lambda

  # Cross-validation over individuals, unless a single lambda is given.
  if (length(lambda) == 1) {
    cv <- data.table(lambda = lambda, cv_loss = NA_real_)
    pick <- 1L
  } else {
    ids <- unique(by.id$id)
    losses <- lapply(folds, function(fold) {
      loss <- numeric(length(lambda))
      for (v in sort(unique(fold))) {
        test <- by.id$id %in% ids[fold == v]
        train <- collapse(which(!test))
        fit.v <- .hal_glmnet(
          X[train$pat, , drop = FALSE],
          train$D,
          train$RT,
          penalty,
          lambda,
          settings
        )
        if (is.null(fit.v$fit)) {
          loss <- loss + 1e6
          next
        }
        test.rows <- by.id[which(test & by.id$RT > 0)]
        if (nrow(test.rows) == 0) {
          next
        }
        lp <- as.matrix(stats::predict(
          fit.v$fit,
          newx = X[test.rows$pat, , drop = FALSE],
          newoffset = rep(0, nrow(test.rows)),
          type = "link"
        ))
        l <- .hal_loss(lp, test.rows$D, test.rows$RT) / sum(fold == v)
        # glmnet may stop the path early: missing lambdas lose.
        if (length(l) < length(lambda)) {
          l <- c(l, rep(Inf, length(lambda) - length(l)))
        }
        loss <- loss + l
      }
      loss
    })
    cv.loss <- rowMeans(do.call(cbind, losses))
    cv <- data.table(lambda = lambda, cv_loss = cv.loss)
    pick <- which.min(cv.loss)
  }

  beta.all <- as.matrix(stats::coef(full$fit))
  beta <- beta.all[-1, pick]
  if (pad) {
    beta <- beta[-length(beta)]
  }
  b <- split.beta(beta)
  beta <- b$beta

  # relax_states: the main terms of state variables (counts and event-time
  # variables) that this fit selects are refitted unpenalized, the rest
  # penalized as before, with lambda chosen again by CV on the same folds.
  if (isTRUE(settings$relax_states) && is.null(settings$.free)) {
    state.vars <- c(settings$.count_names, settings$.T_names)
    sel <- is.na(columns$var2) & columns$var1 %in% state.vars & beta != 0
    free <- columns[sel, c("var1", "k1")]
    if (nrow(free) > 0) {
      second <- .hal_fit_one(
        d,
        vars,
        utils::modifyList(settings, list(.free = free)),
        A0.name,
        folds,
        name,
        verbose
      )
      second$relaxed <- list(
        free = paste0(free$var1, ">=", vapply(seq_len(nrow(free)), function(i) {
          signif(knots[[free$var1[i]]][free$k1[i]], 4)
        }, numeric(1))),
        lambda_first = lambda[pick],
        cv_loss_first = cv$cv_loss[pick]
      )
      if (verbose) {
        message(
          "HAL model of ", name, ": relax_states freed ", nrow(free),
          " state terms (", paste(second$relaxed$free, collapse = ", "), ")"
        )
      }
      return(second)
    }
  }

  if (verbose) {
    message(
      "HAL model of ", name, ": ", nrow(columns), " basis functions on ",
      nrow(patterns), " patterns, lambda = ", signif(lambda[pick], 3),
      " (", sum(beta != 0), " non-zero)",
      if (full$fallback > 0) paste0(", glmnet fallback ", full$fallback)
    )
  }
  out <- list(
    name = name,
    vars = vars,
    knots = knots,
    columns = columns,
    intercept = beta.all[1, pick],
    beta = beta,
    linear = linear,
    beta_linear = b$beta_linear,
    hinges = hinges,
    beta_hinge = b$beta_hinge,
    splines = splines,
    beta_spline = b$beta_spline,
    lambda = lambda,
    lambda_cv = lambda[pick],
    cv = cv,
    # The CV loss of this variant, for the choice between variants; a
    # glmnet fallback with a penalty on the unpenalized terms (3 or 4)
    # counts against it, as in fit.hal().
    cv_loss = cv$cv_loss[pick] + if (full$fallback > 2) 1e4 else 0,
    fallback = full$fallback,
    n_patterns = nrow(patterns),
    n_events = n.events,
    settings = settings
  )
  structure(out, class = "hal_fit")
}

# The natural cubic splines of `vars` (spline = list(<variable> = <df>)):
# for each, the interior knots (df - 1 quantiles of its values over
# individuals) and the boundary knots (its range), as splines::ns(x, df).
.hal_spline_specs <- function(d, vars, spline, first.row) {
  out <- list()
  for (v in vars) {
    df <- spline[[v]]
    if (!checkmate::test_count(df, positive = TRUE)) {
      stop("hal_control$spline must give a whole number of degrees of freedom (>= 1) ",
           "for each variable; ", v, " has ", format(df), ".", call. = FALSE)
    }
    x <- as.numeric(d[[v]][first.row])
    b <- splines::ns(x, df = df)
    out[[v]] <- list(
      knots = as.numeric(attr(b, "knots")),
      boundary = as.numeric(attr(b, "Boundary.knots"))
    )
  }
  out
}

# The natural cubic spline basis of `spec` at `x` (linear beyond the
# boundary knots).
.hal_spline_basis <- function(spec, x) {
  unclass(splines::ns(as.numeric(x), knots = spec$knots, Boundary.knots = spec$boundary))[
    , , drop = FALSE]
}

# Of m knots at quantiles j / (m + 1) (j = 1, ..., m), the positions of the
# ones nearest the quantiles j / (n + 1), j = 1, ..., n: about the knots that
# n quantiles would give (for event-time knots of a variant with a smaller
# cut_tk).
.hal_quantile_positions <- function(m, n) {
  if (n >= m) {
    return(seq_len(m))
  }
  unique(pmin(pmax(round(seq_len(n) * (m + 1) / (n + 1)), 1L), m))
}

# The largest cut_tk of a process: its settings and the library variants
# (named presets resolved).
.hal_max_cut_tk <- function(settings, library) {
  tk <- settings$cut_tk
  if (!is.null(library)) {
    variants <- .hal_resolve_library(library)
    tk <- max(c(tk, unlist(lapply(variants, `[[`, "cut_tk"))))
  }
  tk
}

# The log-intensity of a HAL fit in each row of `newdata`, from cumulative
# sums of its coefficients over each variable's knots (and over each pair's
# knot grid for products).
.hal_lp <- function(fit, newdata) {
  n <- nrow(newdata)
  lp <- rep(fit$intercept, n)
  for (v in names(fit$beta_linear)) {
    lp <- lp + fit$beta_linear[[v]] * as.numeric(newdata[[v]])
  }
  for (v in names(fit$beta_spline)) {
    if (any(fit$beta_spline[[v]] != 0)) {
      lp <- lp + as.numeric(.hal_spline_basis(fit$splines[[v]], newdata[[v]]) %*% fit$beta_spline[[v]])
    }
  }
  for (j in seq_along(fit$beta_hinge)) {
    if (fit$beta_hinge[j] != 0) {
      lp <- lp + fit$beta_hinge[j] *
        pmax(as.numeric(newdata[[fit$hinges$var[j]]]) - fit$hinges$knot[j], 0)
    }
  }
  if (length(fit$beta) == 0) {
    return(lp)
  }
  iv <- .hal_intervals(fit$knots, newdata)
  cols <- fit$columns
  main <- is.na(cols$var2)
  for (v in unique(cols$var1[main])) {
    sel <- main & cols$var1 == v
    b <- numeric(length(fit$knots[[v]]))
    b[cols$k1[sel]] <- fit$beta[sel]
    lp <- lp + c(0, cumsum(b))[iv[[v]] + 1L]
  }
  if (any(!main)) {
    pairs <- unique(cols[!main, c("var1", "var2")])
    for (p in seq_len(nrow(pairs))) {
      v1 <- pairs$var1[p]
      v2 <- pairs$var2[p]
      sel <- !main & cols$var1 == v1 & cols$var2 == v2
      B <- matrix(0, length(fit$knots[[v1]]) + 1, length(fit$knots[[v2]]) + 1)
      B[cbind(cols$k1[sel] + 1L, cols$k2[sel] + 1L)] <- fit$beta[sel]
      # C[a, b] = sum of B[1:a, 1:b]
      lower <- 1 * outer(seq_len(nrow(B)), seq_len(nrow(B)), ">=")
      upper <- 1 * outer(seq_len(ncol(B)), seq_len(ncol(B)), "<=")
      C <- lower %*% B %*% upper
      lp <- lp + C[cbind(iv[[v1]] + 1L, iv[[v2]] + 1L)]
    }
  }
  lp
}

# The state variables (of `state.vars`) that a HAL fit's predictions depend
# on: those with a non-zero coefficient.
.hal_state_vars <- function(fit, state.vars) {
  used <- fit$beta != 0
  vars <- unique(c(fit$columns$var1[used], fit$columns$var2[used],
                   names(fit$beta_linear)[fit$beta_linear != 0]))
  intersect(state.vars, vars[!is.na(vars)])
}

# Fit the HAL model of each process with fit = "hal" on the expanded data
# `tmp.long` (the grid rows up to tau, with counts, state variables and
# tstart). A row is at risk if it is within the individual's follow-up
# (time <= final.time) and the at-risk condition of the process holds. Its
# event indicator is whether the row is the individual's observed event of
# the process; for the censoring process (`censoring`), censorings at or
# after `tau` are not events. Returns a list named by process of list(fit), as
# .fit_cox_models() (without the hazard tables, see .hal_hazard_tables()).
.fit_hal_models <- function(
  tmp.long,
  fit_types,
  hal.names,
  at.risks,
  hal_control,
  A0.name,
  T.names,
  count.names,
  verbose,
  censoring = NULL,
  tau = NULL
) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("fit = \"hal\" requires the glmnet package.", call. = FALSE)
  }
  fits <- lapply(stats::setNames(nm = hal.names), function(name) {
    settings <- .hal_settings(hal_control, name)
    # The processes whose counts are covariates: basis I(N >= k).
    settings$.count_names <- count.names
    settings$.T_names <- T.names
    settings$.A0_name <- A0.name
    code <- fit_types[[name]][["delta"]]
    vars <- .hal_variables(fit_types[[name]][["model"]], name, T.names)
    bad.linear <- intersect(
      unlist(c(settings$linear, settings$first_order, names(settings$spline),
               lapply(hal_control$library, `[[`, "linear"),
               lapply(hal_control$library, `[[`, "first_order"),
               lapply(hal_control$library, function(v) names(v$spline)))),
      c(count.names, T.names)
    )
    if (length(bad.linear) > 0) {
      stop(
        "hal_control$linear, first_order and spline can only name baseline covariates, not the counts or ",
        "event times ", paste(bad.linear, collapse = ", "), " (model of ", name, ").",
        call. = FALSE
      )
    }
    if (!settings$penalty %in% c("lasso", "none")) {
      stop("hal_control$penalty must be \"lasso\" or \"none\".", call. = FALSE)
    }
    rows.at.risk <- tmp.long$time <= tmp.long$final.time
    if (name %in% names(at.risks)) {
      rows.at.risk <- rows.at.risk & as.logical(at.risks[[name]](tmp.long))
    }
    d <- tmp.long[
      which(rows.at.risk),
      c("id", "time", "tstart", "time.obs", "delta", vars),
      with = FALSE
    ]
    for (v in vars) {
      set(d, j = v, value = .hal_numeric(d[[v]], v, name))
    }
    d[, event := time == time.obs & delta == code]
    # A censoring at tau (or later) ends follow-up at tau and is not an
    # event of the censoring model: the TMLE uses its survival only before
    # tau, and a pile of administrative censorings at tau would otherwise
    # set the time knots and give a spike the time steps cannot fit.
    if (identical(name, censoring) && !is.null(tau)) {
      d[event & time >= tau, event := FALSE]
    }
    d[, rt := time - tstart]
    d[, c("time.obs", "delta") := NULL]

    # The folds, the same for all variants.
    ids <- unique(d$id)
    strata <- if (isTRUE(settings$event_dependent_cv)) {
      pmin(d[, list(n = sum(event)), by = "id"][match(ids, id), n], 3)
    }
    folds <- .hal_with_seed(settings$seed, {
      lapply(
        seq_len(max(1L, settings$reduce_seed_dependence)),
        function(r) .hal_folds(ids, settings$v_folds, strata)
      )
    })

    library <- hal_control$library
    if (is.null(library)) {
      library <- list(default = list())
    }
    variants <- lapply(library, function(changes) {
      settings.v <- utils::modifyList(settings, changes)
      # The variant's terms (variables) of this model, if it names them.
      vars.v <- vars
      if (!is.null(settings.v$terms[[name]])) {
        vars.v <- intersect(vars, settings.v$terms[[name]])
      }
      settings.v <- .hal_resolve_defaults(settings.v, vars.v, d)
      .hal_fit_one(
        d,
        vars.v,
        settings.v,
        A0.name,
        folds,
        name,
        verbose
      )
    })
    losses <- vapply(variants, `[[`, numeric(1), "cv_loss")
    pick <- if (all(is.na(losses))) 1L else which.min(losses)
    fit <- variants[[pick]]
    fit$variant <- if (is.null(names(library))) {
      as.character(pick)
    } else {
      names(library)[pick]
    }
    fit$variant_cv_loss <- stats::setNames(losses, names(library))
    if (verbose && length(variants) > 1) {
      message("HAL model of ", name, ": variant ", fit$variant, " chosen")
    }
    list(fit = fit)
  })
  fits
}

# The "baseline hazard" tables of HAL processes for .expand_to_grid(): the
# widths of the time grid, so that a hazard increment is dhazard *
# exp(lp), as for a Cox fit.
.hal_hazard_tables <- function(hal.names, unique.times) {
  widths <- diff(c(0, unique.times))
  lapply(stats::setNames(nm = hal.names), function(name) {
    tab <- data.table(time = unique.times, dhazard = widths)
    tab[, hazard := cumsum(dhazard)]
    setnames(tab, c("dhazard", "hazard"), paste0(c("dhazard.", "hazard."), name))
    tab
  })
}

# Evaluate `expr` with the random seed `seed` (if not NULL), restoring the
# random number state afterwards.
.hal_with_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(expr)
  }
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
  } else {
    on.exit(rm(".Random.seed", envir = globalenv()))
  }
  set.seed(seed)
  expr
}

#' @export
print.hal_fit <- function(x, ...) {
  cat("HAL hazard model of ", x$name, "\n", sep = "")
  cat(
    "  ", nrow(x$columns), " basis functions (", sum(x$beta != 0),
    " non-zero) on ", x$n_patterns, " patterns, ", x$n_events, " events\n",
    sep = ""
  )
  if (length(x$knots) > 0) {
    cat("  knots: ", paste0(names(x$knots), " ", lengths(x$knots), collapse = ", "), "\n", sep = "")
  }
  if (length(x$beta_hinge) > 0) {
    cat("  first-order splines: ", sum(x$beta_hinge != 0), " of ", length(x$beta_hinge),
        " non-zero\n", sep = "")
  }
  if (length(x$beta_spline) > 0) {
    cat("  natural cubic splines: ", paste0(names(x$beta_spline), " (df ",
        lengths(x$beta_spline), ")", collapse = ", "), "\n", sep = "")
  }
  if (length(x$beta_linear) > 0) {
    cat("  linear terms: ", paste0(names(x$beta_linear), " ", signif(x$beta_linear, 3),
                                   collapse = ", "), "\n", sep = "")
  }
  if (identical(x$settings$penalty, "none")) {
    cat("  unpenalized", if (isFALSE(x$converged)) " (did not converge)", "\n", sep = "")
  }
  if (is.finite(x$lambda_cv)) {
    cat("  lambda (CV): ", signif(x$lambda_cv, 3), "\n", sep = "")
  }
  if (!is.null(x$variant) && length(x$variant_cv_loss) > 1) {
    cat("  variant: ", x$variant, "\n", sep = "")
  }
  invisible(x)
}
