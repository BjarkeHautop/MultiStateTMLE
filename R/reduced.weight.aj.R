### reduced.weight.aj.R ---
#----------------------------------------------------------------------
## Reduced clever weight  w.bar_t = E[w_t | S_{t-}]  computed per subject
## by forward Aalen-Johansen propagation over the discrete history part of
## the reduced state, conditional on the subject's own baseline covariates.
##
##   w.bar_t = R0 * p*_t(S_{t-} | L0, A0 = a) / p_t(S_{t-} | L0, A0 = a)
##
##   p  : observed law of the reduced state (q-intensities + *reduced*
##        censoring intensity, i.e. censoring modelled on S only)
##   p* : post-intervention law (q-intensities, censoring removed)
##
## Uses objects already produced by prepare.initial():
##   - P.a<aa>.<process>.<state>   state-specific q-increments (A0 = aa)
##   - P.a<aa>.cens_r.<state>      state-specific reduced censoring increments
##                                 (added by the patch in prepare.initial.patch.R)
##   - depend.matrix with s.<process> destination columns (+ time.* columns)
##   - tmp.long$state (pre-jump state index of each row), pi.A0.1, A0.obs
##
## Requires a common time grid for all ids (which prepare.initial builds via
## expand.grid). Loops over time points, vectorised over ids.
##
## NB: the weight depends on the fitted q-models (unlike the counting
## recursion for fully discrete S).
#----------------------------------------------------------------------

reduced.weight.aj <- function(tmp.long,
                              depend.matrix,
                              process.names,
                              process.types,
                              cens.process.id,
                              aa = 1,
                              intervene.A0 = TRUE,
                              cens.r.name = "cens_r",
                              verbose = FALSE) {

    P.pref <- if (intervene.A0) paste0("P.a", aa, ".") else "P."

    setkey(tmp.long, id, time)
    K.by.id <- tmp.long[, .N, by = "id"][["N"]]
    if (length(unique(K.by.id)) != 1)
        stop("reduced.weight.aj: ids do not share a common time grid (duplicated id-time rows?)")
    K <- K.by.id[1]
    ids <- unique(tmp.long[["id"]])
    n <- length(ids)

    states <- sort(unique(depend.matrix[["state"]]))
    J <- length(states)

    q.names     <- process.names[-cens.process.id]
    state.procs <- intersect(q.names, names(depend.matrix))       # jumps that move the reduced state
    terminal    <- q.names[unlist(process.types[q.names]) == "terminal"]

    ## K x n matrices: rows = time index, columns = ids (tmp.long sorted by id, time)
    km <- function(x) matrix(x, nrow = K, ncol = n)

    dL <- lapply(q.names, function(x) {
        lapply(states, function(jj) {
            col <- paste0(P.pref, x, ".", jj)
            if (col %in% names(tmp.long)) km(tmp.long[[col]]) else matrix(0, K, n)
        })
    })
    names(dL) <- q.names

    dC <- lapply(states, function(jj) {
        col <- paste0(P.pref, cens.r.name, ".", jj)
        if (!(col %in% names(tmp.long)))
            stop("reduced.weight.aj: column ", col, " missing; apply the reduced-censoring patch")
        km(tmp.long[[col]])
    })

    ## destination state of a state-moving jump, possibly depending on time
    ## through time.* columns of depend.matrix (e.g. time.Ny.1 = 1{t >= 2})
    time.vars <- grep("^time\\.", names(depend.matrix), value = TRUE)
    grid1 <- tmp.long[id == ids[1]]
    if (length(time.vars) > 0) {
        combo <- unique(grid1[, time.vars, with = FALSE])
        combo[, combo.id := .I]
        combo.r <- combo[grid1[, time.vars, with = FALSE], on = time.vars][["combo.id"]]
    } else {
        combo <- data.table(combo.id = 1L)
        combo.r <- rep(1L, K)
    }

    dest <- lapply(state.procs, function(x) {
        matrix(sapply(seq_len(nrow(combo)), function(cc) {
            sapply(states, function(jj) {
                rows <- depend.matrix[depend.matrix[["state"]] == jj]
                for (tv in time.vars) {
                    keep <- is.infinite(rows[[tv]]) | rows[[tv]] == combo[[tv]][cc]
                    if (any(keep)) rows <- rows[keep]
                }
                to <- match(rows[[paste0("s.", x)]][1], states)
                if (is.na(to)) match(jj, states) else to          # no destination: stays
            })
        }), nrow = J)
    })
    names(dest) <- state.procs

    ## subject's own (pre-jump) state at each row
    st <- km(match(tmp.long[["state"]], states))
    if (anyNA(st)) stop("reduced.weight.aj: some rows have a state not in depend.matrix")

    ## initial state distribution: point mass at the subject's first state
    p <- matrix(0, n, J)
    p[cbind(seq_len(n), st[1, ])] <- 1
    ps <- p
    w <- matrix(NA_real_, K, n)

    for (r in seq_len(K)) {

        own <- cbind(seq_len(n), st[r, ])
        w[r, ] <- ifelse(p[own] > 0, ps[own] / p[own], 0)      # predictable: before events at t_r

        stay.p <- p; stay.ps <- ps
        in.p <- matrix(0, n, J); in.ps <- matrix(0, n, J)

        for (jpos in seq_len(J)) {
            for (x in q.names) {
                inc <- dL[[x]][[jpos]][r, ]
                if (!any(inc != 0)) next
                stay.p[, jpos]  <- stay.p[, jpos]  - p[, jpos]  * inc
                stay.ps[, jpos] <- stay.ps[, jpos] - ps[, jpos] * inc
                if (x %in% terminal) next                        # absorbed
                to <- if (x %in% state.procs) dest[[x]][jpos, combo.r[r]] else jpos
                in.p[, to]  <- in.p[, to]  + p[, jpos]  * inc
                in.ps[, to] <- in.ps[, to] + ps[, jpos] * inc
            }
            ## reduced censoring removes mass under the observed law only
            stay.p[, jpos] <- stay.p[, jpos] - p[, jpos] * dC[[jpos]][r, ]
        }

        p  <- pmax(stay.p, 0)  + in.p
        ps <- pmax(stay.ps, 0) + in.ps
    }

    if (intervene.A0) {
        R0 <- with(tmp.long, (A0.obs == aa) / (pi.A0.1^(aa == 1) * (1 - pi.A0.1)^(aa == 0)))
        wname <- paste0("clever.weight.a", aa, "_reduced")
    } else {
        R0 <- 1
        wname <- "clever.weight_reduced"
    }

    tmp.long[, (wname) := R0 * as.vector(w) * (time <= final.time)]

    if (verbose) {
        full.name <- if (intervene.A0) paste0("clever.weight.a", aa) else "clever.weight"
        print(summary(tmp.long[time <= final.time & get(wname) > 0,
                               get(wname) / get(full.name)]))
    }

    return(tmp.long)
}

######################################################################
### reduced.weight.aj.R ends here
