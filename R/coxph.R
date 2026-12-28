# Copyright (C) 2026- Ioannis Kosmidis

#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 2 or 3 of the License
#  (at your option).
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  A copy of the GNU General Public License is available at
#  http://www.r-project.org/Licenses/

## Constraint matrix A of the separation cone {d: A d >= 0} for Cox
## proportional hazards models. `x` has one row per observation. An
## observation is at risk at the event times in (`start`, `stop`], and has
## an event at `stop` if `event`. Along d, the predictor of each observation
## with an event must be at least that of every other observation at risk
## at the time of the event. If `exact`, this is required only against the
## observations without an event at that time.
##
## Most of these comparisons follow from others. If an observation with an
## event at the next event time is at risk at the current one, then the
## comparisons at the next event time carry over through it. The events at
## the current event time are then compared only with such observations,
## and with the observations that are at risk for the last time. Otherwise,
## they are compared with all observations at risk.
.risk_set_matrix <- function(x, start, stop, event, exact) {
    times <- sort(unique(stop[event]))
    ## The first and the last event time at which each observation is at risk
    first <- findInterval(start, times) + 1L
    last <- findInterval(stop, times)
    ## Observations that are at risk for the last time, without an event
    leaving <- which(!event & first <= last)
    ## Events that are at risk at the previous event time
    linked <- which(event & first < last)
    other <- c(leaving, linked)
    time <- c(last[leaving], last[linked] - 1L)
    ## Event times whose comparisons do not carry over from the next one
    for (k in setdiff(seq_along(times[-1L]), last[linked] - 1L)) {
        staying <- which(first <= k & last > k)
        other <- c(other, staying)
        time <- c(time, rep.int(k, length(staying)))
    }
    event_rows <- which(event)
    events <- split(event_rows, last[event_rows])
    A_tied <- NULL
    if (!exact) {
        ## Tied events have equal predictors, so the first of them is enough
        ## in the comparisons with the other observations
        first_event <- vapply(events, `[`, 1L, FUN.VALUE = 1L)
        tied <- setdiff(event_rows, first_event)
        same <- first_event[last[tied]]
        A_tied <- rbind(x[same, , drop = FALSE] - x[tied, , drop = FALSE],
                        x[tied, , drop = FALSE] - x[same, , drop = FALSE])
        events <- as.list(first_event)
    }
    with_event <- events[time]
    rbind(x[unlist(with_event), , drop = FALSE] -
          x[rep.int(other, lengths(with_event)), , drop = FALSE],
          A_tied)
}

## Inputs for the default detection methods from a coxph() or clogit() fit.
## As for the other models with related likelihoods, the response is all
## ones, and the estimates are not used.
##
## The separation cone is the same for the Breslow and the Efron
## approximations for tied events, which differ only in positive constants
## in the partial likelihood.
.coxph_inputs <- function(object) {
    .stop_unsupported_class(object, c("clogit", "coxph"))
    ## Loads survival, which has the methods for model.frame() and
    ## model.matrix()
    strata <- survival::untangle.specials(object$terms, "strata")$vars
    if (!is.null(attr(object$terms, "specials")$tt)) {
        stop("`coxph()` fits with `tt()` terms are not supported", call. = FALSE)
    }
    mf <- model.frame(object)
    y <- model.response(mf)
    if (isTRUE(object$timefix)) {
        ## coxph() treats times that differ by rounding error as tied
        y <- survival::aeqSurv(y)
    }
    x <- model.matrix(object)
    n <- nrow(x)
    ## The response has the start of the time at risk only for (start, stop]
    ## data. Its last two columns are the time and the status
    start <- if (attr(y, "type") == "counting") y[, 1L] else rep.int(-Inf, n)
    stop <- y[, ncol(y) - 1L]
    event <- y[, ncol(y)] == 1
    stratum <- if (length(strata)) interaction(mf[strata], drop = TRUE) else rep.int(1L, n)
    exact <- object$method == "exact"
    A <- lapply(split(seq_len(n), stratum), function(rows) {
        .risk_set_matrix(x[rows, , drop = FALSE], start[rows], stop[rows], event[rows], exact)
    })
    ## Repeated rows give the same constraints
    A <- unique(do.call(rbind, A))
    rownames(A) <- NULL
    is_clogit <- inherits(object, "clogit")
    list(x = A, y = rep.int(1, nrow(A)),
         family = structure(list(family = if (is_clogit) "conditional logistic" else "Cox",
                                 link = if (is_clogit) "logit" else "log"),
                            class = "family"))
}
