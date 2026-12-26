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

## Constraint matrix A of the separation cone {d: A d >= 0} for
## Plackett-Luce models with ties. A ranking is a sequence of choices
## of a set of items from a set of alternatives. The probability of
## choosing the set S is proportional to f(S) in ?PlackettLuce. The
## predictor log f(S) is the mean of the log-worths of the items in S,
## multiplied by the adherence of the ranker, plus the log of the
## parameter for ties of order |S|. The possible choices are the sets
## with sizes in `ties`, and sets of size ties[1] have no parameter. The
## chosen set must have maximal predictor along d.
##
## Not all alternatives are needed. The comparisons with sets of the
## same size hold if and only if no chosen item has smaller log-worth
## than one that is not chosen. Then, the best choices of other sizes are
## either subsets of the chosen set or contain it.
.choice_matrix <- function(rankings, ties, adherence) {
    n_items <- ncol(rankings)
    n_parameters <- n_items + length(ties) - 1L
    ## Coefficients of the parameters in log f(set)
    predictor <- function(set, a) {
        out <- numeric(n_parameters)
        out[set] <- a / length(set)
        tie <- match(length(set), ties[-1L], nomatch = 0L)
        out[n_items + tie[tie > 0L]] <- 1
        out
    }
    subsets <- function(set, size) {
        ## combn(set, size) is different if set is a single integer
        lapply(utils::combn(length(set), size, simplify = FALSE), function(i) set[i])
    }
    preferred <- matrix(FALSE, n_items, n_items)
    comparisons <- list()
    ## Repeated rankings give the same constraints
    distinct <- !duplicated(cbind(adherence, rankings))
    for (i in which(distinct)) {
        ranks <- rankings[i, ]
        for (rank in seq_len(max(ranks))) {
            chosen <- which(ranks == rank)
            others <- which(ranks > rank)
            preferred[chosen, others] <- TRUE
            size <- length(chosen)
            for (alternative_size in ties[ties != size & ties <= size + length(others)]) {
                alternatives <- if (alternative_size < size) {
                    subsets(chosen, alternative_size)
                } else {
                    lapply(subsets(others, alternative_size - size),
                           function(set) c(chosen, set))
                }
                chosen_predictor <- predictor(chosen, adherence[i])
                comparisons <- c(comparisons, lapply(alternatives, function(set)
                    chosen_predictor - predictor(set, adherence[i])))
            }
        }
    }
    pairs <- which(preferred, arr.ind = TRUE)
    A <- matrix(0, nrow(pairs), n_parameters)
    A[cbind(seq_len(nrow(pairs)), pairs[, 1L])] <- 1
    A[cbind(seq_len(nrow(pairs)), pairs[, 2L])] <- -1
    unique(rbind(A, do.call("rbind", comparisons)))
}

## Inputs for the default detection methods from a PlackettLuce object.
## As for multinomial logit models, the response is all ones. The
## estimates, pseudo-rankings, and any normal prior are not used. The
## parameters are the log-worths relative to the first item, which is
## the default in the coef() method, and the log tie parameters.
.plackett_luce_inputs <- function(object) {
    .stop_unsupported_class(object, "PlackettLuce")
    if (!is.null(object$gamma)) {
        stop("Plackett-Luce models with estimated adherence are not supported", call. = FALSE)
    }
    rankings <- unclass(object$rankings)
    adherence <- if (is.null(object$adherence)) rep.int(1, nrow(rankings)) else
        object$adherence[object$ranker]
    A <- .choice_matrix(rankings, object$ties, adherence)
    colnames(A) <- names(object$coefficients)
    list(x = A[, -1L, drop = FALSE], y = rep.int(1, nrow(A)),
         family = structure(list(family = "Plackett-Luce", link = "log"), class = "family"))
}
