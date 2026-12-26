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

## Constraint matrix A of the separation cone {d: A d >= 0} for models of
## choices from sets of alternatives. `x` has one row per alternative
## and choice set, `chosen` indicates the alternative chosen from each
## set, and `set` identifies the choice sets. The chosen alternative must
## have maximal predictor along d among the alternatives in its set.
.choice_set_matrix <- function(x, chosen, set) {
    chosen_row <- which(chosen)[match(set, set[chosen])]
    A <- x[chosen_row[!chosen], , drop = FALSE] - x[!chosen, , drop = FALSE]
    ## Repeated rows give the same constraints
    A <- unique(A)
    rownames(A) <- NULL
    A
}

## Inputs for the default detection methods from an mlogit() fit. As for
## the other multinomial logit models, the response is all ones, and the
## estimates are not used.
##
## The separation cone is the same for every error distribution that has
## no unknown parameters, if the differences between the errors have
## positive density everywhere. So, multinomial probit models are supported
## only if all covariance parameters are held fixed.
.mlogit_inputs <- function(object) {
    .stop_unsupported_class(object, c("mlogit", "micsr"))
    ## Loads mlogit, which has the method for model.matrix()
    set <- as.character(mlogit::idx(object, 1L))
    x <- unclass(model.matrix(object))
    fixed <- attr(object$coefficients, "fixed")
    ## The parameters of the errors are after the regression parameters
    is_error_parameter <- seq_along(object$coefficients) > ncol(x)
    ## `omega` is a list of matrices only for probit models
    is_probit <- is.list(object$omega)
    if (is_probit && !all(fixed[is_error_parameter])) {
        stop("`mlogit()` fits with `probit = TRUE` are supported only if all covariance parameters are held fixed with `constPar`",
             call. = FALSE)
    }
    if (!is.null(object$rpar) || (!is_probit && any(is_error_parameter))) {
        stop("`mlogit()` fits of nested, heteroscedastic, and mixed logit models are not supported",
             call. = FALSE)
    }
    if (any(fixed[!is_error_parameter])) {
        stop("`mlogit()` fits with regression parameters held fixed are not supported",
             call. = FALSE)
    }
    ## The response is NA for alternatives that are not available
    chosen <- as.logical(model.response(object$model))
    keep <- !is.na(chosen)
    weights <- object$model[["(weights)"]]
    if (!is.null(weights)) {
        ## The weight of a choice set is the smallest among its alternatives
        keep <- keep & !(set %in% set[keep & as.vector(weights) == 0])
    }
    x <- x[keep, , drop = FALSE]
    chosen <- chosen[keep]
    set <- set[keep]
    if (!setequal(set[chosen], set) || anyDuplicated(set[chosen])) {
        stop("`mlogit()` fits are supported only if there is exactly one chosen alternative in each choice set",
             call. = FALSE)
    }
    A <- .choice_set_matrix(x, chosen, set)
    list(x = A, y = rep.int(1, nrow(A)),
         family = structure(list(family = "multinomial", link = if (is_probit) "probit" else "logit"),
                            class = "family"))
}
