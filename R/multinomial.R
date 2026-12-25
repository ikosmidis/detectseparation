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

## Model frame of a fit from nnet::multinom(), brglm2::brmultinom() or
## brglm2::bracl(), including any weights. model.frame() omits the
## weights for "multinom" objects without a stored model frame.
.multinomial_frame <- function(object) {
    if (!is.null(object$model)) {
        return(object$model)
    }
    mf <- object$call
    keep <- match(c("data", "subset", "weights", "na.action", "offset"), names(mf), 0L)
    mf <- mf[c(1L, keep)]
    mf[[1L]] <- quote(stats::model.frame)
    mf$formula <- object$terms
    mf$drop.unused.levels <- inherits(object, "brmultinom")
    eval(mf, environment(object$terms))
}

## Constraint matrix A of the separation cone {d: A d >= 0} for
## multinomial logit models. The score of category j at x is sum_l
## E[j, l] x^T beta_l, with the parameters stacked by l. If parallel,
## only the parameters of the first column of x depend on l.
## `observed` indicates the positive counts, with one column per
## category.  Each category observed at x must have maximal score, so
## there is a row for the difference between its score and that of
## every other category.
.comparison_matrix <- function(x, observed, E, parallel = FALSE) {
    categories <- seq_len(ncol(observed))
    blocks <- list()
    for (j in categories) {
        ## Repeated rows give the same constraints
        xj <- unique(x[observed[, j], , drop = FALSE])
        for (k in categories[-j]) {
            contrast <- E[j, , drop = FALSE] - E[k, , drop = FALSE]
            blocks[[length(blocks) + 1L]] <- if (parallel) {
                cbind(kronecker(contrast, xj[, 1L, drop = FALSE]),
                      sum(contrast) * xj[, -1L, drop = FALSE])
            } else {
                kronecker(contrast, xj)
            }
        }
    }
    do.call("rbind", blocks)
}

## Inputs for the default detection methods from a multinomial logit fit.
## With an all-ones response, the binomial separation cone for the
## constraint matrix is the separation cone of the multinomial model. The
## estimates are not used. The columns have the names and order of the
## coefficients in the variance-covariance matrix of the fit.
.multinomial_inputs <- function(object) {
    supported <- c("multinom", "nnet", "bracl", "brmultinom", "brglmFit", "glm")
    unsupported <- setdiff(class(object), supported)
    if (length(unsupported) > 0L) {
        stop("objects of class ", paste(sQuote(unsupported, FALSE), collapse = ", "),
             " are not supported", call. = FALSE)
    }
    is_bracl <- inherits(object, "bracl")
    parallel <- is_bracl && isTRUE(object$parallel)
    mf <- .multinomial_frame(object)
    x <- model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
    if (is_bracl) {
        ## bracl() adds an intercept if there is none
        intercept <- match("(Intercept)", colnames(x), nomatch = 0L)
        x <- if (intercept == 0L) cbind("(Intercept)" = 1, x) else
            cbind(x[, intercept, drop = FALSE], x[, -intercept, drop = FALSE])
    }
    y <- model.response(mf, "any")
    if (is.matrix(y)) {
        if (isTRUE(object$censored)) {
            stop("multinomial models with censored responses are not supported", call. = FALSE)
        }
        observed <- y > 0
        categories <- colnames(y)
        if (is.null(categories)) {
            categories <- seq_len(ncol(y))
        }
    } else {
        categories <- object$lev
        observed <- outer(as.character(y), categories, "==")
    }
    weights <- model.weights(mf)
    if (!is.null(weights)) {
        observed <- observed & as.vector(weights) > 0
    }
    ncat <- length(categories)
    if (is_bracl) {
        ## log(pi_j / pi_K) is the sum of the adjacent-category logits j, ..., K - 1
        reference <- ncat
        E <- outer(seq_len(ncat), seq_len(ncat - 1L), "<=") + 0
    } else {
        reference <- if (is.null(object$ref)) 1L else object$ref
        E <- diag(ncat)[, -reference, drop = FALSE]
    }
    A <- .comparison_matrix(x, observed, E, parallel = parallel)
    nonreference <- categories[-reference]
    if (parallel) {
        colnames(A) <- c(paste(nonreference, colnames(x)[1L], sep = ":"), colnames(x)[-1L])
    } else if (inherits(object, "multinom") && length(object$lev) == 2L) {
        colnames(A) <- colnames(x)
    } else {
        colnames(A) <- paste(rep(nonreference, each = ncol(x)),
                             rep(colnames(x), ncat - 1L), sep = ":")
        if (is_bracl) {
            by_variable <- t(matrix(seq_len(ncol(A)), ncol(x), ncat - 1L))
            A <- A[, c(by_variable), drop = FALSE]
        }
    }
    link <- if (is_bracl) "adjacent-category logit" else "logit"
    list(x = A, y = rep.int(1, nrow(A)),
         family = structure(list(family = "multinomial", link = link), class = "family"))
}
