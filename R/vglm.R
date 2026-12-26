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

## Inputs for the default detection methods from a vglm() fit for a
## categorical response. As for multinomial logit models, the response is
## all ones, and the estimates are not used.
##
## The model matrix has one row per observation i and predictor l, and
## accounts for any constraints on the parameters and covariates that vary
## by category (argument `xij`). Its column names are the names of the
## coefficients.
##
## For multinomial() and acat(), the log-probability of category j is
## sum_l E[j, l] eta_il, up to a constant that does not depend on j. Each
## observed category must have maximal log-probability along the
## separating directions.
##
## For sratio() and cratio(), predictor l is for the binary response of
## stopping at category l, given that the response is l or higher (or at
## l + 1, given that it is l + 1 or lower, if `reverse = TRUE`). The
## success is stopping for sratio() and not stopping for cratio(). Hence,
## the likelihood is the product of binomial likelihoods.
.vglm_inputs <- function(object) {
    .stop_unsupported_class(object, "vglm")
    model <- object@family@vfamily[1L]
    if (!isTRUE(model %in% c("multinomial", "acat", "sratio", "cratio"))) {
        stop("`vglm()` fits with family ", sQuote(model, FALSE), " are not supported",
             call. = FALSE)
    }
    is_ratio <- model %in% c("sratio", "cratio")
    links <- if (is_ratio) {
        c(logitlink = "logit", probitlink = "probit", clogloglink = "cloglog",
          cauchitlink = "cauchit")
    } else {
        c(multilogitlink = "logit", loglink = "logit")
    }
    vgam_link <- unique(unname(object@misc$link))
    if (!isTRUE(all(vgam_link %in% names(links)))) {
        stop("`vglm()` fits with family ", sQuote(model, FALSE), " and link ",
             paste(sQuote(vgam_link, FALSE), collapse = ", "), " are not supported",
             call. = FALSE)
    }
    if (length(object@x) == 0L || length(object@y) == 0L) {
        stop("`vglm()` fits with `x.arg = FALSE` or `y.arg = FALSE` are not supported",
             call. = FALSE)
    }
    x <- VGAM::model.matrixvlm(object, type = "vlm")
    observed <- unname(object@y > 0)
    ncat <- ncol(observed)
    categories <- seq_len(ncat)
    predictors <- seq_len(ncat - 1L)
    ## Rows of x for predictor l and the observations in `inds`
    rows <- function(l, inds) {
        x[(which(inds) - 1L) * length(predictors) + l, , drop = FALSE]
    }
    blocks <- list()
    if (is_ratio) {
        reverse <- isTRUE(object@misc$reverse)
        sign <- if (model == "sratio") 1 else -1
        for (l in predictors) {
            stop_at <- if (reverse) l + 1L else l
            further <- if (reverse) categories < stop_at else categories > stop_at
            stopped <- observed[, stop_at]
            continued <- rowSums(observed[, further, drop = FALSE]) > 0
            blocks <- c(blocks, list(sign * rows(l, stopped), -sign * rows(l, continued)))
        }
    } else {
        if (model == "multinomial") {
            reference <- object@extra$use.refLevel
            E <- diag(ncat)[, -reference, drop = FALSE]
            if (isTRUE(object@family@infos()$sumcon)) {
                ## The predictors add to zero over all categories
                E[reference, ] <- -1
            }
        } else {
            ## The predictors are the logits of l + 1 versus l, or l versus l + 1
            E <- outer(categories, predictors, if (isTRUE(object@misc$reverse)) "<=" else ">") + 0
        }
        for (j in categories) {
            for (k in categories[-j]) {
                contrast <- E[j, ] - E[k, ]
                blocks[[length(blocks) + 1L]] <-
                    Reduce("+", lapply(predictors, function(l) contrast[l] * rows(l, observed[, j])))
            }
        }
    }
    ## Repeated rows give the same constraints
    A <- unique(do.call("rbind", blocks))
    rownames(A) <- NULL
    type <- c(multinomial = "", acat = "adjacent-category ", sratio = "stopping-ratio ",
              cratio = "continuation-ratio ")
    link <- paste0(type[[model]], links[[vgam_link]])
    list(x = A, y = rep.int(1, nrow(A)),
         family = structure(list(family = "multinomial", link = link), class = "family"))
}
