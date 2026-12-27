# Copyright (C) 2022- Florian Schwendinger, Ioannis Kosmidis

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

#' Classify maximum likelihood estimates of regression parameters
#'
#' Check whether a finite likelihood maximizer exists in binomial- and
#' Poisson-response generalized linear models, and in models with related
#' likelihoods, such as multinomial logit models (baseline-category logit
#' models), discrete choice models, sequential models for ordinal
#' responses, models for paired comparisons, and Plackett-Luce models for
#' rankings.
#' [detect_infinite_estimates()] can be used as a pre-fit method for
#' [glm()] or applied to a fitted model object. Individual parameter
#' estimates are classified as finite, diverging to positive or negative
#' infinity, or indeterminate.
#'
#' @inheritParams stats::glm.fit
#'
#' @aliases detectInfiniteEstimates
#'
#' @param x a design matrix of dimension `n * p`, or an object of class
#'     `"glm"`, `"multinom"`, `"brmultinom"`, `"bracl"`, `"vglm"`,
#'     `"mlogit"`, or `"PlackettLuce"`.
#' @param y a response vector of length `n`, or for binomial models a
#'     two-column matrix of success and failure counts.
#' @param weights an optional numeric vector of prior observation weights.
#'     With `NULL`, every observation has prior weight one.
#' @param control a list of parameters controlling separation
#'     detection and estimate classification. See
#'     [detect_separation_control()] for the numerical tolerance and
#'     solver settings.
#' @param family a [binomial()], [quasibinomial()], [poisson()], or
#'     [quasipoisson()] family object. Other families, including the
#'     default, are an error.
#' @param start currently not used.
#' @param mustart currently not used.
#' @param etastart currently not used.
#' @param singular.ok logical. If `FALSE`, a singular model is an
#'     error.
#' @param ... arguments used to form the default `control` argument, if
#'     it is not supplied. They are ignored otherwise.
#'
#'
#' @details
#'
#' The classifications describe parameter values along
#' likelihood-maximizing sequences. Finite means bounded along every
#' such sequence, and divergence to positive or negative infinity also
#' holds along every such sequence.  Indeterminate means that any
#' prescribed sequence of real parameter values can be realized along
#' a likelihood-maximizing sequence.
#'
#' See [detect_separation()] for the separation cones, inverse-link
#' assumptions, log-binomial feasibility, uniqueness of finite limits,
#' handling of zero effective observation weights and aliasing,
#' distinctions between indeterminate, aliased, and numerically
#' unresolved results, and warnings about nearly collinear columns.
#' Linear combinations of the original parameters can be classified using [classify_linear_combination()]. See
#' Kosmidis (2026, Sections 3 and 6.1) for the corresponding
#' theoretical results.
#'
#' For log-binomial models, geometric separation can coexist with a
#' finite likelihood maximizer. The global finiteness check uses the
#' linear program of Schwendinger et al. (2021), and coefficient
#' classifications use the same likelihood recession cone, through
#' ROI. For the other supported links, the global check uses the
#' linear programming methods of Konis (2007) with the selected
#' implementation.
#'
#' For Poisson-response models, each positive response is represented
#' internally by one success and one failure, and each zero response
#' by one failure. The resulting binomial cone is used for global
#' detection and coefficient classification, retaining the original
#' Poisson family.
#'
#' The links that can be specified in `family` are `"logit"`,
#' `"probit"`, `"cauchit"`, `"cloglog"`, and `"log"` for binomial
#' models, and `"log"` for Poisson models. Apart from `"log"` link for
#' binomial families, the classification is the same for all links
#' that satisfy the inverse-link assumptions in
#' [detect_separation()]. Hence, for other such links, the
#' classification can be obtained using `family = binomial()` or
#' `family = poisson()`.
#'
#' The [quasibinomial()] and [quasipoisson()] families are handled as
#' the corresponding binomial and Poisson models.
#'
#' [detect_infinite_estimates()] can be passed directly as a method to
#' the [glm()] function. See the examples. It is a generic function,
#' whose default method takes a design matrix and a response vector, and
#' is the one used by [glm()].
#'
#' The method for objects of class `"glm"` takes the model matrix,
#' response, prior weights, offset, and family from a fitted model, and
#' gives the same results as refitting it with `method =
#' "detect_infinite_estimates"`. The estimates in the object are not used, so
#' the fit need not have converged. Fits from [brglm2::brglm_fit()],
#' [brglm2::mdyplFit()], and the \pkg{brglm} R package are also
#' supported, and the results refer to the maximum likelihood estimates
#' of the same model. Objects of classes that inherit from `"glm"` and are
#' not mentioned in [detect_separation()] are an error.
#'
#' The methods for multinomial logit models (baseline-category logit
#' models) and adjacent-category logit models fitted with
#' [nnet::multinom()], [brglm2::brmultinom()], [brglm2::bracl()] or
#' [VGAM::vglm()], for discrete choice models fitted with
#' [mlogit::mlogit()], for sequential models for ordinal responses fitted with
#' [VGAM::vglm()], and for Plackett-Luce models fitted with
#' [PlackettLuce::PlackettLuce()] are described in [detect_separation()]. For these models, separation
#' is equivalent to the absence of a finite maximizing parameter vector.
#'
#' [detectInfiniteEstimates()] is an alias for
#' [detect_infinite_estimates()].
#'
#' @return
#'
#' A list of class `"detect_infinite_estimates"`, also inheriting from
#' `"glm"` and `"lm"` when used as a [glm()] method. The common output
#' components are described in the Value section of
#' [detect_separation()].  Here `outcome` is `TRUE` if no finite
#' maximizing parameter vector exists in the retained
#' parameterization, `FALSE` if finiteness is established, and `NA` if
#' the decision remains unresolved. A `TRUE` outcome means that at
#' least one parameter estimate is diverging or indeterminate. Note
#' that individual classifications can remain unresolved if their
#' classification calculations fail.
#'
#' When coefficient classifications are available, [coef()] extracts
#' their numeric flags. A flag of `0` indicates a finite
#' classification. Use `control = detect_separation_control(classify = FALSE)`
#' to request only the global finiteness check.
#'
#' @author Ioannis Kosmidis \[aut, cre\]
#'     \email{ioannis.kosmidis@warwick.ac.uk}, Florian Schwendinger
#'     \[aut\] \email{FlorianSchwendinger@gmx.at}, Dirk Schumacher
#'     \[aut\] \email{mail@dirk-schumacher.net}, Kjell Konis \[ctb\]
#'     \email{kjell.konis@me.com}
#'
#' @seealso [glm()], [detect_separation()], [classify_linear_combination()],
#'     [check_infinite_estimates()], [brglm2::brglm_fit()]
#'
#' @references
#'
#' Silvapulle, M. J. (1981).
#' On the Existence of Maximum Likelihood Estimators for the Binomial Response Models.
#' Journal of the Royal Statistical Society. Series B (Methodological), 43(3), 310–313.
#' <https://www.jstor.org/stable/2984941>
#'
#' Konis K. (2007). *Linear Programming Algorithms for Detecting
#' Separated Data in Binary Logistic Regression
#' Models*. DPhil. University of Oxford.
#' <https://ora.ox.ac.uk/objects/uuid:8f9ee0d0-d78e-4101-9ab4-f9cbceed2a2a>
#'
#' Konis K. (2013). safeBinaryRegression: Safe Binary Regression. R
#' package version 0.1-3.
#' <https://CRAN.R-project.org/package=safeBinaryRegression>
#'
#' Kosmidis I. and Firth D. (2021). Jeffreys-prior penalty, finiteness
#' and shrinkage in binomial-response generalized linear
#' models. *Biometrika*, **108**, 71–82. \doi{10.1093/biomet/asaa052}
#'
#' Kosmidis I (2026). Classifying maximum likelihood estimates of
#' linear combinations in binomial and Poisson
#' regression. *arXiv*:2612.17104,
#' \url{https://arxiv.org/abs/2612.17104}.
#'
#' Schwendinger, F., Grün, B. & Hornik, K. (2021). A comparison of
#' optimization solvers for log binomial regression including conic
#' programming.  *Computational Statistics*, **36**,
#' 1721–1754. \doi{10.1007/s00180-021-01084-5}
#'
#'
#' @examples
#'
#' # The classical example given in Silvapulle (1981) can be utilized
#' # to show that for the log-binomial model there exist data allocations
#' # which are separated but produce finite estimates.
#'
#' data("silvapulle1981", package = "detectseparation")
#'
#' # Geometric separation and finite estimates can coexist in a log-binomial model.
#' sep <- glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
#'            method = "detect_separation")
#' inf <- update(sep, method = "detect_infinite_estimates")
#' sep$outcome  # TRUE: the data are geometrically separated
#' inf$outcome  # FALSE: a finite likelihood maximizer exists
#' coef(inf)    # Both estimates are classified as finite
#'
#' # A group with only zero counts has a log-rate estimate diverging
#' # to -Inf.
#' counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
#' glm(y ~ group, data = counts, family = poisson(),
#'     method = "detect_infinite_estimates")
#'
#' # The same results from a fitted model
#' counts_ml <- glm(y ~ group, data = counts, family = poisson())
#' detect_infinite_estimates(counts_ml)
#'
#' @export
detect_infinite_estimates <- function(x, ...) {
    UseMethod("detect_infinite_estimates")
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.default <- function(x, y, weights = NULL,
                                              start = NULL, etastart = NULL,  mustart = NULL,
                                              offset = NULL, family = gaussian(),
                                              control = list(...), intercept = TRUE, singular.ok = TRUE,
                                              ...) {
    .stop_no_method(x)
    poisson_family <- .supported_response_family(family) == "poisson"
    if (poisson_family) {
        y <- .poisson_pseudo_response(y)
    }
    nobs <- NROW(y)
    if (is.null(weights)) {
        weights <- rep.int(1, nobs)
    }
    if (is.null(offset)) {
        offset <- rep.int(0, nobs)
    }
    out <- .detect_infinite_estimates(x = x, y = y, weights = weights, start = start,
                                      etastart = etastart,  mustart = mustart,
                                      offset = offset, family = family, control = control,
                                      intercept = intercept, singular.ok = singular.ok,
                                      log_link = !poisson_family && isTRUE(family$link == "log"))
    .warn_collinearity(out$parameterization, out$checks, out$control$tolerance)
    out$checks <- NULL
    out$converged <- !is.na(out$outcome)
    class(out) <- out$class <- "detect_infinite_estimates"
    out
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.glm <- function(x, control = list(...), ...) {
    inputs <- .glm_inputs(x)
    detect_infinite_estimates.default(x = inputs$x, y = inputs$y, weights = inputs$weights,
                                      offset = inputs$offset, family = inputs$family,
                                      control = control, intercept = inputs$intercept)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.multinom <- function(x, control = list(...), ...) {
    inputs <- .multinomial_inputs(x)
    out <- detect_infinite_estimates.default(x = inputs$x, y = inputs$y, family = binomial(),
                                             control = control)
    out$family <- inputs$family
    out
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.brmultinom <- detect_infinite_estimates.multinom

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.PlackettLuce <- function(x, control = list(...), ...) {
    inputs <- .plackett_luce_inputs(x)
    out <- detect_infinite_estimates.default(x = inputs$x, y = inputs$y, family = binomial(),
                                             control = control)
    out$family <- inputs$family
    out
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.vglm <- function(x, control = list(...), ...) {
    inputs <- .vglm_inputs(x)
    out <- detect_infinite_estimates.default(x = inputs$x, y = inputs$y, family = binomial(),
                                             control = control)
    out$family <- inputs$family
    out
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.mlogit <- function(x, control = list(...), ...) {
    inputs <- .mlogit_inputs(x)
    out <- detect_infinite_estimates.default(x = inputs$x, y = inputs$y, family = binomial(),
                                             control = control)
    out$family <- inputs$family
    out
}

#' @method print detect_infinite_estimates
#' @export
print.detect_infinite_estimates <- function(x, digits = max(5L, getOption("digits") - 3L), ...) {
    cat("Implementation:", x$control$implementation, "| ")
    if (identical(x$control$implementation, "ROI")) {
        cat("Solver:", x$control$solver, "\n")
    }
    else {
        cat("Linear program:", x$control$linear_program, "| Purpose:", x$control$purpose, "\n")
    }
    .print_family(x$family)
    cat("Infinite estimates:", x$outcome, "\n")
    if (!is.null(x$coefficients)) {
                cat("Existence of maximum likelihood estimates\n")

        coefs <- coefficients(x)
        display <- format(coefs, digits = digits, trim = TRUE)

        labels <- c(aliased = "NA(A)",
                    indeterminate = "NA(ID)",
                    unresolved = "NA(UR)")
        missing <- is.na(coefs)
        display[missing] <- unname(labels[x$classification[missing]])

        print(display, quote = FALSE, right = TRUE)
        cat("0: finite value, Inf: infinity, -Inf: -infinity, ",
            "NA(A): aliased, NA(ID): indeterminate, NA(UR): unresolved\n",
            sep = "")
    }
    invisible(x)
}

## Workhorse function
.detect_infinite_estimates <- function(x, y, weights = NULL,
                                       start = NULL, etastart = NULL,  mustart = NULL,
                                       offset = NULL, family = gaussian(),
                                       control = list(), intercept = TRUE, singular.ok = TRUE,
                                       log_link = FALSE, coefficient_lps = TRUE) {
    control <- do.call("detect_separation_control", control)
    if (log_link) {
        control$implementation <- "ROI"
        lp <- dielb_ROI
    } else {
        lp <- getNamespace("detectseparation")[[paste("separator", control$implementation, sep = "_")]]
    }
    # ensure x is a matrix
    x <- as.matrix(x)
    betas_names_all <- if (is.null(colnames(x))) make.names(seq_len(NCOL(x))) else colnames(x)
    #
    nobs <- NROW(y)
    nvars <- ncol(x)
    find_coefficients <- nvars > 0L && coefficient_lps && control$classify &&
        (control$implementation == "ROI" || control$purpose == "find")
    if (is.null(weights)) {
        weights <- rep.int(1, nobs)
    }
    # Indexing would otherwise drop or recycle rows without an error
    if (nrow(x) != nobs || length(weights) != nobs) {
        stop("`y` and `weights` must have one response and one weight per row of `x`",
             call. = FALSE)
    }
    if (missingOffset <- is.null(offset)) {
        offset <- rep.int(0, nobs)
    }
    # Initialize as prescribed in family
    eval(family$initialize)
    # Initialization can change weights, for example for zero binomial totals.
    # Only observations with positive effective weight determine the rank.
    keep <- weights > 0
    x <- x[keep, , drop = FALSE]
    y <- y[keep]
    # Detect aliasing
    estimable <- seq_len(nvars)
    rank_tolerance <- 1e-7
    column_scale <- .column_scales(x)
    x_scaled <- sweep(x, 2L, column_scale, "/")
    qrx <- qr(x_scaled, tol = rank_tolerance)
    rank <- qrx$rank
    is_full_rank <- rank == nvars
    if (!singular.ok && !is_full_rank) {
        stop("singular fit encountered")
    }
    if (log_link) {
        intercept_residuals <- qr.resid(qrx, rep.int(1, nrow(x)))
        has_intercept <- isTRUE(all(abs(intercept_residuals) <= rank_tolerance))
        if (!has_intercept) {
            warning("The finiteness check and classifications for a log-binomial ",
                    "model without an intercept assume a finite ",
                    "log-likelihood at some finite coefficient vector.",
                    call. = FALSE)
        }
    }
    relative_residuals <- .relative_residuals(x_scaled, qrx)
    names(relative_residuals) <- betas_names_all
    aliased <- integer()
    if (!isTRUE(is_full_rank)) {
        aliased <- qrx$pivot[seq.int(rank + 1L, nvars)]
        x <- x[, -aliased, drop = FALSE]
        x_scaled <- x_scaled[, -aliased, drop = FALSE]
        estimable <- estimable[-aliased]
    }
    # Compute dependencies in scaled coordinates, in original column order.
    scaled_alias <- matrix(0, rank, length(aliased),
                           dimnames = list(betas_names_all[estimable],
                                           betas_names_all[sort(aliased)]))
    alias <- scaled_alias
    if (rank > 0L && length(aliased) > 0L) {
        R <- qr.R(qrx)
        dependency <- backsolve(R[seq_len(rank), seq_len(rank), drop = FALSE],
                                R[seq_len(rank), seq.int(rank + 1L, nvars), drop = FALSE])
        scaled_alias[,] <- dependency[match(estimable, qrx$pivot[seq_len(rank)]),
                                       order(aliased), drop = FALSE]

        # Preserve the public dependency matrix in the units of x.
        retained_scale <- column_scale[estimable]
        dropped_scale <- column_scale[sort(aliased)]
        rescaled <- sweep(scaled_alias, 2L, dropped_scale, "*")
        alias <- sweep(rescaled, 1L, retained_scale, "/")
        # The intermediate product can overflow or underflow even if the
        # final dependency is representable.
        extreme <- which(scaled_alias != 0 &
                         (!is.finite(rescaled) | abs(rescaled) < .Machine$double.xmin),
                         arr.ind = TRUE)
        alias[extreme] <- sign(scaled_alias[extreme]) *
            exp(log(abs(scaled_alias[extreme])) + log(dropped_scale[extreme[, 2L]]) -
                log(retained_scale[extreme[, 1L]]))
    }
    parameterization <- list(names = betas_names_all, retained = estimable,
                             alias = alias, tolerance = rank_tolerance,
                             relative_residuals = relative_residuals)
    if (length(aliased) > 0L) {
        parameterization$scaled_alias <- scaled_alias
        parameterization$column_scale <- column_scale
    }
    betas_all <- structure(rep(NA_real_, length(betas_names_all)), names = betas_names_all)
    classification <- structure(rep("aliased", nvars), names = betas_names_all)
    classification[estimable] <- "unresolved"
    if (control$solver == "alabama" & is.null(control$solver_control$start)) {
        control$solver_control$start <- rep(0, rank)
    }
    # Reshape data set: keep 0 and 1, and replace anything in (0,
    # 1) with one zero and one 1
    ones <- y == 1
    zeros <- y == 0
    non_boundary <- !(ones | zeros)
    rows <- c(which(ones), which(zeros), rep(which(non_boundary), 2))
    x <- x[rows, , drop = FALSE]
    x_scaled <- x_scaled[rows, , drop = FALSE]
    y <- c(y[ones], y[zeros], rep(c(0., 1.), each = sum(non_boundary)))
    # Decision values and constraint violations, for checking whether the
    # results depend on the tolerance
    checks <- list(values = numeric(), violations = numeric())
    # Run linear program
    if (rank == 0) {
        # No nonzero fitted direction remains after removing aliased columns.
        out <- list(outcome = FALSE, beta = numeric(0), status = 0L)
    } else {
        out <- lp(x = x_scaled, y = y,
                  linear_program = control$linear_program,
                  purpose = control$purpose,
                  tolerance = control$tolerance,
                  solver = control$solver,
                  solver_control = control$solver_control)
    }
    if (!log_link && !is.null(out$beta) && rank > 0L && !is.na(out$outcome)) {
        # Use the strict-margin objective for the global decision, and reject
        # an infeasible returned direction rather than interpreting its signs.
        A_scaled <- binomial_cone_constraints(x_scaled, y)
        d <- out$beta
        if (length(d) != rank || any(!is.finite(d))) {
            out$outcome <- NA
        } else {
            margins <- drop(A_scaled %*% d)
            violation <- .direction_violation(d, margins, pmax(1, rowSums(abs(A_scaled))))
            checks <- list(values = sum(margins), violations = violation)
            out$outcome <- if (violation > control$tolerance) NA else
                sum(margins) > control$tolerance
        }
    }
    coefficient_lp <- NULL
    if (!find_coefficients) {
        betas_all <- NULL
        classification <- NULL
    } else if (identical(out$outcome, FALSE)) {
        # A successful global finiteness check needs no coefficient-wise LPs.
        betas_all[estimable] <- 0
        classification[estimable] <- "finite"
    } else {
        A <- binomial_cone_constraints(x, y, log_link = log_link)
        coefficient_lp <- .coefficient_ranges(A,
                                              implementation = control$implementation,
                                              solver = control$solver, tolerance = control$tolerance,
                                              solver_control = control$solver_control)
        checks$values <- c(checks$values, coefficient_lp$normalized_ranges)
        checks$violations <- c(checks$violations, coefficient_lp$violations)
        classified <- .classify_lp_ranges(coefficient_lp, tolerance = control$tolerance)
        betas_all[estimable] <- classified$flags
        classification[estimable] <- classified$classification
        if (is.na(out$outcome)) {
            # Any successfully established nonzero range certifies an improving
            # direction. A negative global decision needs every bound resolved.
            ranges <- coefficient_lp$normalized_ranges
            valid <- is.finite(ranges) & !is.na(coefficient_lp$status) & coefficient_lp$status == 0L
            if (any(valid[, "upper"] & ranges[, "upper"] > control$tolerance, na.rm = TRUE) ||
                any(valid[, "lower"] & ranges[, "lower"] < -control$tolerance, na.rm = TRUE)) {
                out$outcome <- TRUE
            } else if (all(classified$classification == "finite")) {
                out$outcome <- FALSE
            }
        }
    }
    # glm() can replace `x` and remove `y` in the output of its method
    out <- list(lp_x = x,
                lp_y = y,
                family = family,
                parameterization = parameterization,
                coefficients = betas_all,
                classification = classification,
                coordinate_lp = coefficient_lp,
                outcome = out$outcome,
                lp_status = out$status,
                control = control,
                checks = checks)
    return(out)
}
