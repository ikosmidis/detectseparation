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
#' responses, models for paired comparisons, Plackett-Luce models for
#' rankings, and Cox proportional hazards models.
#' [detect_infinite_estimates()] can be used as a pre-fit method for
#' [glm()] or applied to a fitted model object. Individual parameter
#' estimates are classified as finite, diverging to positive or negative
#' infinity, or indeterminate.
#'
#' @aliases detectInfiniteEstimates
#'
#' @param x a design matrix of dimension `n * p`, or an object of one
#'     of the classes that [detect_separation()] supports.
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
#' @param offset currently not used.
#' @param intercept currently not used.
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
#' classifications use the same likelihood recession cone. For the
#' other supported links, the global check uses the linear programming
#' methods of Konis (2007).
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
#' response, prior weights, and family from a fitted model, and
#' gives the same results as refitting it with `method =
#' "detect_infinite_estimates"`. The estimates in the object are not used, so
#' the fit need not have converged. Fits from [brglm2::brglm_fit()],
#' [brglm2::mdyplFit()], and the \pkg{brglm} R package are also
#' supported, and the results refer to the maximum likelihood estimates
#' of the same model. Objects of classes that inherit from `"glm"` and are
#' not mentioned in [detect_separation()] are an error.
#'
#' The methods for objects of the other supported classes are
#' described in [detect_separation()]. For the corresponding models,
#' separation is equivalent to the absence of a finite maximizing
#' parameter vector.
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
    log_link <- !poisson_family && isTRUE(family$link == "log")
    if (poisson_family) {
        y <- .poisson_pseudo_response(y)
    }
    ## glm() also passes `start`, `etastart`, `mustart`, `offset` and
    ## `intercept` to its fitting method. They are not used.
    control <- do.call("detect_separation_control", control)
    data <- .lp_data(x, y, weights, family, singular.ok)
    out <- if (log_link) .finiteness_decision(data, control) else .separation_decision(data, control)
    if (control$classify) {
        out <- .classify_coefficients(out, data, log_link, control)
    }
    .detection(out, data, family, control, class = "detect_infinite_estimates")
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.glm <- function(x, control = list(...), ...) {
    inputs <- .glm_inputs(x)
    detect_infinite_estimates.default(x = inputs$x, y = inputs$y, weights = inputs$weights,
                                      family = inputs$family, control = control)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.multinom <- function(x, control = list(...), ...) {
    inputs <- .multinomial_inputs(x)
    .detect_from_inputs(detect_infinite_estimates.default, inputs, control)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.brmultinom <- detect_infinite_estimates.multinom

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.PlackettLuce <- function(x, control = list(...), ...) {
    inputs <- .plackett_luce_inputs(x)
    .detect_from_inputs(detect_infinite_estimates.default, inputs, control)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.vglm <- function(x, control = list(...), ...) {
    inputs <- .vglm_inputs(x)
    .detect_from_inputs(detect_infinite_estimates.default, inputs, control)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.mlogit <- function(x, control = list(...), ...) {
    inputs <- .mlogit_inputs(x)
    .detect_from_inputs(detect_infinite_estimates.default, inputs, control)
}

#' @rdname detect_infinite_estimates
#' @export
detect_infinite_estimates.coxph <- function(x, control = list(...), ...) {
    inputs <- .coxph_inputs(x)
    .detect_from_inputs(detect_infinite_estimates.default, inputs, control)
}

#' @method print detect_infinite_estimates
#' @export
print.detect_infinite_estimates <- function(x, digits = max(5L, getOption("digits") - 3L), ...) {
    cat("Solver: ", x$control$solver, "\n", sep = "")
    .print_family(x$family)
    cat("Infinite estimates: ", x$outcome, "\n", sep = "")
    if (!is.null(x$coefficients)) {
        cat("Existence of maximum likelihood estimates\n")
        .print_estimates(coefficients(x), x$classification, digits)
    }
    invisible(x)
}

## The default detection methods have three steps. .lp_data() prepares the
## model matrix and the responses for the linear programs,
## .separation_decision() or .finiteness_decision() makes the global
## decision, and .classify_coefficients() classifies the estimates.
## .detection() returns the result.

## Model matrix and responses that the linear programs use. Observations
## with zero effective weight and aliased columns are dropped, and a
## response in (0, 1) is replaced by a zero and a one.
.lp_data <- function(x, y, weights, family, singular.ok) {
    # ensure x is a matrix
    x <- as.matrix(x)
    coefficient_names <- if (is.null(colnames(x))) make.names(seq_len(NCOL(x))) else colnames(x)
    nobs <- NROW(y)
    if (is.null(weights)) {
        weights <- rep.int(1, nobs)
    }
    # Indexing would otherwise drop or recycle rows without an error
    if (nrow(x) != nobs || length(weights) != nobs) {
        stop("`y` and `weights` must have one response and one weight per row of `x`",
             call. = FALSE)
    }
    # Initialize as prescribed in family
    eval(family$initialize)
    # Initialization can change weights, for example for zero binomial totals.
    # Only observations with positive effective weight determine the rank.
    keep <- weights > 0
    x <- x[keep, , drop = FALSE]
    y <- y[keep]
    # Detect aliasing, after dividing each column by its largest absolute entry
    rank_tolerance <- 1e-7
    column_scale <- .column_scales(x)
    x_scaled <- sweep(x, 2L, column_scale, "/")
    qrx <- qr(x_scaled, tol = rank_tolerance)
    if (!singular.ok && qrx$rank < ncol(x)) {
        stop("singular fit encountered")
    }
    intercept_residuals <- qr.resid(qrx, rep.int(1, nrow(x)))
    parameterization <- .parameterization(x_scaled, qrx, column_scale,
                                          coefficient_names = coefficient_names,
                                          tolerance = rank_tolerance)
    # The linear programs use only the columns that are not aliased
    retained <- parameterization$retained
    # Reshape data set: keep 0 and 1, and replace anything in (0,
    # 1) with one zero and one 1
    ones <- y == 1
    zeros <- y == 0
    non_boundary <- !(ones | zeros)
    rows <- c(which(ones), which(zeros), rep(which(non_boundary), 2))
    # glm() can replace `x` and remove `y` in the output of its method
    list(lp_x = x[rows, retained, drop = FALSE],
         lp_y = c(y[ones], y[zeros], rep(c(0., 1.), each = sum(non_boundary))),
         x_scaled = x_scaled[rows, retained, drop = FALSE],
         parameterization = parameterization,
         has_intercept = isTRUE(all(abs(intercept_residuals) <= rank_tolerance)))
}

## Global decision on separation, which is whether the separation cone has
## nonzero directions. `checks` has the decision values and constraint
## violations, for checking whether the results depend on the tolerance.
.separation_decision <- function(data, control) {
    checks <- list(values = numeric(), violations = numeric())
    if (ncol(data$lp_x) == 0L) {
        # No nonzero fitted direction remains after removing aliased columns.
        return(list(outcome = FALSE, status = 0L, checks = checks))
    }
    # The decision depends only on the column space, so the columns are
    # replaced by an orthonormal basis of it
    basis <- .orthonormal_basis(data$x_scaled)
    lp <- separator_ROI(basis, data$lp_y, solver = control$solver,
                        solver_control = control$solver_control)
    # The linear program returns a direction, in the coordinates of the
    # basis. Use the strict-margin objective for the decision, and reject an
    # infeasible direction rather than interpreting its signs.
    outcome <- NA
    d <- lp$beta
    if (length(d) == ncol(basis) && all(is.finite(d))) {
        A <- binomial_cone_constraints(basis, data$lp_y)
        margins <- drop(A %*% d)
        violation <- .direction_violation(d, margins, pmax(1, rowSums(abs(A))))
        checks <- list(values = sum(margins), violations = violation)
        if (violation <= control$tolerance) {
            outcome <- sum(margins) > control$tolerance
        }
    }
    list(outcome = outcome, status = lp$status, checks = checks)
}

## Global decision on the finiteness of the estimates in log-binomial
## models, from the linear program in Schwendinger et al (2021)
.finiteness_decision <- function(data, control) {
    if (!data$has_intercept) {
        warning("The finiteness check and classifications for a log-binomial ",
                "model without an intercept assume a finite ",
                "log-likelihood at some finite coefficient vector.",
                call. = FALSE)
    }
    out <- list(outcome = FALSE, status = 0L)
    if (ncol(data$lp_x) > 0L) {
        out <- dielb_ROI(data$x_scaled, data$lp_y, solver = control$solver,
                         tolerance = control$tolerance,
                         solver_control = control$solver_control)
    }
    out$checks <- list(values = numeric(), violations = numeric())
    out
}

## Add the classifications of the estimates to the global decision for the
## same cone, which is the separation cone or, with `log_link`, the cone
## for finiteness in log-binomial models. The coefficient-wise linear
## programs can resolve an unresolved global decision.
.classify_coefficients <- function(decision, data, log_link, control) {
    coefficient_names <- data$parameterization$names
    retained <- data$parameterization$retained
    if (length(coefficient_names) == 0L) {
        return(decision)
    }
    coefficients <- structure(rep(NA_real_, length(coefficient_names)), names = coefficient_names)
    classification <- structure(rep("aliased", length(coefficient_names)), names = coefficient_names)
    if (identical(decision$outcome, FALSE)) {
        # A successful global finiteness check needs no coefficient-wise LPs.
        coefficients[retained] <- 0
        classification[retained] <- "finite"
    } else {
        A <- binomial_cone_constraints(data$lp_x, data$lp_y, log_link = log_link)
        lp <- .lp_ranges(A, a = NULL, control = control)
        decision$checks$values <- c(decision$checks$values, lp$normalized_ranges)
        decision$checks$violations <- c(decision$checks$violations, lp$violations)
        classified <- .classify_lp_ranges(lp, tolerance = control$tolerance)
        coefficients[retained] <- classified$flags
        classification[retained] <- classified$classification
        decision$coordinate_lp <- lp
        if (is.na(decision$outcome)) {
            # Any nonzero bound certifies an improving direction; the bounds
            # that are not usable are NA. A negative global decision needs
            # every bound resolved.
            ranges <- lp$normalized_ranges
            if (any(ranges[, "upper"] > control$tolerance | ranges[, "lower"] < -control$tolerance,
                    na.rm = TRUE)) {
                decision$outcome <- TRUE
            } else if (all(classified$classification == "finite")) {
                decision$outcome <- FALSE
            }
        }
    }
    decision$coefficients <- coefficients
    decision$classification <- classification
    decision
}

## The result of the default detection methods, from the global decision
## with any classifications, after the warnings about collinear columns
.detection <- function(decision, data, family, control, class) {
    .warn_collinearity(data$parameterization, decision$checks, control$tolerance)
    out <- list(lp_x = data$lp_x,
                lp_y = data$lp_y,
                family = family,
                parameterization = data$parameterization,
                coefficients = decision$coefficients,
                classification = decision$classification,
                coordinate_lp = decision$coordinate_lp,
                outcome = decision$outcome,
                lp_status = decision$status,
                control = control)
    out$complete <- decision$complete
    out$converged <- !is.na(out$outcome)
    class(out) <- out$class <- class
    out
}
