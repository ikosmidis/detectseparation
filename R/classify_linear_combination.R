#' Classify maximum likelihood estimates of linear combinations
#'
#' Classify the maximum likelihood estimate of a linear combination of
#' regression parameters in binomial- or Poisson-response
#' generalized linear models, multinomial logit models (baseline-category
#' logit models), discrete choice models, sequential models for ordinal
#' responses, models for paired comparisons, or Plackett-Luce models, as
#' finite, diverging to positive or negative infinity, or indeterminate
#' along likelihood-maximizing sequences.
#'
#' @param object an object returned by [detect_separation()] or
#'     [detect_infinite_estimates()], directly or as a [glm()] method.
#' @param a a finite real numeric vector of weights for the linear
#'     combination. An unnamed vector must contain one entry per
#'     regression parameter in the original model, in the order
#'     recorded in `object$parameterization$names`. A named vector may
#'     specify weights for a subset of those parameters in any
#'     order. Omitted weights are zero.
#' @param control a named list overriding selected controls among those
#'     stored in `object`. With `NULL` or an empty list, the stored controls
#'     are used. See [detect_separation_control()]. `purpose`, `linear_program`,
#'     `separation_type`, and `classify` do not affect these
#'     calculations. Log-binomial calculations use ROI.
#' @param ... arguments used to form the default `control` argument, if
#'     it is not supplied. They are ignored otherwise, and by the print
#'     method.
#'
#' @details
#'
#' The weights in `a` define \eqn{\theta = a^\top\beta} in the
#' original parameterization, including regression parameters whose
#' model-matrix columns are dropped because of aliasing. Let \eqn{X_R}
#' and \eqn{X_D} denote the retained and dropped columns, and let
#' \eqn{B} be `object$parameterization$alias`, so that \eqn{X_D = X_R
#' B}. The linear combination is estimable if \eqn{a_D = B^\top
#' a_R}. This is checked in scaled coordinates using weights
#' \eqn{a_j/s_j}, where \eqn{s_j} is the largest absolute entry of
#' column \eqn{j} (one for a zero column). This check uses the stored QR
#' rank tolerance, independently of the linear program tolerance. For an
#' estimable combination, \eqn{a^\top\beta = a_R^\top\gamma}, where
#' \eqn{\gamma = \beta_R + B\beta_D} is the reduced parameter vector.
#'
#' See [detect_separation()] for the inverse-link assumptions for
#' binomial and Poisson models and the feasibility condition for
#' log-binomial models.
#'
#' Let \eqn{C} denote the separation cone in the reduced
#' parameterization (the likelihood recession cone for log-binomial
#' models), and let \eqn{B = \{d: |d_j| \le 1/s_j\}}, where \eqn{s_j}
#' is the largest absolute entry of the \eqn{j}th retained column of the
#' model matrix. Two linear programs give \eqn{L_a = \min_{d \in C \cap
#' B} a_R^\top d} and \eqn{U_a = \max_{d \in C \cap B} a_R^\top
#' d}. Since zero is feasible, \eqn{L_a \le 0 \le U_a}. The signs of
#' \eqn{L_a} and \eqn{U_a} are the same for any bounded box that
#' contains zero in its interior, including the unit box used in
#' Kosmidis (2026). The box \eqn{B} accounts for the units of the
#' retained columns in the numerical comparisons. The signs classify
#' the estimate of \eqn{\theta}:
#'
#' * \eqn{L_a = 0 = U_a}: finite (`0`), meaning bounded along every
#'   likelihood-maximizing sequence.
#' * \eqn{L_a < 0 = U_a}: diverging to negative infinity (`-Inf`) along
#'   every likelihood-maximizing sequence.
#' * \eqn{L_a = 0 < U_a}: diverging to positive infinity (`Inf`) along
#'   every likelihood-maximizing sequence.
#' * \eqn{L_a < 0 < U_a}: indeterminate (`NA`), meaning that any prescribed
#'   sequence of real values of \eqn{\theta} can be realized along a
#'   likelihood-maximizing sequence.
#'
#' Kosmidis (2026, Sections 3 and 6.1) gives these results for
#' binomial and Poisson models satisfying their respective
#' inverse-link assumptions. Log-binomial classification uses the same
#' sign rules, assuming that the log-likelihood is finite at some
#' finite coefficient vector.
#'
#' A sequence is likelihood-maximizing if its log-likelihood tends to
#' the global supremum \eqn{\ell^*}. For an indeterminate combination,
#' the profile log-likelihood supremum equals \eqn{\ell^*} at every
#' finite value of \eqn{\theta}. A finite classification does not
#' itself imply convergence to a common finite value.
#'
#' For a nonzero estimable combination, the linear programs are solved
#' in the scaled coordinates \eqn{s_j d_j}, with the retained weights
#' \eqn{a_j/s_j} divided by their largest absolute value. The
#' resulting normalized bounds, returned as `lp$normalized_ranges`,
#' are the ones compared with zero. These comparisons use the
#' tolerance stored in `object`, unless overridden through
#' `control`. See [detect_separation_control()] for details on this
#' tolerance. A warning is issued if the model matrix has nearly
#' collinear columns and the classification depends on the tolerance; see
#' [detect_separation()].
#'
#' Combinations that cannot be estimated return
#' `NA` with classification `"aliased"`.  Aliasing is distinct from
#' the statistical indeterminacy defined above and from an
#' `"unresolved"` numerical calculation.
#'
#' The coefficient flags in `object` describe the retained
#' parameterization. [classify_linear_combination()] checks whether
#' the requested combination is estimable in the original
#' parameterization before classifying its maximum likelihood
#' estimate.
#'
#' LP failures issue a warning and produce an `"unresolved"`
#' classification.
#'
#' @return A list of class `"linear_combination"`, with a [print()]
#'     method and components:
#'
#' \describe{
#'
#' \item{a}{The full named vector of linear combination weights, in
#'     the order of the original regression parameters.}
#'
#' \item{coefficients}{The numeric classification flag (`0`, `Inf`,
#'     `-Inf`, or `NA`), with the same interpretation as the flags
#'     returned by [detect_separation()]. Extract it using [coef()] or
#'     [`coefficients()`][stats::coefficients].}
#'
#' \item{classification}{One of `"finite"`, `"positive infinity"`,
#'     `"negative infinity"`, `"indeterminate"`, `"aliased"`, or
#'     `"unresolved"`.}
#'
#' \item{lp}{The directional `ranges`, backend-specific solver
#'     `status`, normalization `scale`, `normalized_ranges`, and
#'     constraint `violations` returned by the LP workhorse. This is
#'     `NULL` for combinations that cannot be estimated. The zero combination is classified as finite without
#'     solving a linear program. `ranges` contains the bounds on the
#'     scale of `a`. These bounds can round to zero or overflow when
#'     converted back to the supplied units. Classification uses
#'     `normalized_ranges`, the bounds before multiplication by `scale`.}
#'
#' \item{control}{The effective controls for the linear-combination
#'     calculation, including overrides. The implementation is `"ROI"`
#'     for log-binomial models.}
#'
#' \item{model}{A list recording the original model's `family`,
#'     `link`, source `method`, global `outcome`, and separation type
#'     `complete` when available. The source method is
#'     `"detect_separation"` or `"detect_infinite_estimates"`; it
#'     determines the meaning of `outcome`.}
#'
#' }
#'
#' The print method displays the implementation, model context,
#' nonzero combination weights, and classification flag. The zero
#' combination is displayed as zero. The print method returns its
#' input invisibly and performs no LP calculations.
#'
#' @references
#'
#' Kosmidis I (2026). Classifying maximum likelihood estimates of
#' linear combinations in binomial and Poisson
#' regression. *arXiv*:2612.17104,
#' \url{https://arxiv.org/abs/2612.17104}.
#'
#' @seealso [detect_separation()], [detect_infinite_estimates()]
#'
#' @examples
#' data("endometrial", package = "detectseparation")
#' d <- transform(endometrial,
#'                NV = factor(NV, levels = c(1, 0),
#'                            labels = c("present", "absent")))
#' sep <- glm(HG ~ NV * PI + EH, data = d, family = binomial(),
#'            method = "detect_separation")
#' # Both PI coefficients have indeterminate limits. Their sum is the
#' # finite PI slope among observations without neovascularization.
#' sep$classification[c("PI", "NVabsent:PI")]
#' lc <- classify_linear_combination(sep, c(PI = 1, "NVabsent:PI" = 1))
#' lc
#' coef(lc)
#' lc$classification
#'
#' # Account for redundant parameters by specifying the combination in
#' # the original parameterization.
#' aliased <- update(sep, . ~ . + I(2 * PI))
#' classify_linear_combination(aliased, c(PI = 1))
#' classify_linear_combination(aliased,
#'                             c(PI = 1, "I(2 * PI)" = 2, "NVabsent:PI" = 1))
#' @export
classify_linear_combination <- function(object, a, ...) {
    UseMethod("classify_linear_combination")
}

#' @rdname classify_linear_combination
#' @export
classify_linear_combination.detect_infinite_estimates <- function(object, a, control = list(...), ...) {
    p <- object$parameterization
    if (is.null(p) || is.null(object$family)) {
        stop("Parameterization or family information is required")
    }
    if (is.null(object$lp_x) || is.null(object$lp_y)) {
        stop("`object` does not have the components `lp_x` and `lp_y`. If it is from an earlier version of detectseparation, recreate it")
    }
    response_family <- .response_family(object$family)
    if (!isTRUE(response_family %in% c("binomial", "poisson", "multinomial", "Plackett-Luce"))) {
        stop("Classification requires a binomial- or Poisson-response model, a multinomial logit model, or a Plackett-Luce model")
    }
    if (!is.numeric(a) || is.complex(a) || !is.null(dim(a)) || any(!is.finite(a))) {
        stop("`a` must be a finite real numeric vector")
    }
    a_names <- names(a)
    if (is.null(a_names)) {
        if (length(a) != length(p$names)) {
            stop("`a` must have exactly one entry per coefficient")
        }
        names(a) <- p$names
    } else {
        if (anyNA(a_names) || any(!nzchar(a_names)) || anyDuplicated(a_names)) {
            stop("The names of `a` must be uniquely specified and correspond to the coefficient names")
        }
        if (anyDuplicated(p$names)) {
            stop("Using a named `a` requires unique coefficient names; specify `a` as an unnamed vector")
        }
        unknown <- setdiff(a_names, p$names)
        if (length(unknown)) {
            stop("Unknown coefficient names in `a`: ", paste(unknown, collapse = ", "))
        }
        full_a <- structure(numeric(length(p$names)), names = p$names)
        full_a[match(a_names, p$names)] <- a
        a <- full_a
    }
    if (is.null(control)) {
        control <- object$control
    } else {
        if (!is.list(control) || (length(control) &&
                                  (is.null(names(control)) || anyNA(names(control)) ||
                                   any(!nzchar(names(control))) || anyDuplicated(names(control))))) {
            stop("control must be `NULL` or a named list with unique names")
        }
        control <- do.call("detect_separation_control", utils::modifyList(object$control, control))
    }
    log_link <- isTRUE(response_family == "binomial") && isTRUE(object$family$link == "log")
    if (log_link) {
        control$implementation <- "ROI"
    }
    model <- list(family = object$family$family, link = object$family$link,
                  method = if (inherits(object, "detect_separation")) "detect_separation" else
                      "detect_infinite_estimates",
                  outcome = object$outcome, complete = object$complete)
    out <- structure(list(a = a, coefficients = NA_real_, classification = NA_character_, lp = NULL,
                          control = control, model = model), class = "linear_combination")
    dropped <- setdiff(seq_along(a), p$retained)
    if (length(dropped) > 0L && any(a != 0)) {
        alias <- p$scaled_alias
        normalized <- .normalize_weights(a, p$column_scale)$weights
        implied <- drop(crossprod(alias, normalized[p$retained]))
        reference <- drop(crossprod(abs(alias), abs(normalized[p$retained])))
        if (any(abs(normalized[dropped] - implied) > p$tolerance * pmax(1, reference))) {
            out$classification <- "aliased"
            return(out)
        }
    }
    A <- binomial_cone_constraints(object$lp_x, object$lp_y, log_link = log_link)
    if (control$implementation == "ROI") {
        out$lp <- linear_combination_ranges_ROI(A, a[p$retained], solver = control$solver,
                                                tolerance = control$tolerance,
                                                solver_control = control$solver_control)
    } else {
        out$lp <- linear_combination_ranges_lpSolveAPI(A, a[p$retained], tolerance = control$tolerance,
                                                       solver_control = control$solver_control)
    }
    classified <- .classify_lp_ranges(out$lp, tolerance = control$tolerance)
    out$coefficients <- unname(classified$flags)
    out$classification <- unname(classified$classification)
    # Objects from earlier versions do not have the relative residuals
    .warn_collinear(p$relative_residuals[p$retained], out$lp$normalized_ranges,
                    out$lp$violations, control$tolerance)
    out
}

#' @rdname classify_linear_combination
#' @export
classify_linear_combination.detect_separation <- classify_linear_combination.detect_infinite_estimates

#' @rdname classify_linear_combination
#' @param x an object of class `"linear_combination"`.
#' @param digits number of significant digits used to display the combination weights.
#' @export
print.linear_combination <- function(x, digits = max(5L, getOption("digits") - 3L), ...) {
    cat("Implementation:", x$control$implementation)
    if (identical(x$control$implementation, "ROI")) {
        cat(" | Solver:", x$control$solver)
    }
    cat("\n")
    .print_family(x$model)
    if (identical(x$model$method, "detect_separation")) {
        cat("Separation:", x$model$outcome)
        if (!is.null(x$model$complete)) {
            if (is.na(x$model$complete)) {
                cat(" (type indeterminate)")
            } else {
                cat(if (x$model$complete) " (complete)" else " (quasi-complete)")
            }
        }
        cat("\n")
    } else {
        cat("Infinite estimates:", x$model$outcome, "\n")
    }
    nonzero_a <- x$a[x$a != 0]
    if (length(nonzero_a)) {
        cat("\nLinear combination weights\n")
        print(nonzero_a, digits = digits)
    } else {
        cat("\nLinear combination: 0\n")
    }
    cat("\nExistence of maximum likelihood estimate\n")
    coefs <- coef(x)
    display <- format(coefs, digits = digits, trim = TRUE)
    if (is.na(coefs)) {
        labels <- c(aliased = "NA(A)", indeterminate = "NA(ID)", unresolved = "NA(UR)")
        display <- unname(labels[x$classification])
    }
    names(display) <- "sum(a * beta)"
    print(display, quote = FALSE, right = TRUE)
    cat("0: finite value, Inf: infinity, -Inf: -infinity, ",
        "NA(A): aliased, NA(ID): indeterminate, NA(UR): unresolved\n", sep = "")
    invisible(x)
}
