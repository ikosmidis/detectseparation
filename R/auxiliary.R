# ensure the solver is loaded using the ROI plugin mechanism; if the
# plugin is not available then stop, naming the package to install
check_ROI_solver <- function(solver) {
    if (solver != "lpsolve") {
        roi_plugin_name <- paste0("ROI.plugin.", solver)
        if (!requireNamespace(roi_plugin_name, quietly = TRUE)) {
            stop("Package '", roi_plugin_name, "' must be installed to use solver '",
                 solver, "'", call. = FALSE)
        }
    }
}

## Other classes that inherit from the supported ones can have different
## likelihoods or parameters.
.stop_unsupported_class <- function(object, supported) {
    unsupported <- setdiff(class(object), supported)
    if (length(unsupported) > 0L) {
        stop("objects of class ", paste(sQuote(unsupported, FALSE), collapse = ", "),
             " are not supported", call. = FALSE)
    }
}

## The default detection methods take a model matrix, so they are also
## called for objects that have no method, such as fitted models and lists
## without a class.
.stop_no_method <- function(x) {
    if (!is.atomic(x) && length(dim(x)) != 2L) {
        .stop_unsupported_class(x, character())
    }
}

## Inputs that the default detection methods use, from a glm object. The
## estimates and any offset are not used.
.glm_inputs <- function(object) {
    is_BTm <- inherits(object, "BTm")
    if (is_BTm && !is.null(object$random)) {
        stop("`BTm()` fits with random effects are not supported", call. = FALSE)
    }
    .stop_unsupported_class(object, c("BTm", "brglm", "brglmFit", "mdyplFit", "glm", "lm"))
    if (is_BTm && is.null(object$model)) {
        ## The call of the fit is to BTm(), so the model frame cannot be recreated
        stop("`BTm()` fits with `model = FALSE` are not supported",
             call. = FALSE)
    }
    mf <- model.frame(object)
    ## The names of the coefficients of BTm() fits are the column names of X
    list(x = if (is_BTm) mf$X else model.matrix(object),
         y = model.response(mf, "any"),
         weights = as.vector(model.weights(mf)),
         family = object$family)
}

## Detection for the fitted models other than GLMs, where `detect` is one
## of the default detection methods. `inputs` has the constraint matrix `x`
## and the all-ones response `y`, for which the binomial separation cone is
## the separation cone of the model, and the family to report.
.detect_from_inputs <- function(detect, inputs, control) {
    out <- detect(x = inputs$x, y = inputs$y, family = binomial(), control = control)
    out$family <- inputs$family
    out
}

## Name of the response model that determines the
## cone. Quasi-likelihoods have the same separation cones as the
## likelihoods they are based on.
.response_family <- function(family) {
    if (isTRUE(family$family == "quasibinomial")) {
        "binomial"
    } else if (isTRUE(family$family == "quasipoisson")) {
        "poisson"
    } else {
        family$family
    }
}

## The response model, if the detection methods apply to it. Other response
## models have different cones. The inverses of the accepted links are strictly
## increasing maps from the whole real line onto the valid means, apart from
## the one of the binomial log link, which is handled separately.
.supported_response_family <- function(family) {
    response_family <- .response_family(family)
    links <- list(binomial = c("logit", "probit", "cauchit", "cloglog", "log"),
                  poisson = "log")
    if (!isTRUE(family$link %in% links[[response_family]])) {
        stop("family ", sQuote(family$family, FALSE), " with link ",
             sQuote(family$link, FALSE), " is not supported", call. = FALSE)
    }
    response_family
}

## Line with the family and link for the print methods. Objects from
## earlier versions may not have a family.
.print_family <- function(family) {
    if (!is.null(family)) {
        cat("Family: ", family$family, " | Link: ", family$link, "\n", sep = "")
    }
}

## Line with the implementation and the solver for the print methods
.print_implementation <- function(control) {
    cat("Implementation: ", control$implementation, " | Solver: ", control$solver, "\n", sep = "")
}

## Line with the decision of detect_separation() for the print methods,
## with the type of separation if it was computed
.print_separation <- function(outcome, complete) {
    cat("Separation:", outcome)
    if (is.null(complete)) {
        cat("\n")
    } else if (is.na(complete)) {
        cat(" (type indeterminate)\n")
    } else if (complete) {
        cat(" (complete)\n")
    } else {
        cat(" (quasi-complete)\n")
    }
}

## Estimates for the print methods, with the classification in place of
## the estimates that are not available, and the legend
.print_estimates <- function(coefs, classification, digits) {
    display <- format(coefs, digits = digits, trim = TRUE)
    labels <- c(aliased = "NA(A)", indeterminate = "NA(ID)", unresolved = "NA(UR)")
    missing <- is.na(coefs)
    display[missing] <- unname(labels[classification[missing]])
    print(display, quote = FALSE, right = TRUE)
    cat("0: finite value, Inf: infinity, -Inf: -infinity, ",
        "NA(A): aliased, NA(ID): indeterminate, NA(UR): unresolved\n", sep = "")
}

## Preserve the original Poisson family while preparing binomial cone inputs.
.poisson_pseudo_response <- function(y) {
    if (!is.numeric(y) || is.complex(y) || NCOL(y) != 1L || length(y) != NROW(y) ||
        any(!is.finite(y)) || any(y < 0)) {
        stop("Poisson responses must be finite nonnegative numeric values, with one response per observation")
    }
    ifelse(y > 0, 0.5, 0)
}

## Largest absolute entry of each column. Zero columns and empty matrices
## get scale one.
.column_scales <- function(x) {
    if (length(x) == 0L) {
        return(rep.int(1, ncol(x)))
    }
    scales <- unname(apply(abs(x), 2L, max))
    scales[scales == 0] <- 1
    scales
}

## Orthonormal basis of the column space of x, with each column divided by
## its largest absolute entry. Separation and its type depend only on the
## column space, and solvers can fail or return infeasible directions if
## the columns of x are nearly collinear. x has full column rank, so no
## column is dropped (`tol = 0`).
.orthonormal_basis <- function(x) {
    basis <- qr.Q(qr(x, tol = 0))
    sweep(basis, 2L, .column_scales(basis), "/")
}

## Normalize a / column_scale by its largest absolute entry. Keep the
## logarithm of the scale for conversion back to the original units when
## that scale is outside the normal range of double precision.
.normalize_weights <- function(a, column_scale) {
    weights <- a / column_scale
    scale <- max(abs(weights), 0)
    if (!any(a != 0)) {
        return(list(weights = weights, scale = 0, log_scale = -Inf))
    }
    if (any(!is.finite(weights) | (a != 0 & abs(weights) < .Machine$double.xmin))) {
        log_weights <- log(abs(a)) - log(column_scale)
        log_scale <- max(log_weights)
        weights <- sign(a) * exp(log_weights - log_scale)
    } else {
        log_scale <- log(scale)
        weights <- weights / scale
    }
    list(weights = weights, scale = scale, log_scale = log_scale)
}

## Norm of the residual from the regression of each column on the
## retained columns (all others, for a retained column), relative to the
## norm of the column. Small values indicate near collinearity. `qrx` is
## the QR decomposition of x. The result does not depend on the units of
## the columns.
.relative_residuals <- function(x, qrx) {
    residuals <- structure(numeric(ncol(x)), names = colnames(x))
    rank <- qrx$rank
    if (rank > 0L) {
        inds <- seq_len(rank)
        R <- qr.R(qrx)[inds, inds, drop = FALSE]
        residuals[qrx$pivot[inds]] <-
            1 / sqrt(rowSums(backsolve(R, diag(rank))^2) * colSums(R^2))
        dropped <- qrx$pivot[-inds]
        if (length(dropped) > 0L) {
            z <- x[, dropped, drop = FALSE]
            norms <- sqrt(colSums(z^2))
            norms[norms == 0] <- 1
            residuals[dropped] <- sqrt(colSums(qr.resid(qrx, z)^2)) / norms
        }
    }
    residuals
}

## The columns of x that are retained, and the dependence of the aliased
## columns on them, in the units of x and after dividing each column of x
## by its entry in `column_scale`. `x_scaled` is x after that division,
## `qrx` is its QR decomposition, and `tolerance` is the tolerance used
## for the rank.
.parameterization <- function(x_scaled, qrx, column_scale, coefficient_names, tolerance) {
    nvars <- ncol(x_scaled)
    rank <- qrx$rank
    relative_residuals <- .relative_residuals(x_scaled, qrx)
    names(relative_residuals) <- coefficient_names
    estimable <- seq_len(nvars)
    aliased <- integer()
    if (rank < nvars) {
        aliased <- qrx$pivot[seq.int(rank + 1L, nvars)]
        estimable <- estimable[-aliased]
    }
    # Compute dependencies in scaled coordinates, in original column order.
    scaled_alias <- matrix(0, rank, length(aliased),
                           dimnames = list(coefficient_names[estimable],
                                           coefficient_names[sort(aliased)]))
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
    out <- list(names = coefficient_names, retained = estimable,
                alias = alias, tolerance = tolerance,
                relative_residuals = relative_residuals)
    if (length(aliased) > 0L) {
        out$scaled_alias <- scaled_alias
        out$column_scale <- column_scale
    }
    out
}

## Largest violation of the conditions A d >= 0 and -1 <= d <= 1, given
## the margins A d. Violations of the former are relative to row_scale.
.direction_violation <- function(d, margins, row_scale) {
    max(0, abs(d) - 1, -margins / row_scale)
}

.format_columns <- function(x, max_names = 5L) {
    out <- paste0("`", x, "`")
    if (length(out) > max_names) {
        out <- c(out[seq_len(max_names)], paste(length(out) - max_names, "more"))
    }
    paste(out, collapse = ", ")
}

## Warn if there are nearly collinear retained columns and the decisions
## depend on `tolerance`, which is when decision values or violations are
## above a smaller tolerance, but not above `tolerance`. The smaller
## tolerance is at most a tenth of the smallest relative residual.
## `residuals` are the relative residuals of the retained columns.
.warn_collinear <- function(residuals, values, violations, tolerance) {
    if (length(residuals) < 2L || !isTRUE(min(residuals) < 10 * tolerance)) {
        return(invisible(FALSE))
    }
    suggested <- 10^floor(log10(min(residuals) / 10))
    sizes <- abs(c(values, violations))
    if (!any(sizes > suggested & sizes <= tolerance, na.rm = TRUE)) {
        return(invisible(FALSE))
    }
    ## At least two columns are involved
    collinear <- residuals <= max(10 * tolerance, sort(residuals)[2L])
    warning("Columns ", .format_columns(names(residuals)[collinear]),
            " of the model matrix are nearly collinear, and the results depend on ",
            "`tolerance`. Consider centering the covariates, or try `tolerance = ",
            format(suggested), "` (currently ", format(tolerance), ").",
            call. = FALSE)
    invisible(TRUE)
}

## Warn if columns that are not exactly aliased have been dropped.
## `residuals` are the relative residuals of the dropped columns, which
## are at the level of rounding error for exact aliasing. The threshold
## is the default rank tolerance of glm.fit().
.warn_nearly_aliased <- function(residuals) {
    near <- residuals > 1e-11
    if (!any(near)) {
        return(invisible(FALSE))
    }
    one <- sum(near) == 1L
    warning(if (one) "Column " else "Columns ", .format_columns(names(residuals)[near]),
            " of the model matrix ", if (one) "is" else "are",
            " dropped as aliased, but ", if (one) "is" else "are",
            " only nearly collinear with the other columns. Consider centering the ",
            "covariates. Changing `tolerance` has no effect on this.",
            call. = FALSE)
    invisible(TRUE)
}

## Collinearity warnings of the detection methods. `checks` has the
## decision values and violations from the linear programs.
.warn_collinearity <- function(parameterization, checks, tolerance) {
    residuals <- parameterization$relative_residuals
    retained <- seq_along(residuals) %in% parameterization$retained
    .warn_nearly_aliased(residuals[!retained])
    .warn_collinear(residuals[retained], checks$values, checks$violations, tolerance)
}
