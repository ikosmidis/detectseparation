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

## For detection methods that have `...` only for consistency with their
## generics. Unknown arguments are errors, rather than being ignored.
.stop_unused_arguments <- function(...) {
    dots <- list(...)
    if (length(dots) > 0L) {
        stop("unused arguments: ", paste(names(dots), collapse = ", "),
             call. = FALSE)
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
## called for objects, such as fitted models, that have no method.
.stop_no_method <- function(x) {
    if (is.object(x) && !is.atomic(x) && length(dim(x)) != 2L) {
        .stop_unsupported_class(x, character())
    }
}

## Inputs for the default detection methods from a glm object, as glm()
## passes them to its fitting method. The estimates are not used.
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
         offset = as.vector(model.offset(mf)),
         family = object$family,
         intercept = attr(object$terms, "intercept") > 0L)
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
## models have different cones. The links that are rejected are the ones
## from make.link() whose inverse is not a strictly increasing map from the
## whole real line to valid means.
.supported_response_family <- function(family) {
    response_family <- .response_family(family)
    if (!isTRUE(response_family %in% c("binomial", "poisson")) ||
        isTRUE(family$link %in% c("identity", "sqrt", "inverse", "1/mu^2"))) {
        stop("family ", sQuote(family$family, FALSE), " with link ",
             sQuote(family$link, FALSE), " is not supported", call. = FALSE)
    }
    response_family
}

## Line with the family and link for the print methods. Objects from
## earlier versions may not have a family.
.print_family <- function(family) {
    if (!is.null(family)) {
        cat("Family:", family$family, "| Link:", family$link, "\n")
    }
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
