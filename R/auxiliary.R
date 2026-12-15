# ensure the solver is loaded using the ROI plugin mechanism; if
# the plugin is not available then stop, naming the package to install
check_ROI_solver <- function(solver) {
    if (solver != "lpsolve") {
        roi_plugin_name <- paste0("ROI.plugin.", solver)
        if (!requireNamespace(roi_plugin_name, quietly = TRUE)) {
            stop("Package '", roi_plugin_name, "' must be installed to use solver '",
                 solver, "'", call. = FALSE)
        }
    }
}

## Preserve the original Poisson family while preparing binomial cone inputs.
.poisson_pseudo_response <- function(y, family) {
    if (isTRUE(family$link %in% c("identity", "sqrt"))) {
        stop("Poisson detection requires a continuous, strictly increasing inverse link from the real line onto (0, Inf)")
    }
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
