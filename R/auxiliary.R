# ensure the solver is loaded using the ROI plugin mechanism; if
# the plugin is not available then offer to install it
check_ROI_solver <- function(solver) {
    if (solver != "lpsolve") {
        roi_plugin_name <- paste0("ROI.plugin.", solver)
        pkgload::check_suggested(roi_plugin_name, path = pkgload::inst("detectseparation"), version = "*")
        requireNamespace(roi_plugin_name, quietly = TRUE)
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

## Largest absolute entry of each column, used to rescale the columns of LP
## constraint matrices. Zero columns and empty matrices get scale one.
.column_scales <- function(x) {
    if (length(x) == 0L) {
        return(rep.int(1, ncol(x)))
    }
    scales <- unname(apply(abs(x), 2L, max))
    scales[scales == 0] <- 1
    scales
}
