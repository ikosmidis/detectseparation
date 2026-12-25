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

## Inputs for the default detection methods from a glm object, as glm()
## passes them to its fitting method. The estimates are not used. Other
## classes that inherit from "glm" can have different likelihoods or
## parameters.
.glm_inputs <- function(object) {
    unsupported <- setdiff(class(object), c("brglmFit", "mdyplFit", "glm", "lm"))
    if (length(unsupported) > 0L) {
        stop("objects of class ", paste(sQuote(unsupported, FALSE), collapse = ", "),
             " are not supported", call. = FALSE)
    }
    mf <- model.frame(object)
    list(x = model.matrix(object),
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
