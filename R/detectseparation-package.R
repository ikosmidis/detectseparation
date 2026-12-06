#' detectseparation: Detect Separation and Classify Maximum Likelihood Estimates
#'
#' \pkg{detectseparation} detects separation and classifies maximum likelihood
#' estimates of regression parameters and their linear combinations in
#' binomial- and Poisson-response generalized linear models. It also provides
#' post-fit checks for separation in
#' models with categorical or Poisson responses.
#'
#' The key methods are [detect_separation()], [detect_infinite_estimates()],
#' [classify_linear_combination()], and [check_infinite_estimates()].
#'
#' Classifications describe likelihood-maximizing sequences. Finite means
#' bounded along every such sequence; positive and negative infinity mean
#' divergence with that sign along every such sequence. Indeterminate means
#' that any prescribed sequence of real values can be realized along a
#' likelihood-maximizing sequence. Aliasing and unresolved numerical
#' calculations are recorded separately. See [detect_separation()] for the
#' assumptions, coefficient flags, and uniqueness of finite limits, and
#' [classify_linear_combination()] for combinations in the original
#' parameterization. Post-fit diagnostics monitor ratios of estimated
#' standard errors; use the LP methods for these classifications.
#'
#' # Declaration of AI-Assisted Development
#'
#' Generative artificial intelligence tools were used to assist with
#' selected aspects of software implementation, testing and
#' documentation.
#'
#' The use of these tools was limited to supporting the development
#' process. The scientific methodology, computational objectives, and
#' final decisions concerning the package remain the responsibility of
#' its human authors. AI-assisted material is subject to the same
#' review, testing, and quality standards as other contributions to
#' the package.
#'
#' This declaration is provided in the interest of transparency and
#' reproducibility. It does not modify the licensing terms of the
#' software.
#'
#' @seealso [detect_separation()], [detect_infinite_estimates()],
#'     [classify_linear_combination()], [check_infinite_estimates()]
#'
#' @name detectseparation
#' @import ROI.plugin.lpsolve
#' @importFrom stats coef coefficients gaussian update vcov sd binomial nobs
#' @importFrom graphics matplot
#'
"_PACKAGE"

#' Post-fit checks for separation
#'
#' Dispatch to methods that successively refit a model and monitor
#' ratios of estimated standard errors as a diagnostic of separation.
#' See [check_infinite_estimates.glm()] for supported models and interpretation.
#'
#' @param object a fitted model object (e.g. the result of a
#'     [glm()] call).
#' @param ... other options to be passed to the method.
#'
#' @seealso [check_infinite_estimates.glm()], [detect_separation()],
#'     [classify_linear_combination()]
#' @export
check_infinite_estimates <- function(object, ...) {
    UseMethod("check_infinite_estimates")
}
