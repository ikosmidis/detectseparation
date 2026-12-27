#' detectseparation: Detect Separation and Classify Maximum Likelihood Estimates
#'
#' \pkg{detectseparation} provides methods for detecting separation and
#' classifying maximum likelihood estimates in binomial- and
#' Poisson-response generalized linear models, and in models with related
#' likelihoods, such as multinomial logit models (baseline-category logit
#' models), discrete choice models, sequential models for ordinal
#' responses, models for paired comparisons, and Plackett-Luce models for
#' rankings. It also provides post-fit diagnostics for separation.
#'
#' * [detect_separation()] detects separation and classifies maximum
#'   likelihood estimates of individual regression parameters. For
#'   binomial models it can also distinguish complete from
#'   quasi-complete separation.
#'
#' * [detect_infinite_estimates()] checks whether a finite likelihood
#'   maximizer exists and classifies individual parameter
#'   estimates. In log-binomial models, geometric separation and the
#'   existence of a finite likelihood maximizer are separate
#'   questions.
#'
#' * [classify_linear_combination()] uses the result of either
#'   detection method to classify the maximum likelihood estimate of a
#'   linear combination specified in the original parameterization.
#'
#' * [check_infinite_estimates()] monitors ratios of estimated
#'   standard errors across successive refits of binomial and Poisson
#'   GLMs and multinomial models fitted with [brglm2::brmultinom()] or
#'   [brglm2::bracl()], to provide a post-fit diagnostic for
#'   separation.
#'
#' The two detection methods can be supplied as the `method` argument
#' to [glm()], or applied to the fitted model object. They can also be
#' applied to multinomial logit models (baseline-category logit models)
#' and adjacent-category logit models fitted with [nnet::multinom()],
#' [brglm2::brmultinom()], [brglm2::bracl()] or [VGAM::vglm()], to
#' discrete choice models fitted with [mlogit::mlogit()], to
#' sequential models for ordinal responses, such as continuation-ratio
#' models, fitted with [VGAM::vglm()], to models for paired
#' comparisons fitted with [BradleyTerry2::BTm()], and to Plackett-Luce
#' models fitted with [PlackettLuce::PlackettLuce()].
#'
#' Along every likelihood-maximizing sequence, an estimate classified
#' as finite stays bounded, and one classified as diverging tends to
#' positive or negative infinity according to its classification. For
#' an indeterminate estimate, any prescribed sequence of real values
#' can be realized along a likelihood-maximizing sequence. See
#' [detect_separation()] for link assumptions and conditions for
#' convergence to a common finite limit.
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
#' @importFrom stats model.frame model.matrix model.offset model.response model.weights
#' @importFrom graphics matplot
#'
"_PACKAGE"

#' Post-fit checks for separation
#'
#' Methods that successively refit a model and monitor ratios of
#' estimated standard errors as a diagnostic of separation.  See
#' [check_infinite_estimates.glm()] for supported models and
#' interpretation.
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
