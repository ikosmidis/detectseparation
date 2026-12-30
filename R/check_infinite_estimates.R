# Copyright (C) 2016- Ioannis Kosmidis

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


#' Check for separation using ratios of estimated standard errors
#'
#' Successively refits a model and monitors ratios of estimated
#' standard errors as a diagnostic of separation.
#'
#' @param object a binomial or Poisson fit from [glm()], or a fit from
#'     [brglm2::brmultinom()], [brglm2::bracl()], [VGAM::vglm()],
#'     [mlogit::mlogit()], [survival::coxph()] or [survival::clogit()].
#' @param nsteps starting from `maxit = 1`, the model is refitted for
#'     `maxit = 2`, `maxit = 3`, \ldots, `maxit = nsteps`. Default
#'     value is `20`.
#' @param ... currently not used.
#'
#' @details
#'
#' [check_infinite_estimates()] successively refits the model from a
#' [glm()], [brglm2::brmultinom()], [brglm2::bracl()], [VGAM::vglm()],
#' [mlogit::mlogit()], [survival::coxph()] or [survival::clogit()] call,
#' and computes ratios of estimated standard errors of the
#' coefficients. At each refit the maximum number of allowed
#' iterations is fixed starting from 1 to `nsteps`. For each maximum
#' number of iterations, the estimated asymptotic standard errors are
#' divided by the corresponding ones from the first fit. Following the
#' diagnostic approach of Lesaffre & Albert (1989), growth in these
#' ratios can indicate separation.
#'
#' The refits always use maximum likelihood, whatever the estimation
#' method of `object`. Hence, a bias-reduced fit gives the same ratios as
#' the corresponding maximum likelihood fit. Fits from the \pkg{brglm} R
#' package are an error. So are the results of [detect_separation()] and
#' [detect_infinite_estimates()] used as [glm()] methods, which have
#' classifications in place of estimates.
#'
#' The dispersion is fixed at one when computing the standard errors.
#' Hence, fits with the [quasibinomial()] and [quasipoisson()] families
#' give the same ratios as the corresponding binomial and Poisson fits.
#'
#' For fits from [VGAM::vglm()], the family is not checked. Objects of
#' classes that extend `"vglm"`, such as those from [VGAM::vgam()], are
#' an error. [VGAM::vglm()] can stop with an error when fitted
#' probabilities are numerically zero or one. If that happens in a
#' refit, a smaller `nsteps` gives the ratios up to that refit.
#'
#' For fits from [mlogit::mlogit()], the kind of model is not checked,
#' and the refits use the convergence tolerances of the fit. There are
#' no ratios for parameters that are held fixed.
#'
#' For fits from [survival::coxph()] and [survival::clogit()], the
#' standard errors are those from the model, also when the fit has
#' robust ones. [survival::coxph()] drops the parameters it finds
#' redundant, and their ratios are `NA`. When an estimate diverges,
#' [survival::coxph()] ends up dropping that parameter, too, and the
#' ratios of all parameters are `NA` from that refit on. Fits with
#' penalized terms and multi-state models are an error.
#'
#' Fits from [nnet::multinom()] have no method. The same model can be
#' fitted with [brglm2::brmultinom()], and that fit can be checked.
#' Fits from [PlackettLuce::PlackettLuce()] have no method either. The
#' refits would need `npseudo = 0`, for maximum likelihood, and then
#' [PlackettLuce::PlackettLuce()] stops with an error when the network
#' of wins and losses is not strongly connected.
#'
#' For definitive coefficient classifications, see [detect_separation()]
#' and [detect_infinite_estimates()], which also have methods for fits
#' from [brglm2::brmultinom()], [brglm2::bracl()], [VGAM::vglm()],
#' [mlogit::mlogit()], [survival::coxph()], [survival::clogit()],
#' [nnet::multinom()] and [PlackettLuce::PlackettLuce()].
#'
#' @return
#'
#' A matrix inheriting from class `inf_check`, with `nsteps` rows and
#' `p` columns, where `p` is the number of model parameters. The
#' columns have the names of the parameters. For fits from
#' [brglm2::brmultinom()] and [brglm2::bracl()], these are the names
#' in `vcov(object)`, as in [detect_separation()]. A [plot()] method
#' is provided for `inf_check` objects for the easy inspection of the
#' ratios of the standard errors.
#'
#' @note
#'
#' For the definition of complete and quasi-complete separation, see
#' Albert and Anderson (1984). Kosmidis and Firth (2021) prove that
#' the reduced-bias estimator that results by the penalization of the
#' logistic regression log-likelihood by Jeffreys prior takes always
#' finite values, even when some of the maximum likelihood estimates
#' are infinite. The reduced-bias estimates can be computed using the
#' \pkg{brglm2} R package.
#'
#' @seealso [detect_separation()], [brglm2::brmultinom()],
#'     [brglm2::bracl()], [VGAM::vglm()], [mlogit::mlogit()],
#'     [survival::coxph()], [survival::clogit()]
#'
#' @references
#'
#' Albert A. and Anderson J. A. (1984). On the existence of maximum
#' likelihood estimates in logistic regression models. *Biometrika*,
#' **71**, 1–10. \doi{10.1093/biomet/71.1.1}
#'
#' Lesaffre, E., & Albert, A. (1989). Partial Separation in Logistic
#' Discrimination. *Journal of the Royal Statistical Society. Series B
#' (Methodological)*, **51**, 109-116
#'
#' Kosmidis I. and Firth D. (2021). Jeffreys-prior penalty, finiteness
#' and shrinkage in binomial-response generalized linear
#' models. *Biometrika*, **108**, 71–82
#'
#' @examples
#'
#' # endometrial data from Heinze & Schemper (2002) (see ?endometrial)
#' data("endometrial", package = "detectseparation")
#' endometrial_ml <- glm(HG ~ NV + PI + EH, data = endometrial,
#'                       family = binomial("probit"))
#' # The standard-error ratios for NV grow under separation.
#' (estimates <- check_infinite_estimates(endometrial_ml))
#' plot(estimates)
#'
#' # The log-rate estimate for a group with only zero counts diverges to -Inf.
#' counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
#' poisson_ml <- glm(y ~ group, data = counts, family = poisson())
#' check_infinite_estimates(poisson_ml)
#'
#'
#' \donttest{
#' # Alligator data (Agresti, 2002, Table 7.1)
#' if (requireNamespace("brglm2", quietly = TRUE)) {
#'     data("alligators", package = "brglm2")
#'     all_ml <- brglm2::brmultinom(foodchoice ~ size + lake , weights = round(freq/3),
#'                          data = alligators, type = "ML", ref = 1)
#'     # Clearly some estimated standard errors diverge as the number of
#'     # Fisher scoring iterations increases
#'     plot(check_infinite_estimates(all_ml))
#' }
#'
#' # The same model fitted with VGAM
#' if (requireNamespace("VGAM", quietly = TRUE) &&
#'     requireNamespace("brglm2", quietly = TRUE)) {
#'     data("alligators", package = "brglm2")
#'     all_vglm <- VGAM::vglm(foodchoice ~ size + lake, weights = round(freq/3),
#'                            family = VGAM::multinomial(refLevel = 1),
#'                            data = alligators, subset = round(freq/3) > 0)
#'     plot(check_infinite_estimates(all_vglm))
#' }
#'
#' # Choice of transport in the ModeCanada data of mlogit. No traveller in
#' # the group "both" chooses the bus
#' if (requireNamespace("mlogit", quietly = TRUE)) {
#'     data("ModeCanada", package = "mlogit")
#'     travellers <- transform(as.data.frame(ModeCanada),
#'                             group = factor((urban == 2) + 2 * (income == 70),
#'                                            labels = c("neither", "urban",
#'                                                       "income", "both")))
#'     transport <- mlogit::mlogit(choice ~ cost + freq + ovt | group,
#'                                 data = travellers, idx = c("case", "alt"))
#'     plot(check_infinite_estimates(transport))
#' }
#'
#' # Time to tumour in rats, by treatment and sex. No treated male has a
#' # tumour
#' if (requireNamespace("survival", quietly = TRUE)) {
#'     tumours <- survival::coxph(survival::Surv(time, status) ~ rx * sex,
#'                                data = survival::rats,
#'                                control = survival::coxph.control(iter.max = 0))
#'     plot(check_infinite_estimates(tumours))
#' }
#' }
#' @export
check_infinite_estimates <- function(object, ...) {
    UseMethod("check_infinite_estimates")
}

#' @rdname check_infinite_estimates
#' @export
check_infinite_estimates.glm <- function(object, nsteps = 20, ...) {
    stopifnot(nsteps >= 1)
    is_brmultinom <- inherits(object, "brmultinom")
    if (inherits(object, "brglm")) {
        ## The refits set `control`, which matches two arguments of brglm()
        stop("objects of class 'brglm' are not supported", call. = FALSE)
    }
    if (inherits(object, c("detect_separation", "detect_infinite_estimates"))) {
        ## These have classifications in place of estimates
        stop("objects of class ", sQuote(class(object)[1L], FALSE), " are not supported",
             call. = FALSE)
    }
    if (!(.response_family(object$family) %in% c("binomial", "poisson")) && !is_brmultinom) {
        warning("`check_infinite_estimates()` has been designed for binomial-, Poisson-, or multinomial-response models")
    }
    if (is_brmultinom) {
        ## The standard errors are in the order of vcov(), which is not that
        ## of the matrix of estimates
        betasNames <- rownames(vcov(object))
    }
    else {
        betas <- coef(object)
        betasNames <- names(betas)
        noNA <- !is.na(betas)
    }
    eps <- .Machine$double.eps
    stdErrors <- matrix(0, nsteps, length(betasNames))
    start <- NULL
    ## Separation is about the maximum likelihood estimates, so the refits use
    ## maximum likelihood, however the original model was fitted
    for (i in 1:nsteps) {
        if (is_brmultinom) {
            suppressWarnings(temp.object <- update(object, control = list(maxit = i, epsilon = eps, type = "ML"), start = start))
            stdErrors[i, ] <- sqrt(diag(vcov(temp.object)))
        }
        else {
            suppressWarnings(temp.object <- update(object, method = "glm.fit", control = list(maxit = i, epsilon = eps), start = start))
            ## The estimated dispersion of quasi-likelihood fits can tend to zero
            ## under separation, at a rate that hides the growth in the standard errors
            stdErrors[i, noNA] <- summary(temp.object, dispersion = 1)$coef[betasNames[noNA], "Std. Error"]
        }
        start <- c(coef(temp.object))
    }
    res <- sweep(stdErrors, 2, stdErrors[1, ], "/")
    colnames(res) <- betasNames
    class(res) <- "inf_check"
    res
}

#' @rdname check_infinite_estimates
#' @export
check_infinite_estimates.vglm <- function(object, nsteps = 20, ...) {
    stopifnot(nsteps >= 1)
    .stop_unsupported_class(object, "vglm")
    betasNames <- names(object@coefficients)
    stdErrors <- matrix(0, nsteps, length(betasNames))
    ## The refits use the control settings of the fit, which can be part of
    ## the model, as `xij` is
    control <- object@control
    control$epsilon <- .Machine$double.eps
    start <- NULL
    for (i in 1:nsteps) {
        control$maxit <- i
        ## vglm() takes `maxit` from `...` for categorical responses,
        ## whatever its value in `control`
        suppressWarnings(temp.object <- update(object, coefstart = start, control = control, maxit = i))
        stdErrors[i, ] <- sqrt(diag(VGAM::vcovvlm(temp.object)))
        start <- temp.object@coefficients
    }
    res <- sweep(stdErrors, 2, stdErrors[1, ], "/")
    colnames(res) <- betasNames
    class(res) <- "inf_check"
    res
}

#' @rdname check_infinite_estimates
#' @export
check_infinite_estimates.mlogit <- function(object, nsteps = 20, ...) {
    stopifnot(nsteps >= 1)
    .stop_unsupported_class(object, c("mlogit", "micsr"))
    ## Parameters that are held fixed have no standard errors
    betasNames <- names(object$coefficients)[!attr(object$coefficients, "fixed")]
    stdErrors <- matrix(0, nsteps, length(betasNames))
    start <- NULL
    for (i in 1:nsteps) {
        ## mlogit() evaluates the settings of its optimizer in its own
        ## frame, so the call has their values, and not their names
        suppressWarnings(temp.object <- do.call("update", list(object, start = start, iterlim = i)))
        stdErrors[i, ] <- sqrt(diag(vcov(temp.object)))
        start <- c(temp.object$coefficients)
    }
    res <- sweep(stdErrors, 2, stdErrors[1, ], "/")
    colnames(res) <- betasNames
    class(res) <- "inf_check"
    res
}

#' @rdname check_infinite_estimates
#' @export
check_infinite_estimates.coxph <- function(object, nsteps = 20, ...) {
    stopifnot(nsteps >= 1)
    .stop_unsupported_class(object, c("clogit", "coxph"))
    betasNames <- names(object$coefficients)
    stdErrors <- matrix(NA_real_, nsteps, length(betasNames))
    ## coxph() starts from zero
    start <- numeric(length(betasNames))
    ## `timefix` sets which times are tied, so it is part of the model
    control <- survival::coxph.control(timefix = isTRUE(object$timefix))
    for (i in 1:nsteps) {
        control$iter.max <- i
        suppressWarnings(temp.object <- update(object, init = start, control = control))
        moved <- !is.na(temp.object$coefficients)
        start[moved] <- temp.object$coefficients[moved]
        ## The variance of a fit that runs out of iterations is not always
        ## the inverse of the information at its estimates. That of a fit
        ## with no iterations is, at the initial values
        control$iter.max <- 0
        suppressWarnings(temp.object <- update(object, init = start, control = control))
        ## The variance from the model, also for fits with a robust variance
        variance <- diag(if (is.null(temp.object$naive.var)) temp.object$var else temp.object$naive.var)
        ## coxph() gives no estimate, or variance zero, to the columns it
        ## drops as redundant
        estimated <- which(moved & variance > 0)
        if (i == 1) {
            first <- estimated
        }
        ## When an estimate diverges, coxph() ends up dropping its column, and
        ## the standard errors that follow are from another model
        if (!identical(estimated, first)) {
            break
        }
        stdErrors[i, estimated] <- sqrt(variance[estimated])
    }
    res <- sweep(stdErrors, 2, stdErrors[1, ], "/")
    colnames(res) <- betasNames
    class(res) <- "inf_check"
    res
}

#' @export
plot.inf_check <- function(x, tol = 1e+02, ...) {
    ## heuristic for determining ploting ranges
    keep <- colSums(!is.na(x)) > 0L
    x <- x[, keep, drop = FALSE]
    sds <- apply(x, 2, sd, na.rm = TRUE)
    axis_values <- x[, which(sds < tol), drop = FALSE]
    if (!length(axis_values)) {
        axis_values <- x[is.finite(x)]
    }
    if (!length(axis_values)) {
        stop("No finite standard-error ratios to plot", call. = FALSE)
    }
    matplot(x, type = "l", lty = 1, ylim = range(axis_values, na.rm = TRUE) * c(1, 1.5),
            ylab = "Standard error ratio", xlab = "Iteration budget", ...)
}
