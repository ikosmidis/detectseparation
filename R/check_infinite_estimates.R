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


#' A simple diagnostic of whether the maximum likelihood estimates are
#' infinite
#'
#'
#' @param object the result of a [glm()] call.
#' @param nsteps starting from `maxit = 1`, the GLM is refitted
#'     for `maxit = 2`, `maxit = 3`, \ldots, `maxit =
#'     nsteps`. Default value is `20`.
#' @param ... currently not used.
#'
#' @return
#'
#' An object of class `inf_check` that has a [plot()] method.
#'
#' @details
#'
#' [check_infinite_estimates()] attempts to identify the occurrence
#' of infinite estimates in GLMs with binomial or Poisson responses by
#' successively refitting the model. At each iteration the maximum
#' number of allowed IWLS iterations is fixed starting from 1 to
#' `nsteps` (by setting `control = glm.control(maxit = j)`,
#' where `j` takes values `1, ..., nsteps` in
#' [glm()]. For each value of `maxit`, the estimated
#' asymptotic standard errors are divided to the corresponding ones
#' from `control = glm.control(maxit = 1)`. Following the diagnostic
#' approach of Lesaffre & Albert (1989), diverging ratios indicate loss
#' of information associated with separation.
#' They do not determine the sign of an infinite coefficient limit or
#' distinguish it from an indeterminate coefficient limit. In particular,
#' a coefficient may remain finite along the fitting sequence while its
#' standard-error ratios grow. For coefficient classifications in
#' binomial- and Poisson-response GLMs, see [detect_separation()].
#'
#' For Poisson models, the original responses and fitting method are used
#' in the successive refits. With the log link, the expected information
#' is \eqn{X^\top \mathrm{diag}(w_i\mu_i)X}, where \eqn{w_i} are the
#' prior weights. As separated zero-response means tend to zero, their
#' information contributions vanish, and the standard-error ratios can
#' reveal the resulting loss of information. This is a numerical diagnostic;
#' it does not supply the classifications established by the LP methods.
#'
#' [check_infinite_estimates()] can also be used to identify the
#' occurrence of infinite estimates in baseline category logit models
#' for nominal responses (see [brglm2::brmultinom()]), and adjacent category
#' logit models for ordinal responses (see [brglm2::bracl()]).
#'
#' @return
#'
#' A matrix inheriting from class `inf_check`, with `nsteps`
#' rows and `p` columns, where `p` is the number of model
#' parameters. A [plot()] method is provided for `inf_check`
#' objects for the easy inspection of the ratios of the standard
#' errors.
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
#' @seealso [nnet::multinom()],
#'     [detect_separation()],
#'     [brglm2::brmultinom()],
#'     [brglm2::bracl()]
#'
#' @references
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
#' # endometrial data from Heinze \& Schemper (2002) (see ?endometrial)
#' data("endometrial", package = "detectseparation")
#' endometrial_ml <- glm(HG ~ NV + PI + EH, data = endometrial,
#'                       family = binomial("probit"))
#' # clearly the maximum likelihood estimate for the coefficient of
#' # NV is infinite
#' (estimates <- check_infinite_estimates(endometrial_ml))
#' plot(estimates)
#'
#' # The log-rate coefficient for a group with only zero counts diverges.
#' counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
#' poisson_ml <- glm(y ~ group, data = counts, family = poisson())
#' check_infinite_estimates(poisson_ml)
#'
#'
#' \donttest{
#' # Aligator data (Agresti, 2002, Table~7.1)
#' if (requireNamespace("brglm2", quietly = TRUE)) {
#'     data("alligators", package = "brglm2")
#'     all_ml <- brglm2::brmultinom(foodchoice ~ size + lake , weights = round(freq/3),
#'                          data = alligators, type = "ML", ref = 1)
#'     # Clearly some estimated standard errors diverge as the number of
#'     # Fisher scoring iterations increases
#'     plot(check_infinite_estimates(all_ml))
#'     # Bias reduction the brglm2 R packages can be used to get finite estimates
#'     all_br <- brglm2::brmultinom(foodchoice ~ size + lake , weights = round(freq/3),
#'                          data = alligators, ref = 1)
#'     plot(check_infinite_estimates(all_br))
#' }
#' }
#' @export
check_infinite_estimates.glm <- function(object, nsteps = 20, ...) {
    valid_classes <- c("glm", "brglmFit", "brmultinom")
    is_brmultinom <- inherits(object, "brmultinom")
    if (!inherits(object, valid_classes)) {
        warning("`check_infinite_estimates()` has been designed for objects of class 'glm', 'brglmFit', 'brmultinom'")
    }
    if (!(object$family$family %in% c("binomial", "poisson")) && !is_brmultinom) {
        warning("`check_infinite_estimates()` has been designed for binomial-, Poisson-, or multinomial-response models")
    }
    if (is_brmultinom) {
        betas <- coef(object)
        dims <- dim(betas)
        betasNames <- paste(rep(colnames(betas), dims[1]), rownames(betas), sep = ":")
        betas <- c(betas)
        names(betas) <- betasNames
    }
    else {
        betas <- coef(object)
        betasNames <- names(betas)
    }
    eps <- .Machine$double.eps
    noNA <- !is.na(betas)
    stdErrors <- matrix(0, nsteps, length(betas))
    start <- NULL
    for (i in 1:nsteps) {
        if (is_brmultinom) {
            suppressWarnings(temp.object <- update(object, control = list(maxit = i, epsilon = eps, type = object$type), start = start))
            stdErrors[i, noNA] <- sqrt(diag(vcov(temp.object))[noNA])
        }
        else {
            suppressWarnings(temp.object <- update(object, control = list(maxit = i, epsilon = eps), start = start))
            stdErrors[i, noNA] <- summary(temp.object)$coef[betasNames[noNA], "Std. Error"]
        }
        start <- c(coef(temp.object))
    }
    res <- sweep(stdErrors, 2, stdErrors[1, ], "/")
    colnames(res) <- betasNames
    class(res) <- "inf_check"
    res
}

#' @export
plot.inf_check <- function(x, tol = 1e+2, ...) {
    ## heuristic for determining ploting ranges
    keep <- colSums(!is.na(x)) > 0L
    x <- x[, keep, drop = FALSE]
    sds <- apply(x, 2, sd)
    matplot(x, type = "l", lty = 1, ylim = range(x[, sds < tol]) * c(1, 1.5),
            ylab = "Standard error ratio", xlab = "Iteration budget")
}
