# Copyright (C) 2017- Ioannis Kosmidis, Dirk Schumacher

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

#' Detect separation and classify maximum likelihood estimates of
#' regression parameters
#'
#' Detect separation in binomial- and Poisson-response generalized linear
#' models, and in models with related likelihoods, such as multinomial
#' logit models (baseline-category logit models), discrete choice models,
#' sequential models for ordinal responses, models for paired
#' comparisons, Plackett-Luce models for rankings, and Cox proportional
#' hazards models. [detect_separation()] can be used as a pre-fit method for
#' [glm()] or applied to a fitted model object. Separation detection uses
#' the linear programming methods developed in Konis (2007). Individual
#' parameter estimates are classified as finite, diverging to positive or
#' negative infinity, or indeterminate.
#'
#' @aliases detectSeparation print.detect_separation
#'
#' @param x a design matrix of dimension `n * p`, or an object of class
#'     `"glm"`, `"multinom"`, `"brmultinom"`, `"bracl"`, `"vglm"`,
#'     `"mlogit"`, `"PlackettLuce"`, or `"coxph"`.
#' @param y a response vector of length `n`, or for binomial models a
#'     two-column matrix of success and failure counts.
#' @param weights an optional numeric vector of prior observation weights.
#'     With `NULL`, every observation has prior weight one.
#' @param control a list of parameters controlling separation
#'     detection. See `detect_separation_control()` for details.
#' @param family a [binomial()], [quasibinomial()], [poisson()], or
#'     [quasipoisson()] family object. Other families, including the
#'     default, are an error.
#' @param start currently not used.
#' @param mustart currently not used.
#' @param etastart currently not used.
#' @param offset currently not used.
#' @param intercept currently not used.
#' @param singular.ok logical. If `FALSE`, a singular model is an
#'     error.
#' @param ... arguments used to form the default `control` argument, if
#'     it is not supplied. They are ignored otherwise.
#'
#' @details
#'
#' After excluding observations with zero effective weight, each column
#' is divided by its largest absolute entry, with zero columns left as
#' they are. A QR decomposition of this scaled matrix identifies
#' aliased columns. Separation detection and classification use the
#' full-rank parameterization defined by the remaining columns.
#'
#' The bounded direction LPs use \eqn{|d_j| \le 1/s_j} in the original
#' units, where \eqn{s_j} is the largest absolute entry of the
#' corresponding retained column. Equivalently, they use unit bounds
#' in the scaled coordinates.
#'
#' Separation and its type depend only on the column space of the
#' model matrix. The linear program that detects separation and the
#' one for the type of separation use, in place of the retained
#' columns, an orthonormal basis of their column space, with each
#' vector of the basis divided by its largest absolute entry. Their
#' bounds are unit bounds in the coordinates of that basis.
#'
#' [detect_separation()] can be supplied as the `method` argument to
#' [glm()]. [detectSeparation()] is an alias. [detect_separation()] is
#' a generic function. Its default method takes a design matrix and a
#' response vector, and is the one used by [glm()].
#'
#' The method for objects of class `"glm"` takes the model matrix,
#' response, prior weights, and family from a fitted model, and
#' gives the same results as refitting it with `method =
#' "detect_separation"`. The estimates in the object are not used, so
#' the fit need not have converged. Fits from [brglm2::brglm_fit()],
#' [brglm2::mdyplFit()], and the \pkg{brglm} R package are also
#' supported, and the results refer to the maximum likelihood estimates
#' of the same model. Objects of classes that inherit from `"glm"` and are
#' not mentioned in this page are an error.
#'
#' ## Binomial models
#'
#' Express the binomial responses as success and failure counts, and
#' let \eqn{X_1} and \eqn{X_0} contain the model-matrix rows with
#' positive success and failure counts, respectively. An observation
#' with both successes and failures contributes a row to both
#' matrices. With \eqn{A = [X_1^\top, -X_0^\top]^\top}, the separation
#' cone is \eqn{C = \{d: A d \ge 0\}}. Its nonzero elements are
#' separating directions, and the components of \eqn{A d} are signed
#' margins.
#'
#' In the retained full-rank parameterization, complete separation
#' occurs when some direction in \eqn{C} has every signed margin
#' strictly positive.  Quasi-complete separation occurs when \eqn{C
#' \ne \{0\}} but no direction exists having all signed margins
#' strictly positive. Overlap occurs when \eqn{C = \{0\}}. These are
#' the separation conditions of Albert and Anderson (1984).
#'
#' When separation is detected in a binomial model and
#' `separation_type = TRUE`, an additional linear program solved via
#' ROI maximizes the minimum signed margin \eqn{\min_i (Ad)_i},
#' subject to \eqn{|d_j| \le 1/s_j} for each retained coefficient.
#'
#' For binomial models with a continuous, strictly increasing inverse
#' link \eqn{G(t)} from the real line onto \eqn{(0,1)} and fixed finite
#' offsets, overlap is equivalent to the existence of a finite maximizing
#' parameter vector in the retained parameterization. Under separation,
#' no finite parameter vector attains the log-likelihood supremum, and at
#' least one parameter estimate is classified as diverging or
#' indeterminate. The inverse-link assumptions cover logit, probit,
#' log-log, complementary log-log, and cauchit links. The classification
#' is the same for all links that satisfy them.
#'
#' Kosmidis (2026, Section 4) describes the linear programs for
#' detecting separation, distinguishing complete from quasi-complete
#' separation, and classifying coefficient estimates.
#'
#' The links that can be specified in `family` for binomial models are
#' `"logit"`, `"probit"`, `"cauchit"`, `"cloglog"`, and `"log"`. Any other
#' link produces an error. For other links that satisfy the inverse-link
#' assumptions, such as the log-log link, the classification is obtained
#' using `family = binomial()`.
#'
#' Models for paired comparisons are binomial models, where the linear
#' predictor is the difference in ability between the two players in each
#' contest, plus any contest-specific effects. Examples are the
#' Bradley-Terry model, with a logit link, and the Thurstone-Mosteller
#' model, with a probit link. Hence, the above also applies to fits from
#' [BradleyTerry2::BTm()], with any of the links it supports. If a separate
#' ability is estimated for each player, the parameters are the abilities
#' relative to the reference player, and
#' [classify_linear_combination()] can be used to compare other players.
#' Models with random effects and fits with `model = FALSE` are not
#' supported.
#'
#' ## Log-binomial models
#'
#' In log-binomial models, an intercept and finite offsets guarantee a
#' finite log-likelihood at some finite coefficient vector. The methods
#' check for an intercept in the retained design matrix. For models
#' without an intercept, they issue a warning and assume that such a
#' vector exists. This requires nonpositive linear predictors for all
#' observations with positive effective weight and strictly negative
#' predictors for those with at least one failure.
#'
#' [detect_separation()] uses \eqn{C} to check for geometric separation,
#' which can coexist with a finite likelihood maximizer in a log-binomial
#' model. [detect_infinite_estimates()] checks finiteness using the
#' likelihood recession cone from Schwendinger et al. (2021), with
#' \eqn{X_1 d = 0} and \eqn{X_0 d \le 0}. Both functions use this cone
#' to classify coefficient estimates.
#'
#' ## Poisson models
#'
#' For Poisson regression, the inverse link function must be
#' continuous and strictly increasing, with limits zero and infinity
#' as the predictor tends to negative and positive infinity,
#' respectively. The log link satisfies these conditions, hence
#' Poisson log-linear models are fully supported. The classification
#' is the same for all other links that satisfy those conditions, and
#' can be obtained using `family = poisson()`. Specifying any link
#' other than `"log"` produces an error.
#'
#' Let \eqn{X_+} and \eqn{X_0} contain the model-matrix rows for
#' positive and zero Poisson responses. The Poisson separation cone is
#' \eqn{\{d: X_+ d = 0, X_0 d \le 0\}}. A separating direction
#' strictly decreases at least one zero-response predictor. Following
#' Kosmidis (2026, Section 6.1), each positive response is recoded
#' internally as one success and one failure, and each zero response
#' as one failure. The resulting binomial representation has the same
#' cone, so the existing global and coefficient-wise linear programs
#' apply. For Poisson models, `separation_type` is ignored.
#'
#' ## Quasi-binomial and quasi-Poisson models
#'
#' The [quasibinomial()] and [quasipoisson()] families have the same
#' estimating equations for the regression parameters as the
#' [binomial()] and [poisson()] families with the same link. They are
#' handled as the corresponding binomial and Poisson models, and the
#' supplied family is retained in the result.
#'
#' ## Multinomial logit models
#'
#' The methods for objects of class `"multinom"` from
#' [nnet::multinom()], `"brmultinom"` from [brglm2::brmultinom()], and
#' `"bracl"` from [brglm2::bracl()] use only the responses, model
#' matrix, and weights of the fitted model. Let \eqn{s_{ij}(d)} be the
#' change in the predictor of category \eqn{j} at the \eqn{i}th row of
#' the model matrix, relative to the reference category, along the
#' direction \eqn{d}. The separation cone consists of the directions
#' with \eqn{s_{ij}(d) \ge s_{ik}(d)} for every category \eqn{j} with
#' a positive count at row \eqn{i}, and every other category
#' \eqn{k}. The linear programs above apply with these comparisons as
#' the signed margins. See Kosmidis (2026, Sections 6.2 and 6.3).
#'
#' The parameters are those of the fitted model: baseline-category
#' logits, which are relative to the reference category, for `"multinom"`
#' and `"brmultinom"` objects, and adjacent-category logits for `"bracl"` objects, including those with
#' `parallel = TRUE`. Their names are the ones in the
#' variance-covariance matrix of the fit, for example
#' `"category:variable"`. Aliased parameters are identified, even if
#' the fitting function returns estimates for them. Models with
#' `censored = TRUE` in [nnet::multinom()] are not supported.
#'
#' The separation cone is defined in the same way for objects of class
#' `"vglm"` from [VGAM::vglm()] with family [VGAM::multinomial()], or [VGAM::acat()] with its default
#' link. The parameters, and their names, are the ones that [coef()]
#' returns for the fit. Constraints on the parameters, such as those from
#' `parallel`, are taken into account, as are covariates that vary by
#' category, which are specified through the `xij` argument. Hence,
#' conditional logit models, where all alternatives are available in every
#' choice, are also supported.
#'
#' ## Discrete choice models
#'
#' The method for objects of class `"mlogit"` from [mlogit::mlogit()]
#' supports multinomial logit models with alternative-specific and
#' individual-specific covariates, where the available alternatives can
#' differ between choices. The separation cone consists of the directions
#' along which the change in the predictor of each chosen alternative is
#' at least as large as that of every other alternative that was available
#' for the same choice. The linear programs above apply with these
#' comparisons as the signed margins.
#'
#' Multinomial probit models are supported only if all covariance
#' parameters are held fixed, through the `constPar` argument of
#' [mlogit::mlogit()]. The separation cone, and hence the classifications,
#' are then the same as for the multinomial logit model with the same model
#' matrix.
#'
#' Nested, heteroscedastic, and mixed logit models, fits with regression
#' parameters held fixed, and data with more than one chosen alternative in
#' a choice set are an error. The estimates are not used, so logit models
#' can be set up with `iterlim = 0` in [mlogit::mlogit()].
#'
#' ## Sequential models for ordinal responses
#'
#' Continuation-ratio and stopping-ratio models are supported through
#' objects of class `"vglm"` from [VGAM::vglm()], with family
#' [VGAM::cratio()] or [VGAM::sratio()], including `reverse = TRUE`, and
#' logit, probit, complementary log-log, or cauchit link. The likelihood
#' of these models is a product of binomial likelihoods, one for each stage
#' that an observation reaches, with the same parameters and link (Kosmidis,
#' 2026, Section 5). Hence, all statements about binomial models apply.
#'
#' The terminology is that of the **VGAM** package. With the default
#' `reverse = FALSE`, the link applies to
#' \eqn{P(Y = j \mid Y \ge j)}{P(Y = j | Y >= j)} in stopping-ratio
#' models, and to \eqn{P(Y > j \mid Y \ge j)}{P(Y > j | Y >= j)} in
#' continuation-ratio models. Other sources use "continuation ratio" for
#' the former.
#'
#' For all supported `"vglm"` objects, only the responses, model matrix,
#' and weights are used. Other families and links, fits with `x.arg =
#' FALSE` or `y.arg = FALSE`, and objects of classes that inherit from
#' `"vglm"`, such as those from [VGAM::vgam()], are an error.
#'
#' ## Plackett-Luce models
#'
#' The method for objects of class `"PlackettLuce"` from
#' [PlackettLuce::PlackettLuce()] uses only the rankings, the observed
#' tie orders, and the adherence of the rankers, if it was fixed through
#' the `adherence` argument. A ranking is viewed as a sequence of
#' choices, each from a set of alternatives. The probability of choosing
#' the set of items \eqn{S}, which are tied if there is more than one, is
#' proportional to
#' \deqn{f(S) = \delta_{|S|} \left(\prod_{i \in S} \alpha_i\right)^{1/|S|} ,}{
#' f(S) = delta_|S| * (prod_{i in S} alpha_i)^(1/|S|),}
#' where \eqn{\alpha_i} is the worth of item \eqn{i}, and
#' \eqn{\delta_n} represents the prevalence of ties of order \eqn{n},
#' with \eqn{\delta_1 = 1} (Turner et al., 2020; Firth et al., 2019). If
#' ranker \eqn{g} has adherence \eqn{\eta_g}, then the exponent is
#' \eqn{\eta_g/|S|}. The separation cone consists of the directions along
#' which \eqn{\log f(C)}{log f(C)} for each chosen set \eqn{C} increases
#' at least as much as \eqn{\log f(S)}{log f(S)} for every alternative
#' choice \eqn{S}. The linear programs above apply with these comparisons
#' as the signed margins.
#'
#' The results refer to the maximum likelihood estimates. Hence, they can
#' be infinite even if the estimates in the object are finite because of
#' pseudo-rankings, which [PlackettLuce::PlackettLuce()] uses by default,
#' or a normal prior on the log-worths. Models with adherence parameters
#' estimated using a gamma prior are not supported.
#'
#' The parameters are the log-worths relative to the reference item, which
#' is the first item, and any tie parameters on the log scale. Use
#' [classify_linear_combination()] for contrasts between other items. A
#' sufficient condition for finite estimates of the log-worths is that the
#' network of wins and losses implied by the rankings is strongly
#' connected; see [PlackettLuce::connectivity()]. The condition is also
#' necessary when there are no ties (Hunter, 2004; Turner et al., 2020,
#' Section 3.3). The tie parameters can have infinite estimates even if it
#' holds.
#'
#' If the items form clusters, and no ranking has items from more than one
#' cluster, then only contrasts within clusters are estimable. In that
#' case, one item is aliased in each cluster that does not have the
#' reference item, and the classifications for the other items in that
#' cluster are for their log-worths relative to the aliased item.
#'
#' ## Cox proportional hazards models
#'
#' The method for objects of class `"coxph"` from [survival::coxph()]
#' uses only the model matrix, the times, the event indicators, the
#' strata, and the method for tied event times. The partial likelihood
#' is a product of probabilities, one for each event, that the event
#' happens to the observation that had it and not to another
#' observation at risk at that time. The separation cone consists of
#' the directions along which the change in the predictor of each
#' observation with an event is at least as large as that of every
#' other observation at risk at the time of the event, in the same
#' stratum. Separation is also known as monotone likelihood for these
#' models (Bryson and Johnson, 1981; Heinze and Schemper, 2001).
#'
#' Tied event times are handled as set by the `ties` argument of
#' [survival::coxph()]. With `"efron"` and `"breslow"`, the predictors of
#' the observations with an event at the same time must also change
#' equally along the directions of the cone. With `"exact"`, the
#' comparisons are only with the observations at risk that do not have
#' an event at that time.
#'
#' The linear programs above apply with these comparisons as the signed
#' margins. Hence, separation is complete if, along some direction, the
#' change in the predictor of each observation with an event is strictly
#' larger than that of every observation it is compared with, and
#' quasi-complete otherwise. Separation is complete exactly when the
#' partial likelihood can get arbitrarily close to one. With `"efron"`
#' and `"breslow"`, separation is always quasi-complete if two or more
#' observations in a stratum have an event at the same time.
#'
#' The linear programs use only a subset of these comparisons that
#' implies the others. Stratified models, `(start, stop]` data with
#' late entry or covariates that change over time, weights, offsets,
#' and `cluster()` terms are supported. Fits with `frailty()`,
#' `ridge()`, `pspline()`, or `tt()` terms, and multi-state models are
#' an error. So are fits with `ties = "exact"` for `(start, stop]`
#' data, because [survival::coxph()] currently returns them without
#' the class `"coxph"`. The estimates are not used, so models can be
#' set up with `control = survival::coxph.control(iter.max = 0)`.
#'
#' Conditional logistic regression models fitted with
#' [survival::clogit()] are supported through the same method, because
#' [survival::clogit()] fits them using [survival::coxph()] with one stratum for
#' each matched set. With its default `method = "exact"`, the separation
#' cone consists of the directions along which the change in the
#' predictor of each case is at least as large as that of every control
#' in its matched set.
#'
#' ## Coefficient classification
#'
#' Coefficient classification first checks finiteness using
#' `separator_ROI()`, or `dielb_ROI()` for the binomial `"log"`
#' link. If finiteness is established, no
#' coefficient-wise linear programs are needed. Otherwise, two
#' coefficient-wise linear programs per non-aliased coefficient
#' minimize and maximize its directional component over the likelihood
#' recession cone, subject to \eqn{|d_j| \le 1/s_j} for each direction
#' coordinate. The linear programs are solved in the scaled
#' coordinates \eqn{s_j d_j}, and the resulting normalized minimum and
#' maximum, returned in `coordinate_lp$normalized_ranges`, are
#' compared with zero to determine the reported coefficient flag:
#'
#' * Both minimum and maximum are zero: the coefficient is classified as
#'   finite (`0`).
#' * The maximum is positive and the minimum is zero: the estimate diverges
#'   to positive infinity (`Inf`; classification `"positive infinity"`).
#' * The minimum is negative and the maximum is zero: the estimate diverges
#'   to negative infinity (`-Inf`; classification `"negative infinity"`).
#' * The minimum is negative and the maximum is positive: the estimate is
#'   indeterminate (`NA`; classification `"indeterminate"`).
#'
#' The linear programs are solved in floating-point arithmetic. When a
#' computed margin or bound is close to a decision threshold, the
#' reported result can vary across solvers. See
#' [detect_separation_control()] for tolerance and solver settings.
#'
#' ## Nearly collinear columns
#'
#' The signed margins can be small when columns of the model matrix are
#' nearly collinear, for example when a covariate varies little relative
#' to its distance from zero, as dates usually do. Then, infinite
#' estimates can be reported as finite, or finite estimates as
#' infinite. A warning is issued if there are nearly collinear columns
#' and the results depend on `tolerance`. Centering the covariates, before
#' forming any interactions or powers, usually resolves this. The warning
#' also suggests a smaller `tolerance`. Changing the units of the
#' covariates has no effect.
#'
#' The linear programs that use an orthonormal basis of the columns are
#' not sensitive to this. These are the one that detects separation,
#' which [detect_infinite_estimates()] also uses for its check in
#' models other than log-binomial ones, and the one for the type of
#' separation. The classifications of the estimates use the columns of
#' the model matrix.
#'
#' A separate warning is issued for columns that are dropped as aliased,
#' but are only nearly collinear with the other columns.
#'
#' ## Interpreting the flags
#'
#' A sequence \eqn{\{\beta^{(m)}\}} is likelihood-maximizing if
#' \eqn{\ell(\beta^{(m)}) \to \ell^*}, where
#' \eqn{\ell^* = \sup_\beta \ell(\beta)}. A finite classification means
#' that the coefficient is bounded along every likelihood-maximizing
#' sequence. Positive and negative infinity mean divergence with that sign
#' along every likelihood-maximizing sequence. Indeterminate means that any
#' prescribed sequence of real coefficient values can be realized along a
#' likelihood-maximizing sequence. In particular, its profile log-likelihood
#' supremum equals \eqn{\ell^*} at every finite value of that coefficient.
#'
#' A finite classification does not itself imply convergence to a
#' common finite value. For example, a finite classification also
#' applies when finite maximizing values are not unique, as can occur
#' with binomial `"log"` and `"cauchit"` links. For binomial models
#' whose inverse link satisfies the assumptions above, strict
#' concavity of both \eqn{\log G(t)} and \eqn{\log\{1-G(t)\}} ensures
#' a common finite limit for every combination classified as finite,
#' under separation or overlap. Logit, probit, and complementary
#' log-log links satisfy this additional condition.
#'
#' [coef()] and [`coefficients()`][stats::coefficients] extract the numeric flags: `0`
#' indicates a finite classification and is not an estimated
#' coefficient value.  `NA` denotes an indeterminate estimate, an
#' aliased coefficient, or an unresolved numerical calculation;
#' `classification` distinguishes these cases. Aliasing concerns the
#' original parameterization and is checked after excluding
#' observations with zero effective weight. The retained flags
#' describe the reduced full-rank parameterization. Use
#' [classify_linear_combination()] to check whether a combination can
#' be estimated and classify its maximum likelihood estimate in the
#' original parameterization.
#'
#' An unavailable LP bound leaves that coefficient unresolved; it is
#' a numerical outcome distinct from statistical indeterminacy. Other
#' coefficient classifications and an
#' established global decision are retained. Coefficient-wise LP failures issue
#' one warning identifying the affected coefficients and whether the minimum or
#' maximum calculation failed. The warning distinguishes solver failures from
#' solutions that fail numerical checks. Unresolved calculations are also
#' recorded in the returned components; invalid arguments or errors constructing
#' the LP still raise errors.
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
#' [detect_separation()] was designed in 2017 by Ioannis Kosmidis for
#' the \pkg{brglm2} R package, after correspondence with Kjell Konis,
#' and a port of the `separator()` function had been included in
#' \pkg{brglm2} under the permission of Kjell Konis. In 2020,
#' [detect_separation()] and [check_infinite_estimates()] were moved
#' outside **brglm2** into the dedicated **detectseparation**
#' package. Dirk Schumacher authored the `separator_ROI()` function,
#' which depends on the \pkg{ROI} R package and is now the
#' implementation used for detecting separation. In 2022, Florian
#' Schwendinger authored the `dielb_ROI()` function for detecting
#' infinite estimates in log-binomial regression, and, with Ioannis
#' Kosmidis, they refactored the codebase to properly accommodate for
#' the support of log-binomial regression.
#'
#' @return
#'
#' A list of class `"detect_separation"`, also inheriting from `"glm"`
#' and `"lm"` when used as a [glm()] method. A `print` method is
#' provided. [detect_infinite_estimates()] returns a list with the same
#' components other than `complete`, and with the meaning of `outcome`
#' that its help page gives.
#'
#' \describe{
#'
#' \item{outcome}{`TRUE` for separation, `FALSE` for overlap, and `NA`
#'     if the decision remains unresolved. Geometric separation need
#'     not imply infinite estimates for the binomial log link. For
#'     supported Poisson models, separation is equivalent to the
#'     absence of a finite maximizing parameter vector in the retained
#'     parameterization.}
#'
#' \item{complete}{If `separation_type = TRUE` and separation is
#'     detected in a model other than a Poisson model, `TRUE` for
#'     complete separation, `FALSE` for quasi-complete separation, or
#'     `NA` if the type remains unresolved. In all other cases,
#'     `complete` is `NULL`.}
#'
#' \item{coefficients}{The named vector of numeric flags that [coef()]
#'     extracts, with `0`, `Inf`, `-Inf`, or `NA` for each
#'     coefficient. See the section on interpreting the flags.}
#'
#' \item{classification}{A named character vector aligned with
#'     `coefficients`. It uses `"finite"`, `"positive infinity"`,
#'     `"negative infinity"`, `"indeterminate"`, `"aliased"`, and
#'     `"unresolved"`.}
#'
#' \item{coordinate_lp}{When coefficient-wise linear programs are run,
#'     a list with their `ranges` and backend-specific `status`
#'     matrices, the vector `scale`, the `normalized_ranges` matrix,
#'     and the matrix `violations` with the largest violation of the
#'     constraints by the solution of each linear program. Otherwise,
#'     `NULL`. Classification uses `normalized_ranges`. The `ranges`
#'     are the bounds converted back to the coefficient units using
#'     the factors \eqn{1/s_j} recorded in `scale`. That conversion
#'     can round a bound to zero or overflow.}
#'
#' \item{lp_x, lp_y}{The model matrix and the corresponding responses
#'     used in the linear programs. Their rows can differ from those
#'     of the data in number and order, and `lp_x` has only the
#'     retained columns.}
#'
#' \item{family}{The family of the model. For fitted models other than
#'     generalized linear models, it has the labels `family` and
#'     `link` in the table below.}
#'
#' \item{parameterization}{A list with the original coefficient
#'     `names`, the `retained` column indices in the order used by
#'     `lp_x`, the `alias` matrix, the QR rank `tolerance`, and
#'     `relative_residuals`. The latter are the norms of the residuals
#'     from the regression of each column of the model matrix on the
#'     other retained columns, divided by the norm of the column. The
#'     alias matrix expresses dropped columns as linear combinations
#'     of retained columns: its rows correspond to the retained
#'     columns and its columns to the dropped columns in their
#'     original order. Its dimension is rank by the number of dropped
#'     columns, including zero dimensions when there are no retained
#'     or no dropped columns. For rank-deficient designs,
#'     `scaled_alias` and `column_scale` record the dependencies and
#'     column divisors used for numerical estimability checks. These
#'     components are also retained when no coefficient
#'     classifications are returned. Linear combinations in the
#'     original parameterization can be classified using
#'     [classify_linear_combination()].}
#'
#' \item{control}{The settings used, as [detect_separation_control()]
#'     returns them.}
#'
#' \item{lp_status}{The status that the solver returned for the linear
#'     program of the global decision. Zero means that an optimal
#'     solution was found.}
#'
#' \item{converged}{Whether the global decision is resolved, that is
#'     whether `outcome` is not `NA`. It supports the [glm()]
#'     interface, including models with offsets, and does not indicate
#'     convergence of a likelihood fit.}
#'
#' }
#'
#' With `classify = FALSE`, `coefficients`, `classification`, and
#' `coordinate_lp` are `NULL`. For log-binomial models, this option also
#' skips the additional finiteness check used by [detect_separation()] to
#' classify coefficients. [detect_infinite_estimates()] uses that check
#' for its global decision. Empty models also return no coefficient
#' classifications.
#'
#' For fitted models other than generalized linear models, `lp_x` has
#' the distinct rows of the matrix that defines the separation cone, with
#' one column for each retained parameter, and all elements of `lp_y` are
#' one. The rows are the comparisons in the section for each model, and
#' for sequential models the rows of the matrix \eqn{A} of the binomial
#' representation. The `family` component has the following labels.
#'
#' | Fitted model | `family` | `link` |
#' | --- | --- | --- |
#' | `multinom()` | `"multinomial"` | `"logit"` |
#' | `brmultinom()` | `"multinomial"` | `"logit"` |
#' | `bracl()` | `"multinomial"` | `"adjacent-category logit"` |
#' | `vglm()`, `multinomial()` | `"multinomial"` | `"logit"` |
#' | `vglm()`, `acat()` | `"multinomial"` | `"adjacent-category logit"` |
#' | `vglm()`, `sratio()` | `"multinomial"` | `"stopping-ratio logit"` |
#' | `vglm()`, `cratio()` | `"multinomial"` | `"continuation-ratio logit"` |
#' | `mlogit()` | `"multinomial"` | `"logit"` or `"probit"` |
#' | `PlackettLuce()` | `"Plackett-Luce"` | `"log"` |
#' | `coxph()` | `"Cox"` | `"log"` |
#' | `clogit()` | `"conditional logistic"` | `"logit"` |
#'
#' For `sratio()` and `cratio()`, the label ends with the link of the fit,
#' which can also be `"probit"`, `"cloglog"`, or `"cauchit"`.
#'
#' @author Ioannis Kosmidis \[aut, cre\] \email{ioannis.kosmidis@warwick.ac.uk}, Dirk Schumacher \[aut\] \email{mail@dirk-schumacher.net}, Florian Schwendinger \[aut\] \email{FlorianSchwendinger@gmx.at}, Kjell Konis \[ctb\] \email{kjell.konis@me.com}
#'
#' @seealso [glm()], [BradleyTerry2::BTm()], [nnet::multinom()],
#'     [brglm2::brmultinom()], [brglm2::bracl()], [VGAM::vglm()],
#'     [mlogit::mlogit()], [PlackettLuce::PlackettLuce()],
#'     [survival::coxph()], [survival::clogit()],
#'     [detect_infinite_estimates()], [classify_linear_combination()],
#'     [check_infinite_estimates()], [brglm2::brglm_fit()]
#'
#' @references
#'
#' Albert A. and Anderson J. A. (1984). On the existence of maximum
#' likelihood estimates in logistic regression models. *Biometrika*,
#' **71**, 1–10. \doi{10.1093/biomet/71.1.1}
#'
#' Bryson M. C. and Johnson M. E. (1981). The incidence of monotone
#' likelihood in the Cox model. *Technometrics*, **23**,
#' 381–383. \doi{10.1080/00401706.1981.10487683}
#'
#' Croissant Y. (2020). Estimation of random utility models in R: The
#' mlogit package. *Journal of Statistical Software*, **95**(11),
#' 1–41. \doi{10.18637/jss.v095.i11}
#'
#' Firth D., Kosmidis I. and Turner H. (2019). Davidson-Luce model for
#' multi-item choice with ties. *arXiv*:1909.07123,
#' \url{https://arxiv.org/abs/1909.07123}.
#'
#' Heinze G. and Schemper M. (2001). A solution to the problem of
#' monotone likelihood in Cox regression. *Biometrics*, **57**,
#' 114–119. \doi{10.1111/j.0006-341X.2001.00114.x}
#'
#' Hunter D. R. (2004). MM algorithms for generalized Bradley-Terry
#' models. *The Annals of Statistics*, **32**,
#' 384–406. \doi{10.1214/aos/1079120141}
#'
#' Konis K. (2007). *Linear Programming Algorithms for Detecting
#' Separated Data in Binary Logistic Regression
#' Models*. DPhil. University of Oxford.
#' <https://ora.ox.ac.uk/objects/uuid:8f9ee0d0-d78e-4101-9ab4-f9cbceed2a2a>
#'
#' Konis K. (2013). safeBinaryRegression: Safe Binary Regression. R
#' package version 0.1-3.
#' <https://CRAN.R-project.org/package=safeBinaryRegression>
#'
#' Kosmidis I. and Firth D. (2021). Jeffreys-prior penalty, finiteness
#' and shrinkage in binomial-response generalized linear
#' models. *Biometrika*, **108**, 71–82. \doi{10.1093/biomet/asaa052}
#'
#' Kosmidis I (2026). Classifying maximum likelihood estimates of
#' linear combinations in binomial and Poisson regression.
#' *arXiv*:2612.17104, \url{https://arxiv.org/abs/2612.17104}.
#'
#' Silvapulle, M. J. (1981).  On the Existence of Maximum Likelihood
#' Estimators for the Binomial Response Models.  *Journal of the Royal
#' Statistical Society. Series B (Methodological)*, **43**, 310–313.
#' <https://www.jstor.org/stable/2984941>
#'
#' Schwendinger, F., Grün, B. & Hornik, K. (2021). A comparison of
#' optimization solvers for log binomial regression including conic
#' programming.  *Computational Statistics*, **36**,
#' 1721–1754. \doi{10.1007/s00180-021-01084-5}
#'
#' Turner H. L., van Etten J., Firth D. and Kosmidis I. (2020). Modelling
#' rankings in R: the PlackettLuce package. *Computational Statistics*,
#' **35**, 1027–1057. \doi{10.1007/s00180-020-00959-3}
#'
#' Yee T. W. (2010). The VGAM package for categorical data
#' analysis. *Journal of Statistical Software*, **32**(10),
#' 1–34. \doi{10.18637/jss.v032.i10}
#'
#'
#' @examples
#'
#' # endometrial data from Heinze \& Schemper (2002) (see ?endometrial)
#' data("endometrial", package = "detectseparation")
#' endometrial_sep <- glm(HG ~ NV + PI + EH, data = endometrial,
#'                        family = binomial("logit"),
#'                        method = "detect_separation")
#' endometrial_sep
#' # The maximum likelihood estimate for NV diverges to positive infinity.
#' summary(update(endometrial_sep, method = "glm.fit"))
#'
#' # The same results from a fitted model
#' endometrial_ml <- glm(HG ~ NV + PI + EH, data = endometrial,
#'                       family = binomial("logit"))
#' detect_separation(endometrial_ml)
#'
#' # If we want to further check for the type of separation (complete
#' # or quasi-complete) we can do
#' endometrial_sep_type <- update(endometrial_sep, separation_type = TRUE)
#' endometrial_sep
#' endometrial_sep_type
#'
#' # Aliasing: NV and 2 * NV are linearly dependent. The redundant
#' # coefficient is NA; the other flags refer to the retained columns.
#' endometrial_alias <- update(endometrial_sep,
#'                            HG ~ NV + I(2 * NV) + PI + EH)
#' coef(endometrial_alias)
#' endometrial_alias$classification
#'
#' # Here the model matrix has full column rank, so there is no aliasing.
#' endometrial_interaction <- update(endometrial_sep, HG ~ NV * PI + EH)
#' endometrial_interaction
#' endometrial_interaction$classification
#' # All observations with `NV = 1` have `HG = 1`, including one with
#' # `PI = 0`.  The `NV` coefficient must tend to positive infinity
#' # along every likelihood-maximizing sequence. Any prescribed sequence
#' # of real values for `NV:PI` can be realized along a maximizing sequence,
#' # provided `NV` grows sufficiently fast. Its classification is indeterminate.
#'
#' # The coefficient for group diverges to -Inf because group 1 has only zeros.
#' counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
#' poisson_sep <- glm(y ~ group, data = counts, family = poisson(),
#'                    method = "detect_separation")
#' poisson_sep
#'
#' # Food choice of alligators (Agresti, 2002, Table 7.1). The model
#' # is only set up, because the estimates are not used. The results
#' # reproduce the classifications of the estimates in Kosmidis (2026,
#' # Table 2)
#' if (requireNamespace("nnet", quietly = TRUE) &&
#'     requireNamespace("brglm2", quietly = TRUE)) {
#'     data("alligators", package = "brglm2")
#'     food <- nnet::multinom(foodchoice ~ size + gender * lake,
#'                            weights = freq, data = alligators,
#'                            maxit = 0, trace = FALSE)
#'     food_sep <- detect_separation(food)
#'     print(food_sep)
#'     # The log odds ratio of Reptile versus Fish between lakes Trafford and
#'     # Oklawaha for males has a finite estimate
#'     classify_linear_combination(food_sep, c("Reptile:lakeTrafford" = 1,
#'                                             "Reptile:lakeOklawaha" = -1))
#' }
#'
#' # The same classifications from a VGAM fit with Fish as the reference
#' # category. VGAM labels the logits by number, so "lakeTrafford:2" is
#' # "Reptile:lakeTrafford" above
#' if (requireNamespace("VGAM", quietly = TRUE) &&
#'     requireNamespace("brglm2", quietly = TRUE)) {
#'     data("alligators", package = "brglm2")
#'     food_vglm <- VGAM::vglm(foodchoice ~ size + gender * lake,
#'                             family = VGAM::multinomial(refLevel = "Fish"),
#'                             data = alligators, weights = freq,
#'                             subset = freq > 0)
#'     food_vglm_sep <- detect_separation(food_vglm)
#'     print(food_vglm_sep)
#'     classify_linear_combination(food_vglm_sep, c("lakeTrafford:2" = 1,
#'                                                  "lakeOklawaha:2" = -1))
#' }
#'
#' # Adjacent-category logit models for attitudes towards stem cell
#' # research, after setting to zero the number of fundamentalists who
#' # responded "definitely". The fit is stopped at 10 iterations,
#' # because it does not need to converge
#' if (requireNamespace("brglm2", quietly = TRUE)) {
#'     data("stemcell", package = "brglm2")
#'     stemcell <- transform(stemcell, religion = factor(religion, ordered = FALSE))
#'     no_counts <- with(stemcell, religion == "fundamentalist" & research == "definitely")
#'     stemcell$frequency[no_counts] <- 0
#'     attitude <- brglm2::bracl(research ~ religion + gender,
#'                               weights = frequency, data = stemcell,
#'                               type = "ML", maxit = 10)
#'     attitude_sep <- detect_separation(attitude)
#'     print(attitude_sep)
#'     # The difference between liberals and moderates in the log odds
#'     # of "definitely" versus "probably" has a finite estimate
#'     print(classify_linear_combination(attitude_sep,
#'                                       c("definitely:religionliberal" = 1,
#'                                         "definitely:religionmoderate" = -1)))
#'     # There is no separation with the same slopes for all logits
#'     detect_separation(update(attitude, parallel = TRUE))
#' }
#'
#' # Stopping-ratio model for the same data. Fundamentalists never respond
#' # "definitely", so the probability of stopping at the first category is
#' # estimated as zero for them
#' if (requireNamespace("brglm2", quietly = TRUE) &&
#'     requireNamespace("VGAM", quietly = TRUE)) {
#'     attitude_sr <- VGAM::vglm(research ~ religion + gender,
#'                               family = VGAM::sratio(), data = stemcell,
#'                               weights = frequency, subset = frequency > 0)
#'     detect_separation(attitude_sr)
#' }
#'
#' # Choices of transport between Montreal and Toronto. Not all modes
#' # are available to all travellers. No traveller with `urban = 2` and the
#' # highest income chose the bus. The model is only set up, because the
#' # estimates are not used
#' if (requireNamespace("mlogit", quietly = TRUE)) {
#'     data("ModeCanada", package = "mlogit")
#'     travellers <- transform(as.data.frame(ModeCanada),
#'                             group = factor((urban == 2) + 2 * (income == 70),
#'                                            labels = c("neither", "urban", "income", "both")))
#'     transport <- mlogit::mlogit(choice ~ cost + freq + ovt | group,
#'                                 data = travellers, idx = c("case", "alt"),
#'                                 iterlim = 0)
#'     transport_sep <- detect_separation(transport)
#'     print(transport_sep)
#'     # The log odds ratio of air versus car between the groups "both" and
#'     # "neither" has a finite estimate
#'     classify_linear_combination(transport_sep, c("groupboth:air" = 1,
#'                                                  "groupboth:car" = -1))
#' }
#'
#' # Cox proportional hazards model for the time to tumour in rats, by
#' # treatment and sex. No treated male has a tumour, so the interaction
#' # has infinite estimate. The model is only set up, because the
#' # estimates are not used
#' if (requireNamespace("survival", quietly = TRUE)) {
#'     tumours <- survival::coxph(survival::Surv(time, status) ~ rx * sex,
#'                                data = survival::rats,
#'                                control = survival::coxph.control(iter.max = 0))
#'     tumours_sep <- detect_separation(tumours)
#'     print(tumours_sep)
#'     # The effect of the treatment for males has infinite estimate
#'     classify_linear_combination(tumours_sep, c("rx" = 1, "rx:sexm" = 1))
#' }
#'
#' # Bradley-Terry model for contests between flat lizards, with
#' # separate abilities for the two lizards with missing covariate values.
#' # The ability of lizard 96 has infinite estimate
#' if (requireNamespace("BradleyTerry2", quietly = TRUE)) {
#'     data("flatlizards", package = "BradleyTerry2")
#'     lizards <- BradleyTerry2::BTm(1, winner, loser,
#'                                   ~ throat.PC1[..] + throat.PC3[..] +
#'                                       head.length[..] + SVL[..],
#'                                   data = flatlizards)
#'     detect_separation(lizards)
#' }
#'
#' # Plackett-Luce model for two clusters of items that are connected
#' # only by "A beats C" (Turner et al., 2020, Section 3.3)
#' if (requireNamespace("PlackettLuce", quietly = TRUE)) {
#'     rankings <- matrix(c(1, 2, 0, 0,    # A beats B
#'                          2, 1, 0, 0,    # B beats A
#'                          0, 0, 1, 2,    # C beats D
#'                          0, 0, 2, 1,    # D beats C
#'                          1, 0, 2, 0),   # A beats C
#'                        byrow = TRUE, ncol = 4,
#'                        dimnames = list(NULL, LETTERS[1:4]))
#'     mod <- PlackettLuce::PlackettLuce(rankings)
#'     # The estimates are finite because of the pseudo-rankings
#'     print(coef(mod))
#'     # The maximum likelihood estimates of the log-worths of C and D
#'     # relative to A are infinite
#'     mod_sep <- detect_separation(mod)
#'     print(mod_sep)
#'     # The contrast between C and D has a finite estimate
#'     classify_linear_combination(mod_sep, c(C = 1, D = -1))
#' }
#'
#' \donttest{
#' # Example inspired by unpublished microeconometrics lecture notes by
#' # Achim Zeileis https://eeecon.uibk.ac.at/~zeileis/
#' # The maximum likelihood estimate of southernyes diverges to positive infinity.
#' if (requireNamespace("AER", quietly = TRUE)) {
#'     data("MurderRates", package = "AER")
#'     murder_sep <- glm(I(executions > 0) ~ time + income +
#'                       noncauc + lfp + southern, data = MurderRates,
#'                       family = binomial(), method = "detect_separation")
#'     murder_sep
#'     # Large standard errors can also occur under separation.
#'     murder_glm <- update(murder_sep, method = "glm.fit")
#'     summary(murder_glm)
#'     # Monitor standard-error ratios using the post-fit diagnostic.
#'     plot(check_infinite_estimates(murder_glm))
#'     # Mean bias reduction via adjusted scores results in finite estimates
#'     if (requireNamespace("brglm2", quietly = TRUE))
#'         update(murder_glm, method = brglm2::brglm_fit)
#' }
#' }
#' @export
detect_separation <- function(x, ...) {
    UseMethod("detect_separation")
}

#' @rdname detect_separation
#' @export
detect_separation.default <- function(x, y, weights = NULL,
                                      start = NULL, etastart = NULL,  mustart = NULL,
                                      offset = NULL, family = gaussian(),
                                      control = list(...), intercept = TRUE, singular.ok = TRUE,
                                      ...) {
    .stop_no_method(x)
    poisson_family <- .supported_response_family(family) == "poisson"
    log_link <- !poisson_family && isTRUE(family$link == "log")
    if (poisson_family) {
        y <- .poisson_pseudo_response(y)
    }
    if (log_link) {
        message("Data separation in log-binomial models does not necessarily result in infinite estimates")
    }
    ## glm() also passes `start`, `etastart`, `mustart`, `offset` and
    ## `intercept` to its fitting method. They are not used.
    out <- .detect_infinite_estimates(x = x, y = y, weights = weights, family = family,
                                      control = control, singular.ok = singular.ok,
                                      log_link = FALSE, coefficient_lps = !log_link)
    out$complete <- NULL
    if (!poisson_family && isTRUE(out$control$separation_type) && isTRUE(out$outcome)) {
        ## The type of separation depends only on the column space
        x_scaled <- sweep(out$lp_x, 2L, .column_scales(out$lp_x), "/")
        complete <- separation_type_ROI(x = .orthonormal_basis(x_scaled),
                                        y = out$lp_y,
                                        solver = out$control$solver,
                                        tolerance = out$control$tolerance,
                                        solver_control = out$control$solver_control)
        out$complete <- complete$outcome
        out$checks$values <- c(out$checks$values, complete$minimum_margin)
        if (is.na(complete$outcome)) {
            warning("The LP calculation for the type of separation failed (solver: ",
                    out$control$solver, "). The type of separation is unresolved.",
                    call. = FALSE)
        }
    }
    if (log_link && out$control$classify) {
        # test for existence using the linear program in Schwendinger et al (2021)
        limits <- .detect_infinite_estimates(x = x, y = y, weights = weights, family = family,
                                             control = out$control, singular.ok = singular.ok,
                                             log_link = TRUE)
        out$coefficients <- limits$coefficients
        out$classification <- limits$classification
        out$coordinate_lp <- limits$coordinate_lp
        out$checks <- Map(c, out$checks, limits$checks)
    }
    .warn_collinearity(out$parameterization, out$checks, out$control$tolerance)
    out$checks <- NULL
    out$converged <- !is.na(out$outcome)
    class(out) <- out$class <- "detect_separation"
    out
}

#' @rdname detect_separation
#' @export
detect_separation.glm <- function(x, control = list(...), ...) {
    inputs <- .glm_inputs(x)
    detect_separation.default(x = inputs$x, y = inputs$y, weights = inputs$weights,
                              family = inputs$family, control = control)
}

#' @rdname detect_separation
#' @export
detect_separation.multinom <- function(x, control = list(...), ...) {
    inputs <- .multinomial_inputs(x)
    .detect_from_inputs(detect_separation.default, inputs, control)
}

#' @rdname detect_separation
#' @export
detect_separation.brmultinom <- detect_separation.multinom

#' @rdname detect_separation
#' @export
detect_separation.PlackettLuce <- function(x, control = list(...), ...) {
    inputs <- .plackett_luce_inputs(x)
    .detect_from_inputs(detect_separation.default, inputs, control)
}

#' @rdname detect_separation
#' @export
detect_separation.vglm <- function(x, control = list(...), ...) {
    inputs <- .vglm_inputs(x)
    .detect_from_inputs(detect_separation.default, inputs, control)
}

#' @rdname detect_separation
#' @export
detect_separation.mlogit <- function(x, control = list(...), ...) {
    inputs <- .mlogit_inputs(x)
    .detect_from_inputs(detect_separation.default, inputs, control)
}

#' @rdname detect_separation
#' @export
detect_separation.coxph <- function(x, control = list(...), ...) {
    inputs <- .coxph_inputs(x)
    .detect_from_inputs(detect_separation.default, inputs, control)
}

#' @method print detect_separation
#' @export
print.detect_separation <- function(x, digits = max(5L, getOption("digits") - 3L), ...) {
    cat("Solver: ", x$control$solver, "\n", sep = "")
    .print_family(x$family)
    .print_separation(x$outcome, x$complete)
    if (!is.null(x$coefficients)) {
        cat("Existence of maximum likelihood estimates\n")
        .print_estimates(coefficients(x), x$classification, digits)
    }
    invisible(x)
}

#' Controls for separation detection and parameter estimate classification
#'
#' Construct control settings for [detect_separation()],
#' [detect_infinite_estimates()], and [classify_linear_combination()].
#'
#' @aliases detectSeparationControl
#' @param tolerance finite nonnegative threshold for interpreting linear
#'     program solutions. It is used in comparisons with zero when detecting
#'     separation, determining its type, and classifying estimates, and in
#'     checks on feasibility and objective values of returned solutions.
#'     These comparisons are made after dividing each column of the model
#'     matrix, or of the orthonormal basis that is used in its place (see
#'     [detect_separation()]), by its largest absolute entry.
#'     A smaller value may be necessary if there are nearly collinear
#'     columns; see [detect_separation()].
#'     Default is `1e-07`. Solver-specific accuracy settings can be supplied
#'     through `solver_control`.
#' @param solver the solver to use. The default is
#'     `"lpsolve"`, which uses the `ROI.plugin.lpsolve` package, or calls
#'     lpSolve directly when detecting separation or classifying estimates
#'     without `solver_control`. Alternative solvers are `"glpk"`, `"cbc"`,
#'     `"clp"`, `"cplex"`, `"ecos"`, `"gurobi"`, `"scs"`,
#'     `"symphony"`. If the corresponding package
#'     `ROI.plugin.[solver]` is not installed, an error names the
#'     package to install.
#' @param solver_control a list with additional control parameters for
#'     `solver`. This is solver specific, so consult the corresponding
#'     documentation. Default is `list()`. The solver
#'     `"alabama"` needs starting values, and zeros are used if
#'     `start` is not specified.
#' @param separation_type logical. Should [detect_separation()]
#'     attempt to distinguish complete from quasi-complete separation
#'     after separation has been detected? If `TRUE` and separation is
#'     detected, then an additional linear program is solved. Default
#'     is `FALSE`. Ignored for Poisson models.
#' @param classify logical, default `TRUE`. Set to `FALSE` to skip
#'     coefficient classification in [detect_separation()] and
#'     [detect_infinite_estimates()]. In this mode, an inconclusive global
#'     linear program leaves `outcome` as `NA`, since coefficient-wise
#'     calculations are also skipped. Use [classify_linear_combination()]
#'     to classify a coefficient or linear combination on demand.
#'
#'
#' @return
#'
#' A list with the supplied `solver`, `solver_control`, `tolerance`,
#' `separation_type`, and `classify`. Pass this list to the `control`
#' argument of [detect_separation()] and
#' [detect_infinite_estimates()].
#'
#' @references
#'
#' Konis K. (2007). *Linear Programming Algorithms for Detecting
#' Separated Data in Binary Logistic Regression Models*. DPhil.
#' University of Oxford.
#' <https://ora.ox.ac.uk/objects/uuid:8f9ee0d0-d78e-4101-9ab4-f9cbceed2a2a>
#'
#' @examples
#' data("endometrial", package = "detectseparation")
#' ctrl <- detect_separation_control(separation_type = TRUE, classify = FALSE)
#' glm(HG ~ NV + PI + EH, data = endometrial,
#'     family = binomial("logit"),
#'     method = "detect_separation",
#'     control = ctrl)
#'
#' glm(HG ~ NV + PI + EH, data = endometrial,
#'     family = binomial("logit"),
#'     method = "detect_separation")
#'
#' @export
detect_separation_control <- function(solver = "lpsolve",
                                      tolerance = 1e-07,
                                      solver_control = list(),
                                      separation_type = FALSE,
                                      classify = TRUE) {
    if (!is.numeric(tolerance) || length(tolerance) != 1L ||
        !is.finite(tolerance) || tolerance < 0) {
        stop("tolerance must be a finite nonnegative number")
    }
    if (!isTRUE(separation_type) && !isFALSE(separation_type)) {
        stop("separation_type must be TRUE or FALSE")
    }
    if (!isTRUE(classify) && !isFALSE(classify)) {
        stop("classify must be TRUE or FALSE")
    }
    check_ROI_solver(solver)
    list(solver = solver,
         solver_control = solver_control,
         tolerance = tolerance,
         separation_type = separation_type,
         classify = classify)
}
