## Decisions must not depend on the units of the covariates: the LPs are
## solved after dividing each column by its largest absolute entry.
## The internal functions have no default tolerance, which comes from the
## control settings, as do the implementation and the solver for the ranges.
## This is the tolerance for the tests in this file.
lp_ranges <- function(A, a, ...) {
    control <- detectseparation::detect_separation_control(tolerance = 1e-04, ...)
    detectseparation:::.lp_ranges(A, a = a, control = control)
}
engine_roi <- function(A, a) lp_ranges(A, a, implementation = "ROI")
engine_api <- function(A, a) lp_ranges(A, a, implementation = "lpSolveAPI")
coefficient_ranges <- function(A, ...) lp_ranges(A, NULL, ...)
column_scales <- detectseparation:::.column_scales
classify <- function(lp) detectseparation:::.classify_lp_ranges(lp, tolerance = 1e-04)

## Zero columns and empty matrices get unit scales.
expect_equal(column_scales(cbind(a = c(-4, 2), b = 0, c = c(0.5, 0.1))), c(4, 1, 0.5))
expect_equal(column_scales(matrix(numeric(), 2L, 0L)), numeric())
expect_equal(column_scales(matrix(numeric(), 0L, 2L)), c(1, 1))

## Income separates the responses completely, so its estimate diverges,
## whatever the units of income.
income <- data.frame(inc = c(21, 25, 31, 38, 42, 51, 58, 63),
                     y = rep(0:1, each = 4))
multipliers <- c(1e-6, 1, 1e3, 1e6)
for (implementation in c("ROI", "lpSolveAPI")) {
    for (multiplier in multipliers) {
        info <- paste(implementation, multiplier)
        d <- transform(income, inc = inc * multiplier)
        for (method in c("detect_separation", "detect_infinite_estimates")) {
            fit <- glm(y ~ inc, data = d, family = binomial(), method = method,
                       implementation = implementation, separation_type = TRUE)
            expect_true(fit$outcome, info = info)
            expect_equal(unname(coef(fit)), c(-Inf, Inf), info = info)
            ## Ranges are in the units of the coefficients; scale records
            ## the divisor used before comparisons with tolerance. With
            ## u = (d_0, 63 * multiplier * d_inc) in the unit box, the cone is
            ## -(2 / 3) u_2 <= u_1 <= -(38 / 63) u_2.
            expect_equal(unname(fit$coordinate_lp$scale), c(1, 1 / (63 * multiplier)),
                         info = info)
            expect_equal(unname(fit$coordinate_lp$ranges / fit$coordinate_lp$scale),
                         rbind(c(-2 / 3, 0), c(0, 1)), tolerance = 1e-04, info = info)
            expect_equal(coef(classify_linear_combination(fit, c(inc = 1))), Inf, info = info)
        }
        sep <- glm(y ~ inc, data = d, family = binomial(), method = "detect_separation",
                   implementation = implementation, separation_type = TRUE)
        expect_true(sep$complete, info = info)
        ## The returned model matrix stays in the supplied units.
        expect_equal(range(sep$lp_x[, "inc"]), c(21, 63) * multiplier, info = info)
    }
}

## Changing the units of a redundant column cannot make its retained
## counterpart estimable in the original parameterization.
x <- 1:4
y <- c(0, 0, 1, 1)
for (multiplier in c(1, 1e-8, 1e8)) {
    X <- cbind(one = 1, x = x, duplicate = multiplier * x)
    fit <- detect_separation(X, y, family = binomial())
    expect_identical(fit$parameterization$retained, 1:2)
    expect_equal(unname(fit$parameterization$alias), matrix(c(0, multiplier), 2L, 1L),
                 tolerance = 1e-13)
    expect_identical(classify_linear_combination(fit, c(x = 1))$classification, "aliased")
    expect_identical(coef(classify_linear_combination(fit, c(x = 1, duplicate = multiplier))), Inf)
}

## The QR decomposition also needs scaled columns. An unrelated coefficient
## stays estimable when a pair of identical columns is rescaled.
for (multiplier in c(1, 1e8, 1e307)) {
    x <- multiplier * c(2, 4, 8, 16)
    X <- cbind(x = x, w = c(-1, -0.5, 0.5, 1), duplicate = x)
    fit <- detect_infinite_estimates(X, y, family = binomial())
    expect_identical(fit$parameterization$retained, 1:2)
    expect_equal(coef(classify_linear_combination(fit, c(w = 1))), Inf)
}

## A nonzero normalized bound remains usable when its value in the supplied
## units overflows or rounds to zero.
smallest <- .Machine$double.xmin * .Machine$double.eps
cases <- list(c(column = 0.25, weight = 1e308, upper = Inf),
              c(column = 2, weight = smallest, upper = 0),
              c(column = 1e-309, weight = 1, upper = Inf))
for (implementation in c("ROI", "lpSolveAPI")) {
    for (case in cases) {
        X <- cbind(x = c(-1, 1) * case[["column"]])
        expect_silent(fit <- detect_separation(X, c(0, 1), family = binomial(),
                                               control = list(implementation = implementation)))
        expect_equal(coef(fit), c(x = Inf))
        expect_silent(result <- classify_linear_combination(fit, c(x = case[["weight"]])))
        expect_identical(result$classification, "positive infinity")
        expect_equal(drop(result$lp$normalized_ranges), c(lower = 0, upper = 1))
        expect_equal(drop(result$lp$ranges), c(lower = 0, upper = case[["upper"]]))
    }
}

## Classifications of the endometrial interaction model are invariant to the
## units of PI and EH.
data("endometrial", package = "detectseparation")
reference <- glm(HG ~ NV * PI + EH, data = endometrial, family = binomial(),
                 method = "detect_separation", separation_type = TRUE)
expect_equal(unname(reference$classification),
             c("finite", "positive infinity", "finite", "finite", "indeterminate"))
expect_false(reference$complete)
for (implementation in c("ROI", "lpSolveAPI")) {
    for (multiplier in c(1e-6, 1e3, 1e6)) {
        info <- paste(implementation, multiplier)
        d <- transform(endometrial, PI = PI * multiplier, EH = EH / multiplier)
        fit <- glm(HG ~ NV * PI + EH, data = d, family = binomial(),
                   method = "detect_separation", implementation = implementation,
                   separation_type = TRUE)
        expect_equal(fit$outcome, reference$outcome, info = info)
        expect_equal(fit$complete, reference$complete, info = info)
        expect_equal(coef(fit), coef(reference), info = info)
        expect_equal(fit$classification, reference$classification, info = info)
        ## beta_PI + beta_NV:PI is indeterminate; beta_PI is finite.
        expect_equal(classify_linear_combination(fit, c(PI = 1, "NV:PI" = 1))$classification,
                     "indeterminate", info = info)
        expect_equal(classify_linear_combination(fit, c(PI = 1))$classification,
                     "finite", info = info)
    }
}

## Poisson and log-binomial models use the same scaled LPs.
counts <- data.frame(y = c(1, 3, 0, 0), x = c(0, 0, 1, 2))
ghq <- data.frame(y = c(0, 0, 1, 1, 0, 1), x = c(1, 2, 2, 3, 3, 4))
for (multiplier in c(1e-6, 1e6)) {
    for (method in c("detect_separation", "detect_infinite_estimates")) {
        info <- paste(method, multiplier)
        fit <- glm(y ~ x, data = transform(counts, x = x * multiplier),
                   family = poisson(), method = method)
        expect_true(fit$outcome, info = info)
        expect_equal(unname(coef(fit)), c(0, -Inf), info = info)
        log_reference <- suppressMessages(glm(y ~ x, data = ghq, family = binomial("log"),
                                              method = method))
        log_fit <- suppressMessages(glm(y ~ x, data = transform(ghq, x = x * multiplier),
                                        family = binomial("log"), method = method))
        expect_equal(log_fit$outcome, log_reference$outcome, info = info)
        expect_equal(coef(log_fit), coef(log_reference), info = info)
    }
}

## The LP workhorses return ranges in the units of the supplied matrix, and
## rescaling a column rescales its range and scale by the reciprocal. A linear
## combination with correspondingly rescaled weights is unchanged.
A <- rbind(c(a = 1, b = 0), c(-2, 1))
for (multiplier in c(1e-6, 1e6)) {
    scaled_A <- sweep(A, 2L, c(multiplier, 1), "*")
    for (implementation in c("ROI", "lpSolveAPI")) {
        info <- paste(implementation, multiplier)
        original <- coefficient_ranges(A, implementation = implementation)
        scaled <- coefficient_ranges(scaled_A, implementation = implementation)
        expect_equal(scaled$ranges * c(multiplier, 1), original$ranges,
                     tolerance = 1e-04, info = info)
        expect_equal(scaled$scale * c(multiplier, 1), original$scale, info = info)
        expect_equal(classify(scaled), classify(original), info = info)
    }
    for (calculate in list(engine_roi, engine_api)) {
        original <- calculate(A, c(3, 1))
        scaled <- calculate(scaled_A, c(3 * multiplier, 1))
        expect_equal(scaled$ranges, original$ranges, tolerance = 1e-04)
        expect_equal(scaled$scale, original$scale)
    }
}
