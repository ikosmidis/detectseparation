## Warnings for nearly collinear and nearly aliased columns
relative_residuals <- detectseparation:::.relative_residuals
detectors <- c("detect_separation", "detect_infinite_estimates")

## Value of an expression and the messages of its warnings
with_warnings <- function(expr) {
    messages <- character()
    value <- withCallingHandlers(suppressMessages(expr), warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, messages = messages)
}

## Some of the outcomes below depend also on quantities that are zero up to
## rounding error. For these data they are of the order of 1e-10, and the
## smallest tolerance they are compared with is 1e-08. They can be larger with
## other linear algebra libraries, so the tests that depend on them are run
## only at home.

## Relative residuals agree with least squares, and depend neither on the units
## nor on the order of the columns.
X <- cbind(one = 1, x = c(1, 2, 4, 8, 9), z = c(3, 1, 4, 1, 5))
X <- cbind(X, w = X[, "x"] + 1e-3 * c(1, -1, 1, 1, -1))
least_squares <- sapply(colnames(X), function(j) {
    e <- lm.fit(X[, colnames(X) != j], X[, j])$residuals
    sqrt(sum(e^2) / sum(X[, j]^2))
})
expect_equal(relative_residuals(X, qr(X)), least_squares, tolerance = 1e-6)
X2 <- sweep(X, 2L, c(1, 1e6, 1e-6, 1e3), "*")[, 4:1]
expect_equal(relative_residuals(X2, qr(X2)), least_squares[4:1], tolerance = 1e-6)
## Dropped columns, zero columns and empty matrices
X3 <- cbind(X[, 1:2], dup = 2 * X[, 2], zero = 0)
r3 <- relative_residuals(X3, qr(X3))
expect_true(all(r3[c("dup", "zero")] < 1e-13))
expect_equal(r3[1:2], relative_residuals(X3[, 1:2], qr(X3[, 1:2])))
expect_equal(length(relative_residuals(X[, 0L], qr(X[, 0L]))), 0L)

## The warnings name at most five columns
format_columns <- detectseparation:::.format_columns
expect_identical(format_columns(c("a", "b")), "`a`, `b`")
expect_identical(format_columns(letters[1:7]), "`a`, `b`, `c`, `d`, `e`, 2 more")

## Julian days. The linear program for the decision uses an orthonormal basis
## of the columns, and separation is detected whatever the tolerance, without a
## warning. The classifications use the columns of the model matrix. The
## estimate for z is indeterminate. It is reported as finite with a large
## tolerance, with a warning, and as indeterminate with the default and the
## suggested ones, without a warning.
julian <- data.frame(y = c(50, 0, 0, 0, 0), day = 2460000:2460004,
                     z = c(0.3, -0.2, 0.5, -0.4, 0.1))
julian$cday <- julian$day - 2460000
default <- detect_separation_control()$tolerance
for (method in detectors) {
    for (tolerance in c(default, 1e-8, 1e-4)) {
        expect_silent(fit <- glm(y ~ day, data = julian, family = poisson(), method = method,
                                 tolerance = tolerance))
        expect_true(fit$outcome, info = method)
        expect_equal(unname(coef(fit)), c(Inf, -Inf), info = method)
    }
    fit <- with_warnings(glm(y ~ z + day, data = julian, family = poisson(), method = method,
                             tolerance = 1e-4))
    expect_equal(unname(coef(fit$value)), c(Inf, 0, -Inf), info = method)
    expect_equal(length(fit$messages), 1L, info = method)
    expect_true(grepl("Columns `(Intercept)`, `day` of the model matrix are nearly collinear",
                      fit$messages, fixed = TRUE), info = method)
    expect_true(grepl("try `tolerance = 1e-08` (currently 1e-04)", fit$messages,
                      fixed = TRUE), info = method)
    expect_null(fit$value$checks, info = method)
    if (at_home()) {
        for (tolerance in c(default, 1e-8)) {
            expect_silent(fit <- glm(y ~ z + day, data = julian, family = poisson(),
                                     method = method, tolerance = tolerance))
            expect_equal(unname(coef(fit)), c(Inf, NA, -Inf), info = method)
        }
    }
    ## Centered covariate
    expect_silent(fit <- glm(y ~ z + cday, data = julian, family = poisson(), method = method,
                             tolerance = 1e-4))
    expect_equal(unname(coef(fit)), c(NA, NA, -Inf), info = method)
    ## The estimates are finite whatever the tolerance
    expect_silent(fit <- glm(c(3, 0, 2, 0, 4) ~ day, data = julian, family = poisson(),
                             method = method))
    expect_false(fit$outcome, info = method)
    ## glm() calls its method again for the null model if there is an offset
    fit <- with_warnings(glm(y ~ z + day, data = julian, family = poisson(), method = method,
                             offset = rep(0.1, 5), tolerance = 1e-4))
    expect_equal(length(fit$messages), 1L, info = method)
    ## The order of the columns does not matter
    detector <- get(method, asNamespace("detectseparation"))
    fit <- with_warnings(detector(cbind(day = julian$day, z = julian$z, one = 1), julian$y,
                                  family = poisson(), tolerance = 1e-4))
    expect_equal(length(fit$messages), 1L, info = method)
    expect_true(grepl("try `tolerance = 1e-08`", fit$messages, fixed = TRUE), info = method)
}

## A covariate far from zero, and no separation. In the columns of the model
## matrix, the solver returns a direction with a positive sum of margins.
far <- data.frame(y = c(1, 0, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 0),
                  z = c(0.57, -0.31, 0.88, 0.76, 0.5, 0.29, 0.31, -0.96, 0.96, -1.06, -0.39,
                        0.34, -0.01, -0.52, -0.62))
far$day <- 2460000 + rank(far$z)
expect_silent(fit <- glm(y ~ z + day, data = far, family = binomial(),
                         method = "detect_separation"))
expect_false(fit$outcome)

## The type of separation is also determined in an orthonormal basis of the
## columns. In the columns of the model matrix, complete separation is
## reported as quasi-complete with the larger tolerance.
if (at_home()) {
    for (tolerance in c(1e-6, 1e-8)) {
        expect_silent(fit <- glm(c(0, 0, 1, 1, 1) ~ day, data = julian, family = binomial(),
                                 method = "detect_separation", separation_type = TRUE,
                                 tolerance = tolerance))
        expect_true(fit$complete, info = tolerance)
    }
}

## Log-binomial models: detect_separation() has two sets of linear programs, and
## gives one warning. The unbounded linear program of detect_infinite_estimates()
## gives the right results also with a large tolerance.
log_binomial <- function(formula, method, ...) {
    with_warnings(glm(formula, data = julian, family = binomial("log"), method = method, ...))
}
fit <- log_binomial(c(1, 0, 0, 0, 0) ~ z + day, "detect_separation", tolerance = 1e-4)
expect_equal(length(fit$messages), 1L)
expect_true(grepl("nearly collinear", fit$messages))
expect_equal(unname(coef(fit$value)), c(Inf, 0, -Inf))
if (at_home()) {
    fit <- log_binomial(c(1, 0, 0, 0, 0) ~ z + day, "detect_separation")
    expect_equal(length(fit$messages), 0L)
    expect_equal(unname(coef(fit$value)), c(Inf, NA, -Inf))
    fit <- log_binomial(c(1, 0, 0, 0, 0) ~ day, "detect_infinite_estimates", tolerance = 1e-4)
    expect_equal(length(fit$messages), 0L)
    expect_equal(unname(coef(fit$value)), c(Inf, -Inf))
}

## Linear combinations are checked separately from the coefficients
dates <- data.frame(y = c(50, 0, 0, 0, 0), day = 24600:24604)
expect_silent(fit <- glm(y ~ day, data = dates, family = poisson(), method = "detect_separation",
                         tolerance = 1e-4))
expect_equal(unname(coef(fit)), c(Inf, -Inf))
expect_silent(classify_linear_combination(fit, c(day = 1)))
expect_warning(lc <- classify_linear_combination(fit, c(1, 24602)), "nearly collinear")
expect_equal(coef(lc), 0)
expect_silent(lc <- classify_linear_combination(fit, c(1, 24602), control = list(tolerance = 1e-6)))
expect_equal(coef(lc), -Inf)

## Nearly aliased columns. Exact aliasing gives no warning.
seconds <- transform(julian, s = 1.767e9 + 0:4)
for (method in detectors) {
    fit <- with_warnings(glm(y ~ s, data = seconds, family = poisson(), method = method))
    expect_equal(length(fit$messages), 1L, info = method)
    expect_true(grepl("Column `s` of the model matrix is dropped as aliased", fit$messages,
                      fixed = TRUE), info = method)
    expect_equal(unname(fit$value$classification), c("finite", "aliased"), info = method)
    expect_silent(glm(y ~ cday + I(2 * cday) + I(cday + 3), data = seconds, family = poisson(),
                      method = method))
}

## Adjacent-category logits with common slopes. The solutions of the linear
## programs violate the constraints by 2.5e-08, and give an infinite slope.
E <- outer(1:3, 1:2, "<=") + 0
observed <- outer(c("a", "a", "b", "b", "c"), c("a", "b", "c"), "==")
design <- function(day) {
    x <- cbind(1, g = c(1, 1, 1, 0, 0), day = day)
    out <- detectseparation:::.comparison_matrix(x, observed, E, parallel = TRUE)
    colnames(out) <- c("a", "b", "g", "day")
    out
}
days <- c(8, 10, 9, 0, 5)
for (solver in c("lpsolve", if (requireNamespace("ROI.plugin.glpk", quietly = TRUE)) "glpk")) {
    ## glpk can fail to stop for nearly collinear columns
    solver_control <- if (solver == "glpk") list(tm_limit = 10000L) else list()
    A <- design(1e7 + days)
    expect_warning(fit <- detect_separation(A, rep(1, nrow(A)), family = binomial(),
                                            control = list(solver = solver,
                                                           solver_control = solver_control)),
                   "nearly collinear", info = solver)
    expect_true(max(fit$coordinate_lp$violations) > 1e-8, info = solver)
    A <- design(days)
    expect_silent(fit <- detect_separation(A, rep(1, nrow(A)), family = binomial(),
                                           control = list(solver = solver)))
    expect_equal(coef(fit), c(a = -Inf, b = 0, g = Inf, day = 0), info = solver)
}

if (requireNamespace("nnet", quietly = TRUE)) {
    d <- data.frame(y = gl(3, 3, labels = c("a", "b", "c")), day = 2460000 + 0:8,
                    z = c(0.3, -0.2, 0.5, -0.4, 0.1, 0.2, -0.1, 0.4, -0.3))
    d$cday <- d$day - 2460000
    fit <- nnet::multinom(y ~ z + day, data = d, trace = FALSE)
    expect_warning(sep <- detect_separation(fit, tolerance = 1e-4), "`b:day`")
    expect_equal(unname(coef(sep)), c(-Inf, 0, Inf, -Inf, 0, Inf))
    if (at_home()) {
        expect_silent(sep <- detect_separation(fit))
        fit <- nnet::multinom(y ~ z + cday, data = d, trace = FALSE)
        expect_silent(centered <- detect_separation(fit))
        expect_true(sep$outcome)
        expect_equal(unname(coef(sep)), unname(coef(centered)))
    }
}
