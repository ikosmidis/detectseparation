## The parameterization describes the original columns, including those
## dropped before the LPs, while family identifies the appropriate cone.
d <- data.frame(y = rep(c(0, 1), 3), x = rep(c(-1, 0, 1), each = 2),
                 z = c(0, 0, 1, 1, 0, 0))
d$zero <- d$another_zero <- 0
d$twice_x <- 2 * d$x
d$intercept <- 1
d$mix <- 3 * d$x - 2 + 4 * d$z
row_order <- c(which(d$y == 1), which(d$y == 0))

weighted <- data.frame(y = c(0, 1, 0, 1, 1), x = c(-1, -1, 1, 1, 0),
                        duplicate = c(-2, -2, 2, 2, 3), w = c(1, 1, 1, 1, 0),
                        success = c(0, 2, 0, 1, 0), failure = c(2, 0, 1, 2, 0))
data("silvapulle1981", package = "detectseparation")

for (method in c("detect_separation", "detect_infinite_estimates")) {
    ## Full-rank models need no dependency coefficients.
    fit <- glm(y ~ x + z, data = d, family = binomial("probit"), method = method)
    X <- model.matrix(~ x + z, d)
    p <- fit$parameterization
    expect_identical(names(p), c("names", "retained", "alias", "tolerance", "relative_residuals"))
    expect_identical(p$names, colnames(X))
    expect_identical(p$retained, seq_len(ncol(X)))
    expect_equal(p$alias, matrix(numeric(), 3L, 0L,
                                 dimnames = list(colnames(X), NULL)))
    expect_identical(p$tolerance, 1e-7)
    expect_identical(fit$family$family, "binomial")
    expect_identical(fit$family$link, "probit")
    expect_true(is.function(fit$family$linkfun))
    expect_equal(fit$lp_x, X[row_order, , drop = FALSE])
    expect_equal(unname(coef(fit)), rep(0, 3))

    ## Redundant columns interspersed with independent columns exercise QR
    ## pivoting and the order of both axes of the dependency matrix.
    form <- y ~ 0 + zero + x + twice_x + intercept + z + mix + another_zero
    fit <- glm(form, data = d, family = binomial(), method = method)
    X <- model.matrix(form, d)
    p <- fit$parameterization
    expected_alias <- cbind(zero = c(0, 0, 0), twice_x = c(2, 0, 0),
                             mix = c(3, -2, 4), another_zero = c(0, 0, 0))
    rownames(expected_alias) <- c("x", "intercept", "z")
    expect_identical(p$names, colnames(X))
    expect_identical(p$retained, c(2L, 4L, 5L))
    expect_equal(p$alias, expected_alias, tolerance = 1e-12)
    dropped <- setdiff(seq_len(ncol(X)), p$retained)
    expect_equal(X[, p$retained, drop = FALSE] %*% p$alias,
                 X[, dropped, drop = FALSE], tolerance = 1e-12)
    expect_equal(fit$lp_x, X[row_order, p$retained, drop = FALSE])
    expect_equal(unname(coef(fit)), c(NA, 0, NA, 0, 0, NA, NA))
    expect_equal(unname(fit$classification),
                 c("aliased", "finite", "aliased", "finite", "finite",
                   "aliased", "aliased"))

    ## A zero-weight observation breaks the dependency in the original data
    ## but must not affect the parameterization of the effective design.
    fit <- glm(y ~ x + duplicate, data = weighted, weights = w,
               family = binomial(), method = method)
    p <- fit$parameterization
    expected_alias <- matrix(c(0, 2), 2L, 1L,
                              dimnames = list(c("(Intercept)", "x"), "duplicate"))
    expect_identical(p$names, c("(Intercept)", "x", "duplicate"))
    expect_identical(p$retained, 1:2)
    expect_equal(p$alias, expected_alias, tolerance = 1e-12)
    expect_equal(unname(coef(fit)), c(0, 0, NA))

    ## Zero binomial totals are excluded after initialization. Mixed responses
    ## expand into two rows without changing the column dependencies.
    grouped <- glm(cbind(success, failure) ~ x + duplicate, data = weighted,
                   family = binomial(), method = method)
    expect_equal(grouped$parameterization, p)
    X <- model.matrix(~ x + duplicate, weighted)
    expect_equal(grouped$lp_x, X[c(2, 1, 3, 4, 4), p$retained, drop = FALSE])
    expect_equal(unname(grouped$lp_y), c(1, 0, 0, 0, 1))
    expect_equal(coef(grouped), coef(fit))

    ## Test-only fits retain the original names and dependencies even though
    ## no coefficient flags or statuses are requested.
    for (linear_program in c("primal", "dual")) {
        test_only <- glm(y ~ x + duplicate, data = weighted, weights = w,
                         family = binomial(), method = method,
                         implementation = "lpSolveAPI", linear_program = linear_program,
                         purpose = "test")
        expect_null(coef(test_only))
        expect_null(test_only$classification)
        expect_equal(test_only$parameterization, p)
        expect_identical(test_only$family$link, "logit")
    }

    ## A rank-zero model retains its original names and an empty-row alias map.
    zero <- glm(y ~ 0 + zero, data = d, family = binomial(), method = method)
    expect_identical(zero$parameterization$names, "zero")
    expect_identical(zero$parameterization$retained, integer())
    expect_equal(zero$parameterization$alias, matrix(numeric(), 0L, 1L,
                                                     dimnames = list(NULL, "zero")))
    expect_equal(coef(zero), c(zero = NA_real_))
    expect_false(zero$outcome)

    no_weight <- glm(y ~ x + duplicate, data = weighted, weights = rep(0, 5),
                     family = binomial(), method = method)
    expect_identical(no_weight$parameterization$retained, integer())
    expect_equal(no_weight$parameterization$alias, matrix(numeric(), 0L, 3L,
                    dimnames = list(NULL, c("(Intercept)", "x", "duplicate"))))
    expect_equal(dim(no_weight$lp_x), c(0L, 0L))
    expect_true(all(is.na(coef(no_weight))))
    expect_identical(no_weight$family$link, "logit")

    ## No-predictor models pass through the same response preprocessing,
    ## retaining metadata without introducing coefficient classifications.
    empty <- glm(cbind(success, failure) ~ 0, data = weighted,
                 family = binomial(), method = method)
    expect_equal(empty$parameterization,
                 list(names = character(), retained = integer(),
                      alias = matrix(numeric(), 0L, 0L,
                                     dimnames = list(NULL, NULL)), tolerance = 1e-7,
                      relative_residuals = structure(numeric(), names = character())))
    expect_identical(empty$family$link, "logit")
    expect_equal(dim(empty$lp_x), c(5L, 0L))
    expect_equal(unname(empty$lp_y), c(1, 0, 0, 0, 1))
    expect_null(coef(empty))
    expect_null(empty$classification)
    expect_false(empty$outcome)

    ## The family remains log-binomial in detect_separation's two-pass path.
    log_fit <- suppressMessages(glm(y ~ ghqs + I(2 * ghqs), data = silvapulle1981,
                                     family = binomial("log"), method = method))
    expect_identical(log_fit$family$link, "log")
    expect_identical(log_fit$parameterization$retained, 1:2)
    expect_equal(log_fit$parameterization$alias, matrix(c(0, 2), 2L, 1L,
                    dimnames = list(c("(Intercept)", "ghqs"), "I(2 * ghqs)")),
                 tolerance = 1e-12)
    expect_equal(unname(coef(log_fit)), c(0, 0, NA))
    expect_identical(log_fit$outcome, method == "detect_separation")

    ## Direct calls with unnamed matrices retain the generated original names
    ## and the actual family supplied by the caller.
    detect <- get(method, envir = asNamespace("detectseparation"))
    family <- binomial("cauchit")
    direct <- detect(x = unname(cbind(1, d$x, 2 * d$x)), y = d$y, family = family)
    expect_identical(direct$family, family)
    expect_identical(direct$parameterization$names, c("X1", "X2", "X3"))
    expect_identical(direct$parameterization$retained, 1:2)
    expect_equal(direct$parameterization$alias, matrix(c(0, 2), 2L, 1L,
                    dimnames = list(c("X1", "X2"), "X3")), tolerance = 1e-12)
}
