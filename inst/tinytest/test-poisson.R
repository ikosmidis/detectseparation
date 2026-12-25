classify <- detectseparation::classify_linear_combination
counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
overlap <- data.frame(y = c(0, 1, 0, 3), group = c(0, 0, 1, 1))
mixed <- data.frame(y = c(1, 7, 0, 0), x1 = c(0, 1, 1, 0),
                    x2 = c(0, 1, 0, 1), x3 = c(0, 0, 1, 1))
controls <- list(list(implementation = "ROI"),
                 list(implementation = "lpSolveAPI", linear_program = "primal"),
                 list(implementation = "lpSolveAPI", linear_program = "dual"))

for (method in c("detect_separation", "detect_infinite_estimates")) {
    for (control in controls) {
        info <- paste(method, control$implementation, control$linear_program)
        expect_silent(fit <- glm(y ~ group, data = counts, family = poisson(),
                                method = method, control = control))
        expect_true(inherits(fit, method), info = info)
        expect_true(inherits(fit, "glm"), info = info)
        expect_equal(coef(fit), c("(Intercept)" = 0, group = -Inf), info = info)
        expect_equal(unname(fit$classification), c("finite", "negative infinity"), info = info)
        expect_true(fit$outcome, info = info)
        expect_true(fit$converged, info = info)
        expect_equal(fit$family$family, "poisson", info = info)
        expect_equal(fit$family$link, "log", info = info)
        expect_null(fit$complete, info = info)
        expect_equal(fit$control$implementation, control$implementation, info = info)
        expect_equal(fit$parameterization$names, names(coef(fit)), info = info)

        detection <- update(fit, control = c(control, list(classify = FALSE)))
        expect_true(detection$outcome, info = info)
        expect_null(coef(detection), info = info)
        expect_null(detection$classification, info = info)
        expect_null(detection$coordinate_lp, info = info)
        expect_equal(classify(detection, c(group = 1))$coefficients, -Inf, info = info)

        ## The returned representation agrees with the manuscript's Poisson
        ## cone, including positive counts equal to one.
        pseudo <- glm(cbind(as.integer(y > 0), 1) ~ group, data = counts,
                      family = binomial(), method = method, control = control)
        expect_equal(fit$lp_x, pseudo$lp_x, info = info)
        expect_equal(fit$lp_y, pseudo$lp_y, info = info)
        expect_equal(fit$coordinate_lp, pseudo$coordinate_lp, info = info)
        expect_equal(fit$classification, pseudo$classification, info = info)
        positive <- update(fit, . ~ I(-group))
        expect_equal(unname(coef(positive)), c(0, Inf), info = info)

        finite <- glm(y ~ group, data = overlap, family = poisson(),
                      method = method, control = control)
        expect_false(finite$outcome, info = info)
        expect_equal(unname(coef(finite)), c(0, 0), info = info)
        expect_null(finite$coordinate_lp, info = info)
        ones <- update(fit, data = transform(counts, y = 1))
        expect_false(ones$outcome, info = info)
        expect_equal(unname(coef(ones)), c(0, 0), info = info)

        indeterminate <- glm(y ~ x1 + x2 + x3, data = mixed, family = poisson(),
                             method = method, control = control)
        expect_equal(unname(indeterminate$classification),
                     c("finite", "indeterminate", "indeterminate", "negative infinity"),
                     info = info)
        for (j in seq_along(coef(indeterminate))) {
            a <- numeric(length(coef(indeterminate)))
            a[j] <- 1
            combination <- classify(indeterminate, a)
            expect_equal(combination$classification, unname(indeterminate$classification[j]),
                         info = info)
            expect_equal(combination$control$implementation, control$implementation, info = info)
        }
        expect_equal(classify(indeterminate, c(x1 = 1, x2 = 1))$classification, "finite", info = info)
        expect_equal(classify(indeterminate, c(x3 = -1))$coefficients, Inf, info = info)
        expect_equal(classify(indeterminate, c(x1 = 1, x2 = -1))$classification,
                     "indeterminate", info = info)

        ## Zero-weight rows do not prevent separation or determine the rank.
        weighted <- data.frame(y = c(1, 0, 4), group = c(0, 1, 1), w = c(1, 2, 0))
        fit_weighted <- glm(y ~ group, data = weighted, weights = w,
                            offset = c(2, -3, 4), family = poisson(),
                            method = method, control = control)
        expect_equal(coef(fit_weighted), coef(fit), info = info)
        pseudo_offset <- glm(cbind(as.integer(y > 0), 1) ~ group, data = weighted,
                             weights = w, offset = c(2, -3, 4), family = binomial(),
                             method = method, control = control)
        expect_equal(coef(pseudo_offset), coef(fit_weighted), info = info)
        alias <- update(fit_weighted, . ~ . + I(2 * group))
        expect_equal(unname(alias$classification), c("finite", "negative infinity", "aliased"),
                     info = info)
        expect_equal(classify(alias, c(group = 1))$classification, "aliased", info = info)
        expect_equal(classify(alias, c(group = 1, "I(2 * group)" = 2))$coefficients,
                     -Inf, info = info)
        rank <- glm(y ~ group, data = counts, weights = c(1, 1, 0, 0),
                    family = poisson(), method = method, control = control)
        expect_equal(unname(rank$classification), c("finite", "aliased"), info = info)
        expect_error(update(rank, singular.ok = FALSE), "singular fit encountered")
        no_weight <- update(fit, weights = rep(0, nrow(counts)))
        expect_false(no_weight$outcome, info = info)
        expect_equal(unname(no_weight$classification), c("aliased", "aliased"), info = info)
        empty <- update(fit, . ~ 0)
        expect_false(empty$outcome, info = info)
        expect_null(coef(empty), info = info)
        expect_equal(classify(empty, numeric())$classification, "finite", info = info)

        all_zero <- glm(y ~ x, data = data.frame(y = c(0, 0), x = c(-1, 1)),
                        family = poisson(), method = method, control = control)
        expect_true(all_zero$outcome, info = info)
        expect_equal(unname(all_zero$classification), c("negative infinity", "indeterminate"),
                     info = info)

        if (control$implementation == "lpSolveAPI") {
            test_only <- update(fit, control = utils::modifyList(control, list(purpose = "test")))
            expect_true(test_only$outcome, info = info)
            expect_null(coef(test_only), info = info)
            expect_null(test_only$coordinate_lp, info = info)
            expect_equal(classify(test_only, c(group = 1))$coefficients, -Inf, info = info)
        }
    }
}

## The same link assumptions support noncanonical links such as soft-plus.
softplus <- make.link("log")
softplus$name <- "softplus"
softplus$linkfun <- function(mu) log(expm1(mu))
softplus$linkinv <- function(eta) pmax(eta, 0) + log1p(exp(-abs(eta)))
softplus$mu.eta <- function(eta) plogis(eta)
softplus$valideta <- function(eta) TRUE
for (method in c("detect_separation", "detect_infinite_estimates")) {
    log_fit <- glm(y ~ group, data = counts, family = poisson(), method = method)
    expect_silent(soft_fit <- update(log_fit, family = poisson(link = softplus)))
    expect_equal(soft_fit$classification, log_fit$classification)
    expect_equal(soft_fit$family$link, "softplus")
    expect_equal(classify(soft_fit, c(group = 1))$coefficients, -Inf)
    expect_equal(classify(soft_fit, c(group = 1))$model$link, "softplus")

    ## Validate original responses before recoding would erase invalid values.
    detector <- get(method, asNamespace("detectseparation"))
    X <- model.matrix(~ group, counts)
    for (y in list(c(-1, 1, 0, 0), c(Inf, 1, 0, 0), c(NA_real_, 1, 0, 0),
                   rep("0", 4), rep(1i, 4), matrix(0, 4, 2))) {
        expect_error(detector(X, y, family = poisson()), "finite nonnegative numeric values")
    }
    for (link in c("identity", "sqrt")) {
        expect_error(detector(X, counts$y, family = poisson(link)), "strictly increasing inverse link")
    }
    direct <- detector(X, counts$y, family = poisson())
    expect_equal(class(direct), method)
    expect_equal(direct$family, poisson())
    expect_equal(coef(direct), coef(log_fit))
    text <- capture.output(print(classify(log_fit, c(group = 1))))
    expect_true("Family: poisson | Link: log" %in% trimws(text))
}

with_mock_lp <- function(name, value, code) {
    original <- get(name, asNamespace("detectseparation"))
    utils::assignInNamespace(name, value, ns = "detectseparation")
    on.exit(utils::assignInNamespace(name, original, ns = "detectseparation"))
    force(code)
}
unexpected <- function(...) stop("unexpected log-binomial or separation-type LP")
with_mock_lp("dielb_ROI", unexpected, {
    with_mock_lp("separation_type_ROI", unexpected, {
        for (method in c("detect_separation", "detect_infinite_estimates")) {
            fit <- glm(y ~ group, data = counts, family = poisson(), method = method,
                       separation_type = TRUE, implementation = "lpSolveAPI")
            expect_true(fit$outcome)
            expect_null(fit$complete)
            expect_false(any(grepl("complete", capture.output(print(fit)), fixed = TRUE)))
            result <- classify(fit, c(group = 1))
            expect_equal(result$control$implementation, "lpSolveAPI")
            expect_null(result$model$complete)
            expect_equal(result$model$family, "poisson")
        }
    })
})

## Contrast overrides retain the requested backend for the Poisson log link.
with_mock_lp("linear_combination_ranges_ROI", unexpected, {
    fit <- glm(y ~ group, data = counts, family = poisson(),
               method = "detect_separation", implementation = "lpSolveAPI")
    expect_equal(classify(fit, c(group = 1))$coefficients, -Inf)
})
