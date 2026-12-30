## The detection functions are generics, whose default methods are the
## glm() fitting methods.
data("endometrial", package = "detectseparation")
X <- model.matrix(~ NV + PI + EH, data = endometrial)
y <- endometrial$HG
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
aliases <- list(detect_separation = detectseparation::detectSeparation,
                detect_infinite_estimates = detectseparation::detectInfiniteEstimates)

for (name in names(functions)) {
    detect <- functions[[name]]
    ## Direct calls, and the aliases
    direct <- detect(x = X, y = y, family = binomial())
    expect_inherits(direct, name, info = name)
    expect_true(direct$outcome, info = name)
    expect_equal(unname(coef(direct)), c(0, Inf, 0, 0), info = name)
    expect_equal(aliases[[name]](X, y, family = binomial()), direct, info = name)

    ## As a glm() method, given as a function or by name
    fit <- glm(HG ~ NV + PI + EH, data = endometrial, family = binomial(), method = detect)
    expect_inherits(fit, name, info = name)
    expect_inherits(fit, "glm", info = name)
    for (component in c("coefficients", "classification", "outcome", "lp_status", "converged")) {
        expect_equal(fit[[component]], direct[[component]], info = paste(name, component))
    }
    expect_equal(coef(update(fit, method = name)), coef(fit), info = name)

    ## Control settings can be specified directly, as for glm()
    settings <- list(separation_type = TRUE, tolerance = 1e-06)
    with_list <- detect(X, y, family = binomial(), control = settings)
    expect_identical(with_list$control[names(settings)], settings, info = name)
    expect_equal(detect(X, y, family = binomial(), separation_type = TRUE, tolerance = 1e-06),
                 with_list, info = name)
    expect_equal(glm(HG ~ NV + PI + EH, data = endometrial, family = binomial(), method = detect,
                     separation_type = TRUE, tolerance = 1e-06)$control,
                 with_list$control, info = name)
    ## They are ignored if `control` is supplied
    expect_equal(detect(X, y, family = binomial(), control = settings, tolerance = 1), with_list,
                 info = name)

    ## Objects without a method
    linear <- lm(HG ~ NV, data = endometrial)
    expect_error(detect(linear), "objects of class 'lm' are not supported", info = name)
    expect_error(detect(structure(list(), class = c("one", "two"))),
                 "'one', 'two' are not supported", info = name)

    ## Other ways of giving the design matrix
    expect_equal(detect(as.data.frame(X), y, family = binomial()), direct, info = name)
    single <- detect(X[, "NV"], y, family = binomial())
    expect_equal(detect(I(X[, "NV"]), y, family = binomial())$outcome, single$outcome, info = name)

    ## The response and the weights must match the rows of the design matrix
    mismatch <- "one response and one weight per row of `x`"
    expect_error(detect(X, y[-1], family = binomial()), mismatch, fixed = TRUE, info = name)
    expect_error(detect(X, y, weights = c(1, 0), family = binomial()), mismatch, fixed = TRUE,
                 info = name)

    ## Negative weights are an error, as in glm(), and zero weights are not
    w <- rep(c(1, 0), length.out = length(y))
    expect_inherits(detect(X, y, weights = w, family = binomial()), name, info = name)
    w[2] <- -1
    expect_error(detect(X, y, weights = w, family = binomial()), "negative weights not allowed",
                 fixed = TRUE, info = name)
}
