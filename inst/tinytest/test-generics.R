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
    ## Named, positional, reordered, and partially matched arguments
    direct <- detect(x = X, y = y, family = binomial())
    expect_inherits(direct, name, info = name)
    expect_true(direct$outcome, info = name)
    expect_equal(unname(coef(direct)), c(0, Inf, 0, 0), info = name)
    positional <- detect(X, y, NULL, NULL, NULL, NULL, NULL, binomial(), list(), TRUE, TRUE)
    expect_equal(positional, direct, info = name)
    expect_equal(detect(family = binomial(), y = y, X), direct, info = name)
    expect_equal(detect(X, y, fam = binomial()), direct, info = name)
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
    settings <- list(implementation = "lpSolveAPI", tolerance = 1e-06)
    with_list <- detect(X, y, family = binomial(), control = settings)
    expect_identical(with_list$control[names(settings)], settings, info = name)
    expect_equal(detect(X, y, family = binomial(), implementation = "lpSolveAPI", tolerance = 1e-06),
                 with_list, info = name)
    expect_equal(glm(HG ~ NV + PI + EH, data = endometrial, family = binomial(), method = detect,
                     implementation = "lpSolveAPI", tolerance = 1e-06)$control,
                 with_list$control, info = name)
    ## They are ignored if `control` is supplied
    expect_equal(detect(X, y, family = binomial(), control = settings, tolerance = 1), with_list,
                 info = name)
    ## Unknown arguments are errors
    expect_error(detect(X, y, family = binomial(), unknown = 1), "unused argument", info = name)

    ## Methods for other classes are dispatched on the first argument
    registerS3method(name, "some_model", function(x, ...) list("some_model", ...),
                     envir = asNamespace("detectseparation"))
    expect_equal(detect(structure(list(), class = "some_model"), 1), list("some_model", 1),
                 info = name)

    ## Objects without a method, whatever the other arguments are
    linear <- lm(HG ~ NV, data = endometrial)
    expect_error(detect(linear), "objects of class 'lm' are not supported", info = name)
    expect_error(detect(linear, list(tolerance = 1e-06)), "'lm' are not supported", info = name)
    expect_error(detect(linear, tolerance = 1e-06), "'lm' are not supported", info = name)
    expect_error(detect(structure(list(), class = c("one", "two"))),
                 "'one', 'two' are not supported", info = name)
    expect_error(detect(HG ~ NV, data = endometrial), "'formula' are not supported", info = name)
    ## Lists without a class, which some fitting functions return
    expect_error(detect(list(coefficients = 1)), "'list' are not supported", info = name)

    ## Other ways of giving the design matrix
    expect_equal(detect(as.data.frame(X), y, family = binomial()), direct, info = name)
    single <- detect(X[, "NV"], y, family = binomial())
    expect_equal(detect(I(X[, "NV"]), y, family = binomial())$outcome, single$outcome, info = name)
    expect_error(detect(X, family = binomial()), "\"y\" is missing", info = name)

    ## The response and the weights must match the rows of the design matrix
    mismatch <- "one response and one weight per row of `x`"
    expect_error(detect(X, y[-1], family = binomial()), mismatch, fixed = TRUE, info = name)
    expect_error(detect(X, c(y, 1), family = binomial()), mismatch, fixed = TRUE, info = name)
    expect_error(detect(X, y, weights = c(1, 0), family = binomial()), mismatch, fixed = TRUE,
                 info = name)
    expect_error(detect(X, cbind(y, 1 - y)[-1, ], family = binomial()), mismatch, fixed = TRUE,
                 info = name)
}
