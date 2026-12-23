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

    ## Unknown arguments remain errors
    expect_error(detect(X, y, family = binomial(), tolerance = 1), "unused arguments: tolerance",
                 info = name)
    expect_error(detect(X, y, NULL, NULL, NULL, NULL, NULL, binomial(), list(), TRUE, TRUE, 1),
                 "unused arguments", info = name)
    expect_error(detect(X, y, family = binomial(), singular.ok = FALSE, a = 1, b = 2),
                 "unused arguments: a, b", info = name)

    ## Methods for other classes are dispatched on the first argument
    registerS3method(name, "some_model", function(x, ...) list("some_model", ...),
                     envir = asNamespace("detectseparation"))
    expect_equal(detect(structure(list(), class = "some_model"), 1), list("some_model", 1),
                 info = name)
}
