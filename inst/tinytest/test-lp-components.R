## glm() replaces `x` and removes `y` in the output of its method when
## `x = TRUE` and `y = FALSE`. This must not affect the constraints used
## in classify_linear_combination().
classify <- detectseparation::classify_linear_combination
data("endometrial", package = "detectseparation")
endometrial$w <- rep(c(1, 0, 2), length.out = nrow(endometrial))
separated <- data.frame(y = c(0, 0, 1, 1), x = 1:4)
grouped <- data.frame(s = c(0, 2, 3, 0, 4), f = c(3, 1, 0, 0, 0), z = 1:5)
counts <- data.frame(y = c(1, 3, 0, 0), x = c(0, 0, 1, 1))

calls <- list(
    separated = quote(glm(y ~ x, family = binomial(), data = separated)),
    aliased = quote(glm(HG ~ NV + I(2 * NV) + PI + EH, family = binomial(), data = endometrial)),
    zero_weights = quote(glm(HG ~ NV + PI + EH, family = binomial(), data = endometrial, weights = w)),
    grouped = quote(glm(cbind(s, f) ~ z, family = binomial(), data = grouped)),
    poisson = quote(glm(y ~ x, family = poisson(), data = counts)))
stored <- list(list(x = TRUE), list(y = FALSE), list(x = TRUE, y = FALSE))

for (method in c("detect_separation", "detect_infinite_estimates")) {
    for (label in names(calls)) {
        call <- calls[[label]]
        call$method <- method
        default <- eval(call)
        p <- default$parameterization
        X <- model.matrix(default$terms, model.frame(default))
        ## model.matrix() gives the original model matrix
        expect_equal(model.matrix(default), X, info = paste(method, label))
        for (extra in stored) {
            info <- paste(method, label, paste(names(extra), collapse = " "))
            fit <- eval(as.call(c(as.list(call), extra)))
            expect_identical(fit[c("lp_x", "lp_y")], default[c("lp_x", "lp_y")], info = info)
            if (isTRUE(extra$x)) {
                expect_equal(fit$x, X, info = info)
            }
            for (j in p$retained) {
                a <- replace(numeric(length(p$names)), j, 1)
                expect_identical(classify(fit, a)$classification,
                                 classify(default, a)$classification, info = info)
            }
        }
    }
    ## Known directions
    fit <- glm(y ~ x, family = binomial(), data = separated, method = method, x = TRUE)
    expect_equal(coef(classify(fit, c(x = 1))), Inf)
    expect_equal(coef(classify(fit, c("(Intercept)" = 1))), -Inf)
    ## Results from earlier versions
    old <- fit
    old$lp_x <- old$lp_y <- NULL
    expect_error(classify(old, c(x = 1)), "recreate it")
}
