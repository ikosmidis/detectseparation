## Quasi families give the same results as the families they are based
## on, apart from the stored family.
data("endometrial", package = "detectseparation")
data("silvapulle1981", package = "detectseparation")
classify <- detectseparation::classify_linear_combination
methods <- c("detect_separation", "detect_infinite_estimates")
controls <- list(list(implementation = "ROI"),
                 list(implementation = "lpSolveAPI"))
components <- c("lp_x", "lp_y", "parameterization", "coefficients", "classification",
                "coordinate_lp", "outcome", "complete", "lp_status", "converged",
                "control")

expect_quasi <- function(formula, data, family, quasi, a, method, control = list()) {
    info <- paste(method, control$implementation, quasi$family, quasi$link)
    fit <- suppressMessages(glm(formula, data = data, family = family,
                                method = method, control = control))
    ## No warning about unsupported families
    warned <- FALSE
    quasi_fit <- withCallingHandlers(
        suppressMessages(glm(formula, data = data, family = quasi,
                             method = method, control = control)),
        warning = function(w) warned <<- TRUE)
    out <- list(expect_false(warned, info = info),
                expect_equal(unclass(quasi_fit)[components], unclass(fit)[components],
                             info = info),
                ## The supplied family is retained
                expect_identical(quasi_fit$family$family, quasi$family, info = info),
                expect_identical(quasi_fit$family$link, quasi$link, info = info))
    lc <- classify(fit, a)
    quasi_lc <- classify(quasi_fit, a)
    same <- c("a", "coefficients", "classification", "lp", "control")
    c(out, list(expect_equal(unclass(quasi_lc)[same], unclass(lc)[same], info = info),
                expect_identical(quasi_lc$model$family, quasi$family, info = info)))
}

counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1))
for (method in methods) {
    for (control in controls) {
        for (link in c("logit", "probit", "cauchit", "cloglog")) {
            expect_quasi(HG ~ NV + PI + EH, endometrial, binomial(link), quasibinomial(link),
                         c(NV = 1, PI = -1), method, control)
        }
        ## Separated counts, and counts all equal to one, which have finite
        ## estimates and must not be read as binomial successes
        expect_quasi(y ~ group, counts, poisson(), quasipoisson(),
                     c(group = 1), method, control)
        expect_quasi(y ~ group, transform(counts, y = 1), poisson(), quasipoisson(),
                     c(group = 1), method, control)
    }
    ## Geometric separation with finite estimates in log-binomial models
    expect_quasi(y ~ ghqs, silvapulle1981, binomial("log"), quasibinomial("log"),
                 c(ghqs = 1), method)
}

ones <- glm(y ~ group, data = transform(counts, y = 1), family = quasipoisson(),
            method = "detect_separation")
expect_false(ones$outcome)
expect_equal(unname(ones$classification), c("finite", "finite"))

log_fit <- glm(y ~ ghqs, data = silvapulle1981, family = quasibinomial("log"),
               method = "detect_infinite_estimates")
expect_false(log_fit$outcome)
expect_equal(unname(coef(log_fit)), c(0, 0))

## Separation type
expect_quasi(HG ~ NV + PI + EH, endometrial, binomial(), quasibinomial(), c(NV = 1),
             "detect_separation", list(separation_type = TRUE))

## Poisson links with a restricted range are still errors
for (method in methods) {
    expect_error(glm(y ~ group, data = counts, family = quasipoisson("sqrt"), method = method),
                 "family 'quasipoisson' with link 'sqrt' is not supported")
}

## quasi() does not identify a response model
expect_error(glm(y ~ group, data = data.frame(y = c(0, 1, 0, 1), group = c(0, 0, 1, 1)),
                 family = quasi(), method = "detect_separation"),
             "family 'quasi' with link 'identity' is not supported")
