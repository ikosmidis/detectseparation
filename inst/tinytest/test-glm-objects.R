## The methods for glm objects give the same results as the detection
## functions used as glm() methods.
data("endometrial", package = "detectseparation")
data("silvapulle1981", package = "detectseparation")
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
classify <- detectseparation::classify_linear_combination
components <- c("lp_x", "lp_y", "parameterization", "coefficients", "classification",
                "coordinate_lp", "outcome", "complete", "lp_status", "converged",
                "control")

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

expect_same <- function(fit, name, control = list(), info = "") {
    info <- paste(name, info)
    pre <- quiet(update(fit, method = name, control = control))
    post <- quiet(functions[[name]](fit, control = control))
    list(expect_identical(class(post), name, info = info),
         expect_equal(unclass(post)[components], unclass(pre)[components], info = info),
         expect_identical(post$family$family, pre$family$family, info = info),
         expect_identical(post$family$link, pre$family$link, info = info))
}

counts <- data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1), exposure = c(1, 2, 3, 4))
grouped <- data.frame(s = c(0, 2, 3, 0, 4), f = c(3, 1, 0, 0, 0), z = c(1, 2, 3, 4, 5),
                      g = factor(c("a", "a", "b", "b", "b")))
missing <- endometrial
missing$PI[c(3, 10)] <- NA
endometrial$w <- rep(c(1, 0, 2), length.out = nrow(endometrial))
endometrial$grade <- factor(endometrial$HG, labels = c("low", "high"))

fits <- quiet(list(
    logit = glm(HG ~ NV + PI + EH, binomial(), endometrial),
    cauchit = glm(HG ~ NV + PI + EH, binomial("cauchit"), endometrial),
    factor_response = glm(grade ~ NV + PI + EH, binomial(), endometrial),
    interaction = glm(HG ~ NV * PI + EH, binomial(), endometrial),
    aliased = glm(HG ~ NV + I(2 * NV) + PI + EH, binomial(), endometrial),
    zero_weights = glm(HG ~ NV + PI + EH, binomial(), endometrial, weights = w),
    subset = glm(HG ~ NV + PI + EH, binomial(), endometrial, subset = PI > 10),
    missing_values = glm(HG ~ NV + PI + EH, binomial(), missing, na.action = na.exclude),
    no_intercept = glm(HG ~ 0 + NV + PI, binomial(), endometrial),
    ## A zero binomial total, and responses as counts and as proportions
    counts = glm(cbind(s, f) ~ z + g, binomial(), grouped),
    proportions = glm(s / (s + f) ~ z, binomial(), grouped[-4, ], weights = s + f),
    contrasts = glm(cbind(s, f) ~ g, binomial(), grouped, contrasts = list(g = "contr.sum")),
    log_binomial = glm(y ~ ghqs, binomial("log"), silvapulle1981, start = c(-1, 0)),
    poisson = glm(y ~ group, poisson(), counts),
    offset = glm(y ~ group + offset(log(exposure)), poisson(), counts),
    quasipoisson = glm(y ~ group, quasipoisson(), transform(counts, y = 1)),
    not_converged = glm(HG ~ NV + PI + EH, binomial(), endometrial, control = list(maxit = 1))))

for (name in names(functions)) {
    for (label in names(fits)) {
        expect_same(fits[[label]], name, info = label)
    }
    expect_same(fits$logit, name, list(classify = FALSE), info = "classify = FALSE")
}
expect_same(fits$logit, "detect_separation", list(separation_type = TRUE), info = "type")

## Known results, and classification of linear combinations
sep <- detectseparation::detect_separation(fits$logit)
expect_true(sep$outcome)
expect_equal(coef(sep), c("(Intercept)" = 0, NV = Inf, PI = 0, EH = 0))
expect_equal(coef(classify(sep, c(NV = -1, PI = 1))), -Inf)
expect_stdout(print(sep), "Separation: TRUE")

## The family and link are printed, unless the object does not have a family
for (detect in functions) {
    result <- detect(fits$logit)
    expect_stdout(print(result), "\\nFamily: binomial \\| Link: logit\\n")
    text <- capture.output(printed <- withVisible(print(result)))
    expect_identical(printed, list(value = result, visible = FALSE))
    result$family <- NULL
    expect_identical(capture.output(print(result)), text[-2L])
}

## The components that glm() is asked to store make no difference
stored <- list(update(fits$logit, model = FALSE), update(fits$logit, x = TRUE),
               update(fits$logit, y = FALSE),
               update(fits$logit, model = FALSE, x = TRUE, y = FALSE))
for (detect in functions) {
    expected <- detect(fits$logit)
    for (fit in stored) {
        result <- detect(fit)
        expect_equal(unclass(result)[components], unclass(expected)[components])
        expect_equal(coef(classify(result, c(NV = 1))), Inf)
    }
}

## The fitted control settings of glm() are not passed on
expect_equal(functions[[1]](fits$logit, tolerance = 1e-06)$control$tolerance, 1e-06)
for (detect in functions) {
    expect_equal(detect(fits$not_converged)$control,
                 detectseparation::detect_separation_control())
    ## Other classes that inherit from "glm" are not supported
    for (class in c("gam", "negbin")) {
        object <- structure(fits$logit, class = c(class, "glm", "lm"))
        expect_error(detect(object), paste0("'", class, "' are not supported"))
    }
    expect_error(detect(update(fits$logit, method = "detect_separation")),
                 "'detect_separation' are not supported")
}

## The results refer to maximum likelihood, whatever the fitting method
if (requireNamespace("brglm2", quietly = TRUE)) {
    for (label in c("logit", "counts", "zero_weights")) {
        for (method in c("brglmFit", "mdyplFit")) {
            other_fit <- quiet(update(fits[[label]], method = getExportedValue("brglm2", method)))
            expect_inherits(other_fit, method)
            for (detect in functions) {
                expect_equal(unclass(quiet(detect(other_fit)))[components],
                             unclass(quiet(detect(fits[[label]])))[components],
                             info = paste(label, method))
            }
        }
    }
}

## Fits from the brglm package
if (requireNamespace("brglm", quietly = TRUE)) {
    reduced_bias <- quiet(brglm::brglm(HG ~ NV + PI + EH, binomial(), endometrial))
    for (detect in functions) {
        expect_equal(unclass(detect(reduced_bias))[components],
                     unclass(detect(fits$logit))[components])
    }
}
