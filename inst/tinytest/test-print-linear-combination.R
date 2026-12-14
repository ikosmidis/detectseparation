classify <- detectseparation::classify_linear_combination
data("endometrial", package = "detectseparation")
data("silvapulle1981", package = "detectseparation")
d <- transform(endometrial,
               NV = factor(NV, levels = c(1, 0), labels = c("present", "absent")))
fit <- glm(HG ~ NV * PI + EH, data = d, family = binomial(),
           method = "detect_separation", separation_type = TRUE)
a <- c(PI = 1, "NVabsent:PI" = 1)
finite <- classify(fit, a)
expect_identical(class(finite), "linear_combination")
expect_equal(finite$control, fit$control)
expect_identical(finite$model,
                 list(family = "binomial", link = "logit", method = "detect_separation",
                      outcome = TRUE, complete = FALSE))

## The original model is separated, while this particular combination is
## finite. Only the nonzero weights are displayed.
text <- capture.output(print(finite))
expect_equal(text[1L], "Implementation: ROI | Solver: lpsolve")
expect_true("Family: binomial | Link: logit" %in% trimws(text))
expect_true("Separation in original model: TRUE (quasi-complete)" %in% text)
expect_true("Linear combination weights" %in% text)
expect_true(any(grepl("NVabsent:PI", text, fixed = TRUE)))
expect_false(any(grepl("(Intercept)", text, fixed = TRUE)))
expect_false(any(grepl("EH", text, fixed = TRUE)))

two_data <- data.frame(y = c(0, 1), x = c(-1, 1))
two <- glm(y ~ x, data = two_data, family = binomial(),
           method = "detect_separation", separation_type = TRUE)
positive <- classify(two, c(x = 1))
negative <- classify(two, c(x = -1))
indeterminate <- classify(two, c("(Intercept)" = 1))
aliased_fit <- update(fit, . ~ . + I(2 * PI))
aliased <- classify(aliased_fit, c(PI = 1))
expect_identical(class(aliased), "linear_combination")
expect_identical(aliased$model, finite$model)
expect_equal(aliased$control, aliased_fit$control)
expect_null(aliased$lp)

## This fixture has the same shape as a failed-bound result; the classifier's
## warning and diagnostics are covered in test-classify-linear-combination.R.
unresolved <- positive
unresolved$coefficients <- NA_real_
unresolved$classification <- "unresolved"
unresolved$lp$ranges[1L, "lower"] <- NA_real_
unresolved$lp$status[1L, "lower"] <- 2L

cases <- list(finite = finite, positive = positive, negative = negative,
               aliased = aliased, indeterminate = indeterminate, unresolved = unresolved)
labels <- c("0", "Inf", "-Inf", "NA(A)", "NA(ID)", "NA(UR)")
legend <- paste0("0: finite value, Inf: infinity, -Inf: -infinity, ",
                 "NA(A): aliased, NA(ID): indeterminate, NA(UR): unresolved")
for (i in seq_along(cases)) {
    object <- cases[[i]]
    expect_identical(coef(object), object$coefficients, info = names(cases)[i])
    expect_identical(coefficients(object), coef(object), info = names(cases)[i])
    text <- capture.output(result <- withVisible(print(object)))
    expect_identical(result$value, object, info = names(cases)[i])
    expect_false(result$visible, info = names(cases)[i])
    expect_true(labels[i] %in% trimws(text), info = names(cases)[i])
    expect_true("Existence of maximum likelihood estimate" %in% text,
                info = names(cases)[i])
    expect_equal(tail(text, 1L), legend, info = names(cases)[i])
}

## Available separation types are retained; an unresolved global decision
## remains distinct from the classification of the combination.
expect_true("Separation in original model: TRUE (complete)" %in%
                capture.output(print(positive)))
unknown_type <- finite
unknown_type$model$complete <- NA
expect_true("Separation in original model: TRUE (type indeterminate)" %in%
                capture.output(print(unknown_type)))
unknown_decision <- finite
unknown_decision$model$outcome <- NA
unknown_decision$model$complete <- NULL
expect_true("Separation in original model: NA" %in% capture.output(print(unknown_decision)))

## The effective implementation reflects overrides without changing the
## original object's controls. Global LP purpose and formulation are omitted.
api <- classify(fit, a, control = list(implementation = "lpSolveAPI"))
expect_identical(api$control$implementation, "lpSolveAPI")
expect_identical(fit$control$implementation, "ROI")
expect_identical(api$model, finite$model)
text <- capture.output(print(api))
expect_equal(text[1L], "Implementation: lpSolveAPI")
expect_false(any(grepl("Linear program:|Purpose:|Solver:", text)))
if (requireNamespace("ROI.plugin.glpk", quietly = TRUE)) {
    glpk <- classify(fit, a, control = list(solver = "glpk"))
    expect_identical(glpk$control$solver, "glpk")
    expect_equal(capture.output(print(glpk))[1L], "Implementation: ROI | Solver: glpk")
}

## The log-binomial finiteness check and contrast report ROI even when
## lpSolveAPI was requested. The global decision is about infinite estimates.
log_fit <- glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
               method = "detect_infinite_estimates", implementation = "lpSolveAPI")
expect_identical(log_fit$control$implementation, "ROI")
text <- capture.output(print(log_fit))
expect_equal(trimws(text[1L]), "Implementation: ROI | Solver: lpsolve")
log_result <- classify(log_fit, c(ghqs = 1))
expect_identical(log_result$control$implementation, "ROI")
expect_identical(log_result$model,
                 list(family = "binomial", link = "log", method = "detect_infinite_estimates",
                      outcome = FALSE, complete = NULL))
text <- capture.output(print(log_result))
expect_equal(text[1L], "Implementation: ROI | Solver: lpsolve")
expect_true("Family: binomial | Link: log" %in% trimws(text))
expect_true("Infinite estimates in original model: FALSE" %in% trimws(text))
expect_false(any(grepl("Separation in original model:", text, fixed = TRUE)))

## An explicit zero combination and the empty model print as zero, without
## exposing an empty named vector or a list of zero weights.
zero <- classify(fit, c(PI = 0))
empty_fit <- glm(HG ~ 0, data = d, family = binomial(), method = "detect_separation")
empty <- classify(empty_fit, numeric())
for (object in list(zero, empty)) {
    text <- capture.output(print(object))
    expect_identical(class(object), "linear_combination")
    expect_true("Linear combination: 0" %in% text)
    expect_false("Linear combination weights" %in% text)
    expect_true("0" %in% trimws(text))
}
weights <- classify(fit, c(PI = 0.1234567, "NVabsent:PI" = 0.1234567))
text <- capture.output(print(weights, digits = 3))
expect_true(any(grepl("0.123", text, fixed = TRUE)))
expect_false(any(grepl("0.1234567", text, fixed = TRUE)))

## Printing uses saved information, including when a bound is unresolved;
## neither backend may be initialized or asked to solve another LP.
with_mock <- function(name, value, code, package) {
    original <- get(name, asNamespace(package))
    utils::assignInNamespace(name, value, ns = package)
    on.exit(utils::assignInNamespace(name, original, ns = package))
    force(code)
}
unexpected <- function(...) stop("printing must not call a solver")
with_mock("ROI_solve", unexpected, {
    with_mock("make.lp", unexpected, {
        for (object in c(cases, list(api, zero, empty))) {
            expect_silent(capture.output(print(object)))
        }
    }, package = "lpSolveAPI")
}, package = "ROI")

## The existing infinite-estimate printer uses the same labels and legend.
inf_fit <- glm(y ~ x, data = two_data, family = binomial(),
               method = "detect_infinite_estimates")
text <- capture.output(print(inf_fit))
expect_equal(tail(text, 1L), legend)
expect_false(any(grepl("NA(UD)", text, fixed = TRUE)))
expect_true(any(grepl("NA(ID)", text, fixed = TRUE)))

## All three object classes expose the same numeric and character fields.
## Default extraction retains their lengths, names, and ordinary numeric NAs.
for (object in list(fit, inf_fit, log_fit, empty_fit, finite, aliased, zero, empty, unresolved)) {
    expect_identical(length(object$classification), length(coef(object)))
    expect_identical(names(object$classification), names(coef(object)))
}
expect_identical(coef(aliased, complete = FALSE), numeric())
expect_identical(coefficients(unresolved, complete = FALSE), numeric())
