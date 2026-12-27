classify <- detectseparation::classify_linear_combination
data("endometrial", package = "detectseparation")
data("silvapulle1981", package = "detectseparation")
d <- transform(endometrial,
               NV = factor(NV, levels = c(1, 0), labels = c("present", "absent")))
overlap <- data.frame(y = rep(c(0, 1), 3), x = rep(c(-1, 0, 1), each = 2))
weighted <- data.frame(y = c(0, 1, 0, 1, 1), x = c(-1, -1, 1, 1, 0),
                        duplicate = c(-2, -2, 2, 2, 3), w = c(1, 1, 1, 1, 0),
                        success = c(0, 2, 0, 1, 0), failure = c(2, 0, 1, 2, 0))
controls <- list(ROI_lpsolve = list(implementation = "ROI"),
                 lpSolveAPI = list(implementation = "lpSolveAPI"))
for (solver in c("glpk", "ecos")) {
    if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
        controls[[paste0("ROI_", solver)]] <- list(implementation = "ROI", solver = solver)
    }
}

for (method in c("detect_separation", "detect_infinite_estimates")) {
    fit <- glm(HG ~ NV * PI + EH, data = d, family = binomial(), method = method)
    coefficient_names <- fit$parameterization$names
    expected_flags <- c(Inf, -Inf, NA_real_, 0, NA_real_)
    expected_classes <- c("positive infinity", "negative infinity", "indeterminate",
                          "finite", "indeterminate")
    for (backend in names(controls)) {
        control <- controls[[backend]]
        ## Basis vectors reproduce the coefficient classifications in a
        ## full-rank model, through both public S3 methods and all backends.
        for (j in seq_along(coefficient_names)) {
            a <- numeric(length(coefficient_names))
            a[j] <- 1
            out <- classify(fit, a, control = control)
            info <- paste(method, backend, coefficient_names[j])
            expect_equal(out$coefficients, expected_flags[j], info = info)
            expect_equal(out$classification, expected_classes[j], info = info)
            expect_equal(names(out$a), coefficient_names, info = info)
            expect_true(all(out$lp$status == 0L), info = info)
        }
        ## A finite sum of two indeterminate coefficients has zero bounds.
        out <- classify(fit, c("NVabsent:PI" = 1, PI = 1), control = control)
        expect_identical(names(out), c("a", "coefficients", "classification", "lp", "control", "model"))
        expect_equal(out$a, structure(c(0, 0, 1, 0, 1), names = coefficient_names))
        expect_equal(out$coefficients, 0)
        expect_equal(out$classification, "finite")
        expect_true(all(abs(out$lp$ranges) < 1e-04))
    }

    ## Named subsets, full named vectors in a different order, and unnamed
    ## full vectors all describe the same combination.
    a <- structure(c(0, 0, 1, 0, 1), names = coefficient_names)
    expected <- classify(fit, a)
    expect_equal(classify(fit, rev(a)), expected)
    expect_equal(classify(fit, unname(a)), expected)
    expect_equal(classify(fit, c(PI = 1, "NVabsent:PI" = 1)), expected)
    expect_equal(classify(fit, a, control = list()), expected)

    ## Positive rescaling preserves signs and negative rescaling reverses them.
    for (multiplier in c(1e-12, 1e12, -3)) {
        out <- classify(fit, c("(Intercept)" = multiplier))
        expect_equal(out$coefficients, sign(multiplier) * Inf)
        expect_equal(out$classification,
                     if (multiplier > 0) "positive infinity" else "negative infinity")
    }

    ## The original PI coefficient becomes nonestimable after a redundant
    ## term is added. Its identifiable PI slope still has a finite limit.
    aliased <- update(fit, . ~ . + I(2 * PI))
    out <- classify(aliased, c(PI = 1))
    expect_true(is.na(out$coefficients))
    expect_equal(out$classification, "aliased")
    expect_null(out$lp)
    out <- classify(aliased, c(PI = 1, "I(2 * PI)" = 2, "NVabsent:PI" = 1))
    expect_equal(out$coefficients, 0)
    expect_equal(out$classification, "finite")

    ## A retained finite flag describes the reduced parameterization;
    ## the original coefficient need not itself be estimable.
    redundant <- glm(y ~ x + I(2 * x), data = overlap,
                     family = binomial(), method = method)
    expect_equal(unname(coef(redundant)["x"]), 0)
    for (multiplier in c(1e-12, 1, 1e12)) {
        out <- classify(redundant, c(x = multiplier))
        expect_equal(out$classification, "aliased")
        expect_null(out$lp)
        out <- classify(redundant, c(x = multiplier, "I(2 * x)" = 2 * multiplier))
        expect_equal(out$classification, "finite")
    }
    ## Estimability uses the QR tolerance, independently of LP controls.
    expect_equal(classify(redundant, c(x = 1, "I(2 * x)" = 2 + 1e-8))$classification,
                 "finite")
    expect_equal(classify(redundant, c(x = 1, "I(2 * x)" = 2 + 1e-3),
                          control = list(tolerance = 0.1))$classification, "aliased")

    ## Use the effective design after zero weights and zero trial totals
    ## have been removed; the final raw row breaks the dependency.
    effective <- glm(y ~ x + duplicate, data = weighted, weights = w,
                     family = binomial(), method = method)
    grouped <- glm(cbind(success, failure) ~ x + duplicate, data = weighted,
                   family = binomial(), method = method)
    for (object in list(effective, grouped)) {
        expect_equal(classify(object, c(x = 1, duplicate = 2))$classification, "finite")
        expect_equal(classify(object, c(x = 1))$classification, "aliased")
    }

    ## Test-only objects retain enough metadata for a subsequent explicit
    ## classification, even though no coefficient flags were calculated.
    for (linear_program in c("primal", "dual")) {
        test_only <- update(fit, implementation = "lpSolveAPI",
                            linear_program = linear_program, purpose = "test")
        expect_null(coef(test_only))
        expect_equal(classify(test_only, c(PI = 1, "NVabsent:PI" = 1))$classification,
                     "finite")
        expect_equal(classify(test_only, c("(Intercept)" = 1))$coefficients, Inf)
    }

    ## Zero contrasts and zero-rank designs keep aliasing and finiteness
    ## distinct. An empty model accepts the empty vector as its zero contrast.
    out <- classify(fit, c(PI = 0))
    expect_equal(out$classification, "finite")
    expect_equal(unname(out$lp$ranges), matrix(0, 1L, 2L))
    expect_true(all(out$lp$status == 0L))
    expect_equal(out$lp$scale, 0)
    no_weight <- glm(y ~ x, data = overlap, weights = rep(0, nrow(overlap)),
                     family = binomial(), method = method)
    expect_equal(classify(no_weight, c(x = 1))$classification, "aliased")
    expect_equal(classify(no_weight, c(x = 0))$classification, "finite")
    empty <- glm(y ~ 0, data = overlap, family = binomial(), method = method)
    expect_equal(classify(empty, numeric())$classification, "finite")
    expect_equal(classify(empty, numeric())$coefficients, 0)

    ## The log-binomial cone, rather than the geometric separation decision,
    ## determines the classification through either public entry point.
    log_finite <- suppressMessages(glm(y ~ ghqs, data = silvapulle1981,
                                        family = binomial("log"), method = method))
    expect_identical(log_finite$outcome, method == "detect_separation")
    expect_equal(classify(log_finite, c(ghqs = 1))$classification, "finite")
    log_data <- data.frame(y = c(1, 0), x = c(0, 1))
    log_fit <- suppressMessages(glm(y ~ x, data = log_data,
                                    family = binomial("log"), method = method))
    expect_equal(classify(log_fit, c(x = 1))$coefficients, -Inf)
    expect_equal(classify(log_fit, c(x = -1))$coefficients, Inf)
}

## Invalid specifications are errors at the public boundary.
for (a in list(NULL, TRUE, "PI", 1 + 0i, c(NA, 0), c(Inf, 0), c(NaN, 0),
               matrix(0, 1L, 5L), array(0, c(1L, 1L, 5L)))) {
    expect_error(classify(fit, a), "`a` must be a finite real numeric vector")
}
expect_error(classify(fit, c(1, 2)), "exactly one entry per coefficient")
expect_error(classify(fit, numeric()), "exactly one entry per coefficient")
expect_error(classify(fit, c(PI = 1, PI = 2)), "names of `a` must")
expect_error(classify(fit, c(PI = 1, 2)), "names of `a` must be")
expect_error(classify(fit, structure(1, names = NA_character_)), "names of `a` must be")
expect_error(classify(fit, c(ABCDE = 1)), "Unknown coefficient names in `a`: ABCDE")
## Invalid controls are stopped when their entries are matched to the
## arguments of detect_separation_control()
for (control in list(1, list(1), list(tolerance = 1e-08, "lpSolveAPI"),
                     structure(list(1), names = NA_character_))) {
    expect_error(classify(fit, c(PI = 1), control = control), "unused argument")
}
expect_error(classify(fit, c(PI = 1), control = list(tolerance = 1, tolerance = 2)),
             "matched by multiple actual arguments")
expect_error(classify(fit, c(PI = 1), control = list(tolerance = -1)),
             "tolerance must be a finite nonnegative number")
expect_error(classify(fit, c(PI = 1), control = list(unknown = TRUE)), "unused argument")
## Control settings can be specified directly. The others are the stored ones
for (method in c("detect_separation", "detect_infinite_estimates")) {
    result <- update(fit, method = method, tolerance = 1e-05)
    direct <- classify(result, c(PI = 1), implementation = "lpSolveAPI")
    expect_equal(direct, classify(result, c(PI = 1), control = list(implementation = "lpSolveAPI")),
                 info = method)
    expect_identical(direct$control$tolerance, 1e-05, info = method)
    expect_equal(classify(result, c(PI = 1), list()), classify(result, c(PI = 1)), info = method)
    expect_equal(classify(result, c(PI = 1), NULL), classify(result, c(PI = 1)), info = method)
    expect_identical(classify(result, c(PI = 1))$control, result$control, info = method)
    expect_error(classify(result, c(PI = 1), unknown = 1), "unused argument", info = method)
}

## Unsupported objects and pre-metadata fits receive clear errors.
expect_error(classify(structure(list(), class = "glm"), 1), "no applicable method")
old <- fit
old$parameterization <- NULL
expect_error(classify(old, c(PI = 1)), "information is required")
old <- fit
old$family <- NULL
expect_error(classify(old, c(PI = 1)), "information is required")

## Named inputs cannot identify duplicated original names; unnamed vectors
## remain unambiguous. Generated names work for unnamed original matrices.
X <- cbind(1, overlap$x)
colnames(X) <- c("x", "x")
duplicate_names <- detectseparation::detect_separation(X, overlap$y, family = binomial())
expect_error(classify(duplicate_names, c(x = 1)), "unique coefficient names")
expect_equal(classify(duplicate_names, c(0, 1))$classification, "finite")
generated <- detectseparation::detect_separation(unname(X), overlap$y, family = binomial())
expect_equal(classify(generated, c(X2 = 1))$classification, "finite")

with_mock_lp <- function(name, value, code, package = "detectseparation") {
    original <- get(name, asNamespace(package))
    utils::assignInNamespace(name, value, ns = package)
    on.exit(utils::assignInNamespace(name, original, ns = package))
    force(code)
}
unexpected <- function(...) stop("unexpected solver call")

## Nonestimable combinations stop before the range calculation.
with_mock_lp(".lp_ranges", unexpected, {
    out <- classify(redundant, c(x = 1))
    expect_equal(out$classification, "aliased")
    expect_null(out$lp)
})

## Zero contrasts initialize neither backend's solver, and no global LP is
## repeated when classifying a nonzero contrast.
with_mock_lp("ROI_solve", unexpected, {
    expect_equal(classify(fit, c(PI = 0))$classification, "finite")
}, package = "ROI")
with_mock_lp("make.lp", unexpected, {
    expect_equal(classify(fit, c(PI = 0),
                          control = list(implementation = "lpSolveAPI"))$classification, "finite")
}, package = "lpSolveAPI")
with_mock_lp("separator_ROI", unexpected, {
    expect_equal(classify(fit, c("(Intercept)" = 1))$coefficients, Inf)
})

## Explicit overrides select a new backend; log-binomial classification
## still uses ROI when the inherited or supplied implementation is lpSolveAPI.
with_mock_lp(".ROI_solver", unexpected, {
    expect_equal(classify(fit, c("(Intercept)" = 1),
                          control = list(implementation = "lpSolveAPI"))$coefficients, Inf)
})
roi_solver <- detectseparation:::.ROI_solver
roi <- new.env(parent = emptyenv())
roi$calls <- 0L
with_mock_lp(".ROI_solver", function(...) {
    roi$calls <- roi$calls + 1L
    roi_solver(...)
}, {
    expect_equal(classify(test_only, c("(Intercept)" = 1),
                          control = list(implementation = "ROI"))$coefficients, Inf)
    expect_equal(roi$calls, 1L)
    expect_equal(classify(log_fit, c(x = 1),
                          control = list(implementation = "lpSolveAPI"))$coefficients, -Inf)
    expect_equal(roi$calls, 2L)
})

## The settings in `control` replace the stored ones, and the other stored
## settings are kept. These bounds isolate that interface behavior.
captured <- new.env(parent = emptyenv())
small_bounds <- function(A, a, control) {
    captured$solver <- control$solver
    captured$tolerance <- control$tolerance
    captured$solver_control <- control$solver_control
    bounds <- matrix(c(0, 5e-8), 1L, 2L, dimnames = list(NULL, c("lower", "upper")))
    list(ranges = bounds, status = matrix(0L, 1L, 2L), scale = 1,
         normalized_ranges = bounds)
}
controlled <- fit
controlled$control$solver_control <- list(stored = 1, replaced = 2)
with_mock_lp(".lp_ranges", small_bounds, {
    expect_equal(classify(controlled, c(PI = 1))$classification, "finite")
    expect_equal(captured$solver_control, list(stored = 1, replaced = 2))
    expect_equal(classify(controlled, c(PI = 1),
                          control = list(tolerance = 1e-8,
                                         solver_control = list(replaced = 3)))$coefficients, Inf)
    expect_equal(captured$solver, controlled$control$solver)
    expect_equal(captured$tolerance, 1e-8)
    expect_equal(captured$solver_control, list(replaced = 3))
    classify(controlled, c(PI = 1), solver_control = list())
    expect_equal(captured$solver_control, list())
    ## The stored `solver_control` is for the stored implementation and solver
    classify(controlled, c(PI = 1), implementation = "lpSolveAPI")
    expect_equal(captured$solver_control, list())
    classify(controlled, c(PI = 1), solver = "lpsolve")
    expect_equal(captured$solver_control, list())
    classify(controlled, c(PI = 1), implementation = "lpSolveAPI",
             solver_control = list(replaced = 3))
    expect_equal(captured$solver_control, list(replaced = 3))
})

## Settings for an ROI solver are not passed on to lpSolveAPI
verbose <- update(fit, solver_control = list(verbose = 0))
expect_equal(classify(verbose, c(PI = 1), implementation = "lpSolveAPI")$coefficients,
             classify(verbose, c(PI = 1))$coefficients)

## The solver "alabama" needs starting values. Zeros are used if none are
## specified. They are not stored, so the solver can change in either direction
if (requireNamespace("ROI.plugin.alabama", quietly = TRUE)) {
    lpsolve <- glm(HG ~ NV + PI + EH, data = endometrial, family = binomial(),
                   method = "detect_separation")
    alabama <- update(lpsolve, solver = "alabama")
    expect_identical(alabama$control$solver_control, list())
    expect_equal(coef(alabama), coef(lpsolve))
    expect_equal(classify(alabama, c(NV = 1))$coefficients, Inf)
    expect_equal(classify(lpsolve, c(NV = 1), solver = "alabama")$coefficients, Inf)
    expect_silent(to_lpsolve <- classify(alabama, c(NV = 1), solver = "lpsolve"))
    expect_equal(to_lpsolve$coefficients, Inf)
    ## Starting values that are specified are stored
    start <- list(start = rep(1, 4))
    expect_identical(update(alabama, solver_control = start)$control$solver_control, start)
}

## A failed bound issues the workhorse warning and remains unresolved, while
## the successful bound and its backend status remain available for inspection.
two <- glm(y ~ x, data = data.frame(y = c(0, 1), x = c(-1, 1)),
           family = binomial(), method = "detect_separation")
partial_lp <- function(A, a, control) {
    detectseparation:::.linear_combination_ranges(A, a, tolerance = control$tolerance,
        make_solver = function(A) function(objective, maximum) {
            if (!maximum) return(list(status = 2L))
            d <- c(0, 1)
            list(status = 0L, solution = d, objective = sum(objective * d))
        })
}
with_mock_lp(".lp_ranges", partial_lp, {
    expect_warning(out <- classify(two, c(x = 1)), "minimum: solver status 2")
    expect_true(is.na(out$coefficients))
    expect_equal(out$classification, "unresolved")
    expect_equal(unname(out$lp$ranges), matrix(c(NA, 1), 1L, 2L))
    expect_equal(unname(out$lp$status), matrix(c(2L, 0L), 1L, 2L))
    expect_true(two$outcome)
})
