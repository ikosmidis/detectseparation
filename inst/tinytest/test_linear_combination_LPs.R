## The internal functions have no default tolerance, which comes from the
## control settings, as do the implementation and the solver for the ranges.
## These are the tolerances for the tests in this file.
with_tolerance <- function(f, default) function(..., tolerance = default) f(..., tolerance = tolerance)
lp_ranges <- function(A, a, ...) {
    control <- detectseparation::detect_separation_control(tolerance = 1e-04, ...)
    detectseparation:::.lp_ranges(A, a = a, control = control)
}
roi <- function(A, a, ...) lp_ranges(A, a, implementation = "ROI", ...)
api <- function(A, a, ...) lp_ranges(A, a, implementation = "lpSolveAPI", ...)
coefficient_ranges <- function(A, ...) lp_ranges(A, NULL, ...)
separator <- detectseparation:::separator_ROI
separation_type <- with_tolerance(detectseparation:::separation_type_ROI, 1e-03)
engine <- detectseparation:::.linear_combination_ranges
classify <- with_tolerance(detectseparation:::.classify_lp_ranges, 1e-04)

capture_warnings <- function(code) {
    captured <- new.env(parent = emptyenv())
    captured$messages <- character()
    value <- withCallingHandlers(code, warning = function(w) {
        captured$messages <- c(captured$messages, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, warnings = captured$messages)
}

## A failed coefficient-wise LP must remain unresolved, without erasing other bounds.
partial_result <- capture_warnings(engine(diag(2), a = NULL,
    make_solver = function(A) function(objective, maximum) {
    if (!maximum) return(list(status = 2L))
    list(status = 0L, solution = objective, objective = 1)
}, tolerance = 1e-04))
partial <- partial_result$value
expect_equal(partial_result$warnings,
             paste0("Coefficient-wise LP calculations failed for: ",
                    "coefficient 1 (minimum: solver status 2); ",
                    "coefficient 2 (minimum: solver status 2). ",
                    "The affected coefficient classifications are unresolved."))
expect_true(all(is.na(partial$ranges[, "lower"])))
expect_equal(unname(partial$ranges[, "upper"]), c(1, 1))
expect_equal(unname(partial$status), matrix(c(2L, 2L, 0L, 0L), 2L, 2L))

failed_result <- capture_warnings(engine(diag(2), a = NULL,
    make_solver = function(A) function(...) list(status = 3L), tolerance = 1e-04))
failed <- failed_result$value
expect_equal(length(failed_result$warnings), 1L)
expect_true(grepl("maximum: solver status 3", failed_result$warnings, fixed = TRUE))
expect_true(all(is.na(failed$ranges)))
expect_true(all(failed$status == 3L))

## Optimality status alone does not make an unusable primal solution trustworthy.
invalid_results <- list(
    missing_solution = list(status = 0L, solution = c(NA_real_, 0), objective = NA_real_),
    outside_box = list(status = 0L, solution = c(2, 2), objective = 2),
    violated_cone = list(status = 0L, solution = c(-1, -1), objective = -1),
    inconsistent_objective = list(status = 0L, solution = c(0, 0), objective = 0.5))
for (reason in names(invalid_results)) {
    invalid_result <- capture_warnings(engine(diag(2), a = NULL,
        make_solver = function(A) function(...) invalid_results[[reason]], tolerance = 1e-04))
    invalid <- invalid_result$value
    expect_equal(length(invalid_result$warnings), 1L, info = reason)
    expect_true(grepl("solution failed numerical checks", invalid_result$warnings,
                     fixed = TRUE), info = reason)
    expect_true(all(is.na(invalid$ranges)), info = reason)
    expect_true(all(invalid$status == 0L), info = reason)
}

## A small equality residual is rejected when it exceeds the chosen tolerance.
equality <- matrix(c(1, -1), ncol = 1L)
residual <- function(...) list(status = 0L, solution = 1e-10, objective = 1e-10)
loose <- engine(equality, a = NULL, make_solver = function(A) residual, tolerance = 1e-04)
tight_result <- capture_warnings(engine(equality, a = NULL, make_solver = function(A) residual, tolerance = 1e-12))
tight <- tight_result$value
expect_equal(length(tight_result$warnings), 1L)
expect_true(grepl("solution failed numerical checks", tight_result$warnings, fixed = TRUE))
expect_equal(unname(loose$ranges), matrix(1e-10, 1L, 2L), tolerance = 0)
expect_true(all(is.na(tight$ranges)))
expect_true(all(tight$status == 0L))

## Different failure reasons and bounds are collected into one named warning.
named_A <- diag(3)
colnames(named_A) <- c("a", "b", "c")
mixed <- capture_warnings(engine(named_A, a = NULL,
    make_solver = function(A) function(objective, maximum) {
    if (objective[1L] == 1 && !maximum) return(list(status = 2L))
    if (objective[3L] == 1 && !maximum) return(list(status = NA_integer_))
    if (objective[2L] == 1 && maximum) {
        return(list(status = 0L, solution = 2 * objective, objective = 2))
    }
    d <- if (maximum) objective else numeric(3)
    list(status = 0L, solution = d, objective = as.numeric(maximum))
}, tolerance = 1e-04))
expect_equal(mixed$warnings,
             paste0("Coefficient-wise LP calculations failed for: ",
                    "a (minimum: solver status 2); c (minimum: solver status NA); ",
                    "b (maximum: solution failed numerical checks). ",
                    "The affected coefficient classifications are unresolved."))
expect_equal(unname(mixed$value$ranges), matrix(c(NA, 0, NA, 1, NA, 1), 3L, 2L))
expect_equal(unname(mixed$value$status), matrix(c(2L, 0L, NA, 0L, 0L, 0L), 3L, 2L))

## d_2 = -d_1 and d_3 >= |d_1|. The first two coordinates have both
## signs, but their sum is zero on the cone.
A <- rbind(c(first = 1, second = 1, third = 0),
           c(-1, -1, 0), c(1, 0, 1), c(-1, 0, 1))
contrasts <- list(sum = c(1, 1, 0), first = c(1, 0, 0), second = c(0, 1, 0),
                  positive = c(0, 0, 2), negative = c(0, 0, -3),
                  unequal = c(2, 1, 0), zero = c(0, 0, 0))
expected <- cbind(lower = c(0, -1, -1, 0, -3, -1, 0),
                  upper = c(0, 1, 1, 2, 0, 1, 0))
rownames(expected) <- names(contrasts)
expected_status <- matrix(0L, length(contrasts), 2L, dimnames = dimnames(expected))
expected_scale <- setNames(c(1, 1, 1, 2, 3, 2, 0), names(contrasts))

backends <- list(ROI_lpsolve = function(A, a) roi(A, a), lpSolveAPI = api)
coefficient_backends <- list(ROI_lpsolve = function(A) coefficient_ranges(A),
                    lpSolveAPI = function(A) coefficient_ranges(A, implementation = "lpSolveAPI"))
for (solver in c("glpk", "ecos")) {
    if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
        backends[[paste0("ROI_", solver)]] <- local({
            selected_solver <- solver
            function(A, a) roi(A, a, solver = selected_solver)
        })
        coefficient_backends[[paste0("ROI_", solver)]] <- local({
            selected_solver <- solver
            function(A) coefficient_ranges(A, solver = selected_solver)
        })
    }
}

for (backend in names(backends)) {
    calculate <- backends[[backend]]
    out <- lapply(contrasts, function(a) calculate(A, a))
    expect_equal(do.call(rbind, lapply(out, function(x) drop(x$ranges))),
                 expected, tolerance = 1e-04, info = backend)
    expect_equal(do.call(rbind, lapply(out, function(x) drop(x$status))),
                 expected_status, info = backend)
    expect_equal(vapply(out, function(x) x$scale, numeric(1L)), expected_scale, info = backend)
    classified <- lapply(out, classify)
    expect_equal(vapply(classified, function(x) x$flags, numeric(1L)),
                 setNames(c(0, NA, NA, Inf, -Inf, NA, 0), names(contrasts)), info = backend)
    expect_equal(vapply(classified, function(x) x$classification, character(1L)),
                 setNames(c("finite", "indeterminate", "indeterminate", "positive infinity",
                            "negative infinity", "indeterminate", "finite"), names(contrasts)),
                 info = backend)

    ## A contrast vector produces one row; its names refer to coefficients.
    single <- calculate(A, c(2, 1, 0))
    expect_equal(single$ranges, matrix(c(-1, 1), 1L, 2L,
                                      dimnames = list(NULL, c("lower", "upper"))),
                 tolerance = 1e-04, info = backend)
    expect_equal(single$scale, 2, info = backend)
    expect_equal(calculate(A, setNames(c(2, 1, 0), colnames(A))), single, info = backend)

    ## Positive scaling preserves the normalized bounds; negative scaling
    ## interchanges the minimum and maximum and reverses their signs.
    positive_objective <- c(0, 0, 2)
    original <- calculate(A, positive_objective)
    for (multiplier in c(1e-12, 1e12, -3)) {
        scaled <- calculate(A, multiplier * positive_objective)
        target <- if (multiplier > 0) c(0, 2) else c(2, 0)
        expect_equal(unname(drop(scaled$ranges)) / abs(multiplier),
                     target * sign(multiplier), tolerance = 1e-04, info = backend)
        expect_equal(scaled$scale, 2 * abs(multiplier), tolerance = 0, info = backend)
        normalized <- if (multiplier > 0) original$ranges / original$scale else
            matrix(c(-1, 0), 1L, 2L, dimnames = dimnames(original$ranges))
        expect_equal(scaled$ranges / scaled$scale, normalized,
                     tolerance = 1e-04, info = backend)
        expect_equal(unname(classify(scaled)$flags),
                     if (multiplier > 0) Inf else -Inf, info = backend)
        expect_equal(unname(classify(scaled)$classification),
                     if (multiplier > 0) "positive infinity" else "negative infinity",
                     info = backend)
    }

    ## Separate standard basis vectors reproduce the coefficient-wise calculation.
    basis <- lapply(seq_len(ncol(A)), function(j) {
        a <- numeric(ncol(A))
        a[j] <- 1
        calculate(A, a)
    })
    names(basis) <- colnames(A)
    basis <- list(ranges = do.call(rbind, lapply(basis, function(x) drop(x$ranges))),
                  status = do.call(rbind, lapply(basis, function(x) drop(x$status))),
                  scale = vapply(basis, function(x) x$scale, numeric(1L)),
                  normalized_ranges = do.call(rbind, lapply(basis, function(x) drop(x$normalized_ranges))),
                  violations = do.call(rbind, lapply(basis, function(x) drop(x$violations))))
    coefficient_result <- coefficient_backends[[backend]](A)
    expect_identical(names(coefficient_result), c("ranges", "status", "scale", "normalized_ranges",
                                                     "violations"),
                     info = backend)
    expect_equal(basis, coefficient_result,
                 tolerance = 1e-04, info = backend)
    expect_equal(calculate(A, NULL), coefficient_result,
                 tolerance = 1e-04, info = backend)
    expect_equal(classify(coefficient_result), classify(basis), info = backend)

    ## An empty vector is the zero contrast when there are no variables.
    no_variables <- calculate(matrix(numeric(), 2L, 0L), numeric())
    expect_equal(no_variables$ranges, matrix(0, 1L, 2L,
                                            dimnames = list(NULL, c("lower", "upper"))),
                 info = backend)
    expect_true(all(no_variables$status == 0L), info = backend)
    expect_equal(no_variables$scale, 0, info = backend)
    expect_equal(unname(classify(no_variables)$flags), 0, info = backend)
    no_objectives <- calculate(matrix(numeric(), 2L, 0L), NULL)
    expect_equal(dim(no_objectives$ranges), c(0L, 2L), info = backend)
    expect_equal(dim(no_objectives$status), c(0L, 2L), info = backend)
    expect_equal(no_objectives$scale, numeric(), info = backend)
}

## The endometrial PI slope without neovascularization is a finite sum of
## two indeterminate coefficients when presence is the reference category.
data("endometrial", package = "detectseparation")
d <- transform(endometrial, NV = factor(NV, levels = c(1, 0),
                                        labels = c("present", "absent")))
X <- model.matrix(~ NV * PI + EH, d)
endo_A <- detectseparation:::binomial_cone_constraints(X, d$HG)
endo_a <- endo_adjustment <- setNames(numeric(ncol(X)), colnames(X))
endo_a["PI"] <- 1
endo_adjustment["NVabsent:PI"] <- 1
endo_contrasts <- list(PI = endo_a, adjustment = endo_adjustment,
                       absent_slope = endo_a + endo_adjustment)
## The largest absolute entries of the PI and NVabsent:PI columns are 49 and
## 48, so the directions satisfy |d_PI| <= 1 / 49 and |d_NVabsent:PI| <= 1 / 48.
## On the cone d_NVabsent:PI = -d_PI, so both ranges are [-1 / 49, 1 / 49].
endo_expected <- cbind(lower = c(-1 / 49, -1 / 49, 0), upper = c(1 / 49, 1 / 49, 0))
rownames(endo_expected) <- names(endo_contrasts)
endo_scale <- setNames(c(1 / 49, 1 / 48, 1 / 48), names(endo_contrasts))
for (calculate in backends) {
    out <- lapply(endo_contrasts, function(a) calculate(endo_A, a))
    expect_equal(do.call(rbind, lapply(out, function(x) drop(x$ranges))),
                 endo_expected, tolerance = 1e-04)
    expect_equal(vapply(out, function(x) x$scale, numeric(1L)), endo_scale)
    expect_true(all(vapply(out, function(x) all(x$status == 0L), logical(1L))))
    expect_equal(unname(vapply(out, function(x) classify(x)$classification, character(1L))),
                 c("indeterminate", "indeterminate", "finite"))
}

## Zero objectives need no solver setup.
unexpected <- function(...) stop("solver should not be called")
expect_silent(zero <- engine(A, numeric(3),
                             tolerance = 1e-04, make_solver = unexpected))
expect_equal(unname(zero$ranges), matrix(0, 1L, 2L))

## Failure of one bound leaves the other bound intact.
partial <- capture_warnings(engine(diag(2), c(2, -3),
    make_solver = function(A) function(objective, maximum) {
        if (!maximum) return(list(status = 2L))
        list(status = 0L, solution = c(1, 0), objective = objective[1L])
    }, tolerance = 1e-04))
expect_equal(partial$warnings,
             paste0("Linear combination LP calculations failed for: ",
                    "linear combination (minimum: solver status 2). ",
                    "The linear combination classification is unresolved."))
expect_equal(unname(partial$value$ranges), matrix(c(NA, 2), 1L, 2L))
expect_equal(unname(partial$value$status), matrix(c(2L, 0L), 1L, 2L))
expect_equal(unname(classify(partial$value)$classification), "unresolved")

## The objective must agree with a^T d, rather than an individual coordinate.
inconsistent <- capture_warnings(engine(diag(2), c(2, -3),
    make_solver = function(A) function(objective, maximum) {
        if (maximum) return(list(status = 0L, solution = c(1, 0), objective = 1))
        list(status = 0L, solution = c(0, 1), objective = -1)
    }, tolerance = 1e-04))
expect_equal(length(inconsistent$warnings), 1L)
expect_true(grepl("linear combination (maximum: solution failed numerical checks)",
                  inconsistent$warnings, fixed = TRUE))
expect_equal(unname(inconsistent$value$ranges), matrix(c(-3, NA), 1L, 2L))
expect_true(all(inconsistent$value$status == 0L))

## Only vectors with one entry per coefficient are accepted.
for (calculate in backends) {
    expect_error(calculate(A, c(1, 2)), "a must be a vector with one entry per column of A")
    expect_error(calculate(A, numeric()), "a must be a vector with one entry per column of A")
    expect_error(calculate(A, matrix(c(1, 2, 3), nrow = 1L)),
                 "a must be a vector with one entry per column of A")
    expect_error(calculate(A, diag(3)), "a must be a vector with one entry per column of A")
}

## Solver controls cannot override minimization or maximization.
controlled <- api(A, contrasts$unequal, solver_control = list(sense = "max", presolve = "rows"))
expect_equal(unname(controlled$ranges), matrix(c(-1, 1), 1L, 2L), tolerance = 1e-04)
expect_true(all(controlled$status == 0L))

## Reuse one solver setup across two solves per nonzero objective.
for (a in list(NULL, c(2, 3))) {
    calls <- new.env(parent = emptyenv())
    calls$setup <- calls$solve <- 0L
    engine(diag(2), a, tolerance = 1e-04, make_solver = function(A) {
        calls$setup <- calls$setup + 1L
        function(objective, maximum) {
            calls$solve <- calls$solve + 1L
            d <- rep.int(as.numeric(maximum), ncol(A))
            list(status = 0L, solution = d, objective = sum(objective * d))
        }
    })
    expect_equal(calls$setup, 1L)
    expect_equal(calls$solve, if (is.null(a)) 4L else 2L)
}

## With the default solver and no solver_control, lpSolve is called directly,
## with the same results as through ROI
set.seed(20)
for (i in 1:10) {
    A <- cbind(1, matrix(rnorm(60), 20), rbinom(20, 1, 0.2))
    A <- A * sign(drop(A %*% c(0, 1, 0.5, 0, 2)))
    colnames(A) <- paste0("b", 1:5)
    for (a in list(NULL, c(1, -1, 0, 0, 2))) {
        direct <- roi(A, a)
        ## verbose = 0 is the default in ROI.plugin.lpsolve
        through_roi <- roi(A, a, solver_control = list(verbose = 0))
        for (component in c("ranges", "normalized_ranges", "scale")) {
            expect_equal(direct[[component]], through_roi[[component]], info = component)
        }
        expect_true(all(direct$status == 0) && all(through_roi$status == 0))
    }
    ## The direction for the check for separation, from which the decision is
    ## made elsewhere. All margins are nonnegative if y is one
    for (y in list(rep(1, 20), rbinom(20, 1, 0.5))) {
        direct <- separator(A, y)
        through_roi <- separator(A, y, solver_control = list(verbose = 0))
        expect_equal(direct$status, through_roi$status)
        expect_true(is.na(direct$outcome) && is.na(through_roi$outcome))
        expect_equal(sum((2 * y - 1) * A %*% direct$beta), sum((2 * y - 1) * A %*% through_roi$beta))
        expect_identical(names(direct$beta), colnames(A))
        if (all(y == 1)) expect_true(sum(A %*% direct$beta) > 1e-03)
    }
    ## The type of separation, with columns scaled by their largest absolute entry
    X <- sweep(A, 2, apply(abs(A), 2, max), "/")
    direct <- separation_type(X, rep(1, 20))
    expect_true(direct$outcome)
    expect_equal(direct, separation_type(X, rep(1, 20), solver_control = list(verbose = 0)))
}
X <- cbind(1, c(-1, 0, 0, 1))
for (solver in c("lpsolve", "glpk", "ecos")) {
    if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
        expect_false(separation_type(X, c(0, 0, 1, 1), solver = solver)$outcome, info = solver)
        expect_true(separation_type(X, c(0, 1, 1, 1), solver = solver)$outcome, info = solver)
    }
}
