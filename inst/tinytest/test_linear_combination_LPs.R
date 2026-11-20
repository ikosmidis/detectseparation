roi <- detectseparation:::linear_combination_ranges_ROI
api <- detectseparation:::linear_combination_ranges_lpSolveAPI
engine <- detectseparation:::.linear_combination_ranges
coefficient_ranges <- detectseparation:::.coefficient_ranges
classify <- detectseparation:::.classify_lp_ranges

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
a <- rbind(sum = c(1, 1, 0), first = c(1, 0, 0), second = c(0, 1, 0),
           positive = c(0, 0, 2), negative = c(0, 0, -3),
           unequal = c(2, 1, 0), zero = c(0, 0, 0))
expected <- cbind(lower = c(0, -1, -1, 0, -3, -1, 0),
                  upper = c(0, 1, 1, 2, 0, 1, 0))
rownames(expected) <- rownames(a)
expected_status <- matrix(0L, nrow(a), 2L, dimnames = dimnames(expected))
expected_scale <- setNames(c(1, 1, 1, 2, 3, 2, 0), rownames(a))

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
    out <- calculate(A, a)
    expect_equal(out$ranges, expected, tolerance = 1e-04, info = backend)
    expect_equal(out$status, expected_status, info = backend)
    expect_equal(out$scale, expected_scale, info = backend)
    classified <- classify(out)
    expect_equal(classified$flags,
                 setNames(c(0, NA, NA, Inf, -Inf, NA, 0), rownames(a)), info = backend)
    expect_equal(classified$classification,
                 setNames(c("finite", "indeterminate", "indeterminate", "positive_infinity",
                            "negative_infinity", "indeterminate", "finite"), rownames(a)),
                 info = backend)

    ## A single contrast is supplied as a one-row matrix.
    single <- calculate(A, matrix(c(2, 1, 0), nrow = 1L))
    expect_equal(single$ranges, matrix(c(-1, 1), 1L, 2L,
                                      dimnames = list(NULL, c("lower", "upper"))),
                 tolerance = 1e-04, info = backend)
    expect_equal(single$scale, 2, info = backend)

    ## Positive scaling preserves the normalized bounds; negative scaling
    ## interchanges the minimum and maximum and reverses their signs.
    positive_objective <- matrix(c(0, 0, 2), nrow = 1L)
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
                     if (multiplier > 0) "positive_infinity" else "negative_infinity",
                     info = backend)
    }

    ## Identity objectives reproduce the coefficient-wise calculation, including labels.
    identity <- diag(ncol(A))
    rownames(identity) <- colnames(A)
    basis <- calculate(A, identity)
    coefficient_result <- coefficient_backends[[backend]](A)
    expect_identical(names(coefficient_result), c("ranges", "status"), info = backend)
    expect_equal(basis[c("ranges", "status")], coefficient_result,
                 tolerance = 1e-04, info = backend)
    expect_equal(calculate(A, NULL)[c("ranges", "status")], coefficient_result,
                 tolerance = 1e-04, info = backend)
    expect_equal(classify(coefficient_result), classify(basis), info = backend)

    ## Zero objectives remain finite when there are no variables, and an empty
    ## set of objectives produces an empty result.
    no_variables <- calculate(matrix(numeric(), 2L, 0L),
                              matrix(numeric(), 2L, 0L))
    expect_equal(no_variables$ranges, matrix(0, 2L, 2L,
                                            dimnames = list(NULL, c("lower", "upper"))),
                 info = backend)
    expect_true(all(no_variables$status == 0L), info = backend)
    expect_equal(no_variables$scale, c(0, 0), info = backend)
    no_objectives <- calculate(A, matrix(numeric(), 0L, 3L))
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
endo_a <- matrix(0, 3L, ncol(X),
                  dimnames = list(c("PI", "adjustment", "absent_slope"), colnames(X)))
endo_a[c("PI", "absent_slope"), "PI"] <- 1
endo_a[c("adjustment", "absent_slope"), "NVabsent:PI"] <- 1
endo_expected <- cbind(lower = c(-1 / 49, -1, 0), upper = c(1, 1 / 49, 0))
rownames(endo_expected) <- rownames(endo_a)
for (calculate in backends) {
    out <- calculate(endo_A, endo_a)
    expect_equal(out$ranges, endo_expected, tolerance = 1e-04)
    expect_true(all(out$status == 0L))
    expect_equal(unname(classify(out)$classification),
                 c("indeterminate", "indeterminate", "finite"))
}

## Zero objectives need no solver setup.
unexpected <- function(...) stop("solver should not be called")
expect_silent(zero <- engine(A, matrix(0, 1L, 3L),
                             tolerance = 1e-04, make_solver = unexpected))
expect_equal(unname(zero$ranges), matrix(0, 1L, 2L))

## Failure of one bound leaves the other bound and zero objectives intact.
partial <- capture_warnings(engine(diag(2), rbind(net = c(2, -3), zero = c(0, 0)),
    make_solver = function(A) function(objective, maximum) {
        if (!maximum) return(list(status = 2L))
        list(status = 0L, solution = c(1, 0), objective = objective[1L])
    }, tolerance = 1e-04))
expect_equal(partial$warnings,
             paste0("Linear combination LP calculations failed for: ",
                    "net (minimum: solver status 2). ",
                    "The affected linear combination classifications are unresolved."))
expect_equal(unname(partial$value$ranges), matrix(c(NA, 0, 2, 0), 2L, 2L))
expect_equal(unname(partial$value$status), matrix(c(2L, 0L, 0L, 0L), 2L, 2L))

## The objective must agree with a^T d, rather than an individual coordinate.
inconsistent <- capture_warnings(engine(diag(2), matrix(c(2, -3), nrow = 1L),
    make_solver = function(A) function(objective, maximum) {
        if (maximum) return(list(status = 0L, solution = c(1, 0), objective = 1))
        list(status = 0L, solution = c(0, 1), objective = -1)
    }, tolerance = 1e-04))
expect_equal(length(inconsistent$warnings), 1L)
expect_true(grepl("linear combination 1 (maximum: solution failed numerical checks)",
                  inconsistent$warnings, fixed = TRUE))
expect_equal(unname(inconsistent$value$ranges), matrix(c(-3, NA), 1L, 2L))
expect_true(all(inconsistent$value$status == 0L))

## Objective dimensions are checked to prevent recycling across coordinates.
for (calculate in backends) {
    expect_error(calculate(A, matrix(c(1, 2), nrow = 1L)), "one column per column of A")
    expect_error(calculate(A, matrix(1, 2L, 4L)), "one column per column of A")
}

## Solver controls cannot override minimization or maximization.
controlled <- api(A, a, solver_control = list(sense = "max", presolve = "rows"))
expect_equal(controlled$ranges, expected, tolerance = 1e-04)
expect_equal(controlled$status, expected_status)
