data("silvapulle1981", package = "detectseparation")

m_inf_log <- glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
                 method = "detect_infinite_estimates")
m_inf_logit <- glm(y ~ ghqs, data = silvapulle1981, family = binomial("logit"),
                   method = "detect_infinite_estimates")

expect_equal(unname(coef(m_inf_log)), c(0, 0))
expect_equal(unname(coef(m_inf_logit)), c(-Inf, Inf))

## Empty model
expect_warning(mempty <- update(m_inf_log, y ~ -1),
               pattern = "log-binomial model without an intercept")
expect_null(coef(mempty))
expect_false(mempty$outcome)
expect_null(mempty$classification)

## Coefficient classifications through both public methods.
missed <- data.frame(y = c(0, 1, 1, 1, 1),
                     x1 = c(0, 0, 1, 0, -1),
                     x2 = c(0, 0, 0, 1, -1),
                     x3 = c(0, 0, 0, 0, 1))
two <- data.frame(y = c(0, 1), x = c(-1, 1))
overlap <- data.frame(y = c(0, 1, 0, 1), x = c(-1, 0, 1, 2))
for (method in c("detect_infinite_estimates", "detect_separation")) {
    fit <- glm(y ~ ., data = missed, family = binomial(),
               method = method)
    expect_equal(unname(coef(fit)), c(0, Inf, Inf, Inf))
    expect_equal(unname(fit$classification),
                 c("finite", rep("positive infinity", 3)))
    expect_equal(names(fit$classification), names(coef(fit)))
    expect_true(fit$outcome)
    expect_true(all(fit$coordinate_lp$status == 0L))

    negative <- missed
    negative$y <- 1 - negative$y
    fit_negative <- glm(y ~ ., data = negative, family = binomial(),
                        method = method)
    expect_equal(unname(coef(fit_negative)), c(0, -Inf, -Inf, -Inf))
    expect_equal(unname(fit_negative$classification),
                 c("finite", rep("negative infinity", 3)))

    fit_two <- glm(y ~ x, data = two, family = binomial(),
                   method = method)
    expect_equal(coef(fit_two), c("(Intercept)" = NA_real_, x = Inf))
    expect_equal(unname(fit_two$classification), c("indeterminate", "positive infinity"))
    expect_true(fit_two$outcome)

    fit_overlap <- glm(y ~ x, data = overlap, family = binomial(),
                       method = method)
    expect_equal(unname(coef(fit_overlap)), c(0, 0))
    expect_equal(unname(fit_overlap$classification), c("finite", "finite"))
    expect_false(fit_overlap$outcome)
    expect_null(fit_overlap$coordinate_lp)

    fit_alias <- glm(y ~ x1 + I(2 * x1) + x2 + x3, data = missed,
                     family = binomial(), method = method)
    expect_equal(unname(coef(fit_alias)), c(0, Inf, NA_real_, Inf, Inf))
    expect_equal(unname(fit_alias$classification),
                 c("finite", "positive infinity", "aliased",
                   "positive infinity", "positive infinity"))
}

## Same directional classification for the other supported full-support links.
for (link in c("probit", "cloglog", "cauchit")) {
    fit_link <- glm(y ~ x, data = two, family = binomial(link),
                    method = "detect_infinite_estimates")
    expect_equal(coef(fit_link), c("(Intercept)" = NA_real_, x = Inf))
    expect_equal(unname(fit_link$classification), c("indeterminate", "positive infinity"))
}

## Effective weights, grouped responses, and offsets preserve the cone signs.
mixed <- data.frame(success = c(1, 1, 1, 1), failure = c(1, 0, 0, 0),
                    x1 = c(0, 1, 0, -1), x2 = c(0, 0, 1, -1), x3 = c(0, 0, 0, 1),
                    off = c(2, -3, 4, -5))
fit_grouped <- glm(cbind(success, failure) ~ x1 + x2 + x3,
                   data = mixed, family = binomial(), method = "detect_infinite_estimates")
fit_fractional <- glm(success / (success + failure) ~ x1 + x2 + x3,
                      weights = success + failure, data = mixed, family = binomial(),
                      method = "detect_infinite_estimates")
expect_equal(unname(coef(fit_grouped)), c(0, Inf, Inf, Inf))
expect_equal(coef(fit_fractional), coef(fit_grouped))
expect_equal(fit_fractional$classification, fit_grouped$classification)
fit_offset <- detect_infinite_estimates(x = model.matrix(~ x1 + x2 + x3, mixed),
                                        y = mixed$success / (mixed$success + mixed$failure),
                                        weights = mixed$success + mixed$failure, offset = mixed$off,
                                        family = binomial())
expect_equal(coef(fit_offset), coef(fit_grouped))
expect_equal(fit_offset$classification, fit_grouped$classification)

## Distinguish the log-binomial likelihood cone from geometric separation.
log_data <- data.frame(y = c(1, 0), x = c(0, 1))
log_inf <- glm(y ~ x, data = log_data, family = binomial("log"),
                method = "detect_infinite_estimates")
log_sep <- suppressMessages(update(log_inf, method = "detect_separation"))
expect_equal(coef(log_inf), c("(Intercept)" = 0, x = -Inf))
expect_equal(unname(log_inf$classification), c("finite", "negative infinity"))
expect_true(log_inf$outcome)
expect_equal(coef(log_sep), coef(log_inf))
expect_equal(log_sep$classification, log_inf$classification)
expect_equal(log_sep$coordinate_lp, log_inf$coordinate_lp)

log_flat <- data.frame(y = c(1, 0, 1), x = c(-1, 0, 1))
flat <- glm(y ~ x, data = log_flat, family = binomial("log"),
             method = "detect_infinite_estimates")
expect_equal(unname(coef(flat)), c(0, 0))
expect_equal(unname(flat$classification), c("finite", "finite"))
expect_false(flat$outcome)
expect_null(flat$coordinate_lp)

log_all_failure <- glm(y ~ x, data = transform(two, y = 0), family = binomial("log"),
                        method = "detect_infinite_estimates")
expect_equal(unname(coef(log_all_failure)), c(-Inf, NA_real_))
expect_equal(unname(log_all_failure$classification), c("negative infinity", "indeterminate"))

## Optional solvers agree on classifications despite selecting different directions.
for (solver in c("glpk", "ecos")) {
    if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
        fit_solver <- glm(y ~ ., data = missed, family = binomial(),
                          method = "detect_infinite_estimates", solver = solver)
        expect_equal(unname(coef(fit_solver)), c(0, Inf, Inf, Inf))
        expect_equal(unname(fit_solver$classification), c("finite", rep("positive infinity", 3)))
        log_solver <- update(log_inf, solver = solver)
        expect_equal(coef(log_solver), coef(log_inf))
        expect_equal(log_solver$classification, log_inf$classification)
        expect_true(log_solver$outcome)
    }
}

## An interior-point solver does not return exact zeros. With `tolerance = 0`,
## the finiteness check for log-binomial models is then unresolved, and so
## are the classifications
if (requireNamespace("ROI.plugin.ecos", quietly = TRUE)) {
    expect_false(update(flat, solver = "ecos")$outcome)
    decision <- detectseparation:::dielb_ROI(model.matrix(y ~ x, log_flat), log_flat$y,
                                             solver = "ecos", tolerance = 0)
    expect_identical(decision$outcome, NA)
    expect_equal(decision$status, 0L)
    expect_warning(exact <- update(flat, solver = "ecos", tolerance = 0),
                   "failed numerical checks")
    expect_identical(exact$outcome, NA)
    expect_equal(unname(exact$classification), c("unresolved", "unresolved"))
}

## Restore namespace bindings even if an expectation or a fit raises an error.
with_mock_lp <- function(name, value, code) {
    original <- get(name, asNamespace("detectseparation"))
    utils::assignInNamespace(name, value, ns = "detectseparation")
    on.exit(utils::assignInNamespace(name, original, ns = "detectseparation"))
    force(code)
}

## The opt-out keeps the global LP and supports later classification.
for (method in c("detect_infinite_estimates", "detect_separation")) {
    fit_default <- glm(y ~ x, data = two, family = binomial(), method = method)
    detection <- update(fit_default, classify = FALSE)
    expect_true(detection$outcome)
    expect_true(detection$converged)
    expect_identical(detection$lp_status, fit_default$lp_status)
    expect_null(coef(detection))
    expect_null(detection$classification)
    expect_null(detection$coordinate_lp)
    expect_equal(classify_linear_combination(detection, c(x = 1))$coefficients, Inf)
    finite_detection <- glm(y ~ x, data = overlap, family = binomial(),
                            method = method, classify = FALSE)
    expect_false(finite_detection$outcome)
    expect_null(coef(finite_detection))
    expect_null(finite_detection$classification)
}

## Log-binomial models without the classification: detect_separation() reports
## the geometric separation, and detect_infinite_estimates() the infinite
## estimates.
geometric <- suppressMessages(update(m_inf_log, method = "detect_separation",
                                     classify = FALSE, separation_type = TRUE))
expect_true(geometric$outcome)
expect_false(geometric$complete)
expect_null(coef(geometric))
expect_false(update(m_inf_log, classify = FALSE)$outcome)
likelihood <- update(log_inf, classify = FALSE)
expect_true(likelihood$outcome)
expect_null(coef(likelihood))
expect_null(likelihood$classification)
expect_null(likelihood$coordinate_lp)

## A coefficient-wise LP warning leaves successful classifications and separation intact.
partial_lp <- function(A, ...) {
    detectseparation:::.linear_combination_ranges(A, a = NULL,
        make_solver = function(A) function(objective, maximum) {
        if (objective[1L] == 1 && !maximum) return(list(status = 2L))
        d <- numeric(ncol(A))
        if (objective[2L] == 1 && maximum) d[2L] <- 1
        list(status = 0L, solution = d, objective = sum(objective * d))
    }, tolerance = 1e-04)
}
with_mock_lp(".lp_ranges", partial_lp, {
    for (method in c("detect_infinite_estimates", "detect_separation")) {
        expect_warning(partial_fit <- glm(y ~ x, data = two, family = binomial(),
                                         method = method),
                       pattern = "minimum: solver status 2")
        expect_equal(unname(coef(partial_fit)), c(NA_real_, Inf))
        expect_equal(unname(partial_fit$classification), c("unresolved", "positive infinity"))
        expect_true(partial_fit$outcome)
        expect_equal(partial_fit$coordinate_lp$status[1, "lower"], 2L)
    }
})

## A failed global LP can be resolved by coefficient-wise LP evidence, not by its status.
failed_global <- function(...) {
    list(outcome = NA, status = 1L, sum_of_margins = NA_real_, violation = NA_real_)
}
with_mock_lp("separator_ROI", failed_global, {
    for (method in c("detect_infinite_estimates", "detect_separation")) {
        detection <- glm(y ~ x, data = two, family = binomial(), method = method,
                         classify = FALSE)
        expect_identical(detection$outcome, NA)
        expect_false(detection$converged)
        expect_identical(detection$lp_status, 1L)
        expect_null(detection$classification)
    }
})
upper_bounds_only <- function(A, ...) {
    detectseparation:::.linear_combination_ranges(A, a = NULL,
        make_solver = function(A) function(objective, maximum) {
        if (!maximum) return(list(status = 2L))
        d <- numeric(ncol(A))
        if (objective[2L] == 1) d[2L] <- 1
        list(status = 0L, solution = d, objective = sum(objective * d))
    }, tolerance = 1e-04)
}
## The results below are the same if the global LP succeeds, and `lp_status`
## shows that it failed.
with_mock_lp("separator_ROI", failed_global, {
    recovered <- glm(y ~ x, data = two, family = binomial(), method = "detect_infinite_estimates")
    expect_identical(recovered$lp_status, 1L)
    expect_true(recovered$outcome)
    expect_equal(unname(recovered$classification), c("indeterminate", "positive infinity"))
    recovered_overlap <- glm(y ~ x, data = overlap, family = binomial(),
                             method = "detect_infinite_estimates")
    expect_identical(recovered_overlap$lp_status, 1L)
    expect_false(recovered_overlap$outcome)
    expect_equal(unname(coef(recovered_overlap)), c(0, 0))
    ## An overflowing bound in coefficient units still supplies LP evidence.
    expect_silent(recovered_tiny <- detect_infinite_estimates(cbind(x = two$x * 1e-309), two$y,
                                                               family = binomial()))
    expect_identical(recovered_tiny$lp_status, 1L)
    expect_true(recovered_tiny$outcome)
    expect_equal(coef(recovered_tiny), c(x = Inf))
    ## One usable nonzero bound can establish separation even when neither
    ## coefficient has two usable bounds for a coefficient classification.
    with_mock_lp(".lp_ranges", upper_bounds_only, {
        expect_warning(partial_recovery <- glm(y ~ x, data = two, family = binomial(),
                                              method = "detect_infinite_estimates"),
                       pattern = "minimum: solver status 2")
        expect_true(partial_recovery$outcome)
        expect_true(all(is.na(coef(partial_recovery))))
        expect_equal(unname(partial_recovery$classification), c("unresolved", "unresolved"))
    })
})
failed_coefficient_lps <- function(A, ...) {
    detectseparation:::.linear_combination_ranges(A, a = NULL,
        make_solver = function(A) function(...) list(status = 2L), tolerance = 1e-04)
}
with_mock_lp("separator_ROI", failed_global, {
    with_mock_lp(".lp_ranges", failed_coefficient_lps, {
        expect_warning(failed_fit <- glm(y ~ x, data = two, family = binomial(),
                                        method = "detect_infinite_estimates"),
                       pattern = "affected coefficient classifications are unresolved")
        expect_true(is.na(failed_fit$outcome))
        expect_true(all(is.na(coef(failed_fit))))
        expect_equal(unname(failed_fit$classification), c("unresolved", "unresolved"))
    })
})
unusable_coefficient_lps <- function(A, ...) {
    detectseparation:::.linear_combination_ranges(A, a = NULL,
        make_solver = function(A) function(...) {
        list(status = 0L, solution = rep(NA_real_, ncol(A)), objective = NA_real_)
    }, tolerance = 1e-04)
}
with_mock_lp(".lp_ranges", unusable_coefficient_lps, {
    expect_warning(unusable_fit <- glm(y ~ x, data = two, family = binomial(),
                                      method = "detect_infinite_estimates"),
                   pattern = "solution failed numerical checks")
    expect_true(unusable_fit$outcome)
    expect_true(all(is.na(coef(unusable_fit))))
    expect_equal(unname(unusable_fit$classification), c("unresolved", "unresolved"))
})

## The decision on separation is NA if the solver fails, or if its solution is
## not usable or violates the constraints. `two` is separated along c(0, 1).
solver_results <- list(failed = list(status = 2L),
                       unusable = list(status = 0L, solution = c(NA_real_, 1)),
                       outside_bounds = list(status = 0L, solution = c(0, 2)),
                       negative_margins = list(status = 0L, solution = c(0, -1)))
for (case in names(solver_results)) {
    result <- solver_results[[case]]
    with_mock_lp(".ROI_solver", function(...) function(...) result, {
        decision <- detectseparation:::separator_ROI(model.matrix(y ~ x, two), two$y,
                                                     tolerance = 1e-07)
        expect_identical(decision$outcome, NA, info = case)
        expect_identical(decision$status, result$status, info = case)
        usable <- !(case %in% c("failed", "unusable"))
        expect_identical(is.na(decision$sum_of_margins), !usable, info = case)
        expect_identical(isTRUE(decision$violation > 1e-07), usable, info = case)
    })
}

## So is the type of separation, which is from the minimum margin along the
## direction, and not from the value that the solver returns for it. That
## value is twice the last element of the solution here.
type_results <- list(failed = list(status = 2L),
                     unusable = list(status = 0L, solution = c(NA_real_, 1, 0.5)),
                     outside_bounds = list(status = 0L, solution = c(0, 2, 0.5)),
                     negative_margins = list(status = 0L, solution = c(0, -1, 0.5)),
                     overstated = list(status = 0L, solution = c(1, 1, 0.5)),
                     understated = list(status = 0L, solution = c(0, 1, 0)))
expected_outcome <- c(failed = NA, unusable = NA, outside_bounds = NA, negative_margins = NA,
                      overstated = FALSE, understated = TRUE)
expected_margin <- c(failed = NA, unusable = NA, outside_bounds = 2, negative_margins = -1,
                     overstated = 0, understated = 1)
for (case in names(type_results)) {
    result <- type_results[[case]]
    with_mock_lp(".ROI_solver", function(...) function(...) result, {
        type <- detectseparation:::separation_type_ROI(model.matrix(y ~ x, two), two$y,
                                                       tolerance = 1e-07)
        expect_identical(names(type), c("outcome", "minimum_margin", "violation"), info = case)
        expect_identical(type$outcome, expected_outcome[[case]], info = case)
        expect_equal(type$minimum_margin, expected_margin[[case]], info = case)
    })
}

## An unresolved type of separation is a warning, and is reported as unresolved
unresolved_type <- function(...) list(outcome = NA, minimum_margin = NA_real_, violation = NA_real_)
with_mock_lp("separation_type_ROI", unresolved_type, {
    expect_warning(typed <- glm(y ~ x, data = two, family = binomial(),
                                method = "detect_separation", separation_type = TRUE),
                   "The type of separation is unresolved")
    expect_true(typed$outcome)
    expect_identical(typed$complete, NA)
    expect_stdout(print(typed), "type unresolved")
})

## A status that is neither optimal nor unbounded leaves the finiteness check
## for log-binomial models unresolved, whether the estimates are infinite or
## not. The solver "ecos" stops with such a status after one iteration
if (requireNamespace("ROI.plugin.ecos", quietly = TRUE)) {
    stopped_early <- list(infinite = log_data, finite = log_flat)
    for (case in names(stopped_early)) {
        data <- stopped_early[[case]]
        decision <- detectseparation:::dielb_ROI(model.matrix(y ~ x, data), data$y,
                                                 solver = "ecos", tolerance = 1e-07,
                                                 solver_control = list(maxit = 1L))
        expect_identical(decision$outcome, NA, info = case)
        expect_equal(decision$status, 1L, info = case)
    }
}
