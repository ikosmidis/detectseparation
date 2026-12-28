## test defaults
out0 <- detect_separation_control()

expect_equal(out0$solver, "lpsolve")
expect_equal(out0$tolerance, 1e-07)
expect_equal(out0$implementation, "ROI")
expect_true(out0$classify)
expect_false(detect_separation_control(classify = FALSE)$classify)

## `implementation = "lpSolveAPI"`, `linear_program` and `purpose` are
## deprecated. `linear_program` is not in the list, and `purpose` is only if
## it is specified
expect_warning(api <- detect_separation_control(implementation = "lpSolveAPI"),
               "`implementation = \"lpSolveAPI\"` is deprecated", fixed = TRUE)
expect_identical(api, replace(out0, "implementation", "lpSolveAPI"))
expect_warning(dual <- detect_separation_control(linear_program = "dual"),
               "`linear_program` is deprecated")
expect_identical(dual, out0)
expect_warning(test <- detect_separation_control(purpose = "test"), "`purpose` is deprecated")
expect_identical(test, c(out0, list(purpose = "test")))

## A solver other than the default needs its ROI plugin
if (requireNamespace("ROI.plugin.alabama", quietly = TRUE)) {
    expect_equal(detect_separation_control(solver = "alabama")$solver, "alabama")
}

## A missing ROI plugin is an error naming the package to install.
expect_error(detect_separation_control(solver = "notasolver"),
             "Package 'ROI.plugin.notasolver' must be installed to use solver 'notasolver'",
             fixed = TRUE)
for (method in c("detect_separation", "detect_infinite_estimates")) {
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     solver = "notasolver"),
                 "Package 'ROI.plugin.notasolver' must be installed", fixed = TRUE)
}

## Tolerance is validated at the public control interface.
for (bad in list(NA_real_, NaN, -1, Inf, -Inf, numeric(), c(1, 2),
                 NULL, "0", TRUE, 1i, list(0))) {
    expect_error(detect_separation_control(tolerance = bad),
                 "tolerance must be a finite nonnegative number")
}
for (value in list(0, 1L, 1e-12)) {
    expect_equal(detect_separation_control(tolerance = value)$tolerance, value)
}

## So are the settings that are either TRUE or FALSE.
for (bad in list(NA, NULL, 0, "FALSE", logical(), c(TRUE, FALSE))) {
    expect_error(detect_separation_control(classify = bad),
                 "classify must be TRUE or FALSE")
    expect_error(detect_separation_control(separation_type = bad),
                 "separation_type must be TRUE or FALSE")
}
expect_false(out0$separation_type)
expect_true(detect_separation_control(separation_type = TRUE)$separation_type)

## Invalid controls are also rejected through glm(), including for overlap
## where the global check would otherwise skip the coefficient-wise calculations.
for (method in c("detect_separation", "detect_infinite_estimates")) {
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     tolerance = NA_real_),
                 "tolerance must be a finite nonnegative number")
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     classify = NA),
                 "classify must be TRUE or FALSE")
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     separation_type = "yes"),
                 "separation_type must be TRUE or FALSE")
}
