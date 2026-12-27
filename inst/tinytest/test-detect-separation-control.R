## test defaults
out0 <- detect_separation_control()

expect_equal(out0$linear_program, "primal")
expect_equal(out0$solver, "lpsolve")
expect_equal(out0$purpose, "find")
expect_equal(out0$tolerance, 1e-07)
expect_equal(out0$implementation, "ROI")
expect_true(out0$classify)
expect_false(detect_separation_control(classify = FALSE)$classify)

## test arguments
out1 <- detect_separation_control(implementation = "lpSolveAPI", linear_program = "dual", solver_control = list(abs = 2), tolerance = 1e-07)

expect_equal(out1$linear_program, "dual")
expect_equal(out1$purpose, "find")
expect_equal(out1$tolerance, 1e-07)
expect_equal(out1$implementation, "lpSolveAPI")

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

for (bad in list(NA, NULL, 0, "FALSE", logical(), c(TRUE, FALSE), matrix(FALSE))) {
    expect_error(detect_separation_control(classify = bad),
                 "classify must be TRUE or FALSE")
}

## Invalid controls are also rejected through glm(), including for overlap
## where the global check would otherwise skip the coefficient-wise calculations.
for (method in c("detect_separation", "detect_infinite_estimates")) {
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     tolerance = NA_real_),
                 "tolerance must be a finite nonnegative number")
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     classify = NA),
                 "classify must be TRUE or FALSE")
}
