## The defaults
expect_identical(detect_separation_control(),
                 list(solver = "lpsolve", solver_control = list(), tolerance = 1e-07,
                      separation_type = FALSE, classify = TRUE))

## A missing ROI plugin is an error naming the package to install.
expect_error(detect_separation_control(solver = "notasolver"),
             "Package 'ROI.plugin.notasolver' must be installed to use solver 'notasolver'",
             fixed = TRUE)

## Tolerance is validated at the public control interface.
for (bad in list(NA_real_, NaN, -1, Inf, -Inf, numeric(), c(1, 2),
                 NULL, "0", TRUE, 1i, list(0))) {
    expect_error(detect_separation_control(tolerance = bad),
                 "tolerance must be a finite nonnegative number")
}
## Zero is allowed
expect_identical(detect_separation_control(tolerance = 0)$tolerance, 0)

## So are the settings that are either TRUE or FALSE.
for (bad in list(NA, NULL, 0, "FALSE", logical(), c(TRUE, FALSE))) {
    expect_error(detect_separation_control(classify = bad),
                 "classify must be TRUE or FALSE")
    expect_error(detect_separation_control(separation_type = bad),
                 "separation_type must be TRUE or FALSE")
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
    expect_error(glm(c(0, 1) ~ 1, family = binomial(), method = method,
                     separation_type = "yes"),
                 "separation_type must be TRUE or FALSE")
}
