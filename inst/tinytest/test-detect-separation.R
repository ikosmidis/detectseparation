## endometrial data from Heinze \& Schemper (2002) (see ?endometrial)
data("endometrial", package = "detectseparation")
endometrial_separation <- glm(HG ~ I(-NV) + PI + EH, data = endometrial,
                              family = binomial("cloglog"),
                              method = "detect_separation")

## The lizards example from ?brglm::brglm
data("lizards", package = "detectseparation")
lizards_separation <- glm(cbind(grahami, opalinus) ~ height + diameter +
                              light + time, family = binomial(logit), data = lizards,
                          method = "detect_separation")

## Check that the coefficients are as expected
expect_equal(coef(endometrial_separation), c(0L, -Inf, 0L, 0L), check.attributes = FALSE)
expect_equal(coef(lizards_separation), rep(0L, 6), check.attributes = FALSE)

## test output
expect_stdout(print(endometrial_separation), "^Solver: lpsolve")
expect_stdout(print(endometrial_separation), "0: finite value, Inf: infinity, -Inf: -infinity")
expect_stdout(print(endometrial_separation), "Separation: TRUE")
expect_stdout(print(lizards_separation), "^Solver: lpsolve")
expect_stdout(print(lizards_separation), "0: finite value, Inf: infinity, -Inf: -infinity")
## Without the classification, the output ends with the decision
expect_stdout(print(update(endometrial_separation, classify = FALSE)),
              "^Solver: lpsolve\\nFamily: binomial \\| Link: cloglog\\nSeparation: TRUE$")

## Test separation type detection
counterexample_x <- rbind(c(1, -1, 2),
                          c(1, -1, -2),
                          c(1, -2, -2),
                          c(1, 2, 2))
counterexample_y <- c(0, 1, 1, 1)

counterexample_separation <- detect_separation(x = counterexample_x,
                                               y = counterexample_y,
                                               family = binomial(),
                                               control = list(separation_type = TRUE))
expect_true(counterexample_separation$outcome)
expect_true(counterexample_separation$complete)
expect_stdout(print(counterexample_separation), "Separation: TRUE \\(complete\\)")

overlap_x <- cbind(1, c(-1, 0, 1, 2))
overlap_y <- c(0, 1, 0, 1)
overlap_separation <- detect_separation(x = overlap_x,
                                        y = overlap_y,
                                        family = binomial(),
                                        control = list(separation_type = TRUE))
expect_false(overlap_separation$outcome)
expect_null(overlap_separation$complete)

## Complete separation by a small margin is not quasi-complete
small_margin <- data.frame(y = c(0, 0, 1, 1), x = c(-1, -1e-05, 1e-05, 1))
result <- glm(y ~ x, data = small_margin, family = binomial(), method = "detect_separation",
              separation_type = TRUE)
expect_true(result$complete)
expect_equal(unname(result$classification), c("indeterminate", "positive infinity"))

## The separation type is also determined with a solver that needs starting
## values, which are for the direction only
if (requireNamespace("ROI.plugin.alabama", quietly = TRUE)) {
    for (solver_control in list(list(), list(start = rep(1, 3)))) {
        result <- detect_separation(x = counterexample_x, y = counterexample_y,
                                    family = binomial(),
                                    control = list(solver = "alabama", separation_type = TRUE,
                                                   solver_control = solver_control))
        expect_true(result$complete)
    }
    expect_false(update(endometrial_separation, solver = "alabama",
                        separation_type = TRUE)$complete)
}

## Test aliasing
endometrial_separation_a <- glm(HG ~ NV + I(2 * NV) + PI + EH, data = endometrial,
                                family = binomial("cloglog"),
                                method = "detect_separation")
expect_equal(coef(endometrial_separation_a), c(0L, Inf, NA, 0L, 0L), check.attributes = FALSE)


## Test EMPTY fits
endometrial_separation_n <- glm(HG ~ 0, data = endometrial,
                                family = binomial("cloglog"),
                                method = "detect_separation")
expect_null(coef(endometrial_separation_n))
expect_false(endometrial_separation_n$outcome)


## Test log-binomial models
data("silvapulle1981", package = "detectseparation")

m1sep <- suppressMessages(glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
                              method = "detect_separation"))

m1inf <- glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
             method = "detect_infinite_estimates")

m1sep_type <- suppressMessages(glm(y ~ ghqs, data = silvapulle1981, family = binomial("log"),
                                   method = "detect_separation", separation_type = TRUE))

expect_equal(unname(coef(m1sep)), unname(coef(m1inf)))
expect_equal(unname(coef(m1sep)), c(0, 0))
expect_true(m1sep_type$outcome)
expect_false(m1sep_type$complete)

## The solvers give the same results
if (requireNamespace("AER", quietly = TRUE)) {
    data("MurderRates", package = "AER")
    murder_formula <- I(executions > 0) ~ time + income + noncauc + lfp + southern
    murder_sep_lpsolve <- glm(murder_formula, data = MurderRates,
                              family = binomial(),
                              method = "detect_separation",
                              solver = "lpsolve")

    ## The other solvers need their ROI plugins
    for (solver in c("glpk", "alabama", "ecos")) {
        if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
            murder_sep_solver <- update(murder_sep_lpsolve,
                                        solver = solver)
            expect_equal(coef(murder_sep_lpsolve), coef(murder_sep_solver), info = solver)
        }
    }

    if (requireNamespace("ROI.plugin.alabama", quietly = TRUE)) {
        murder_sep_alabama1 <- update(murder_sep_lpsolve,
                                      solver = "alabama",
                                      solver_control = list(start = rep(1, 6)))
        expect_equal(coef(murder_sep_lpsolve), coef(murder_sep_alabama1))
    }
}
