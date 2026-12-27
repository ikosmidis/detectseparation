if (requireNamespace("AER", quietly = TRUE)) {
    data("MurderRates", package = "AER")
    murder_formula <- I(executions > 0) ~ time + income + noncauc + lfp + southern
    murder_sep_lpsolve <- glm(murder_formula, data = MurderRates,
                              family = binomial(),
                              method = "detect_separation",
                              implementation = "ROI",
                              solver = "lpsolve")

    ## The other solvers need their ROI plugins
    for (solver in c("glpk", "alabama", "ecos")) {
        if (requireNamespace(paste0("ROI.plugin.", solver), quietly = TRUE)) {
            murder_sep_solver <- update(murder_sep_lpsolve,
                                        implementation = "ROI",
                                        solver = solver)
            expect_equal(coef(murder_sep_lpsolve), coef(murder_sep_solver), info = solver)
        }
    }

    if (requireNamespace("ROI.plugin.alabama", quietly = TRUE)) {
        murder_sep_alabama1 <- update(murder_sep_lpsolve,
                                      implementation = "ROI",
                                      solver = "alabama",
                                      solver_control = list(start = rep(1, 6)))
        expect_equal(coef(murder_sep_lpsolve), coef(murder_sep_alabama1))
    }

    murder_sep_lpSolveAPI <- update(murder_sep_lpsolve,
                                    implementation = "lpSolveAPI")
    expect_equal(coef(murder_sep_lpsolve), coef(murder_sep_lpSolveAPI))

}


data("endometrial", package = "detectseparation")
endo_sep_konis <- glm(HG ~ I(-NV) + PI + EH, data = endometrial,
                      family = binomial("cloglog"),
                      method = "detect_separation",
                      implementation = "lpSolveAPI")

endo_sep_new <- update(endo_sep_konis, implementation = "ROI")


expect_identical(endo_sep_konis$outcome, endo_sep_new$outcome)
expect_equal(coef(endo_sep_konis), coef(endo_sep_new))
