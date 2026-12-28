## The primal and the dual linear programs of the lpSolveAPI implementation
## give the same results
if (requireNamespace("AER", quietly = TRUE)) {
    data("MurderRates", package = "AER")
    murder_primal <- glm(I(executions > 0) ~ time + income + noncauc + lfp + southern,
                         data = MurderRates, family = binomial(),
                         method = "detect_separation", implementation = "lpSolveAPI")
    murder_dual <- update(murder_primal, linear_program = "dual")
    expect_equal(coef(murder_dual), coef(murder_primal))
    expect_equal(murder_dual$outcome, murder_primal$outcome)
}

data("endometrial", package = "detectseparation")
endo_primal <- glm(HG ~ I(-NV) + PI + EH, data = endometrial, family = binomial("cloglog"),
                   method = "detect_separation", implementation = "lpSolveAPI")
endo_dual <- update(endo_primal, linear_program = "dual")
expect_equal(coef(endo_dual), coef(endo_primal))
expect_equal(endo_dual$outcome, endo_primal$outcome)

data("lizards", package = "detectseparation")
lizo_primal <- glm(cbind(grahami, opalinus) ~ height + diameter + light + time,
                   data = lizards, family = binomial("logit"),
                   method = "detect_separation", implementation = "lpSolveAPI")
lizo_dual <- update(lizo_primal, linear_program = "dual")
expect_equal(coef(lizo_dual), coef(lizo_primal))
expect_equal(lizo_dual$outcome, lizo_primal$outcome)
