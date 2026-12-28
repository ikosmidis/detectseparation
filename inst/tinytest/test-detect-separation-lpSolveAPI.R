settings <- expand.grid(lp = c("dual", "primal"),
                        purpose = c("find", "test"),
                        stringsAsFactors = FALSE)


if (requireNamespace("AER", quietly = TRUE)) {

    data("MurderRates", package = "AER")
    murder_formula <- I(executions > 0) ~ time + income + noncauc + lfp + southern
    murder_sep <- as.list(numeric(4))
    for (j in seq.int(nrow(settings))) {
        murder_sep[[j]] <- glm(murder_formula, data = MurderRates,
                               family = binomial(),
                               method = "detect_separation",
                               implementation = "lpSolveAPI",
                               linear_program = settings[j, "lp"],
                               purpose = settings[j, "purpose"])
    }
    names(murder_sep) <- apply(settings, 1, paste, collapse = "-")
    ## test that lpSolveAPI implementation returns the same result across linear_program and purpose settings [MurderRates]"
    for (setting in names(murder_sep)) {
        expect_equal(coef(murder_sep[[setting]]), coef(murder_sep[["dual-find"]]), info = setting)
        expect_equal(murder_sep[[setting]]$outcome, murder_sep[["dual-find"]]$outcome, info = setting)
    }
}

data("endometrial", package = "detectseparation")
endo_sep <- as.list(numeric(4))
for (j in seq.int(nrow(settings))) {
    endo_sep[[j]] <- glm(HG ~ I(-NV) + PI + EH,
                         data = endometrial,
                         family = binomial("cloglog"),
                         method = "detect_separation",
                         implementation = "lpSolveAPI",
                         linear_program = settings[j, "lp"],
                         purpose = settings[j, "purpose"])
}
names(endo_sep) <- apply(settings, 1, paste, collapse = "-")
## test that lpSolveAPI implementation returns the same result across linear_program and purpose settings [endometrial]
for (setting in names(endo_sep)) {
    expect_equal(coef(endo_sep[[setting]]), coef(endo_sep[["dual-find"]]), info = setting)
    expect_equal(endo_sep[[setting]]$outcome, endo_sep[["dual-find"]]$outcome, info = setting)
}

data("lizards", package = "detectseparation")
lizo_sep <- as.list(numeric(4))
for (j in seq.int(nrow(settings))) {
    lizo_sep[[j]] <- glm(cbind(grahami, opalinus) ~ height + diameter +
                             light + time,
                         data = lizards,
                         family = binomial("logit"),
                         method = "detect_separation",
                         implementation = "lpSolveAPI",
                         linear_program = settings[j, "lp"],
                         purpose = settings[j, "purpose"])
}
names(lizo_sep) <- apply(settings, 1, paste, collapse = "-")
## test that lpSolveAPI implementation returns the same result across linear_program and purpose settings [lizards]
for (setting in names(lizo_sep)) {
    expect_equal(coef(lizo_sep[[setting]]), coef(lizo_sep[["dual-find"]]), info = setting)
    expect_equal(lizo_sep[[setting]]$outcome, lizo_sep[["dual-find"]]$outcome, info = setting)
}

