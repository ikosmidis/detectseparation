## endometrial data from Heinze \& Schemper (2002) (see ?endometrial)
data("endometrial", package = "detectseparation")

expect_message(endometrial_separation <- glm(HG ~ I(-NV) + PI + EH, data = endometrial,
                                             family = binomial("log"),
                                             method = "detect_separation"), pattern = "not necessarily")

## The warning depends on the design, including for direct calls.
no_intercept <- data.frame(y = c(0, 1), x = c(0, 1))
design <- as.matrix(no_intercept["x"])
indicator_design <- rbind(diag(2), c(0, 0))
for (method in c("detect_separation", "detect_infinite_estimates")) {
    expect_warning(suppressMessages(glm(y ~ 0 + x, data = no_intercept,
                                        family = binomial("log"), method = method)),
                   pattern = "log-binomial model without an intercept")
    detector <- get(method, asNamespace("detectseparation"))
    expect_warning(suppressMessages(detector(design, no_intercept$y,
                                             family = binomial("log"))),
                   pattern = "log-binomial model without an intercept")
    expect_silent(suppressMessages(detector(indicator_design, c(no_intercept$y, 0),
                                            weights = c(1, 1, 0),
                                            family = binomial("log"), intercept = FALSE)))
}

## Families and links that are not supported, including custom links
X <- model.matrix(~ NV + PI + EH, data = endometrial)
custom <- make.link("logit")
custom$name <- "custom"
unsupported <- list(gaussian(), Gamma("log"), quasi(link = "logit", variance = "mu(1-mu)"),
                    binomial(custom), quasibinomial(custom), poisson(custom), quasipoisson(custom))
for (link in c("identity", "sqrt", "inverse", "1/mu^2")) {
    unsupported <- c(unsupported, list(binomial(link), quasibinomial(link),
                                       poisson(link), quasipoisson(link)))
}
for (link in c("logit", "probit", "cauchit", "cloglog")) {
    unsupported <- c(unsupported, list(poisson(link), quasipoisson(link)))
}
## The check is the same in both functions, however they are called
for (family in unsupported) {
    text <- paste0("family '", family$family, "' with link '", family$link, "' is not supported")
    expect_error(detectseparation::detect_separation(X, endometrial$HG, family = family),
                 text, fixed = TRUE, info = text)
}
for (method in c("detect_separation", "detect_infinite_estimates")) {
    detector <- get(method, asNamespace("detectseparation"))
    expect_error(glm(HG ~ NV + PI + EH, data = endometrial, family = gaussian(), method = method),
                 "family 'gaussian'", info = method)
    ## The default family, and fitted objects
    expect_error(detector(X, endometrial$HG), "family 'gaussian'", info = method)
    expect_error(detector(glm(HG ~ NV + PI + EH, data = endometrial)), "family 'gaussian'",
                 info = method)
}
## The other links from make.link() that satisfy the conditions
for (link in c("logit", "probit", "cauchit", "cloglog")) {
    expect_silent(detectseparation::detect_separation(X, endometrial$HG, family = binomial(link)))
}
expect_silent(detectseparation::detect_separation(X, endometrial$HG, family = poisson("log")))
