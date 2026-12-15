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
                   pattern = "log-binomial model without and intercept")
    detector <- get(method, asNamespace("detectseparation"))
    expect_warning(suppressMessages(detector(design, no_intercept$y,
                                             family = binomial("log"))),
                   pattern = "log-binomial model without and intercept")
    expect_silent(suppressMessages(detector(indicator_design, c(no_intercept$y, 0),
                                            weights = c(1, 1, 0),
                                            family = binomial("log"), intercept = FALSE)))
}

expect_warning(endometrial_separation <- glm(HG ~ I(-NV) + PI + EH, data = endometrial,
                                             family = binomial("identity"),
                                             method = "detect_separation"), pattern = "reliable")


expect_warning(endometrial_separation <- glm(HG ~ I(-NV) + PI + EH, data = endometrial,
                                             family = gaussian(),
                                             method = "detect_separation"), pattern = "for use with binomial- or Poisson-response")
