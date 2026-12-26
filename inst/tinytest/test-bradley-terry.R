## Bradley-Terry models fitted with BradleyTerry2::BTm()
if (!requireNamespace("BradleyTerry2", quietly = TRUE)) {
    exit_file("BradleyTerry2 is not available")
}
BTm <- BradleyTerry2::BTm
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
classify <- detectseparation::classify_linear_combination
components <- c("lp_x", "lp_y", "coefficients", "classification", "coordinate_lp",
                "outcome", "complete", "converged")
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

players <- c("a", "b", "c", "d")
## a wins all its games, and the other players win and lose
games <- data.frame(player1 = factor(c("a", "a", "b", "c", "d"), levels = players),
                    player2 = factor(c("b", "c", "c", "d", "b"), levels = players),
                    win1 = c(3, 2, 1, 2, 1), win2 = c(0, 0, 2, 1, 1),
                    home = c(1, 0, 1, 0, 1))
fits <- quiet(list(
    logit = BTm(cbind(win1, win2), player1, player2, data = games),
    cauchit = BTm(cbind(win1, win2), player1, player2, data = games, family = binomial("cauchit")),
    refcat = BTm(cbind(win1, win2), player1, player2, data = games, refcat = "c"),
    subset = BTm(cbind(win1, win2), player1, player2, data = games, subset = win1 > 1),
    offset = BTm(cbind(win1, win2), player1, player2, data = games, offset = home),
    weights = BTm(win1 / (win1 + win2), player1, player2, data = games,
                  weights = win1 + win2)))

for (name in names(functions)) {
    detect <- functions[[name]]
    for (label in names(fits)) {
        info <- paste(name, label)
        fit <- fits[[label]]
        result <- detect(fit)
        ## The same results as from the `method` argument, where BTm() only
        ## renames the coefficients
        pre <- quiet(update(fit, method = name))
        expect_identical(class(result), name, info = info)
        expect_equal(coef(result), coef(pre), info = info)
        expect_identical(unname(result$classification), unname(pre$classification), info = info)
        expect_equal(unname(result$lp_x), unname(pre$lp_x), info = info)
        expect_equal(result$lp_y, pre$lp_y, info = info)
        expect_identical(result$outcome, pre$outcome, info = info)
        expect_equal(coef(classify(result, coef(fit)[1] * 0 + 1)), coef(result)[[1]], info = info)
        expect_identical(names(coef(result)), names(coef(fit)), info = info)
        expect_identical(result$family$link, fit$family$link, info = info)
    }
    expect_equal(coef(detect(fits$logit)), c(..b = -Inf, ..c = -Inf, ..d = -Inf), info = name)
    expect_equal(coef(detect(fits$refcat)), c(..a = Inf, ..b = 0, ..d = 0), info = name)
    ## The bias-reduced estimates are finite, but the results refer to maximum likelihood
    reduced_bias <- update(fits$logit, br = TRUE)
    expect_inherits(reduced_bias, "brglm")
    expect_true(all(abs(coef(reduced_bias)) < 10))
    expect_equal(unclass(detect(reduced_bias))[components],
                 unclass(detect(fits$logit))[components], info = name)
    ## Not supported
    expect_error(detect(quiet(update(fits$logit, model = FALSE))),
                 "`model = FALSE` are not supported", info = name)
    expect_error(detect(structure(fits$logit, class = c("other", class(fits$logit)))),
                 "'other' are not supported", info = name)
}

## The difference between two players that are not the reference
expect_equal(coef(classify(functions[[1]](fits$logit), c(..b = 1, ..c = -1))), 0)

## A single parameter
two <- quiet(BTm(cbind(3, 0), factor("a", levels = c("a", "b")),
                 factor("b", levels = c("a", "b"))))
expect_equal(coef(functions[[1]](two)), c(..b = -Inf))

## Player-specific covariates, and random effects
data("flatlizards", package = "BradleyTerry2")
lizards <- quiet(BTm(1, winner, loser, ~ throat.PC1[..] + head.length[..] + SVL[..],
                     data = flatlizards))
for (detect in functions) {
    result <- detect(lizards)
    expect_true(result$outcome)
    expect_identical(names(coef(result)), names(coef(lizards)))
    expect_equal(unname(coef(result)), c(Inf, 0, 0, 0, 0))
}
random <- quiet(BTm(1, winner, loser, ~ SVL[..] + (1 | ..), data = flatlizards))
expect_error(functions[[1]](random), "random effects are not supported")
expect_error(functions[[2]](random), "random effects are not supported")

## Fits from the brglm package
if (requireNamespace("brglm", quietly = TRUE)) {
    data("endometrial", package = "detectseparation")
    ml <- quiet(glm(HG ~ NV + PI + EH, binomial(), endometrial))
    rb <- brglm::brglm(HG ~ NV + PI + EH, binomial(), endometrial)
    for (detect in functions) {
        expect_equal(unclass(detect(rb))[components], unclass(detect(ml))[components])
    }
}
