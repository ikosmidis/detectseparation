if (!requireNamespace("survival", quietly = TRUE)) {
    exit_file("survival is required")
}
## clogit() calls coxph() by name
library("survival")
classify <- detectseparation::classify_linear_combination
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
detect_separation <- functions$detect_separation
## The estimates are not used, so the models are only set up, unless stated
## otherwise
setup <- function(formula, data, ...) {
    call <- match.call()
    call[[1L]] <- quote(coxph)
    call$control <- quote(coxph.control(iter.max = 0))
    eval(call, parent.frame())
}
flags <- function(object) object$classification
## The cone, one comparison at a time: every event against everyone else at
## risk in its stratum. If exact, against those without an event at that time
by_hand <- function(d, exact, strata = FALSE, ...) {
    x <- as.matrix(d[c("a", "b")])
    stratum <- if (strata) d$g else rep(1, nrow(d))
    A <- NULL
    for (i in which(d$event == 1)) {
        at_risk <- stratum == stratum[i] & d$start < d$stop[i] & d$stop >= d$stop[i]
        others <- if (exact) at_risk & !(d$event == 1 & d$stop == d$stop[i]) else
            at_risk & seq_len(nrow(d)) != i
        for (j in which(others)) {
            A <- rbind(A, x[i, ] - x[j, ])
        }
    }
    detect_separation(A, rep(1, nrow(A)), family = binomial(), ...)
}

## Survival data with tied event times and two strata. If counting, some
## subjects enter late, and some change the value of `b` while at risk
simulate_survival <- function(seed, counting, n = 12) {
    set.seed(seed)
    d <- data.frame(id = seq_len(n), start = 0, stop = sample(2:6, n, replace = TRUE),
                    event = rbinom(n, 1, 0.65), g = sample(1:2, n, replace = TRUE),
                    a = sample(0:2, n, replace = TRUE), b = round(rnorm(n), 1))
    if (seed %% 2 == 0) {
        ## The events have the largest values of `a` among those at risk
        d$a <- 3 * (max(d$stop) - d$stop) + d$event * sample(1:2, n, replace = TRUE)
    }
    if (counting) {
        late <- rbinom(n, 1, 0.4) == 1
        d$start[late] <- pmin(sample(1:3, sum(late), replace = TRUE), d$stop[late] - 1)
        change <- d$stop - d$start >= 2 & rbinom(n, 1, 0.5) == 1
        before <- d[change, ]
        before$stop <- before$start + 1
        before$event <- 0
        before$b <- round(rnorm(nrow(before)), 1)
        d$start[change] <- d$start[change] + 1
        d <- rbind(d, before)
    }
    d
}
seen <- character()
for (counting in c(FALSE, TRUE)) {
    for (strata in c(FALSE, TRUE)) {
        formula <- if (counting) Surv(start, stop, event) ~ a + b else Surv(stop, event) ~ a + b
        if (strata) {
            formula <- update(formula, . ~ . + strata(g))
        }
        for (ties in c("efron", "breslow", "exact")) {
            if (counting && ties == "exact") {
                ## coxph() does not return an object of class "coxph" here
                next
            }
            for (seed in 1:6) {
                info <- paste("counting", counting, "strata", strata, "ties", ties, "seed", seed)
                d <- simulate_survival(seed, counting)
                fit <- setup(formula, d, ties = ties)
                expected <- by_hand(d, ties == "exact", strata)
                seen <- c(seen, flags(expected))
                for (detect in functions) {
                    result <- detect(fit)
                    expect_identical(flags(result), flags(expected), info = info)
                    expect_identical(names(coef(result)), names(coef(fit)), info = info)
                    expect_identical(result$outcome, expected$outcome, info = info)
                }
                result <- detect_separation(fit, control = list(implementation = "lpSolveAPI",
                                                                separation_type = TRUE))
                expected <- by_hand(d, ties == "exact", strata, control = list(separation_type = TRUE))
                expect_identical(flags(result), flags(expected), info = info)
                expect_identical(result$complete, expected$complete, info = info)
            }
        }
    }
}
## The data sets above have finite, infinite and indeterminate estimates
expect_true(all(c("finite", "positive infinity", "indeterminate") %in% seen))

## Everyone with x = 1 has an event before everyone with x = 0
ordered <- data.frame(time = 1:6, status = 1, x = c(1, 1, 1, 0, 0, 0))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, ordered))),
                 c(x = "positive infinity"))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ I(-x), ordered))),
                 c("I(-x)" = "negative infinity"))
## One with x = 0 has an event early
overlap <- transform(ordered, x = c(1, 0, 1, 1, 0, 0))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, overlap))),
                 c(x = "finite"))
## Events only if x = 1
only <- data.frame(time = 1:8, status = rep(c(1, 0), 4), x = rep(c(1, 0), 4))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, only))),
                 c(x = "positive infinity"))

## Time to tumour in rats by treatment and sex. No treated male has a tumour
expect_identical(with(rats, sum(status[rx == 1 & sex == "m"])), 0)
tumours <- detect_separation(setup(Surv(time, status) ~ rx * sex, rats))
expect_identical(flags(tumours),
                 c(rx = "finite", sexm = "finite", "rx:sexm" = "negative infinity"))
## The effect of the treatment for males
expect_identical(flags(classify(tumours, c("rx" = 1, "rx:sexm" = 1))), "negative infinity")
## Each litter has rats of one sex
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ rx * sex + strata(litter), rats))),
                 c(rx = "finite", sexm = "aliased", "rx:sexm" = "negative infinity"))

## Tied events must have equal predictors with the Breslow and the Efron
## approximations, but not with the exact partial likelihood
tied <- data.frame(time = c(1, 1, 2, 2, 3), status = c(1, 1, 1, 0, 1), x = c(3, 2, 1, 0, 0))
for (ties in c("efron", "breslow")) {
    expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, tied, ties = ties))),
                     c(x = "finite"), info = ties)
}
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, tied, ties = "exact"))),
                 c(x = "positive infinity"))

## coxph() treats times that differ by rounding error as tied, unless
## timefix = FALSE
close <- data.frame(time = c(0.3, 0.1 + 0.2, 1), status = c(1, 1, 0), x = c(2, 1, 0))
expect_true(close$time[1] < close$time[2])
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, close))), c(x = "finite"))
not_fixed <- coxph(Surv(time, status) ~ x, data = close,
                   control = coxph.control(iter.max = 0, timefix = FALSE))
expect_identical(flags(detect_separation(not_fixed)), c(x = "positive infinity"))

## Stratification changes the risk sets, as does late entry
four <- data.frame(start = 0, time = c(1, 2, 1.5, 3), status = 1, x = c(2, 1, 3, 0), g = c(1, 1, 2, 2))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x, four))), c(x = "finite"))
expect_identical(flags(detect_separation(setup(Surv(time, status) ~ x + strata(g), four))),
                 c(x = "positive infinity"))
expect_identical(flags(detect_separation(setup(Surv(start, time, status) ~ x, four))),
                 c(x = "finite"))
four$start[3] <- 1
expect_identical(flags(detect_separation(setup(Surv(start, time, status) ~ x, four))),
                 c(x = "positive infinity"))

## clogit() uses the exact partial likelihood with one stratum per matched
## set, so every case is compared with every control in its set
sets <- data.frame(id = 1:9, start = 0, stop = 1, event = c(1, 0, 0, 1, 1, 0, 0, 1, 0),
                   g = rep(1:3, each = 3), a = c(2, 1, 0, 3, 2, 1, 0, 1, 0),
                   b = c(0, 1, 0, 1, 0, 0, 1, 0, 1))
matched <- clogit(event ~ a + b + strata(g), data = sets, control = coxph.control(iter.max = 0))
approximate <- clogit(event ~ a + b + strata(g), data = sets, method = "efron",
                      control = coxph.control(iter.max = 0))
for (detect in functions) {
    result <- detect(matched)
    expect_identical(flags(result), c(a = "positive infinity", b = "indeterminate"))
    expect_identical(flags(result), flags(by_hand(sets, exact = TRUE, strata = TRUE)))
    expect_identical(result$family$family, "conditional logistic")
    expect_identical(result$family$link, "logit")
    ## The two cases in the second set are tied events
    result <- detect(approximate)
    expect_identical(flags(result), c(a = "positive infinity", b = "negative infinity"))
    expect_identical(flags(result), flags(by_hand(sets, exact = FALSE, strata = TRUE)))
}
expect_stdout(print(detect_separation(matched)), "Family: conditional logistic \\| Link: logit")

## Without ties and with one row per subject, there is one constraint for
## each event but the last, and one for each subject censored after the
## first event
set.seed(1)
many <- data.frame(start = 0, stop = rexp(300), event = rbinom(300, 1, 0.7),
                   a = rnorm(300), b = rnorm(300))
inputs <- detectseparation:::.coxph_inputs(setup(Surv(stop, event) ~ a + b, many))
expect_equal(nrow(inputs$x),
             sum(many$event) - 1 + sum(many$event == 0 & many$stop > min(many$stop[many$event == 1])))
expect_identical(flags(detect_separation(setup(Surv(stop, event) ~ a + b, many[1:60, ]))),
                 flags(by_hand(many[1:60, ], exact = FALSE)))

## The components of the result, and the printed family
d <- simulate_survival(2, counting = TRUE)
fit <- setup(Surv(start, stop, event) ~ a + b + strata(g), d)
result <- detect_separation(fit)
expect_identical(class(result), "detect_separation")
expect_true(all(result$lp_y == 1))
expect_identical(result$family$family, "Cox")
expect_identical(result$family$link, "log")
expect_identical(colnames(result$lp_x), names(coef(fit)))
expect_equal(nrow(result$lp_x), nrow(unique(result$lp_x)))
expect_stdout(print(result), "Family: Cox \\| Link: log")
expect_stdout(print(classify(result, c(a = 1))), "Family: Cox \\| Link: log")

## Converged fits give the same results, as do fits with weights, offsets
## and robust variances, and fits that store the model frame
d <- simulate_survival(3, counting = FALSE)
d$w <- rep(c(1, 2, 3), 4)
expected <- flags(by_hand(d, exact = FALSE))
expect_identical(flags(detect_separation(coxph(Surv(stop, event) ~ a + b, data = d))), expected)
expect_identical(flags(detect_separation(setup(Surv(stop, event) ~ a + b + offset(w) + cluster(id),
                                               d, weights = w))),
                 expected)
stored <- local({
    elsewhere <- d
    coxph(Surv(stop, event) ~ a + b, data = elsewhere, model = TRUE,
          control = coxph.control(iter.max = 0))
})
expect_identical(flags(detect_separation(stored)), expected)

## Control settings, and errors
states <- transform(d, state = factor(event * rep(1:2, 6), 0:2, c("censored", "one", "two")))
for (detect in functions) {
    expect_equal(detect(fit, tolerance = 1e-06)$control$tolerance, 1e-06)
    expect_error(detect(structure(fit, class = c("other", class(fit)))),
                 "'other' are not supported")
    expect_error(detect(suppressWarnings(setup(Surv(stop, event) ~ a + frailty(g), d))),
                 "'coxph.penal' are not supported")
    expect_error(detect(suppressWarnings(setup(Surv(stop, event) ~ ridge(a, b, theta = 1), d))),
                 "'coxph.penal' are not supported")
    expect_error(detect(suppressWarnings(setup(Surv(stop, state) ~ a, states, id = id))),
                 "'coxphms' are not supported")
    expect_error(detect(setup(Surv(stop, event) ~ a + tt(b), d, tt = function(x, t, ...) x * t)),
                 "`tt\\(\\)` terms are not supported")
}
