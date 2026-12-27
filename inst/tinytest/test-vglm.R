if (!requireNamespace("VGAM", quietly = TRUE)) {
    exit_file("VGAM is required")
}
classify <- detectseparation::classify_linear_combination
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
detect_separation <- functions$detect_separation
acat <- VGAM::acat
cratio <- VGAM::cratio
multinomial <- VGAM::multinomial
sratio <- VGAM::sratio
## vglm() warns when the fitted probabilities are close to 0 or 1
vglm <- function(...) {
    call <- match.call()
    call[[1L]] <- quote(VGAM::vglm)
    suppressWarnings(eval(call, parent.frame()))
}
names_and_flags <- function(object) list(names(coef(object)), unname(object$classification))

## Ordinal responses. All counts are positive in the first data set, and
## some or all estimates are infinite in the others.
overlap <- data.frame(x = rep(0:3, each = 4), z = rep(0:1, each = 4, times = 2),
                      y = factor(rep(letters[1:4], 4), ordered = TRUE),
                      w = c(3, 2, 4, 1, 2, 3, 1, 2, 4, 2, 3, 2, 1, 2, 2, 5))
zeros <- transform(overlap, w = c(3, 0, 4, 1, 2, 3, 0, 0, 4, 2, 3, 0, 0, 2, 2, 5))
separated <- transform(overlap, w = c(3, 2, 0, 0, 2, 3, 1, 0, 0, 2, 3, 2, 0, 0, 2, 5))
perfect <- transform(overlap, w = c(3, 0, 0, 0, 0, 2, 0, 0, 0, 0, 4, 0, 0, 0, 0, 5))
datasets <- lapply(list(overlap = overlap, zeros = zeros, separated = separated,
                        perfect = perfect),
                   function(d) d[d$w > 0, ])
ncat <- 4L

## The predictors at the estimates give the fitted probabilities: the
## constraints are log-ratios of probabilities for multinomial() and acat()
for (family in list(multinomial(), multinomial(refLevel = 2), multinomial(sumcon = TRUE),
                    multinomial(parallel = TRUE ~ x - 1), acat(), acat(reverse = TRUE),
                    acat(parallel = TRUE), acat(reverse = TRUE, parallel = TRUE))) {
    info <- paste(family@vfamily[1L], deparse(family@infos()[c("parallel", "reverse", "refLevel")]))
    fit <- vglm(y ~ x + z, family, overlap, weights = w)
    result <- detect_separation(fit)
    expect_identical(result$parameterization$names, names(VGAM::coef(fit)), info = info)
    log_probs <- log(unname(VGAM::fitted(fit))[!duplicated(overlap[c("x", "z")]), ])
    ratios <- unlist(lapply(seq_len(ncat), function(j) {
        lapply(seq_len(ncat)[-j], function(k) log_probs[, j] - log_probs[, k])
    }))
    ## Repeated constraints are dropped
    constraints <- drop(unname(result$lp_x) %*% VGAM::coef(fit))
    expect_equal(sort(unique(round(constraints, 6))), sort(unique(round(ratios, 6))),
                 tolerance = 1e-05, info = info)
    expect_false(result$outcome, info = info)
    expect_true(all(result$classification == "finite"), info = info)
}

## sratio() and cratio() against binomial models for the expanded data.
## Row l of an observation is included if the response can stop at l.
expand <- function(d, model, reverse) {
    category <- as.integer(d$y)
    do.call("rbind", lapply(seq_len(ncat - 1L), function(l) {
        stop_at <- if (reverse) l + 1L else l
        at_risk <- if (reverse) category <= stop_at else category >= stop_at
        stopped <- category == stop_at
        cbind(d, l = factor(l, levels = seq_len(ncat - 1L)),
              success = if (model == "sratio") stopped else !stopped)[at_risk, ]
    }))
}
links <- c(logitlink = "logit", probitlink = "probit", clogloglink = "cloglog",
           cauchitlink = "cauchit")
types <- c(sratio = "stopping-ratio", cratio = "continuation-ratio")
for (label in names(datasets)) {
    d <- datasets[[label]]
    for (model in names(types)) {
        for (reverse in c(FALSE, TRUE)) {
            long <- expand(d, model, reverse)
            for (parallel in c(FALSE, TRUE)) {
                info <- paste(label, model, reverse, parallel)
                family <- get(model)(reverse = reverse, parallel = parallel)
                fit <- vglm(y ~ x + z, family, d, weights = w, maxit = 2)
                formula <- if (parallel) success ~ 0 + l + x + z else success ~ 0 + l + l:x + l:z
                X <- model.matrix(formula, long)
                binary <- detect_separation(X, long$success, long$w, family = binomial(),
                                            control = list(separation_type = TRUE))
                result <- detect_separation(fit, control = list(separation_type = TRUE))
                expect_identical(names(coef(result)), names(VGAM::coef(fit)), info = info)
                expect_identical(unname(result$classification), unname(binary$classification),
                                 info = info)
                expect_identical(result$outcome, binary$outcome, info = info)
                expect_identical(result$complete, binary$complete, info = info)
                expect_identical(detectseparation::detect_infinite_estimates(fit)$classification,
                                 result$classification, info = info)
                expect_identical(result$family$family, "multinomial", info = info)
                expect_identical(result$family$link, paste(types[[model]], "logit"), info = info)
                if (label %in% c("overlap", "perfect")) {
                    expect_identical(result$outcome, label == "perfect", info = info)
                }
            }
        }
    }
}
## The classifications do not depend on the link
for (link in names(links)) {
    fit <- vglm(y ~ x, sratio(link = link, parallel = TRUE), datasets$zeros, weights = w)
    result <- detect_separation(fit)
    expect_identical(result$family$link, paste("stopping-ratio", links[[link]]), info = link)
    expect_identical(result$classification,
                     detect_separation(vglm(y ~ x, sratio(parallel = TRUE), datasets$zeros,
                                            weights = w))$classification, info = link)
}

## Same classifications as the methods for multinomial logit models
if (requireNamespace("brglm2", quietly = TRUE)) {
    data("alligators", package = "brglm2")
    food <- foodchoice ~ size + gender * lake
    alligators <- alligators[alligators$freq > 0, ]
    br <- detect_separation(suppressWarnings(brglm2::brmultinom(
        food, alligators, weights = freq, ref = "Bird", type = "ML", maxit = 1)))
    ref <- match("Bird", levels(alligators$foodchoice))
    fit <- vglm(food, multinomial(refLevel = ref), alligators, weights = freq, maxit = 2)
    for (name in names(functions)) {
        for (implementation in c("ROI", "lpSolveAPI")) {
            info <- paste(name, implementation)
            result <- functions[[name]](fit, control = list(implementation = implementation))
            expect_identical(class(result), name, info = info)
            ## vglm() orders the parameters by variable
            by_variable <- c(t(matrix(seq_along(coef(br)), ncol = 4L)))
            expect_identical(unname(result$classification),
                             unname(br$classification)[by_variable], info = info)
            expect_true(result$outcome, info = info)
            expect_identical(unlist(result$family, use.names = FALSE), c("multinomial", "logit"),
                             info = info)
            lc <- classify(result, c("lakeTrafford:1" = 1, "lakeOklawaha:1" = -1))
            expect_identical(lc$classification,
                             classify(br, c("Fish:lakeTrafford" = 1,
                                            "Fish:lakeOklawaha" = -1))$classification, info = info)
        }
    }
    ## bracl() has the logits of j versus j + 1
    for (label in names(datasets)) {
        d <- datasets[[label]]
        for (parallel in c(FALSE, TRUE)) {
            info <- paste(label, parallel)
            br <- detect_separation(suppressWarnings(brglm2::bracl(
                y ~ x + z, d, weights = w, parallel = parallel, type = "ML", maxit = 1)))
            fit <- vglm(y ~ x + z, acat(reverse = TRUE, parallel = parallel), d, weights = w,
                        maxit = 2)
            result <- detect_separation(fit)
            expect_identical(unname(result$classification), unname(br$classification),
                             info = info)
            expect_identical(result$family$link, "adjacent-category logit", info = info)
            ## The reversed logits have estimates with the opposite sign
            forward <- vglm(y ~ x + z, acat(parallel = parallel), d, weights = w, maxit = 2)
            expect_equal(unname(coef(detect_separation(forward))), -unname(coef(result)),
                         info = info)
        }
    }
}

## Covariates that vary by category, against constraints with one row for
## each alternative that is not chosen
set.seed(20)
n <- 25
choices <- data.frame(income = round(rnorm(n), 1))
price <- matrix(round(rexp(3 * n), 1), n)
direct <- matrix(rbinom(3 * n, 1, 0.4), n)
utility <- 100 * direct - price - matrix(log(rexp(3 * n)), n)
chosen <- max.col(utility)
choices <- transform(choices, mode = factor(chosen), p1 = price[, 1] - price[, 3],
                     p2 = price[, 2] - price[, 3], d1 = direct[, 1] - direct[, 3],
                     d2 = direct[, 2] - direct[, 3])
choices <- transform(choices, price = p1, direct = d1)
fit <- vglm(mode ~ income + price + direct,
            multinomial(parallel = TRUE ~ price + direct - 1), choices,
            xij = list(price ~ p1 + p2, direct ~ d1 + d2),
            form2 = ~ income + price + direct + p1 + p2 + d1 + d2)
attributes_of <- function(j) {
    cbind(j == 1, j == 2, choices$income * (j == 1), choices$income * (j == 2),
          price[cbind(seq_len(n), j)], direct[cbind(seq_len(n), j)])
}
A <- do.call("rbind", lapply(1:2, function(shift) {
    attributes_of(chosen) - attributes_of((chosen + shift - 1L) %% 3L + 1L)
}))
by_hand <- detect_separation(A, rep(1, nrow(A)), family = binomial())
result <- detect_separation(fit)
expect_identical(names(coef(result)), names(VGAM::coef(fit)))
expect_identical(unname(result$classification), unname(by_hand$classification))
expect_identical(result$classification[["direct"]], "positive infinity")

## Ways of specifying the same data: matrix responses, repeated rows, and
## missing values
d <- datasets$zeros
expected <- names_and_flags(detect_separation(vglm(y ~ x + z, sratio(), d, weights = w)))
expect_false(all(expected[[2L]] == "finite"))
counts <- matrix(zeros$w, ncol = ncat, byrow = TRUE, dimnames = list(NULL, letters[1:ncat]))
settings <- unique(zeros[c("x", "z")])
extra <- rbind(d, transform(d[1:2, ], x = NA))
same <- list(vglm(counts ~ x + z, sratio(), settings),
             vglm(y ~ x + z, sratio(), d[rep(seq_len(nrow(d)), d$w), ]),
             vglm(y ~ x + z, sratio(), extra, weights = w),
             vglm(y ~ x + z, sratio(), zeros, weights = w, subset = w > 0))
for (i in seq_along(same)) {
    expect_identical(names_and_flags(detect_separation(same[[i]])), expected, info = i)
}
## Offsets have no effect
shift <- cbind(d$x, 0, -d$x)
shifted <- vglm(y ~ x + z, sratio(), d, weights = w, offset = shift)
expect_identical(names_and_flags(detect_separation(shifted)), expected)

## Two categories give the binomial results
data("endometrial", package = "detectseparation")
binary <- detect_separation(glm(HG ~ NV + PI + EH, binomial(), endometrial))
two <- detect_separation(vglm(factor(HG) ~ NV + PI + EH, multinomial(refLevel = 1), endometrial))
expect_equal(coef(two), coef(binary))
two <- detect_separation(vglm(ordered(HG) ~ NV + PI + EH, cratio(), endometrial))
expect_equal(coef(two), coef(binary))
expect_stdout(print(two), "Family: multinomial \\| Link: continuation-ratio logit")
expect_stdout(print(classify(two, c(NV = 1))), "multinomial \\| Link: continuation-ratio logit")

## Control settings, and errors
fit <- vglm(y ~ x, sratio(), overlap, weights = w)
for (detect in functions) {
    expect_equal(detect(fit, tolerance = 1e-06)$control$tolerance, 1e-06)
    expect_error(detect(vglm(y ~ x, VGAM::cumulative(parallel = TRUE), overlap, weights = w)),
                 "family 'cumulative' are not supported")
    expect_error(detect(vglm(w ~ x, VGAM::poissonff(), overlap)),
                 "family 'poissonff' are not supported")
    expect_error(detect(vglm(y ~ x, sratio(link = "logclink"), overlap, weights = w)),
                 "family 'sratio' and link 'logclink' are not supported")
    expect_error(detect(vglm(y ~ 1, acat(link = "identitylink"), overlap, weights = w)),
                 "family 'acat' and link 'identitylink' are not supported")
    expect_error(detect(suppressWarnings(VGAM::vgam(y ~ x, sratio(), overlap, weights = w))),
                 "'vgam' are not supported")
    expect_error(detect(vglm(y ~ x, sratio(), overlap, weights = w, y.arg = FALSE)),
                 "`y.arg = FALSE` are not supported")
    expect_error(detect(vglm(y ~ x, sratio(), overlap, weights = w, x.arg = FALSE)),
                 "`x.arg = FALSE`")
}
