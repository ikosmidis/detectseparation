if (!requireNamespace("nnet", quietly = TRUE) || !requireNamespace("brglm2", quietly = TRUE)) {
    exit_file("nnet and brglm2 are required")
}
classify <- detectseparation::classify_linear_combination
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
detect_separation <- functions$detect_separation
multinom <- function(...) {
    call <- match.call()
    call[[1L]] <- quote(nnet::multinom)
    call$trace <- FALSE
    eval(call, parent.frame())
}
brmultinom <- brglm2::brmultinom
bracl <- brglm2::bracl
data("alligators", package = "brglm2")
data("stemcell", package = "brglm2")
data("endometrial", package = "detectseparation")
stemcell$religion <- as.numeric(stemcell$religion)

## The rows of the constraint matrices are differences of category predictors.
## With all counts positive, multiplying by the estimates gives all
## pairwise log-ratios of the fitted probabilities at each distinct
## covariate setting, for all parameterizations.
expect_true(all(stemcell$frequency > 0))
ml <- list(type = "ML", epsilon = 1e-10, maxit = 200)
fits <- list(
    multinom = multinom(research ~ religion + gender, stemcell, weights = frequency,
                        maxit = 1000, reltol = 1e-14, abstol = 1e-14, Hess = TRUE),
    brmultinom = brmultinom(research ~ religion + gender, stemcell, weights = frequency,
                            control = ml),
    reference = brmultinom(research ~ religion + gender, stemcell, weights = frequency,
                           ref = 3, control = ml),
    bracl = bracl(research ~ religion + gender, stemcell, weights = frequency, control = ml),
    parallel = bracl(research ~ religion + gender, stemcell, weights = frequency,
                     parallel = TRUE, control = ml))
estimates <- lapply(fits, function(fit) {
    if (inherits(fit, "bracl")) coef(fit) else c(t(coef(fit)))
})
settings <- !duplicated(stemcell[c("religion", "gender")])
for (label in names(fits)) {
    fit <- fits[[label]]
    result <- detect_separation(fit)
    expect_identical(result$parameterization$names, rownames(vcov(fit)), info = label)
    if (inherits(fit, "bracl")) {
        expect_identical(result$parameterization$names, names(coef(fit)), info = label)
    }
    log_probs <- log(unname(fitted(fit))[settings, ])
    ncat <- ncol(log_probs)
    ratios <- unlist(lapply(seq_len(ncat), function(j) {
        lapply(seq_len(ncat)[-j], function(k) log_probs[, j] - log_probs[, k])
    }))
    expect_equal(drop(unname(result$lp_x) %*% estimates[[label]]), ratios,
                 tolerance = 1e-04, info = label)
    ## All categories are observed everywhere
    expect_false(result$outcome, info = label)
    expect_true(all(result$classification == "finite"), info = label)
}

## Alligator food choices in Kosmidis (2026, Example 3)
food <- foodchoice ~ size + gender * lake
food_mult <- multinom(food, alligators, weights = freq, maxit = 0)
food_br <- suppressWarnings(brmultinom(food, alligators, weights = freq, ref = "Fish",
                                       type = "ML", maxit = 1))
variables <- c("(Intercept)", "size>2.3", "genderFemale", "lakeOklawaha", "lakeTrafford",
               "lakeGeorge", "genderFemale:lakeOklawaha", "genderFemale:lakeTrafford",
               "genderFemale:lakeGeorge")
expected <- rbind(Invertebrate = rep(0, 9),
                  Reptile = c(-Inf, 0, Inf, Inf, Inf, NA, -Inf, -Inf, NA),
                  Bird = c(0, 0, 0, -Inf, 0, 0, Inf, 0, -Inf),
                  Other = rep(0, 9))
expected <- structure(c(t(expected)),
                      names = paste(rep(rownames(expected), each = 9), variables, sep = ":"))
males <- c("Reptile:lakeTrafford" = 1, "Reptile:lakeOklawaha" = -1)
females <- c("Reptile:lakeGeorge" = 1, "Reptile:genderFemale:lakeGeorge" = 1)
for (name in names(functions)) {
    for (fit in list(food_mult, food_br)) {
        info <- paste(name, class(fit)[1])
        expect_silent(result <- functions[[name]](fit))
        expect_identical(class(result), name, info = info)
        expect_true(result$outcome, info = info)
        expect_equal(coef(result), expected, info = info)
        expect_identical(unname(result$classification[is.na(expected)]),
                         rep("indeterminate", 2), info = info)
        expect_identical(result$family$family, "multinomial", info = info)
        expect_identical(result$family$link, "logit", info = info)
        expect_equal(coef(classify(result, males)), 0, info = info)
        expect_equal(coef(classify(result, females)), 0, info = info)
    }
}
food_sep <- detect_separation(food_mult)
expect_stdout(print(classify(food_sep, males)), "Family: multinomial \\| Link: logit")

## Every parameterization gives the classification of the corresponding
## combination of baseline-category parameters
flags <- function(object, combinations) {
    unname(apply(combinations, 1L, function(a) classify(object, a)$classification))
}
K <- 5L
p <- length(variables)
## Rows: categories, columns: nonreference categories
baseline <- diag(K)[, -1L]
last <- (baseline - baseline[rep(K, K), ])[-K, ]
adjacent <- (baseline[-K, ] - baseline[-1L, ])
food_last <- suppressWarnings(brmultinom(food, alligators, weights = freq, ref = K,
                                         type = "ML", maxit = 1))
expect_identical(unname(detect_separation(food_last)$classification),
                 flags(food_sep, kronecker(last, diag(p))))
food_acl <- suppressWarnings(bracl(food, alligators, weights = freq, type = "ML", maxit = 1))
acl_sep <- detect_separation(food_acl)
expect_identical(unname(acl_sep$classification),
                 flags(food_sep, kronecker(diag(p), adjacent)[, order(rep(seq_len(K - 1L), p))]))
expect_identical(acl_sep$family$link, "adjacent-category logit")

## Adjacent-category logits with parallel slopes, against the Poisson
## log-linear representation with one nuisance parameter per setting
ordinal <- data.frame(x = rep(1:4, each = 3), z = rep(c(0, 1, 0, 1), each = 3),
                      y = factor(rep(c("a", "b", "c"), 4)),
                      w = c(3, 2, 0, 0, 1, 4, 1, 1, 0, 0, 0, 5))
for (formula in list(y ~ x + z, y ~ z, y ~ x, y ~ 0 + z)) {
    info <- deparse(formula)
    fit <- suppressWarnings(bracl(formula, ordinal, weights = w, parallel = TRUE,
                                  type = "ML", maxit = 1))
    slopes <- setdiff(attr(terms(formula), "term.labels"), "(Intercept)")
    category <- as.integer(ordinal$y)
    X <- cbind(model.matrix(~ 0 + factor(x), ordinal),
               a = (category <= 1) + 0, b = (category <= 2) + 0,
               (3 - category) * as.matrix(ordinal[slopes]))
    loglinear <- detect_separation(X, ordinal$w, family = poisson())
    result <- detect_separation(fit)
    expect_identical(names(coef(result)), names(coef(fit)), info = info)
    expect_identical(result$outcome, loglinear$outcome, info = info)
    expect_identical(unname(result$classification), unname(loglinear$classification[-(1:4)]),
                     info = info)
}
expect_true(detect_separation(bracl(y ~ z, ordinal, weights = w, parallel = TRUE))$outcome)

## Two categories give the binomial results. multinom() names the
## coefficients without the category
binary <- detect_separation(glm(HG ~ NV + PI + EH, binomial(), endometrial))
control <- list(separation_type = TRUE)
two <- detect_separation(multinom(factor(HG) ~ NV + PI + EH, endometrial, maxit = 0),
                         control = control)
expect_equal(coef(two), coef(binary))
expect_false(two$complete)
two_br <- detect_separation(suppressWarnings(brmultinom(factor(HG) ~ NV + PI + EH, endometrial,
                                                        maxit = 1)))
expect_equal(coef(two_br), structure(coef(binary), names = paste0("1:", names(coef(binary)))))

## Separation type for more than two categories
toy <- data.frame(y = factor(c("a", "a", "b", "b", "c", "c")), x = c(1, 2, 3, 4, 5, 6),
                  g = c(0, 0, 0, 1, 1, 1))
type <- function(formula) {
    detect_separation(multinom(formula, toy, maxit = 0), control = control)$complete
}
expect_true(type(y ~ x + I(x^2)))
expect_false(type(y ~ g))

## Ways of specifying the same data: matrix responses, stored model
## frames, zero weights, subsets, and missing values
wide <- reshape(alligators, idvar = c("lake", "gender", "size"), timevar = "foodchoice",
                direction = "wide")
counts <- as.matrix(wide[paste0("freq.", levels(alligators$foodchoice))])
colnames(counts) <- levels(alligators$foodchoice)
observed <- rowSums(counts) > 0
wide <- wide[observed, ]
counts <- counts[observed, ]
extra <- rbind(alligators, transform(alligators[1:3, ], freq = 100, lake = NA))
same <- suppressWarnings(list(
    multinom(counts ~ size + gender * lake, wide, maxit = 0),
    brmultinom(counts ~ size + gender * lake, wide, ref = 1, type = "ML", maxit = 1),
    multinom(food, alligators, weights = freq, maxit = 0, model = TRUE),
    brmultinom(food, alligators, weights = freq, type = "ML", maxit = 1,
               model = FALSE, x = FALSE),
    multinom(food, alligators, weights = freq, maxit = 0, subset = freq > 0),
    multinom(food, extra, weights = freq, maxit = 0),
    multinom(food, alligators[rep(seq_len(nrow(alligators)), alligators$freq), ], maxit = 0)))
for (i in seq_along(same)) {
    expect_equal(coef(detect_separation(same[[i]])), expected, info = i)
}
## The categories are numbered if the matrix response has no column names
unnamed <- detect_separation(suppressWarnings(
    multinom(unname(counts) ~ size + gender * lake, wide, maxit = 0)))
expect_equal(unname(coef(unnamed)), unname(expected))
expect_identical(unique(sub(":.*", "", names(coef(unnamed)))), as.character(2:5))
## Contrasts are taken from the fit
sums <- list(lake = "contr.sum", gender = "contr.sum")
sum_fit <- multinom(food, alligators, weights = freq, maxit = 0, contrasts = sums)
sum_br <- suppressWarnings(brmultinom(food, alligators, weights = freq, contrasts = sums,
                                      type = "ML", maxit = 1))
expect_equal(coef(detect_separation(sum_fit)), coef(detect_separation(sum_br)))
expect_true("Reptile:lake1" %in% names(coef(detect_separation(sum_fit))))

## Fits inside functions, with the weights in the calling environment
local_fit <- function(d) {
    w <- d$freq
    multinom(foodchoice ~ size + gender * lake, d, weights = w, maxit = 0)
}
expect_equal(coef(detect_separation(local_fit(alligators))), expected)

## Aliased parameters are identified in every category
aliased <- multinom(foodchoice ~ size + I(2 * (size == ">2.3")) + gender * lake, alligators,
                    weights = freq, maxit = 0)
aliased_sep <- detect_separation(aliased)
redundant <- grepl("I(2", names(coef(aliased_sep)), fixed = TRUE)
expect_true(all(aliased_sep$classification[redundant] == "aliased"))
expect_equal(coef(aliased_sep)[!redundant], expected)

## Control settings, and errors
## These are from the set-up that the two functions share, so they are run
## for one of them
detect <- detect_separation
expect_equal(detect(food_mult, tolerance = 1e-06)$control$tolerance, 1e-06)
expect_equal(detect(food_br, tolerance = 1e-06)$control$tolerance, 1e-06)
expect_error(detect(structure(food_mult, class = c("other", "multinom", "nnet"))),
             "'other' are not supported")
expect_error(detect(structure(food_br, class = c("other", class(food_br)))),
             "'other' are not supported")
sets <- cbind(a = c(1, 0, 1), b = c(1, 1, 0), c = c(0, 1, 0))
expect_error(detect_separation(multinom(sets ~ 1, censored = TRUE, maxit = 0)),
             "censored responses are not supported")
