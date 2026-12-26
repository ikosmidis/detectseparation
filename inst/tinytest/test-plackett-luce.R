## Plackett-Luce models fitted with PlackettLuce::PlackettLuce()
if (!requireNamespace("PlackettLuce", quietly = TRUE)) {
    exit_file("PlackettLuce is not available")
}
PlackettLuce <- PlackettLuce::PlackettLuce
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
detect_separation <- functions$detect_separation
classify <- detectseparation::classify_linear_combination
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
flags <- function(object) unname(object$classification)

## Constraint matrix from all possible sets at each choice in the
## rankings, with the parameters in the order of the coefficients
all_choices <- function(object) {
    rankings <- unclass(object$rankings)
    N <- ncol(rankings)
    ties <- object$ties
    adherence <- object$adherence[object$ranker]
    predictor <- function(set, a) {
        size <- numeric(max(ties))
        size[length(set)] <- 1
        c(a * (seq_len(N) %in% set) / length(set), size[ties[-1]])
    }
    rows <- list()
    for (i in seq_len(nrow(rankings))) {
        a <- if (is.null(adherence)) 1 else adherence[i]
        for (choice in seq_len(max(rankings[i, ]))) {
            chosen <- which(rankings[i, ] == choice)
            available <- which(rankings[i, ] >= choice)
            for (size in ties[ties <= length(available)]) {
                sets <- utils::combn(length(available), size)
                for (k in seq_len(ncol(sets))) {
                    rows[[length(rows) + 1]] <-
                        predictor(chosen, a) - predictor(available[sets[, k]], a)
                }
            }
        }
    }
    A <- unique(do.call("rbind", rows))
    A[rowSums(abs(A)) > 0, -1, drop = FALSE]
}

## Classifications when there are no ties. Item i can only be better than the
## first if there is a chain of items, each ranked above the next in
## some ranking, from i to the first item.
from_network <- function(rankings) {
    N <- ncol(rankings)
    above <- diag(N) > 0
    for (i in seq_len(N)) {
        for (j in seq_len(N)) {
            both <- rankings[, i] > 0 & rankings[, j] > 0
            above[i, j] <- above[i, j] || any(rankings[both, i] < rankings[both, j])
        }
    }
    for (k in seq_len(N)) {
        above <- above | outer(above[, k], above[k, ], "&")
    }
    ifelse(above[-1, 1] & above[1, -1], "finite",
           ifelse(above[-1, 1], "positive infinity",
                  ifelse(above[1, -1], "negative infinity", "indeterminate")))
}

simulate_rankings <- function(n_items, n_rankings, tied) {
    rankings <- t(replicate(n_rankings, {
        ranks <- integer(n_items)
        items <- sample(n_items, sample(2:n_items, 1))
        values <- sample(length(items), replace = tied)
        ranks[items] <- match(values, sort(unique(values)))
        ranks
    }))
    colnames(rankings) <- letters[seq_len(n_items)]
    ## Every item is ranked at least once
    if (all(colSums(rankings) > 0)) rankings else simulate_rankings(n_items, n_rankings, tied)
}

## No ties
set.seed(123)
separated <- logical()
for (r in 1:25) {
    rankings <- simulate_rankings(sample(3:6, 1), sample(3:7, 1), FALSE)
    fit <- quiet(PlackettLuce(rankings))
    result <- detect_separation(fit)
    connected <- PlackettLuce::connectivity(rankings, verbose = FALSE)$no == 1
    expect_identical(result$outcome, !connected, info = r)
    if (!any(result$classification == "aliased")) {
        expect_identical(flags(result), unname(from_network(rankings)), info = r)
    }
    separated[r] <- result$outcome
}
expect_true(any(separated) && any(!separated))

## Ties, with and without fixed adherence. The constraints used give the same
## results as all possible choices.
classifications <- character()
for (r in 1:25) {
    rankings <- simulate_rankings(sample(3:5, 1), sample(4:8, 1), TRUE)
    fit <- tryCatch(quiet(PlackettLuce(rankings, maxit = 3)), error = function(e) NULL)
    if (is.null(fit)) next
    if (r > 15) {
        fit$adherence <- runif(nrow(rankings), 0.2, 3)
        fit$ranker <- seq_len(nrow(rankings))
    }
    result <- detect_separation(fit)
    A <- all_choices(fit)
    expected <- detect_separation(A, rep(1, nrow(A)), family = binomial())
    expect_identical(result$outcome, expected$outcome, info = r)
    expect_identical(flags(result), flags(expected), info = r)
    expect_true(nrow(result$lp_x) <= nrow(A), info = r)
    classifications <- c(classifications, flags(result))
}
expect_true(all(c("finite", "positive infinity", "negative infinity") %in% classifications))

## Item a is always first. The estimates are finite with pseudo-rankings
## or a normal prior, but the results refer to maximum likelihood.
first <- rbind(c(a = 1, b = 2, c = 3, d = 4), c(1, 3, 2, 0), c(1, 0, 3, 2), c(1, 2, 0, 3))
fit <- PlackettLuce(first)
normal <- PlackettLuce(first, normal = list(mu = rep(0, 4), Sigma = diag(4)))
for (name in names(functions)) {
    detect <- functions[[name]]
    for (control in list(list(), list(implementation = "lpSolveAPI"))) {
        result <- detect(fit, control = control)
        expect_identical(class(result), name)
        expect_true(result$outcome)
        expect_equal(coef(result), c(b = -Inf, c = -Inf, d = -Inf))
        expect_equal(coef(classify(result, c(b = 1, d = -1))), 0)
        expect_equal(coef(classify(result, c(d = -1))), Inf)
    }
    expect_equal(coef(detect(normal)), coef(result))
    expect_identical(result$family$family, "Plackett-Luce")
    expect_identical(result$family$link, "log")
    expect_null(detect(fit, control = list(classify = FALSE))$coefficients)
    ## Not supported
    expect_error(detect(fit, tolerance = 1), "unused arguments: tolerance")
    expect_error(detect(structure(fit, class = c("other", "PlackettLuce"))),
                 "'other' are not supported")
    adherence <- fit
    adherence$gamma <- list(shape = 10, rate = 10)
    expect_error(detect(adherence), "estimated adherence are not supported")
}
expect_stdout(print(result), "Family: Plackett-Luce \\| Link: log")
expect_stdout(print(classify(result, c(b = 1))), "Family: Plackett-Luce \\| Link: log")

## Two clusters connected only by "A beats C". The estimates of the worths
## of C and D relative to those of A and B are zero (Turner et al., 2020,
## Section 3.3).
clusters <- rbind(c(A = 1, B = 2, C = 0, D = 0), c(2, 1, 0, 0), c(0, 0, 1, 2),
                  c(0, 0, 2, 1), c(1, 0, 2, 0))
clusters_sep <- detect_separation(PlackettLuce(clusters))
expect_equal(coef(clusters_sep), c(B = 0, C = -Inf, D = -Inf))
expect_equal(coef(classify(clusters_sep, c(B = -1, C = 1))), -Inf)
expect_equal(coef(classify(clusters_sep, c(B = -1, D = 1))), -Inf)
expect_equal(coef(classify(clusters_sep, c(C = 1, D = -1))), 0)
## Without that ranking, the clusters are not connected, and only ratios of
## worths within clusters are estimable
disconnected_sep <- detect_separation(PlackettLuce(clusters[-5, ]))
expect_false(disconnected_sep$outcome)
expect_identical(flags(classify(disconnected_sep, c(C = 1))), "aliased")
expect_equal(coef(classify(disconnected_sep, c(C = 1, D = -1))), 0)

## Complete and quasi-complete separation
type <- list(separation_type = TRUE)
expect_false(detect_separation(fit, control = type)$complete)
expect_true(detect_separation(PlackettLuce(first[c(1, 1), ]), control = type)$complete)

## Weights, grouped rankings, and the scale of the adherence make no difference
expect_equal(coef(detect_separation(PlackettLuce(first, weights = 1:4))), coef(result))
grouped <- PlackettLuce::group(PlackettLuce::as.rankings(first), index = c(1, 1, 2, 2))
expect_equal(coef(detect_separation(PlackettLuce(grouped))), coef(result))
expect_equal(coef(detect_separation(quiet(PlackettLuce(first, adherence = c(1, 2, 3, 4))))),
             coef(result))

## Paired comparisons give the same results as a logistic regression
pairs <- rbind(c(a = 1, b = 2, c = 0), c(1, 0, 2), c(0, 1, 2), c(0, 2, 1))
differences <- cbind(b = c(-1, 0, 1, -1), c = c(0, -1, -1, 1))
expect_identical(detect_separation(PlackettLuce(pairs))$classification,
                 detect_separation(differences, rep(1, 4), family = binomial())$classification)

## With ties, all estimates can be finite when the network is not
## strongly connected...
not_connected <- rbind(c(a = 1, b = 2, c = 0), c(2, 1, 0), c(1, 0, 2), c(1, 0, 1))
expect_equal(PlackettLuce::connectivity(not_connected, verbose = FALSE)$no, 2)
expect_equal(coef(detect_separation(PlackettLuce(not_connected))), c(b = 0, c = 0, tie2 = 0))
## ... and estimates can be infinite when it is, here because the only
## comparison of three items is a tie
connected <- rbind(c(a = 1, b = 2, c = 0), c(2, 1, 0), c(0, 1, 2), c(0, 2, 1),
                   c(1, 1, 0), c(1, 1, 1))
expect_equal(PlackettLuce::connectivity(connected, verbose = FALSE)$no, 1)
expect_equal(coef(detect_separation(quiet(PlackettLuce(connected, maxit = 3)))),
             c(b = 0, c = 0, tie2 = 0, tie3 = Inf))
