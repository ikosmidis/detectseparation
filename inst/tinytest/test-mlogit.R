if (!requireNamespace("mlogit", quietly = TRUE)) {
    exit_file("mlogit is required")
}
classify <- detectseparation::classify_linear_combination
functions <- list(detect_separation = detectseparation::detect_separation,
                  detect_infinite_estimates = detectseparation::detect_infinite_estimates)
detect_separation <- functions$detect_separation
## The estimates are not used, so the models are only set up, unless stated
## otherwise
setup <- function(formula, data, ...) {
    call <- match.call()
    call[[1L]] <- quote(mlogit::mlogit)
    call$idx <- c("id", "alt")
    call$iterlim <- 0
    ## The default method for models other than logit inverts a matrix that is
    ## singular for some of the data sets here, even without iterations
    call$method <- "bhhh"
    if (!is.null(call$constPar)) {
        ## mlogit() does not look for it where it is called from
        call$constPar <- eval(call$constPar, parent.frame())
    }
    eval(call, parent.frame())
}
flags <- function(object) object$classification
## The cone from a matrix of alternatives by parameters, one comparison at a time
by_hand <- function(x, chosen, id, ...) {
    A <- NULL
    for (i in unique(id)) {
        for (k in which(id == i & !chosen)) {
            A <- rbind(A, x[id == i & chosen, ] - x[k, ])
        }
    }
    colnames(A) <- colnames(x)
    detect_separation(A, rep(1, nrow(A)), family = binomial(), ...)
}

## Choices with alternative-specific (price, direct) and individual-specific
## (inc) covariates. If vary, one alternative is missing for every other
## individual
simulate_choices <- function(seed, vary, n = 14) {
    set.seed(seed)
    d <- expand.grid(alt = c("bus", "car", "rail", "walk"), id = seq_len(n))
    d$inc <- round(rnorm(n), 1)[d$id]
    d$price <- round(rexp(nrow(d)), 1)
    d$direct <- rbinom(nrow(d), 1, 0.4)
    if (vary) {
        first <- ave(runif(nrow(d)), d$id, FUN = rank) == 1
        d <- d[!(first & d$id %% 2 == 0), ]
    }
    utility <- -d$price + 1.5 * d$direct - log(rexp(nrow(d)))
    d$ch <- utility == ave(utility, d$id, FUN = max)
    d
}
model_matrix <- function(d) {
    dummies <- outer(as.character(d$alt), c("car", "rail", "walk"), "==") + 0
    out <- cbind(dummies, d$price, d$direct, dummies * d$inc)
    colnames(out) <- c(paste0("(Intercept):", c("car", "rail", "walk")), "price", "direct",
                       paste0("inc:", c("car", "rail", "walk")))
    out
}
seen <- character()
for (vary in c(FALSE, TRUE)) {
    for (seed in 1:8) {
        info <- paste("vary", vary, "seed", seed)
        d <- simulate_choices(seed, vary)
        fit <- setup(ch ~ price + direct | inc, d)
        expected <- by_hand(model_matrix(d), d$ch, d$id)
        seen <- c(seen, flags(expected))
        for (detect in functions) {
            result <- detect(fit)
            expect_identical(flags(result), flags(expected), info = info)
            expect_identical(names(coef(result)), names(coef(fit)), info = info)
            expect_identical(result$outcome, expected$outcome, info = info)
        }
        result <- detect_separation(fit, control = list(implementation = "lpSolveAPI",
                                                        separation_type = TRUE))
        expected <- by_hand(model_matrix(d), d$ch, d$id, control = list(separation_type = TRUE))
        expect_identical(flags(result), flags(expected), info = info)
        expect_identical(result$complete, expected$complete, info = info)
    }
}
## The data sets above have estimates of all types
expect_true(all(c("finite", "positive infinity", "negative infinity", "indeterminate") %in% seen))

## The availability of the alternatives matters. The bus is the cheapest
## alternative, and is chosen whenever it is available
d <- expand.grid(alt = c("bus", "car", "rail"), id = 1:4)
d$price <- c(1, 2, 3, 1, 3, 2, 1, 2, 3, 1, 3, 2)
d$ch <- d$alt == rep(c("bus", "bus", "car", "rail"), each = 3)
without <- d[!(d$alt == "bus" & d$id > 2), ]
expect_identical(flags(detect_separation(setup(ch ~ price | 0, d))), c(price = "finite"))
expect_identical(flags(detect_separation(setup(ch ~ price | 0, without))),
                 c(price = "negative infinity"))

## Only individual-specific covariates: the same results as multinom()
if (requireNamespace("nnet", quietly = TRUE) && requireNamespace("brglm2", quietly = TRUE)) {
    data("alligators", package = "brglm2")
    alligators <- alligators[alligators$freq > 0, ]
    food <- nnet::multinom(foodchoice ~ size + lake, weights = freq, data = alligators,
                           subset = gender == "Male", maxit = 0, trace = FALSE)
    males <- subset(alligators, gender == "Male")
    categories <- levels(males$foodchoice)
    long <- males[rep(seq_len(nrow(males)), each = length(categories)), ]
    long$id <- rep(seq_len(nrow(males)), each = length(categories))
    long$alt <- factor(rep(categories, nrow(males)), levels = categories)
    long$ch <- long$alt == long$foodchoice
    food_mlogit <- setup(ch ~ 0 | size + lake, long, weights = freq)
    expected <- flags(detect_separation(food))
    names(expected) <- sub("^([^:]*):(.*)$", "\\2:\\1", names(expected))
    for (detect in functions) {
        result <- detect(food_mlogit)
        expect_true(result$outcome)
        expect_identical(flags(result)[names(expected)], expected)
    }
    expect_equal(coef(classify(result, c("lakeTrafford:Reptile" = 1, "lakeOklawaha:Reptile" = -1))),
                 coef(classify(detect_separation(food),
                               c("Reptile:lakeTrafford" = 1, "Reptile:lakeOklawaha" = -1))))
}

## Two alternatives: logistic regression without intercept on the
## differences between the covariates
set.seed(3)
two <- expand.grid(alt = c("a", "b"), id = 1:12)
two$price <- round(rnorm(24), 1)
two$fast <- rep(c(0, 1), 12) * rbinom(12, 1, 0.3)[two$id]
b_chosen <- two$fast[two$alt == "b"] == 1 | rep(c(TRUE, FALSE), 6)
two$ch <- ifelse(two$alt == "b", b_chosen[two$id], !b_chosen[two$id])
differences <- two[two$alt == "b", c("price", "fast")] - two[two$alt == "a", c("price", "fast")]
binary <- glm(b_chosen ~ 0 + price + fast, family = binomial(), data = differences,
              method = "detect_separation")
expect_identical(flags(binary), c(price = "finite", fast = "positive infinity"))
expect_identical(flags(detect_separation(setup(ch ~ price + fast | 0, two))), flags(binary))

## The components of the result, and the printed family
d <- simulate_choices(1, vary = TRUE)
fit <- setup(ch ~ price + direct | inc, d)
result <- detect_separation(fit)
expect_identical(class(result), "detect_separation")
expect_true(all(result$lp_y == 1))
expect_identical(result$family$family, "multinomial")
expect_identical(result$family$link, "logit")
expect_identical(colnames(result$lp_x), names(coef(fit)))
expect_equal(nrow(result$lp_x), nrow(unique(result$lp_x)))
expect_stdout(print(result), "Family: multinomial \\| Link: logit")
expect_stdout(print(classify(result, c(price = 1))), "Family: multinomial \\| Link: logit")

## Converged fits give the same results, with other ways to supply the data
set.seed(10)
many <- simulate_choices(5, vary = TRUE, n = 60)
converged <- mlogit::mlogit(ch ~ price + direct | inc, data = many, idx = c("id", "alt"))
expect_false(detect_separation(converged)$outcome)
expect_identical(flags(detect_separation(converged)),
                 flags(detect_separation(setup(ch ~ price + direct | inc, many))))
shuffled <- d[sample(nrow(d)), ]
expect_identical(flags(detect_separation(setup(ch ~ price + direct | inc, shuffled))), flags(result))

## Another reference alternative: contrasts are the same
other <- detect_separation(setup(ch ~ price + direct | inc, d, reflevel = "walk"))
expect_identical(flags(other)[c("price", "direct")], flags(result)[c("price", "direct")])
expect_equal(coef(classify(other, c("inc:car" = 1, "inc:rail" = -1))),
             coef(classify(result, c("inc:car" = 1, "inc:rail" = -1))))
expect_equal(coef(other)[["inc:bus"]], -coef(result)[["inc:walk"]])

## Aliased parameters
aliased <- detect_separation(setup(ch ~ price + direct + I(2 * price) | inc, d))
expect_identical(flags(aliased)[["I(2 * price)"]], "aliased")
expect_identical(flags(aliased)[names(flags(result))], flags(result))

## Choice sets with zero weight are not used
d$w <- ifelse(d$id <= 3, 0, d$id)
expect_identical(flags(detect_separation(setup(ch ~ price + direct | inc, d, weights = w))),
                 flags(detect_separation(setup(ch ~ price + direct | inc, d[d$w > 0, ]))))

## All estimates are resolved with thousands of constraints. No traveller in
## group "both" chose the bus.
data("ModeCanada", package = "mlogit")
travellers <- transform(as.data.frame(ModeCanada),
                        group = factor((urban == 2) + 2 * (income == 70),
                                       labels = c("neither", "urban", "income", "both")))
transport <- mlogit::mlogit(choice ~ cost + freq + ovt | group, data = travellers,
                            idx = c("case", "alt"), iterlim = 0)
for (implementation in c("ROI", "lpSolveAPI")) {
    control <- list(implementation = implementation)
    expect_silent(detect_separation(transport, control = control))
    result <- suppressWarnings(detect_separation(transport, control = control))
    expect_identical(names(which(flags(result) == "negative infinity")), "groupboth:bus",
                     info = implementation)
    expect_equal(sum(flags(result) == "finite"), 14, info = implementation)
    contrast <- suppressWarnings(classify(result, c("groupboth:bus" = 1, "groupboth:car" = -1)))
    expect_equal(coef(contrast), -Inf, info = implementation)
}

## Rankings of the alternatives are sequences of choices
data("Game", package = "mlogit")
games <- mlogit::dfidx(Game[1:15, ], varying = 1:12, choice = "ch", ranked = TRUE,
                       idnames = c("chid", "alt"))
ranked <- mlogit::mlogit(ch ~ own | 0, data = games, iterlim = 0)
wide <- Game[1:15, ]
platforms <- sub("^ch\\.", "", grep("^ch\\.", names(wide), value = TRUE))
exploded <- do.call("rbind", lapply(seq_len(nrow(wide)), function(i) {
    ranks <- unlist(wide[i, paste0("ch.", platforms)])
    own <- unlist(wide[i, paste0("own.", platforms)])
    do.call("rbind", lapply(seq_len(length(ranks) - 1L), function(r) {
        data.frame(own = own[ranks >= r], chosen = ranks[ranks >= r] == r,
                   id = paste(i, r))
    }))
}))
x <- outer(rownames(exploded), 1, function(a, b) exploded$own)
dimnames(x) <- list(NULL, "own")
expect_identical(flags(detect_separation(ranked)), flags(by_hand(x, exploded$chosen, exploded$id)))

## Multinomial probit models with fixed covariance have the
## classifications of the multinomial logit model. The values here are for
## independent errors with equal variances
fixed <- c(car.car = 1, car.rail = 0.5, rail.rail = sqrt(3) / 2)
for (seed in 1:4) {
    d3 <- subset(simulate_choices(seed, vary = FALSE, n = 12), alt != "walk")
    d3$alt <- factor(d3$alt)
    d3$ch <- d3$price - d3$direct == ave(d3$price - d3$direct, d3$id, FUN = min)
    ## No ties between the alternatives
    d3 <- d3[ave(d3$ch + 0, d3$id, FUN = sum) == 1, ]
    logit <- setup(ch ~ price + direct | 0, d3)
    probit <- setup(ch ~ price + direct | 0, d3, probit = TRUE, constPar = fixed, R = 5)
    for (detect in functions) {
        result <- detect(probit)
        expect_identical(flags(result), flags(detect(logit)), info = paste("probit", seed))
        expect_identical(result$family$link, "probit")
    }
}
expect_true(result$outcome)

## Control settings, and errors
three <- subset(simulate_choices(5, vary = FALSE, n = 60), alt != "walk")
three$alt <- factor(three$alt)
three$ch <- three$price == ave(three$price, three$id, FUN = min)
three <- three[ave(three$ch + 0, three$id, FUN = sum) == 1, ]
several <- three
several$ch[several$id == several$id[1]] <- TRUE
for (detect in functions) {
    expect_equal(detect(fit, tolerance = 1e-06)$control$tolerance, 1e-06)
    expect_error(detect(structure(fit, class = c("other", class(fit)))),
                 "'other' are not supported")
    expect_error(detect(setup(ch ~ price | 0, three, probit = TRUE, R = 5)),
                 "all covariance parameters are held fixed")
    expect_error(detect(setup(ch ~ price | 0, three, probit = TRUE, R = 5, constPar = fixed[-3])),
                 "all covariance parameters are held fixed")
    expect_error(detect(setup(ch ~ price | 0, three, nests = list(a = "bus", b = c("car", "rail")),
                              un.nest.el = TRUE)),
                 "nested, heteroscedastic, and mixed logit")
    expect_error(detect(setup(ch ~ price | 0, three, heterosc = TRUE)),
                 "nested, heteroscedastic, and mixed logit")
    ## The random parameter with distribution "zbu" has no other parameters
    for (distribution in c("n", "zbu")) {
        expect_error(detect(setup(ch ~ price | 0, three, rpar = c(price = distribution), R = 5)),
                     "nested, heteroscedastic, and mixed logit")
    }
    expect_error(detect(setup(ch ~ price + direct | 0, three, constPar = c(price = -1))),
                 "regression parameters held fixed")
    expect_error(detect(setup(ch ~ price | 0, several)), "exactly one chosen alternative")
}
