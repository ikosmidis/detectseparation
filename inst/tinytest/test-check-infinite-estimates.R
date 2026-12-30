data("endometrial", package = "detectseparation")

endometrial_ml <- glm(HG ~ NV + PI + EH, data = endometrial, family = binomial("logit"))
inf_check <- check_infinite_estimates(endometrial_ml)

## NV is infinite
expect_true(max(diff(inf_check[, "NV"])) > 1e+06)

## The limits of the y axis are from the series that vary less than `tol`,
## or from all finite ratios if there are none
grDevices::pdf(NULL)
expect_silent(plot(inf_check))
expect_silent(plot(inf_check, tol = 0))
invisible(grDevices::dev.off())
expect_error(plot(structure(matrix(NA_real_, 3, 2), class = "inf_check")),
             "No finite standard-error ratios to plot")

## The same post-fit diagnostic applies to Poisson fits, preserving the
## original response, prior weights, offsets, and coefficient names.
poisson_ml <- glm(y ~ group + offset(off), weights = w,
                  data = data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1),
                                    w = c(1, 2, 1, 2), off = c(0.1, -0.2, 0.3, -0.4)),
                  family = poisson())
expect_silent(poisson_check <- check_infinite_estimates(poisson_ml, nsteps = 12))
expect_identical(class(poisson_check), "inf_check")
expect_equal(dim(poisson_check), c(12L, 2L))
expect_equal(colnames(poisson_check), names(coef(poisson_ml)))
expect_equal(unname(poisson_check[1, ]), c(1, 1))
expect_true(poisson_check[12, "group"] > 1e+06)
expect_true(max(poisson_check[, "(Intercept)"]) < 2)

## When both groups have positive counts, the ratios stabilize.
finite_ml <- update(poisson_ml,
                     data = data.frame(y = c(1, 3, 2, 4), group = c(0, 0, 1, 1),
                                       w = c(1, 2, 1, 2), off = c(0.1, -0.2, 0.3, -0.4)))
expect_silent(finite_check <- check_infinite_estimates(finite_ml, nsteps = 12))
expect_true(all(is.finite(finite_check)))
expect_true(max(finite_check) < 2)
expect_equal(unname(finite_check[12, ]), unname(finite_check[6, ]))

## The limiting standard errors agree with the Poisson information, whose
## two fitted group totals are the weighted observed totals, 7 and 10.
first <- suppressWarnings(update(finite_ml,
                                  control = list(maxit = 1, epsilon = .Machine$double.eps)))
expect_equal(unname(finite_check[12, ] * summary(first)$coefficients[, "Std. Error"]),
             c(1 / sqrt(7), sqrt(1 / 7 + 1 / 10)))

## The diagnostic remains available when an intercept-only rate tends to zero.
zero_ml <- glm(y ~ 1, data = data.frame(y = rep(0, 4)), family = poisson())
expect_silent(zero_check <- check_infinite_estimates(zero_ml, nsteps = 12))
expect_equal(dim(zero_check), c(12L, 1L))
expect_true(zero_check[12, 1] > 1e+04)

## The quasi families give the same ratios as the corresponding models, also
## when the estimated dispersion tends to zero
complete <- data.frame(y = c(0, 0, 0, 1, 1, 1), x = 1:6)
quasi_fits <- list(
    list(HG ~ NV + PI + EH, endometrial, binomial(), quasibinomial()),
    list(y ~ x, complete, binomial(), quasibinomial()),
    list(y ~ x > 3, transform(complete, y = c(1, 3, 2, 0, 0, 0)), poisson(), quasipoisson()),
    list(y ~ 1, data.frame(y = rep(0, 4)), poisson(), quasipoisson()))
for (i in seq_along(quasi_fits)) {
    ## do.call() stores the data in the call, which is evaluated again in the refits
    fits <- lapply(quasi_fits[[i]][3:4], function(family) {
        suppressWarnings(do.call("glm", list(quasi_fits[[i]][[1]], family = family,
                                             data = quasi_fits[[i]][[2]])))
    })
    expect_silent(quasi_check <- check_infinite_estimates(fits[[2]], nsteps = 15))
    expect_equal(quasi_check, check_infinite_estimates(fits[[1]], nsteps = 15), info = i)
    expect_true(max(quasi_check) > 1e+06, info = i)
}

## Families outside the supported response models still receive a warning.
other <- glm(y ~ group, data = data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1)),
             family = gaussian())
expect_warning(check_infinite_estimates(other, nsteps = 2),
               "binomial-, Poisson-, or multinomial-response models")

## At least one refit is needed
expect_error(check_infinite_estimates(finite_ml, nsteps = 0), "nsteps >= 1")

## Fits from the brglm package cannot be refitted by setting `control`
if (requireNamespace("brglm", quietly = TRUE)) {
    reduced_bias_fit <- suppressWarnings(brglm::brglm(HG ~ NV + PI + EH, data = endometrial,
                                                      family = binomial()))
    expect_error(check_infinite_estimates(reduced_bias_fit),
                 "objects of class 'brglm' are not supported", fixed = TRUE)
}

## The results of the detection methods have classifications in place of
## estimates
for (method in c("detect_separation", "detect_infinite_estimates")) {
    expect_error(check_infinite_estimates(update(endometrial_ml, method = method)),
                 paste0("objects of class '", method, "' are not supported"), fixed = TRUE)
}

## Separation is about the maximum likelihood estimates, so the ratios do not
## depend on how the original model was fitted
if (requireNamespace("brglm2", quietly = TRUE)) {
    ## do.call() stores the settings in the call, which is evaluated again in the refits
    refit_check <- function(method, ...) {
        fit <- suppressWarnings(do.call("glm", list(HG ~ NV + PI + EH, data = endometrial,
                                                    family = binomial(),
                                                    method = getExportedValue("brglm2", method), ...)))
        check_infinite_estimates(fit)
    }
    settings <- list(list("brglmFit"), list("brglmFit", type = "ML"),
                     list("brglmFit", control = list(type = "AS_median")),
                     list("mdyplFit"))
    for (i in seq_along(settings)) {
        expect_equal(do.call("refit_check", settings[[i]]), inf_check, info = i)
    }
}

## The ratios for multinomial fits have the names of the parameters they
## refer to. Category "c" is never observed when g = 1, so only c:g has an
## infinite estimate. The numbers of variables and of nonreference
## categories are equal in some of the models, and different in others.
if (requireNamespace("brglm2", quietly = TRUE)) {
    toy <- expand.grid(x = 0:1, g = 0:1, y = factor(c("a", "b", "c")))
    toy$w <- c(6, 4, 5, 5, 4, 6, 6, 4, 5, 5, 0, 0)
    ## do.call() stores the data in the call, which is evaluated again in the refits
    fit_toy <- function(method, formula, ...) {
        suppressWarnings(do.call(method, list(formula, data = toy, weights = quote(w),
                                              type = "ML", ...)))
    }
    fits <- list(fit_toy(brglm2::brmultinom, y ~ g, ref = "a"),
                 fit_toy(brglm2::brmultinom, y ~ g + x, ref = "a"),
                 fit_toy(brglm2::brmultinom, y ~ x + g, ref = "b"),
                 fit_toy(brglm2::brmultinom, y ~ g * x, ref = "c"),
                 fit_toy(brglm2::bracl, y ~ g),
                 fit_toy(brglm2::bracl, y ~ g + x))
    for (i in seq_along(fits)) {
        multinomial_check <- check_infinite_estimates(fits[[i]], nsteps = 15)
        separation <- detect_separation(fits[[i]])
        expect_identical(colnames(multinomial_check), names(coef(separation)), info = i)
        expect_equal(dim(multinomial_check), c(15L, length(coef(separation))), info = i)
        ## The ratios grow for the infinite estimates only
        expect_true(separation$outcome, info = i)
        expect_identical(multinomial_check[15, ] > 100,
                         separation$classification != "finite", info = i)
    }
    ## Bias-reduced fits give the same ratios
    for (i in c(1, 5)) {
        reduced_bias <- suppressWarnings(update(fits[[i]], type = "AS_mean"))
        expect_equal(check_infinite_estimates(reduced_bias, nsteps = 15),
                     check_infinite_estimates(fits[[i]], nsteps = 15), info = i)
    }
    reference_a <- check_infinite_estimates(fits[[2]], nsteps = 15)
    expect_identical(colnames(reference_a)[reference_a[15, ] > 100], "c:g")
}

## Fits from VGAM::vglm(). As above, category "c" is never observed when
## g = 1
if (requireNamespace("VGAM", quietly = TRUE)) {
    counts <- expand.grid(x = 0:1, g = 0:1, y = factor(c("a", "b", "c"), ordered = TRUE))
    counts$w <- c(6, 4, 5, 5, 4, 6, 6, 4, 5, 5, 0, 0)
    counts <- counts[counts$w > 0, ]
    ## do.call() stores the data in the call, which is evaluated again in the refits
    fit_vglm <- function(family, formula = y ~ g + x, ...) {
        suppressWarnings(do.call(VGAM::vglm, list(formula, family = family, data = counts,
                                                  weights = quote(w), ...)))
    }
    families <- list(VGAM::multinomial(), VGAM::multinomial(refLevel = 1), VGAM::acat(),
                     VGAM::sratio(), VGAM::cratio(link = "probitlink"))
    for (i in seq_along(families)) {
        fit <- fit_vglm(families[[i]])
        vglm_check <- check_infinite_estimates(fit, nsteps = 15)
        separation <- detect_separation(fit)
        expect_identical(class(vglm_check), "inf_check", info = i)
        expect_identical(colnames(vglm_check), names(coef(separation)), info = i)
        expect_equal(dim(vglm_check), c(15L, length(coef(separation))), info = i)
        expect_equal(unname(vglm_check[1, ]), rep(1, ncol(vglm_check)), info = i)
        ## The ratios grow for the infinite estimates only
        expect_true(separation$outcome, info = i)
        expect_identical(unname(vglm_check[15, ] > 100),
                         unname(separation$classification != "finite"), info = i)
    }
    ## The family is not checked. Cumulative link models are not supported
    ## by detect_separation()
    cumulative_fit <- fit_vglm(VGAM::cumulative(), y ~ g)
    expect_error(detect_separation(cumulative_fit), "family 'cumulative' are not supported")
    cumulative_check <- check_infinite_estimates(cumulative_fit, nsteps = 15)
    expect_identical(colnames(cumulative_check)[cumulative_check[15, ] > 100], "g:2")

    ## The ratios do not depend on the number of iterations and the
    ## tolerance of the fit, however they are set
    plain <- check_infinite_estimates(fit_vglm(VGAM::sratio()), nsteps = 15)
    in_control <- fit_vglm(VGAM::sratio(), control = VGAM::vglm.control(epsilon = 0.01, maxit = 3))
    expect_equal(check_infinite_estimates(in_control, nsteps = 15), plain)
    in_dots <- fit_vglm(VGAM::sratio(), epsilon = 0.01, maxit = 3)
    expect_equal(check_infinite_estimates(in_dots, nsteps = 15), plain)

    ## Covariates that vary by category are kept in the refits. All
    ## estimates are finite here, so the last standard errors are those of
    ## the fit
    set.seed(1)
    price <- matrix(round(rexp(180), 1), 60)
    choices <- data.frame(mode = factor(max.col(-price - log(rexp(180)))),
                          price = price[, 1] - price[, 3],
                          p1 = price[, 1] - price[, 3], p2 = price[, 2] - price[, 3])
    xij_fit <- do.call(VGAM::vglm, list(mode ~ price, data = choices,
                                        family = VGAM::multinomial(parallel = TRUE ~ price - 1),
                                        xij = list(price ~ p1 + p2), form2 = ~ price + p1 + p2))
    expect_false(detect_separation(xij_fit)$outcome)
    xij_check <- check_infinite_estimates(xij_fit, nsteps = 12)
    first <- suppressWarnings(update(xij_fit, maxit = 1))
    expect_equal(unname(xij_check[12, ]) * sqrt(diag(VGAM::vcov(first))),
                 sqrt(diag(VGAM::vcov(xij_fit))), tolerance = 1e-04)

    ## Objects of classes that extend "vglm" are an error
    smooth <- suppressWarnings(VGAM::vgam(y ~ g, VGAM::sratio(), counts, weights = w))
    expect_error(check_infinite_estimates(smooth), "'vgam' are not supported")
    expect_error(check_infinite_estimates(xij_fit, nsteps = 0), "nsteps >= 1")
}

## Fits from mlogit::mlogit(). Choices among four alternatives, with price
## and direct varying by alternative. One alternative is missing for every
## other individual in the second and the third data set
if (requireNamespace("mlogit", quietly = TRUE)) {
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
    ## do.call() stores the data in the call, which is evaluated again in the refits
    fit_mlogit <- function(d, ...) {
        suppressWarnings(do.call(mlogit::mlogit, list(ch ~ price + direct | inc, data = d,
                                                      idx = c("id", "alt"), ...)))
    }
    choices <- list(simulate_choices(1, FALSE), simulate_choices(1, TRUE),
                    simulate_choices(3, TRUE), simulate_choices(5, FALSE))
    outcomes <- logical()
    for (i in seq_along(choices)) {
        fit <- fit_mlogit(choices[[i]])
        mlogit_check <- check_infinite_estimates(fit, nsteps = 15)
        separation <- detect_separation(fit)
        outcomes <- c(outcomes, separation$outcome)
        expect_identical(class(mlogit_check), "inf_check", info = i)
        expect_identical(colnames(mlogit_check), names(coef(separation)), info = i)
        expect_equal(dim(mlogit_check), c(15L, length(coef(separation))), info = i)
        expect_equal(unname(mlogit_check[1, ]), rep(1, ncol(mlogit_check)), info = i)
        ## The ratios grow for the infinite estimates only
        expect_identical(unname(mlogit_check[15, ] > 100),
                         unname(separation$classification != "finite"), info = i)
    }
    expect_identical(outcomes, c(FALSE, TRUE, TRUE, TRUE))

    ## The number of iterations of the fit does not change the ratios
    expect_equal(check_infinite_estimates(fit_mlogit(choices[[4]], iterlim = 3), nsteps = 15),
                 mlogit_check)

    ## There are no ratios for parameters that are held fixed
    held <- fit_mlogit(choices[[1]], constPar = c(price = -1))
    held_check <- check_infinite_estimates(held, nsteps = 5)
    expect_identical(colnames(held_check), setdiff(names(held$coefficients), "price"))
    expect_true(all(is.finite(held_check)))

    expect_error(check_infinite_estimates(held, nsteps = 0), "nsteps >= 1")
}
