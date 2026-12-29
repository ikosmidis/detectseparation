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
