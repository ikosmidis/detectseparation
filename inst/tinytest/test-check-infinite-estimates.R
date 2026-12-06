data("endometrial", package = "detectseparation")

endometrial_ml <- glm(HG ~ NV + PI + EH, data = endometrial, family = binomial("logit"))
inf_check <- check_infinite_estimates(endometrial_ml)

## NV is infinite
expect_true(max(diff(inf_check[, "NV"])) > 1e+06)

## Make sure a plot method is available for inf_check objects
expect_true("plot.inf_check" %in% methods(class = "inf_check"))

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

## Families outside the supported response models still receive a warning.
other <- glm(y ~ group, data = data.frame(y = c(1, 3, 0, 0), group = c(0, 0, 1, 1)),
             family = gaussian())
expect_warning(check_infinite_estimates(other, nsteps = 2),
               "binomial-, Poisson-, or multinomial-response models")
