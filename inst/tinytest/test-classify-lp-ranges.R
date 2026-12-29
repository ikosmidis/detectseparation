## The internal functions have no default tolerance, which comes from the
## control settings. This is the tolerance for the tests in this file.
with_tolerance <- function(f, default) function(..., tolerance = default) f(..., tolerance = tolerance)
classify <- with_tolerance(detectseparation:::.classify_lp_ranges, 1e-04)

## Exact ranges distinguish all four classifications. Both bounds are
## needed: a bound that is not usable is NA, and the classification is then
## unresolved.
ranges <- rbind(finite = c(0, 0), positive = c(0, 2), negative = c(-3, 0),
                indeterminate = c(-1, 1), missing_minimum = c(NA, 1),
                missing_maximum = c(-1, NA), missing_both = c(NA, NA))
colnames(ranges) <- c("lower", "upper")
lp <- list(normalized_ranges = ranges)
expect_silent(out <- classify(lp))
expect_identical(names(out), c("flags", "classification"))
expect_equal(out$flags, setNames(c(0, Inf, -Inf, rep(NA_real_, 4)), rownames(ranges)))
expect_equal(out$classification,
             setNames(c("finite", "positive infinity", "negative infinity",
                        "indeterminate", rep("unresolved", 3)), rownames(ranges)))

## Tolerance is applied to normalized bounds, including at the threshold.
thresholds <- list(normalized_ranges = rbind(small = c(-1e-6, 1e-6),
                                             threshold = c(-1e-4, 1e-4),
                                             positive = c(0, 1.01e-4),
                                             negative = c(-1.01e-4, 0)),
                   status = matrix(0L, 4L, 2L))
colnames(thresholds$normalized_ranges) <- c("lower", "upper")
expect_equal(unname(classify(thresholds)$classification),
             c("finite", "finite", "positive infinity", "negative infinity"))
expect_equal(unname(classify(thresholds, tolerance = 1e-7)$classification),
             c("indeterminate", "indeterminate", "positive infinity", "negative infinity"))

## The reported bounds and scale can overflow or underflow.
scaled <- list(ranges = rbind(tiny = c(0, 0), large = c(0, Inf),
                             negative = c(-6, 0), zero = c(0, 0)),
               status = matrix(0L, 4L, 2L), scale = c(0, Inf, 6, 0),
               normalized_ranges = rbind(tiny = c(0, 1), large = c(0, 1),
                                         negative = c(-1, 0), zero = c(0, 0)))
colnames(scaled$normalized_ranges) <- c("lower", "upper")
expect_equal(unname(classify(scaled)$flags), c(Inf, Inf, -Inf, 0))
expect_equal(unname(classify(scaled)$classification),
             c("positive infinity", "positive infinity", "negative infinity", "finite"))
## Empty requests retain the result structure without adding a classification.
empty <- list(normalized_ranges = matrix(numeric(), 0L, 2L,
                                         dimnames = list(NULL, c("lower", "upper"))),
              status = matrix(integer(), 0L, 2L))
expect_equal(classify(empty), list(flags = numeric(), classification = character()))
