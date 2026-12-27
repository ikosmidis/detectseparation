## The internal functions have no default tolerance, which comes from the
## control settings. This is the tolerance for the tests in this file.
with_tolerance <- function(f, default) function(..., tolerance = default) f(..., tolerance = tolerance)
classify <- with_tolerance(detectseparation:::.classify_lp_ranges, 1e-04)

## Exact ranges distinguish all four classifications. Both bounds must be
## usable: a failed solve is unresolved even if it returned a finite value.
ranges <- rbind(finite = c(0, 0), positive = c(0, 2), negative = c(-3, 0),
                indeterminate = c(-1, 1), failed_minimum = c(0, 1),
                failed_maximum = c(-1, 0), missing_status = c(0, 0),
                missing_bound = c(NA, 1), nonfinite_bound = c(-Inf, 0),
                invalid_minimum = c(1, 1), invalid_maximum = c(-1, -1))
colnames(ranges) <- c("lower", "upper")
status <- matrix(0L, nrow(ranges), 2L, dimnames = dimnames(ranges))
status["failed_minimum", "lower"] <- 2L
status["failed_maximum", "upper"] <- 2L
status["missing_status", "lower"] <- NA_integer_
lp <- list(normalized_ranges = ranges, status = status)
expect_silent(out <- classify(lp))
expect_identical(names(out), c("flags", "classification"))
expect_equal(out$flags, setNames(c(0, Inf, -Inf, rep(NA_real_, 8)), rownames(ranges)))
expect_equal(out$classification,
             setNames(c("finite", "positive infinity", "negative infinity",
                        "indeterminate", rep("unresolved", 7)), rownames(ranges)))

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
