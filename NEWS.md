# detectseparation 0.5

## Bug fixes

+ Coefficient classifications now rely on two LPs per coefficient,
  when the check through the global LP does not establish
  finiteness. The methods return `NA` for indeterminate limits and
  unresolved calculations. This also distinguishes finite and infinite
  components in log-binomial models whose global LP is unbounded.

+ Aliasing is now detected after excluding observations with zero
  effective weight, including binomial responses with zero trial
  totals. 

## Other improvements, updates and additions

+ `detect_separation()`, `detect_infinite_estimates()`, and
  `classify_linear_combination()` now support Poisson-response models
  with continuous, strictly increasing inverse links from the real line
  onto `(0, Inf)`, including the log link. Positive counts contribute
  one success and one failure to the existing binomial LP representation;
  zero counts contribute one failure. Both LP implementations are supported.
  For Poisson models, `separation_type` is ignored.

+ Detection methods now return a `converged` flag recording whether the
  global decision is resolved, allowing use through `glm()` with offsets.

+ `check_infinite_estimates()` also supports Poisson-response fits, using
  the original model in its successive refits to monitor standard-error
  ratios for loss of information associated with separation.

+ Detection and linear-combination objects use `coefficients` for numeric
  flags and `classification` for character classifications. `coef()` and
  `coefficients()` extract the flags from all three object classes.

+ `classify_linear_combination()` classifies a single linear
  combination of parameters in binomial- and Poisson-response models, accounting
  for aliasing in the original parameterization. Its print method
  displays the classification alongside the original model context.

+ Documentation and README updates.

+ `print()` methods now report `NA` for aliased, indeterminate and
  unresolved coefficients.


# detectseparation 0.4

## New functionality

+ `detect_separation()` can now distinguish between complete and
  quasi-complete separation when `separation_type = TRUE` in
  `detect_separation_control()`.

## Other improvements, updates and additions

+ Documentation improvements.

+ Updated CI workflow.

+ `detect_separation_control()` does not infer the `separator`
  function, which is now done internally in
  `.detect_infinite_estimates()`.

+ Fixed typos in some internal variable names (thanks to [Kasper
  Daniel Hansen](https://github.com/kasperdanielhansen)).

# detectseparation 0.3

## New functionality

* New `detect_infinite_estimates()` method for the `glm` function:
  `detect_infinite_estimates()` detects infinite components in the
  maximum likelihood estimates of generalized linear models with
  binomial responses, using the methods of Schwendinger et
  al. (2021) for `"log"` links and the methods in Konis (2007) for
  '"logit"', '"probit"', and '"cauchit"' links. See
  `?detect_infinite_estimates` for details.

* `detect_separation()` is now a wrapper of `detect_infinite_estimates`.

## Other improvements, updates and additions

* Major rewrite and enrichment of help pages and examples.

* New vignette "Detecting separation and infinite estimates in log-binomial regression".


# detectseparation 0.2

## Other improvements, updates and additions

* `detect_separation()` returns a warnings if the link function is not
  one of `logit`, `probit`, `cloglog`, `cauchit`.
  
* Documentation and citations updates.

* Added new tests.

# detectseparation 0.1

* First public release.
