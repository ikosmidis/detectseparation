# detectseparation v1.0

## New functionality

+ `detect_separation()` and `detect_infinite_estimates()` have methods
  for fitted model objects. The results refer to the maximum
  likelihood estimates, and can be used with
  `classify_linear_combination()`. The supported models are:

    - binomial- and Poisson-response models fitted with `glm()`,
      including fits with `brglm2::brglm_fit()` and
      `brglm2::mdyplFit()`, and fits from the **brglm** R package. 

    - multinomial logit models (baseline-category logit models) fitted
      with `nnet::multinom()` and `brglm2::brmultinom()`, and
      adjacent-category logit models fitted with `brglm2::bracl()`.

    - models for categorical responses fitted with `VGAM::vglm()` and
      the families `multinomial()`, including covariates that vary by
      category, `acat()`, `sratio()`, and `cratio()`.

    - discrete choice models fitted with `mlogit::mlogit()`, where the
      available alternatives can differ between choices. Multinomial
      probit models are supported if all covariance parameters are
      held fixed.

    - models for paired comparisons without random effects, such as
      Bradley-Terry and Thurstone-Mosteller models, fitted with
      `BradleyTerry2::BTm()`.

    - Plackett-Luce models fitted with `PlackettLuce::PlackettLuce()`,
      including ties of any order.

    - Cox proportional hazards models fitted with `survival::coxph()`,
      including stratified models, `(start, stop]` data, and the
      Breslow, Efron and exact methods for tied event times, and
      conditional logistic regression models fitted with
      `survival::clogit()`.

## Other improvements, updates and additions

+ `detect_separation()` and `detect_infinite_estimates()` are S3
  generics. Their default methods provide the existing functionality,
  directly or through the `method` argument of `glm()`.

+ The components `x` and `y` in the output of `detect_separation()` and
  `detect_infinite_estimates()` are called `lp_x` and `lp_y`. As a
  result, `model.matrix()` returns the model matrix in the original
  order of the observations for results from the `method` argument of
  `glm()`.

+ `detect_separation()` and `detect_infinite_estimates()` give an
  error for families other than `binomial()`, `quasibinomial()`,
  `poisson()`, and `quasipoisson()`, and for links other than
  `"logit"`, `"probit"`, `"cauchit"`, `"cloglog"`, and `"log"` in
  binomial models, and `"log"` in Poisson models.

+ `detect_separation()` and `detect_infinite_estimates()` give an
  error if the number of responses or weights differs from the number
  of rows of the design matrix. 

+ `check_infinite_estimates()` gives an informative error for fits
  from the **brglm** R package, which it cannot refit.

+ `check_infinite_estimates()` gives an error that names `nsteps` if
  `nsteps` is less than 1.

+ `classify_linear_combination()` accepts control settings directly,
  for example `classify_linear_combination(object, a, tolerance = 1e-06)`.

+ In `classify_linear_combination()`, a `solver_control` that is
  specified replaces the one stored in the object, instead of being
  merged with it. So, `solver_control = list()` resets it. The stored
  `solver_control` is not used if `solver` is specified, because its
  settings are for the stored solver.

+ The print methods for the output of `detect_separation()` and
  `detect_infinite_estimates()` show the family and link.

+ The lines with the implementation and the decision in the output
  of the print methods for `detect_separation()` and
  `detect_infinite_estimates()` no longer end with a space.

+ `detect_separation()`, `detect_infinite_estimates()`, and
  `classify_linear_combination()` warn if there are nearly
  collinear columns in the model matrix and the results depend on
  `tolerance`. Thanks to [Aleksei
  Sadovnikov](https://github.com/alekssad83) for providing an example.

+ `detect_separation()` and `detect_infinite_estimates()` warn if
  columns that are only nearly collinear with the others are dropped
  as aliased.

+ The linear program that detects separation uses an orthonormal
  basis of the columns of the model matrix in place of the columns,
  and so does the linear program for the type of separation. With
  nearly collinear columns, for example with a covariate that varies
  little relative to its distance from zero, the solvers could fail
  or report separation where there is none, and complete separation
  could be reported as quasi-complete.

+ The default `tolerance` in `detect_separation_control()` is `1e-07`
  instead of `1e-04`.

+ `implementation = "lpSolveAPI"` and the `linear_program` argument
  of `detect_separation_control()` are deprecated, and give a warning
  if they are specified. The port of `separator()` from the
  **safeBinaryRegression** R package is removed. With `implementation
  = "lpSolveAPI"`, the `"ROI"` implementation is used, so `solver` and
  `solver_control` have the same effect as with `implementation =
  "ROI"`, and `linear_program` has no effect. The results and the
  print methods show `"ROI"` as the implementation, and the output of
  `detect_separation_control()` does not have `linear_program`.

+ The `purpose` argument of `detect_separation_control()` is
  deprecated, and gives a warning if it is specified. As before, with
  `implementation = "lpSolveAPI"`, `purpose = "test"` skips the
  classification of the estimates, except for log-binomial models.
  Use `classify = FALSE` instead. The print methods no longer show
  the purpose.

+ `detect_separation_control()` gives an error if `separation_type` is
  not `TRUE` or `FALSE`. 

+ The linear programs are solved by calling lpSolve directly, instead
  of through **ROI**, unless `solver_control` is specified.

## Bug fixes

+ `classify_linear_combination()` gives the correct classification for
  results from `glm()` with `method = "detect_separation"` or `method
  = "detect_infinite_estimates"` and `x = TRUE`, and no longer fails
  when `y = FALSE`.

+ `detect_separation()`, `detect_infinite_estimates()`, and
  `classify_linear_combination()` handle the `quasibinomial()` and
  `quasipoisson()` families correctly.

+ `detect_separation()` with `separation_type = TRUE` no longer fails
  with the `"alabama"` solver.

+ `classify_linear_combination()` no longer fails with `solver =
  "alabama"` for results computed using another solver, and no longer
  warns about starting values when another solver is used for results
  computed using `"alabama"`. The default starting values for
  `"alabama"` are no longer stored in the control settings of the
  results.

+ `check_infinite_estimates()` returns the correct column names for
  fits with `brglm2::brmultinom()`, always refits the model using
  maximum likelihood, and gives the same ratios for the
  `quasibinomial()` and `quasipoisson()` families as for the
  corresponding binomial and Poisson models.

# detectseparation 0.5

## New functionality

+ `detect_separation_control(classify = FALSE)` skips coefficient
  classification in both detection methods. The result still supports
  classifying individual coefficients or contrasts with
  `classify_linear_combination()`.

+ `classify_linear_combination()` classifies the maximum likelihood
  estimate of a linear combination of regression parameters as finite,
  diverging to positive or negative infinity, or indeterminate. It
  accepts objects returned by `detect_separation()` or
  `detect_infinite_estimates()` for binomial- and Poisson-response
  models, and accounts for aliasing in the original
  parameterization. Its print method includes the original model
  context.

+ `detect_separation()`, `detect_infinite_estimates()`, and
  `classify_linear_combination()` now support Poisson-response models
  with continuous, strictly increasing inverse links from the real
  line onto `(0, Inf)`, including the log link. For Poisson models,
  `separation_type` is ignored.

+ `check_infinite_estimates()` also supports Poisson-response fits,
  using the original model in its successive refits to monitor ratios
  of estimated standard errors as a diagnostic of separation.

## Bug fixes

+ Coefficient classifications now rely on two linear programs per
  coefficient, when the check through the global linear program does
  not establish finiteness. The methods return `NA` for indeterminate
  limits and unresolved calculations. This also distinguishes finite
  and infinite components in log-binomial models whose global LP is
  unbounded.

+ Detection, aliasing checks, and classification now use model-matrix
  columns scaled by their largest absolute entries. This reduces
  sensitivity to the units of the covariates. The directional ranges in
  `coordinate_lp` and in the `lp` component of
  `classify_linear_combination()` refer to directions with
  `|d_j| <= 1 / s_j`, where `s_j` is the largest absolute entry of
  column `j`. Both components report the `scale` and `normalized_ranges`
  used to compute and classify the directional bounds. Classification
  uses the normalized bounds even when conversion to the supplied units
  overflows or rounds a bound to zero.

+ Aliasing is now detected after excluding observations with zero
  effective weight, including binomial responses with zero trial
  totals.
  
+ `plot.inf_check()` now uses all finite standard-error ratios to set
  the y-axis limits when no series meets the `tol` threshold, and
  gives a clear error when no finite ratios are available.

+ `detect_infinite_estimates()` now records and prints `ROI` as the
  implementation used for log-binomial models, even when
  `implementation = "lpSolveAPI"` is requested.

## Other improvements, updates and additions

+ Detection methods now return a `converged` flag recording whether
  the global decision is resolved, allowing use through `glm()` with
  offsets.

+ Detection and linear-combination objects use `coefficients` for
  numeric flags and `classification` for character
  classifications. `coef()` and `coefficients()` extract the flags
  from all three object classes.

+ Requesting a solver whose `ROI` plugin is not installed now gives
  an error naming the package to install, instead of an interactive
  prompt to install it. **detectseparation** no longer imports
  **pkgload**.

+ Documentation and README updates.

+ `print()` methods now report `NA` for aliased, indeterminate and
  unresolved coefficients.

+ New tests.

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
