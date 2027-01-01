# betascoreBP 0.3.2

* New data `copper`, the measurements of the same concentration of copper in
  seven laboratories, and `mariokart`, the prices of 143 auctions of a video
  game, new or used. In both of them two outliers hide the differences of the
  means from the classical F test.
* Examples of the equality of the means of several groups, the one-way
  analysis of variance, with `bscoeftest()` in the help pages and in the
  vignette.
* New example of `bstest()` in the vignette of examples, with synthetic data of
  the package mlbench in which a few impossible values hide the
  heteroscedasticity.
* The values returned by the functions do not change.

# betascoreBP 0.3.1

* `bstest()` has a fourth test-statistic, `type = "generalized"`, the
  generalized score test-statistic (Boos, 1992) of the same estimating
  equations. It is the orthogonalized one when the variables of the variance
  are regressors of the model.
* `bsfit()` and `bstest()` give a warning when the regression has too many
  coefficients for the number of observations, so that the objective function
  of the estimator has no minimum for the value of `beta`.
* New vignette with examples of asymmetric and heavy-tailed errors: salaries
  of chief executive officers, savings, wages, visits to the doctor, earnings
  and subscriptions to journals.
* The values returned by the other functions, and by `bstest()` with the
  first three test-statistics, do not change.

# betascoreBP 0.3.0

* New function `bscoeftest()`, robust tests of the hypothesis that a subset of
  the coefficients of the regression model are zero, which only fit the model
  under the null hypothesis. With `beta = 0` it gives the classical score
  test, equivalent to the F test. With dummy variables as explanatory
  variables it tests the equality of the means of several groups.
* When the model under the null hypothesis only has the intercept, the
  p-value can be obtained from permutations with the argument `permutations`.
* The tuning parameter of the equation of the scale can be different from the
  one of the coefficients, with the argument `beta.scale`.
* New data `growth`, the growth of 61 countries from 1960 to 1985 of the
  study of De Long and Summers (1991), with an outlier in the response.
* New title of the package, which includes the tests for the regression
  coefficients and for the homogeneity of variances.
* The values returned by the other functions do not change.

# betascoreBP 0.2.1

* New data `linewidth`, the line widths of 165 chips in the 18 runs of an
  experiment on the fabrication of integrated circuits, with an outlying
  value which changes the classical tests of homogeneity of variances.
* New data `cancersurv`, the survival times of 64 cancer patients according
  to the affected organ.
* Examples with both data in the help pages and in the vignette. The
  functions do not change.

# betascoreBP 0.2.0

* New function `bsvartest()`, robust tests of homogeneity of the variances of
  several groups, with a location for each group or a common location. With
  `beta = 0` it gives the score version of the test of Bartlett and the test
  of Levene with squared deviations.
* New function `bsvarscan()`, the same tests for many variables measured in
  the same individuals, with a test-statistic whose denominator is estimated
  with all the variables. A cluster of the package `parallel` can be used.
* New data `methylation`, the methylation at 2000 sites of the genome in 19
  newborns and 19 nonagenarians.
* The values returned by the other functions do not change.

# betascoreBP 0.1.5

* In `bspath()` the passages of the minimum to another solution are identified
  by the iterations started at the estimator of the previous value of `beta`,
  and no longer by the size of the change of the coefficients. The curves of
  `plot()` are left open only at those passages.
* The values of the estimators and of the test-statistics do not change.

# betascoreBP 0.1.4

* Observations with missing values in the variables of `formula` or of
  `varformula` are omitted from both, so that the regression and the
  variables driving the heteroscedasticity have the same observations.
* When the coefficient of the orthogonalization cannot be computed,
  `bstest()` and `bspath()` return `NA` for the orthogonalized
  test-statistic, with a warning.
* Formulas with offset terms give an error.
* New methods `coef()`, `fitted()`, `residuals()` and `summary()` for
  the objects returned by `bsfit()`.
* In any other case the values of the estimators and of the
  test-statistics are the same as in the previous versions.

# betascoreBP 0.1.3

* Reference updated to the new version of the paper, Martin (2026),
  arXiv:2301.07245v4, <https://arxiv.org/abs/2301.07245v4>, in which the
  material has been reorganized and the notation improved.

# betascoreBP 0.1.2

* The default value of the tuning parameter in `bstest()` and `bsfit()` is now
  `beta = 0.15`, the value with an efficiency of 95 per cent under normal errors
  recommended in Martin (2026). It was `beta = 0.3`, which remains the value
  recommended when contamination is suspected. Calls that set `beta`
  explicitly give the same results as before.
* Reference updated to the revised version of the paper, Martin (2026),
  arXiv:2301.07245v3, <https://arxiv.org/abs/2301.07245v3>, with its new title.
* Documentation of the recommended values of `beta` updated accordingly.

# betascoreBP 0.1.1

* Reference completed with its arXiv version, Martin (2023), arXiv:2301.07245v2,
  <https://arxiv.org/abs/2301.07245v2>, and title of the citation updated to
  that of this version. No change in the functions.

# betascoreBP 0.1.0

* First version.
* `bstest()`, the Breusch-Pagan, Koenker and orthogonalized Koenker
  beta-score tests, returning an object of class `"htest"`.
* `bspath()`, the three test-statistics over a grid of values of the tuning
  parameter, with `print` and `plot` methods that leave the curves open where
  the minimum of the objective function passes from one solution of the
  estimating equations to another.
* `bsfit()`, the restricted minimum density power divergence estimator,
  computed from several starting values.
* `whiteterms()` and `bsare()`.
