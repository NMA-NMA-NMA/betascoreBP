# betascoreBP

[![CRAN status](https://www.r-pkg.org/badges/version/betascoreBP)](https://CRAN.R-project.org/package=betascoreBP)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/betascoreBP)](https://CRAN.R-project.org/package=betascoreBP)
[![R-CMD-check](https://github.com/NMA-NMA-NMA/betascoreBP/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NMA-NMA-NMA/betascoreBP/actions/workflows/R-CMD-check.yaml)

Robust Breusch-Pagan and Koenker tests for heteroscedasticity in linear
regression models, based on the restricted minimum density power divergence
estimator.

A tuning parameter `beta >= 0` balances robustness and efficiency. The value
`beta = 0` gives the classical tests, and robustness against outliers increases
with `beta`. The default `beta = 0.15` has an efficiency of 95 per cent under
normal errors, and `beta = 0.3` is recommended when contamination is suspected.

The package implements the methods of

> Martin, N. (2026). Robust tests for heteroscedasticity: from
> Breusch-Pagan under normality to Koenker under general errors.
> arXiv:2301.07245v4. <https://arxiv.org/abs/2301.07245v4>

## Installation

Install the released version from [CRAN](https://CRAN.R-project.org/package=betascoreBP):

```r
install.packages("betascoreBP")
```

Or install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("NMA-NMA-NMA/betascoreBP")
```

The default value of `beta` is 0.3 in the CRAN release (version 0.1.0) and 0.15
in the development version.

## The three test-statistics

| Statistic | Function argument | Valid under |
|---|---|---|
| Breusch-Pagan beta-score | `type = "breusch-pagan"` | normal errors |
| Koenker beta-score | `type = "koenker"` | symmetric errors |
| Orthogonalized Koenker beta-score | `type = "orthogonalized"` | a general error distribution |

The orthogonalized statistic is the default. It is the only one of the three
whose size stays close to the nominal level under normal, contaminated and
asymmetric errors.

## A first example

The Housing Price Data of Wooldridge, Example 8.4. Three outlying observations
drive the decision of the classical tests.

```r
library(betascoreBP)
data("hprice1", package = "wooldridge")

# the classical tests reject homoscedasticity
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)

# with beta = 0.3 they do not, without deleting any observation
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3)
```

## Looking at the whole interval of beta

A decision that holds along the interval is firm. One that changes with `beta`
deserves a closer look at the data.

```r
set.seed(1)
pa <- bspath(price ~ bdrms + lotsize + sqrft, data = hprice1,
             beta = seq(0, 0.75, by = 0.01))
pa
plot(pa)
```

For `beta > 0` the estimating equations may have more than one solution.
The estimator is the solution with the smallest value of the objective
function, the grid is swept in both directions to follow each branch, and
the curves are left open where the minimum passes from one branch to
another.

## White's version

The variables driving the heteroscedasticity can be given with a one sided
formula, or built as the regressors, their squares and their cross-products.

```r
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3, white = TRUE)
bstest(price ~ bdrms + lotsize + sqrft, ~ lotsize + sqrft,
       data = hprice1, beta = 0.3)
```

## Reproducing the classical tests

With `beta = 0` the package returns the classical statistics.

```r
bstest(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0)$statistics
lmtest::bptest(price ~ bdrms + lotsize + sqrft, data = hprice1, studentize = FALSE)
lmtest::bptest(price ~ bdrms + lotsize + sqrft, data = hprice1, studentize = TRUE)
```

## Reproducibility

The estimator is searched for from several starting values, some of them
random, so set the seed with `set.seed()` when an exactly reproducible result
is needed.

## Inspecting a restricted fit

`bsfit()` provides the restricted regression fit. Use the standard extractors
to inspect its coefficients, fitted values and residuals:

```r
set.seed(2026)
fit <- bsfit(price ~ bdrms + lotsize + sqrft, data = hprice1, beta = 0.3)
coef(fit)
head(fitted(fit))
head(residuals(fit))
summary(fit)
```

Fitted values and residuals are the ones of the observations used in
the fit.

## License

GPL-3.
