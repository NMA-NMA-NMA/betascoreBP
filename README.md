# betascoreBP

[![CRAN status](https://www.r-pkg.org/badges/version/betascoreBP)](https://CRAN.R-project.org/package=betascoreBP)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/betascoreBP)](https://CRAN.R-project.org/package=betascoreBP)
[![R-CMD-check](https://github.com/NMA-NMA-NMA/betascoreBP/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NMA-NMA-NMA/betascoreBP/actions/workflows/R-CMD-check.yaml)

## Overview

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
in the development version. The functions `bsvartest()`, `bsvarscan()` and `bscoeftest()`
and the data `methylation`, `linewidth`, `cancersurv`, `growth`, `copper`
and `mariokart` are in the development version.

## The three test-statistics

| Statistic | Function argument | Valid under |
|---|---|---|
| Breusch-Pagan beta-score | `type = "breusch-pagan"` | normal errors |
| Koenker beta-score | `type = "koenker"` | symmetric errors |
| Orthogonalized Koenker beta-score | `type = "orthogonalized"` | a general error distribution |

The orthogonalized statistic is the default. It is the only one of the three
whose size stays close to the nominal level under normal, contaminated and
asymmetric errors.

With variables of the variance which are not regressors of the model, as in
White's version, `type = "generalized"` gives the generalized score
test-statistic of the same estimating equations, also valid under a general
error distribution. When they are regressors it is the orthogonalized one.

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

## Homogeneity of the variances of several groups

`bsvartest()` compares the variances of several groups. The test-statistics
are sums of squares between groups of a function of the standardized
residuals which is bounded for `beta > 0`, so that a few outliers do not
change the decision. The default test-statistic has the chi-square
distribution under the null hypothesis for any distribution of the errors.

```r
# weights of chicks fed with six diets
bsvartest(weight ~ feed, data = chickwts)

# three groups with the same variance and one outlier in the first one
set.seed(1)
y <- rnorm(90); g <- gl(3, 30); y[1] <- 8
bsvartest(y, g, beta = 0)$p.values     # classical tests
bsvartest(y, g)$p.values               # beta = 0.3
```

| Statistic | Function argument | Valid under |
|---|---|---|
| Score statistic of the normal model | `statistic = "R"` | normal errors |
| Analysis of variance of the bounded function | `statistic = "Q"` | symmetric errors |
| Corrected statistic | `statistic = "Qo"` | any distribution of the errors |

With `location = "common"` the groups are assumed to have the same location.

These tests are described in

> Martin, N. (2026). Robust Levene-type tests for homogeneity of variances
> using density power divergence, with application to DNA methylation.
> Zenodo. <https://doi.org/10.5281/zenodo.25691088>

`bsvarscan()` applies the test to many variables measured in the same
individuals, the rows of a matrix. Besides the corrected statistic of each
variable it gives a statistic whose denominator is estimated with all the
variables, which is more powerful with small groups when the distribution of
the errors can be assumed to be the same for all of them. The data
`methylation` contain the methylation at 2000 sites of the genome in 19
newborns and 19 nonagenarians.

```r
M <- log2(methylation$b / (1 - methylation$b))
set.seed(1)
sc <- bsvarscan(M, methylation$group)
sc
head(sc$table[order(sc$table$p.Rs), ])
```

## Tests for the regression coefficients

`bscoeftest()` tests the hypothesis that a subset of the coefficients of the
linear regression model are zero. Only the model under the null hypothesis is
fitted, and the test-statistic is the explained sum of squares of the
regression of a bounded function of its standardized residuals on the
explanatory variables of the complete model, divided by the sample second
order moment of that function. With `beta = 0` it is the classical score
test, which is equivalent to the $F$ test.

| Statistic | Function argument | Valid under |
|---|---|---|
| Score statistic of the normal model | `statistic = "R"` | normal errors |
| With the sample second order moment | `statistic = "Q"` | any distribution of the errors |

The data `airquality` contain daily measurements of air quality in New York
in 1973. For the 24 days of May without missing values, the significance of
the temperature in the regression of the ozone concentration on the solar
radiation, the wind speed and the temperature is tested, with the classical
test and with the default `beta = 0.22`. The only day with a weight smaller
than 0.5 is May 30, the one with the largest ozone concentration.

```r
air <- na.omit(subset(airquality, Month == 5))
bscoeftest(Ozone ~ Solar.R + Wind + Temp, ~ Solar.R + Wind, data = air,
           beta = 0)$p.value
tt <- bscoeftest(Ozone ~ Solar.R + Wind + Temp, ~ Solar.R + Wind, data = air)
tt
air$Day[tt$weights < 0.5]
```

The data `growth` are those of the growth study of De Long and Summers (1991)
for 61 countries, which is an example of the documentation of the ROBUSTREG
procedure of SAS. The nonequipment investment is not significant at the 5%
level with the classical test and it is significant with the default `beta`,
the same conclusion as the one of the M estimation of that documentation. The
only country with a weight smaller than 0.5 is Zambia, the outlier which is
identified there.

```r
bscoeftest(GDP ~ LFG + GAP + EQP + NEQ, ~ LFG + GAP + EQP, data = growth,
           beta = 0)$p.value
tg <- bscoeftest(GDP ~ LFG + GAP + EQP + NEQ, ~ LFG + GAP + EQP, data = growth)
tg
growth$country[tg$weights < 0.5]
```

### Equality of the means of several groups

When the second formula is omitted the model under the null hypothesis only
has the intercept. With a factor as explanatory variable, which enters the
model through its dummy variables, it is the hypothesis of equality of the
means of several groups with the same variance, and `beta = 0` is equivalent
to the $F$ test of the one-way analysis of variance. The p-value can be
obtained from permutations, which gives a test whose size does not exceed the
significance level for any sample size and any distribution of the errors.

The data `copper` are the measurements of the same concentration of copper in
seven laboratories (Gibbons and Bhaumik, 2001), with five replicates in each
of them. Two of the 35 measurements are outliers, and because of them the
classical test does not reject the equality of the means at the level 0.05.
The variances can be compared first with `bsvartest()`, which finds no
difference. With groups of this size the permutation p-value is preferable.

```r
set.seed(1)
bsvartest(measurement ~ lab, data = copper)$p.values
bscoeftest(measurement ~ lab, data = copper, beta = 0)$p.value
tc <- bscoeftest(measurement ~ lab, data = copper, permutations = 999)
tc$p.value
copper[order(tc$weights)[1:2], ]
```

The data `mariokart` are the prices of 143 auctions of a video game, new or
used. In two auctions of used games, with prices of 326.51 and 118.50 dollars,
other items were included. Again the variances are similar, the classical test
does not reject the equality of the means, and with the default `beta` it is
rejected.

```r
set.seed(1)
bsvartest(price ~ condition, data = mariokart)$p.values
bscoeftest(price ~ condition, data = mariokart, beta = 0)$p.value
tm <- bscoeftest(price ~ condition, data = mariokart)
tm$p.value
mariokart$title[tm$weights < 0.05]
bscoeftest(price ~ condition, data = mariokart, permutations = 999)$p.value
```

These tests are described in

> Martin, N. (2026). $\beta$-score tests for the coefficients of linear
> regression with generally distributed errors. Zenodo. <https://doi.org/10.5281/zenodo.25799408>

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

## Getting help

The help pages and the introduction to the package are on its
[website](https://nma-nma-nma.github.io/betascoreBP/). Errors can be reported in the
[issues](https://github.com/NMA-NMA-NMA/betascoreBP/issues) of the repository.

## License

GPL-3.
