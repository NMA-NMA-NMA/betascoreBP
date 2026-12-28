#' Robust tests of homogeneity of variances of several groups
#'
#' Tests the null hypothesis that the variances of \eqn{k} groups are equal,
#' with the \eqn{\beta}-score test-statistics built on the minimum density power
#' divergence estimator of the normal model with a common variance. The
#' test-statistics are sums of squares between groups of a function of the
#' standardized residuals, which is bounded for \code{beta > 0}, so that they
#' are not affected by outliers.
#'
#' The observations of group \eqn{j} are \eqn{Y_{ji} = \mu_j + \sigma_j
#' \epsilon_{ji}}, with errors of the same distribution in all the groups, and
#' the null hypothesis is \eqn{\sigma_1 = \cdots = \sigma_k}. Three
#' test-statistics are available.
#'
#' \describe{
#'   \item{\code{"Qo"}}{The corrected test-statistic, which removes the effect
#'     of the estimation of the locations. Its asymptotic distribution under
#'     the null hypothesis is chi-square with \eqn{k - 1} degrees of freedom
#'     for any distribution of the errors, without moment conditions. It is
#'     the default.}
#'   \item{\code{"Q"}}{The analysis of variance of the bounded function of the
#'     standardized residuals. With a location for each group it has that
#'     asymptotic distribution for symmetric errors, and with a common
#'     location for any distribution of the errors.}
#'   \item{\code{"R"}}{The score test-statistic of the normal model, whose
#'     asymptotic distribution relies on normal errors.}
#' }
#'
#' With \code{beta = 0} the estimators are the means of the groups and the
#' pooled variance, \code{"R"} is the score version of the test of Bartlett
#' and \code{"Q"} is the test of Levene computed with the squares of the
#' deviations from the means, compared with the chi-square distribution.
#'
#' With \code{location = "group"} each group has its own location. With
#' \code{location = "common"} the groups are assumed to have the same location,
#' which gives a more powerful test when the assumption holds.
#'
#' The default value \code{beta = 0.3} has an efficiency of 86 per cent under
#' normal errors. For \code{beta > 0} the estimating equations may have several
#' solutions, and the estimator is searched for from several starting values,
#' as in \code{\link{bsfit}}.
#'
#' @param x A numeric vector with the observations, or a formula of the form
#'   \code{y ~ g}, where \code{g} gives the group of each observation.
#' @param g A vector or factor with the group of each observation.
#' @param data A data frame, list or environment containing the variables of
#'   the formula.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @param location Either \code{"group"}, a location for each group, or
#'   \code{"common"}, the same location for all the groups.
#' @param statistic The test-statistic, one of \code{"Qo"}, \code{"Q"} or
#'   \code{"R"}.
#' @param nstart Number of random starts of the estimator.
#' @param ... Further arguments passed to \code{\link{bsfit}}.
#'
#' @return An object of class \code{"htest"}, with the usual components
#'   \code{statistic}, \code{parameter} (the degrees of freedom), \code{p.value},
#'   \code{method} and \code{data.name}, and in addition \code{statistics}, the
#'   three test-statistics, \code{p.values}, their p-values, \code{location},
#'   the estimated locations, \code{scale}, the estimated common scale,
#'   \code{n}, the sizes of the groups, and \code{beta}. Observations with a
#'   missing value in \code{x} or in \code{g} are omitted.
#'
#' @references
#' Martin, N. (2026). Robust Levene-type tests for homogeneity of variances
#' using density power divergence, with application to DNA methylation.
#' Zenodo. \doi{10.5281/zenodo.25691088}
#'
#' Basu, A., Harris, I. R., Hjort, N. L. and Jones, M. C. (1998). Robust and
#' efficient estimation by minimising a density power divergence.
#' \emph{Biometrika} 85, 549-559.
#'
#' Levene, H. (1960). Robust tests for equality of variances. In
#' \emph{Contributions to Probability and Statistics: Essays in Honor of
#' Harold Hotelling}, 278-292. Stanford University Press.
#'
#' @examples
#' # weights of chicks fed with six diets
#' bsvartest(weight ~ feed, data = chickwts)
#'
#' # three groups with the same variance and one outlier in the first one
#' set.seed(1)
#' y <- rnorm(90)
#' g <- gl(3, 30)
#' y[1] <- 8
#' bsvartest(y, g, beta = 0)$p.values     # classical tests
#' bsvartest(y, g)$p.values               # beta = 0.3
#'
#' # line widths of 165 chips in 18 runs, with an outlying value in run 16
#' bsvartest(width ~ run, data = linewidth, beta = 0)$p.values
#' bsvartest(width ~ run, data = linewidth)$p.values
#'
#' @seealso \code{\link{bsvarscan}} for many variables measured in the same
#'   individuals, \code{\link{bstest}} for the tests of heteroscedasticity
#'   in a linear regression model, and the data \code{\link{linewidth}} and
#'   \code{\link{cancersurv}}.
#' @export
bsvartest <- function(x, ...) UseMethod("bsvartest")

#' @rdname bsvartest
#' @export
bsvartest.default <- function(x, g, beta = 0.3, location = c("group", "common"),
                              statistic = c("Qo", "Q", "R"), nstart = 100, ...) {
  location <- match.arg(location)
  statistic <- match.arg(statistic)
  dname <- paste(deparse(substitute(x)), "by", deparse(substitute(g)))
  bs_vartest(x, g, beta, location, statistic, nstart, dname, ...)
}

#' @rdname bsvartest
#' @export
bsvartest.formula <- function(x, data = parent.frame(), beta = 0.3, location = c("group", "common"),
                              statistic = c("Qo", "Q", "R"), nstart = 100, ...) {
  location <- match.arg(location)
  statistic <- match.arg(statistic)
  if (length(x) != 3L || length(attr(stats::terms(x), "term.labels")) != 1L)
    stop("the formula must be of the form y ~ g")
  mf <- stats::model.frame(x, data = data, na.action = stats::na.pass)
  dname <- paste(names(mf), collapse = " by ")
  bs_vartest(mf[[1L]], mf[[2L]], beta, location, statistic, nstart, dname, ...)
}

# Internal: the tests for the vector of observations y and the groups g ---------
bs_vartest <- function(y, g, beta, location, statistic, nstart, dname, ...) {
  if (!is.numeric(y)) stop("the observations must be numeric")
  if (length(y) != length(g)) stop("the observations and the groups must have the same length")
  keep <- stats::complete.cases(y, g)
  d <- data.frame(y = y[keep], g = factor(g[keep]))
  nj <- table(d$g)
  k <- length(nj)
  if (k < 2L) stop("at least two groups are needed")
  if (any(nj < 2L)) stop("every group must have at least two observations")

  tt <- if (location == "group")
    bstest(y ~ g, data = d, beta = beta, nstart = nstart, ...)
  else
    bstest(y ~ 1, ~ g, data = d, beta = beta, nstart = nstart, ...)

  st <- tt$statistics
  names(st) <- c("R", "Q", "Qo")
  df <- k - 1L
  stat <- st[statistic]
  parameter <- df
  names(parameter) <- "df"
  loc <- as.vector(tapply(d$y - tt$fit$residuals, d$g, mean))
  names(loc) <- names(nj)
  if (location == "common") loc <- loc[[1L]]
  out <- list(statistic = stat,
              parameter = parameter,
              p.value = unname(stats::pchisq(stat, df = df, lower.tail = FALSE)),
              method = paste0("Beta-score test of homogeneity of variances (beta = ",
                              format(beta), ", ",
                              if (location == "group") "a location for each group"
                              else "common location", ")"),
              data.name = dname,
              statistics = st,
              p.values = stats::pchisq(st, df = df, lower.tail = FALSE),
              location = loc,
              scale = sqrt(tt$fit$sigma2),
              n = c(nj),
              beta = beta)
  class(out) <- "htest"
  out
}
