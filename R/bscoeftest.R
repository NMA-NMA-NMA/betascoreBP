# Internal: model frames of the complete model and of the model under the null
# hypothesis, restricted to the observations complete in both ------------------
bs_nested_frames <- function(formula, null, data) {
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  mf0 <- stats::model.frame(null, data = data, na.action = stats::na.pass)
  bs_check_offset(mf)
  bs_check_offset(mf0)
  if (nrow(mf0) != nrow(mf))
    stop("the two models must have the same number of observations")
  keep <- stats::complete.cases(mf) & stats::complete.cases(mf0)
  list(model = mf[keep, , drop = FALSE], null = mf0[keep, , drop = FALSE])
}

# Internal: the estimator of the model under the null hypothesis ---------------
#
# Coefficients with the tuning parameter beta and scale with beta.scale. With
# beta.scale = beta it is the restricted minimum density power divergence
# estimator of bsfit(). The solution kept is the one with the smallest value of
# the objective function of the scale, or with the smallest scale when
# beta.scale = 0.
bs_null_fit <- function(X1, y, beta, beta.scale, nstart, tol = 1e-10, maxit = 5000) {
  if (beta == 0 && beta.scale == 0) {
    b <- as.vector(qr.solve(X1, y))
    r <- as.vector(y - X1 %*% b)
    return(list(coefficients = b, sigma2 = mean(r^2), residuals = r,
                objective = NA_real_, converged = TRUE, iter = 0L, nroots = 1L))
  }
  sols <- bs_solutions(X1, y, beta, bs_starts(X1, y, nstart), tol = tol,
                       maxit = maxit, beta.scale = beta.scale)
  if (length(sols) == 0L)
    stop("the estimating equations did not converge from any starting value")
  crit <- if (beta.scale > 0) vapply(sols, function(s) s$objective, numeric(1))
          else vapply(sols, function(s) s$sigma2, numeric(1))
  out <- sols[[which.min(crit)]]
  out$nroots <- length(sols)
  out
}

#' Robust tests for the coefficients of a linear regression model
#'
#' Tests the null hypothesis that a subset of the coefficients of a linear
#' regression model are zero, with the \eqn{\beta}-score Lagrange multipliers
#' tests built on the minimum density power divergence estimator of the model
#' under the null hypothesis. The tuning parameter \code{beta} balances
#' robustness and efficiency, and \code{beta = 0} gives the classical score
#' test, which is equivalent to the classical \eqn{F} test.
#'
#' The complete model is given by \code{formula} and the model under the null
#' hypothesis by \code{null}, which must be nested in the former and must have
#' an intercept. With the default, \code{null = NULL}, the model under the null
#' hypothesis only has the intercept, and the hypothesis is the one of the
#' goodness-of-fit of the whole model. With dummy variables as explanatory
#' variables it is the hypothesis of equality of the means of several groups,
#' as in the one-way analysis of variance, and the one of no effect of a
#' factor when other terms are kept in \code{null}. The errors of all the
#' groups have the same distribution, and in particular the same variance,
#' which can be tested with \code{\link{bsvartest}}.
#'
#' Only the model under the null hypothesis is fitted. Let \eqn{\psi} be the
#' vector of the values \eqn{e_i\exp\{-\beta e_i^2/2\}}{e_i exp(-beta e_i^2 / 2)}
#' at its standardized residuals \eqn{e_i}. Two test-statistics are available.
#'
#' \describe{
#'   \item{\code{"Q"}}{The explained sum of squares of the regression of
#'     \eqn{\psi} on the explanatory variables of the complete model, divided
#'     by the sample second order moment of \eqn{\psi}. Its asymptotic
#'     distribution under the null hypothesis is chi-square for errors which
#'     need be neither normal nor symmetric, and it is the default.}
#'   \item{\code{"R"}}{The same explained sum of squares divided by
#'     \eqn{(2\beta+1)^{-3/2}}{(2 beta + 1)^(-3/2)}, the value of that moment
#'     for normal errors. Its asymptotic distribution relies on normal errors.}
#' }
#'
#' The degrees of freedom are the number of coefficients set to zero by the
#' null hypothesis. Under normal errors the efficiency with respect to the
#' classical test is
#' \eqn{(2\beta+1)^{3/2}/(\beta+1)^3}{(2 beta + 1)^(3/2) / (beta + 1)^3}, which
#' is 0.95 for the default \code{beta = 0.22}, 0.975 for \code{beta = 0.15}
#' and 0.92 for \code{beta = 0.3}.
#'
#' The observations are downweighted according to their residuals in the
#' model under the null hypothesis, so that the tests are robust against
#' outliers in the response.
#'
#' When the model under the null hypothesis only has the intercept the
#' observations are exchangeable under the null hypothesis, and with
#' \code{permutations} greater than zero the p-value is obtained from that
#' number of random permutations of the rows of the explanatory variables,
#' the estimator being computed only once. The test has then a size which
#' does not exceed the significance level for any sample size and any
#' distribution of the errors, and both test-statistics give the same
#' p-value. Set the seed with \code{\link{set.seed}} for a reproducible
#' p-value.
#'
#' By default the scale is estimated with the same tuning parameter as the
#' coefficients, which gives the restricted minimum density power divergence
#' estimator of \code{\link{bsfit}}. A different value can be given in
#' \code{beta.scale}; a greater one makes the estimator of the scale less
#' sensitive to the tails of the errors, which may increase the power for
#' skewed errors. The test-statistics and their distributions are the same.
#'
#' For \code{beta > 0} the estimating equations may have several solutions.
#' The one kept has the smallest value of the objective function with tuning
#' parameter \code{beta.scale}, and it is searched for from several starting
#' values, as in \code{\link{bsfit}}.
#'
#' @param formula A model formula for the complete model, as in
#'   \code{\link[stats]{lm}}, or a fitted object of class \code{"lm"}. Offset
#'   terms are not supported and are rejected.
#' @param null A formula for the model under the null hypothesis, which is
#'   applied to \code{formula} with \code{\link[stats]{update}}, so that it
#'   can be given as \code{~ x1}, as \code{y ~ x1} or as \code{. ~ . - x2}.
#'   The default, \code{NULL}, is the model with only the intercept.
#' @param data A data frame, list or environment containing the variables.
#'   Observations incomplete in either model are omitted.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @param beta.scale Scalar tuning parameter of the equation of the scale,
#'   \code{beta.scale >= 0}. The default is \code{beta}.
#' @param statistic The test-statistic, \code{"Q"} or \code{"R"}.
#' @param permutations Number of random permutations for the p-value. The
#'   default, \code{0}, gives the p-value of the asymptotic chi-square
#'   distribution. A positive value is only allowed when the model under the
#'   null hypothesis only has the intercept.
#' @param nstart Number of random elemental starts.
#' @param tol Convergence tolerance for the coefficients.
#' @param maxit Maximum number of iterations from each starting value.
#'
#' @return An object of class \code{"htest"}, with the usual components
#'   \code{statistic}, \code{parameter} (the degrees of freedom),
#'   \code{p.value}, \code{method} and \code{data.name}, and in addition
#'   \code{statistics}, both test-statistics, \code{p.values}, their p-values
#'   with the chi-square distribution, \code{fit}, a list with the
#'   coefficients, the variance and the residuals of the model under the null
#'   hypothesis, \code{weights}, the values
#'   \eqn{\exp\{-\beta e_i^2/2\}}{exp(-beta e_i^2 / 2)}, \code{beta} and
#'   \code{beta.scale}. With \code{permutations} greater than zero,
#'   \code{p.value} is the permutation p-value and \code{permutations} is
#'   also returned.
#'
#' @references
#' Basu, A., Harris, I. R., Hjort, N. L. and Jones, M. C. (1998). Robust and
#' efficient estimation by minimising a density power divergence.
#' \emph{Biometrika} 85, 549-559.
#'
#' Martin, N. (2026). \eqn{\beta}-score tests for the coefficients of linear
#' regression with generally distributed errors. Zenodo. \doi{10.5281/zenodo.25799408}.
#'
#' Sen, P. K. (1982). On M tests in linear models. \emph{Biometrika} 69,
#' 245-248.
#'
#' @examples
#' # air quality in New York in May 1973: significance of the temperature
#' air <- na.omit(subset(airquality, Month == 5))
#' bscoeftest(Ozone ~ Solar.R + Wind + Temp, ~ Solar.R + Wind, data = air,
#'            beta = 0)
#' tt <- bscoeftest(Ozone ~ Solar.R + Wind + Temp, ~ Solar.R + Wind, data = air)
#' tt
#' air$Day[tt$weights < 0.5]     # the day with the largest ozone concentration
#'
#' # goodness-of-fit of the whole model, with a permutation p-value
#' set.seed(1)
#' bscoeftest(Ozone ~ Solar.R + Wind + Temp, data = air, permutations = 999)
#'
#' # equality of the means of seven laboratories, with two outliers
#' bscoeftest(measurement ~ lab, data = copper, beta = 0)$p.value
#' set.seed(1)
#' bscoeftest(measurement ~ lab, data = copper, permutations = 999)
#'
#' # equality of the means of two groups, with two outliers
#' bscoeftest(price ~ condition, data = mariokart, beta = 0)$p.value
#' tm <- bscoeftest(price ~ condition, data = mariokart)
#' tm
#' mariokart$title[tm$weights < 0.05]     # the auctions with other items
#'
#' @seealso \code{\link{bsfit}} for the estimator, \code{\link{bstest}} for
#'   the tests of heteroscedasticity.
#' @export
bscoeftest <- function(formula, null = NULL, data = parent.frame(), beta = 0.22,
                       beta.scale = beta, statistic = c("Q", "R"),
                       permutations = 0, nstart = 100, tol = 1e-10, maxit = 5000) {
  statistic <- match.arg(statistic)
  if (inherits(formula, "lm")) {
    bs_check_offset(stats::model.frame(formula))
    if (missing(data)) data <- stats::model.frame(formula)
    formula <- stats::formula(formula)
  }
  for (b in list(beta, beta.scale))
    if (!is.numeric(b) || length(b) != 1L || !is.finite(b) || b < 0)
      stop("'beta' and 'beta.scale' must be single finite numbers, greater than or equal to zero")
  if (!is.numeric(permutations) || length(permutations) != 1L ||
      !is.finite(permutations) || permutations < 0 || permutations != round(permutations))
    stop("'permutations' must be a non-negative whole number")
  null <- if (is.null(null)) stats::update(formula, . ~ 1) else stats::update(formula, null)

  frames <- bs_nested_frames(formula, null, data)
  y <- as.vector(stats::model.response(frames$model))
  if (!is.numeric(y)) stop("the response must be numeric")
  y0 <- as.vector(stats::model.response(frames$null))
  if (!isTRUE(all.equal(y, y0))) stop("the two models must have the same response")
  X <- stats::model.matrix(stats::terms(frames$model), frames$model)
  X1 <- stats::model.matrix(stats::terms(frames$null), frames$null)
  n <- length(y)
  if (!("(Intercept)" %in% colnames(X1)))
    stop("the model under the null hypothesis must have an intercept")

  qrX <- qr(X)
  qr1 <- qr(X1)
  if (qr1$rank < ncol(X1))
    stop("the explanatory variables of the model under the null hypothesis are collinear")
  if (qr(cbind(X1, X))$rank > qrX$rank)
    stop("the model under the null hypothesis is not nested in the complete model")
  df <- qrX$rank - qr1$rank
  if (df < 1L)
    stop("the null hypothesis sets no coefficient of the complete model to zero")
  if (n <= qrX$rank) stop("not enough observations to fit the complete model")
  if (permutations > 0 && ncol(X1) > 1L)
    stop("the permutation p-value is only available when the model under the ",
         "null hypothesis only has the intercept")

  fit <- bs_null_fit(X1, y, beta, beta.scale, nstart, tol = tol, maxit = maxit)
  names(fit$coefficients) <- colnames(X1)
  u <- fit$residuals / sqrt(fit$sigma2)
  w <- exp(-beta * u^2 / 2)
  psi <- w * u

  # explained sum of squares of psi on the complete model, beyond the null one
  ess.x <- sum(qr.fitted(qrX, psi)^2)
  ess <- ess.x - sum(qr.fitted(qr1, psi)^2)
  st <- c(R = (2 * beta + 1)^1.5 * ess, Q = n * ess / sum(psi^2))
  pv <- stats::pchisq(st, df = df, lower.tail = FALSE)

  stat <- st[statistic]
  parameter <- df
  names(parameter) <- "df"
  meth <- paste0("Beta-score test for the coefficients of a linear regression model (beta = ",
                 format(beta),
                 if (beta.scale != beta) paste0(", scale with beta = ", format(beta.scale)),
                 ")")
  p.value <- unname(pv[statistic])
  if (permutations > 0) {
    # with only the intercept under the null hypothesis the sum of psi is zero
    # and its second order moment does not change with the permutations
    QX <- qr.Q(qrX)[, seq_len(qrX$rank), drop = FALSE]
    count <- 0
    left <- permutations
    while (left > 0) {
      m <- min(left, 1000)
      P <- vapply(seq_len(m), function(j) psi[sample.int(n)], numeric(n))
      count <- count + sum(colSums(crossprod(QX, P)^2) >= ess.x * (1 - 1e-12))
      left <- left - m
    }
    p.value <- (1 + count) / (1 + permutations)
    meth <- paste0(meth, ", p-value from ", permutations, " permutations")
  }

  out <- list(statistic = stat,
              parameter = parameter,
              p.value = p.value,
              method = meth,
              data.name = paste(paste(deparse(formula), collapse = " "), "against",
                                paste(deparse(null), collapse = " ")),
              statistics = st,
              p.values = pv,
              fit = fit[c("coefficients", "sigma2", "residuals", "objective",
                          "converged", "nroots")],
              weights = w,
              beta = beta,
              beta.scale = beta.scale)
  if (permutations > 0) out$permutations <- permutations
  class(out) <- "htest"
  out
}
