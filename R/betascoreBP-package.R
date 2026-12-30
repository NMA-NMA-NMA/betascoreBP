#' betascoreBP: Robust Beta-Score Tests for Linear Regression Models
#'
#' Robust versions of the Breusch-Pagan and Koenker tests for heteroscedasticity
#' in linear regression models, based on the restricted minimum density power
#' divergence estimator. A tuning parameter \eqn{\beta \ge 0} balances
#' robustness and efficiency, and \eqn{\beta = 0} gives the classical tests.
#'
#' The main functions are
#' \describe{
#'   \item{\code{\link{bstest}}}{the test at a single value of \eqn{\beta},
#'     which returns an object of class \code{"htest"};}
#'   \item{\code{\link{bspath}}}{the test-statistics over a grid of values of
#'     \eqn{\beta}, with a \code{plot} method;}
#'   \item{\code{\link{bsfit}}}{the restricted minimum density power divergence
#'     estimator, with several starting values;}
#'   \item{\code{\link{bsvartest}}}{the tests of homogeneity of the variances
#'     of several groups;}
#'   \item{\code{\link{bsvarscan}}}{the same tests for many variables measured
#'     in the same individuals;}
#'   \item{\code{\link{bscoeftest}}}{the tests for a subset of the coefficients
#'     of the regression model.}
#' }
#'
#' @references
#' Martin, N. (2026). Robust tests for heteroscedasticity: from
#' Breusch-Pagan under normality to Koenker under general errors.
#' arXiv:2301.07245v4.
#' \url{https://arxiv.org/abs/2301.07245v4}
#'
#' @importFrom graphics abline legend lines points
#' @importFrom stats formula mad median model.frame model.matrix model.response
#'   na.omit pchisq qchisq sd terms
#' @keywords internal
"_PACKAGE"
