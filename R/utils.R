#' Constant of the Breusch-Pagan beta-score test-statistic
#'
#' The constant that divides the explained sum of squares in the Breusch-Pagan
#' \eqn{\beta}-score LM test-statistic. It equals 2 for \code{beta = 0}, which
#' gives the classical Breusch-Pagan test-statistic.
#'
#' @param beta Numeric vector of tuning parameters, \code{beta >= 0}.
#' @return A numeric vector of the same length as \code{beta}.
#' @keywords internal
#' @noRd
cte_R <- function(beta) {
  2 * (2 * beta^2 + 1) / (2 * beta + 1)^2.5 - beta^2 / (beta + 1)^3
}

#' Density power divergence objective function
#'
#' The quantity \eqn{(2\pi)^{\beta/2}(\widehat{H}_{n,\beta}(\theta) - 1/\beta)}
#' of the homoscedastic normal model. The restricted minimum density power
#' divergence estimator is the solution of the estimating equations with the
#' smallest value of this function, so it is the criterion used to choose among
#' the several solutions that the equations may have.
#'
#' It diverges as \code{beta} tends to zero, where the estimating equations have
#' a single solution and no choice has to be made, so \code{NA} is returned.
#'
#' @param res Numeric vector of residuals.
#' @param s2 Positive scalar, the estimate of the error variance.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @return A scalar, or \code{NA_real_} when \code{beta} is zero.
#' @keywords internal
#' @noRd
dpd_objective <- function(res, s2, beta) {
  if (beta <= 0) return(NA_real_)
  u <- res / sqrt(s2)
  s2^(-beta / 2) * ((1 + beta)^(-1 / 2) - (1 + 1 / beta) * mean(exp(-beta * u^2 / 2)))
}

#' The three beta-score test-statistics
#'
#' @param res Numeric vector of residuals of the restricted fit.
#' @param s2 Positive scalar, the estimate of the error variance.
#' @param Z Numeric matrix of the variables that drive the heteroscedasticity,
#'   without the column of ones.
#' @param beta Scalar tuning parameter.
#' @return A named numeric vector with the Breusch-Pagan (\code{R}), the Koenker
#'   (\code{Q}) and the orthogonalized Koenker (\code{Q.o}) test-statistics.
#' @keywords internal
#' @noRd
bs_statistics <- function(res, s2, Z, beta) {
  n <- length(res)
  u <- res / sqrt(s2)
  eg2 <- exp(-beta * u^2 / 2)
  v <- eg2 * (u^2 - 1) + beta / (beta + 1)^1.5
  w <- eg2 * u
  den <- sum(eg2 * (1 - beta * u^2))
  if (abs(den) < .Machine$double.eps^0.5) {
    warning("the orthogonalization denominator is too close to zero; ",
            "the orthogonalized statistic is unavailable")
    kappa <- NA_real_
  } else {
    kappa <- sum(eg2 * u * (2 + beta - beta * u^2)) / den
  }

  Zc <- scale(Z, center = TRUE, scale = FALSE)
  s <- apply(Zc, 2, function(z) sqrt(sum(z^2)))
  if (any(!is.finite(s)) || any(s <= 0))
    stop("the matrix of variables driving the heteroscedasticity has a constant column")
  Zb <- cbind(1, sweep(Zc, 2, s, "/"))

  qrZ <- qr(Zb)
  if (qrZ$rank < ncol(Zb))
    stop("the variables driving the heteroscedasticity are collinear, ",
         "the design matrix has rank ", qrZ$rank, " and ", ncol(Zb), " columns")
  ess <- function(a) {
    aj <- qr.fitted(qrZ, a)
    sum((aj - mean(a))^2)
  }
  tss <- function(a) sum((a - mean(a))^2)

  c(R   = ess(v) / cte_R(beta),
    Q   = n * ess(v) / tss(v),
    Q.o = if (is.na(kappa)) NA_real_ else {
      v.o <- v - kappa * w
      n * ess(v.o) / tss(v.o)
    },
    kappa = kappa)
}

# Internal: generalized score test-statistic (Boos, 1992) --------------------
# The numerator is the one of the Koenker beta-score test-statistic, and the
# effect of estimating the regression coefficients is in the covariance matrix.
bs_generalized <- function(res, s2, X, Z, beta, kappa) {
  if (is.na(kappa)) return(NA_real_)
  u <- res / sqrt(s2)
  eg2 <- exp(-beta * u^2 / 2)
  v <- eg2 * (u^2 - 1) + beta / (beta + 1)^1.5
  w <- eg2 * u
  v <- v - mean(v)
  w <- w - mean(w)
  Zc <- scale(Z, center = TRUE, scale = FALSE)
  Zc <- sweep(Zc, 2, apply(Zc, 2, function(z) sqrt(sum(z^2))), "/")
  qz <- qr.Q(qr(Zc))
  dx <- qr(X)
  qx <- qr.Q(dx)[, seq_len(dx$rank), drop = FALSE]
  sc <- crossprod(qz, v)
  covm <- mean(v^2) * diag(ncol(qz)) -
    (2 * kappa * mean(v * w) - kappa^2 * mean(w^2)) * tcrossprod(crossprod(qz, qx))
  drop(crossprod(sc, solve(covm, sc)))
}

#' White's variables for the scedastic function
#'
#' Builds the matrix formed by a set of regressors, their squares and their
#' cross-products, which is the choice of variables driving the
#' heteroscedasticity that gives White's test.
#'
#' Columns that are constant, or that repeat a column already present, are
#' dropped. This happens, for instance, with the square of a dummy variable, or
#' when a regressor is already the square of another one.
#'
#' @param X Numeric matrix of regressors, without the column of ones.
#' @return A numeric matrix with the original columns, their squares and their
#'   cross-products, after removing constant and duplicated columns.
#' @examples
#' X <- cbind(a = 1:10, b = rep(0:1, 5))
#' whiteterms(X)
#' @export
whiteterms <- function(X) {
  X <- as.matrix(X)
  p <- ncol(X)
  nm <- colnames(X)
  if (is.null(nm)) nm <- paste0("x", seq_len(p))
  out <- X
  colnames(out) <- nm
  for (j in seq_len(p)) {
    for (k in j:p) {
      cl <- X[, j] * X[, k]
      nmjk <- if (j == k) paste0("I(", nm[j], "^2)") else paste0(nm[j], ":", nm[k])
      out <- cbind(out, cl)
      colnames(out)[ncol(out)] <- nmjk
    }
  }
  keep <- rep(TRUE, ncol(out))
  for (j in seq_len(ncol(out))) {
    if (stats::sd(out[, j]) == 0) { keep[j] <- FALSE; next }
    if (j > 1) {
      for (k in seq_len(j - 1)) {
        if (!keep[k]) next
        d <- out[, j] - out[, k]
        if (max(abs(d)) <= 1e-12 * max(1, max(abs(out[, k])))) { keep[j] <- FALSE; break }
      }
    }
  }
  out[, keep, drop = FALSE]
}

#' Pitman asymptotic relative efficiency under normal errors
#'
#' The Pitman asymptotic relative efficiency of the Breusch-Pagan
#' \eqn{\beta}-score LM test-statistic with respect to the classical one,
#' \eqn{\beta = 0}, under normally distributed errors. It is greater than one
#' and increasing in \eqn{\beta}, and it is the factor by which the sample size
#' has to be multiplied to reach the same local power.
#'
#' @param beta Numeric vector of tuning parameters, \code{beta >= 0}.
#' @return A numeric vector of the same length as \code{beta}.
#' @examples
#' bsare(c(0, 0.1, 0.2, 0.3, 0.5))
#' @export
bsare <- function(beta) {
  8 * (beta + 1)^5 / (beta^2 + 2)^2 *
    ((2 * beta^2 + 1) / (2 * (2 * beta + 1)^2.5) - beta^2 / (4 * (beta + 1)^3))
}
