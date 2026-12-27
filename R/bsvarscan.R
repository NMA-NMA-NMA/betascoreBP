#' Robust tests of homogeneity of variances for many variables
#'
#' Applies the \eqn{\beta}-score test of homogeneity of the variances of
#' \eqn{k} groups to each of the variables measured in the same individuals,
#' for instance the methylation at each site of the genome, and computes in
#' addition a test-statistic whose denominator is estimated with all the
#' variables.
#'
#' The variables are the rows of \code{x} and the individuals its columns.
#' For each variable the minimum density power divergence estimators of the
#' locations of the groups and of the common scale are computed as in
#' \code{\link{bsvartest}}, and the table contains two test-statistics.
#'
#' \describe{
#'   \item{\code{Qo}}{The corrected test-statistic of \code{\link{bsvartest}},
#'     in which the sum of squares between groups of the variable is divided
#'     by an estimate obtained with the residuals of the same variable. It
#'     needs no assumption on the other variables.}
#'   \item{\code{Rs}}{The same sum of squares divided by the mean of those
#'     estimates over the variables, which is given in the component
#'     \code{tau2} of the result. It requires that the distribution of the
#'     errors be the same for all the variables, up to location and scale, or
#'     at least that the quantity estimated be the same. Under this assumption
#'     the denominator is estimated with all the data, which gives a more
#'     powerful test when the groups are small.}
#' }
#'
#' Both are compared with the chi-square distribution with \eqn{k - 1} degrees
#' of freedom. The assumption of \code{Rs} can be examined by dividing each
#' group at random into two groups, for which the null hypothesis holds, and
#' looking at the proportion of small p-values.
#'
#' Each variable has its own random starts, drawn from the state of the random
#' number generator at the call, so that after \code{\link{set.seed}} the
#' result is the same with and without a cluster.
#'
#' @param x A numeric matrix or data frame with the variables in the rows and
#'   the individuals in the columns.
#' @param g A vector or factor with the group of each individual, of length
#'   \code{ncol(x)}.
#' @param beta Scalar tuning parameter, \code{beta >= 0}.
#' @param nstart Number of random starts of the estimator for each variable.
#' @param adjust Method of \code{\link[stats]{p.adjust}} for the adjusted
#'   p-values.
#' @param cl A cluster created with \code{\link[parallel]{makeCluster}}, or
#'   \code{NULL} to compute the variables one after another.
#'
#' @return An object of class \code{"bsvarscan"}, a list with the components
#'   \item{table}{A data frame with a row for each variable and the columns
#'     \code{Qo} and \code{Rs}, the test-statistics, \code{p.Qo} and
#'     \code{p.Rs}, their p-values, \code{adj.Qo} and \code{adj.Rs}, the
#'     adjusted p-values, \code{scale}, the estimated common scale, and
#'     \code{tau2}, the estimate of the denominator obtained with the
#'     variable. The variables with missing values have \code{NA}.}
#'   \item{tau2}{The denominator of \code{Rs}.}
#'   \item{tau2.normal}{The value of the denominator for normal errors.}
#'   \item{n}{The sizes of the groups.}
#'   \item{beta, adjust}{The arguments.}
#'
#' @seealso \code{\link{bsvartest}} for a single variable.
#'
#' @references
#' Martin, N. (2026). Robust Levene-type tests for homogeneity of variances
#' using density power divergence, with application to DNA methylation.
#' Zenodo. \doi{10.5281/zenodo.25691088}
#'
#' Basu, A., Harris, I. R., Hjort, N. L. and Jones, M. C. (1998). Robust and
#' efficient estimation by minimising a density power divergence.
#' \emph{Biometrika}, 85, 549-559.
#'
#' @examples
#' M <- log2(methylation$b / (1 - methylation$b))
#' set.seed(1)
#' sc <- bsvarscan(M[1:100, ], methylation$group)
#' sc
#' head(sc$table)
#'
#' @export
bsvarscan <- function(x, g, beta = 0.3, nstart = 20, adjust = "BH", cl = NULL) {
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("x must be numeric")
  if (ncol(x) != length(g)) stop("the length of g must be the number of columns of x")
  if (anyNA(g)) stop("missing values are not allowed in g")
  if (!is.numeric(beta) || length(beta) != 1L || is.na(beta) || beta < 0)
    stop("beta must be a non-negative number")
  g <- factor(g)
  nj <- table(g)
  k <- length(nj)
  if (k < 2L) stop("at least two groups are needed")
  if (any(nj < 2L)) stop("every group must have at least two observations")

  cb <- beta * (1 + beta)^(-3 / 2)
  seeds <- sample.int(.Machine$integer.max, nrow(x))
  one <- function(i) {
    y <- x[i, ]
    if (anyNA(y)) return(rep(NA_real_, 3L))
    set.seed(seeds[i])
    fit <- tryCatch(bstest(y ~ g, data = data.frame(y = y, g = g), beta = beta,
                           nstart = nstart)$fit,
                    error = function(e) NULL)
    if (is.null(fit)) return(rep(NA_real_, 3L))
    s <- sqrt(fit$sigma2)
    e <- fit$residuals / s
    w <- exp(-beta * e^2 / 2)
    psi <- e * w
    rho <- w * (e^2 - 1) + cb
    kappa <- sum(e * w * (2 + beta - beta * e^2)) / sum((1 - beta * e^2) * w)
    c(sum(nj * tapply(rho, g, mean)^2), mean((rho - kappa * psi)^2), s)
  }
  if (is.null(cl)) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
    res <- lapply(seq_len(nrow(x)), one)
  } else {
    res <- parallel::parLapply(cl, seq_len(nrow(x)), one)
  }
  res <- do.call(rbind, res)

  tau2 <- mean(res[, 2L], na.rm = TRUE)
  Qo <- res[, 1L] / res[, 2L]
  Rs <- res[, 1L] / tau2
  p.Qo <- stats::pchisq(Qo, df = k - 1L, lower.tail = FALSE)
  p.Rs <- stats::pchisq(Rs, df = k - 1L, lower.tail = FALSE)
  tab <- data.frame(Qo = Qo, p.Qo = p.Qo, adj.Qo = stats::p.adjust(p.Qo, adjust),
                    Rs = Rs, p.Rs = p.Rs, adj.Rs = stats::p.adjust(p.Rs, adjust),
                    scale = res[, 3L], tau2 = res[, 2L])
  if (!is.null(rownames(x))) rownames(tab) <- rownames(x)
  out <- list(table = tab, tau2 = tau2,
              tau2.normal = (2 + 4 * beta^2) / (1 + 2 * beta)^(5 / 2) - beta^2 / (1 + beta)^3,
              n = c(nj), beta = beta, adjust = adjust)
  class(out) <- "bsvarscan"
  out
}

#' @export
print.bsvarscan <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nBeta-score tests of homogeneity of variances, beta =",
      format(x$beta, digits = digits), "\n\n")
  cat("Variables:", nrow(x$table), "\n")
  cat("Groups:", paste0(names(x$n), " (", x$n, ")", collapse = ", "), "\n")
  cat("Denominator estimated with all the variables:", format(x$tau2, digits = digits),
      " (normal errors:", format(x$tau2.normal, digits = digits), ")\n")
  cat("Variables with adjusted p-value (", x$adjust, ") below 0.05:  Qo ",
      sum(x$table$adj.Qo < 0.05, na.rm = TRUE), ",  Rs ",
      sum(x$table$adj.Rs < 0.05, na.rm = TRUE), "\n\n", sep = "")
  invisible(x)
}
