test_that("whiteterms drops constant and duplicated columns", {
  X <- cbind(a = 1:10, b = rep(0:1, 5))
  W <- whiteterms(X)
  expect_true(all(apply(W, 2, sd) > 0))
  expect_false(any(duplicated(t(W))))
  expect_true("a" %in% colnames(W))
})

test_that("bstest and bspath agree at the same beta", {
  set.seed(31)
  n <- 50
  d <- data.frame(x = runif(n, 1, 10))
  d$y <- 1 + d$x + rnorm(n)
  tt <- bstest(y ~ x, data = d, beta = 0.3, nstart = 0)
  pa <- bspath(y ~ x, data = d, beta = 0.3, nstart = 0, anchors = numeric(0))
  expect_equal(pa$path$Q.o[1], unname(tt$statistics[["Q.o"]]), tolerance = 1e-8)
  expect_equal(pa$path$R[1],   unname(tt$statistics[["R"]]),   tolerance = 1e-8)
  expect_equal(pa$df, unname(tt$parameter))
})

test_that("varformula and white change the degrees of freedom", {
  set.seed(32)
  n <- 60
  d <- data.frame(x1 = runif(n), x2 = runif(n))
  d$y <- 1 + d$x1 + d$x2 + rnorm(n)
  expect_equal(unname(bstest(y ~ x1 + x2, data = d, beta = 0, nstart = 0)$parameter), 2)
  expect_equal(unname(bstest(y ~ x1 + x2, ~ x1, data = d, beta = 0, nstart = 0)$parameter), 1)
  expect_equal(unname(bstest(y ~ x1 + x2, data = d, beta = 0, nstart = 0,
                             white = TRUE)$parameter), 5)
})

test_that("invalid arguments are rejected", {
  d <- data.frame(x = 1:20, y = rnorm(20))
  expect_error(bsfit(y ~ x, data = d, beta = -1))
  expect_error(bsfit(y ~ x, data = d, beta = c(0.1, 0.2)))
})

test_that("model and variance formulas use the same complete observations", {
  set.seed(33)
  d <- data.frame(x = runif(50), z = runif(50), group = factor(rep(1:2, 25)))
  d$y <- 1 + d$x + rnorm(50)
  d$x[1] <- NA
  d$z[2] <- NA
  rownames(d) <- paste0("row", seq_len(nrow(d)))
  complete <- d[complete.cases(d), ]

  for (beta in c(0, 0.3)) {
    actual <- bstest(y ~ x + group, ~ z + group, d, beta = beta, nstart = 0)
    expected <- bstest(y ~ x + group, ~ z + group, complete, beta = beta, nstart = 0)
    expect_equal(actual$statistics, expected$statistics)
    expect_equal(actual$fit$coefficients, expected$fit$coefficients)
    expect_length(actual$fit$residuals, nrow(complete))
    path <- bspath(y ~ x + group, ~ z + group, d, beta = beta, nstart = 0)
    reference <- bspath(y ~ x + group, ~ z + group, complete, beta = beta, nstart = 0)
    expect_equal(path$path, reference$path)
  }
})

test_that("missing transformed values and lm input are aligned", {
  set.seed(34)
  d <- data.frame(x = runif(40), z = runif(40))
  d$y <- 1 + d$x + rnorm(40)
  d$x[1] <- NA
  d$z[2] <- -1
  complete <- d[!is.na(d$x) & d$z > 0, ]
  vf <- ~ I(ifelse(z < 0, NA, z))
  fit <- lm(y ~ x, data = d, na.action = na.exclude)
  actual <- bstest(fit, vf, data = d, beta = 0, nstart = 0)
  expected <- bstest(y ~ x, vf, data = complete, beta = 0, nstart = 0)
  expect_equal(actual$statistics, expected$statistics)
  expect_equal(bspath(fit, vf, data = d, beta = 0, nstart = 0)$path,
               bspath(y ~ x, vf, data = complete, beta = 0, nstart = 0)$path)
})

test_that("different missing counts, transformed model and White terms align", {
  set.seed(35)
  d <- data.frame(x = runif(50), z = runif(50), y = rnorm(50))
  d$x[1] <- NA
  d$z[2:3] <- NA
  complete <- d[complete.cases(d), ]
  for (beta in c(0, 0.3)) {
    actual <- bstest(y ~ I(x^2), ~ z, d, beta = beta, nstart = 0, white = TRUE)
    expected <- bstest(y ~ I(x^2), ~ z, complete, beta = beta, nstart = 0, white = TRUE)
    expect_equal(actual$statistics, expected$statistics)
    expect_equal(bspath(y ~ I(x^2), ~ z, d, beta = beta, nstart = 0, white = TRUE)$path,
                 bspath(y ~ I(x^2), ~ z, complete, beta = beta, nstart = 0,
                        white = TRUE)$path)
  }
})

test_that("undefined orthogonalization does not produce a statistic", {
  Z <- matrix(c(1, 3, 2, 4), ncol = 1)
  den <- function(t) sum(exp(-c(0.1, rep(t, 3))^2 / 2) *
                         (1 - c(0.1, rep(t, 3))^2))
  u <- c(0.1, rep(uniroot(den, c(1, sqrt(3)), tol = 1e-14)$root, 3))
  expect_lt(abs(den(u[2])), .Machine$double.eps^0.5)
  expect_warning(
    result <- betascoreBP:::bs_statistics(u, 1, Z, 1),
    "orthogonalization denominator"
  )
  expect_true(is.na(result[["kappa"]]))
  expect_true(is.na(result[["Q.o"]]))
  expect_true(is.finite(result[["R"]]))
  expect_true(is.finite(result[["Q"]]))
})
