test_that("the generalized statistic is the orthogonalized one when Z is in the model", {
  set.seed(21)
  n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rexp(n), g = gl(4, 20))
  d$y <- 1 + d$x1 + d$x2 + rchisq(n, 2)
  for (b in c(0.15, 0.3)) {
    s <- bstest(y ~ x1 + x2 + g, ~ x1 + x2, data = d, beta = b, nstart = 0,
                type = "generalized")
    expect_equal(unname(s$statistics[["G"]]), unname(s$statistics[["Q.o"]]), tolerance = 1e-6)
    expect_equal(unname(s$statistic), unname(s$statistics[["G"]]))
  }
})

test_that("with beta = 0 the generalized statistic is the one of Koenker", {
  set.seed(22)
  d <- data.frame(x1 = rnorm(60), x2 = rexp(60))
  d$y <- 1 + d$x1 + d$x2 + rexp(60)
  s <- bstest(y ~ x1 + x2, data = d, beta = 0, white = TRUE, type = "generalized")$statistics
  expect_equal(unname(s[["G"]]), unname(s[["Q"]]), tolerance = 1e-8)
})

test_that("the generalized statistic agrees with its definition", {
  set.seed(23)
  n <- 100
  b <- 0.3
  d <- data.frame(x1 = rnorm(n), x2 = rexp(n))
  d$y <- 1 + d$x1 + d$x2 + rlnorm(n)
  r <- bstest(y ~ x1 + x2, data = d, beta = b, white = TRUE, nstart = 0, type = "generalized")
  u <- r$fit$residuals / sqrt(r$fit$sigma2)
  X <- cbind(d$x1, d$x2)
  Zc <- scale(cbind(X, X^2, d$x1 * d$x2), scale = FALSE)
  Xc <- scale(X, scale = FALSE)
  e <- exp(-b * u^2 / 2)
  v <- e * (u^2 - 1) + b / (1 + b)^1.5
  w <- e * u
  k <- sum(w * (2 + b - b * u^2)) / sum(e * (1 - b * u^2))
  proj <- crossprod(Zc, Xc) %*% solve(crossprod(Xc), crossprod(Xc, Zc))
  covm <- mean(v^2) * crossprod(Zc) - (2 * k * mean(v * w) - k^2 * mean(w^2)) * proj
  sc <- crossprod(Zc, v)
  expect_equal(unname(r$statistic), drop(crossprod(sc, solve(covm, sc))), tolerance = 1e-6)
  expect_gt(abs(r$statistics[["G"]] - r$statistics[["Q.o"]]), 1e-4)
  expect_named(bstest(y ~ x1, data = d)$statistics, c("R", "Q", "Q.o"))
})
