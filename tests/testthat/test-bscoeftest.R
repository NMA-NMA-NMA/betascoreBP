test_that("beta = 0 gives the classical score test, equivalent to the F test", {
  set.seed(21)
  n <- 70
  d <- data.frame(x1 = rnorm(n), x2 = runif(n), x3 = rnorm(n))
  d$y <- 1 + d$x1 + 0.3 * d$x3 + rnorm(n)
  tt <- bscoeftest(y ~ x1 + x2 + x3, ~ x1, data = d, beta = 0, nstart = 0)
  f0 <- lm(y ~ x1, data = d)
  f1 <- lm(y ~ x1 + x2 + x3, data = d)
  lm.stat <- n * summary(lm(residuals(f0) ~ x1 + x2 + x3, data = d))$r.squared
  expect_equal(unname(tt$statistics[["Q"]]), lm.stat, tolerance = 1e-8)
  expect_equal(unname(tt$statistics[["R"]]), lm.stat, tolerance = 1e-8)
  expect_equal(unname(tt$parameter), 2)
  Fst <- anova(f0, f1)$F[2]
  expect_equal((n - 4) / 2 * lm.stat / (n - lm.stat), Fst, tolerance = 1e-8)
})

test_that("the default null hypothesis is the model with only the intercept", {
  set.seed(22)
  d <- data.frame(g = gl(3, 12), y = rnorm(36))
  a <- bscoeftest(y ~ g, data = d, nstart = 0)
  b <- bscoeftest(y ~ g, ~ 1, data = d, nstart = 0)
  expect_equal(a$statistics, b$statistics)
  expect_equal(unname(a$parameter), 2)
  # between groups sum of squares of the transformed residuals over their variance
  psi <- a$weights * a$fit$residuals / sqrt(a$fit$sigma2)
  q <- sum(tapply(psi, d$g, sum)^2 / 12) / mean(psi^2)
  expect_equal(unname(a$statistics[["Q"]]), q, tolerance = 1e-6)
})

test_that("with beta.scale = beta the fit is the one of bsfit", {
  set.seed(23)
  n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 2 - d$x1 + rnorm(n)
  d$y[1:3] <- d$y[1:3] + 12
  set.seed(1); tt <- bscoeftest(y ~ x1 + x2, ~ x1, data = d, beta = 0.3, nstart = 20)
  set.seed(1); f <- bsfit(y ~ x1, data = d, beta = 0.3, nstart = 20)
  expect_equal(unname(tt$fit$coefficients), unname(f$coefficients), tolerance = 1e-8)
  expect_equal(tt$fit$sigma2, f$sigma2, tolerance = 1e-8)
  expect_equal(unname(tt$statistics[["R"]] / tt$statistics[["Q"]]),
               (2 * 0.3 + 1)^1.5 * mean((tt$weights * f$residuals / sqrt(f$sigma2))^2),
               tolerance = 1e-8)
})

test_that("outliers in the response do not drive the robust test", {
  set.seed(24)
  n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- 1 + d$x1 + rnorm(n)                    # x2 has no effect
  top <- order(d$x2, decreasing = TRUE)[1:3]
  d$y[top] <- d$y[top] + 15
  cl <- bscoeftest(y ~ x1 + x2, ~ x1, data = d, beta = 0)
  rb <- bscoeftest(y ~ x1 + x2, ~ x1, data = d, beta = 0.3)
  expect_lt(cl$p.value, 0.05)
  expect_gt(rb$p.value, 0.05)
  expect_true(all(rb$weights[top] < 0.01))
})

test_that("the permutation p-value is the same for both statistics", {
  set.seed(25)
  d <- data.frame(g = gl(3, 6), y = rexp(18))
  set.seed(3); a <- bscoeftest(y ~ g, data = d, permutations = 199, nstart = 10)
  set.seed(3); b <- bscoeftest(y ~ g, data = d, permutations = 199, nstart = 10, statistic = "R")
  expect_equal(a$p.value, b$p.value)
  expect_true(a$p.value >= 1 / 200 && a$p.value <= 1)
  expect_equal(a$permutations, 199)
  expect_error(bscoeftest(y ~ g + x, ~ x, data = transform(d, x = rnorm(18)), permutations = 99),
               "only has the intercept")
})

test_that("a different tuning parameter for the scale changes only the estimator", {
  set.seed(26)
  n <- 60
  d <- data.frame(x = rnorm(n))
  d$y <- 1 + rlnorm(n)
  a <- bscoeftest(y ~ x, data = d, beta = 0.22, nstart = 10)
  b <- bscoeftest(y ~ x, data = d, beta = 0.22, beta.scale = 0.5, nstart = 10)
  expect_false(isTRUE(all.equal(a$fit$sigma2, b$fit$sigma2)))
  expect_equal(b$beta.scale, 0.5)
  # the transformed residuals of the null model are orthogonal to its regressors
  psi <- b$weights * b$fit$residuals
  expect_equal(sum(psi), 0, tolerance = 1e-6)
})

test_that("invalid hypotheses are rejected", {
  d <- data.frame(x1 = rnorm(20), x2 = rnorm(20), y = rnorm(20))
  expect_error(bscoeftest(y ~ x1, ~ x1 + x2, data = d), "not nested")
  expect_error(bscoeftest(y ~ x1, ~ x1, data = d), "sets no coefficient")
  expect_error(bscoeftest(y ~ x1 + x2, ~ x1 - 1, data = d), "must have an intercept")
  expect_error(bscoeftest(y ~ x1, data = d, beta = -1), "beta")
  expect_error(bscoeftest(y ~ x1, data = d, permutations = 1.5), "permutations")
})

test_that("an lm object and missing values are accepted", {
  set.seed(27)
  d <- data.frame(x1 = rnorm(30), x2 = rnorm(30))
  d$y <- d$x1 + rnorm(30)
  d$x2[4] <- NA
  a <- bscoeftest(lm(y ~ x1 + x2, data = d), ~ x1, nstart = 0)
  b <- bscoeftest(y ~ x1 + x2, ~ x1, data = d, nstart = 0)
  expect_equal(a$statistics, b$statistics)
  expect_equal(length(b$weights), 29)
})

test_that("the equality of means with beta = 0 is the one-way analysis of variance", {
  s <- bscoeftest(weight ~ feed, data = chickwts, beta = 0)$statistic[[1]]
  n <- nrow(chickwts); k <- nlevels(chickwts$feed)
  f <- summary(aov(weight ~ feed, data = chickwts))[[1]][1, "F value"]
  expect_equal((s / (k - 1)) / ((n - s) / (n - k)), f)
})

test_that("two auctions change the classical test for the means of mariokart and not the robust one", {
  without <- subset(mariokart, price < 100)
  expect_equal(nrow(mariokart) - nrow(without), 2)
  p <- function(d, beta) bscoeftest(price ~ condition, data = d, beta = beta, nstart = 10)$p.value
  expect_gt(p(mariokart, 0), 0.05)
  expect_lt(p(without, 0), 1e-6)
  expect_lt(p(mariokart, 0.22), 1e-6)
  expect_lt(p(without, 0.22), 1e-6)
})

test_that("two measurements change the classical test for the laboratories of copper", {
  expect_equal(sd(copper$measurement), 4.875, tolerance = 1e-3)   # Table 3 of the paper
  without <- subset(copper, !(measurement %in% c(38, 65)))
  p <- function(d, beta) bscoeftest(measurement ~ lab, data = d, beta = beta, nstart = 10)$p.value
  expect_gt(p(copper, 0), 0.05)
  expect_lt(p(without, 0), 0.001)
  expect_lt(p(copper, 0.22), 0.01)
  expect_lt(p(without, 0.22), 0.01)
})
