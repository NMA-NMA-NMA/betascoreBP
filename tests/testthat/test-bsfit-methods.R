test_that("bsfit methods extract fitted observations and coefficients", {
  set.seed(43)
  d <- data.frame(x = runif(40), group = factor(rep(c("a", "b"), 20)))
  d$y <- 3 + d$x + (d$group == "b") + rnorm(40)
  rownames(d) <- paste0("obs", seq_len(nrow(d)))
  d$x[3] <- NA
  for (beta in c(0, 0.3)) {
    fit <- bsfit(y ~ x + group, data = d, beta = beta, nstart = 0)
    if (beta == 0) {
      ols <- lm(y ~ x + group, data = d)
      expect_equal(coef(fit), coef(ols), tolerance = 1e-10)
      expect_equal(fitted(fit), fitted(ols), tolerance = 1e-10)
      expect_equal(residuals(fit), residuals(ols), tolerance = 1e-10)
    }
    expect_identical(coef(fit), fit$coefficients)
    expect_equal(unname(fitted(fit)), as.vector(fit$x %*% fit$coefficients))
    expect_equal(unname(residuals(fit)), fit$residuals)
    expect_equal(unname(fitted(fit) + residuals(fit)), fit$y)
    expect_identical(names(fitted(fit)), rownames(fit$x))
    expect_identical(names(residuals(fit)), rownames(fit$x))
    expect_false("obs3" %in% names(residuals(fit)))
    result <- summary(fit)
    expect_s3_class(result, "summary.bsfit")
    expect_identical(result$coefficients, coef(fit))
    expect_equal(result$residuals, quantile(residuals(fit)))
    expect_equal(result$sigma2, fit$sigma2)
    expect_equal(result$nobs, nrow(fit$x))
    expect_equal(result$nroots, fit$nroots)
    expect_output(print(result), "Converged:")
  }
})

test_that("methods also work for the fit retained by bstest", {
  set.seed(44)
  d <- data.frame(x = runif(30), z = runif(30), y = rnorm(30))
  d$z[2] <- NA
  fit <- bstest(y ~ x, ~ z, d, beta = 0, nstart = 0)$fit
  expect_length(fitted(fit), 29)
  expect_false("2" %in% names(residuals(fit)))
  expect_equal(unname(fitted(fit) + residuals(fit)), fit$y)
})

test_that("methods agree with lm for transformed and no-intercept models", {
  set.seed(9876)
  d <- data.frame(x = rnorm(60), g = factor(rep(letters[1:3], 20)))
  d$y <- 2 + 1.5 * d$x + as.numeric(d$g) + rnorm(60)
  rownames(d) <- paste0("r", seq_len(nrow(d)))
  d$x[5] <- NA
  d$y[17] <- NA
  for (formula in list(y ~ 0 + g + x, y ~ poly(x, 2, raw = TRUE) * g)) {
    fit <- bsfit(formula, d, beta = 0, nstart = 0, all.roots = TRUE)
    ref <- lm(formula, d)
    expect_equal(coef(fit), coef(ref), tolerance = 1e-9)
    expect_equal(fitted(fit), fitted(ref), tolerance = 1e-9)
    expect_equal(residuals(fit), residuals(ref), tolerance = 1e-9)
    expect_false(any(c("r5", "r17") %in% names(fitted(fit))))
    expect_length(fit$roots, 1)
  }
})

test_that("offset terms are rejected instead of silently ignored", {
  d <- transform(mtcars, off = seq_len(nrow(mtcars)) / 2)
  expect_error(bsfit(mpg ~ wt + offset(off), d, beta = 0), "offset terms")
  expect_error(bstest(mpg ~ wt + offset(off), data = d, beta = 0), "offset terms")
  expect_error(bspath(mpg ~ wt + offset(off), data = d, beta = 0), "offset terms")
  expect_error(bstest(mpg ~ wt, ~ wt + offset(off), data = d, beta = 0), "offset terms")
  expect_error(bspath(mpg ~ wt, ~ wt + offset(off), data = d, beta = 0), "offset terms")
  for (fit in list(lm(mpg ~ wt + offset(off), data = d),
                   lm(mpg ~ wt, data = d, offset = off))) {
    expect_error(bstest(fit, beta = 0), "offset terms")
    expect_error(bspath(fit, beta = 0), "offset terms")
  }
})
