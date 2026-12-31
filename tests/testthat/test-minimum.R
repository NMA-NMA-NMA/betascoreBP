test_that("a warning is given when the objective function has no minimum", {
  set.seed(31)
  n <- 30
  d <- data.frame(x = rnorm(n), g = gl(6, 5))
  d$y <- 1 + d$x + rnorm(n)
  expect_warning(bsfit(y ~ x + g, data = d, beta = 0.15, nstart = 0), "no minimum")
  expect_warning(bstest(y ~ x + g, ~ x, data = d, beta = 0.3, nstart = 0), "no minimum")
  expect_no_warning(bsfit(y ~ x + g, data = d, beta = 0))
  expect_no_warning(bsfit(y ~ x, data = d, beta = 0.15, nstart = 0))
  expect_no_warning(bstest(y ~ x, data = d, beta = 0.3, nstart = 0))
})

test_that("one person decides the test of Koenker in the earnings of Parade", {
  skip_if_not_installed("AER")
  e <- new.env()
  utils::data("Parade2005", package = "AER", envir = e)
  d <- e$Parade2005
  f <- log(earnings) ~ age + gender + celebrity
  one <- which.max(abs(residuals(lm(f, data = d))))
  p <- function(d, b) unname(bstest(f, data = d, beta = b)$p.value)
  set.seed(1)
  expect_lt(p(d, 0), 0.001)
  expect_gt(p(d[-one, ], 0), 0.1)
  expect_equal(round(p(d, 0.15), 3), 0.524)
  expect_equal(round(p(d, 0.3), 3), 0.460)
})
