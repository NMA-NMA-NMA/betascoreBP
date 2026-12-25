test_that("branch increases only when the minimum passes to another solution", {
  skip_if_not_installed("wooldridge")
  data("hprice1", package = "wooldridge")
  set.seed(1)
  p <- bspath(price ~ bdrms + lotsize + sqrft, data = hprice1,
              beta = seq(0, 0.75, by = 0.05))
  sw <- p$path$beta[which(diff(p$path$branch) != 0) + 1L]
  expect_equal(sw, c(0.10, 0.75))
})

test_that("a single branch is found when the solution changes smoothly", {
  set.seed(1)
  d <- data.frame(x = rnorm(60))
  d$y <- 1 + d$x + rnorm(60)
  p <- bspath(y ~ x, data = d, beta = seq(0, 0.5, by = 0.05), nstart = 0)
  expect_true(all(p$path$branch == 1L))
})
