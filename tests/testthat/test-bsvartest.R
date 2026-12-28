test_that("bsvartest gives the statistics of bstest with the groups as regressors", {
  set.seed(41)
  d <- data.frame(y = c(rnorm(20), 1 + 1.5 * rnorm(25), 2 + 2 * rnorm(30)),
                  g = factor(rep(1:3, c(20, 25, 30))))
  set.seed(1); a <- bsvartest(y ~ g, data = d, beta = 0.3, nstart = 10)
  set.seed(1); b <- bstest(y ~ g, data = d, beta = 0.3, nstart = 10)
  expect_equal(unname(a$statistics), unname(b$statistics), tolerance = 1e-10)
  expect_equal(unname(a$parameter), 2)
  set.seed(1); a <- bsvartest(y ~ g, data = d, beta = 0.3, location = "common", nstart = 10)
  set.seed(1); b <- bstest(y ~ 1, ~ g, data = d, beta = 0.3, nstart = 10)
  expect_equal(unname(a$statistics), unname(b$statistics), tolerance = 1e-10)
  expect_length(a$location, 1)
})

test_that("with beta = 0 the statistics are those of the classical tests", {
  set.seed(42)
  y <- c(rnorm(15), 3 * rnorm(20), rt(25, 4))
  g <- rep(c("a", "b", "c"), c(15, 20, 25))
  n <- length(y)
  nj <- tapply(y, g, length)
  r <- y - ave(y, g)
  s2 <- mean(r^2)
  u <- r^2 / s2 - 1
  between <- sum(nj * tapply(u, g, mean)^2)
  tt <- bsvartest(y, g, beta = 0)
  expect_equal(tt$statistics[["R"]], between / 2, tolerance = 1e-8)
  expect_equal(tt$statistics[["Q"]], n * between / sum(u^2), tolerance = 1e-8)
  expect_equal(tt$statistics[["Qo"]], tt$statistics[["Q"]], tolerance = 1e-8)
  expect_equal(unname(tt$location), as.vector(tapply(y, g, mean)), tolerance = 1e-8)
  expect_equal(tt$scale, sqrt(s2), tolerance = 1e-8)
})

test_that("the formula and the default interfaces agree, and the test is invariant", {
  set.seed(43)
  d <- data.frame(y = rexp(60), g = gl(3, 20))
  set.seed(2); a <- bsvartest(y ~ g, data = d, nstart = 5)
  set.seed(2); b <- bsvartest(d$y, d$g, nstart = 5)
  expect_equal(a$statistics, b$statistics, tolerance = 1e-10)
  set.seed(2); cc <- bsvartest(10 + 4 * d$y, d$g, nstart = 5)
  expect_equal(a$statistics, cc$statistics, tolerance = 1e-6)
  expect_equal(unname(a$p.value), unname(a$p.values[["Qo"]]))
})

test_that("one outlier changes the classical tests and not the robust one", {
  set.seed(1)
  y <- rnorm(90)
  g <- gl(3, 30)
  y[1] <- 8
  expect_lt(bsvartest(y, g, beta = 0, statistic = "R")$p.value, 0.01)
  expect_gt(bsvartest(y, g, beta = 0.3, nstart = 10)$p.value, 0.10)
})

test_that("missing values are omitted and wrong inputs give an error", {
  set.seed(44)
  y <- rnorm(40)
  g <- gl(2, 20)
  y2 <- y; y2[3] <- NA
  set.seed(3); a <- bsvartest(y2, g, nstart = 5)
  set.seed(3); b <- bsvartest(y[-3], g[-3], nstart = 5)
  expect_equal(a$statistics, b$statistics, tolerance = 1e-10)
  expect_equal(unname(a$n), c(19L, 20L))
  expect_error(bsvartest(y, rep(1, 40)), "at least two groups")
  expect_error(bsvartest(y, c(1, rep(2, 39))), "at least two observations")
  expect_error(bsvartest(y ~ g + y2, data = data.frame(y, g, y2)), "y ~ g")
})

test_that("the data linewidth and cancersurv give the published summaries", {
  v <- tapply(linewidth$width, linewidth$run, var)
  expect_equal(nrow(linewidth), 165)
  expect_equal(round(as.vector(v[c(1, 5, 16)]), 3), c(0.012, 0.161, 0.371))
  expect_equal(round(as.vector(tapply(cancersurv$days, cancersurv$organ, sd)), 1),
               c(346.3, 209.9, 427.2, 1098.6, 1239.0))
  tt <- bsvartest(width ~ run, data = linewidth, beta = 0)
  r <- linewidth$width - ave(linewidth$width, linewidth$run)
  u <- r^2 / mean(r^2) - 1
  expect_equal(tt$statistics[["Q"]], 165 * sum(table(linewidth$run) * tapply(u, linewidth$run, mean)^2) / sum(u^2),
               tolerance = 1e-8)
  expect_equal(unname(tt$parameter), 17)
})
