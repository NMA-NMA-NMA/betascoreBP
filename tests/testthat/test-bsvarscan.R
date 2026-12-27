test_that("bsvarscan gives for each variable the corrected statistic of bsvartest", {
  M <- log2(methylation$b / (1 - methylation$b))[1:12, ]
  g <- methylation$group
  set.seed(5); sc <- bsvarscan(M, g, nstart = 10)
  expect_s3_class(sc, "bsvarscan")
  expect_equal(rownames(sc$table), rownames(M))
  for (i in c(1, 7, 12)) {
    set.seed(i); tt <- bsvartest(M[i, ], g, nstart = 10)
    expect_equal(sc$table$Qo[i], tt$statistics[["Qo"]], tolerance = 1e-6)
    expect_equal(sc$table$p.Qo[i], tt$p.values[["Qo"]], tolerance = 1e-6)
    expect_equal(sc$table$scale[i], tt$scale, tolerance = 1e-6)
    expect_equal(sc$table$Qo[i] * sc$table$tau2[i] / sc$tau2.normal, tt$statistics[["R"]], tolerance = 1e-6)
  }
})

test_that("the common denominator is the mean of the denominators of the variables", {
  M <- log2(methylation$b / (1 - methylation$b))[21:40, ]
  set.seed(6); sc <- bsvarscan(M, methylation$group, nstart = 5)
  expect_equal(sc$tau2, mean(sc$table$tau2), tolerance = 1e-12)
  expect_equal(sc$table$Rs, sc$table$Qo * sc$table$tau2 / sc$tau2, tolerance = 1e-12)
  expect_equal(sc$table$p.Rs, pchisq(sc$table$Rs, 1, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(sc$table$adj.Rs, p.adjust(sc$table$p.Rs, "BH"), tolerance = 1e-12)
  expect_equal(sc$tau2.normal, 0.6878, tolerance = 1e-4)
  expect_equal(unname(sc$n), c(19, 19))
})

test_that("the result depends only on the seed", {
  M <- log2(methylation$b / (1 - methylation$b))[1:8, ]
  set.seed(7); a <- bsvarscan(M, methylation$group, nstart = 5)
  set.seed(7); b <- bsvarscan(M, methylation$group, nstart = 5)
  expect_identical(a$table, b$table)
})

test_that("a cluster gives the same result", {
  skip_on_cran()
  M <- log2(methylation$b / (1 - methylation$b))[1:8, ]
  set.seed(8); a <- bsvarscan(M, methylation$group, nstart = 5)
  cl <- parallel::makeCluster(2)
  on.exit(parallel::stopCluster(cl))
  set.seed(8); b <- bsvarscan(M, methylation$group, nstart = 5, cl = cl)
  expect_equal(a$table, b$table, tolerance = 1e-12)
})

test_that("missing values and wrong arguments are handled", {
  M <- log2(methylation$b / (1 - methylation$b))[1:5, ]
  M[2, 3] <- NA
  set.seed(9); sc <- bsvarscan(M, methylation$group, nstart = 5)
  expect_true(all(is.na(sc$table[2, ])))
  expect_false(anyNA(sc$table[-2, ]))
  expect_equal(sc$tau2, mean(sc$table$tau2[-2]))
  expect_error(bsvarscan(M, methylation$group[-1]), "length of g")
  expect_error(bsvarscan(M, rep("a", 38)), "two groups")
  expect_error(bsvarscan(M, methylation$group, beta = -1), "non-negative")
  expect_output(print(sc), "Variables: 5")
})

test_that("three groups give two degrees of freedom", {
  set.seed(10)
  x <- matrix(rnorm(6 * 45), 6)
  g <- gl(3, 15)
  sc <- bsvarscan(x, g, nstart = 5)
  expect_equal(sc$table$p.Qo, pchisq(sc$table$Qo, 2, lower.tail = FALSE), tolerance = 1e-12)
})
