test_that("memory estimate and cap on the number of cores", {
  expect_equal(Rindep:::mem_per_worker(c("Pearson", "xi"), 1e4), 0)
  expect_equal(Rindep:::mem_per_worker(c("dCor", "HHG"), 1000, discrete=TRUE), 0)
  m <- Rindep:::mem_per_worker(c("dCor", "HHG"), 1000)
  expect_equal(m, 1.1*8*5*1e6)
  old <- options(Rindep.memory=2.5*m)
  on.exit(options(old))
  nc <- Rindep:::choose_cores(NULL, 1e6, 1e6, TRUE, m)
  expect_true(nc <= 2)
})

test_that("very large samples use only fast methods by default", {
  expect_setequal(Rindep:::check_methods("all", 1, 1, 30000),
                  c("Pearson", "Spearman", "Kendall", "Hoeffding", "BKR", "CvM", "xi"))
  expect_equal(Rindep:::check_methods("all", 2, 2, 30000), "RV")
  expect_true("dCor" %in% Rindep:::check_methods("all", 1, 1, 10000))
  expect_false("HHG" %in% Rindep:::check_methods("all", 1, 1, 10000))
  expect_setequal(Rindep:::default_combined_methods(list(p=1, q=1, n=30000), FALSE, TRUE),
                  c("BKR", "xi"))
  expect_equal(Rindep:::default_combined_methods(list(p=2, q=2, n=30000), FALSE, TRUE), "RV")
})

test_that("StopEarly gives p = 1/1001 for clear rejections", {
  set.seed(5)
  x <- rnorm(60)
  y <- x + rnorm(60, 0, 0.1)
  t1 <- indep_test(x, y, B=2000, doMethods=c("Pearson", "dCor"), maxProcessor=1,
                   SuppressMessages=TRUE, seed=1)
  expect_equal(unname(t1$p.values), rep(round(1/1001, 4), 2))
  expect_setequal(t1$metadata$stopped, c("Pearson", "dCor"))
  t2 <- indep_test(x, y, B=2000, doMethods=c("Pearson", "dCor"), maxProcessor=1,
                   SuppressMessages=TRUE, seed=1, StopEarly=FALSE)
  expect_equal(unname(t2$p.values), rep(round(1/2001, 4), 2))
  expect_length(t2$metadata$stopped, 0)
})

test_that("StopEarly does not change the p values of methods that are not stopped", {
  set.seed(6)
  x <- runif(80)
  y <- (x - 0.5)^2 + rnorm(80, 0, 0.02)
  t1 <- indep_test(x, y, B=2000, doMethods=c("Pearson", "HHG"), maxProcessor=1,
                   SuppressMessages=TRUE, seed=3)
  t2 <- indep_test(x, y, B=2000, doMethods=c("Pearson", "HHG"), maxProcessor=1,
                   SuppressMessages=TRUE, seed=3, StopEarly=FALSE)
  expect_equal(t1$metadata$stopped, "HHG")
  expect_equal(t1$p.values["Pearson"], t2$p.values["Pearson"])
})
