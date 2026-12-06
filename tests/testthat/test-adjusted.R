# Tests of indep_test_adjusted_pvalue

test_that("perm_pvalue agrees with direct calculation", {
  set.seed(1)
  A <- round(rnorm(50), 1)
  t <- c(-1, 0, 0.3, 5, A[7])
  direct <- sapply(t, function(v) (1 + sum(A >= v))/(length(A) + 1))
  expect_equal(Rindep:::perm_pvalue(t, A), direct)
})

test_that("adjusted p value runs for continuous data", {
  set.seed(2)
  x <- runif(60)
  y <- (x - 0.5)^2 + rnorm(60, 0, 0.1)
  out <- indep_test_adjusted_pvalue(x, y, B=c(200, 200), maxProcessor=1,
                                    SuppressMessages=TRUE, seed=3)
  expect_equal(names(out$p.values), c("xi", "dCor", "HHG", "MI"))
  expect_true(out$adjusted.p.value >= min(out$p.values) - 1e-8)
  expect_true(out$adjusted.p.value < 0.05)
  out2 <- indep_test_adjusted_pvalue(x, y, B=c(200, 200), maxProcessor=1,
                                     SuppressMessages=TRUE, seed=3)
  expect_identical(out, out2)
  xm <- matrix(rnorm(120), 60, 2)
  out3 <- indep_test_adjusted_pvalue(xm, cbind(rnorm(60), rnorm(60)), B=100,
                                     maxProcessor=1, SuppressMessages=TRUE)
  expect_equal(names(out3$p.values), c("RV", "HHG", "Ball"))
  expect_equal(out3$B, c(100L, 100L))
})

test_that("adjusted p value runs for discrete data and with TS", {
  set.seed(4)
  x <- sample(1:5, 80, replace=TRUE)
  y <- rpois(80, 1 + (x - 3)^2/2)
  out <- indep_test_adjusted_pvalue(table(x, y), B=c(200, 200), maxProcessor=1,
                                    SuppressMessages=TRUE)
  expect_equal(names(out$p.values), c("BKR", "HHG", "ChiSquare"))
  TS <- function(x, y) c(sq=abs(cor(x[, 1]^2, y[, 1])), lin=abs(cor(x[, 1], y[, 1])))
  out2 <- indep_test_adjusted_pvalue(x, y, TS=TS, B=c(100, 100), maxProcessor=1,
                                     SuppressMessages=TRUE)
  expect_equal(names(out2$p.values), c("sq", "lin"))
  expect_error(indep_test_adjusted_pvalue(x, y, TS=TS, doMethods="abc", B=50,
                                          maxProcessor=1, SuppressMessages=TRUE))
})

test_that("adjusted p values are roughly uniform under independence", {
  set.seed(5)
  p <- replicate(30, indep_test_adjusted_pvalue(rnorm(30), rnorm(30), B=c(100, 100),
                                                maxProcessor=1, SuppressMessages=TRUE,
                                                doMethods=c("Pearson", "Kendall", "dCor"))$adjusted.p.value)
  expect_true(mean(p < 0.05) < 0.25)
  expect_true(mean(p) > 0.3 && mean(p) < 0.7)
})

test_that("default combination replaces HHG and Ball for large samples", {
  big <- list(p=2, q=2, n=6000)
  expect_setequal(Rindep:::default_combined_methods(big, FALSE, TRUE), c("RV", "dCor"))
  big1 <- list(p=1, q=1, n=6000)
  expect_setequal(Rindep:::default_combined_methods(big1, FALSE, TRUE), c("dCor", "xi", "MI"))
})
