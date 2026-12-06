test_that("indep_test runs and gives valid p values", {
  set.seed(1)
  x <- rnorm(50)
  y <- x + rnorm(50)
  out <- indep_test(x, y, B=200, maxProcessor=1, SuppressMessages=TRUE)
  expect_s3_class(out, "Rindep_test")
  expect_true(all(out$p.values > 0 & out$p.values <= 1))
  expect_true(all(out$p.values[c("Pearson", "Spearman", "Kendall", "dCor")] < 0.01))
  out2 <- indep_test(x, y, B=200, maxProcessor=1, seed=5, SuppressMessages=TRUE)
  out3 <- indep_test(x, y, B=200, maxProcessor=1, seed=5, SuppressMessages=TRUE)
  expect_equal(out2$p.values, out3$p.values)
})

test_that("p values are roughly uniform under independence", {
  set.seed(2)
  p <- replicate(40, indep_test(rnorm(30), rnorm(30), B=100, maxProcessor=1,
                                SuppressMessages=TRUE, doMethods="Kendall")$p.values)
  expect_true(mean(p < 0.05) < 0.2)
  expect_true(mean(p) > 0.3 && mean(p) < 0.7)
})

test_that("user supplied TS works", {
  set.seed(3)
  x <- rnorm(40)
  y <- x^2 + rnorm(40, 0, 0.3)
  TS <- function(x, y) c(sq=abs(cor(x[, 1]^2, y[, 1])))
  out <- indep_test(x, y, TS=TS, B=100, maxProcessor=1, SuppressMessages=TRUE)
  expect_equal(names(out$p.values), "sq")
  expect_true(out$p.values < 0.05)
})

test_that("indep_power runs", {
  f <- function(a=0) {
    x <- runif(50)
    list(x=x, y=a*x + rnorm(50, 0, 0.3))
  }
  pw <- indep_power(f, c(0, 1), B=30, maxProcessor=1, SuppressMessages=TRUE, seed=1)
  expect_equal(dim(pw), c(2, 14))
  expect_true(all(pw >= 0 & pw <= 1))
  expect_true(pw[2, "Pearson"] > pw[1, "Pearson"])
  TS <- function(x, y) c(K=cor.test(x[, 1], y[, 1], method="kendall")$p.value)
  pw2 <- indep_power(f, 1, TS=TS, With.p.value=TRUE, B=20, maxProcessor=1,
                     SuppressMessages=TRUE)
  expect_equal(names(pw2), "K")
  pw3 <- indep_power(f, 1, B=20, maxProcessor=1, SuppressMessages=TRUE, CI=TRUE)
  expect_s3_class(pw3, "Rindep_power")
})

test_that("all case studies generate valid data", {
  skip_if_not_installed("copula")
  for(cs_name in case.studies(ReturnCaseNames=TRUE)) {
    cs <- case.studies(cs_name, n=30)
    for(a in cs$param_alt) {
      d <- cs$f(a)
      expect_true(is.list(d) && !is.null(d$x) && !is.null(d$y), info=cs_name)
      expect_equal(nrow(as.matrix(d$x)), 30, info=cs_name)
      expect_equal(nrow(as.matrix(d$y)), 30, info=cs_name)
      expect_equal(c(ncol(as.matrix(d$x)), ncol(as.matrix(d$y))), cs$dims, info=cs_name)
      expect_true(all(is.finite(d$x)) && all(is.finite(d$y)), info=cs_name)
    }
  }
})

test_that("run.studies runs with a new test", {
  TS <- function(x, y) c(sq=abs(cor(x[, 1]^2, y[, 1]^2)))
  out <- suppressMessages(run.studies(c("Linear", "Quadratic"), TS=TS, n=30, B=10,
                                      maxProcessor=1, SuppressMessages=TRUE))
  expect_equal(rownames(out), c("Linear", "Quadratic"))
  expect_true("sq" %in% colnames(out))
})

test_that("results depend only on the seed", {
  f <- function(a=0) {
    x <- runif(40)
    list(x=x, y=a*x + rnorm(40, 0, 0.3))
  }
  p1 <- indep_power(f, 0.5, B=150, maxProcessor=1, SuppressMessages=TRUE, seed=9,
                    doMethods=c("Pearson", "HHG"))
  set.seed(1)
  p2 <- indep_power(f, 0.5, B=150, maxProcessor=1, SuppressMessages=TRUE, seed=9,
                    doMethods=c("Pearson", "HHG"))
  expect_identical(p1, p2)
  x <- rnorm(40)
  y <- x + rnorm(40)
  t1 <- indep_test(x, y, B=300, seed=4, maxProcessor=1, SuppressMessages=TRUE)$p.values
  t2 <- indep_test(x, y, B=300, seed=4, maxProcessor=1, SuppressMessages=TRUE)$p.values
  expect_identical(t1, t2)
})

test_that("HHG and Ball are left out by default for large samples", {
  expect_true(all(c("HHG", "Ball") %in% Rindep:::check_methods("all", 1, 1, 200)))
  big <- Rindep:::check_methods("all", 1, 1, 6000)
  expect_false(any(c("HHG", "Ball") %in% big))
  expect_true("dCor" %in% big)
  expect_message(Rindep:::check_methods("all", 2, 2, 6000, SuppressMessages=FALSE),
                 "left out")
  expect_equal(Rindep:::check_methods(c("HHG", "Pearson"), 1, 1, 6000), c("Pearson", "HHG"))
})

test_that("indep_power works with a generator that returns a table", {
  f <- function(a=0) {
    x <- sample(1:4, 100, replace=TRUE)
    list(x=x, y=rpois(100, 2*exp(a*(x-2))))
  }
  fT <- function(a=0) {d <- f(a); table(d$x, d$y)}
  p1 <- indep_power(f, c(0, 0.3), B=20, maxProcessor=1, SuppressMessages=TRUE,
                    seed=3, discrete=TRUE)
  p2 <- indep_power(fT, c(0, 0.3), B=20, maxProcessor=1, SuppressMessages=TRUE, seed=3)
  expect_identical(p1, p2)
  expect_error(indep_power(function(a) 1:10, 0, B=20, maxProcessor=1), "two-way table")
})

test_that("adjusted p value is never 0", {
  x <- 1:60
  out <- indep_test_adjusted_pvalue(x, x + rnorm(60, 0, 0.01), B=c(100, 100),
                                    maxProcessor=1, SuppressMessages=TRUE, seed=1)
  expect_true(out$adjusted.p.value >= round(1/101, 4))
})

test_that("method_info lists exactly the included methods", {
  mi <- method_info()
  expect_setequal(mi$code[mi$data == "continuous"], Rindep:::.all_methods)
  expect_setequal(mi$code[mi$data == "discrete"], Rindep:::.disc_methods)
  expect_true(all(method_info(discrete=TRUE)$data == "discrete"))
})

test_that("plot_power returns a ggplot", {
  skip_if_not_installed("ggplot2")
  pwr <- matrix(c(0.05, 0.4, 0.9, 0.05, 0.3, 0.7), 3, 2,
                dimnames=list(c("0", "0.5", "1"), c("A", "B")))
  expect_s3_class(plot_power(pwr, Smooth=FALSE), "ggplot")
  rownames(pwr) <- c("100|0", "100|0.5", "100|1")
  expect_s3_class(plot_power(pwr, Smooth=FALSE), "ggplot")
})

test_that("method_info marks the correlation tests", {
  mi <- method_info(discrete=FALSE)
  corr <- mi$code[mi$detects != "any dependence"]
  expect_setequal(corr, c("Pearson", "Spearman", "Kendall", "RV"))
})
