# Check the statistics for discrete data (found from the table) against
# direct calculations on the data with ties, and the discrete routines.

set.seed(222)
n <- 40
x <- sample(0:3, n, replace=TRUE)*1.5
y <- (x + sample(0:2, n, replace=TRUE))^1.3
inp <- Rindep:::prepare_table(x, y, FALSE, TRUE)
sd0 <- Rindep:::disc_stats(inp, Rindep:::.disc_methods, 0L)[1, ]

test_that("discrete correlations agree with cor", {
  expect_equal(unname(sd0["Pearson"]), abs(cor(x, y)))
  expect_equal(unname(sd0["Spearman"]), abs(cor(x, y, method="spearman")))
  expect_equal(unname(sd0["Kendall"]), abs(cor(x, y, method="kendall")))
})

test_that("discrete BKR, CvM, ChiSquare and G agree with direct calculations", {
  Fxy <- sapply(1:n, function(i) mean(x <= x[i] & y <= y[i]))
  Fx <- sapply(x, function(v) mean(x <= v))
  Fy <- sapply(y, function(v) mean(y <= v))
  expect_equal(unname(sd0["BKR"]), sum((Fxy - Fx*Fy)^2))
  M <- outer(x, y, Vectorize(function(u, v) mean(x <= u & y <= v) - mean(x <= u)*mean(y <= v)))
  expect_equal(unname(sd0["CvM"]), sum(M^2)/n)
  tb <- table(x, y)
  expect_equal(unname(sd0["ChiSquare"]),
               unname(suppressWarnings(chisq.test(tb, correct=FALSE))$statistic))
  E <- outer(rowSums(tb), colSums(tb))/n
  expect_equal(unname(sd0["G"]), 2*sum(tb[tb > 0]*log(tb[tb > 0]/E[tb > 0])))
})

test_that("discrete HHG agrees with direct calculation", {
  hhg <- function(x, y) {
    Dx <- abs(outer(x, x, "-")); Dy <- abs(outer(y, y, "-"))
    n <- length(x); m <- n-2; tot <- 0
    for(i in 1:n) for(j in 1:n) {
      if(i == j) next
      k <- (1:n)[-c(i, j)]
      ax <- Dx[i, k] <= Dx[i, j]; ay <- Dy[i, k] <= Dy[i, j]
      A <- c(sum(ax & ay), sum(ax & !ay), sum(!ax & ay), sum(!ax & !ay))
      den <- (A[1]+A[2])*(A[3]+A[4])*(A[1]+A[3])*(A[2]+A[4])
      if(den > 0) tot <- tot + m*(A[1]*A[4]-A[2]*A[3])^2/den
    }
    tot
  }
  xi <- sample(1:5, 30, replace=TRUE)
  yi <- sample(1:4, 30, replace=TRUE) + (xi > 3)
  s <- Rindep:::disc_stats(Rindep:::prepare_table(xi, yi, FALSE, TRUE), "HHG", 0L)[1, 1]
  expect_equal(unname(s), hhg(xi, yi))
})

test_that("discrete Hoeffding agrees with Hmisc", {
  skip_if_not_installed("Hmisc")
  expect_equal(unname(sd0["Hoeffding"]), Hmisc::hoeffd(x, y)$D[1, 2], tolerance=1e-4)
})

test_that("discrete dCor agrees with energy", {
  skip_if_not_installed("energy")
  expect_equal(unname(sd0["dCor"]), energy::dcor(x, y), tolerance=1e-8)
})

test_that("discrete HHG works for unequally spaced values and permuted tables", {
  xi <- sample(c(0, 1, 4, 9), 25, replace=TRUE)
  yi <- sample(c(1, 2, 5), 25, replace=TRUE)
  inp2 <- Rindep:::prepare_table(xi, yi, FALSE, TRUE)
  M <- Rindep:::disc_stats(inp2, "HHG", 3L)
  expect_equal(dim(M), c(4L, 1L))
  expect_true(all(is.finite(M) & M >= 0))
  expect_error(Rindep:::hhg_table_C(matrix(1, 2, 2), 1:3, 1:2))
})

test_that("table input gives the same results as vector input", {
  o1 <- indep_test(x, y, B=200, seed=1, maxProcessor=1, SuppressMessages=TRUE,
                   discrete=TRUE)
  o2 <- indep_test(table(x, y), B=200, seed=1, maxProcessor=1, SuppressMessages=TRUE)
  expect_s3_class(o1, "Rindep_test")
  expect_equal(names(o1$statistics), Rindep:::.disc_methods)
  expect_equal(o1$statistics, o2$statistics, tolerance=1e-6)
  expect_false("xi" %in% names(o1$statistics))
  expect_equal(o1$p.values, o2$p.values)
  expect_true(all(o1$p.values > 0 & o1$p.values <= 1))
  expect_true(o1$p.values["Kendall"] < 0.01)
})

test_that("discrete p values are roughly uniform under independence", {
  set.seed(3)
  p <- replicate(40, indep_test(sample(1:4, 30, replace=TRUE), sample(1:3, 30, replace=TRUE),
                                B=100, maxProcessor=1, SuppressMessages=TRUE,
                                discrete=TRUE, doMethods="Kendall")$p.values)
  expect_true(mean(p < 0.05) < 0.2)
  expect_true(mean(p) > 0.3 && mean(p) < 0.7)
})

test_that("discrete input is checked", {
  expect_error(indep_test(x, y, B=0, discrete=TRUE, doMethods="Ball", SuppressMessages=TRUE))
  expect_error(indep_test(cbind(x, x), y, B=0, discrete=TRUE, SuppressMessages=TRUE))
  expect_error(indep_test(matrix(c(1, -1, 2, 3), 2), B=0, SuppressMessages=TRUE))
  expect_error(indep_test(rep(1, n), y, B=0, discrete=TRUE, SuppressMessages=TRUE))
})

test_that("indep_power and run.studies work for discrete data", {
  cs <- case.studies("Poisson", n=50)
  pw <- indep_power(cs$f, cs$param_alt, B=20, maxProcessor=1, SuppressMessages=TRUE,
                    discrete=TRUE, seed=1)
  expect_equal(colnames(pw), Rindep:::.disc_methods)
  expect_true(all(pw >= 0 & pw <= 1))
  out <- suppressMessages(run.studies(c("LinearDisc", "HotCell"), n=50, B=10,
                                      maxProcessor=1, SuppressMessages=TRUE))
  expect_equal(rownames(out), c("LinearDisc", "HotCell"))
  expect_false("Ball" %in% colnames(out))
  expect_true(all(c("ChiSquare", "G") %in% colnames(out)))
})

test_that("discretized case studies have nbins values", {
  cs <- case.studies("SpiralDisc", n=80, nbins=4)
  d <- cs$f(cs$param_alt[2])
  expect_true(cs$discrete)
  expect_equal(sort(unique(d$x[, 1])), 1:4)
  expect_equal(as.vector(table(d$y[, 1])), rep(20, 4))
})
