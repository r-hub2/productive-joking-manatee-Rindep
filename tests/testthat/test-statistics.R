# Check the C++ statistics against direct (slow) calculations and against
# other packages.

stats0 <- function(x, y) indep_test(x, y, B=0, SuppressMessages=TRUE)$statistics

set.seed(111)
n <- 30
x <- rnorm(n)
y <- x^2 + rnorm(n)
s <- stats0(x, y)
R <- rank(x)
S <- rank(y)

test_that("correlation coefficients agree with cor", {
  expect_equal(unname(s["Pearson"]), signif(abs(cor(x, y)), 4))
  expect_equal(unname(s["Spearman"]), signif(abs(cor(x, y, method="spearman")), 4))
  expect_equal(unname(s["Kendall"]), signif(abs(cor(x, y, method="kendall")), 4))
})

test_that("BKR, CvM and KS agree with direct calculations", {
  cnt <- sapply(1:n, function(i) sum(R <= R[i] & S <= S[i]))
  expect_equal(unname(s["BKR"]), signif(sum((cnt/n - R*S/n^2)^2), 4))
  U <- R/(n+1)
  V <- S/(n+1)
  A <- sum((1-outer(U, U, pmax))*(1-outer(V, V, pmax)))
  expect_equal(unname(s["CvM"]), signif(A/n - sum((1-U^2)*(1-V^2))/2 + n/9, 4))
  M <- outer(1:n, 1:n, Vectorize(function(a, b) sum(R <= a & S <= b)))
  expect_equal(unname(s["KS"]), signif(sqrt(n)*max(abs(M/n - outer(1:n, 1:n)/n^2)), 4))
})

test_that("HHG agrees with direct calculation", {
  hhg <- function(x, y) {
    Dx <- as.matrix(dist(x)); Dy <- as.matrix(dist(y))
    n <- nrow(Dx); m <- n-2; tot <- 0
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
  expect_equal(unname(s["HHG"]), signif(hhg(scale(x), scale(y)), 4))
  xm <- matrix(rnorm(2*n), n, 2)
  ym <- cbind(xm[, 1]^2 + rnorm(n), rnorm(n))
  sm <- stats0(xm, ym)
  expect_equal(unname(sm["HHG"]), signif(hhg(scale(xm), scale(ym)), 4))
})

test_that("Hoeffding agrees with Hmisc", {
  skip_if_not_installed("Hmisc")
  expect_equal(unname(s["Hoeffding"]), signif(Hmisc::hoeffd(x, y)$D[1, 2], 4),
               tolerance=1e-3)
})

test_that("xi agrees with XICOR", {
  skip_if_not_installed("XICOR")
  xi <- max(XICOR::calculateXI(x, y), XICOR::calculateXI(y, x))
  expect_equal(unname(s["xi"]), signif(xi, 4))
})

test_that("dCor agrees with energy", {
  skip_if_not_installed("energy")
  expect_equal(unname(s["dCor"]), signif(energy::dcor(x, y), 4), tolerance=1e-4)
})

test_that("RV coefficient agrees with direct calculation", {
  xm <- scale(matrix(rnorm(3*n), n, 3))
  ym <- scale(cbind(xm[, 1] + rnorm(n), rnorm(n)))
  Sxy <- crossprod(xm, ym); Sxx <- crossprod(xm); Syy <- crossprod(ym)
  rv <- sum(Sxy^2)/sqrt(sum(Sxx^2)*sum(Syy^2))
  expect_equal(unname(stats0(xm, ym)["RV"]), signif(rv, 4))
})

test_that("methods depend on dimensions", {
  expect_equal(names(s), c("Pearson", "Spearman", "Kendall", "Hoeffding", "BKR",
                           "TauStar", "CvM", "KS", "xi", "dCor", "HSIC", "HHG",
                           "Ball", "MI"))
  xm <- matrix(rnorm(2*n), n, 2)
  expect_equal(names(stats0(xm, rnorm(n))), c("RV", "dCor", "HSIC", "HHG", "Ball", "MI"))
  expect_error(indep_test(xm, rnorm(n), B=0, doMethods="Kendall"))
})

test_that("TauStar agrees with the definition", {
  a <- function(z) {
    v <- abs(z[1]-z[2]) + abs(z[3]-z[4]) - abs(z[1]-z[3]) - abs(z[2]-z[4])
    if(abs(v) < 1e-9) 0 else sign(v)
  }
  set.seed(7)
  x <- rnorm(10)
  y <- x^2 + rnorm(10)
  idx <- as.matrix(expand.grid(1:10, 1:10, 1:10, 1:10))
  idx <- idx[apply(idx, 1, function(r) length(unique(r)) == 4), ]
  tstar <- mean(apply(idx, 1, function(r) a(x[r])*a(y[r])))
  out <- Rindep:::indep_stats(Rindep:::prepare_xy(x, y, FALSE, TRUE), "TauStar", 0)[1, 1]
  expect_equal(unname(out), tstar, tolerance=1e-10)
  out <- Rindep:::indep_stats(Rindep:::prepare_xy(x, x, FALSE, TRUE), "TauStar", 0)[1, 1]
  expect_equal(unname(out), 2/3, tolerance=1e-10)
})

test_that("TauStar agrees with TauStar package", {
  skip_if_not_installed("TauStar")
  expect_equal(unname(s["TauStar"]), signif(TauStar::tStar(x, y), 4), tolerance=1e-4)
})

test_that("Ball covariance agrees with the definition", {
  ball <- function(x, y) {
    Dx <- as.matrix(dist(x)); Dy <- as.matrix(dist(y)); n <- nrow(Dx); s <- 0
    for(i in 1:n) for(j in 1:n) {
      bx <- Dx[i, ] <= Dx[i, j]; by <- Dy[i, ] <= Dy[i, j]
      s <- s + (mean(bx & by) - mean(bx)*mean(by))^2
    }
    s/n^2
  }
  expect_equal(unname(s["Ball"]), signif(ball(scale(x), scale(y)), 4))
  xm <- matrix(rnorm(2*n), n, 2)
  ym <- cbind(xm[, 1]^2 + rnorm(n), rnorm(n))
  expect_equal(unname(stats0(xm, ym)["Ball"]), signif(ball(scale(xm), scale(ym)), 4))
})
