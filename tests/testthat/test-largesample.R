test_that("tail probabilities of the limit W of BKR", {
  expect_equal(Rindep:::pW_bkr(0), 1)
  expect_equal(Rindep:::pW_bkr(0.02), 0.6356, tolerance=1e-3)
  expect_equal(Rindep:::pW_bkr(0.04), 0.155789, tolerance=1e-3)
  expect_equal(Rindep:::pW_bkr(0.0583), 0.050241, tolerance=1e-3)
  expect_equal(Rindep:::pW_bkr(0.0872), 0.009814, tolerance=1e-3)
  expect_equal(Rindep:::pW_bkr(0.13), 0.00099, tolerance=2e-2)
})

test_that("large sample p values of the correlations agree with cor.test", {
  set.seed(21)
  x <- rnorm(300)
  y <- 0.1*x + rnorm(300)
  out <- indep_test(x, y, doMethods=c("Pearson", "Spearman", "Kendall"),
                    UseLargeSample=TRUE, SuppressMessages=TRUE)
  expect_setequal(out$metadata$large.sample, c("Pearson", "Spearman", "Kendall"))
  expect_equal(out$metadata$B.used, 0L)
  for(m in c("pearson", "spearman", "kendall")) {
    p <- suppressWarnings(stats::cor.test(x, y, method=m, exact=FALSE)$p.value)
    expect_equal(unname(out$p.values[tools::toTitleCase(m)]), round(p, 4))
  }
})

test_that("large sample p values for discrete data", {
  set.seed(22)
  x <- sample(1:4, 400, replace=TRUE)
  y <- pmin(5, rpois(400, 1 + 0.15*x))
  tab <- table(x, y)
  out <- indep_test(tab, doMethods=c("Pearson", "Spearman", "Kendall", "ChiSquare", "G"),
                    UseLargeSample=TRUE, SuppressMessages=TRUE)
  expect_equal(unname(out$p.values["ChiSquare"]),
               round(suppressWarnings(stats::chisq.test(tab, correct=FALSE)$p.value), 4))
  for(m in c("pearson", "spearman", "kendall")) {
    p <- suppressWarnings(stats::cor.test(x, y, method=m, exact=FALSE)$p.value)
    expect_equal(unname(out$p.values[tools::toTitleCase(m)]), round(p, 4))
  }
  e <- outer(rowSums(tab), colSums(tab))/sum(tab)
  G <- 2*sum(tab[tab > 0]*log(tab[tab > 0]/e[tab > 0]))
  expect_equal(unname(out$p.values["G"]),
               round(stats::pchisq(G, (nrow(tab) - 1)*(ncol(tab) - 1), lower.tail=FALSE), 4))
})

test_that("large sample p values are close to permutation p values", {
  set.seed(23)
  x <- runif(500)
  y <- runif(500) + 0.08*sin(6*x)
  meth <- c("Hoeffding", "BKR", "TauStar", "CvM", "xi")
  p1 <- indep_test(x, y, doMethods=meth, UseLargeSample=TRUE, SuppressMessages=TRUE)$p.values
  p2 <- indep_test(x, y, doMethods=meth, UseLargeSample=FALSE, B=2000, seed=1,
                   maxProcessor=1, SuppressMessages=TRUE)$p.values
  expect_true(all(abs(p1 - p2) < 0.06))
})

test_that("large sample theory is the default for n >= 10000", {
  set.seed(24)
  x <- rnorm(10000)
  y <- rnorm(10000)
  out <- indep_test(x, y, doMethods=c("Pearson", "BKR"), B=200,
                    maxProcessor=1, SuppressMessages=TRUE)
  expect_setequal(out$metadata$large.sample, c("Pearson", "BKR"))
  expect_equal(out$metadata$B.used, 0L)
  expect_length(intersect(Rindep:::check_methods("all", 1, 1, 10000), Rindep:::.ls_cont), 8L)
  small <- indep_test(x[1:200], y[1:200], doMethods="BKR", B=200, maxProcessor=1,
                      SuppressMessages=TRUE)
  expect_length(small$metadata$large.sample, 0)
  mixed <- indep_test(x[1:200], y[1:200], doMethods=c("BKR", "dCor"), B=200,
                      maxProcessor=1, SuppressMessages=TRUE, UseLargeSample=TRUE)
  expect_equal(mixed$metadata$large.sample, "BKR")
  expect_false(is.na(mixed$p.values["dCor"]))
})

test_that("UseLargeSample is ignored for multivariate data and a new TS", {
  set.seed(25)
  x <- matrix(rnorm(200), 100, 2)
  y <- matrix(rnorm(200), 100, 2)
  expect_message(out <- indep_test(x, y, doMethods="RV", B=100, maxProcessor=1,
                                   UseLargeSample=TRUE), "permutations are used")
  expect_length(out$metadata$large.sample, 0)
})
