# p values from large sample theory

# Methods with p values from large sample theory, for continuous and for
# discrete data, and the sample size from which they are used by default.
.ls_cont <- c("Pearson", "Spearman", "Kendall", "Hoeffding", "BKR", "TauStar", "CvM", "xi")
.ls_disc <- c("Pearson", "Spearman", "Kendall", "ChiSquare", "G")
.ls_n <- 10000L

# Weights of the limit W = sum_{i,j} Z_ij^2/(pi^4 i^2 j^2), for i,j <= 40.
.bkr_lambda <- local({
  a <- 1/(pi^2*(1:40)^2)
  c(outer(a, a))
})

#' Tail probability of the limit distribution of BKR
#'
#' Under independence n times the Blum-Kiefer-Rosenblatt statistic converges
#' to W = sum Z_ij^2/(pi^4 i^2 j^2), with Z_ij iid N(0,1) (Blum, Kiefer and
#' Rosenblatt 1961). The same limit holds for the Cramer-von Mises statistic
#' of the empirical copula, and after centering and scaling for Hoeffding's D
#' and the Bergsma-Dassios t* (Nandy, Weihs and Drton 2016). P(W > q) is found
#' with the formula of Imhof (1961) from the terms with i,j <= 40, the
#' remaining terms are replaced by their mean.
#' @param q a number.
#' @return P(W > q).
#' @noRd
pW_bkr <- function(q) {
  if(!is.finite(q)) return(NA_real_)
  lam <- .bkr_lambda
  q <- q - (1/36 - sum(lam))
  if(q <= 0) return(1)
  f <- function(u) {
    lu <- outer(lam, u)
    th <- 0.5*colSums(atan(lu)) - 0.5*q*u
    rho <- exp(0.25*colSums(log1p(lu^2)))
    sin(th)/(u*rho)
  }
  v <- tryCatch(stats::integrate(f, 0, Inf, subdivisions=1000L, rel.tol=1e-9)$value,
                error=function(e)
                  stats::integrate(f, 0, Inf, subdivisions=1000L, rel.tol=1e-6)$value)
  min(1, max(0, 0.5 + v/pi))
}

#' p values from large sample theory
#'
#' Continuous data: Pearson and Spearman use the t approximation of
#' cor.test, Kendall the normal approximation with variance
#' 2(2n+5)/(9n(n-1)), Hoeffding, BKR, CvM and TauStar the limit W (see
#' pW_bkr), and xi the normal limit of sqrt(n) xi with variance 2/5 (Chatterjee
#' 2021); the two directions of xi are asymptotically uncorrelated, so the p
#' value of their maximum is 1-Phi(z)^2.
#' Discrete data: Pearson and Spearman as above, Kendall's tau-b with the
#' variance corrected for ties, ChiSquare and G the chi-square distribution
#' with (I-1)(J-1) degrees of freedom.
#' @param tobs named vector of test statistics.
#' @param inp list from prepare_xy or prepare_table.
#' @param discrete logical.
#' @return named vector of p values.
#' @noRd
large_sample_pvalues <- function(tobs, inp, discrete) {
  n <- as.numeric(inp$n)
  tp <- function(r) {
    r <- min(abs(r), 1 - 1e-15)
    2*stats::pt(r*sqrt((n - 2)/(1 - r^2)), n - 2, lower.tail=FALSE)
  }
  df <- if(discrete) (sum(inp$r > 0) - 1)*(sum(inp$c > 0) - 1) else NA
  p <- vapply(names(tobs), function(m) {
    s <- tobs[[m]]
    switch(m,
      Pearson=tp(s),
      Spearman=tp(s),
      Kendall=if(discrete) kendall_b_pvalue(s, inp)
              else 2*stats::pnorm(abs(s)/sqrt(2*(2*n + 5)/(9*n*(n - 1))), lower.tail=FALSE),
      Hoeffding=pW_bkr(n*s/30 + 1/36),
      BKR=pW_bkr(s),
      CvM=pW_bkr(s),
      TauStar=pW_bkr((n*s + 1)/36),
      xi=1 - stats::pnorm(sqrt(n/0.4)*s)^2,
      ChiSquare=stats::pchisq(s, df, lower.tail=FALSE),
      G=stats::pchisq(s, df, lower.tail=FALSE),
      NA_real_)
  }, numeric(1))
  names(p) <- names(tobs)
  p
}

#' p value of Kendall's tau-b for a table, normal approximation with ties
#'
#' S = tau_b sqrt((n0-n1)(n0-n2)) and its variance with the correction for
#' ties in both variables (Kendall 1970), the same as in cor.test.
#' @param tau absolute value of tau-b.
#' @param inp list from prepare_table.
#' @return p value.
#' @noRd
kendall_b_pvalue <- function(tau, inp) {
  n <- as.numeric(inp$n)
  tx <- as.numeric(inp$r[inp$r > 0])
  ty <- as.numeric(inp$c[inp$c > 0])
  n0 <- n*(n - 1)/2
  n1 <- sum(tx*(tx - 1))/2
  n2 <- sum(ty*(ty - 1))/2
  S <- tau*sqrt((n0 - n1)*(n0 - n2))
  v <- (n*(n - 1)*(2*n + 5) - sum(tx*(tx - 1)*(2*tx + 5)) - sum(ty*(ty - 1)*(2*ty + 5)))/18 +
    sum(tx*(tx - 1)*(tx - 2))*sum(ty*(ty - 1)*(ty - 2))/(9*n*(n - 1)*(n - 2)) +
    sum(tx*(tx - 1))*sum(ty*(ty - 1))/(2*n*(n - 1))
  if(!(v > 0)) return(1)
  2*stats::pnorm(abs(S)/sqrt(v), lower.tail=FALSE)
}
