#' Adjusted p value for the combination of several tests of independence
#'
#' This function runs several tests of independence and finds the p value of
#' the combined test, which rejects the null hypothesis if the smallest of the
#' individual p values is small.
#'
#' The permutations are split into two sets. The first `B[1]` permutations give
#' the null distribution of each test statistic, and the p values of the data
#' are found from it. The next `B[2]` permutations are treated as new data sets
#' under the null hypothesis: for each the p values of all the tests are found
#' (again from the first set) and their minimum is recorded. The adjusted p
#' value is (1 + the number of these minima that are at most the smallest p
#' value of the data)/(B\[2\] + 1), so it is never 0.
#'
#' If doMethods is missing, the methods are those of a small set chosen from
#' the power studies so that for each case study one of them has good power:
#' dCor, HHG, xi and MI for bivariate data, RV, HHG and Ball for multivariate
#' data, and BKR, HHG and ChiSquare for discrete data. Each is the smallest set
#' of methods for which, in every case study of the stored power studies, the
#' best of them has a power at most 0.05 below the best of all methods. Ties
#' were broken by the mean correlation of the test statistics under the null
#' hypothesis, because more strongly correlated tests lose less power when
#' they are combined. For sample sizes above 5000 HHG and Ball are left out
#' because of their run time, and for multivariate data dCor is used instead.
#' Above 20000 the defaults are BKR and xi for bivariate data and RV for
#' multivariate data, which need neither n x n matrices nor time growing like
#' n^2.
#'
#' @param  x a vector or a matrix with observations in rows, or for discrete
#'           data a two-way table of counts, see indep_test.
#' @param  y a vector or a matrix with observations in rows. Missing if x is a
#'           table.
#' @param  TS user supplied routine to calculate test statistics for new
#'           tests, see indep_test. If given, the combined test
#'           uses the statistics it returns (or those in doMethods).
#' @param  TSextra (optional) list of additional info passed to TS.
#' @param  B =c(5000, 1000), number of permutations for the null distributions
#'           of the test statistics and for the null distribution of the
#'           smallest p value. A single number is used for both.
#' @param  doMethods which methods should be combined? If missing a default
#'           set is used (see details), "all" uses all methods.
#' @param  DoTransform =FALSE, should each column be transformed to (0,1)
#'           via its ranks?
#' @param  seed =NULL, optional seed for the permutations.
#' @param  SuppressMessages =FALSE, should informative messages be printed?
#' @param  maxProcessor number of cores to use. If missing the number of cores
#'           is chosen as in indep_test.
#' @param  discrete =FALSE, is the data discrete? Not needed if x is a table.
#' @return (invisibly) a list with the p values of the individual tests
#'           (p.values), the adjusted p value of the combined test
#'           (adjusted.p.value) and the numbers of permutations used (B).
#'           Unless SuppressMessages=TRUE these are also printed.
#' @examples
#' x = runif(100)
#' y = (x-0.5)^2 + rnorm(100, 0, 0.1)
#' indep_test_adjusted_pvalue(x, y, B=c(200, 200), maxProcessor=1)
#' #discrete data
#' x = sample(1:5, 100, replace=TRUE)
#' y = rpois(100, 1 + (x-3)^2/4)
#' indep_test_adjusted_pvalue(table(x, y), B=c(200, 200), maxProcessor=1)
#' @export
indep_test_adjusted_pvalue <- function(x, y, TS, TSextra, B=c(5000, 1000), doMethods,
                                       DoTransform=FALSE, seed=NULL,
                                       SuppressMessages=FALSE, maxProcessor,
                                       discrete=FALSE) {
  if(length(B) == 1L) B <- c(B, B)
  if(length(B) != 2L) stop("B must have length 1 or 2.", call.=FALSE)
  check_count(B[1], "B[1]", 1)
  check_count(B[2], "B[2]", 1)
  B <- as.integer(B)
  if(!is.null(seed)) {
    if(length(seed) != 1L || is.na(seed) || !is.finite(seed))
      stop("seed must be NULL or a single finite number.", call.=FALSE)
    set.seed(seed)
  }
  chunk_seeds <- sample.int(.Machine$integer.max, .max_chunks)
  discrete <- isTRUE(discrete) || missing(y)
  inp <- prepare_data(x, if(missing(y)) NULL else y, DoTransform, SuppressMessages, discrete)

  if(!missing(TS)) {
    TSf <- make_TS(TS, if(missing(TSextra)) NULL else TSextra)
    tobs <- check_TS_output(TSf(inp$rawx, inp$rawy))
    if(!missing(doMethods) && !identical(doMethods, "all")) {
      bad <- setdiff(doMethods, names(tobs))
      if(length(bad))
        stop("Method(s) not returned by TS: ", paste(bad, collapse=", "), call.=FALSE)
      meth <- doMethods
    } else meth <- names(tobs)
    wfun <- perm_worker_TS
    wargs <- list(x=inp$rawx, y=inp$rawy, TSf=TSf)
  } else {
    if(missing(doMethods)) doMethods <- default_combined_methods(inp, discrete, SuppressMessages)
    meth <- check_methods(doMethods, inp$p, inp$q, inp$n, SuppressMessages, discrete)
    tobs <- indep_stats(inp, meth, 0L)[1, ]
    wfun <- perm_worker
    wargs <- list(inp=inp, meth=meth)
  }

  pr <- run_permutations(wfun, wargs, B[1] + B[2], chunk_seeds,
                         if(missing(maxProcessor)) NULL else maxProcessor,
                         SuppressMessages,
                         mem=if(missing(TS)) mem_per_worker(meth, inp$n, discrete) else 0)
  Tperm <- pr$Tperm[, meth, drop=FALSE]
  A <- Tperm[seq_len(B[1]), , drop=FALSE]
  Tnull <- Tperm[-seq_len(B[1]), , drop=FALSE]
  # p values of the data and of the null data sets, found from A
  pdata <- numeric(length(meth))
  names(pdata) <- meth
  pnull <- matrix(0, nrow(Tnull), length(meth), dimnames=list(NULL, meth))
  for(m in meth) {
    pdata[m] <- perm_pvalue(tobs[m], A[, m])
    pnull[, m] <- perm_pvalue(Tnull[, m], A[, m])
  }
  minp_null <- apply(pnull, 1, min)
  # permutation p value of the smallest p value: (1 + #{null <= data})/(B + 1)
  adj <- (1 + sum(minp_null <= min(pdata) + 1e-12))/(length(minp_null) + 1)
  out <- list(p.values=round(pdata, 4), adjusted.p.value=round(adj, 4),
              B=c(B[1], nrow(Tnull)))
  if(!SuppressMessages) {
    message("p values of individual tests:")
    for(m in meth) message(m, ": ", round(pdata[m], 4))
    message("adjusted p value of combined tests: ", round(adj, 4))
  }
  invisible(out)
}

#' Permutation p values from a null distribution
#'
#' p = (1 + number of values in A at least t)/(length(A) + 1), with a small
#' tolerance for rounding.
#' @param t observed statistics (a vector).
#' @param A statistics of permuted data.
#' @return vector of p values.
#' @noRd
perm_pvalue <- function(t, A) {
  s <- sort(A)
  v <- t - 1e-10*pmax(1, abs(t))
  (1 + length(s) - findInterval(v, s, left.open=TRUE))/(length(s) + 1)
}

#' Default methods for the combined test
#' @param inp list from prepare_xy or prepare_table.
#' @param discrete logical.
#' @param SuppressMessages logical.
#' @return character vector.
#' @noRd
default_combined_methods <- function(inp, discrete, SuppressMessages) {
  if(discrete) return(c("BKR", "HHG", "ChiSquare"))
  biv <- inp$p == 1 && inp$q == 1
  meth <- if(biv) c("dCor", "HHG", "xi", "MI") else c("RV", "HHG", "Ball")
  if(inp$n > .huge_n) {
    meth <- if(biv) c("BKR", "xi") else "RV"
    if(!SuppressMessages)
      message("Sample size above ", .huge_n, ": only ", paste(meth, collapse=" and "),
              " are used because of run time and memory.",
              if(biv) "" else " RV detects only linear dependence.")
  } else if(inp$n > .large_n) {
    if(!SuppressMessages)
      message("Sample size above ", .large_n, ": HHG and Ball are left out because of their run time",
              if(biv) "." else ", dCor is used instead.")
    meth <- setdiff(meth, .slow_methods)
    if(!biv) meth <- c(meth, "dCor")
  }
  meth
}
