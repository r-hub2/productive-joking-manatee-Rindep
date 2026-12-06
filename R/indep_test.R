#' Tests of Independence
#'
#' This function runs a number of tests of independence of x and y, with
#' p values found via permutation.
#'
#' If x and y are both vectors (or one-column matrices) the bivariate methods
#' are run: Pearson, Spearman, Kendall, Hoeffding, BKR (Blum-Kiefer-Rosenblatt),
#' TauStar (Bergsma-Dassios sign covariance t*), CvM (Cramer-von Mises distance
#' of the empirical copula from the independence copula), KS (the
#' corresponding Kolmogorov-Smirnov distance), xi (symmetrized Chatterjee
#' coefficient), dCor (distance correlation), HSIC (Hilbert-Schmidt
#' independence criterion, Gaussian kernels with median bandwidth), HHG
#' (Heller-Heller-Gorfine), Ball (squared ball covariance with constant weight)
#' and MI (Kraskov-Stoegbauer-Grassberger estimator of mutual information, k=5,
#' Euclidean norm within x and within y).
#' Otherwise the multivariate methods RV (RV coefficient), dCor, HSIC, HHG,
#' Ball and MI are run.
#'
#' Each column of x and y is standardized before the statistics are found.
#' All p values come from the same set of permutations of the rows of y.
#'
#' For discrete (ordinal) bivariate data either use discrete=TRUE, or give a
#' two-way table of counts as x and leave out y. In a table the values of x and
#' y are taken from the row and column names (if these are missing or not
#' numeric the scores 1, 2, .. are used). The statistics are then found from
#' the table, with ties handled properly, and a permutation of y is the same as
#' a random table with the observed margins (see \code{\link[stats]{r2dtable}}).
#' The methods for discrete data are Pearson, Spearman (midranks), Kendall
#' (tau-b), Hoeffding (with the bivariate ranks of Hmisc::hoeffd), BKR, CvM
#' (the BKR distance weighted by the product of the marginals), dCor, HHG,
#' ChiSquare
#' (Pearson's chi-square statistic) and G (likelihood ratio statistic, 2n times
#' the plug-in estimate of mutual information).
#'
#' For large data sets:
#'
#' * With StopEarly=TRUE (the default) and B > 1000, the first 1000
#'   permutations are run for all methods. For a method for which none of
#'   them reaches the observed statistic the p value is 1/1001, and the
#'   remaining permutations are not computed for it. This saves most of the
#'   run time when the null hypothesis is clearly rejected, as is usual for
#'   large data sets. It changes the type I error probability by at most
#'   1/1001.
#' * With doMethods="all" HHG and Ball are left out for sample sizes above
#'   5000, and in addition TauStar, KS, dCor, HSIC and MI above 20000, because
#'   of their run time and memory use.
#' * dCor, HSIC, HHG, Ball and MI keep several n x n matrices in memory, in
#'   each core used. The number of cores is chosen so that their total memory
#'   stays below a budget of 8 GB, which can be changed with
#'   options(Rindep.memory=...), for example options(Rindep.memory=16e9).
#' * With UseLargeSample=TRUE the p values of Pearson, Spearman, Kendall,
#'   Hoeffding, BKR, TauStar, CvM and xi (continuous bivariate data), or of
#'   Pearson, Spearman, Kendall, ChiSquare and G (discrete data), are found
#'   from their large sample distributions, without permutations. Pearson and
#'   Spearman use the t approximation of cor.test, Kendall the normal
#'   approximation (for discrete data of tau-b, with the variance corrected for
#'   ties), Hoeffding, BKR, TauStar and CvM their common limit
#'   W = sum Z_ij^2/(pi^4 i^2 j^2) (Blum, Kiefer and Rosenblatt 1961; Nandy,
#'   Weihs and Drton 2016), xi the normal limit of Chatterjee (2021), and
#'   ChiSquare and G the chi-square distribution with (I-1)(J-1) degrees of
#'   freedom. With doMethods="all" only these methods are run. For continuous
#'   bivariate data this is the default for sample sizes of 10000 or more.
#'
#' @param  x a vector or a matrix with observations in rows, or for discrete
#'           data a two-way table of counts.
#' @param  y a vector or a matrix with observations in rows, same number of
#'           observations as x. Missing if x is a table.
#' @param  TS user supplied routine to calculate test statistics for new tests.
#'           It has arguments (x, y) or (x, y, TSextra), where x and y are
#'           matrices, and returns a named vector of test statistics, with
#'           large values indicating dependence.
#' @param  TSextra (optional) list of additional info passed to TS.
#' @param  B =5000, number of permutations. If B=0 only the test statistics
#'           are calculated.
#' @param  doMethods ="all", which methods should be included? For large
#'           sample sizes "all" leaves out the slowest methods (see Details),
#'           they can be included explicitly.
#' @param  DoTransform =FALSE, should each column be transformed to (0,1)
#'           via its ranks? This does not change the rank based methods.
#' @param  seed =NULL, optional seed for the permutations.
#' @param  SuppressMessages =FALSE, should informative messages be printed?
#' @param  maxProcessor number of cores to use. If missing the number of
#'           physical cores-1 is used if the estimated run time is longer
#'           than 20 seconds. If set to 1 no parallel processing is done.
#' @param  discrete =FALSE, is the data discrete? Not needed if x is a table.
#' @param  StopEarly =TRUE, stop computing a method after 1000 permutations
#'           if none of them reaches its observed statistic (see Details)?
#' @param  UseLargeSample should p values be found from large sample theory
#'           for the methods that have one (see Details)? If missing it is
#'           TRUE for continuous bivariate data with n >= 10000, and FALSE
#'           otherwise. Ignored for multivariate data and for a user supplied
#'           TS.
#' @return An object of class \code{"Rindep_test"} with components
#'           \code{results}, \code{statistics}, \code{p.values},
#'           \code{metadata} and \code{call}.
#' @examples
#' x = runif(100)
#' y = (x-0.5)^2 + rnorm(100, 0, 0.1)
#' indep_test(x, y, B=200, maxProcessor=1)
#' #multivariate data
#' x = matrix(rnorm(200), 100, 2)
#' y = cbind(x[,1]^2+rnorm(100), rnorm(100))
#' indep_test(x, y, B=200, maxProcessor=1)
#' #a new test, here based on Spearman's rho of the squared values
#' TS = function(x, y) c(rho2=abs(cor(x^2, y^2, method="spearman")))
#' indep_test(x[,1], y[,1], TS=TS, B=200, maxProcessor=1)
#' #discrete data
#' x = rbinom(100, 4, 0.5)
#' y = rpois(100, 1 + x/2)
#' indep_test(x, y, B=200, maxProcessor=1, discrete=TRUE)
#' #the same data as a table
#' indep_test(table(x, y), B=200, maxProcessor=1)
#' @export
indep_test <- function(x, y, TS, TSextra, B=5000, doMethods="all",
                       DoTransform=FALSE, seed=NULL, SuppressMessages=FALSE,
                       maxProcessor, discrete=FALSE, StopEarly=TRUE,
                       UseLargeSample) {
  call <- match.call()
  check_count(B, "B", 0)
  B <- as.integer(B)
  if(!is.null(seed)) {
    if(length(seed) != 1L || is.na(seed) || !is.finite(seed))
      stop("seed must be NULL or a single finite number.", call.=FALSE)
    set.seed(seed)
  }
  # one seed for each chunk of permutations, drawn first so that the results
  # depend only on seed, not on the number of cores or on timing
  chunk_seeds <- sample.int(.Machine$integer.max, .max_chunks)
  discrete <- isTRUE(discrete) || missing(y)
  inp <- prepare_data(x, if(missing(y)) NULL else y, DoTransform, SuppressMessages, discrete)
  CustomTS <- !missing(TS)
  if(CustomTS) {
    TSf <- make_TS(TS, if(missing(TSextra)) NULL else TSextra)
    tobs <- check_TS_output(TSf(inp$rawx, inp$rawy))
    wfun <- perm_worker_TS
    wargs <- list(x=inp$rawx, y=inp$rawy, TSf=TSf)
  } else {
    meth <- check_methods(doMethods, inp$p, inp$q, inp$n, SuppressMessages, discrete)
  }
  # large sample theory
  biv <- inp$p == 1L && inp$q == 1L
  if(missing(UseLargeSample))
    UseLargeSample <- !discrete && biv && inp$n >= .ls_n && !CustomTS
  UseLargeSample <- isTRUE(UseLargeSample)
  if(UseLargeSample && (CustomTS || !biv)) {
    if(!SuppressMessages)
      message("Large sample p values are only available for the included methods ",
              "and bivariate data, permutations are used.")
    UseLargeSample <- FALSE
  }
  ls_meth <- character(0)
  if(UseLargeSample) {
    lsm <- if(discrete) .ls_disc else .ls_cont
    if(length(doMethods) == 1L && identical(doMethods[1L], "all")) {
      drop <- setdiff(meth, lsm)
      if(length(drop) && !SuppressMessages)
        message("UseLargeSample=TRUE: ", paste(drop, collapse=", "),
                " left out, they need permutations. They can be included with doMethods.")
      meth <- intersect(meth, lsm)
    }
    ls_meth <- intersect(meth, lsm)
  }
  if(!CustomTS) {
    tobs <- indep_stats(inp, meth, 0L)[1, ]
    wfun <- perm_worker
    perm_meth <- setdiff(meth, ls_meth)
    wargs <- list(inp=inp, meth=perm_meth)
  } else perm_meth <- names(tobs)
  pvals <- rep(NA_real_, length(tobs))
  names(pvals) <- names(tobs)
  if(length(ls_meth))
    pvals[ls_meth] <- large_sample_pvalues(tobs[ls_meth], inp, discrete)
  if(B == 0L || length(perm_meth) == 0L)
    return(new_Rindep_test(tobs, pvals, inp, B, 0L, NA_integer_, CustomTS, call,
                           large_sample=ls_meth))

  pr <- run_permutations(wfun, wargs, B, chunk_seeds,
                         if(missing(maxProcessor)) NULL else maxProcessor,
                         SuppressMessages,
                         mem=if(CustomTS) 0 else mem_per_worker(perm_meth, inp$n, discrete),
                         tobs=if(isTRUE(StopEarly)) tobs[perm_meth] else NULL)
  tp <- tobs[perm_meth]
  Tperm <- pr$Tperm[, perm_meth, drop=FALSE]
  ncores <- pr$ncores
  # p = (1 + #{T* >= T})/(B + 1), with a small tolerance for rounding; methods
  # stopped early have fewer permutations (NA in the later rows)
  tol <- 1e-10*pmax(1, abs(tp))
  cnt <- colSums(sweep(Tperm, 2, tp - tol, ">="), na.rm=TRUE)
  Bm <- colSums(!is.na(Tperm))
  pvals[perm_meth] <- (1 + cnt)/(Bm + 1)
  new_Rindep_test(tobs, pvals, inp, B, max(Bm), ncores, CustomTS, call,
                  stopped=pr$stopped, B_stopped=min(Bm), large_sample=ls_meth)
}

new_Rindep_test <- function(statistics, p.values, inp, B_requested, B_used,
                            maxProcessor, CustomTS, call, stopped=character(0),
                            B_stopped=NA_integer_, large_sample=character(0)) {
  statistics <- signif_digits(statistics)
  p.values <- round(p.values, 4)
  results <- data.frame(method=names(statistics), statistic=unname(statistics),
                        p.value=unname(p.values), row.names=NULL, check.names=FALSE)
  structure(list(results=results, statistics=statistics, p.values=p.values,
                 metadata=list(n=inp$n, dim.x=inp$p, dim.y=inp$q,
                               B.requested=B_requested, B.used=B_used,
                               maxProcessor=maxProcessor, CustomTS=CustomTS,
                               transformed=inp$DoTransform, ties=inp$ties,
                               discrete=isTRUE(inp$discrete),
                               table.dim=if(isTRUE(inp$discrete)) dim(inp$tbl) else NULL,
                               stopped=stopped, B.stopped=B_stopped,
                               large.sample=large_sample),
                 call=call), class="Rindep_test")
}

#' Methods for Rindep test results
#'
#' Print, summarize, and convert \code{Rindep_test} objects.
#'
#' @param x An object of class \code{"Rindep_test"}, or for
#'   \code{print.summary.Rindep_test}, an object of class
#'   \code{"summary.Rindep_test"}.
#' @param object An object of class \code{"Rindep_test"}.
#' @param ... Further arguments passed to the relevant method.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @return \code{print()} returns its input invisibly.
#' @name Rindep_test-methods
#' @export
print.Rindep_test <- function(x, ...) {
  cat("\nRindep tests of independence\n")
  if(isTRUE(x$metadata$discrete))
    cat("n =", x$metadata$n, " | discrete data, table",
        paste(x$metadata$table.dim, collapse=" x "), " | B =", x$metadata$B.used, "\n\n")
  else
    cat("n =", x$metadata$n, " | dim x =", x$metadata$dim.x,
        " | dim y =", x$metadata$dim.y, " | B =", x$metadata$B.used, "\n\n")
  out <- x$results
  out$statistic <- format_stats(out$statistic)
  print(out, row.names=FALSE, right=TRUE, ...)
  st <- x$metadata$stopped
  if(length(st))
    cat("\n", paste(st, collapse=", "), ": stopped after ", x$metadata$B.stopped,
        " permutations, none of which reached the observed statistic\n", sep="")
  ls <- x$metadata$large.sample
  if(length(ls))
    cat("\np values from large sample theory: ", paste(ls, collapse=", "), "\n", sep="")
  invisible(x)
}

#' @rdname Rindep_test-methods
#' @return \code{summary()} returns an object of class \code{"summary.Rindep_test"}.
#' @export
summary.Rindep_test <- function(object, ...) {
  out <- list(call=object$call, results=object$results, metadata=object$metadata)
  class(out) <- "summary.Rindep_test"
  out
}

#' @rdname Rindep_test-methods
#' @return \code{print()} of a summary returns its input invisibly.
#' @export
print.summary.Rindep_test <- function(x, ...) {
  cat("\nRindep test of independence summary\n\n")
  cat("Sample size: ", x$metadata$n, "\n", sep="")
  if(isTRUE(x$metadata$discrete))
    cat("Discrete data, table of size ", paste(x$metadata$table.dim, collapse=" x "), "\n", sep="")
  else cat("Dimensions: ", x$metadata$dim.x, " and ", x$metadata$dim.y, "\n", sep="")
  cat("Permutations requested: ", x$metadata$B.requested, "\n", sep="")
  cat("Permutations used: ", x$metadata$B.used, "\n", sep="")
  if(!is.na(x$metadata$maxProcessor)) cat("Processors used: ", x$metadata$maxProcessor, "\n", sep="")
  if(length(x$metadata$large.sample))
    cat("p values from large sample theory: ", paste(x$metadata$large.sample, collapse=", "), "\n", sep="")
  if(isTRUE(x$metadata$ties) && !isTRUE(x$metadata$discrete)) cat("Note: data has ties, broken at random for rank based methods\n")
  cat("\nTest results:\n")
  out <- x$results
  out$statistic <- format_stats(out$statistic)
  print(out, row.names=FALSE, right=TRUE)
  invisible(x)
}

#' @rdname Rindep_test-methods
#' @return \code{as.data.frame()} returns a data frame with columns
#'   \code{method}, \code{statistic} and \code{p.value}.
#' @export
as.data.frame.Rindep_test <- function(x, row.names=NULL, optional=FALSE, ...) x$results
