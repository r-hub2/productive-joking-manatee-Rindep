#' Power Estimation for Tests of Independence
#'
#' Estimate the power of various tests of independence using Rcpp and
#' parallel computing.
#'
#' For each simulation run a data set is generated with f, and the test
#' statistics are found for it and for a single random permutation of the rows
#' of y. The permuted data sets come from the null hypothesis (with the same
#' marginals), and the critical values are the 1-alpha quantiles of their
#' statistics.
#'
#' @param  f function to generate a list with matrices (or vectors) x and y,
#'           or for discrete data a two-way table of counts.
#' @param  ... additional arguments passed to f, up to 2.
#' @param  TS routine to calculate test statistics for new tests, see
#'           \code{\link{indep_test}}.
#' @param  TSextra additional info passed to TS, if necessary.
#' @param  alpha =0.05, the type I error probability of the hypothesis test.
#' @param  B =1000, number of simulation runs.
#' @param  With.p.value =FALSE, does user supplied routine return p values?
#' @param  doMethods ="all", which methods should be included? For sample sizes
#'           above 5000 "all" leaves out HHG and Ball because of their run
#'           time (and memory use), they can be included explicitly.
#' @param  DoTransform =FALSE, should each column be transformed to (0,1)
#'           via its ranks?
#' @param  SuppressMessages =FALSE, should messages be printed?
#' @param  maxProcessor number of cores to use. If missing the number of
#'           physical cores-1 is used if the estimated run time is longer than
#'           20 seconds. If set to 1 no parallel processing is done.
#' @param CI =FALSE if TRUE, return Monte Carlo standard errors and Wilson
#'           confidence intervals.
#' @param conf.level =0.95 confidence level used when CI=TRUE.
#' @param seed =NULL optional random-number seed for reproducibility.
#' @param discrete =FALSE, is the data discrete? If TRUE the methods for
#'           discrete data are used, see \code{\link{indep_test}}, and the
#'           permuted data sets are random tables with the observed margins.
#' @return By default, a numeric matrix or vector of power values. If CI=TRUE,
#'   an object of class \code{"Rindep_power"} with power estimates, Monte Carlo
#'   standard errors and Wilson confidence limits.
#' @examples
#' #The number of simulation runs B is much too small for meaningful
#' #power estimates, because of the CRAN timing rules.
#' f = function(a=0) {
#'   x = runif(100)
#'   y = a*(x-0.5)^2 + rnorm(100, 0, 0.1)
#'   list(x=x, y=y)
#' }
#' indep_power(f, c(0, 0.5), B=20, maxProcessor=1)
#' #Power of a user supplied test:
#' TS = function(x, y) c(rho2=abs(cor(x^2, y^2, method="spearman")))
#' indep_power(f, c(0, 0.5), TS=TS, B=20, maxProcessor=1)
#' #The user supplied routine finds p values:
#' TS = function(x, y) c(Kendall=cor.test(x, y, method="kendall")$p.value)
#' indep_power(f, c(0, 0.5), TS=TS, With.p.value=TRUE, B=20, maxProcessor=1)
#' #discrete data
#' f = function(a=0) {
#'   x = sample(1:5, 100, replace=TRUE)
#'   list(x=x, y=rpois(100, 2*exp(a*(x-3))))
#' }
#' indep_power(f, c(0, 0.2), B=20, maxProcessor=1, discrete=TRUE)
#' #the generator can also return a table
#' fT = function(a=0) {d = f(a); table(d$x, d$y)}
#' indep_power(fT, c(0, 0.2), B=20, maxProcessor=1)
#' @export
indep_power <- function(f, ..., TS, TSextra, alpha=0.05, B=1000,
                        With.p.value=FALSE, doMethods="all", DoTransform=FALSE,
                        SuppressMessages=FALSE, maxProcessor, CI=FALSE,
                        conf.level=0.95, seed=NULL, discrete=FALSE) {
  discrete <- isTRUE(discrete)
  if(!is.function(f)) stop("f must be a function.", call.=FALSE)
  if(!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be a single number between 0 and 1.", call.=FALSE)
  check_count(B, "B", 2)
  B <- as.integer(B)
  if(!is.numeric(conf.level) || length(conf.level) != 1L || is.na(conf.level) ||
     conf.level <= 0 || conf.level >= 1)
    stop("conf.level must be a single number between 0 and 1.", call.=FALSE)
  if(!is.null(seed)) {
    if(length(seed) != 1L || is.na(seed) || !is.finite(seed))
      stop("seed must be NULL or a single finite number.", call.=FALSE)
    set.seed(seed)
  }

  # wrapper rxy(a, b) around the user supplied generator f
  ldots <- list(...)
  nldots <- length(ldots)
  if(nldots > 2L) stop("At most two parameter vectors may be supplied through ...", call.=FALSE)
  if(nldots == 0L) {rxy <- function(a=0, b=0) f(); avals <- 0; bvals <- 0}
  if(nldots == 1L) {rxy <- function(a=0, b=0) f(a); avals <- ldots[[1]]; bvals <- 0}
  if(nldots == 2L) {rxy <- function(a=0, b=0) f(a, b); avals <- ldots[[1]]; bvals <- ldots[[2]]}
  if(length(avals) != length(bvals)) {
    if(min(length(avals), length(bvals)) > 1L)
      stop("lengths of parameter vectors are not compatible.", call.=FALSE)
    if(length(avals) == 1L) avals <- rep(avals, length(bvals))
    else bvals <- rep(bvals, length(avals))
  }

  # one seed for each chunk of simulation runs and each parameter value,
  # drawn before anything else uses random numbers
  chunk_seeds <- matrix(sample.int(.Machine$integer.max, .max_chunks*length(avals)),
                        nrow=length(avals))

  CustomTS <- !missing(TS)
  if(With.p.value && !CustomTS)
    stop("With.p.value=TRUE requires a user supplied TS.", call.=FALSE)
  TSf <- if(CustomTS) make_TS(TS, if(missing(TSextra)) NULL else TSextra) else NULL

  # first data set: check the generator, find methods and time one run
  d0 <- split_xy(rxy(avals[1], bvals[1]))
  if(is.null(d0$y)) discrete <- TRUE      # f returns a table
  inp0 <- prepare_data(d0$x, d0$y, DoTransform, SuppressMessages, discrete)
  meth <- if(CustomTS) NULL else check_methods(doMethods, inp0$p, inp0$q, inp0$n,
                                                 SuppressMessages, discrete)
  tm <- system.time(power_sims(rxy, avals[1], bvals[1], meth, TSf, 3L,
                               DoTransform, With.p.value,
                               discrete=discrete))[["elapsed"]]/3
  est <- tm*B*length(avals)
  ncores <- choose_cores(if(missing(maxProcessor)) NULL else maxProcessor,
                         est, B, SuppressMessages,
                         mem_per_worker(meth, inp0$n, discrete))
  if(!SuppressMessages && est/ncores > 30)
    message("Estimated time: ", fmt_time(est/ncores))
  # fixed chunks for each parameter value, each with its own seed, so that the
  # results depend only on seed, not on the number of cores or on timing
  K <- min(B, .max_chunks)
  Bc <- as.integer(ceiling(B/K))
  B_used <- K*Bc
  if(ncores > 1L) {
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add=TRUE)
  } else cl <- NULL
  batches <- make_batches(K, ncores)

  pwr <- NULL
  t0 <- Sys.time()
  steps <- length(batches)*length(avals)
  step <- 0L
  for(l in seq_along(avals)) {
    res <- vector("list", K)
    for(r in seq_along(batches)) {
      ids <- batches[[r]]
      res[ids] <- run_chunks(cl, ids, run_power_chunk, rxy=rxy, a=avals[l], b=bvals[l],
                             meth=meth, TSf=TSf, B=Bc, DoTransform=DoTransform,
                             With.p.value=With.p.value, seeds=chunk_seeds[l, ],
                             discrete=discrete)
      step <- step + 1L
      if(est/ncores > 30 && !SuppressMessages)
        progress_msg(step, steps, t0, "Simulations: ")
    }
    alt <- do.call(rbind, lapply(res, function(z) z$alt))
    if(With.p.value) p_l <- colMeans(alt < alpha)
    else {
      nul <- do.call(rbind, lapply(res, function(z) z$nul))
      crit <- apply(nul, 2, stats::quantile, probs=1-alpha, names=FALSE, na.rm=TRUE)
      p_l <- colMeans(sweep(alt, 2, crit, ">"))
    }
    pwr <- rbind(pwr, p_l)
  }
  colnames(pwr) <- colnames(alt)
  labels <- if(nldots == 0L) rep("", nrow(pwr))
            else if(nldots == 1L) as.character(avals)
            else paste0(avals, "|", bvals)
  rownames(pwr) <- if(nldots == 0L) NULL else labels
  format_Rindep_power(pwr, B_used, CI, conf.level, alpha, labels, seed)
}

#' Simulation runs for power estimation, run on one core
#' @param rxy generator of data.
#' @param a first parameter.
#' @param b second parameter.
#' @param meth included methods, or NULL if TSf is used.
#' @param TSf user supplied routine (wrapped), or NULL.
#' @param B number of runs.
#' @param DoTransform logical.
#' @param With.p.value logical.
#' @param seed =NULL, seed for the random number generator.
#' @param discrete =FALSE, is the data discrete?
#' @return list with matrices alt (statistics or p values of the data) and
#'   nul (statistics of permuted data).
#' @noRd
power_sims <- function(rxy, a, b, meth, TSf, B, DoTransform, With.p.value, seed=NULL,
                       discrete=FALSE) {
  if(!is.null(seed)) set.seed(seed)
  alt <- NULL
  nul <- NULL
  for(i in seq_len(B)) {
    d <- split_xy(rxy(a, b))
    inp <- prepare_data(d$x, d$y, DoTransform, TRUE, discrete || is.null(d$y))
    if(is.null(TSf)) {
      M <- indep_stats(inp, meth, 1L)
      z1 <- M[1, ]
      z2 <- M[2, ]
    } else {
      z1 <- TSf(inp$rawx, inp$rawy)
      z2 <- if(With.p.value) z1
            else TSf(inp$rawx, inp$rawy[sample(inp$n), , drop=FALSE])
    }
    if(is.null(alt)) {
      alt <- matrix(0, B, length(z1), dimnames=list(NULL, names(z1)))
      nul <- alt
    }
    alt[i, ] <- z1
    nul[i, ] <- z2
  }
  list(alt=alt, nul=nul)
}

#' Data from a generator
#'
#' A generator returns either a list with components x and y, or (for discrete
#' data) a two-way table of counts.
#' @param d output of the generator.
#' @return list with x and y, y is NULL if d is a table.
#' @noRd
split_xy <- function(d) {
  if(is.list(d) && !is.null(d$x) && !is.null(d$y)) return(list(x=d$x, y=d$y))
  if(length(dim(d)) == 2L && !is.list(d)) return(list(x=d, y=NULL))
  stop("f must return a list with components x and y, or a two-way table of counts.",
       call.=FALSE)
}

format_Rindep_power <- function(pwr, B, CI, conf.level, alpha, param_alt, seed) {
  if(!CI) {
    if(is.matrix(pwr) && nrow(pwr) == 1L) {
      nm <- colnames(pwr)
      pwr <- as.numeric(pwr[1, ])
      names(pwr) <- nm
    }
    return(round(pwr, 4))
  }
  z <- stats::qnorm(1-(1-conf.level)/2)
  den <- 1 + z^2/B
  center <- (pwr + z^2/(2*B))/den
  half <- z*sqrt(pwr*(1-pwr)/B + z^2/(4*B^2))/den
  lower <- pmax(center-half, 0)
  upper <- pmin(center+half, 1)
  mc.se <- sqrt(pwr*(1-pwr)/B)
  if(is.matrix(pwr) && nrow(pwr) == 1L) {
    nm <- colnames(pwr)
    pwr <- as.numeric(pwr[1, ]); lower <- as.numeric(lower[1, ])
    upper <- as.numeric(upper[1, ]); mc.se <- as.numeric(mc.se[1, ])
    names(pwr) <- nm; names(lower) <- nm; names(upper) <- nm; names(mc.se) <- nm
  }
  out <- list(power=round(pwr, 4), mc.se=round(mc.se, 4), lower=round(lower, 4),
              upper=round(upper, 4), B=B, conf.level=conf.level, interval="Wilson",
              alpha=alpha, param_alt=param_alt, seed=seed)
  class(out) <- "Rindep_power"
  out
}

#' Methods for Rindep power results
#'
#' Print and convert power estimates with Monte Carlo uncertainty.
#'
#' @param x An object of class \code{"Rindep_power"}.
#' @param ... Further arguments passed to the underlying print or data-frame method.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @return \code{print()} returns \code{x} invisibly.
#' @name Rindep_power-methods
#' @export
print.Rindep_power <- function(x, ...) {
  cat(sprintf("Estimated power with %.1f%% Wilson confidence intervals (B = %d)\n",
              100*x$conf.level, x$B))
  if(is.matrix(x$power)) {
    for(i in seq_len(nrow(x$power))) {
      lab <- rownames(x$power)[i]
      if(is.null(lab) || !nzchar(lab)) lab <- x$param_alt[i]
      if(!is.null(lab) && nzchar(lab)) cat("\nAlternative parameter:", lab, "\n")
      out <- data.frame(power=x$power[i, ], mc.se=x$mc.se[i, ], lower=x$lower[i, ],
                        upper=x$upper[i, ], row.names=colnames(x$power), check.names=FALSE)
      print(out, ...)
    }
  } else {
    print(data.frame(power=x$power, mc.se=x$mc.se, lower=x$lower, upper=x$upper,
                     row.names=names(x$power), check.names=FALSE), ...)
  }
  invisible(x)
}

#' @rdname Rindep_power-methods
#' @return \code{as.data.frame()} returns a data frame with the alternative
#'   parameter, method, power estimate, Monte Carlo standard error and Wilson
#'   confidence limits.
#' @export
as.data.frame.Rindep_power <- function(x, row.names=NULL, optional=FALSE, ...) {
  if(is.matrix(x$power)) {
    nr <- nrow(x$power); nc <- ncol(x$power)
    labs <- rownames(x$power); if(is.null(labs)) labs <- x$param_alt
    return(data.frame(param_alt=rep(labs, times=nc), method=rep(colnames(x$power), each=nr),
                      power=c(x$power), mc.se=c(x$mc.se), lower=c(x$lower), upper=c(x$upper),
                      row.names=NULL, check.names=FALSE))
  }
  data.frame(param_alt=rep(x$param_alt[1], length(x$power)), method=names(x$power),
             power=unname(x$power), mc.se=unname(x$mc.se), lower=unname(x$lower),
             upper=unname(x$upper), row.names=NULL, check.names=FALSE)
}
