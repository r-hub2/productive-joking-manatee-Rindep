# Internal helper functions for Rindep

# All included methods, in the order used by the C++ routine indep_perm_C.
.all_methods <- c("Pearson", "Spearman", "Kendall", "Hoeffding", "BKR", "TauStar",
                  "CvM", "KS", "xi", "RV", "dCor", "HSIC", "HHG", "Ball", "MI")

#' Included methods for given dimensions
#' @param p dimension of x.
#' @param q dimension of y.
#' @return character vector of method names.
#' @noRd
methods_for <- function(p, q) {
  if(p == 1 && q == 1) setdiff(.all_methods, "RV")
  else c("RV", "dCor", "HSIC", "HHG", "Ball", "MI")
}

#' Format test statistics for printing
#'
#' Each value is formatted on its own with 4 significant digits, so that one
#' large value does not force scientific notation on all of them.
#' @param z numeric vector.
#' @return character vector.
#' @noRd
format_stats <- function(z) {
  vapply(z, function(v) {
    if(is.na(v)) return("NA")
    format(v, digits=4, scientific=(v != 0 && abs(v) < 1e-4) || abs(v) >= 1e8)
  }, character(1))
}

# Sample size above which doMethods="all" leaves out the slowest methods
# (HHG and Ball, O(n^2 log n) per statistic and several n x n matrices).
.large_n <- 5000L
.slow_methods <- c("HHG", "Ball")

# Sample size above which doMethods="all" also leaves out the methods whose
# time per statistic grows like n^2 or that need n x n matrices, so that only
# methods with time O(n log n) and memory O(n) remain.
.huge_n <- 20000L
.quadratic_methods <- c("TauStar", "KS", "dCor", "HSIC", "MI")

# Number of permutations after which methods whose observed statistic was not
# reached by any permuted statistic are not computed any further (indep_test
# with StopEarly=TRUE).
.stop_B0 <- 1000L

#' Check requested methods
#'
#' With doMethods="all" all methods for the dimensions are used, except that
#' HHG and Ball are left out for sample sizes above 5000, and in addition
#' TauStar, KS, dCor, HSIC and MI above 20000. They can still be requested
#' explicitly.
#' @param doMethods methods requested, or "all".
#' @param p dimension of x.
#' @param q dimension of y.
#' @param n =0, sample size.
#' @param SuppressMessages =TRUE, should a message be printed when methods are
#'   left out?
#' @param discrete =FALSE, is the data discrete?
#' @return the requested methods, in the standard order.
#' @noRd
check_methods <- function(doMethods, p, q, n=0, SuppressMessages=TRUE, discrete=FALSE) {
  avail <- if(discrete) .disc_methods else methods_for(p, q)
  if(length(doMethods) < 1L || anyNA(doMethods))
    stop("doMethods must contain at least one method name.", call.=FALSE)
  if(length(doMethods) == 1L && identical(doMethods[1L], "all")) {
    if(!discrete && n > .huge_n) {
      drop <- intersect(avail, c(.slow_methods, .quadratic_methods))
      if(!SuppressMessages) {
        message("Sample size above ", .huge_n, ": ", paste(drop, collapse=", "),
                " are left out because of their run time and memory use. ",
                "They can be included with doMethods.")
        if(!(p == 1 && q == 1))
          message("For multivariate data only RV remains, which detects only linear ",
                  "dependence. For the other methods use a random subsample of the data.")
      }
      avail <- setdiff(avail, drop)
    } else if(!discrete && n > .large_n) {
      if(!SuppressMessages)
        message("Sample size above ", .large_n, ": ", paste(.slow_methods, collapse=" and "),
                " are left out because of their run time. They can be included with doMethods.")
      avail <- setdiff(avail, .slow_methods)
    }
    return(avail)
  }
  bad <- setdiff(doMethods, avail)
  if(length(bad))
    stop("Method(s) not available for ",
         if(discrete) "discrete" else if(p == 1 && q == 1) "bivariate" else "multivariate",
         " data: ", paste(bad, collapse=", "), ". Available methods are: ",
         paste(avail, collapse=", "), ".", call.=FALSE)
  avail[avail %in% doMethods]
}

#' Prepare data for the tests
#'
#' Converts x and y to matrices, checks them, optionally transforms each
#' column to (0,1) via its ranks, standardizes each column and finds ranks
#' in the bivariate case.
#' @param x vector or matrix.
#' @param y vector or matrix.
#' @param DoTransform should columns be transformed to (0,1) via ranks?
#' @param SuppressMessages should messages be suppressed?
#' @return a list.
#' @noRd
prepare_xy <- function(x, y, DoTransform=FALSE, SuppressMessages=FALSE) {
  to_mat <- function(z, nm) {
    if(is.data.frame(z)) z <- as.matrix(z)
    if(is.null(dim(z))) z <- matrix(z, ncol=1)
    if(!is.numeric(z)) stop(nm, " must be numeric.", call.=FALSE)
    if(anyNA(z) || any(!is.finite(z)))
      stop(nm, " contains missing or non-finite values.", call.=FALSE)
    storage.mode(z) <- "double"
    z
  }
  x <- to_mat(x, "x")
  y <- to_mat(y, "y")
  n <- nrow(x)
  if(nrow(y) != n)
    stop("x and y must have the same number of observations (rows).", call.=FALSE)
  if(n < 10) stop("At least 10 observations are needed.", call.=FALSE)
  ties <- any(apply(x, 2, anyDuplicated) > 0) || any(apply(y, 2, anyDuplicated) > 0)
  if(ties && !SuppressMessages)
    message("Data has ties. Rindep assumes continuous data, ties are broken at random for rank based methods. ",
            "For discrete data use discrete=TRUE.")
  if(DoTransform) {
    x <- matrix(apply(x, 2, function(z) rank(z, ties.method="random")/(n+1)), nrow=n)
    y <- matrix(apply(y, 2, function(z) rank(z, ties.method="random")/(n+1)), nrow=n)
  }
  standardize <- function(z, nm) {
    s <- apply(z, 2, stats::sd)
    if(any(s == 0)) stop(nm, " has a column with zero variance.", call.=FALSE)
    sweep(sweep(z, 2, colMeans(z)), 2, s, "/")
  }
  xs <- standardize(x, "x")
  ys <- standardize(y, "y")
  biv <- ncol(x) == 1 && ncol(y) == 1
  rx <- if(biv) as.integer(rank(xs[, 1], ties.method="random")) else integer(0)
  ry <- if(biv) as.integer(rank(ys[, 1], ties.method="random")) else integer(0)
  list(x=xs, y=ys, rawx=x, rawy=y, n=n, p=ncol(x), q=ncol(y),
       rx=rx, ry=ry, biv=biv, ties=ties, DoTransform=DoTransform)
}

#' Statistics of included methods for data and permuted data
#' @param inp list from prepare_xy or prepare_table.
#' @param meth methods to compute.
#' @param B number of permutations.
#' @param kMI =5, number of neighbors for mutual information estimator.
#' @return a (B+1) x length(meth) matrix, first row for the data.
#' @noRd
indep_stats <- function(inp, meth, B=0L, kMI=5L) {
  if(isTRUE(inp$discrete)) return(disc_stats(inp, meth, as.integer(B)))
  doit <- .all_methods %in% meth
  M <- indep_perm_C(inp$x, inp$y, inp$rx, inp$ry, doit, as.integer(B), as.integer(kMI))
  M <- M[, doit, drop=FALSE]
  colnames(M) <- .all_methods[doit]
  M
}

#' Wrap a user supplied test statistic
#' @param TS function with arguments (x, y) or (x, y, TSextra).
#' @param TSextra list passed to TS.
#' @return function of (x, y).
#' @noRd
make_TS <- function(TS, TSextra=NULL) {
  if(!is.function(TS)) stop("TS must be a function.", call.=FALSE)
  if(length(formals(TS)) >= 3L) function(x, y) check_TS_output(TS(x, y, TSextra))
  else function(x, y) check_TS_output(TS(x, y))
}

#' Check output of user supplied TS
#' @param z output of TS.
#' @return named numeric vector.
#' @noRd
check_TS_output <- function(z) {
  if(!is.numeric(z) || length(z) < 1L || anyNA(z))
    stop("TS must return a numeric vector without missing values.", call.=FALSE)
  if(is.null(names(z))) names(z) <- paste0("TS", seq_along(z))
  z
}

#' Permutation statistics, run on one core
#' @param inp list from prepare_xy.
#' @param meth methods.
#' @param B number of permutations.
#' @param seed =NULL, seed for the random number generator.
#' @return matrix of permuted statistics.
#' @noRd
perm_worker <- function(inp, meth, B, seed=NULL) {
  if(!is.null(seed)) set.seed(seed)
  indep_stats(inp, meth, B)[-1, , drop=FALSE]
}

#' Permutation statistics for a user supplied TS, run on one core
#' @param x matrix.
#' @param y matrix.
#' @param TSf function of (x, y).
#' @param B number of permutations.
#' @param seed =NULL, seed for the random number generator.
#' @return matrix of permuted statistics.
#' @noRd
perm_worker_TS <- function(x, y, TSf, B, seed=NULL) {
  if(!is.null(seed)) set.seed(seed)
  n <- nrow(y)
  out <- NULL
  for(i in seq_len(B)) {
    z <- TSf(x, y[sample(n), , drop=FALSE])
    if(is.null(out)) out <- matrix(0, B, length(z), dimnames=list(NULL, names(z)))
    out[i, ] <- z
  }
  out
}

# Largest number of chunks the simulation or permutation runs are split into.
# Each chunk has its own seed, so results depend only on the seed given by the
# user, not on the number of cores used or on timing.
.max_chunks <- 100L

#' Split chunks into batches
#'
#' Each batch is run at once (in parallel if ncores > 1), and progress is
#' reported after each batch. About 10 batches are used.
#' @param K number of chunks.
#' @param ncores number of cores.
#' @return list of chunk numbers.
#' @noRd
make_batches <- function(K, ncores) {
  size <- if(ncores == 1L) ceiling(K/10) else ncores*max(1L, floor(K/(10*ncores)))
  split(seq_len(K), ceiling(seq_len(K)/size))
}

#' Run chunks, serially or on a cluster
#' @param cl cluster or NULL.
#' @param ids chunk numbers.
#' @param fun function of the chunk number and ....
#' @param ... further arguments to fun.
#' @return list of results, in the order of ids.
#' @noRd
run_chunks <- function(cl, ids, fun, ...) {
  if(is.null(cl)) lapply(ids, fun, ...)
  else parallel::clusterApplyLB(cl, ids, fun, ...)
}

#' Run the permutations, serially or in parallel
#'
#' Estimates the run time, chooses the number of cores, splits the B
#' permutations into fixed chunks (each with its own seed) and prints
#' progress information for long runs.
#'
#' If tobs is given (indep_test with StopEarly=TRUE) the chunks with the first
#' (about) B0 permutations are run first. Methods whose observed statistic is
#' not reached by any of these permuted statistics are then not computed for
#' the remaining permutations, and their rows in Tperm are NA. If this holds
#' for all methods the remaining permutations are skipped.
#' @param wfun perm_worker or perm_worker_TS.
#' @param wargs list of arguments for wfun.
#' @param B number of permutations.
#' @param chunk_seeds seeds of the chunks.
#' @param maxProcessor user choice or NULL.
#' @param SuppressMessages logical.
#' @param mem =0, memory in bytes needed by one worker.
#' @param tobs =NULL, observed statistics, for stopping early.
#' @param B0 =.stop_B0, permutations before stopping early.
#' @return list with the matrix Tperm of permuted statistics, B_used (B
#'   rounded up to a multiple of the number of chunks), ncores and the names
#'   of the methods that were stopped early.
#' @noRd
run_permutations <- function(wfun, wargs, B, chunk_seeds, maxProcessor, SuppressMessages,
                             mem=0, tobs=NULL, B0=.stop_B0) {
  # estimate run time: the setup (repeated in each chunk) and the time per
  # permutation are timed separately; the first call also serves as warm-up
  t_setup <- system.time(do.call(wfun, c(wargs, list(B=0L))))[["elapsed"]]
  t_5 <- system.time(do.call(wfun, c(wargs, list(B=5L))))[["elapsed"]]
  est <- min(B, .max_chunks)*t_setup + B*max(t_5 - t_setup, 0)/5
  ncores <- choose_cores(maxProcessor, est, B, SuppressMessages, mem)
  if(!SuppressMessages && est/ncores > 30)
    message("Estimated time: ", fmt_time(est/ncores))
  # fixed chunks, each with its own seed
  K <- min(B, .max_chunks)
  Bc <- as.integer(ceiling(B/K))
  # chunks of the first stage (all chunks if there is no early stopping)
  K0 <- if(!is.null(tobs) && B0 < K*Bc) min(K, as.integer(ceiling(B0/Bc))) else K
  if(ncores > 1L) {
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add=TRUE)
  } else cl <- NULL
  batches <- make_batches(K0, ncores)
  if(K0 < K)
    batches <- c(batches, lapply(make_batches(K - K0, ncores), function(b) b + K0))
  nb0 <- length(make_batches(K0, ncores))
  Tperm <- vector("list", K)
  stopped <- character(0)
  t0 <- Sys.time()
  for(r in seq_along(batches)) {
    if(r == nb0 + 1L) {
      # first stage done: which methods are decided?
      T1 <- do.call(rbind, Tperm[seq_len(K0)])
      tol <- 1e-10*pmax(1, abs(tobs))
      cnt0 <- colSums(sweep(T1[, names(tobs), drop=FALSE], 2, tobs - tol, ">="))
      stopped <- names(cnt0)[cnt0 == 0]
      # a user supplied TS returns all its statistics, so it can only stop
      # if all of them are decided
      if(length(stopped) < length(cnt0) && !identical(wfun, perm_worker))
        stopped <- character(0)
      if(length(stopped) && !SuppressMessages)
        message("No permuted statistic reached the observed one in the first ", K0*Bc,
                " permutations for ", paste(stopped, collapse=", "),
                ", the remaining permutations are not computed for ",
                if(length(stopped) == 1L) "it." else "them.")
      if(length(stopped) == length(cnt0)) break
      if(length(stopped)) wargs$meth <- setdiff(wargs$meth, stopped)
    }
    ids <- batches[[r]]
    Tperm[ids] <- run_chunks(cl, ids, run_perm_chunk, wfun=wfun, wargs=wargs,
                             B=Bc, seeds=chunk_seeds)
    if(est/ncores > 30 && !SuppressMessages)
      progress_msg(r, length(batches), t0, "Permutations: ")
  }
  Tperm <- Tperm[!vapply(Tperm, is.null, logical(1))]
  # chunks of the second stage lack the stopped methods: fill in NA
  cols <- colnames(Tperm[[1]])
  Tperm <- do.call(rbind, lapply(Tperm, function(M) {
    if(identical(colnames(M), cols)) return(M)
    out <- matrix(NA_real_, nrow(M), length(cols), dimnames=list(NULL, cols))
    out[, colnames(M)] <- M
    out
  }))
  list(Tperm=Tperm, B_used=K*Bc, ncores=ncores, stopped=stopped)
}

#' Run one chunk of permutations
#' @param id chunk number.
#' @param wfun perm_worker or perm_worker_TS.
#' @param wargs list of arguments for wfun.
#' @param B number of permutations in the chunk.
#' @param seeds seeds of the chunks.
#' @return matrix of permuted statistics.
#' @noRd
run_perm_chunk <- function(id, wfun, wargs, B, seeds) {
  do.call(wfun, c(wargs, list(B=B, seed=seeds[id])))
}

#' Run one chunk of simulations for power estimation
#' @param id chunk number.
#' @param rxy generator of data.
#' @param a first parameter.
#' @param b second parameter.
#' @param meth included methods, or NULL.
#' @param TSf user supplied routine, or NULL.
#' @param B number of simulation runs in the chunk.
#' @param DoTransform logical.
#' @param With.p.value logical.
#' @param seeds seeds of the chunks.
#' @param discrete =FALSE, is the data discrete?
#' @return list from power_sims.
#' @noRd
run_power_chunk <- function(id, rxy, a, b, meth, TSf, B, DoTransform, With.p.value, seeds,
                            discrete=FALSE) {
  power_sims(rxy, a, b, meth, TSf, B, DoTransform, With.p.value, seed=seeds[id],
             discrete=discrete)
}

#' Prepare continuous or discrete data
#' @param x vector or matrix, or a table of counts if y is NULL.
#' @param y vector or matrix, or NULL.
#' @param DoTransform logical.
#' @param SuppressMessages logical.
#' @param discrete logical.
#' @return list from prepare_xy or prepare_table.
#' @noRd
prepare_data <- function(x, y, DoTransform, SuppressMessages, discrete) {
  if(discrete || is.null(y)) prepare_table(x, y, DoTransform, SuppressMessages)
  else prepare_xy(x, y, DoTransform, SuppressMessages)
}

# Approximate time in seconds to start one worker of a cluster (on Windows
# each worker is a new R session that loads Rindep).
.core_start <- 0.3

# Default memory budget in bytes for all workers together, can be changed
# with options(Rindep.memory=...).
.memory_budget <- 8e9

#' Memory needed by one worker
#'
#' The methods dCor, HSIC, HHG, Ball and MI keep n x n matrices: the two
#' distance matrices, for dCor two centered distance matrices, for HSIC three
#' kernel matrices (one only during setup) and for HHG and Ball two integer
#' matrices of neighbor orders and ranks (about one matrix of doubles).
#' @param meth methods.
#' @param n sample size.
#' @param discrete logical.
#' @return memory in bytes, with a margin of 10\%.
#' @noRd
mem_per_worker <- function(meth, n, discrete=FALSE) {
  if(isTRUE(discrete) || is.null(meth)) return(0)
  k <- 0
  if(any(meth %in% c("dCor", "HSIC", "HHG", "Ball", "MI"))) k <- k + 2
  if("dCor" %in% meth) k <- k + 2
  if("HSIC" %in% meth) k <- k + 3
  if(any(meth %in% .slow_methods)) k <- k + 1
  1.1*8*k*as.numeric(n)^2
}

#' Format a number of bytes
#' @param b bytes.
#' @return character.
#' @noRd
fmt_bytes <- function(b) {
  if(b >= 1e9) sprintf("%.1f GB", b/1e9) else sprintf("%.0f MB", b/1e6)
}

#' Number of cores to use
#'
#' Parallel processing is used only if the estimated time on one core is at
#' least 20 seconds. The number of cores is then the one that minimizes the
#' estimated time est_time/k + k*.core_start, where the second term is the
#' time to start the workers, but at most the number of physical cores - 1,
#' and at most as many as fit into the memory budget
#' (getOption("Rindep.memory"), default 8 GB) when each needs mem bytes.
#' @param maxProcessor user choice or NULL.
#' @param est_time estimated time in seconds on one core.
#' @param nruns number of runs that can be split.
#' @param SuppressMessages logical.
#' @param mem =0, memory in bytes needed by one worker.
#' @return integer.
#' @noRd
choose_cores <- function(maxProcessor, est_time, nruns, SuppressMessages, mem=0) {
  budget <- getOption("Rindep.memory", .memory_budget)
  kmem <- if(mem > 0) max(1L, as.integer(floor(budget/mem))) else .Machine$integer.max
  if(mem > budget && !SuppressMessages)
    message("The methods need about ", fmt_bytes(mem), " of memory, more than the budget of ",
            fmt_bytes(budget), " (see options(Rindep.memory)). Consider using fewer methods.")
  if(!is.null(maxProcessor)) {
    if(length(maxProcessor) != 1L || is.na(maxProcessor) || maxProcessor < 1)
      stop("maxProcessor must be a positive integer.", call.=FALSE)
    if(maxProcessor > kmem && !SuppressMessages)
      message(maxProcessor, " cores need about ", fmt_bytes(maxProcessor*mem),
              " of memory, more than the budget of ", fmt_bytes(budget), ".")
    return(as.integer(maxProcessor))
  }
  nc <- parallel::detectCores(logical=FALSE)
  if(is.na(nc)) nc <- parallel::detectCores()
  if(is.na(nc)) nc <- 1L
  nc <- max(nc - 1L, 1L)
  if(is.na(est_time) || est_time < 20) return(1L)
  nc <- min(nc, max(1L, floor(sqrt(est_time/.core_start))))
  if(nc > kmem) {
    if(!SuppressMessages)
      message("Using at most ", kmem, " cores, because each needs about ", fmt_bytes(mem),
              " of memory (budget ", fmt_bytes(budget), ", see options(Rindep.memory)).")
    nc <- kmem
  }
  if(nc == 1L || nruns <= 2*nc) return(1L)
  if(!SuppressMessages) message("Using ", nc, " cores ..")
  as.integer(nc)
}

#' Format a time in seconds
#' @param s seconds.
#' @return character.
#' @noRd
fmt_time <- function(s) {
  if(is.na(s)) return("unknown")
  if(s < 60) return(sprintf("%.0f seconds", s))
  if(s < 3600) return(sprintf("%.1f minutes", s/60))
  sprintf("%.1f hours", s/3600)
}

#' Print progress information
#' @param done steps done.
#' @param total total steps.
#' @param t0 starting time.
#' @param label text to print first.
#' @return nothing.
#' @noRd
progress_msg <- function(done, total, t0, label="") {
  el <- as.numeric(difftime(Sys.time(), t0, units="secs"))
  rem <- if(done > 0) el*(total-done)/done else NA
  message(sprintf("%s%d of %d done, elapsed time %s, estimated time remaining %s",
                  label, done, total, fmt_time(el), fmt_time(rem)))
}

#' Check a non-negative integer argument
#' @param v value.
#' @param nm name.
#' @param lower smallest allowed value.
#' @return nothing.
#' @noRd
check_count <- function(v, nm, lower=0) {
  if(!is.numeric(v) || length(v) != 1L || is.na(v) || v < lower || abs(v - round(v)) > 1e-8)
    stop(nm, " must be an integer >= ", lower, ".", call.=FALSE)
  invisible(TRUE)
}

#' Stored results of the power studies, if any
#' @return matrix or NULL.
#' @noRd
stored_results <- function() {
  ld <- tryCatch(getNamespaceInfo("Rindep", "lazydata"), error=function(e) NULL)
  if(!is.null(ld) && exists("power_studies_results", envir=ld, inherits=FALSE))
    return(get("power_studies_results", envir=ld))
  NULL
}

#' Round to significant digits
#' @param x numeric vector.
#' @return numeric vector.
#' @noRd
signif_digits <- function(x) {
  out <- signif(x, 4)
  out[abs(x) < 1e-10] <- 0
  out
}
