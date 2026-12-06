#' Benchmarking for Tests of Independence
#'
#' This function runs the case studies included in the package.
#'
#' If a new test is supplied via TS its power is found for each case study
#' together with that of the included methods, and the average relative rank
#' of each method is printed. If stored results of the included methods are
#' available (and the default settings are used) they are used instead of
#' rerunning the included methods.
#'
#' The discrete case studies are run with the methods for discrete data (see
#' \code{\link{indep_test}}), and a new test gets the discrete x and y.
#'
#' @param study either the names of the studies, or their numbers in the
#'          list. If missing all the studies are run.
#' @param TS routine to calculate new test statistics, see \code{\link{indep_test}}.
#' @param TSextra list passed to TS (optional).
#' @param With.p.value =FALSE, does user supplied routine return p values?
#' @param alpha =0.05, type I error probability of tests.
#' @param param_alt vector of values of the parameter under the alternative,
#'          one for each study. If missing included values are used.
#' @param n =200, sample size.
#' @param SuppressMessages =FALSE, should informative messages be printed?
#' @param B =1000, number of simulation runs.
#' @param maxProcessor number of cores to use. If missing the number of
#'          physical cores-1 is used. If set to 1 no parallel processing is done.
#' @param seed =NULL, optional random-number seed. Case study number k in the
#'          list returned by case.studies(ReturnCaseNames=TRUE) uses the seed
#'          seed+k, so any single case study can be reproduced on its own.
#' @return A matrix of powers, with one row for each case study. Methods that
#'          do not apply to a case study (bivariate methods for multivariate
#'          data) are NA.
#' @examples
#' #The new test is based on Spearman's rho of the squares
#' TS = function(x, y) c(rho2=abs(cor(x[,1]^2, y[,1]^2, method="spearman")))
#' run.studies(c("Linear", "Quadratic"), TS=TS, n=50, B=20, maxProcessor=1)
#' @export
run.studies <- function(study, TS, TSextra, With.p.value=FALSE, alpha=0.05,
                        param_alt, n=200, SuppressMessages=FALSE, B=1000,
                        maxProcessor, seed=NULL) {
  list.of.studies <- case.studies(ReturnCaseNames=TRUE)
  if(missing(study)) study <- list.of.studies
  if(is.numeric(study)) study <- list.of.studies[study]
  bad <- setdiff(study, list.of.studies)
  if(length(bad) || anyNA(study))
    stop("Unknown case studies: ", paste(bad, collapse=", "), call.=FALSE)
  if(!missing(param_alt) && length(param_alt) != length(study))
    stop("param_alt must have one value for each study.", call.=FALSE)
  CustomTS <- !missing(TS)
  if(With.p.value && !CustomTS)
    stop("With.p.value=TRUE requires a user supplied TS.", call.=FALSE)

  stored <- stored_results()
  DefaultSettings <- missing(param_alt) && alpha == 0.05 && n == 200
  UseStored <- CustomTS && DefaultSettings && !is.null(stored) &&
               all(study %in% rownames(stored)) &&
               all(.all_methods %in% colnames(stored))
  if(CustomTS && !UseStored && !SuppressMessages)
    message("No stored results for these settings, the included methods are run as well.")

  rows <- vector("list", length(study))
  t0 <- Sys.time()
  for(i in seq_along(study)) {
    seed_i <- if(is.null(seed)) NULL else seed + match(study[i], list.of.studies)
    cs <- case.studies(study[i], n=n)
    pa <- if(missing(param_alt)) cs$param_alt[2] else param_alt[i]
    if(!SuppressMessages) message("Running case study ", study[i], " ...")
    args <- list(f=cs$f, pa, alpha=alpha, B=B,
                 SuppressMessages=SuppressMessages, seed=seed_i,
                 discrete=isTRUE(cs$discrete))
    if(!missing(maxProcessor)) args$maxProcessor <- maxProcessor
    included <- NULL
    if(UseStored) {
      included <- stored[study[i], ]
      included <- included[!is.na(included)]
    } else included <- do.call(indep_power, args)
    new <- NULL
    if(CustomTS) {
      args$TS <- TS
      if(!missing(TSextra)) args$TSextra <- TSextra
      args$With.p.value <- With.p.value
      new <- do.call(indep_power, args)
    }
    rows[[i]] <- c(new, included)
    if(!SuppressMessages && length(study) > 1L)
      progress_msg(i, length(study), t0, "Case studies: ")
  }
  allnames <- unique(unlist(lapply(rows, names)))
  pwr <- matrix(NA_real_, length(study), length(allnames),
                dimnames=list(study, allnames))
  for(i in seq_along(study)) pwr[i, names(rows[[i]])] <- rows[[i]]

  if(CustomTS && length(study) > 1L && !SuppressMessages) {
    # relative rank within each case study, 1 = best
    rk <- t(apply(pwr, 1, function(z) {
      r <- rep(NA_real_, length(z))
      ok <- !is.na(z)
      r[ok] <- rank(z[ok])/sum(ok)
      r
    }))
    colnames(rk) <- colnames(pwr)
    message("Average relative rank of each method over the case studies (1 = best):")
    print(round(sort(colMeans(rk, na.rm=TRUE), decreasing=TRUE), 3))
  }
  pwr
}
