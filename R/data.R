#' Power of the included methods for the case studies
#'
#' A matrix with the estimated power of the included methods for each of the
#' case studies in \code{\link{case.studies}}, using the default settings
#' (n=200, alpha=0.05, alternative parameters as in case.studies). Methods that
#' do not apply to a case study (bivariate methods for multivariate data, RV
#' for bivariate data, methods that are not included for discrete data and
#' ChiSquare and G for continuous data) are NA. Found with
#' \code{run.studies(B=1000, seed=123)}.
#'
#' These results are used by \code{\link{run.studies}} when a new method is
#' compared to the included ones with the default settings, so that the
#' included methods do not have to be rerun.
#'
#' @format A numeric matrix with one row for each case study and one column
#'   for each method.
"power_studies_results"
