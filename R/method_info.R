#' Information about the included methods
#'
#' Returns a table with one row for each method included in Rindep: the code
#' used in the output of \code{indep_test()} and \code{indep_power()}, the type
#' of data, the dimensions it applies to, its full name, which kind of
#' dependence it can detect, the time needed for one evaluation of the
#' statistic (one permutation), a reference, the R function that the
#' implementation was checked against, and notes.
#'
#' All p values are found by permutation (for discrete data by random tables
#' with the observed margins). "bivariate" methods need x and y to be
#' one-dimensional, "multivariate" methods need at least one of them to have
#' more than one dimension, and "any" methods work for all dimensions.
#'
#' All methods are valid tests of independence, but Pearson, Spearman,
#' Kendall and RV are tests of correlation: they have power only if x and y
#' are correlated (linearly for Pearson and RV, monotonically for Spearman and
#' Kendall), and essentially none against dependence without correlation, as in
#' the case studies Circle, Cross or tZeroCopula. All other methods are
#' consistent against all (or, for Hoeffding, all continuous) alternatives,
#' column detects = "any dependence".
#'
#' The column checked lists the routine of another package (or a direct
#' calculation from the definition) that gives the same value of the test
#' statistic, as verified in the tests of the package.
#'
#' @param discrete =NULL, if TRUE or FALSE only the methods for discrete or
#'        continuous data are returned.
#' @return A data frame with columns \code{code}, \code{data},
#'         \code{dimensions}, \code{name}, \code{detects}, \code{time}, \code{reference},
#'         \code{checked} and \code{note}.
#' @examples
#' method_info(discrete=FALSE)[, c("code", "name", "detects", "time")]
#' @export
method_info <- function(discrete=NULL) {
  m <- function(code, data, dimensions, name, time, reference, checked, note="",
                detects="any dependence")
    data.frame(code=code, data=data, dimensions=dimensions, name=name,
               detects=detects, time=time, reference=reference, checked=checked,
               note=note)
  cn <- "continuous"
  ds <- "discrete"
  bv <- "bivariate"
  dc <- "direct calculation"
  slow <- "left out by doMethods=\"all\" for sample sizes above 5000"
  out <- rbind(
    m("Pearson", cn, bv, "Pearson correlation (absolute value)", "O(n)",
      "Pearson (1895)", "stats::cor", detects="linear"),
    m("Spearman", cn, bv, "Spearman rank correlation (absolute value)", "O(n)",
      "Spearman (1904)", "stats::cor", detects="monotone"),
    m("Kendall", cn, bv, "Kendall's tau (absolute value)", "O(n log n)",
      "Kendall (1938)", "stats::cor", detects="monotone"),
    m("Hoeffding", cn, bv, "Hoeffding's D", "O(n log n)",
      "Hoeffding (1948)", "Hmisc::hoeffd",
      "consistent against all alternatives with a joint density"),
    m("BKR", cn, bv, "Blum-Kiefer-Rosenblatt", "O(n log n)",
      "Blum, Kiefer and Rosenblatt (1961)", dc),
    m("TauStar", cn, bv, "Bergsma-Dassios sign covariance t*", "O(n^2)",
      "Bergsma and Dassios (2014)", "TauStar::tStar"),
    m("CvM", cn, bv, "Cramer-von Mises distance of the empirical copula from the independence copula",
      "O(n log n)", "Genest and Remillard (2004)", dc,
      "copula::indepTest uses an asymptotically equivalent version of the statistic"),
    m("KS", cn, bv, "Kolmogorov-Smirnov distance of the empirical copula from the independence copula",
      "O(n^2)", "Deheuvels (1979)", dc),
    m("xi", cn, bv, "Chatterjee's xi, the larger of xi(x,y) and xi(y,x)", "O(n)",
      "Chatterjee (2021)", "XICOR::calculateXI"),
    m("RV", cn, "multivariate", "RV coefficient", "O(n p q)",
      "Robert and Escoufier (1976)", "FactoMineR::coeffRV, MatrixCorrelation::RV",
      detects="linear"),
    m("dCor", cn, "any", "Distance correlation", "O(n^2)",
      "Szekely, Rizzo and Bakirov (2007)", "energy::dcor"),
    m("HSIC", cn, "any",
      "Hilbert-Schmidt independence criterion, Gaussian kernels with median distance as bandwidth",
      "O(n^2)", "Gretton et al. (2008)", "dHSIC::dhsic (with the same bandwidth)",
      "n times the V-statistic"),
    m("HHG", cn, "any", "Heller-Heller-Gorfine", "O(n^2 log n)",
      "Heller, Heller and Gorfine (2013)", "HHG::hhg.test", slow),
    m("Ball", cn, "any", "Squared ball covariance with constant weight", "O(n^2 log n)",
      "Pan et al. (2020)", "Ball::bcov", slow),
    m("MI", cn, "any", "Mutual information, Kraskov-Stoegbauer-Grassberger estimator with k=5",
      "O(n^2)", "Kraskov, Stoegbauer and Grassberger (2004)", "FNN::mutinfo (bivariate data)",
      "Euclidean norm within x and within y; FNN uses the maximum norm, so multivariate values differ"),
    m("Pearson", ds, bv, "Pearson correlation (absolute value)", "",
      "Pearson (1895)", "stats::cor", detects="linear"),
    m("Spearman", ds, bv, "Spearman rank correlation with midranks (absolute value)", "",
      "Spearman (1904)", "stats::cor", detects="monotone"),
    m("Kendall", ds, bv, "Kendall's tau-b (absolute value)", "",
      "Kendall (1945)", "stats::cor", detects="monotone"),
    m("Hoeffding", ds, bv, "Hoeffding's D with the bivariate ranks of Hmisc::hoeffd", "",
      "Hoeffding (1948)", "Hmisc::hoeffd"),
    m("BKR", ds, bv, "Blum-Kiefer-Rosenblatt", "",
      "Blum, Kiefer and Rosenblatt (1961)", dc),
    m("CvM", ds, bv, "BKR distance weighted by the product of the marginals", "",
      "Genest and Remillard (2004)", dc),
    m("dCor", ds, bv, "Distance correlation", "",
      "Szekely, Rizzo and Bakirov (2007)", "energy::dcor"),
    m("HHG", ds, bv, "Heller-Heller-Gorfine", "",
      "Heller, Heller and Gorfine (2013)", dc),
    m("ChiSquare", ds, bv, "Pearson's chi-square statistic", "",
      "Pearson (1900)", dc),
    m("G", ds, bv, "Likelihood ratio statistic, 2n times the plug-in estimate of mutual information",
      "", "Agresti (2013)", dc)
  )
  if(!is.null(discrete))
    out <- out[out$data == if(isTRUE(discrete)) ds else cn, ]
  rownames(out) <- NULL
  out
}
