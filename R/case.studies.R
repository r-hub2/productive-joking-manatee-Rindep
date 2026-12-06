#' Create case studies
#'
#' This function creates the functions needed to run the various case studies.
#'
#' Each case study has a single parameter that measures the strength of the
#' dependence, with the value 0 giving independent x and y. The bivariate case
#' studies are
#'
#' * Linear, Quadratic, Cubic, Exponential, SineLow, SineHigh, W, Step, Cross
#'   and Local: X~U(0,1), Y=g(X)+noise. Cross uses g(X)=+/-(X-0.5) with a random
#'   sign. Local has g(X) non-zero only for X<0.2.
#' * Circle and Spiral: a curve with noise added to both coordinates.
#'
#'   For all of these the parameter is the signal fraction
#'   R2=Var(g)/(Var(g)+Var(noise)), where for Circle and Spiral the same
#'   fraction is used for each coordinate. For R2=0 the y values of a data set
#'   with R2=0.5 are randomly permuted, which gives independent x and y.
#' * Heteroscedastic: X~U(0,1), Y=exp(c(2X-1))Z with Z~N(0,1), parameter c.
#' * Checkerboard: X~U(0,1), and with probability w, Y is uniform on the cells
#'   of a 4x4 checkerboard matching the cell of X, otherwise Y~U(0,1).
#'   Parameter w.
#' * GaussCopula, ClaytonCopula, GumbelCopula, FrankCopula: copulas with
#'   parameter Kendall's tau.
#' * tCopula: with probability w an observation comes from a t copula with 3 df
#'   and Kendall's tau 0.5, otherwise x and y are independent uniforms.
#'   Parameter w. (A t copula with correlation 0 is not independence, so a t
#'   copula parametrized by Kendall's tau would jump away from independence
#'   at tau=0.)
#' * tZeroCopula: t copula with correlation 0, parameter 1/df.
#'
#' The multivariate case studies have x and y of dimension 2 (names ending in
#' D2) or 5 (D5):
#'
#' * Dense: multivariate normal with all cross-correlations equal to rho.
#' * Sparse: only the first coordinates of x and y are correlated, with rho.
#' * Quadratic: the first coordinate of y is a quadratic function of the first
#'   coordinate of x plus noise, parameter R2.
#' * Radial: y=Z*(|x|^2/d)^(c/2), Z and x independent standard normal,
#'   parameter c.
#' * t: (x,y) from a joint t copula with uncorrelated components, parameter 1/df.
#'
#' The alternative parameters (the second element of param_alt) are meant to
#' give a power of about 80% for the best method with n=200 and alpha=0.05.
#' They were found by bisection on the parameter, with 500 simulation runs at
#' each step, so that the best of the methods included at the time (all
#' except TauStar and Ball) has a power of about 0.8. The best power is between
#' 0.74 and 0.86 for all case studies.
#'
#' The discrete case studies (component discrete=TRUE, to be run with the
#' methods for discrete data) are
#'
#' * the discretized versions of the 20 bivariate case studies, with names
#'   ending in Disc (LinearDisc, QuadraticDisc, ..). The data of the continuous
#'   case study is generated, and x and y are each replaced by the number of
#'   their group when the sample is split by rank into nbins groups of equal
#'   size. The alternative parameters are the same as for the continuous case
#'   studies, so the powers show directly what is lost by discretizing.
#' * Poisson: X uniform on 1..5, Y~Poisson(2exp(a(X-3))).
#' * Binomial: X uniform on 1..5, Y~Bin(5, p) with p=1/2+a((X-3)^2/4-1/2),
#'   a U-shaped dependence.
#' * LinearByLinear: 5x5 table with cell probabilities proportional to
#'   exp(a u v), u,v=-2..2.
#' * HotCell: 5x5 table with equal cell probabilities except one cell, whose
#'   weight is 1+a.
#' * ZeroInflated: X uniform on 0..4, Y~Poisson(2), set to 0 with probability
#'   aX/4.
#'
#' The alternative parameters of the last five were calibrated in the same way
#' as those of the continuous case studies, using the methods for discrete
#' data: the best of them has a power between 0.76 and 0.84 with n=200 and
#' alpha=0.05.
#'
#' @param which name or number of the case study.
#' @param n =200, sample size.
#' @param ReturnCaseNames =FALSE, should list of case studies be returned?
#' @param nbins =8, number of groups for the discretized case studies.
#' @return a list with the generating function f, the parameter values
#'   param_alt (null, alternative), the largest sensible parameter value upper,
#'   the dimensions, a short description, a flag whether param_alt is
#'   calibrated and a flag whether the data is discrete.
#' @examples
#' case.studies(ReturnCaseNames=TRUE)
#' cs = case.studies("Spiral", n=100)
#' dta = cs$f(cs$param_alt[2])
#' plot(dta$x, dta$y)
#' cs = case.studies("SpiralDisc", n=100)
#' dta = cs$f(cs$param_alt[2])
#' table(dta$x, dta$y)
#' @export
case.studies <- function(which, n=200, ReturnCaseNames=FALSE, nbins=8) {
  biv <- c("Linear", "Quadratic", "Cubic", "Exponential", "SineLow",
           "SineHigh", "W", "Step", "Circle", "Cross", "Spiral",
           "Heteroscedastic", "Local", "Checkerboard", "GaussCopula",
           "tCopula", "ClaytonCopula", "GumbelCopula", "FrankCopula",
           "tZeroCopula")
  cases <- c(biv, "DenseD2", "SparseD2", "QuadraticD2", "RadialD2",
             "tD2", "DenseD5", "SparseD5", "QuadraticD5", "RadialD5", "tD5",
             paste0(biv, "Disc"),
             "Poisson", "Binomial", "LinearByLinear", "HotCell", "ZeroInflated")
  if(ReturnCaseNames) return(cases)
  if(missing(which)) stop("which must be given.", call.=FALSE)
  if(is.numeric(which)) which <- cases[which]
  if(length(which) != 1L || is.na(which) || !(which %in% cases))
    stop("Unknown case study. Use case.studies(ReturnCaseNames=TRUE) for the list.",
         call.=FALSE)
  check_count(n, "n", 10)
  check_count(nbins, "nbins", 2)

  out <- function(f, alt, upper, dims, description, discrete=FALSE, calibrated=TRUE)
    list(f=f, param_alt=c(0, alt), upper=upper, dims=dims,
         description=description, calibrated=calibrated, discrete=discrete)

  # --- discretized versions of the bivariate case studies -------------------
  if(endsWith(which, "Disc")) {
    cs <- case.studies(sub("Disc$", "", which), n=n)
    g <- cs$f
    grp <- function(z) as.integer(ceiling(nbins*rank(z, ties.method="first")/length(z)))
    cs$f <- function(a=0) {
      d <- g(a)
      list(x=cbind(x=grp(d$x[, 1])), y=cbind(y=grp(d$y[, 1])))
    }
    cs$description <- paste0(cs$description, ", discretized into ", nbins,
                             " groups of equal size")
    cs$discrete <- TRUE
    return(cs)
  }

  # --- discrete case studies --------------------------------------------------
  tab_case <- function(P) {
    k <- sample.int(length(P), n, replace=TRUE, prob=c(P))
    list(x=cbind(x=row(P)[k]), y=cbind(y=col(P)[k]))
  }
  if(which == "Poisson")
    return(out(function(a=0) {
      x <- sample(1:5, n, replace=TRUE)
      list(x=cbind(x), y=cbind(y=stats::rpois(n, 2*exp(a*(x-3)))))
    }, 0.0919, 1, c(1, 1), "X uniform on 1..5, Y ~ Poisson(2exp(a(X-3)))",
    discrete=TRUE))
  if(which == "Binomial")
    return(out(function(a=0) {
      if(a < 0 || a >= 1) stop("a must be in [0,1).", call.=FALSE)
      x <- sample(1:5, n, replace=TRUE)
      list(x=cbind(x), y=cbind(y=stats::rbinom(n, 5, 0.5 + a*((x-3)^2/4 - 0.5))))
    }, 0.17, 0.95, c(1, 1), "X uniform on 1..5, Y ~ Bin(5, 1/2+a((X-3)^2/4-1/2))",
    discrete=TRUE))
  if(which == "LinearByLinear")
    return(out(function(a=0) {
      u <- -2:2
      tab_case(exp(a*outer(u, u)))
    }, 0.1, 2, c(1, 1), "5x5 table, cell probabilities proportional to exp(a u v)",
    discrete=TRUE))
  if(which == "HotCell")
    return(out(function(a=0) {
      if(a < 0) stop("a must be non-negative.", call.=FALSE)
      P <- matrix(1, 5, 5)
      P[2, 4] <- 1 + a
      tab_case(P)
    }, 3.2, 25, c(1, 1), "5x5 table, equal probabilities except one cell with weight 1+a",
    discrete=TRUE))
  if(which == "ZeroInflated")
    return(out(function(a=0) {
      if(a < 0 || a > 1) stop("a must be in [0,1].", call.=FALSE)
      x <- sample(0:4, n, replace=TRUE)
      y <- stats::rpois(n, 2)
      y[stats::runif(n) < a*x/4] <- 0
      list(x=cbind(x), y=cbind(y))
    }, 0.36, 1, c(1, 1), "X uniform on 0..4, Y ~ Poisson(2), set to 0 with probability aX/4",
    discrete=TRUE))

  # --- curves with noise, parameter R2 -------------------------------------
  # sig(u, s) returns the noise free signal (columns x and y) for u in (0,1)
  # and a random sign s; both=TRUE adds noise to x as well.
  curve_case <- function(sig, both=FALSE) {
    u0 <- (seq_len(20000) - 0.5)/20000
    sds <- apply(sig(c(u0, u0), rep(c(-1, 1), each=20000)), 2, stats::sd)
    function(R2=0) {
      if(R2 < 0 || R2 >= 1) stop("R2 must be in [0,1).", call.=FALSE)
      R2use <- if(R2 == 0) 0.5 else R2
      z <- sig(stats::runif(n), sample(c(-1, 1), n, replace=TRUE))
      ns <- sds*sqrt((1-R2use)/R2use)
      x <- z[, 1] + if(both) stats::rnorm(n, 0, ns[1]) else 0
      y <- z[, 2] + stats::rnorm(n, 0, ns[2])
      if(R2 == 0) y <- y[sample(n)]
      list(x=cbind(x), y=cbind(y))
    }
  }
  fun_case <- function(g) curve_case(function(u, s) cbind(u, g(u, s)))

  if(which == "Linear")
    return(out(fun_case(function(u, s) u), 0.04, 0.99, c(1, 1),
               "Y = X + noise"))
  if(which == "Quadratic")
    return(out(fun_case(function(u, s) (u-0.5)^2), 0.0844, 0.99, c(1, 1),
               "Y = (X-1/2)^2 + noise"))
  if(which == "Cubic")
    return(out(fun_case(function(u, s) {z <- 2*u-1; 4*z^3-3*z}), 0.0938, 0.99, c(1, 1),
               "Y = T3(2X-1) + noise, T3 Chebyshev polynomial"))
  if(which == "Exponential")
    return(out(fun_case(function(u, s) exp(5*u)), 0.0573, 0.99, c(1, 1),
               "Y = exp(5X) + noise"))
  if(which == "SineLow")
    return(out(fun_case(function(u, s) sin(2*pi*u)), 0.0525, 0.99, c(1, 1),
               "Y = sin(2 pi X) + noise"))
  if(which == "SineHigh")
    return(out(fun_case(function(u, s) sin(8*pi*u)), 0.225, 0.99, c(1, 1),
               "Y = sin(8 pi X) + noise"))
  if(which == "W")
    return(out(fun_case(function(u, s) ((2*u-1)^2-0.5)^2), 0.15, 0.99, c(1, 1),
               "Y = ((2X-1)^2-1/2)^2 + noise"))
  if(which == "Step")
    return(out(fun_case(function(u, s) floor(4*u)), 0.0375, 0.99, c(1, 1),
               "Y = floor(4X) + noise"))
  if(which == "Cross")
    return(out(fun_case(function(u, s) s*(u-0.5)), 0.435, 0.99, c(1, 1),
               "Y = +/-(X-1/2) + noise, random sign"))
  if(which == "Local")
    return(out(fun_case(function(u, s) ifelse(u < 0.2, sin(5*pi*u), 0)), 0.108, 0.99, c(1, 1),
               "Y = sin(5 pi X) I(X<0.2) + noise"))
  if(which == "Circle")
    return(out(curve_case(function(u, s) cbind(cos(2*pi*u), sin(2*pi*u)), both=TRUE),
               0.77, 0.99, c(1, 1), "circle with noise in both coordinates"))
  if(which == "Spiral")
    return(out(curve_case(function(u, s) cbind(u*cos(4*pi*u), u*sin(4*pi*u)), both=TRUE),
               0.913, 0.99, c(1, 1), "spiral with noise in both coordinates"))

  if(which == "Heteroscedastic")
    return(out(function(c=0) {
      x <- stats::runif(n)
      list(x=cbind(x), y=cbind(exp(c*(2*x-1))*stats::rnorm(n)))
    }, 0.338, 5, c(1, 1), "Y = exp(c(2X-1)) Z"))

  if(which == "Checkerboard")
    return(out(function(w=0) {
      x <- stats::runif(n)
      col <- floor(4*x)
      row <- (col %% 2) + 2*sample(0:1, n, replace=TRUE)
      y <- (row + stats::runif(n))/4
      I <- stats::runif(n) > w
      y[I] <- stats::runif(sum(I))
      list(x=cbind(x), y=cbind(y))
    }, 0.472, 1, c(1, 1), "mixture of uniform and 4x4 checkerboard, weight w"))

  # --- copulas, parameter Kendall's tau ------------------------------------
  cop_case <- function(family) {
    function(tau=0) {
      if(tau < 0 || tau >= 1) stop("tau must be in [0,1).", call.=FALSE)
      need_copula()
      if(tau == 0) return(list(x=cbind(stats::runif(n)), y=cbind(stats::runif(n))))
      cop <- switch(family,
        Gauss=copula::normalCopula(copula::iTau(copula::normalCopula(), tau)),
        Clayton=copula::claytonCopula(copula::iTau(copula::claytonCopula(), tau)),
        Gumbel=copula::gumbelCopula(copula::iTau(copula::gumbelCopula(), tau)),
        Frank=copula::frankCopula(copula::iTau(copula::frankCopula(), tau)))
      u <- copula::rCopula(n, cop)
      list(x=u[, 1, drop=FALSE], y=u[, 2, drop=FALSE])
    }
  }
  if(which == "GaussCopula")
    return(out(cop_case("Gauss"), 0.13, 0.9, c(1, 1), "Gaussian copula, Kendall's tau"))
  if(which == "tCopula")
    return(out(function(w=0) {
      if(w < 0 || w > 1) stop("w must be in [0,1].", call.=FALSE)
      u <- matrix(stats::runif(2*n), n, 2)
      I <- stats::runif(n) < w
      if(any(I)) {
        need_copula()
        cop <- copula::tCopula(copula::iTau(copula::tCopula(df=3), 0.5), df=3)
        u[I, ] <- copula::rCopula(sum(I), cop)
      }
      list(x=u[, 1, drop=FALSE], y=u[, 2, drop=FALSE])
    }, 0.3, 1, c(1, 1),
    "mixture of independence and a t copula with 3 df and Kendall's tau 0.5, weight w"))
  if(which == "ClaytonCopula")
    return(out(cop_case("Clayton"), 0.12, 0.9, c(1, 1), "Clayton copula, Kendall's tau"))
  if(which == "GumbelCopula")
    return(out(cop_case("Gumbel"), 0.144, 0.9, c(1, 1), "Gumbel copula, Kendall's tau"))
  if(which == "FrankCopula")
    return(out(cop_case("Frank"), 0.13, 0.9, c(1, 1), "Frank copula, Kendall's tau"))

  # t copula with zero correlation in dimension 2d, parameter a=1/df
  tzero <- function(d) {
    function(a=0) {
      if(a < 0) stop("a must be non-negative.", call.=FALSE)
      z <- matrix(stats::rnorm(2*d*n), n, 2*d)
      if(a == 0) u <- stats::pnorm(z)
      else {
        df <- 1/a
        u <- stats::pt(z/sqrt(stats::rchisq(n, df)/df), df)
      }
      list(x=u[, 1:d, drop=FALSE], y=u[, d+1:d, drop=FALSE])
    }
  }
  if(which == "tZeroCopula")
    return(out(tzero(1), 0.475, 1, c(1, 1), "t copula with correlation 0, parameter 1/df"))

  # --- multivariate ---------------------------------------------------------
  d <- if(endsWith(which, "D5")) 5L else 2L
  base <- sub("D[25]$", "", which)
  if(base == "Dense")
    return(out(function(rho=0) {
      if(abs(rho) >= 1/d) stop("|rho| must be less than 1/d.", call.=FALSE)
      x <- matrix(stats::rnorm(n*d), n, d)
      z <- matrix(stats::rnorm(n*d), n, d)
      R <- matrix(rho, d, d)
      U <- chol(diag(d) - R %*% t(R))
      list(x=x, y=x %*% t(R) + z %*% U)
    }, if(d == 2) 0.123 else 0.0677, 0.95/d, c(d, d),
    "multivariate normal, all cross-correlations rho"))
  if(base == "Sparse")
    return(out(function(rho=0) {
      x <- matrix(stats::rnorm(n*d), n, d)
      y <- matrix(stats::rnorm(n*d), n, d)
      y[, 1] <- rho*x[, 1] + sqrt(1-rho^2)*y[, 1]
      list(x=x, y=y)
    }, if(d == 2) 0.252 else 0.341, 0.95, c(d, d),
    "multivariate normal, only first coordinates correlated"))
  if(base == "Quadratic")
    return(out(function(R2=0) {
      if(R2 < 0 || R2 >= 1) stop("R2 must be in [0,1).", call.=FALSE)
      x <- matrix(stats::rnorm(n*d), n, d)
      y <- matrix(stats::rnorm(n*d), n, d)
      if(R2 > 0) y[, 1] <- (x[, 1]^2-1)/sqrt(2) + sqrt((1-R2)/R2)*y[, 1]
      list(x=x, y=y)
    }, if(d == 2) 0.188 else 0.585, 0.99, c(d, d),
    "first coordinate of y quadratic in first coordinate of x, parameter R2"))
  if(base == "Radial")
    return(out(function(c=0) {
      x <- matrix(stats::rnorm(n*d), n, d)
      y <- matrix(stats::rnorm(n*d), n, d)*(rowSums(x^2)/d)^(c/2)
      list(x=x, y=y)
    }, if(d == 2) 0.25 else 0.25, 5, c(d, d), "y = Z (|x|^2/d)^(c/2)"))
  if(base == "t")
    return(out(tzero(d), if(d == 2) 0.273 else 0.108, 1, c(d, d),
               "joint t copula with uncorrelated components, parameter 1/df"))
  stop("case study not found.", call.=FALSE)
}

#' Check that the package copula is installed
#'
#' The copula case studies need the package copula, which is only suggested.
#' @return nothing.
#' @noRd
need_copula <- function() {
  if(!requireNamespace("copula", quietly=TRUE))
    stop("This case study needs the package copula.", call.=FALSE)
  invisible(TRUE)
}
