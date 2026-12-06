#' Power graph
#'
#' Draws the power curves of the methods, with the methods sorted by their
#' mean power and the curves (optionally) smoothed for easier reading.
#'
#' The values on the x axis are taken from the row names of pwr, as returned
#' by \code{\link{indep_power}}. If indep_power was called with two parameter
#' vectors the row names have the form "a|b", and the parameter that changes
#' is used.
#'
#' @param  pwr a matrix of power values with one row for each parameter value,
#'           usually from \code{\link{indep_power}} (an object of class
#'           \code{"Rindep_power"} is also accepted).
#' @param  xname =" ", name of the variable on the x axis.
#' @param  title (optional) title of the graph.
#' @param  Smooth =TRUE, should the lines be smoothed?
#' @param  span =0.25, bandwidth of the smoothing method.
#' @return an object of class ggplot.
#' @examples
#' f = function(a=0) {
#'   x = runif(100)
#'   list(x=x, y=a*(x-0.5)^2 + rnorm(100, 0, 0.1))
#' }
#' pwr = indep_power(f, seq(0, 0.3, length=4), B=20, maxProcessor=1,
#'                   doMethods=c("Pearson", "dCor", "HHG"))
#' if(requireNamespace("ggplot2", quietly=TRUE))
#'   plot_power(pwr, xname="a", Smooth=FALSE)
#' @export
plot_power <- function(pwr, xname=" ", title=" ", Smooth=TRUE, span=0.25) {
  if(!requireNamespace("ggplot2", quietly=TRUE))
    stop("plot_power needs the package ggplot2.", call.=FALSE)
  if(inherits(pwr, "Rindep_power")) pwr <- pwr$power
  if(!is.matrix(pwr) || nrow(pwr) < 2L)
    stop("pwr has to be a matrix of powers with at least two rows (parameter values).",
         call.=FALSE)
  # x values from the row names, "a" or "a|b"
  rn <- rownames(pwr)
  if(is.null(rn)) stop("pwr needs the parameter values as row names.", call.=FALSE)
  parts <- strsplit(rn, "|", fixed=TRUE)
  vals <- sapply(parts, function(z) suppressWarnings(as.numeric(z)))
  vals <- matrix(vals, ncol=length(rn))
  if(anyNA(vals)) stop("The row names of pwr have to be numbers.", call.=FALSE)
  varying <- which(apply(vals, 1, function(z) length(unique(z)) > 1))
  xv <- vals[if(length(varying)) varying[1] else 1, ]
  # for CRAN check
  x <- NULL
  y <- NULL
  Method <- NULL
  # sort methods by their average power
  mu <- colMeans(pwr)
  lvls <- colnames(pwr)[order(mu, decreasing=TRUE)]
  df <- data.frame(x=rep(xv, ncol(pwr)), y=100*c(pwr),
                   Method=factor(rep(colnames(pwr), each=nrow(pwr)), levels=lvls,
                                 ordered=TRUE))
  plt <- ggplot2::ggplot(data=df, ggplot2::aes(x=x, y=y, color=Method)) +
    ggplot2::xlab(xname) +
    ggplot2::ylab("Power (%)") +
    ggplot2::scale_color_manual(labels=lvls, name="Method",
      values=grDevices::hcl(h=seq(15, 375, length.out=length(lvls)+1)[seq_along(lvls)],
                            c=100, l=55))
  if(!missing(title)) plt <- plt + ggplot2::ggtitle(title)
  if(Smooth && nrow(pwr) >= 4L)
    plt <- plt + ggplot2::geom_smooth(formula=y ~ x, method="loess", se=FALSE, span=span)
  else plt <- plt + ggplot2::geom_line() + ggplot2::geom_point()
  plt
}
