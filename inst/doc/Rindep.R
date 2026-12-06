## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----setup--------------------------------------------------------------------
library(Rindep)

## -----------------------------------------------------------------------------
mi <- method_info(discrete = FALSE)
mi[, c("code", "dimensions", "name", "time")]

## -----------------------------------------------------------------------------
set.seed(111)
x <- runif(100)
y <- (x - 0.5)^2 + rnorm(100, 0, 0.1)
indep_test(x, y, B = 1000, maxProcessor = 1)

## -----------------------------------------------------------------------------
x <- matrix(rnorm(200), 100, 2)
y <- cbind(x[, 1]^2 + rnorm(100), rnorm(100))
indep_test(x, y, B = 1000, maxProcessor = 1)

## -----------------------------------------------------------------------------
indep_test(x, y, B = 1000, maxProcessor = 1, doMethods = c("dCor", "HHG"))

## -----------------------------------------------------------------------------
x <- sample(1:5, 200, replace = TRUE)
y <- rpois(200, 1 + (x - 3)^2/4)
indep_test(table(x, y), B = 1000, maxProcessor = 1)

## -----------------------------------------------------------------------------
x <- runif(100)
y <- (x - 0.5)^2 + rnorm(100, 0, 0.1)
out <- indep_test_adjusted_pvalue(x, y, B = c(500, 500), maxProcessor = 1)

## -----------------------------------------------------------------------------
TS <- function(x, y) c(SpearmanSq = abs(cor(x[, 1]^2, y[, 1]^2, method = "spearman")))
indep_test(x, y, TS = TS, B = 1000, maxProcessor = 1)

## -----------------------------------------------------------------------------
f <- function(a = 0) {
  x <- runif(100)
  list(x = x, y = a*(x - 0.5)^2 + rnorm(100, 0, 0.1))
}
pwr <- indep_power(f, c(0, 0.15, 0.3), B = 100, maxProcessor = 1,
                   doMethods = c("Pearson", "Hoeffding", "dCor", "HHG", "MI"))
pwr

## ----fig.width = 6, fig.height = 4--------------------------------------------
if(requireNamespace("ggplot2", quietly = TRUE))
  plot_power(pwr, xname = "a", Smooth = FALSE)

## -----------------------------------------------------------------------------
case.studies(ReturnCaseNames = TRUE)

## -----------------------------------------------------------------------------
cs <- case.studies("Spiral")
cs$description
cs$param_alt

## ----fig.width = 4, fig.height = 4--------------------------------------------
d <- cs$f(cs$param_alt[2])
plot(d$x, d$y, xlab = "x", ylab = "y")

## -----------------------------------------------------------------------------
run.studies(c("Linear", "Quadratic", "Circle"), TS = TS, B = 100,
            maxProcessor = 1)

