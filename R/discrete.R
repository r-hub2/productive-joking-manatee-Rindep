# Tests of independence for discrete (ordinal) data.
#
# The data is reduced to an I x J table of counts with ordered row values a and
# column values b. All statistics are functions of the table, and permuting the
# y values is the same as drawing a random table with the observed margins,
# which is done with stats::r2dtable. The cost of a statistic therefore depends
# on the number of cells, not on the sample size.

# Included methods for discrete data, in the order used for the output.
.disc_methods <- c("Pearson", "Spearman", "Kendall", "Hoeffding", "BKR", "CvM",
                   "dCor", "HHG", "ChiSquare", "G")

#' Values from the names of a table dimension
#'
#' @param nm row or column names, or NULL.
#' @param k number of rows or columns.
#' @param what "Row" or "Column", for the message.
#' @param SuppressMessages logical.
#' @return numeric vector of length k.
#' @noRd
table_values <- function(nm, k, what, SuppressMessages) {
  v <- if(is.null(nm)) rep(NA_real_, k) else suppressWarnings(as.numeric(nm))
  if(anyNA(v)) {
    if(!is.null(nm) && !SuppressMessages)
      message(what, " names are not numeric, the scores 1, 2, .. are used.")
    v <- seq_len(k)
  }
  v
}

#' Prepare discrete data for the tests
#'
#' Either x is a two-way table (or matrix) of counts and y is NULL, with the
#' values of x and y in the row and column names (if these are missing or not
#' numeric the scores 1, 2, .. are used), or x and y are vectors of
#' observations which are then tabulated. Rows and columns without
#' observations are dropped.
#' @param x table or matrix of counts, or vector of observations.
#' @param y NULL or vector of observations.
#' @param DoTransform should the values be replaced by midranks/(n+1)?
#' @param SuppressMessages should messages be suppressed?
#' @return a list.
#' @noRd
prepare_table <- function(x, y=NULL, DoTransform=FALSE, SuppressMessages=FALSE) {
  if(is.null(y)) {
    tbl <- x
    if(is.data.frame(tbl)) tbl <- as.matrix(tbl)
    if(length(dim(tbl)) != 2L)
      stop("If y is missing x has to be a two-way table (or matrix) of counts.", call.=FALSE)
    if(!is.numeric(tbl) || anyNA(tbl) || any(!is.finite(tbl)) || any(tbl < 0) ||
       any(abs(tbl - round(tbl)) > 1e-8))
      stop("The table has to contain non-negative integer counts.", call.=FALSE)
    a <- table_values(rownames(tbl), nrow(tbl), "Row", SuppressMessages)
    b <- table_values(colnames(tbl), ncol(tbl), "Column", SuppressMessages)
    tbl <- matrix(round(as.numeric(tbl)), nrow(tbl), ncol(tbl))
    if(anyDuplicated(a) || anyDuplicated(b))
      stop("The row values and the column values have to be different from each other.",
           call.=FALSE)
    oa <- order(a)
    ob <- order(b)
    a <- a[oa]
    b <- b[ob]
    tbl <- tbl[oa, ob, drop=FALSE]
  } else {
    vec <- function(z, nm) {
      if(is.data.frame(z)) z <- as.matrix(z)
      if(!is.null(dim(z))) {
        if(ncol(z) != 1L)
          stop("Discrete data is only implemented for bivariate data.", call.=FALSE)
        z <- z[, 1]
      }
      if(!is.numeric(z)) stop(nm, " must be numeric.", call.=FALSE)
      if(anyNA(z) || any(!is.finite(z)))
        stop(nm, " contains missing or non-finite values.", call.=FALSE)
      as.numeric(z)
    }
    x <- vec(x, "x")
    y <- vec(y, "y")
    if(length(x) != length(y))
      stop("x and y must have the same number of observations.", call.=FALSE)
    a <- sort(unique(x))
    b <- sort(unique(y))
    tbl <- unclass(table(factor(match(x, a), levels=seq_along(a)),
                         factor(match(y, b), levels=seq_along(b))))
    tbl <- matrix(as.numeric(tbl), length(a), length(b))
  }
  keep_r <- rowSums(tbl) > 0
  keep_c <- colSums(tbl) > 0
  tbl <- tbl[keep_r, keep_c, drop=FALSE]
  a <- a[keep_r]
  b <- b[keep_c]
  if(nrow(tbl) < 2L || ncol(tbl) < 2L)
    stop("x and y each need at least two different values.", call.=FALSE)
  n <- sum(tbl)
  if(n < 10) stop("At least 10 observations are needed.", call.=FALSE)
  r <- rowSums(tbl)
  cc <- colSums(tbl)
  if(DoTransform) {
    a <- (cumsum(r) - (r - 1)/2)/(n + 1)
    b <- (cumsum(cc) - (cc - 1)/2)/(n + 1)
  }
  ii <- rep(row(tbl), tbl)
  jj <- rep(col(tbl), tbl)
  rawx <- matrix(a[ii], ncol=1)
  rawy <- matrix(b[jj], ncol=1)
  list(tbl=tbl, a=a, b=b, r=r, c=cc, n=n, p=1L, q=1L, rawx=rawx, rawy=rawy,
       biv=TRUE, ties=TRUE, DoTransform=DoTransform, discrete=TRUE,
       pre=table_precompute(a, b, r, cc, n))
}

#' Quantities that depend only on the values and the margins of a table
#'
#' These do not change under permutation (random tables with the same
#' margins), so they are found once.
#' @param a row values.
#' @param b column values.
#' @param r row sums.
#' @param cc column sums.
#' @param n sample size.
#' @return a list.
#' @noRd
table_precompute <- function(a, b, r, cc, n) {
  I <- length(a)
  J <- length(b)
  lower <- function(k, strict) {
    M <- outer(seq_len(k), seq_len(k), if(strict) ">" else ">=")
    M[] <- as.numeric(M)
    M
  }
  LltI <- lower(I, TRUE)   # [i,k] = 1 if k < i
  LleI <- lower(I, FALSE)  # [i,k] = 1 if k <= i
  LltJ <- lower(J, TRUE)
  LleJ <- lower(J, FALSE)
  # midranks
  ra <- cumsum(r) - (r - 1)/2
  rb <- cumsum(cc) - (cc - 1)/2
  # Pearson and Spearman weights
  wcor <- function(u, v) {
    cu <- u - sum(r*u)/n
    cv <- v - sum(cc*v)/n
    outer(cu, cv)/sqrt(sum(r*cu^2)*sum(cc*cv^2))
  }
  # Kendall tau-b denominator
  n0 <- n*(n - 1)/2
  kden <- sqrt((n0 - sum(r*(r - 1))/2)*(n0 - sum(cc*(cc - 1))/2))
  # marginal distribution functions
  Fx <- cumsum(r)/n
  Fy <- cumsum(cc)/n
  # distance correlation: double centered distance matrices of the values
  dc <- function(v, w) {
    D <- abs(outer(v, v, "-"))
    m <- as.vector(D %*% w)/n
    D - outer(m, m, "+") + sum(w*m)/n
  }
  At <- dc(a, r)
  Bt <- dc(b, cc)
  dden <- sqrt(sum(outer(r, r)*At^2)*sum(outer(cc, cc)*Bt^2))/n^2
  list(I=I, J=J, LltI=LltI, LleI=LleI, tLltJ=t(LltJ), tLleJ=t(LleJ),
       UgtI=t(LltI), tUgtJ=LltJ, Rm=matrix(ra, I, J), Sm=matrix(rb, I, J, byrow=TRUE),
       Wp=wcor(a, b), Ws=wcor(ra, rb), kden=kden, FxFy=outer(Fx, Fy),
       Wcvm=outer(r, cc)/n, E=outer(r, cc)/n, At=At, Bt=Bt, dden=dden)
}

#' Statistics of the included discrete methods for one table
#' @param N table of counts, with the margins of the data.
#' @param inp list from prepare_table.
#' @param meth methods to compute.
#' @return named numeric vector.
#' @noRd
table_stats <- function(N, inp, meth) {
  P <- inp$pre
  n <- inp$n
  out <- rep(NA_real_, length(meth))
  names(out) <- meth
  if("Pearson" %in% meth) out["Pearson"] <- abs(sum(N*P$Wp))
  if("Spearman" %in% meth) out["Spearman"] <- abs(sum(N*P$Ws))
  if("Kendall" %in% meth) {
    Ngg <- P$UgtI %*% N %*% P$tUgtJ   # counts with larger x and larger y
    Ngl <- P$UgtI %*% N %*% P$tLltJ   # counts with larger x and smaller y
    out["Kendall"] <- abs(sum(N*(Ngg - Ngl)))/P$kden
  }
  if("Hoeffding" %in% meth) {
    # bivariate ranks as in Hmisc::hoeffd, ties count 1/2 in each coordinate
    Q <- 1 + P$LltI %*% N %*% P$tLltJ + 0.5*(N %*% P$tLltJ) +
         0.5*(P$LltI %*% N) + 0.25*(N - 1)
    R <- P$Rm
    S <- P$Sm
    D1 <- sum(N*(Q - 1)*(Q - 2))
    D2 <- sum(N*(R - 1)*(R - 2)*(S - 1)*(S - 2))
    D3 <- sum(N*(R - 2)*(S - 2)*(Q - 1))
    out["Hoeffding"] <- 30*((n - 2)*(n - 3)*D1 + D2 - 2*(n - 2)*D3)/
                        (n*(n - 1)*(n - 2)*(n - 3)*(n - 4))
  }
  if(any(c("BKR", "CvM") %in% meth)) {
    Dif <- (P$LleI %*% N %*% P$tLleJ)/n - P$FxFy
    if("BKR" %in% meth) out["BKR"] <- sum(N*Dif^2)
    if("CvM" %in% meth) out["CvM"] <- sum(P$Wcvm*Dif^2)
  }
  if("dCor" %in% meth) {
    dcov2 <- sum(N*(P$At %*% N %*% P$Bt))/n^2
    out["dCor"] <- sqrt(max(dcov2, 0)/P$dden)
  }
  if("HHG" %in% meth) out["HHG"] <- hhg_table_C(N, inp$a, inp$b)
  if(any(c("ChiSquare", "G") %in% meth)) {
    if("ChiSquare" %in% meth) out["ChiSquare"] <- sum((N - P$E)^2/P$E)
    if("G" %in% meth) {
      pos <- N > 0
      out["G"] <- 2*sum(N[pos]*log(N[pos]/P$E[pos]))
    }
  }
  out
}

#' Statistics of the discrete methods for the data and for permuted data
#' @param inp list from prepare_table.
#' @param meth methods to compute.
#' @param B number of permutations (random tables with the same margins).
#' @return a (B+1) x length(meth) matrix, first row for the data.
#' @noRd
disc_stats <- function(inp, meth, B=0L) {
  M <- matrix(NA_real_, B + 1L, length(meth), dimnames=list(NULL, meth))
  M[1, ] <- table_stats(inp$tbl, inp, meth)
  if(B > 0L) {
    tabs <- stats::r2dtable(B, as.integer(inp$r), as.integer(inp$c))
    for(k in seq_len(B)) {
      Nk <- tabs[[k]]
      storage.mode(Nk) <- "double"
      M[k + 1L, ] <- table_stats(Nk, inp, meth)
    }
  }
  M
}
