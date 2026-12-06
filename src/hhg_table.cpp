#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>

// @@CORE_START
// For each value v[i]: the order of all values by their distance from v[i]
// (ord[i*k + p]), and for each value t the last position in that order whose
// distance is <= the distance of t (up[i*k + t]), so that ties in the
// distances are counted as "at least as close".
static void dist_order(const double* v, int k, std::vector<int>& ord,
                       std::vector<int>& up) {
  ord.assign((size_t)k * k, 0);
  up.assign((size_t)k * k, 0);
  double mx = 0.0;
  for (int t = 0; t < k; t++) mx = std::max(mx, std::fabs(v[t]));
  const double tol = 1e-10 * std::max(1.0, mx);
  std::vector<double> d(k);
  std::vector<int> o(k);
  for (int i = 0; i < k; i++) {
    for (int t = 0; t < k; t++) d[t] = std::fabs(v[t] - v[i]);
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&d](int s, int t) { return d[s] < d[t]; });
    int last = k - 1;
    for (int p = k - 1; p >= 0; p--) {
      while (last > p && d[o[last]] > d[o[p]] + tol) last--;
      up[(size_t)i * k + o[p]] = last;
      ord[(size_t)i * k + p] = o[p];
    }
  }
}

// HHG statistic of a table of counts N (column major, I x J) with row values
// a and column values b. Same as the HHG statistic of the data, summed over
// all ordered pairs of observations, with distances compared with <=.
// For each cell of the first observation the counts of the 2x2 tables are
// found from two-dimensional cumulative sums, with rows and columns sorted by
// their distance from that cell, so the cost is O(I^2 J^2).
static double hhg_table_core(const double* N, int I, int J, const double* a,
                             const double* b) {
  std::vector<double> r(I, 0.0), c(J, 0.0);
  double n = 0.0;
  for (int j = 0; j < J; j++)
    for (int i = 0; i < I; i++) {
      double v = N[i + (size_t)I * j];
      r[i] += v;
      c[j] += v;
      n += v;
    }
  std::vector<int> ordx, upx, ordy, upy;
  dist_order(a, I, ordx, upx);
  dist_order(b, J, ordy, upy);
  std::vector<double> C((size_t)I * J), Rc(I), Cc(J);
  const double m = n - 2.0;
  double tot = 0.0;
  for (int i = 0; i < I; i++) {
    const int* ox = &ordx[(size_t)i * I];
    const int* ux = &upx[(size_t)i * I];
    for (int u = 0; u < I; u++) Rc[u] = r[ox[u]] + (u > 0 ? Rc[u - 1] : 0.0);
    for (int j = 0; j < J; j++) {
      const double nij = N[i + (size_t)I * j];
      if (nij <= 0) continue;
      const int* oy = &ordy[(size_t)j * J];
      const int* uy = &upy[(size_t)j * J];
      for (int v = 0; v < J; v++) Cc[v] = c[oy[v]] + (v > 0 ? Cc[v - 1] : 0.0);
      // C[u, v] = sum of N over the u+1 closest rows and v+1 closest columns
      for (int u = 0; u < I; u++) {
        double rowsum = 0.0;
        for (int v = 0; v < J; v++) {
          rowsum += N[ox[u] + (size_t)I * oy[v]];
          C[(size_t)u * J + v] = rowsum + (u > 0 ? C[(size_t)(u - 1) * J + v] : 0.0);
        }
      }
      for (int l = 0; l < J; l++) {
        for (int k = 0; k < I; k++) {
          double w = nij * (N[k + (size_t)I * l] - ((k == i && l == j) ? 1.0 : 0.0));
          if (w <= 0) continue;
          const int uk = ux[k], vl = uy[l];
          // the pair itself is in the counts and is removed
          const double A11 = C[(size_t)uk * J + vl] - 2.0;
          const double ax = Rc[uk] - 2.0;
          const double by = Cc[vl] - 2.0;
          const double den = ax * (m - ax) * by * (m - by);
          if (den <= 0) continue;
          const double A12 = ax - A11, A21 = by - A11, A22 = m - ax - by + A11;
          const double dd = A11 * A22 - A12 * A21;
          tot += w * m * dd * dd / den;
        }
      }
    }
  }
  return tot;
}
// @@CORE_END

//' HHG statistic of a table of counts
//'
//' @param N table of counts (I x J).
//' @param a values of the rows.
//' @param b values of the columns.
//' @noRd
//' @return the HHG statistic.
// [[Rcpp::export]]
double hhg_table_C(Rcpp::NumericMatrix N, Rcpp::NumericVector a, Rcpp::NumericVector b) {
  if (a.size() != N.nrow() || b.size() != N.ncol())
    Rcpp::stop("dimensions of the table and of the values do not match");
  return hhg_table_core(N.begin(), N.nrow(), N.ncol(), a.begin(), b.begin());
}
