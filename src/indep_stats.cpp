// Test statistics for tests of independence.
//
// All statistics are computed for the pairs (x_i, y_pi(i)), where pi is a
// permutation of 1..n. pi = identity gives the statistics of the data,
// a random pi gives a draw from the permutation null distribution.
// Everything that does not depend on pi (ranks of x, distance matrices,
// centered kernels, sort orders) is computed once in Prep.
//
// Large values of every statistic indicate dependence.

#ifndef RINDEP_STANDALONE
#include <Rcpp.h>
#endif
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>

namespace rindep {

const int NMETH = 15;
enum { M_PEARSON = 0, M_SPEARMAN, M_KENDALL, M_HOEFFDING, M_BKR, M_TAU, M_CVM,
       M_KS, M_XI, M_RV, M_DCOR, M_HSIC, M_HHG, M_BALL, M_MI };

// digamma and uniform random numbers are supplied by R (or by the
// standalone test driver).
double rindep_digamma(double x);
double rindep_unif();

// Fenwick tree counting how many inserted values are <= a given value.
struct BIT {
  std::vector<int> t;
  int n;
  void reset(int nn) { n = nn; t.assign(nn + 1, 0); }
  void add(int i) { for (; i <= n; i += i & (-i)) t[i]++; }
  int sum(int i) const { int s = 0; for (; i > 0; i -= i & (-i)) s += t[i]; return s; }
};

// Fenwick tree of sums of doubles.
struct BITd {
  std::vector<double> t;
  int n;
  void reset(int nn) { n = nn; t.assign(nn + 1, 0.0); }
  void add(int i, double v) { for (; i <= n; i += i & (-i)) t[i] += v; }
  double sum(int i) const { double s = 0; for (; i > 0; i -= i & (-i)) s += t[i]; return s; }
};

struct Prep {
  int n, p, q, kmi;
  bool biv, need_rank, need_c, need_dist;
  // bivariate case
  std::vector<double> xs, ys;      // standardized (centered) data
  double sxx, syy, srr;
  std::vector<int> R, S0;          // ranks 1..n of x and of y (original order)
  std::vector<int> xorder;         // xorder[r-1] = index i with R[i] = r
  // multivariate quantities
  std::vector<double> X, Y;        // column major, n*p and n*q
  double rvden;
  std::vector<double> Dx, Dy;      // distance matrices
  std::vector<double> Ax, By;      // double centered distances (dCor)
  double dvx, dvy;
  std::vector<double> Kxc, Ky;     // centered / raw Gaussian kernels (HSIC)
  std::vector<int> xo;             // n*(n-1): for row i, the other indices sorted by Dx
  std::vector<int> yrk;            // n*n: rank (1..n-1) of Dy(a,b) among b != a
};

struct Work {
  std::vector<int> S, c, pos, cnt, suf;
  std::vector<double> dz;
  BIT bit, bit2;
  BITd bitd;
};

static void distmat(const std::vector<double>& M, int n, int d, std::vector<double>& D) {
  D.assign((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      double s = 0.0;
      for (int k = 0; k < d; ++k) {
        double t = M[(size_t)k * n + i] - M[(size_t)k * n + j];
        s += t * t;
      }
      s = std::sqrt(s);
      D[(size_t)i * n + j] = s;
      D[(size_t)j * n + i] = s;
    }
}

// double centering of a symmetric matrix
static void dcenter(const std::vector<double>& D, int n, std::vector<double>& A) {
  std::vector<double> rm(n, 0.0);
  double gm = 0.0;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) rm[i] += D[(size_t)i * n + j];
    rm[i] /= n;
    gm += rm[i];
  }
  gm /= n;
  A.assign((size_t)n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      A[(size_t)i * n + j] = D[(size_t)i * n + j] - rm[i] - rm[j] + gm;
}

static double median_offdiag(const std::vector<double>& D, int n) {
  std::vector<double> v;
  v.reserve((size_t)n * (n - 1) / 2);
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) v.push_back(D[(size_t)i * n + j]);
  size_t m = v.size() / 2;
  std::nth_element(v.begin(), v.begin() + m, v.end());
  double med = v[m];
  if (v.size() % 2 == 0) {
    double lo = *std::max_element(v.begin(), v.begin() + m);
    med = 0.5 * (med + lo);
  }
  return med;
}

static void gauss_kernel(const std::vector<double>& D, int n, std::vector<double>& K) {
  double s = median_offdiag(D, n);
  if (!(s > 0)) s = 1.0;
  K.assign((size_t)n * n, 0.0);
  for (size_t i = 0; i < (size_t)n * n; ++i) K[i] = std::exp(-D[i] * D[i] / (2.0 * s * s));
}

// x: n*p column major, y: n*q column major, rx, ry ranks 1..n (bivariate only)
void prepare(Prep& P, const std::vector<double>& x, const std::vector<double>& y,
             int n, int p, int q, const std::vector<int>& rx, const std::vector<int>& ry,
             const std::vector<bool>& doit, int kmi) {
  P.n = n; P.p = p; P.q = q; P.kmi = kmi;
  P.biv = (p == 1 && q == 1);
  P.need_rank = P.biv && (doit[M_SPEARMAN] || doit[M_KENDALL] || doit[M_HOEFFDING] ||
                          doit[M_BKR] || doit[M_TAU] || doit[M_CVM] || doit[M_KS] ||
                          doit[M_XI]);
  P.need_c = P.biv && (doit[M_KENDALL] || doit[M_HOEFFDING] || doit[M_BKR]);
  P.need_dist = doit[M_DCOR] || doit[M_HSIC] || doit[M_HHG] || doit[M_BALL] || doit[M_MI];

  if (P.biv && doit[M_PEARSON]) {
    P.xs = x; P.ys = y;
    double mx = 0, my = 0;
    for (int i = 0; i < n; ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    P.sxx = 0; P.syy = 0;
    for (int i = 0; i < n; ++i) {
      P.xs[i] -= mx; P.ys[i] -= my;
      P.sxx += P.xs[i] * P.xs[i]; P.syy += P.ys[i] * P.ys[i];
    }
  }
  if (P.need_rank) {
    P.R = rx; P.S0 = ry;
    P.xorder.assign(n, 0);
    for (int i = 0; i < n; ++i) P.xorder[P.R[i] - 1] = i;
    double m = (n + 1) / 2.0;
    P.srr = 0;
    for (int i = 0; i < n; ++i) P.srr += (P.R[i] - m) * (P.R[i] - m);
  }
  if (doit[M_RV]) {
    P.X = x; P.Y = y;
    for (int a = 0; a < p; ++a) {
      double s = 0; for (int i = 0; i < n; ++i) s += P.X[(size_t)a * n + i];
      s /= n; for (int i = 0; i < n; ++i) P.X[(size_t)a * n + i] -= s;
    }
    for (int b = 0; b < q; ++b) {
      double s = 0; for (int i = 0; i < n; ++i) s += P.Y[(size_t)b * n + i];
      s /= n; for (int i = 0; i < n; ++i) P.Y[(size_t)b * n + i] -= s;
    }
    double sx = 0, sy = 0;
    for (int a = 0; a < p; ++a) for (int a2 = 0; a2 < p; ++a2) {
      double s = 0; for (int i = 0; i < n; ++i) s += P.X[(size_t)a * n + i] * P.X[(size_t)a2 * n + i];
      sx += s * s;
    }
    for (int b = 0; b < q; ++b) for (int b2 = 0; b2 < q; ++b2) {
      double s = 0; for (int i = 0; i < n; ++i) s += P.Y[(size_t)b * n + i] * P.Y[(size_t)b2 * n + i];
      sy += s * s;
    }
    P.rvden = std::sqrt(sx * sy);
  }
  if (P.need_dist) {
    distmat(x, n, p, P.Dx);
    distmat(y, n, q, P.Dy);
  }
  if (doit[M_DCOR]) {
    dcenter(P.Dx, n, P.Ax);
    dcenter(P.Dy, n, P.By);
    P.dvx = 0; P.dvy = 0;
    for (size_t i = 0; i < (size_t)n * n; ++i) {
      P.dvx += P.Ax[i] * P.Ax[i]; P.dvy += P.By[i] * P.By[i];
    }
    P.dvx /= (double)n * n; P.dvy /= (double)n * n;
  }
  if (doit[M_HSIC]) {
    std::vector<double> Kx;
    gauss_kernel(P.Dx, n, Kx);
    dcenter(Kx, n, P.Kxc);
    gauss_kernel(P.Dy, n, P.Ky);
  }
  if (doit[M_HHG] || doit[M_BALL]) {
    P.xo.assign((size_t)n * (n - 1), 0);
    P.yrk.assign((size_t)n * n, 0);
    std::vector<int> idx(n - 1);
    for (int i = 0; i < n; ++i) {
      int c = 0;
      for (int k = 0; k < n; ++k) if (k != i) idx[c++] = k;
      const double* Di = &P.Dx[(size_t)i * n];
      std::sort(idx.begin(), idx.end(), [Di](int a, int b) { return Di[a] < Di[b]; });
      for (int t = 0; t < n - 1; ++t) P.xo[(size_t)i * (n - 1) + t] = idx[t];
      c = 0;
      for (int k = 0; k < n; ++k) if (k != i) idx[c++] = k;
      const double* Ei = &P.Dy[(size_t)i * n];
      std::sort(idx.begin(), idx.end(), [Ei](int a, int b) { return Ei[a] < Ei[b]; });
      for (int t = 0; t < n - 1; ++t) P.yrk[(size_t)i * n + idx[t]] = t + 1;
    }
  }
}

void compute(const Prep& P, const std::vector<int>& pi, const std::vector<bool>& doit,
             double* out, Work& W, double na) {
  const int n = P.n;
  for (int m = 0; m < NMETH; ++m) out[m] = na;

  if (P.biv && doit[M_PEARSON]) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += P.xs[i] * P.ys[pi[i]];
    double den = std::sqrt(P.sxx * P.syy);
    out[M_PEARSON] = den > 0 ? std::fabs(s / den) : 0.0;
  }

  if (P.need_rank) {
    W.S.resize(n);
    for (int i = 0; i < n; ++i) W.S[i] = P.S0[pi[i]];
    const std::vector<int>& R = P.R;
    const std::vector<int>& S = W.S;

    if (doit[M_SPEARMAN]) {
      double m = (n + 1) / 2.0, s = 0;
      for (int i = 0; i < n; ++i) s += (R[i] - m) * (S[i] - m);
      out[M_SPEARMAN] = std::fabs(s / P.srr);
    }

    if (P.need_c) {
      // c[i] = #{j: R_j <= R_i, S_j <= S_i}, including i itself
      W.c.assign(n, 0);
      W.bit.reset(n);
      for (int a = 0; a < n; ++a) {
        int i = P.xorder[a];
        W.bit.add(S[i]);
        W.c[i] = W.bit.sum(S[i]);
      }
      if (doit[M_KENDALL]) {
        double conc = 0;
        for (int i = 0; i < n; ++i) conc += W.c[i] - 1;
        double N = (double)n * (n - 1) / 2.0;
        out[M_KENDALL] = std::fabs((2.0 * conc - N) / N);
      }
      if (doit[M_HOEFFDING] && n >= 5) {
        double D1 = 0, D2 = 0, D3 = 0;
        for (int i = 0; i < n; ++i) {
          double Q = W.c[i], r = R[i], s = S[i];
          D1 += (Q - 1) * (Q - 2);
          D2 += (r - 1) * (r - 2) * (s - 1) * (s - 2);
          D3 += (r - 2) * (s - 2) * (Q - 1);
        }
        double nn = n;
        out[M_HOEFFDING] = 30.0 * ((nn - 2) * (nn - 3) * D1 + D2 - 2 * (nn - 2) * D3) /
          (nn * (nn - 1) * (nn - 2) * (nn - 3) * (nn - 4));
      }
      if (doit[M_BKR]) {
        double s = 0, nn = n;
        for (int i = 0; i < n; ++i) {
          double d = W.c[i] / nn - (double)R[i] * S[i] / (nn * nn);
          s += d * d;
        }
        out[M_BKR] = s;
      }
    }

    if (doit[M_TAU] && n >= 4) {
      // Bergsma-Dassios t*. For a set of 4 points let Px be the split into the
      // two points with the smallest and the two with the largest x values, and
      // Py the same for y. Averaged over the 24 orderings of the points the
      // kernel a(x)a(y) is 2/3 if Px = Py and -1/3 otherwise, so
      // t* = (#sets with Px = Py)/choose(n,4) - 1/3.
      // Px = Py if the two points lowest in x are the two lowest or the two
      // highest in y. For the pair (i,j) with R_j < R_i as the x-lowest pair,
      // the other two points come from the points with rank above R_i, and the
      // number of sets with Px = Py is choose(A,2) + choose(B,2) with
      // A = #{k: R_k > R_i, S_k > max(S_i,S_j)} and
      // B = #{k: R_k > R_i, S_k < min(S_i,S_j)}.
      // The points are processed in decreasing order of R, keeping
      // suf[s] = #{processed points with S >= s}, so memory is O(n).
      W.suf.assign(n + 2, 0);
      int* suf = W.suf.data();
      double cnt = 0;
      for (int a = n - 1; a >= 0; --a) {
        const int i = P.xorder[a];
        const int si = S[i];
        const int above = n - 1 - a;          // number of points with R > R_i
        for (int b = 0; b < a; ++b) {
          const int sj = S[P.xorder[b]];
          const int smax = si > sj ? si : sj, smin = si < sj ? si : sj;
          const double A = suf[smax + 1];
          const double Bc = above - suf[smin];
          cnt += A * (A - 1) + Bc * (Bc - 1);
        }
        for (int t = 1; t <= si; ++t) suf[t]++;
      }
      const double nn = n;
      const double n4 = nn * (nn - 1) * (nn - 2) * (nn - 3) / 24.0;
      out[M_TAU] = cnt / 2.0 / n4 - 1.0 / 3.0;
    }

    if (doit[M_CVM]) {
      // n * int int (C_n(u,v) - uv)^2 du dv with U = R/(n+1), V = S/(n+1):
      // A/n - sum (1-U^2)(1-V^2)/2 + n/9, where
      // A = sum_i (1-U_i)(1-V_i) + 2 sum_{i<j} (1-max(U_i,U_j))(1-max(V_i,V_j)).
      // Going through the points in increasing order of U, for the earlier
      // points j the factor is (1-U_i) times (1-V_i) if V_j < V_i and (1-V_j)
      // otherwise, found with Fenwick trees of counts and of sums of 1-V_j.
      const double nn = n;
      double A = 0, Bs = 0, tot = 0;
      W.bit2.reset(n);
      W.bitd.reset(n);
      for (int a = 0; a < n; ++a) {
        const int i = P.xorder[a];
        const double U = R[i] / (nn + 1), V = S[i] / (nn + 1);
        const double nless = W.bit2.sum(S[i] - 1);
        const double sless = W.bitd.sum(S[i] - 1);
        A += (1 - U) * (1 - V) + 2.0 * (1 - U) * (nless * (1 - V) + (tot - sless));
        Bs += (1 - U * U) * (1 - V * V);
        W.bit2.add(S[i]);
        W.bitd.add(S[i], 1 - V);
        tot += 1 - V;
      }
      out[M_CVM] = A / nn - Bs / 2.0 + nn / 9.0;
    }

    if (doit[M_KS]) {
      // sqrt(n) * max over the grid (a/n, b/n) of |C_n - ab/n^2|
      double nn = n, mx = 0;
      W.cnt.assign(n + 1, 0);
      for (int a = 1; a <= n; ++a) {
        int s = S[P.xorder[a - 1]];
        for (int b = s; b <= n; ++b) W.cnt[b]++;
        for (int b = 1; b <= n; ++b) {
          double d = std::fabs(W.cnt[b] / nn - (double)a * b / (nn * nn));
          if (d > mx) mx = d;
        }
      }
      out[M_KS] = std::sqrt(nn) * mx;
    }

    if (doit[M_XI]) {
      // symmetrized Chatterjee coefficient max(xi(X,Y), xi(Y,X))
      double s1 = 0, s2 = 0, nn = n;
      for (int a = 0; a < n - 1; ++a)
        s1 += std::abs(S[P.xorder[a + 1]] - S[P.xorder[a]]);
      W.pos.assign(n, 0);
      for (int i = 0; i < n; ++i) W.pos[S[i] - 1] = i;
      for (int a = 0; a < n - 1; ++a)
        s2 += std::abs(R[W.pos[a + 1]] - R[W.pos[a]]);
      double xi1 = 1 - 3 * s1 / (nn * nn - 1), xi2 = 1 - 3 * s2 / (nn * nn - 1);
      out[M_XI] = std::max(xi1, xi2);
    }
  }

  if (doit[M_RV]) {
    double tot = 0;
    for (int a = 0; a < P.p; ++a)
      for (int b = 0; b < P.q; ++b) {
        double s = 0;
        const double* Xa = &P.X[(size_t)a * n];
        const double* Yb = &P.Y[(size_t)b * n];
        for (int i = 0; i < n; ++i) s += Xa[i] * Yb[pi[i]];
        tot += s * s;
      }
    out[M_RV] = P.rvden > 0 ? tot / P.rvden : 0.0;
  }

  if (doit[M_DCOR]) {
    double s = 0;
    for (int i = 0; i < n; ++i) {
      const double* Ai = &P.Ax[(size_t)i * n];
      const double* Bi = &P.By[(size_t)pi[i] * n];
      for (int j = 0; j < n; ++j) s += Ai[j] * Bi[pi[j]];
    }
    double V2 = s / ((double)n * n), den = std::sqrt(P.dvx * P.dvy);
    out[M_DCOR] = den > 0 ? std::sqrt(std::max(V2, 0.0) / den) : 0.0;
  }

  if (doit[M_HSIC]) {
    double s = 0;
    for (int i = 0; i < n; ++i) {
      const double* Ki = &P.Kxc[(size_t)i * n];
      const double* Li = &P.Ky[(size_t)pi[i] * n];
      for (int j = 0; j < n; ++j) s += Ki[j] * Li[pi[j]];
    }
    out[M_HSIC] = s / n;  // n * HSIC_b
  }

  if (doit[M_HHG] || doit[M_BALL]) {
    // Heller-Heller-Gorfine: sum over ordered pairs (i,j), i != j, of the
    // Pearson chi-square statistic of the 2x2 table of the other n-2 points
    // by Dx(i,k) <= Dx(i,j) and Dy(i,k) <= Dy(i,j).
    // Ball covariance (Pan et al. 2020), squared, constant weight:
    // (1/n^2) sum_{i,j} (Pxy_ij - Px_ij Py_ij)^2, where Pxy_ij is the
    // fraction of points k (including i and j) in the closed balls
    // Dx(i,k) <= Dx(i,j) and Dy(i,k) <= Dy(i,j), and Px_ij, Py_ij the
    // fractions in each ball. The counts are those of the HHG tables.
    const int m = n - 2;
    const double nn = n;
    double tot = 0, bsum = 0;
    for (int i = 0; i < n; ++i) {
      W.bit.reset(n - 1);
      const int yi = pi[i];
      for (int t = 0; t < n - 1; ++t) {
        const int k = P.xo[(size_t)i * (n - 1) + t];
        const int yr = P.yrk[(size_t)yi * n + pi[k]];
        const double A11 = W.bit.sum(yr - 1);
        W.bit.add(yr);
        const double a = t, b = yr - 1;
        const double A12 = a - A11, A21 = b - A11, A22 = m - a - b + A11;
        const double den = a * (m - a) * b * (m - b);
        if (den > 0) {
          const double d = A11 * A22 - A12 * A21;
          tot += m * d * d / den;
        }
        // ball counts add the points i and j themselves
        const double e = (A11 + 2) / nn - ((a + 2) / nn) * ((b + 2) / nn);
        bsum += e * e;
      }
    }
    // pairs (i,i): each ball holds only point i
    const double e0 = 1 / nn - 1 / (nn * nn);
    bsum += nn * e0 * e0;
    if (doit[M_HHG]) out[M_HHG] = tot;
    if (doit[M_BALL]) out[M_BALL] = bsum / (nn * nn);
  }

  if (doit[M_MI]) {
    // Kraskov-Stoegbauer-Grassberger estimator (version 1), max norm in
    // the joint space, Euclidean norm within x and within y.
    const int k = P.kmi;
    W.dz.resize(n - 1);
    double sumpsi = 0;
    for (int i = 0; i < n; ++i) {
      const int yi = pi[i];
      const double* Di = &P.Dx[(size_t)i * n];
      const double* Ei = &P.Dy[(size_t)yi * n];
      int c = 0;
      for (int j = 0; j < n; ++j) if (j != i) W.dz[c++] = std::max(Di[j], Ei[pi[j]]);
      std::nth_element(W.dz.begin(), W.dz.begin() + (k - 1), W.dz.end());
      const double eps = W.dz[k - 1];
      int nx = 0, ny = 0;
      for (int j = 0; j < n; ++j) {
        if (j == i) continue;
        if (Di[j] < eps) nx++;
        if (Ei[pi[j]] < eps) ny++;
      }
      sumpsi += rindep_digamma(nx + 1.0) + rindep_digamma(ny + 1.0);
    }
    out[M_MI] = rindep_digamma(k) + rindep_digamma(n) - sumpsi / n;
  }
}

// Statistics for the data (row 0) and for B random permutations (rows 1..B),
// stored row major in res ((B+1) * NMETH).
void perm_stats(const std::vector<double>& x, const std::vector<double>& y,
                int n, int p, int q, const std::vector<int>& rx, const std::vector<int>& ry,
                const std::vector<bool>& doit, int B, int kmi, double na,
                std::vector<double>& res, void (*interrupt)()) {
  Prep P;
  prepare(P, x, y, n, p, q, rx, ry, doit, kmi);
  Work W;
  res.assign((size_t)(B + 1) * NMETH, na);
  std::vector<int> pi(n);
  std::iota(pi.begin(), pi.end(), 0);
  compute(P, pi, doit, &res[0], W, na);
  for (int b = 1; b <= B; ++b) {
    for (int i = n - 1; i > 0; --i) {
      int j = (int)(rindep_unif() * (i + 1));
      if (j > i) j = i;
      std::swap(pi[i], pi[j]);
    }
    compute(P, pi, doit, &res[(size_t)b * NMETH], W, na);
    if (interrupt != nullptr && b % 100 == 0) interrupt();
  }
}

}  // namespace rindep

#ifndef RINDEP_STANDALONE

double rindep::rindep_digamma(double x) { return R::digamma(x); }
double rindep::rindep_unif() { return R::unif_rand(); }
static void rindep_interrupt() { Rcpp::checkUserInterrupt(); }

//' Test statistics for the data and for permuted data
//'
//' @param x numeric matrix (n x p), standardized.
//' @param y numeric matrix (n x q), standardized.
//' @param rx integer ranks of x (bivariate case only, otherwise length 0).
//' @param ry integer ranks of y (bivariate case only, otherwise length 0).
//' @param doit logical vector of length 15, which statistics to compute.
//' @param B number of permutations.
//' @param kmi number of neighbors for the mutual information estimator.
//' @noRd
//' @return A (B+1) x 15 matrix. Row 1 has the statistics of the data,
//'   rows 2 to B+1 those of permuted data. Methods not requested are NA.
// [[Rcpp::export]]
Rcpp::NumericMatrix indep_perm_C(Rcpp::NumericMatrix x, Rcpp::NumericMatrix y,
                                 Rcpp::IntegerVector rx, Rcpp::IntegerVector ry,
                                 Rcpp::LogicalVector doit, int B, int kmi) {
  const int n = x.nrow(), p = x.ncol(), q = y.ncol();
  if (y.nrow() != n) Rcpp::stop("x and y must have the same number of rows");
  if (doit.size() != rindep::NMETH) Rcpp::stop("doit must have length 15");
  std::vector<double> xv(x.begin(), x.end()), yv(y.begin(), y.end());
  std::vector<int> rxv(rx.begin(), rx.end()), ryv(ry.begin(), ry.end());
  std::vector<bool> d(rindep::NMETH);
  for (int m = 0; m < rindep::NMETH; ++m) d[m] = (doit[m] == TRUE);
  if (kmi < 1 || kmi >= n - 1) kmi = std::max(1, std::min(n - 2, 5));
  std::vector<double> res;
  rindep::perm_stats(xv, yv, n, p, q, rxv, ryv, d, B, kmi, NA_REAL, res, rindep_interrupt);
  Rcpp::NumericMatrix out(B + 1, rindep::NMETH);
  for (int b = 0; b <= B; ++b)
    for (int m = 0; m < rindep::NMETH; ++m) out(b, m) = res[(size_t)b * rindep::NMETH + m];
  return out;
}

#endif
