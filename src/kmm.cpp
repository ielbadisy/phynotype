// KMM engine: distances to mixed prototypes and prototype updates.
// The arithmetic follows the pure R implementation it replaces (long double sums as in
// sum(), two-pass mean as in mean(), mode ties as in table() on a factor), so results are identical.
#include <Rcpp.h>
using namespace Rcpp;

// Distance of each row to each prototype: squared Euclidean on numeric columns plus
// lambda times the number of categorical mismatches, over pairwise-observed columns,
// rescaled by total weight / observed weight. Categories are integer codes (NA allowed).
// [[Rcpp::export(name = ".kmm_dist_cpp")]]
NumericMatrix kmm_dist_cpp(NumericMatrix xn, IntegerMatrix xc, NumericMatrix pn, IntegerMatrix pc,
                           int n, int k, double lambda, bool fail) {
  const int p = xn.ncol(), q = xc.ncol();
  NumericMatrix d(n, k);
  for (int g = 0; g < k; ++g) {
    for (int i = 0; i < n; ++i) {
      long double dn = 0.0L;
      int on = 0, dc = 0, oc = 0;
      for (int j = 0; j < p; ++j) {
        double x = xn(i, j), m = pn(g, j);
        if (ISNAN(x) || ISNAN(m)) {
          if (fail) stop("Missing values detected; use missing = 'pairwise' or handle missing values before fitting.");
          continue;
        }
        double diff = x - m;
        dn += diff * diff;
        ++on;
      }
      for (int j = 0; j < q; ++j) {
        int z = xc(i, j), m = pc(g, j);
        if (z == NA_INTEGER || m == NA_INTEGER) {
          if (fail) stop("Missing values detected; use missing = 'pairwise' or handle missing values before fitting.");
          continue;
        }
        if (z != m) ++dc;
        ++oc;
      }
      double observed = 0.0, total = 0.0;
      if (p > 0) { observed += on; total += p; }
      if (q > 0) { observed += lambda * oc; total += lambda * q; }
      double raw = (double) dn + lambda * (q > 0 ? (double) dc : 0.0);
      d(i, g) = observed == 0.0 ? R_PosInf : raw * total / observed;
    }
  }
  return d;
}

// mean(x[!is.na(x)]) as computed by R: long double sum, then a correction pass.
static double r_mean(const std::vector<double>& v) {
  const size_t m = v.size();
  if (m == 0) return NA_REAL;
  long double s = 0.0L;
  for (double x : v) s += x;
  s /= m;
  if (R_FINITE((double) s)) {
    long double t = 0.0L;
    for (double x : v) t += (x - s);
    s += t / m;
  }
  return (double) s;
}

// Prototypes for clusters 1..k: column means of numeric columns (NA if the cluster has no observed
// value) and column modes of categorical codes; mode ties go to the lowest code (first level).
// [[Rcpp::export(name = ".kmm_update_cpp")]]
List kmm_update_cpp(NumericMatrix xn, IntegerMatrix xc, IntegerVector cl, int k, bool means,
                    IntegerVector nlev) {
  const int n = cl.size(), p = xn.ncol(), q = xc.ncol();
  NumericMatrix pn(k, p);
  IntegerMatrix pc(k, q);
  if (means) {
    std::vector<std::vector<double>> by(k);
    for (int j = 0; j < p; ++j) {
      for (int g = 0; g < k; ++g) by[g].clear();
      for (int i = 0; i < n; ++i) if (!ISNAN(xn(i, j))) by[cl[i] - 1].push_back(xn(i, j));
      for (int g = 0; g < k; ++g) pn(g, j) = r_mean(by[g]);
    }
  }
  for (int j = 0; j < q; ++j) {
    const int L = nlev[j];
    std::vector<int> cnt((size_t) k * L, 0);
    for (int i = 0; i < n; ++i) {
      int z = xc(i, j);
      if (z != NA_INTEGER) ++cnt[(size_t) (cl[i] - 1) * L + z - 1];
    }
    for (int g = 0; g < k; ++g) {
      int best = NA_INTEGER, bc = 0;
      for (int l = 0; l < L; ++l) if (cnt[(size_t) g * L + l] > bc) { best = l + 1; bc = cnt[(size_t) g * L + l]; }
      pc(g, j) = best;
    }
  }
  return List::create(_["num"] = pn, _["cat"] = pc);
}
