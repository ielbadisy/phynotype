// KMM engine: distances to mixed prototypes and prototype updates.
// The arithmetic follows the pure R implementation it replaces (long double sums as in
// sum(), two-pass mean as in mean(), mode ties as in table() on a factor), so results are identical.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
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

// ---- Full Lloyd loop (engine = "cpp") -------------------------------------------------------
// Numeric column j costs wn[j] * squared difference; a categorical mismatch on column j costs wc[j].
// Missing components are skipped and the distance is rescaled by total weight / observed weight.
struct Mix {
  const double* xnp; const int* xcp; int n, p, q;   // raw column-major data: no proxy cost in inner loops
  double X(int i, int j) const { return xnp[i + (size_t) j * n]; }
  int Z(int i, int j) const { return xcp[i + (size_t) j * n]; }
  std::vector<double> wn, wc; double wtot;
  bool complete;
  Mix(const NumericMatrix& a, const IntegerMatrix& b, int n_)
    : xnp(a.begin()), xcp(b.begin()), n(n_), p(a.ncol()), q(b.ncol()) {
    complete = true;
    for (int j = 0; j < p && complete; ++j) for (int i = 0; i < n; ++i) if (ISNAN(X(i, j))) { complete = false; break; }
    for (int j = 0; j < q && complete; ++j) for (int i = 0; i < n; ++i) if (Z(i, j) == NA_INTEGER) { complete = false; break; }
  }
  // Complete data (so complete prototypes): no rescaling; stops once the distance exceeds `bound`, which
  // cannot change the nearest prototype or a tie since the sum only grows
  double to_proto_fast(int i, const std::vector<double>& pn, const std::vector<int>& pc, int g, double bound) const {
    double d = 0.0;
    const double* m = pn.data() + (size_t) g * p;
    for (int j = 0; j < p; ++j) { double t = X(i, j) - m[j]; d += wn[j] * t * t; }
    if (d > bound) return d;
    const int* c = pc.data() + (size_t) g * q;
    for (int j = 0; j < q; ++j) if (Z(i, j) != c[j]) d += wc[j];
    return d;
  }
  void set_w(const std::vector<double>& a, const std::vector<double>& b) {
    wn = a; wc = b; wtot = 0.0;
    for (double v : wn) wtot += v;
    for (double v : wc) wtot += v;
  }
  double to_proto(int i, const std::vector<double>& pn, const std::vector<int>& pc, int g) const {
    double d = 0.0, obs = 0.0;
    for (int j = 0; j < p; ++j) {
      double x = X(i, j), m = pn[(size_t) g * p + j];
      if (ISNAN(x) || ISNAN(m)) continue;
      d += wn[j] * (x - m) * (x - m); obs += wn[j];
    }
    for (int j = 0; j < q; ++j) {
      int z = Z(i, j), m = pc[(size_t) g * q + j];
      if (z == NA_INTEGER || m == NA_INTEGER) continue;
      if (z != m) d += wc[j];
      obs += wc[j];
    }
    if (obs == wtot) return d;  // all observed: same value as to_proto_fast()
    return obs == 0.0 ? R_PosInf : d * wtot / obs;
  }
};

static void set_proto_row(const Mix& M, int i, std::vector<double>& pn, std::vector<int>& pc, int g) {
  for (int j = 0; j < M.p; ++j) pn[(size_t) g * M.p + j] = M.X(i, j);
  for (int j = 0; j < M.q; ++j) pc[(size_t) g * M.q + j] = M.Z(i, j);
}

// Prototypes (means, modes) and, per variable, the pooled within-cluster dispersion: mean squared
// deviation for numeric columns, size-weighted Gini impurity for categorical ones.
static void update(const Mix& M, const std::vector<int>& cl, int k, const IntegerVector& nlev,
                   std::vector<double>& pn, std::vector<int>& pc, std::vector<double>& within) {
  std::vector<double> s((size_t) k * M.p, 0.0); std::vector<int> c((size_t) k * M.p, 0);
  for (int i = 0; i < M.n; ++i) for (int j = 0; j < M.p; ++j) {
    double x = M.X(i, j);
    if (!ISNAN(x)) { s[(size_t) cl[i] * M.p + j] += x; ++c[(size_t) cl[i] * M.p + j]; }
  }
  for (size_t t = 0; t < s.size(); ++t) pn[t] = c[t] ? s[t] / c[t] : NA_REAL;
  for (int j = 0; j < M.p; ++j) {
    double ss = 0.0; int o = 0;
    for (int i = 0; i < M.n; ++i) {
      double x = M.X(i, j), m = pn[(size_t) cl[i] * M.p + j];
      if (!ISNAN(x)) { ss += (x - m) * (x - m); ++o; }
    }
    within[j] = o ? ss / o : 0.0;
  }
  for (int j = 0; j < M.q; ++j) {
    const int L = nlev[j];
    std::vector<int> cnt((size_t) k * L, 0), tot(k, 0);
    for (int i = 0; i < M.n; ++i) {
      int z = M.Z(i, j);
      if (z != NA_INTEGER) { ++cnt[(size_t) cl[i] * L + z - 1]; ++tot[cl[i]]; }
    }
    double imp = 0.0; int all = 0;
    for (int g = 0; g < k; ++g) {
      int best = NA_INTEGER, bc = 0; double sq = 0.0;
      for (int l = 0; l < L; ++l) {
        int v = cnt[(size_t) g * L + l];
        if (v > bc) { best = l + 1; bc = v; }
        sq += (double) v * v;
      }
      pc[(size_t) g * M.q + j] = best;
      if (tot[g]) { imp += tot[g] - sq / tot[g]; all += tot[g]; }
    }
    within[M.p + j] = all ? imp / all : 0.0;
  }
}

// nstart Lloyd runs from k distinct random rows. Fixed weights: best start by objective. With adapt,
// each start adapts its weights and the best start minimises the dispersion criterion below. Adaptive weights are reset every iteration to base weight x [total dispersion / (pooled within
// dispersion + shrink x total dispersion)]^power; the criterion is the sum over variables of
// log((within + shrink x total) / total). Exact distance ties are broken at random; empty clusters
// take the farthest observations.
// [[Rcpp::export(name = ".kmm_fit_cpp")]]
List kmm_fit_cpp(NumericMatrix xn, IntegerMatrix xc, IntegerVector nlev, NumericVector w, int n, int k,
                 int nstart, int iter_max, double tol, bool adapt, double shrink, double power) {
  Mix M(xn, xc, n);
  const int p = M.p, q = M.q;
  std::vector<double> bwn(p, 1.0), bwc(w.begin(), w.end()), total(p + q), within(p + q);
  std::vector<double> tpn(p); std::vector<int> tpc(q);   // overall mean / mode, total dispersion
  { std::vector<int> one(n, 0); update(M, one, 1, nlev, tpn, tpc, total); }
  std::vector<double> pn((size_t) k * p), wn(p), wc(q), dmin(n);
  std::vector<int> pc((size_t) k * q), cl(n), ncl(n);
  auto reweight = [&]() {
    for (int j = 0; j < p; ++j) wn[j] = total[j] > 0 ? bwn[j] * std::pow(total[j] / (within[j] + shrink * total[j]), power) : 0.0;
    for (int j = 0; j < q; ++j) wc[j] = total[p + j] > 0 ? bwc[j] * std::pow(total[p + j] / (within[p + j] + shrink * total[p + j]), power) : 0.0;
    M.set_w(wn, wc);
  };
  auto criterion = [&]() {
    double c = 0.0;
    for (int j = 0; j < p + q; ++j) if (total[j] > 0) c += std::log((within[j] + shrink * total[j]) / total[j]);
    return c;
  };
  // Lloyd iterations from the prototypes in pn/pc; returns the objective, sets `it`
  auto lloyd = [&](bool ad, int& it) {
    std::fill(cl.begin(), cl.end(), -1);
    double old = R_PosInf, obj = R_PosInf;
    for (it = 1; it <= iter_max; ++it) {
      obj = 0.0;
      std::vector<int> size(k, 0);
      for (int i = 0; i < n; ++i) {
        double m = R_PosInf; int arg = 0, ties = 0;
        for (int g = 0; g < k; ++g) {
          double d = M.complete ? M.to_proto_fast(i, pn, pc, g, m) : M.to_proto(i, pn, pc, g);
          if (d < m) { m = d; arg = g; ties = 1; }
          else if (d == m && ++ties * unif_rand() < 1.0) arg = g;
        }
        if (!R_FINITE(m)) stop("At least one observation has no observed distance components.");
        ncl[i] = arg; dmin[i] = m; obj += m; ++size[arg];
      }
      std::vector<int> ord;
      for (int g = 0; g < k; ++g) if (size[g] == 0) {
        if (ord.empty()) {
          ord.resize(n); for (int i = 0; i < n; ++i) ord[i] = i;
          std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return dmin[a] > dmin[b]; });
        }
        int t = 0; while (size[ncl[ord[t]]] <= 1) ++t;
        --size[ncl[ord[t]]]; ncl[ord[t]] = g; size[g] = 1;
      }
      update(M, ncl, k, nlev, pn, pc, within);
      bool same = ncl == cl;
      cl = ncl;
      if (ad) {
        reweight();
        if (same) break;
      } else if (same || std::fabs(old - obj) < tol) break;
      old = obj;
    }
    if (it > iter_max) it = iter_max;
    return obj;
  };
  double best = R_PosInf, bobj = R_PosInf; int biter = 0;
  std::vector<double> bpn, fwn = bwn, fwc = bwc; std::vector<int> bpc, bcl;
  for (int s = 0; s < nstart; ++s) {
    M.set_w(bwn, bwc);
    std::vector<int> idx(n); for (int i = 0; i < n; ++i) idx[i] = i;
    for (int g = 0; g < k; ++g) {                         // partial Fisher-Yates: k distinct rows
      int r = std::min(g + (int) (unif_rand() * (n - g)), n - 1);
      std::swap(idx[g], idx[r]); set_proto_row(M, idx[g], pn, pc, g);
      // a seed row's missing values take the overall mean / mode, so every row can be compared with
      // every initial prototype (a row observing only variables missing in all seeds had no distance)
      for (int j = 0; j < p; ++j) if (ISNAN(pn[(size_t) g * p + j])) pn[(size_t) g * p + j] = tpn[j];
      for (int j = 0; j < q; ++j) if (pc[(size_t) g * q + j] == NA_INTEGER) pc[(size_t) g * q + j] = tpc[j];
    }
    int it; double obj = lloyd(adapt, it);
    double crit = adapt ? criterion() : obj;
    if (crit < best) { best = crit; bobj = obj; bcl = cl; bpn = pn; bpc = pc; biter = it; fwn = M.wn; fwc = M.wc; }
  }
  IntegerVector out(n); for (int i = 0; i < n; ++i) out[i] = bcl[i] + 1;
  NumericMatrix opn(k, p); IntegerMatrix opc(k, q);
  for (int g = 0; g < k; ++g) {
    for (int j = 0; j < p; ++j) opn(g, j) = bpn[(size_t) g * p + j];
    for (int j = 0; j < q; ++j) opc(g, j) = bpc[(size_t) g * q + j];
  }
  return List::create(_["cluster"] = out, _["objective"] = bobj, _["iterations"] = biter,
                      _["prototypes"] = List::create(_["num"] = opn, _["cat"] = opc),
                      _["weights"] = List::create(_["num"] = fwn, _["cat"] = fwc));
}

// Distances of each row to each prototype under per-variable weights: the distance the
// engine = "cpp" fit used, so prediction agrees with the fit.
// [[Rcpp::export(name = ".kmm_wdist_cpp")]]
NumericMatrix kmm_wdist_cpp(NumericMatrix xn, IntegerMatrix xc, NumericMatrix pn, IntegerMatrix pc, int n, int k,
                            NumericVector wn, NumericVector wc) {
  Mix M(xn, xc, n);
  M.set_w(std::vector<double>(wn.begin(), wn.end()), std::vector<double>(wc.begin(), wc.end()));
  std::vector<double> vpn((size_t) k * M.p); std::vector<int> vpc((size_t) k * M.q);
  for (int g = 0; g < k; ++g) {
    for (int j = 0; j < M.p; ++j) vpn[(size_t) g * M.p + j] = pn(g, j);
    for (int j = 0; j < M.q; ++j) vpc[(size_t) g * M.q + j] = pc(g, j);
  }
  NumericMatrix d(n, k);
  for (int i = 0; i < n; ++i) for (int g = 0; g < k; ++g) d(i, g) = M.to_proto(i, vpn, vpc, g);  // full distances
  return d;
}


// ---- Latent KMM (model = "latent") --------------------------------------------------------------
// EM / classification EM for the parsimonious mixed-data mixture of MIXMOD, model [pk, eps_j, lambda B]
// (Biernacki et al. 2006): numeric x_j | k ~ N(mu_kj, s2_j), variance common to clusters; categorical
// x_j | k equals the mode a_kj w.p. 1 - eps_j and any other level w.p. eps_j / (L_j - 1). Missing values
// (MAR) drop out of each observation's likelihood, the exact marginal likelihood under conditional
// independence; a row with nothing observed gets the mixing proportions.
struct Latent {
  const double* xn; const int* xc; int n, p, q, k; const int* nlev;
  std::vector<double> mu, s2, eps, pi; std::vector<int> a;
  Latent(const NumericMatrix& x, const IntegerMatrix& z, const IntegerVector& L, int n_, int k_)
    : xn(x.begin()), xc(z.begin()), n(n_), p(x.ncol()), q(z.ncol()), k(k_), nlev(L.begin()),
      mu((size_t) k_ * x.ncol()), s2(x.ncol()), eps(z.ncol()), pi(k_), a((size_t) k_ * z.ncol()) {}
  double X(int i, int j) const { return xn[i + (size_t) j * n]; }
  int Z(int i, int j) const { return xc[i + (size_t) j * n]; }
  // log pi_g + log f_g(x_i) for every i, g into lp (n x k, row-major)
  void logdens(std::vector<double>& lp) const {
    const double L2PI = std::log(2 * M_PI);
    std::vector<double> lgn(p), l1(q), l0(q);
    for (int j = 0; j < p; ++j) lgn[j] = -0.5 * (L2PI + std::log(s2[j]));
    for (int j = 0; j < q; ++j) { l1[j] = std::log1p(-eps[j]); l0[j] = nlev[j] > 1 ? std::log(eps[j] / (nlev[j] - 1)) : 0.0; }
    for (int i = 0; i < n; ++i) for (int g = 0; g < k; ++g) {
      double v = std::log(pi[g]);
      for (int j = 0; j < p; ++j) { double x = X(i, j); if (ISNAN(x)) continue;
        double d = x - mu[(size_t) g * p + j]; v += lgn[j] - 0.5 * d * d / s2[j]; }
      for (int j = 0; j < q; ++j) { int z = Z(i, j); if (z == NA_INTEGER) continue;
        v += z == a[(size_t) g * q + j] ? l1[j] : l0[j]; }
      lp[(size_t) i * k + g] = v;
    }
  }
};

// posteriors t (n x k, row-major) from log densities; returns the (classification) log-likelihood
static double estep(const std::vector<double>& lp, int n, int k, bool cem, std::vector<double>& t) {
  double ll = 0.0;
  for (int i = 0; i < n; ++i) {
    const double* v = lp.data() + (size_t) i * k;
    int arg = 0; for (int g = 1; g < k; ++g) if (v[g] > v[arg]) arg = g;
    if (cem) { for (int g = 0; g < k; ++g) t[(size_t) i * k + g] = g == arg; ll += v[arg]; continue; }
    double sm = 0.0; for (int g = 0; g < k; ++g) sm += std::exp(v[g] - v[arg]);
    for (int g = 0; g < k; ++g) t[(size_t) i * k + g] = std::exp(v[g] - v[arg]) / sm;
    ll += v[arg] + std::log(sm);
  }
  return ll;
}

// yj() from precomputed a = log(1 + |z|): exp() instead of pow()
static inline double yj_a(double z, double a, double l) {
  if (z >= 0) return std::fabs(l) < 1e-8 ? a : std::expm1(l * a) / l;
  return std::fabs(l - 2) < 1e-8 ? -a : -std::expm1((2 - l) * a) / (2 - l);
}
// profile log-likelihood of variable j at transform l given posteriors t: cluster means, common variance.
// lz = log(1 + |z|), y and the k-vectors are work buffers.
static double yj_profile(const double* z, const double* lz, int n, int k, const std::vector<double>& t, double l,
                         double sj, std::vector<double>& y, std::vector<double>& sw, std::vector<double>& sx) {
  std::fill(sw.begin(), sw.end(), 0.0); std::fill(sx.begin(), sx.end(), 0.0);
  int no = 0;
  for (int i = 0; i < n; ++i) { if (ISNAN(z[i])) continue; ++no; y[i] = yj_a(z[i], lz[i], l);
    const double* ti = t.data() + (size_t) i * k;
    for (int g = 0; g < k; ++g) { sw[g] += ti[g]; sx[g] += ti[g] * y[i]; } }
  for (int g = 0; g < k; ++g) sx[g] = sw[g] > 0 ? sx[g] / sw[g] : 0.0;
  double ss = 0.0;
  for (int i = 0; i < n; ++i) { if (ISNAN(z[i])) continue;
    const double* ti = t.data() + (size_t) i * k;
    for (int g = 0; g < k; ++g) { double d = y[i] - sx[g]; ss += ti[g] * d * d; } }
  return -0.5 * no * std::log(std::max(ss / no, 1e-12)) + (l - 1) * sj;
}
// generalised M-step for one transform: golden section on [l0 - 0.25, l0 + 0.25] within [-2, 4], keeping l0
// unless the search finds a higher profile (so the likelihood never decreases)
static double yj_update(const double* z, const double* lz, int n, int k, const std::vector<double>& t, double sj,
                        double l0) {
  std::vector<double> y(n), sw(k), sx(k);
  auto f = [&](double l) { return yj_profile(z, lz, n, k, t, l, sj, y, sw, sx); };
  const double r = (std::sqrt(5.0) - 1) / 2;
  double a = std::max(-2.0, l0 - 0.25), b = std::min(4.0, l0 + 0.25), c = b - r * (b - a), d = a + r * (b - a);
  double fc = f(c), fd = f(d);
  for (int it = 0; it < 20; ++it) {
    if (fc > fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
    else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
  }
  double m = (a + b) / 2;
  return f(m) > f(l0) ? m : l0;
}

// nstart runs from the rows in `init` (nstart x k, 0-based) as initial centres; numeric data standardised
// in R (initial variances 1). Stops when the relative change of the log-likelihood is below tol.
// [[Rcpp::export(name = ".kmm_latent_cpp")]]
List kmm_latent_cpp(NumericMatrix xn, IntegerMatrix xc, IntegerVector nlev, int n, int k, IntegerMatrix init,
                    bool cem, int max_iter, double tol, NumericVector lam0, bool transform) {
  // with transform, xn holds the standardised values z and the model is fitted to yj(z, lambda_j), lambda_j
  // re-estimated at every M-step (generalised EM); the log-likelihood includes the Jacobian
  Latent M(xn, xc, nlev, n, k);
  const int p = M.p, q = M.q;
  const double* zp = xn.begin();
  std::vector<double> ybuf(transform ? (size_t) n * p : 0), lzb(transform ? (size_t) n * p : 0),
                      lam(lam0.begin(), lam0.end()), sj(p, 0.0);
  auto retransform = [&]() {
    for (int j = 0; j < p; ++j) for (int i = 0; i < n; ++i) { size_t o = i + (size_t) j * n;
      ybuf[o] = ISNAN(zp[o]) ? NA_REAL : yj_a(zp[o], lzb[o], lam[j]); }
  };
  if (transform) {
    for (int j = 0; j < p; ++j) for (int i = 0; i < n; ++i) { size_t o = i + (size_t) j * n; double z = zp[o];
      if (ISNAN(z)) continue; lzb[o] = std::log1p(std::fabs(z)); sj[j] += (z >= 0 ? 1 : -1) * lzb[o]; }
    retransform(); M.xn = ybuf.data();
  }
  auto jacobian = [&]() { double s = 0.0; if (transform) for (int j = 0; j < p; ++j) s += (lam[j] - 1) * sj[j]; return s; };
  std::vector<double> cmean(p, 0.0); std::vector<int> nobs_n(p, 0), nobs_c(q, 0), cmode(q, 1);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) if (!ISNAN(M.X(i, j))) { cmean[j] += M.X(i, j); ++nobs_n[j]; }
    if (nobs_n[j]) cmean[j] /= nobs_n[j];
  }
  for (int j = 0; j < q; ++j) {
    std::vector<int> c(nlev[j], 0);
    for (int i = 0; i < n; ++i) if (M.Z(i, j) != NA_INTEGER) { ++c[M.Z(i, j) - 1]; ++nobs_c[j]; }
    cmode[j] = 1 + (int) (std::max_element(c.begin(), c.end()) - c.begin());
  }
  std::vector<double> lp((size_t) n * k), t((size_t) n * k);
  double best = R_NegInf; List out;
  for (int s = 0; s < init.nrow(); ++s) {
    if (transform && s > 0) { lam.assign(lam0.begin(), lam0.end()); retransform(); }
    for (int g = 0; g < k; ++g) {
      int r = init(s, g);
      for (int j = 0; j < p; ++j) M.mu[(size_t) g * p + j] = ISNAN(M.X(r, j)) ? cmean[j] : M.X(r, j);
      for (int j = 0; j < q; ++j) M.a[(size_t) g * q + j] = M.Z(r, j) == NA_INTEGER ? cmode[j] : M.Z(r, j);
      M.pi[g] = 1.0 / k;
    }
    std::fill(M.s2.begin(), M.s2.end(), 1.0);
    for (int j = 0; j < q; ++j) M.eps[j] = 0.5 * (nlev[j] - 1.0) / nlev[j];
    double ll = R_NegInf, old = R_NegInf; int it;
    for (it = 1; it <= max_iter; ++it) {
      M.logdens(lp);
      ll = estep(lp, n, k, cem, t) + jacobian();
      if (std::fabs(ll - old) < tol * std::fabs(ll)) break;
      old = ll;
      if (transform) {                                     // transform step, then the closed-form M-step
        for (int j = 0; j < p; ++j)
          lam[j] = yj_update(zp + (size_t) j * n, lzb.data() + (size_t) j * n, n, k, t, sj[j], lam[j]);
        retransform();
      }
      std::vector<double> nk(k, 0.0);                      // M-step, all closed form
      for (int i = 0; i < n; ++i) for (int g = 0; g < k; ++g) nk[g] += t[(size_t) i * k + g];
      for (int g = 0; g < k; ++g) M.pi[g] = std::max(nk[g] / n, 1e-12);
      for (int j = 0; j < p; ++j) {
        std::vector<double> sw(k, 0.0), sx(k, 0.0);
        for (int i = 0; i < n; ++i) { double x = M.X(i, j); if (ISNAN(x)) continue;
          for (int g = 0; g < k; ++g) { double w = t[(size_t) i * k + g]; sw[g] += w; sx[g] += w * x; } }
        for (int g = 0; g < k; ++g) if (sw[g] > 0) M.mu[(size_t) g * p + j] = sx[g] / sw[g];
        double ss = 0.0;
        for (int i = 0; i < n; ++i) { double x = M.X(i, j); if (ISNAN(x)) continue;
          for (int g = 0; g < k; ++g) { double d = x - M.mu[(size_t) g * p + j]; ss += t[(size_t) i * k + g] * d * d; } }
        M.s2[j] = std::max(nobs_n[j] ? ss / nobs_n[j] : 1.0, 1e-8);
      }
      for (int j = 0; j < q; ++j) {
        const int L = nlev[j];
        std::vector<double> c((size_t) k * L, 0.0);
        for (int i = 0; i < n; ++i) { int z = M.Z(i, j); if (z == NA_INTEGER) continue;
          for (int g = 0; g < k; ++g) c[(size_t) g * L + z - 1] += t[(size_t) i * k + g]; }
        double agree = 0.0;
        for (int g = 0; g < k; ++g) {
          int b = 0; for (int h = 1; h < L; ++h) if (c[(size_t) g * L + h] > c[(size_t) g * L + b]) b = h;
          M.a[(size_t) g * q + j] = b + 1; agree += c[(size_t) g * L + b];
        }
        double e = nobs_c[j] ? 1.0 - agree / nobs_c[j] : 0.5;
        M.eps[j] = L > 1 ? std::min(std::max(e, 1e-8), (L - 1.0) / L) : 0.5;
      }
    }
    if (it > max_iter) it = max_iter;
    if (ll > best) {
      best = ll;
      NumericMatrix T(n, k), MU(k, p); IntegerMatrix A(k, q);
      for (int i = 0; i < n; ++i) for (int g = 0; g < k; ++g) T(i, g) = t[(size_t) i * k + g];
      for (int g = 0; g < k; ++g) { for (int j = 0; j < p; ++j) MU(g, j) = M.mu[(size_t) g * p + j];
                                    for (int j = 0; j < q; ++j) A(g, j) = M.a[(size_t) g * q + j]; }
      out = List::create(_["posterior"] = T, _["pi"] = NumericVector(M.pi.begin(), M.pi.end()), _["mu"] = MU,
                         _["s2"] = NumericVector(M.s2.begin(), M.s2.end()), _["modes"] = A,
                         _["eps"] = NumericVector(M.eps.begin(), M.eps.end()), _["loglik"] = ll, _["iterations"] = it,
                         _["lambda"] = NumericVector(lam.begin(), lam.end()));
    }
  }
  return out;
}

// Posterior probabilities of new observations under fitted latent KMM parameters (standardised scale)
// [[Rcpp::export(name = ".kmm_latent_post_cpp")]]
NumericMatrix kmm_latent_post_cpp(NumericMatrix xn, IntegerMatrix xc, IntegerVector nlev, int n, NumericMatrix mu,
                                  NumericVector s2, IntegerMatrix modes, NumericVector eps, NumericVector pi) {
  const int k = pi.size();
  Latent M(xn, xc, nlev, n, k);
  for (int g = 0; g < k; ++g) { for (int j = 0; j < M.p; ++j) M.mu[(size_t) g * M.p + j] = mu(g, j);
                                for (int j = 0; j < M.q; ++j) M.a[(size_t) g * M.q + j] = modes(g, j); M.pi[g] = pi[g]; }
  M.s2.assign(s2.begin(), s2.end()); M.eps.assign(eps.begin(), eps.end());
  std::vector<double> lp((size_t) n * k), t((size_t) n * k);
  M.logdens(lp); estep(lp, n, k, false, t);
  NumericMatrix T(n, k);
  for (int i = 0; i < n; ++i) for (int g = 0; g < k; ++g) T(i, g) = t[(size_t) i * k + g];
  return T;
}
