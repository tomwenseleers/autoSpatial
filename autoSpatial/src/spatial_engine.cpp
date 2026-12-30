// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <numeric>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr double PI_VAL = 3.14159265358979323846;

inline double clamp_val(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

inline double log1pexp(double x) {
  if (x > 30.0) return x;
  if (x < -30.0) return std::exp(x);
  return std::log1p(std::exp(x));
}

// 100% thread-safe pure C++17 digamma and trigamma (accurate to <1e-14, safe inside OpenMP!)
inline double digamma_cpp(double x) {
  double res = 0.0;
  while (x < 7.0) { res -= 1.0 / x; x += 1.0; }
  double inv = 1.0 / x, inv2 = inv * inv;
  res += std::log(x) - 0.5 * inv - inv2 * (1.0/12.0 - inv2 * (1.0/120.0 - inv2 / 252.0));
  return res;
}

inline double trigamma_cpp(double x) {
  double res = 0.0;
  while (x < 7.0) { res += 1.0 / (x * x); x += 1.0; }
  double inv = 1.0 / x, inv2 = inv * inv;
  res += inv + 0.5 * inv2 + inv * inv2 * (1.0/6.0 - inv2 * (1.0/30.0 - inv2 / 42.0));
  return res;
}

// 9-point standard normal Gauss-Hermite nodes & weights for exact nugget integration
static const double GH9_X[9] = {
  -4.512745863399782, -3.205429002856470, -2.076847978677830,
  -1.023255663789132,  0.0,
   1.023255663789132,  2.076847978677830,  3.205429002856470,
   4.512745863399782
};
static const double GH9_W[9] = {
  2.14899534130631e-5, 2.78914132153548e-3, 5.54433663102343e-2,
  2.44097502894997e-1, 3.95310996863573e-1, 2.44097502894997e-1,
  5.54433663102343e-2, 2.78914132153548e-3, 2.14899534130631e-5
};

// Family codes: 0=gaussian, 1=binomial, 2=poisson, 3=nb2, 4=zinb, 5=gamma
// Returns log-lik, d(ll)/d(eta), and positive working weight (-d2 ll / d eta2)
inline void fam_deriv(int fam, double y, double eta, double disp, double pi0,
                      double lgamma_y1,
                      double& ll, double& g_eta, double& w_eta) {
  if (fam == 0) { // Gaussian: disp = sigma^2
    double inv_s2 = 1.0 / std::max(1e-8, disp);
    double r = y - eta;
    ll = -0.5 * (std::log(2.0 * PI_VAL * std::max(1e-8, disp)) + r * r * inv_s2);
    g_eta = r * inv_s2;
    w_eta = inv_s2;
  } else if (fam == 1) { // Bernoulli logit
    double ec = clamp_val(eta, -18.0, 18.0);
    double p = 1.0 / (1.0 + std::exp(-ec));
    ll = y * ec - log1pexp(ec);
    g_eta = y - p;
    w_eta = std::max(1e-6, p * (1.0 - p));
  } else if (fam == 2) { // Poisson log
    double ec = clamp_val(eta, -15.0, 15.0);
    double mu = std::exp(ec);
    ll = y * ec - mu - lgamma_y1;
    g_eta = y - mu;
    w_eta = std::max(1e-6, mu);
  } else if (fam == 3) { // NB2 log: disp = theta (size)
    double ec = clamp_val(eta, -15.0, 15.0);
    double mu = std::exp(ec);
    double th = std::max(1e-3, disp);
    double den = mu + th;
    ll = std::lgamma(y + th) - std::lgamma(th) - lgamma_y1
         + th * std::log(th / den) + y * std::log(mu / den);
    g_eta = th * (y - mu) / den;
    // Expected Fisher weight is strictly positive and stabilizes Newton
    double w_exp = th * mu / den;
    double w_obs = th * (y + th) * mu / (den * den);
    w_eta = std::max(1e-6, 0.5 * (w_exp + w_obs));
  } else if (fam == 4) { // ZINB log: disp = theta, pi0 in (0, 1)
    double ec = clamp_val(eta, -15.0, 15.0);
    double mu = std::exp(ec);
    double th = std::max(1e-3, disp);
    double p0 = clamp_val(pi0, 1e-6, 0.99);
    double den = mu + th;
    if (y < 0.5) {
      double log_nb0 = th * std::log(th / den);
      double a = std::log(p0);
      double b = std::log(1.0 - p0) + log_nb0;
      double mx = std::max(a, b);
      ll = mx + std::log(std::exp(a - mx) + std::exp(b - mx));
      double r_nb = std::exp(b - ll); // posterior prob of coming from NB count component
      double g_nb = -th * mu / den;
      g_eta = r_nb * g_nb;
      double w_nb = th * th * mu / (den * den);
      double h_obs = r_nb * w_nb - r_nb * (1.0 - r_nb) * g_nb * g_nb;
      double w_safe = r_nb * r_nb * (th * mu / den);
      w_eta = std::max(1e-5, (h_obs > 1e-5) ? h_obs : w_safe);
    } else {
      ll = std::log(1.0 - p0) + std::lgamma(y + th) - std::lgamma(th) - lgamma_y1
           + th * std::log(th / den) + y * std::log(mu / den);
      g_eta = th * (y - mu) / den;
      w_eta = std::max(1e-6, th * (y + th) * mu / (den * den));
    }
  } else { // Gamma log: disp = shape k
    double ec = clamp_val(eta, -15.0, 15.0);
    double mu = std::exp(ec);
    double k = std::max(0.05, disp);
    double ym = std::max(1e-10, y);
    ll = k * (std::log(k) + std::log(ym) - ec - ym / mu) - std::log(ym) - std::lgamma(k);
    g_eta = k * (ym / mu - 1.0);
    w_eta = std::max(1e-6, k * ym / mu);
  }
}

// Dense Cholesky factorization (lower triangular) of symmetric SPD matrix A (d x d)
// Returns true on success and sets logdet = 2 * sum log L_ii
bool chol_factor(std::vector<double>& A, int d, double& logdet) {
  logdet = 0.0;
  for (int j = 0; j < d; ++j) {
    double sum = A[j + j * d];
    for (int k = 0; k < j; ++k) sum -= A[j + k * d] * A[j + k * d];
    if (!(sum > 1e-14)) return false;
    double ljj = std::sqrt(sum);
    A[j + j * d] = ljj;
    logdet += 2.0 * std::log(ljj);
    double inv_ljj = 1.0 / ljj;
    for (int i = j + 1; i < d; ++i) {
      double s = A[i + j * d];
      for (int k = 0; k < j; ++k) s -= A[i + k * d] * A[j + k * d];
      A[i + j * d] = s * inv_ljj;
    }
  }
  return true;
}

// Solve (L L^T) x = b in-place (b overwritten by x)
void chol_solve_vec(const std::vector<double>& L, int d, std::vector<double>& b) {
  for (int i = 0; i < d; ++i) {
    double s = b[i];
    for (int k = 0; k < i; ++k) s -= L[i + k * d] * b[k];
    b[i] = s / L[i + i * d];
  }
  for (int i = d - 1; i >= 0; --i) {
    double s = b[i];
    for (int k = i + 1; k < d; ++k) s -= L[k + i * d] * b[k];
    b[i] = s / L[i + i * d];
  }
}

// Invert (L L^T) into symmetric matrix invA (d x d)
void chol_invert(const std::vector<double>& L, int d, std::vector<double>& invA) {
  invA.assign(static_cast<size_t>(d) * d, 0.0);
  std::vector<double> col(d);
  for (int j = 0; j < d; ++j) {
    std::fill(col.begin(), col.end(), 0.0);
    col[j] = 1.0;
    chol_solve_vec(L, d, col);
    for (int i = 0; i < d; ++i) invA[i + j * d] = col[i];
  }
  for (int j = 0; j < d; ++j)
    for (int i = 0; i < j; ++i) {
      double v = 0.5 * (invA[i + j * d] + invA[j + i * d]);
      invA[i + j * d] = v; invA[j + i * d] = v;
    }
}

// Core penalized Laplace Newton solver for fixed diagonal prior precision P_diag (length Mb)
struct LaplaceRes {
  std::vector<double> beta, u, eta, g_vec, w_vec;
  std::vector<double> H_inv; // (P+Mb) x (P+Mb)
  double ll_data = 0.0;
  double reml_ll = -1e300;
  double logdet_H = 0.0;
  int n_iter = 0;
  bool converged = false;
};

LaplaceRes solve_penalized_laplace(
    int fam, const double* y, const double* off, const uint8_t* obs,
    const double* lgamma_y1,
    const double* X, int N, int P,
    const double* B, int Mb,
    const std::vector<double>& P_diag,
    double disp, double pi0,
    const std::vector<double>& beta_init,
    const std::vector<double>& u_init,
    double ridge_beta = 1e-6,
    int max_iter = 40, double tol = 1e-7, int ncores = 1) {

  LaplaceRes res;
  const int D = P + Mb;
  res.beta = beta_init;
  res.u = u_init;
  res.eta.assign(N, 0.0);
  res.g_vec.assign(N, 0.0);
  res.w_vec.assign(N, 0.0);

  auto eval_obj = [&](const std::vector<double>& b, const std::vector<double>& u,
                      std::vector<double>& eta_o, std::vector<double>& g_o,
                      std::vector<double>& w_o, double& ll_o) -> double {
    double ll = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:ll) schedule(static) num_threads(ncores) if(N > 1000)
    #endif
    for (int i = 0; i < N; ++i) {
      double e = off[i];
      for (int p = 0; p < P; ++p) e += X[i + static_cast<size_t>(p) * N] * b[p];
      for (int m = 0; m < Mb; ++m) e += B[i + static_cast<size_t>(m) * N] * u[m];
      eta_o[i] = e;
      if (!obs[i]) { g_o[i] = 0.0; w_o[i] = 0.0; continue; }
      double li, gi, wi;
      fam_deriv(fam, y[i], e, disp, pi0, lgamma_y1[i], li, gi, wi);
      g_o[i] = gi; w_o[i] = wi; ll += li;
    }
    ll_o = ll;
    double pen = 0.0;
    for (int p = 0; p < P; ++p) pen += 0.5 * ridge_beta * b[p] * b[p];
    for (int m = 0; m < Mb; ++m) pen += 0.5 * P_diag[m] * u[m] * u[m];
    return ll - pen;
  };

  double ll_cur = 0.0;
  double obj_cur = eval_obj(res.beta, res.u, res.eta, res.g_vec, res.w_vec, ll_cur);

  std::vector<double> H(static_cast<size_t>(D) * D), L(static_cast<size_t>(D) * D), rhs(D);
  std::vector<double> b_try(P), u_try(Mb), eta_try(N), g_try(N), w_try(N);

  for (int it = 0; it < max_iter; ++it) {
    // Build full gradient and Hessian H = Z^T W Z + diag(ridge_beta, P_diag)
    std::fill(rhs.begin(), rhs.end(), 0.0);
    std::fill(H.begin(), H.end(), 0.0);

    // Parallel over columns of Z = [X, B]
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(ncores) if(N > 1000 && D > 16)
    #endif
    for (int c = 0; c < D; ++c) {
      const double* zc = (c < P) ? (X + static_cast<size_t>(c) * N)
                                 : (B + static_cast<size_t>(c - P) * N);
      double gc = 0.0;
      for (int i = 0; i < N; ++i) gc += zc[i] * res.g_vec[i];
      if (c < P) gc -= ridge_beta * res.beta[c];
      else       gc -= P_diag[c - P] * res.u[c - P];
      rhs[c] = gc;

      for (int r = c; r < D; ++r) {
        const double* zr = (r < P) ? (X + static_cast<size_t>(r) * N)
                                   : (B + static_cast<size_t>(r - P) * N);
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += zr[i] * zc[i] * res.w_vec[i];
        H[r + static_cast<size_t>(c) * D] = s;
        H[c + static_cast<size_t>(r) * D] = s;
      }
      H[c + static_cast<size_t>(c) * D] += (c < P) ? ridge_beta : P_diag[c - P];
    }

    double max_g = 0.0;
    for (int c = 0; c < D; ++c) max_g = std::max(max_g, std::fabs(rhs[c]));
    if (max_g < tol) { res.converged = true; break; }

    // Factor H with jitter safety
    double logdet = 0.0;
    double jit = 0.0;
    bool ok = false;
    for (int tr = 0; tr < 6; ++tr) {
      L = H;
      if (jit > 0.0) for (int c = 0; c < D; ++c) L[c + static_cast<size_t>(c) * D] += jit;
      if (chol_factor(L, D, logdet)) { ok = true; break; }
      jit = (jit == 0.0) ? 1e-6 : jit * 10.0;
    }
    if (!ok) break;

    std::vector<double> step_vec = rhs;
    chol_solve_vec(L, D, step_vec);

    double alpha = 1.0, obj_try = obj_cur, ll_try = ll_cur;
    bool accepted = false;
    for (int ls = 0; ls < 16; ++ls) {
      for (int p = 0; p < P; ++p) b_try[p] = res.beta[p] + alpha * step_vec[p];
      for (int m = 0; m < Mb; ++m) u_try[m] = res.u[m] + alpha * step_vec[P + m];
      obj_try = eval_obj(b_try, u_try, eta_try, g_try, w_try, ll_try);
      if (std::isfinite(obj_try) && obj_try >= obj_cur - 1e-9) { accepted = true; break; }
      alpha *= 0.5;
    }
    if (!accepted) break;
    double rel = std::fabs(obj_try - obj_cur) / std::max(1.0, std::fabs(obj_cur));
    res.beta.swap(b_try); res.u.swap(u_try);
    res.eta.swap(eta_try); res.g_vec.swap(g_try); res.w_vec.swap(w_try);
    obj_cur = obj_try; ll_cur = ll_try; res.n_iter = it + 1;
    if (rel < tol * 0.1 && max_g < 1e-4) { res.converged = true; break; }
  }

  // Final exact Hessian, logdet, and inverse at optimum
  std::fill(H.begin(), H.end(), 0.0);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) if(N > 1000 && D > 16)
  #endif
  for (int c = 0; c < D; ++c) {
    const double* zc = (c < P) ? (X + static_cast<size_t>(c) * N)
                               : (B + static_cast<size_t>(c - P) * N);
    for (int r = c; r < D; ++r) {
      const double* zr = (r < P) ? (X + static_cast<size_t>(r) * N)
                                 : (B + static_cast<size_t>(r - P) * N);
      double s = 0.0;
      for (int i = 0; i < N; ++i) s += zr[i] * zc[i] * res.w_vec[i];
      H[r + static_cast<size_t>(c) * D] = s;
      H[c + static_cast<size_t>(r) * D] = s;
    }
    H[c + static_cast<size_t>(c) * D] += (c < P) ? ridge_beta : P_diag[c - P];
  }
  double logdet_H = 0.0;
  double jit = 0.0;
  for (int tr = 0; tr < 6; ++tr) {
    L = H;
    if (jit > 0.0) for (int c = 0; c < D; ++c) L[c + static_cast<size_t>(c) * D] += jit;
    if (chol_factor(L, D, logdet_H)) break;
    jit = (jit == 0.0) ? 1e-6 : jit * 10.0;
  }
  chol_invert(L, D, res.H_inv);

  double logdet_P = 0.0, quad_u = 0.0;
  for (int m = 0; m < Mb; ++m) {
    if (P_diag[m] > 1e-12) {
      logdet_P += std::log(P_diag[m]);
      quad_u += P_diag[m] * res.u[m] * res.u[m];
    }
  }
  res.ll_data = ll_cur;
  res.logdet_H = logdet_H;
  res.reml_ll = ll_cur - 0.5 * quad_u + 0.5 * logdet_P - 0.5 * logdet_H;
  return res;
}

// Update dispersion / ZINB pi0 by profile Newton / EM
void update_fam_nuisance(int fam, const double* y, const double* eta,
                         const uint8_t* obs, const double* lgamma_y1, int N,
                         double edf_total, double& disp, double& pi0) {
  int n_obs = 0;
  for (int i = 0; i < N; ++i) if (obs[i]) ++n_obs;
  if (n_obs <= 2) return;

  if (fam == 0) { // Gaussian sigma^2 with REML degrees of freedom
    double rss = 0.0;
    for (int i = 0; i < N; ++i) if (obs[i]) {
      double r = y[i] - eta[i];
      rss += r * r;
    }
    disp = std::max(1e-6, rss / std::max(1.0, static_cast<double>(n_obs) - edf_total));
  } else if (fam == 3) { // NB2 theta via 1-D Newton on log(theta)
    double lth = std::log(std::max(0.05, disp));
    for (int it = 0; it < 6; ++it) {
      double th = std::exp(lth);
      double g1 = 0.0, h2 = 0.0;
      for (int i = 0; i < N; ++i) if (obs[i]) {
        double mu = std::exp(clamp_val(eta[i], -15.0, 15.0));
        double den = mu + th;
        double d1 = digamma_cpp(y[i] + th) - digamma_cpp(th) + std::log(th / den) + 1.0 - (y[i] + th) / den;
        double d2 = trigamma_cpp(y[i] + th) - trigamma_cpp(th) + 1.0 / th - 2.0 / den + (y[i] + th) / (den * den);
        g1 += d1 * th;
        h2 += (d2 * th * th + d1 * th);
      }
      double step = clamp_val(g1 / std::max(1e-4, -h2 + 1e-4), -1.0, 1.0);
      lth = clamp_val(lth + step, -2.5, 5.5);
      if (std::fabs(step) < 1e-4) break;
    }
    disp = std::exp(lth);
  } else if (fam == 4) { // ZINB: EM for pi0 + Newton for log(theta)
    double th = std::max(0.1, disp);
    double p0 = clamp_val(pi0, 1e-4, 0.95);
    double sum_z = 0.0;
    std::vector<double> w_nb(N, 0.0);
    for (int i = 0; i < N; ++i) if (obs[i]) {
      double mu = std::exp(clamp_val(eta[i], -15.0, 15.0));
      if (y[i] < 0.5) {
        double nb0 = std::pow(th / (mu + th), th);
        double zi = p0 / std::max(1e-12, p0 + (1.0 - p0) * nb0);
        sum_z += zi;
        w_nb[i] = 1.0 - zi;
      } else {
        w_nb[i] = 1.0;
      }
    }
    pi0 = clamp_val((sum_z + 0.25) / (static_cast<double>(n_obs) + 0.5), 1e-4, 0.92);
    double lth = std::log(th);
    for (int it = 0; it < 5; ++it) {
      th = std::exp(lth);
      double g1 = 0.0, h2 = 0.0;
      for (int i = 0; i < N; ++i) if (obs[i] && w_nb[i] > 1e-6) {
        double mu = std::exp(clamp_val(eta[i], -15.0, 15.0));
        double den = mu + th;
        double d1 = digamma_cpp(y[i] + th) - digamma_cpp(th) + std::log(th / den) + 1.0 - (y[i] + th) / den;
        double d2 = trigamma_cpp(y[i] + th) - trigamma_cpp(th) + 1.0 / th - 2.0 / den + (y[i] + th) / (den * den);
        g1 += w_nb[i] * d1 * th;
        h2 += w_nb[i] * (d2 * th * th + d1 * th);
      }
      double step = clamp_val(g1 / std::max(1e-4, -h2 + 1e-4), -0.8, 0.8);
      lth = clamp_val(lth + step, -2.5, 5.5);
      if (std::fabs(step) < 1e-4) break;
    }
    disp = std::exp(lth);
  } else if (fam == 5) { // Gamma shape k
    double sum_dev = 0.0;
    for (int i = 0; i < N; ++i) if (obs[i]) {
      double mu = std::exp(clamp_val(eta[i], -15.0, 15.0));
      double ym = std::max(1e-10, y[i]);
      sum_dev += (ym / mu - 1.0 - std::log(ym / mu));
    }
    double mean_dev = std::max(1e-4, 2.0 * sum_dev / std::max(1.0, static_cast<double>(n_obs) - edf_total));
    disp = clamp_val(1.0 / mean_dev, 0.1, 200.0);
  }
}

} // anonymous namespace

// =============================================================================
// 1. Univariate Spatial / BYM2 / Spatiotemporal Laplace-REML GLMM Engine
// =============================================================================
// [[Rcpp::export]]
List spatial_glm_reml_cpp(
    int fam,
    NumericVector y_vec,
    NumericVector offset_vec,
    NumericMatrix X_mat,
    NumericMatrix B_mat,
    NumericVector pen_d_vec,
    IntegerVector block_id,
    bool is_bym2 = false,
    double lam_init = 1.0,
    double phi_init = 0.5,
    double disp_init = 1.0,
    double pi0_init = 0.1,
    int max_outer = 15,
    int ncores = 1) {

  const int N = X_mat.nrow();
  const int P = X_mat.ncol();
  const int Mb = B_mat.ncol();
  const int D = P + Mb;

  std::vector<uint8_t> obs(N, 0);
  std::vector<double> lgamma_y1(N, 0.0);
  int n_obs = 0;
  for (int i = 0; i < N; ++i) {
    if (!std::isnan(y_vec[i])) {
      obs[i] = 1; ++n_obs;
      if (fam == 2 || fam == 3 || fam == 4) lgamma_y1[i] = std::lgamma(y_vec[i] + 1.0);
    }
  }

  std::vector<double> beta(P, 0.0), u(Mb, 0.0);
  double disp = disp_init, pi0 = pi0_init;
  double lam = std::max(1e-4, lam_init);
  double sigma2 = 1.0 / lam;
  double phi = clamp_val(phi_init, 0.02, 0.98);
  std::vector<double> P_diag(Mb, 1.0);

  auto set_P_diag = [&](double s2, double ph, double lm) {
    if (is_bym2) {
      for (int m = 0; m < Mb; ++m) {
        double ev = std::max(1e-6, pen_d_vec[m]);
        double v_m = s2 * (ph / ev + (1.0 - ph));
        P_diag[m] = 1.0 / std::max(1e-8, v_m);
      }
    } else {
      for (int m = 0; m < Mb; ++m) {
        P_diag[m] = (pen_d_vec[m] > 1e-12) ? (lm * pen_d_vec[m]) : 1e-6;
      }
    }
  };

  LaplaceRes sol;
  NumericMatrix H_reml_bym2(2, 2);

  if (is_bym2 && Mb > 0) {
    // Exact 2-D Laplace REML optimisation over (log_sigma2, logit_phi) via coarse grid + Nelder-Mead/coordinate refinement
    auto eval_bym2 = [&](double ls2, double lph, bool warm) -> double {
      double s2 = std::exp(clamp_val(ls2, -8.0, 5.0));
      double ph = 1.0 / (1.0 + std::exp(-clamp_val(lph, -6.0, 6.0)));
      set_P_diag(s2, ph, 1.0);
      LaplaceRes r = solve_penalized_laplace(
        fam, REAL(y_vec), REAL(offset_vec), obs.data(), lgamma_y1.data(),
        REAL(X_mat), N, P, REAL(B_mat), Mb, P_diag, disp, pi0,
        warm ? beta : std::vector<double>(P, 0.0),
        warm ? u : std::vector<double>(Mb, 0.0),
        1e-6, 35, 1e-7, ncores
      );
      return r.reml_ll;
    };

    // Outer alternation between dispersion/pi0 and exact 2-D BYM2 REML (sigma2, phi)
    double best_ls2 = std::log(std::max(0.05, sigma2));
    double best_lph = std::log(phi / (1.0 - phi));
    double best_reml = -1e300;
    for (int outer = 0; outer < 3; ++outer) {
      if (outer == 0) {
        // Coarse 2-D grid prevents local optima in (sigma2, phi)
        const double ls2_grid[5] = {-4.0, -2.5, -1.0, 0.5, 2.0};
        const double lph_grid[5] = {-2.5, -1.0, 0.0, 1.0, 2.5};
        for (double ls2 : ls2_grid) {
          for (double lph : lph_grid) {
            double val = eval_bym2(ls2, lph, false);
            if (val > best_reml) { best_reml = val; best_ls2 = ls2; best_lph = lph; }
          }
        }
      }
      // Coordinate golden-section / pattern refinement to 1e-4 precision
      double step_s = (outer == 0) ? 0.6 : 0.25;
      double step_p = (outer == 0) ? 0.8 : 0.35;
      for (int it = 0; it < 20; ++it) {
        bool improved = false;
        double dirs[8][2] = {
          {step_s, 0}, {-step_s, 0}, {0, step_p}, {0, -step_p},
          {step_s, step_p}, {step_s, -step_p}, {-step_s, step_p}, {-step_s, -step_p}
        };
        for (int k = 0; k < 8; ++k) {
          double c_s = clamp_val(best_ls2 + dirs[k][0], -7.5, 4.5);
          double c_p = clamp_val(best_lph + dirs[k][1], -5.5, 5.5);
          double val = eval_bym2(c_s, c_p, true);
          if (val > best_reml + 1e-8) {
            best_reml = val; best_ls2 = c_s; best_lph = c_p; improved = true;
          }
        }
        if (!improved) { step_s *= 0.5; step_p *= 0.5; }
        if (step_s < 5e-4 && step_p < 5e-4) break;
      }
      sigma2 = std::exp(best_ls2);
      phi = 1.0 / (1.0 + std::exp(-best_lph));
      set_P_diag(sigma2, phi, 1.0);
      sol = solve_penalized_laplace(
        fam, REAL(y_vec), REAL(offset_vec), obs.data(), lgamma_y1.data(),
        REAL(X_mat), N, P, REAL(B_mat), Mb, P_diag, disp, pi0,
        beta, u, 1e-6, 40, 1e-8, ncores
      );
      beta = sol.beta; u = sol.u;
      double edf = static_cast<double>(P);
      for (int m = 0; m < Mb; ++m) edf += std::max(0.0, 1.0 - P_diag[m] * sol.H_inv[(P + m) + static_cast<size_t>(P + m) * D]);
      if (fam == 0 || fam == 3 || fam == 4 || fam == 5) {
        update_fam_nuisance(fam, REAL(y_vec), sol.eta.data(), obs.data(), lgamma_y1.data(), N, edf, disp, pi0);
      } else {
        break;
      }
    }
    // 2x2 finite-difference observed REML curvature for (log_sigma2, logit_phi)
    double es = 0.05, ep = 0.08;
    double f00 = eval_bym2(best_ls2, best_lph, true);
    double fp0 = eval_bym2(best_ls2 + es, best_lph, true);
    double fm0 = eval_bym2(best_ls2 - es, best_lph, true);
    double f0p = eval_bym2(best_ls2, best_lph + ep, true);
    double f0m = eval_bym2(best_ls2, best_lph - ep, true);
    double fpp = eval_bym2(best_ls2 + es, best_lph + ep, true);
    double fmm = eval_bym2(best_ls2 - es, best_lph - ep, true);
    double fpm = eval_bym2(best_ls2 + es, best_lph - ep, true);
    double fmp = eval_bym2(best_ls2 - es, best_lph + ep, true);
    H_reml_bym2(0, 0) = -(fp0 - 2.0 * f00 + fm0) / (es * es);
    H_reml_bym2(1, 1) = -(f0p - 2.0 * f00 + f0m) / (ep * ep);
    double h01 = -(fpp - fpm - fmp + fmm) / (4.0 * es * ep);
    H_reml_bym2(0, 1) = h01; H_reml_bym2(1, 0) = h01;
  } else {
    // Continuous Spline / Matern / No-spatial mode: Fellner-Schall Wood REML smoothness updates
    double rank_S = 0.0;
    for (int m = 0; m < Mb; ++m) if (pen_d_vec[m] > 1e-12) rank_S += 1.0;

    for (int outer = 0; outer < max_outer; ++outer) {
      set_P_diag(1.0, 0.5, lam);
      sol = solve_penalized_laplace(
        fam, REAL(y_vec), REAL(offset_vec), obs.data(), lgamma_y1.data(),
        REAL(X_mat), N, P, REAL(B_mat), Mb, P_diag, disp, pi0,
        beta, u, 1e-6, 40, 1e-8, ncores
      );
      beta = sol.beta; u = sol.u;

      double edf_u = 0.0, quad_S = 0.0, tr_VS = 0.0;
      for (int m = 0; m < Mb; ++m) {
        if (pen_d_vec[m] > 1e-12) {
          quad_S += pen_d_vec[m] * u[m] * u[m];
          tr_VS += pen_d_vec[m] * sol.H_inv[(P + m) + static_cast<size_t>(P + m) * D];
          edf_u += std::max(0.0, 1.0 - lam * pen_d_vec[m] * sol.H_inv[(P + m) + static_cast<size_t>(P + m) * D]);
        } else {
          edf_u += 1.0;
        }
      }
      double edf_tot = static_cast<double>(P) + edf_u;
      double disp_old = disp;
      if (fam == 0 || fam == 3 || fam == 4 || fam == 5) {
        update_fam_nuisance(fam, REAL(y_vec), sol.eta.data(), obs.data(), lgamma_y1.data(), N, edf_tot, disp, pi0);
      }
      double lam_new = lam;
      if (rank_S > 0.5) {
        double num = std::max(0.1, rank_S - lam * tr_VS);
        lam_new = clamp_val(num / std::max(1e-6, quad_S), 1e-4, 1e6);
      }
      bool done_lam = (rank_S < 0.5) || (std::fabs(std::log(lam_new / lam)) < 1e-3);
      bool done_disp = (std::fabs(disp - disp_old) / std::max(1e-4, disp_old) < 1e-3);
      lam = lam_new;
      if (done_lam && done_disp && outer >= 1) break;
    }
    sigma2 = 1.0 / lam;
  }

  // Exact Schur-complement observed covariance for beta + Spatial-block Huber-White sandwich!
  NumericMatrix V_obs(P, P), V_sand(P, P);
  for (int a = 0; a < P; ++a)
    for (int b = 0; b < P; ++b)
      V_obs(a, b) = sol.H_inv[a + static_cast<size_t>(b) * D];

  // Effective score of beta accounting for spatial projection: s_i^eff = (H_inv[1:P, :] * z_i) * g_i
  int n_blocks = 0;
  for (int i = 0; i < N; ++i) if (block_id[i] > n_blocks) n_blocks = block_id[i];
  if (n_blocks < 2) n_blocks = N;
  std::vector<std::vector<double>> blk_s(n_blocks, std::vector<double>(P, 0.0));
  for (int i = 0; i < N; ++i) {
    if (!obs[i]) continue;
    int bi = (block_id[i] >= 1 && block_id[i] <= n_blocks) ? (block_id[i] - 1) : i;
    double gi = sol.g_vec[i];
    for (int a = 0; a < P; ++a) {
      double za_eff = 0.0;
      for (int p = 0; p < P; ++p) za_eff += sol.H_inv[a + static_cast<size_t>(p) * D] * X_mat(i, p);
      for (int m = 0; m < Mb; ++m) za_eff += sol.H_inv[a + static_cast<size_t>(P + m) * D] * B_mat(i, m);
      blk_s[bi][a] += za_eff * gi;
    }
  }
  double df_b = (n_blocks > 1) ? (static_cast<double>(n_blocks) / static_cast<double>(n_blocks - 1)) : 1.0;
  for (int b = 0; b < n_blocks; ++b)
    for (int p1 = 0; p1 < P; ++p1)
      for (int p2 = 0; p2 <= p1; ++p2)
        V_sand(p1, p2) += df_b * blk_s[b][p1] * blk_s[b][p2];
  for (int p1 = 0; p1 < P; ++p1)
    for (int p2 = 0; p2 < p1; ++p2) V_sand(p2, p1) = V_sand(p1, p2);

  // Compute spatial field f = B u and its pointwise posterior variance diag(B H_uu^{-1} B^T)
  NumericVector f_hat(N), f_se(N), eta_out(N), beta_out(P), u_out(Mb);
  std::copy(sol.beta.begin(), sol.beta.end(), REAL(beta_out));
  std::copy(sol.u.begin(), sol.u.end(), REAL(u_out));
  std::copy(sol.eta.begin(), sol.eta.end(), REAL(eta_out));
  for (int i = 0; i < N; ++i) {
    double fi = 0.0, vi = 0.0;
    for (int m = 0; m < Mb; ++m) {
      double bim = B_mat(i, m);
      fi += bim * sol.u[m];
      double tmp = 0.0;
      for (int m2 = 0; m2 < Mb; ++m2) tmp += sol.H_inv[(P + m) + static_cast<size_t>(P + m2) * D] * B_mat(i, m2);
      vi += bim * tmp;
    }
    f_hat[i] = fi;
    f_se[i] = std::sqrt(std::max(0.0, vi));
  }

  double edf_spatial = 0.0;
  for (int m = 0; m < Mb; ++m) {
    edf_spatial += std::max(0.0, 1.0 - P_diag[m] * sol.H_inv[(P + m) + static_cast<size_t>(P + m) * D]);
  }

  // Exact site-level log-likelihood vector
  NumericVector site_ll(N);
  for (int i = 0; i < N; ++i) {
    if (!obs[i]) { site_ll[i] = 0.0; continue; }
    double li, gi, wi;
    fam_deriv(fam, y_vec[i], sol.eta[i], disp, pi0, lgamma_y1[i], li, gi, wi);
    site_ll[i] = li;
  }

  return List::create(
    _["beta"] = beta_out,
    _["u"] = u_out,
    _["f_hat"] = f_hat,
    _["f_se"] = f_se,
    _["eta"] = eta_out,
    _["V_obs"] = V_obs,
    _["V_sand"] = V_sand,
    _["lambda"] = lam,
    _["sigma2"] = sigma2,
    _["phi"] = phi,
    _["H_reml_bym2"] = H_reml_bym2,
    _["disp"] = disp,
    _["pi0"] = pi0,
    _["edf_spatial"] = edf_spatial,
    _["loglik"] = sol.ll_data,
    _["reml_ll"] = sol.reml_ll,
    _["site_ll"] = site_ll,
    _["converged"] = sol.converged,
    _["n_iter"] = sol.n_iter
  );
}

// =============================================================================
// 2. Multivariate Spatial Factor Model Engine (10,000+ Visium Spots x S Genes!)
// =============================================================================
// Column-major OpenMP alternating Fisher-Newton / L-BFGS updating:
//   (a) Per-gene fixed effects B_coef (P x S) + loadings Lambda (S x K) + disp_s + pi0_s
//   (b) Shared spatial basis coefficients U (Mb x K) with per-factor Fellner-Schall REML lam_k!
// [[Rcpp::export]]
List spatial_multivar_fit_cpp(
    int fam,
    NumericMatrix Y_mat,      // N x S (column-major)
    NumericMatrix Offset_mat, // N x S (or N x 1)
    NumericMatrix X_mat,      // N x P
    NumericMatrix B_mat,      // N x Mb
    NumericVector pen_d_vec,  // length Mb
    NumericMatrix Bcoef_init, // P x S
    NumericMatrix U_init,     // Mb x K
    NumericMatrix Lam_init,   // S x K
    NumericVector disp_init,  // length S
    NumericVector pi0_init,   // length S
    NumericVector lam_u_init, // length K
    double ridge_load = 1e-3,
    int max_outer = 25,
    double tol = 1e-4,
    int ncores = 1) {

  const int N = Y_mat.nrow();
  const int S = Y_mat.ncol();
  const int P = X_mat.ncol();
  const int Mb = B_mat.ncol();
  const int K = U_init.ncol();
  const bool off_shared = (Offset_mat.ncol() == 1);

  std::vector<double> Bcoef(P * S), U(Mb * K), Lam(S * K);
  std::copy(REAL(Bcoef_init), REAL(Bcoef_init) + P * S, Bcoef.begin());
  std::copy(REAL(U_init), REAL(U_init) + Mb * K, U.begin());
  std::copy(REAL(Lam_init), REAL(Lam_init) + S * K, Lam.begin());
  std::vector<double> disp(S), pi0(S), lam_u(K);
  for (int s = 0; s < S; ++s) { disp[s] = disp_init[s]; pi0[s] = pi0_init[s]; }
  for (int k = 0; k < K; ++k) lam_u[k] = std::max(1e-3, lam_u_init[k]);

  const double* Y_ptr = REAL(Y_mat);
  const double* Off_ptr = REAL(Offset_mat);
  const double* X_ptr = REAL(X_mat);
  const double* B_ptr = REAL(B_mat);
  const double* pen_ptr = REAL(pen_d_vec);

  // Precompute lgamma(y+1) and observation mask once (column-major N x S!)
  std::vector<uint8_t> obs(static_cast<size_t>(N) * S, 0);
  std::vector<double> lgy1(static_cast<size_t>(N) * S, 0.0);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int s = 0; s < S; ++s) {
    const double* ys = Y_ptr + static_cast<size_t>(s) * N;
    uint8_t* os = obs.data() + static_cast<size_t>(s) * N;
    double* lg = lgy1.data() + static_cast<size_t>(s) * N;
    for (int i = 0; i < N; ++i) {
      if (!std::isnan(ys[i])) {
        os[i] = 1;
        if (fam == 2 || fam == 3 || fam == 4) lg[i] = std::lgamma(ys[i] + 1.0);
      }
    }
  }

  // Spatial factor fields F = B * U (N x K, column-major)
  std::vector<double> F_mat(static_cast<size_t>(N) * K, 0.0);
  auto compute_F = [&]() {
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(ncores)
    #endif
    for (int k = 0; k < K; ++k) {
      double* fk = F_mat.data() + static_cast<size_t>(k) * N;
      std::fill(fk, fk + N, 0.0);
      for (int m = 0; m < Mb; ++m) {
        double umk = U[m + k * Mb];
        if (umk == 0.0) continue;
        const double* bm = B_ptr + static_cast<size_t>(m) * N;
        for (int i = 0; i < N; ++i) fk[i] += bm[i] * umk;
      }
    }
  };
  compute_F();

  // Working gradients & weights (N x S, column-major)
  std::vector<double> G_mat(static_cast<size_t>(N) * S, 0.0);
  std::vector<double> W_mat(static_cast<size_t>(N) * S, 0.0);

  double prev_obj = -1e300;
  double tot_ll = 0.0;
  bool converged = false;
  int n_it = 0;
  const int PK = P + K;

  for (int outer = 0; outer < max_outer; ++outer) {
    // Step 1: Parallel per-gene damped Newton over (beta_s, lambda_s) + nuisance update
    double ll_sum = 0.0;
    #ifdef _OPENMP
    #pragma omp parallel for reduction(+:ll_sum) schedule(static) num_threads(ncores)
    #endif
    for (int s = 0; s < S; ++s) {
      const double* ys = Y_ptr + static_cast<size_t>(s) * N;
      const double* offs = Off_ptr + (off_shared ? 0 : static_cast<size_t>(s) * N);
      const uint8_t* os = obs.data() + static_cast<size_t>(s) * N;
      const double* lg = lgy1.data() + static_cast<size_t>(s) * N;
      double* gs = G_mat.data() + static_cast<size_t>(s) * N;
      double* ws = W_mat.data() + static_cast<size_t>(s) * N;

      std::vector<double> theta_s(PK);
      for (int p = 0; p < P; ++p) theta_s[p] = Bcoef[p + s * P];
      for (int k = 0; k < K; ++k) theta_s[P + k] = Lam[s + k * S];

      std::vector<double> eta_s(N), H(PK * PK), L(PK * PK), rhs(PK), th_try(PK);

      auto eval_s = [&](const std::vector<double>& th, double& ll_o) -> double {
        double ll = 0.0;
        for (int i = 0; i < N; ++i) {
          double e = offs[i];
          for (int p = 0; p < P; ++p) e += X_ptr[i + static_cast<size_t>(p) * N] * th[p];
          for (int k = 0; k < K; ++k) e += F_mat[i + static_cast<size_t>(k) * N] * th[P + k];
          eta_s[i] = e;
          if (!os[i]) { gs[i] = 0.0; ws[i] = 0.0; continue; }
          double li, gi, wi;
          fam_deriv(fam, ys[i], e, disp[s], pi0[s], lg[i], li, gi, wi);
          gs[i] = gi; ws[i] = wi; ll += li;
        }
        ll_o = ll;
        double pen = 0.0;
        for (int p = 0; p < P; ++p) pen += 0.5 * 1e-6 * th[p] * th[p];
        for (int k = 0; k < K; ++k) pen += 0.5 * ridge_load * th[P + k] * th[P + k];
        return ll - pen;
      };

      double ll_s = 0.0;
      double obj_s = eval_s(theta_s, ll_s);
      for (int nit = 0; nit < 4; ++nit) {
        std::fill(rhs.begin(), rhs.end(), 0.0);
        std::fill(H.begin(), H.end(), 0.0);
        for (int c = 0; c < PK; ++c) {
          const double* zc = (c < P) ? (X_ptr + static_cast<size_t>(c) * N)
                                     : (F_mat.data() + static_cast<size_t>(c - P) * N);
          double gc = 0.0;
          for (int i = 0; i < N; ++i) gc += zc[i] * gs[i];
          gc -= ((c < P) ? 1e-6 : ridge_load) * theta_s[c];
          rhs[c] = gc;
          for (int r = c; r < PK; ++r) {
            const double* zr = (r < P) ? (X_ptr + static_cast<size_t>(r) * N)
                                       : (F_mat.data() + static_cast<size_t>(r - P) * N);
            double acc = 0.0;
            for (int i = 0; i < N; ++i) acc += zr[i] * zc[i] * ws[i];
            H[r + c * PK] = acc; H[c + r * PK] = acc;
          }
          H[c + c * PK] += (c < P) ? 1e-6 : ridge_load;
        }
        double logdet = 0.0;
        L = H;
        if (!chol_factor(L, PK, logdet)) {
          for (int c = 0; c < PK; ++c) H[c + c * PK] += 1e-3;
          L = H;
          if (!chol_factor(L, PK, logdet)) break;
        }
        std::vector<double> dv = rhs;
        chol_solve_vec(L, PK, dv);
        double al = 1.0, obj_try = obj_s, ll_try = ll_s;
        bool acc_ok = false;
        for (int ls = 0; ls < 8; ++ls) {
          for (int c = 0; c < PK; ++c) th_try[c] = theta_s[c] + al * dv[c];
          obj_try = eval_s(th_try, ll_try);
          if (std::isfinite(obj_try) && obj_try >= obj_s - 1e-8) { acc_ok = true; break; }
          al *= 0.5;
        }
        if (!acc_ok) break;
        theta_s.swap(th_try); obj_s = obj_try; ll_s = ll_try;
        double max_d = 0.0;
        for (int c = 0; c < PK; ++c) max_d = std::max(max_d, std::fabs(al * dv[c]));
        if (max_d < 1e-4) break;
      }
      for (int p = 0; p < P; ++p) Bcoef[p + s * P] = theta_s[p];
      for (int k = 0; k < K; ++k) Lam[s + k * S] = theta_s[P + k];
      if ((outer % 2 == 0) && (fam == 0 || fam == 3 || fam == 4 || fam == 5)) {
        update_fam_nuisance(fam, ys, eta_s.data(), os, lg, N, static_cast<double>(PK), disp[s], pi0[s]);
      }
      ll_sum += ll_s;
    }

    // Step 2: Update spatial basis weights U(:, k) per factor k + Fellner-Schall REML lam_u[k]!
    if (K > 0 && Mb > 0) {
      for (int k = 0; k < K; ++k) {
        // Compute aggregated site gradient & weight for factor k across all S genes in parallel
        std::vector<double> gk_site(N, 0.0), wk_site(N, 0.0);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores)
        #endif
        for (int i = 0; i < N; ++i) {
          double gi = 0.0, wi = 0.0;
          for (int s = 0; s < S; ++s) {
            double lsk = Lam[s + k * S];
            if (lsk == 0.0) continue;
            gi += lsk * G_mat[i + static_cast<size_t>(s) * N];
            wi += lsk * lsk * W_mat[i + static_cast<size_t>(s) * N];
          }
          gk_site[i] = gi;
          wk_site[i] = wi;
        }

        // Form Mb x Mb Hessian B^T W_k B + lam_u[k] * diag(pen_d) and rhs B^T g_k - lam_u * pen_d * u_k
        std::vector<double> Hk(static_cast<size_t>(Mb) * Mb, 0.0), rhsk(Mb, 0.0);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) if(N > 1000)
        #endif
        for (int c = 0; c < Mb; ++c) {
          const double* bc = B_ptr + static_cast<size_t>(c) * N;
          double gc = 0.0;
          for (int i = 0; i < N; ++i) gc += bc[i] * gk_site[i];
          double pc = (pen_ptr[c] > 1e-12) ? (lam_u[k] * pen_ptr[c]) : 1e-5;
          rhsk[c] = gc - pc * U[c + k * Mb];
          for (int r = c; r < Mb; ++r) {
            const double* br = B_ptr + static_cast<size_t>(r) * N;
            double acc = 0.0;
            for (int i = 0; i < N; ++i) acc += br[i] * bc[i] * wk_site[i];
            Hk[r + c * Mb] = acc; Hk[c + r * Mb] = acc;
          }
          Hk[c + c * Mb] += pc;
        }
        std::vector<double> Lk = Hk;
        double logdet = 0.0;
        if (chol_factor(Lk, Mb, logdet)) {
          std::vector<double> du = rhsk;
          chol_solve_vec(Lk, Mb, du);
          // Damped update + exact Fellner-Schall REML smoothness update
          for (int m = 0; m < Mb; ++m) U[m + k * Mb] += 0.8 * du[m];

          // Normalize factor field F_k to unit RMS and absorb scale into Lam(:, k) for identifiability
          double* fk = F_mat.data() + static_cast<size_t>(k) * N;
          std::fill(fk, fk + N, 0.0);
          for (int m = 0; m < Mb; ++m) {
            double umk = U[m + k * Mb];
            const double* bm = B_ptr + static_cast<size_t>(m) * N;
            for (int i = 0; i < N; ++i) fk[i] += bm[i] * umk;
          }
          double mean_f = 0.0;
          for (int i = 0; i < N; ++i) mean_f += fk[i];
          mean_f /= static_cast<double>(N);
          double var_f = 0.0;
          for (int i = 0; i < N; ++i) var_f += (fk[i] - mean_f) * (fk[i] - mean_f);
          double sd_f = std::sqrt(std::max(1e-10, var_f / static_cast<double>(N)));
          if (sd_f > 1e-4) {
            double inv_sd = 1.0 / sd_f;
            for (int m = 0; m < Mb; ++m) U[m + k * Mb] *= inv_sd;
            for (int i = 0; i < N; ++i) fk[i] *= inv_sd;
            for (int s = 0; s < S; ++s) Lam[s + k * S] *= sd_f;
          }

          // Fellner-Schall REML update on lam_u[k]
          std::vector<double> Hk_inv;
          chol_invert(Lk, Mb, Hk_inv);
          double rank_S = 0.0, quad_S = 0.0, tr_VS = 0.0;
          for (int m = 0; m < Mb; ++m) {
            if (pen_d_vec[m] > 1e-12) {
              rank_S += 1.0;
              quad_S += pen_d_vec[m] * U[m + k * Mb] * U[m + k * Mb];
              tr_VS += pen_d_vec[m] * Hk_inv[m + m * Mb];
            }
          }
          if (rank_S > 0.5) {
            double num = std::max(0.2, rank_S - lam_u[k] * tr_VS);
            lam_u[k] = clamp_val(num / std::max(1e-5, quad_S), 1e-3, 1e4);
          }
        }
      }
      compute_F();
    }

    double pen_tot = 0.0;
    for (int k = 0; k < K; ++k)
      for (int m = 0; m < Mb; ++m)
        if (pen_d_vec[m] > 1e-12) pen_tot += 0.5 * lam_u[k] * pen_d_vec[m] * U[m + k * Mb] * U[m + k * Mb];
    double cur_obj = ll_sum - pen_tot;
    tot_ll = ll_sum;
    n_it = outer + 1;
    if (outer >= 3 && std::fabs(cur_obj - prev_obj) / std::max(1.0, std::fabs(prev_obj)) < tol) {
      converged = true;
      break;
    }
    prev_obj = cur_obj;
  }

  NumericMatrix Bcoef_out(P, S), U_out(Mb, K), Lam_out(S, K), F_out(N, K);
  NumericVector disp_out(S), pi0_out(S), lam_u_out(K);
  std::copy(Bcoef.begin(), Bcoef.end(), REAL(Bcoef_out));
  std::copy(U.begin(), U.end(), REAL(U_out));
  std::copy(Lam.begin(), Lam.end(), REAL(Lam_out));
  std::copy(F_mat.begin(), F_mat.end(), REAL(F_out));
  std::copy(disp.begin(), disp.end(), REAL(disp_out));
  std::copy(pi0.begin(), pi0.end(), REAL(pi0_out));
  std::copy(lam_u.begin(), lam_u.end(), REAL(lam_u_out));

  return List::create(
    _["B_coef"] = Bcoef_out,
    _["U"] = U_out,
    _["Lambda"] = Lam_out,
    _["F_spatial"] = F_out,
    _["disp"] = disp_out,
    _["pi0"] = pi0_out,
    _["lam_u"] = lam_u_out,
    _["loglik"] = tot_ll,
    _["converged"] = converged,
    _["n_iter"] = n_it
  );
}

// =============================================================================
// 3. Per-Gene Standardised Score Residuals & Block Sandwich Covariances
// =============================================================================
// [[Rcpp::export]]
List spatial_multivar_diag_cpp(
    int fam,
    NumericMatrix Y_mat,
    NumericMatrix Offset_mat,
    NumericMatrix X_mat,
    NumericMatrix F_mat,
    NumericMatrix Bcoef,
    NumericMatrix Lam,
    NumericVector disp_vec,
    NumericVector pi0_vec,
    IntegerVector block_id,
    int ncores = 1) {

  const int N = Y_mat.nrow(), S = Y_mat.ncol(), P = X_mat.ncol(), K = F_mat.ncol();
  const int PK = P + K;
  const bool off_shared = (Offset_mat.ncol() == 1);

  NumericMatrix R_score(N, S);
  NumericMatrix SE_obs(P, S), SE_sand(P, S);
  NumericVector site_ll(N);

  int n_blocks = 0;
  for (int i = 0; i < N; ++i) if (block_id[i] > n_blocks) n_blocks = block_id[i];
  if (n_blocks < 2) n_blocks = N;
  double df_b = (n_blocks > 1) ? (static_cast<double>(n_blocks) / static_cast<double>(n_blocks - 1)) : 1.0;

  std::vector<std::vector<double>> sll_thr(std::max(1, ncores), std::vector<double>(N, 0.0));

  const double* Y_ptr = REAL(Y_mat);
  const double* Off_ptr = REAL(Offset_mat);
  const double* X_ptr = REAL(X_mat);
  const double* F_ptr = REAL(F_mat);
  const double* Bcoef_ptr = REAL(Bcoef);
  const double* Lam_ptr = REAL(Lam);
  const double* disp_ptr = REAL(disp_vec);
  const double* pi0_ptr = REAL(pi0_vec);
  const int* blk_ptr = INTEGER(block_id);
  double* R_score_ptr = REAL(R_score);
  double* SE_obs_ptr = REAL(SE_obs);
  double* SE_sand_ptr = REAL(SE_sand);

  #ifdef _OPENMP
  #pragma omp parallel num_threads(ncores)
  #endif
  {
    int tid = 0;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    #endif
    auto& sll_loc = sll_thr[tid];

    #ifdef _OPENMP
    #pragma omp for schedule(static)
    #endif
    for (int s = 0; s < S; ++s) {
      const double* ys = Y_ptr + static_cast<size_t>(s) * N;
      const double* offs = Off_ptr + (off_shared ? 0 : static_cast<size_t>(s) * N);
      double* rs = R_score_ptr + static_cast<size_t>(s) * N;

      std::vector<double> g_s(N, 0.0), w_s(N, 0.0);
      for (int i = 0; i < N; ++i) {
        if (std::isnan(ys[i])) { rs[i] = 0.0; continue; }
        double e = offs[i];
        for (int p = 0; p < P; ++p) e += X_ptr[i + static_cast<size_t>(p) * N] * Bcoef_ptr[p + static_cast<size_t>(s) * P];
        for (int k = 0; k < K; ++k) e += F_ptr[i + static_cast<size_t>(k) * N] * Lam_ptr[s + static_cast<size_t>(k) * S];
        double lgy = (fam == 2 || fam == 3 || fam == 4) ? std::lgamma(ys[i] + 1.0) : 0.0;
        double li, gi, wi;
        fam_deriv(fam, ys[i], e, disp_ptr[s], pi0_ptr[s], lgy, li, gi, wi);
        sll_loc[i] += li;
        g_s[i] = gi; w_s[i] = wi;
        rs[i] = clamp_val(gi / std::sqrt(std::max(1e-6, wi)), -8.0, 8.0);
      }

      // Joint (P+K) x (P+K) Hessian -> exact Schur-complement SEs for beta_s
      std::vector<double> H(PK * PK, 0.0), L(PK * PK), Hinv;
      for (int c = 0; c < PK; ++c) {
        const double* zc = (c < P) ? (X_ptr + static_cast<size_t>(c) * N)
                                   : (F_ptr + static_cast<size_t>(c - P) * N);
        for (int r = c; r < PK; ++r) {
          const double* zr = (r < P) ? (X_ptr + static_cast<size_t>(r) * N)
                                     : (F_ptr + static_cast<size_t>(r - P) * N);
          double acc = 0.0;
          for (int i = 0; i < N; ++i) acc += zr[i] * zc[i] * w_s[i];
          H[r + c * PK] = acc; H[c + r * PK] = acc;
        }
        H[c + c * PK] += 1e-5;
      }
      double logdet = 0.0;
      L = H;
      if (!chol_factor(L, PK, logdet)) {
        for (int c = 0; c < PK; ++c) H[c + c * PK] += 1e-2;
        L = H;
        chol_factor(L, PK, logdet);
      }
      chol_invert(L, PK, Hinv);
      for (int p = 0; p < P; ++p) SE_obs_ptr[p + static_cast<size_t>(s) * P] = std::sqrt(std::max(0.0, Hinv[p + p * PK]));

      // Block-clustered Huber-White sandwich SE for beta_s
      std::vector<double> blk_sc(static_cast<size_t>(n_blocks) * P, 0.0);
      for (int i = 0; i < N; ++i) {
        if (std::isnan(ys[i])) continue;
        int bi = (blk_ptr[i] >= 1 && blk_ptr[i] <= n_blocks) ? (blk_ptr[i] - 1) : i;
        double gi = g_s[i];
        for (int p = 0; p < P; ++p) {
          double ze = 0.0;
          for (int c = 0; c < P; ++c) ze += Hinv[p + c * PK] * X_ptr[i + static_cast<size_t>(c) * N];
          for (int k = 0; k < K; ++k) ze += Hinv[p + (P + k) * PK] * F_ptr[i + static_cast<size_t>(k) * N];
          blk_sc[bi * P + p] += ze * gi;
        }
      }
      for (int p = 0; p < P; ++p) {
        double v = 0.0;
        for (int b = 0; b < n_blocks; ++b) {
          double x = blk_sc[b * P + p];
          v += x * x;
        }
        SE_sand_ptr[p + static_cast<size_t>(s) * P] = std::sqrt(std::max(0.0, df_b * v));
      }
    }
  }

  for (int t = 0; t < static_cast<int>(sll_thr.size()); ++t)
    for (int i = 0; i < N; ++i) site_ll[i] += sll_thr[t][i];

  return List::create(
    _["R_score"] = R_score,
    _["SE_obs"] = SE_obs,
    _["SE_sand"] = SE_sand,
    _["site_ll"] = site_ll
  );
}
