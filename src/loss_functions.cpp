// Calibration loss functions for LocalVolatilityFit.
// Depends on the LocalVolatility package's batch pricers; each loss evaluation
// is one batch solve + a loss reduction + an optional Tikhonov roughness term.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace Rcpp;

namespace {

inline Rcpp::NumericVector lv_batch_price_american(
    const Rcpp::NumericVector& spot,
    const Rcpp::NumericVector& k,
    const Rcpp::NumericVector& tau,
    const Rcpp::NumericVector& r_d,
    const Rcpp::NumericVector& r_f,
    const Rcpp::NumericMatrix& sigma,
    const Rcpp::StringVector& type,
    double u_min,
    double u_max,
    int n_u,
    int n_t,
    double lambda,
    double tolerance) {
  static Rcpp::Environment lv_ns = Rcpp::Environment::namespace_env("LocalVolatility");
  static Rcpp::Function fn = lv_ns["batch_price_american_lv"];
  return fn(spot, k, tau, r_d, r_f, sigma, type, u_min, u_max, n_u, n_t, lambda, tolerance);
}

inline Rcpp::NumericVector lv_batch_price_european(
    const Rcpp::NumericVector& spot,
    const Rcpp::NumericVector& k,
    const Rcpp::NumericVector& tau,
    const Rcpp::NumericVector& r_d,
    const Rcpp::NumericVector& r_f,
    const Rcpp::NumericMatrix& sigma,
    const Rcpp::StringVector& type,
    double u_min,
    double u_max,
    int n_u,
    int n_t) {
  static Rcpp::Environment lv_ns = Rcpp::Environment::namespace_env("LocalVolatility");
  static Rcpp::Function fn = lv_ns["batch_price_european_lv"];
  return fn(spot, k, tau, r_d, r_f, sigma, type, u_min, u_max, n_u, n_t);
}

// ---- Helpers for the European implied-vol loss -----------------------------

inline double norm_cdf(double x) {
  return 0.5 * std::erfc(-x * M_SQRT1_2);
}

inline double norm_pdf(double x) {
  static const double INV_SQRT_2PI = 0.39894228040143267794; // 1/sqrt(2*pi)
  return INV_SQRT_2PI * std::exp(-0.5 * x * x);
}

// Black-Scholes price; r_f plays the cost-of-carry role (dividend yield / FX foreign rate).
inline double bs_price(double S, double K, double tau, double r_d, double r_f,
                       double vol, char type) {
  if (tau <= 0.0) {
    const double disc_d = std::exp(-r_d * tau);
    const double disc_f = std::exp(-r_f * tau);
    return (type == 'c') ? std::max(S * disc_f - K * disc_d, 0.0)
                         : std::max(K * disc_d - S * disc_f, 0.0);
  }
  if (vol <= 0.0) vol = 1e-12;
  const double sqrtT = std::sqrt(tau);
  const double sigS  = vol * sqrtT;
  const double d1    = (std::log(S / K) + (r_d - r_f + 0.5 * vol * vol) * tau) / sigS;
  const double d2    = d1 - sigS;
  const double df_d  = std::exp(-r_d * tau);
  const double df_f  = std::exp(-r_f * tau);
  return (type == 'c')
    ? S * df_f * norm_cdf(d1)  - K * df_d * norm_cdf(d2)
    : K * df_d * norm_cdf(-d2) - S * df_f * norm_cdf(-d1);
}

// Newton-Raphson IV with bisection fallback. Returns NA_REAL on hard failure.
inline double implied_vol_newton(double target, double S, double K, double tau,
                                 double r_d, double r_f, char type,
                                 double v_lo = 1e-6, double v_hi = 5.0,
                                 int max_iter = 12, double tol = 1e-8) {
  if (!R_finite(target) || !R_finite(S) || !R_finite(K) || !R_finite(tau)) return NA_REAL;
  if (tau <= 0.0) return 0.0;

  const double p_lo = bs_price(S, K, tau, r_d, r_f, v_lo, type);
  const double p_hi = bs_price(S, K, tau, r_d, r_f, v_hi, type);
  if (target <= p_lo) return v_lo;
  if (target >= p_hi) return v_hi;

  const double F = S * std::exp((r_d - r_f) * tau);
  const double intrinsic = (type == 'c')
    ? std::max(F - K, 0.0) * std::exp(-r_d * tau)
    : std::max(K - F, 0.0) * std::exp(-r_d * tau);
  if (std::max(target - intrinsic, 0.0) < 1e-8) return v_lo;

  const double m = std::log(F / K);
  double v = std::min(v_hi, std::max(v_lo, 0.2 + 0.1 * std::fabs(m)));

  for (int it = 0; it < max_iter; ++it) {
    const double price_v = bs_price(S, K, tau, r_d, r_f, v, type);
    const double diff    = price_v - target;
    if (std::fabs(diff) < tol) return v;
    const double sqrtT = std::sqrt(tau);
    double sigS        = v * sqrtT;
    if (sigS <= 0.0) sigS = 1e-12;
    const double d1   = (std::log(S / K) + (r_d - r_f + 0.5 * v * v) * tau) / sigS;
    const double vega = S * std::exp(-r_f * tau) * sqrtT * norm_pdf(d1);
    if (vega < 1e-10) break;
    double v_new = v - diff / vega;
    if (v_new < v_lo || v_new > v_hi) {
      v_new = std::min(v_hi, std::max(v_lo, 0.5 * (v + v_new)));
    }
    if (std::fabs(v_new - v) < tol) return v_new;
    v = v_new;
  }

  // Bisection fallback.
  double lo = v_lo, hi = v_hi;
  for (int it = 0; it < 25; ++it) {
    const double mid   = 0.5 * (lo + hi);
    const double p_mid = bs_price(S, K, tau, r_d, r_f, mid, type);
    if (std::fabs(p_mid - target) < tol) return mid;
    if (p_mid > target) hi = mid; else lo = mid;
  }
  return 0.5 * (lo + hi);
}

// Mean squared first differences of the sigma grid (horizontal + vertical).
inline double tikhonov_penalty(const Rcpp::NumericMatrix& sigma) {
  const int R = sigma.nrow();
  const int C = sigma.ncol();
  double pen = 0.0;
  std::size_t edges = 0;
  for (int i = 0; i < R; ++i) {
    for (int j = 1; j < C; ++j) {
      const double d = sigma(i, j) - sigma(i, j - 1);
      pen += d * d;
      ++edges;
    }
  }
  for (int j = 0; j < C; ++j) {
    for (int i = 1; i < R; ++i) {
      const double d = sigma(i, j) - sigma(i - 1, j);
      pen += d * d;
      ++edges;
    }
  }
  return (edges > 0) ? pen / static_cast<double>(edges) : 0.0;
}

} // anonymous namespace


//' Calibration loss for American local-volatility surfaces (price-space)
//'
//' Computes a weighted sum of squared price errors for a batch of American
//' options priced under a shared local-volatility surface, with an optional
//' Tikhonov smoothness penalty on \code{sigma}. Designed for use inside an
//' outer optimiser (e.g. L-BFGS-B) during LV calibration.
//'
//' @param price Numeric vector of observed market prices.
//' @param w Numeric vector of non-negative observation weights.
//' @param spot Numeric vector of spot prices.
//' @param k Numeric vector of strike prices.
//' @param tau Numeric vector of times to expiry (years).
//' @param r_d Numeric vector of domestic risk-free rates.
//' @param q Numeric vector of dividend / cost-of-carry rates (plays \code{r_f} role).
//' @param sigma Local volatility matrix of size \code{(n_u + 1) x (n_t + 1)}.
//' @param type Character vector, each \code{"call"} or \code{"put"}.
//' @param u_min,u_max Asset-grid bounds.
//' @param n_u Number of spatial intervals.
//' @param n_t Number of time steps.
//' @param lambda Penalty parameter for the American early-exercise constraint.
//' @param tolerance Convergence tolerance for the penalty iterations.
//' @param tikhonov_weight Weight of the roughness penalty (>= 0, default 0).
//'
//' @return Scalar loss value.
//'
//' @details
//' Loss is \code{1e6 * sum(w * (model - market)^2)} plus
//' \code{tikhonov_weight * mean((d sigma)^2)} over horizontal and vertical
//' first differences of the sigma grid. Non-finite model prices contribute a
//' bounded penalty rather than \code{NaN}. Pricing is delegated to
//' \code{LocalVolatility::batch_price_american_lv}.
//'
//' @export
// [[Rcpp::export]]
double calculate_loss_american(const Rcpp::NumericVector& price,
                               const Rcpp::NumericVector& w,
                               const Rcpp::NumericVector& spot,
                               const Rcpp::NumericVector& k,
                               const Rcpp::NumericVector& tau,
                               const Rcpp::NumericVector& r_d,
                               const Rcpp::NumericVector& q,
                               const Rcpp::NumericMatrix& sigma,
                               const Rcpp::StringVector& type,
                               double u_min,
                               double u_max,
                               int n_u,
                               int n_t,
                               double lambda,
                               double tolerance,
                               double tikhonov_weight = 0.0) {
  const R_xlen_t n = price.size();

  if (w.size()    != n || spot.size() != n || k.size()   != n || tau.size() != n ||
      r_d.size()  != n || q.size()    != n || type.size() != n) {
    Rcpp::stop("All input vectors must have the same length (price=%d).", (int)n);
  }
  if (!(u_min < u_max))        Rcpp::stop("Require u_min < u_max.");
  if (n_u < 3)                 Rcpp::stop("n_u must be >= 3.");
  if (n_t < 1)                 Rcpp::stop("n_t must be >= 1.");
  if (sigma.size() == 0)       Rcpp::stop("sigma surface is empty.");
  if (lambda <= 1.0)           Rcpp::stop("lambda must be > 1 (got %g).", lambda);
  if (!(tolerance > 0.0))      Rcpp::stop("tolerance must be > 0 (got %g).", tolerance);
  if (tikhonov_weight < 0.0)   Rcpp::stop("tikhonov_weight must be >= 0.");

  for (R_xlen_t i = 0; i < n; ++i) {
    if (!R_finite(price[i]) || !R_finite(w[i]) || !R_finite(spot[i]) ||
        !R_finite(k[i])     || !R_finite(tau[i]) || !R_finite(r_d[i]) ||
        !R_finite(q[i])) {
      Rcpp::stop("Non-finite input at row %d.", (int)i + 1);
    }
    if (w[i] < 0.0) Rcpp::stop("Negative weight at row %d.", (int)i + 1);
  }

  constexpr double SCALE = 1e6;

  Rcpp::NumericVector model_prices =
    lv_batch_price_american(spot, k, tau, r_d, q,
                            sigma, type,
                            u_min, u_max, n_u, n_t,
                            lambda, tolerance);

  double loss = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    const double wi = w[i];
    if (wi == 0.0) continue;
    const double model = model_prices[i];
    if (!R_finite(model) || model <= 0.0) {
      loss += 1e2 * wi;
      continue;
    }
    const double diff = model - price[i];
    loss += SCALE * wi * (diff * diff);
  }

  if (tikhonov_weight > 0.0) {
    loss += tikhonov_weight * tikhonov_penalty(sigma);
  }
  return loss;
}


//' Calibration loss for European local-volatility surfaces (IV-space)
//'
//' Computes a weighted sum of squared implied-volatility errors for a batch of
//' European options priced under a shared local-volatility surface, with an
//' optional Tikhonov smoothness penalty on \code{sigma}. Designed for use
//' inside an outer optimiser during LV calibration.
//'
//' @param price Numeric vector of observed market prices.
//' @param w Numeric vector of non-negative observation weights.
//' @param spot Numeric vector of spot prices.
//' @param k Numeric vector of strike prices.
//' @param tau Numeric vector of times to expiry (years).
//' @param r_d Numeric vector of domestic risk-free rates.
//' @param r_f Numeric vector of foreign / cost-of-carry rates.
//' @param sigma Local volatility matrix of size \code{(n_u + 1) x (n_t + 1)}.
//' @param type Character vector, each \code{"call"} or \code{"put"}.
//' @param u_min,u_max Asset-grid bounds.
//' @param n_u Number of spatial intervals.
//' @param n_t Number of time steps.
//' @param tikhonov_weight Weight of the roughness penalty (>= 0, default 0).
//'
//' @return Scalar loss value.
//'
//' @details
//' For each option with positive weight, implied vols are extracted for both
//' the model and market prices via Newton-Raphson (with bisection fallback).
//' Loss is \code{1e6 * sum(w * (iv_model - iv_market)^2)}; rows whose IV
//' extraction fails fall back to a price-space term. The Tikhonov term is
//' added as \code{tikhonov_weight * mean((d sigma)^2)} over horizontal and
//' vertical first differences. Pricing is delegated to
//' \code{LocalVolatility::batch_price_european_lv}.
//'
//' @export
// [[Rcpp::export]]
double calculate_loss_european(const Rcpp::NumericVector& price,
                               const Rcpp::NumericVector& w,
                               const Rcpp::NumericVector& spot,
                               const Rcpp::NumericVector& k,
                               const Rcpp::NumericVector& tau,
                               const Rcpp::NumericVector& r_d,
                               const Rcpp::NumericVector& r_f,
                               const Rcpp::NumericMatrix& sigma,
                               const Rcpp::StringVector& type,
                               double u_min,
                               double u_max,
                               int n_u,
                               int n_t,
                               double tikhonov_weight = 0.0) {
  const R_xlen_t n = price.size();

  if (w.size()    != n || spot.size() != n || k.size()   != n || tau.size() != n ||
      r_d.size()  != n || r_f.size()  != n || type.size() != n) {
    Rcpp::stop("All input vectors must have the same length (price=%d).", (int)n);
  }
  if (!(u_min < u_max))      Rcpp::stop("Require u_min < u_max.");
  if (n_u < 3)               Rcpp::stop("n_u must be >= 3.");
  if (n_t < 1)               Rcpp::stop("n_t must be >= 1.");
  if (sigma.size() == 0)     Rcpp::stop("sigma surface is empty.");
  if (tikhonov_weight < 0.0) Rcpp::stop("tikhonov_weight must be >= 0.");

  std::vector<char> t0(n, 'p');
  for (R_xlen_t i = 0; i < n; ++i) {
    if (!R_finite(price[i]) || !R_finite(w[i]) || !R_finite(spot[i]) ||
        !R_finite(k[i])     || !R_finite(tau[i]) || !R_finite(r_d[i]) ||
        !R_finite(r_f[i])) {
      Rcpp::stop("Non-finite input at row %d.", (int)i + 1);
    }
    if (w[i] < 0.0) Rcpp::stop("Negative weight at row %d.", (int)i + 1);
    const char* cs = CHAR(STRING_ELT(type, i));
    const char c   = (cs && cs[0]) ? cs[0] : 'p';
    t0[i] = (c == 'c' || c == 'C') ? 'c' : 'p';
  }

  constexpr double SCALE = 1e6;

  Rcpp::NumericVector model_prices =
    lv_batch_price_european(spot, k, tau, r_d, r_f,
                            sigma, type,
                            u_min, u_max, n_u, n_t);

  double loss = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    const double wi = w[i];
    if (wi == 0.0) continue;
    const double mp = model_prices[i];
    if (!R_finite(mp)) {
      loss += SCALE * wi * 1e2;
      continue;
    }
    const char typ       = t0[i];
    const double obs_iv   = implied_vol_newton(price[i], spot[i], k[i], tau[i], r_d[i], r_f[i], typ);
    const double model_iv = implied_vol_newton(mp,       spot[i], k[i], tau[i], r_d[i], r_f[i], typ);
    if (!R_finite(obs_iv) || !R_finite(model_iv)) {
      const double dp = mp - price[i];
      loss += SCALE * wi * dp * dp;
    } else {
      const double dv = model_iv - obs_iv;
      loss += SCALE * wi * dv * dv;
    }
  }

  if (tikhonov_weight > 0.0) {
    loss += tikhonov_weight * tikhonov_penalty(sigma);
  }
  return loss;
}
