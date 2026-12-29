// Log-densities on the sphere, and the weighted log-likelihood of one component with its gradient.
//
// law: 0 = ESAG, 1 = SESPC, 2 and 3 = Kent.
// A component is (mu, g1, g2). For ESAG and SESPC, (g1, g2) is the shape gamma of Paine et al.
// (2018). For Kent, kappa = |mu|, 2 beta / kappa = RHO_MAX tanh|g|, and the major axis is at the
// angle atan2(g2, g1) / 2 from the first tangent axis.
// Secondary subcomponent: ESAG(alpha mu, gamma) for law 0, Kent(alpha kappa, beta) for law 2 and
// Kent(alpha kappa, alpha beta) for law 3.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {

const double LOG_2PI = 1.837877066409345483560659472811;
const double LOG_2PI2 = std::log(2.0 * M_PI * M_PI);
const double RHO_MAX = 1.0 - 2e-5;
const double ALPHA_LO = 0.01, ALPHA_HI = 0.999;
const double MAX_CONCENTRATION = 1e10;

struct Basis {
  double mu[3], x1[3], x2[3];
  double kappa, m0;
};

// Tangent axes of Paine et al. (2018). They are not defined when mu_2 = mu_3 = 0, so mu is moved
// off the first axis slightly.
inline void make_basis(const double* mu_in, Basis& b) {
  b.mu[0] = mu_in[0]; b.mu[1] = mu_in[1]; b.mu[2] = mu_in[2];
  double length = std::sqrt(b.mu[0] * b.mu[0] + b.mu[1] * b.mu[1] + b.mu[2] * b.mu[2]);
  if (length < 1e-150) {
    b.mu[0] = 0.0; b.mu[1] = 0.0; b.mu[2] = 1e-150;
    length = 1e-150;
  }
  const double shift = 1e-10 * std::min(length, 1.0);
  b.m0 = std::sqrt(b.mu[1] * b.mu[1] + b.mu[2] * b.mu[2]);
  if (b.m0 < shift) {
    b.mu[1] = shift;
    b.m0 = std::sqrt(b.mu[1] * b.mu[1] + b.mu[2] * b.mu[2]);
  }
  b.kappa = std::sqrt(b.mu[0] * b.mu[0] + b.mu[1] * b.mu[1] + b.mu[2] * b.mu[2]);
  const double d = b.m0 * b.kappa;
  b.x1[0] = -b.m0 * b.m0 / d; b.x1[1] = b.mu[0] * b.mu[1] / d; b.x1[2] = b.mu[0] * b.mu[2] / d;
  b.x2[0] = 0.0; b.x2[1] = -b.mu[2] / b.m0; b.x2[2] = b.mu[1] / b.m0;
}

// A = y'mu, u = y'x1, v = y'x2, and the derivatives of u and v with respect to mu.
struct Point {
  double A, u, v, du[3], dv[3];
};

inline void project(const Basis& b, double y0, double y1, double y2, bool derivatives, Point& p) {
  p.A = y0 * b.mu[0] + y1 * b.mu[1] + y2 * b.mu[2];
  p.u = y0 * b.x1[0] + y1 * b.x1[1] + y2 * b.x1[2];
  p.v = y1 * b.x2[1] + y2 * b.x2[2];
  if (!derivatives) return;
  const double d = b.m0 * b.kappa, k2 = b.kappa * b.kappa, m02 = b.m0 * b.m0;
  const double w = b.mu[1] * y1 + b.mu[2] * y2;
  p.du[0] = w / d - p.u * b.mu[0] / k2;
  p.du[1] = (-2.0 * b.mu[1] * y0 + b.mu[0] * y1) / d - p.u * (b.mu[1] / m02 + b.mu[1] / k2);
  p.du[2] = (-2.0 * b.mu[2] * y0 + b.mu[0] * y2) / d - p.u * (b.mu[2] / m02 + b.mu[2] / k2);
  p.dv[0] = 0.0;
  p.dv[1] = y2 / b.m0 - p.v * b.mu[1] / m02;
  p.dv[2] = -y1 / b.m0 - p.v * b.mu[2] / m02;
}

// log M2(a) and g(a) = d/da {a^2 / 2 + log M2(a)}, with M2(a) = (1 + a^2) Phi(a) + a phi(a).
// For very negative a the asymptotic series is used.
inline void m2_terms(double a, double& logm2, double& g) {
  if (a < -25.0) {
    const double t = -a, t2 = t * t, t4 = t2 * t2;
    const double series = 1.0 - 6.0 / t2 + 45.0 / t4 - 420.0 / (t4 * t2);
    logm2 = R::dnorm(t, 0.0, 1.0, 1) + std::log(2.0) - 3.0 * std::log(t) + std::log(series);
    const double num = 1.0 / t2 - 3.0 / t4 + 15.0 / (t4 * t2) - 105.0 / (t4 * t4);
    g = a + 2.0 * num / ((2.0 / (t * t2)) * series);
  } else {
    const double Phi = R::pnorm(a, 0.0, 1.0, 1, 0), phi = R::dnorm(a, 0.0, 1.0, 0);
    const double m2 = (1.0 + a * a) * Phi + a * phi;
    logm2 = std::log(m2);
    g = a + 2.0 * (a * Phi + phi) / m2;
  }
}

// ESAG log-density with B = y'V^{-1}y and k2 = |mu|^2, and its derivatives in A and B.
inline double esag_point(double A, double B, double k2, double& lA, double& lB) {
  const double sb = std::sqrt(B), a = A / sb;
  double logm2, g;
  m2_terms(a, logm2, g);
  lA = g / sb;
  lB = -(1.5 + 0.5 * a * g) / B;
  return -LOG_2PI - 1.5 * std::log(B) + 0.5 * a * a - 0.5 * k2 + logm2;
}

// SESPC log-density with C = 1 + |mu|^2, and its derivatives in A, B and C.
inline double sespc_point(double A, double B, double C, double& lA, double& lB, double& lC) {
  const double E = B * C - A * A, sqe = std::sqrt(E);
  const double T = std::atan2(sqe, -A);
  const double N = B * C * T + A * sqe;
  lA = 2.0 * sqe / N + 3.0 * A / E;
  lB = C * T / N - 1.0 / B - 1.5 * C / E;
  lC = B * T / N - 1.5 * B / E;
  return std::log(N) - LOG_2PI2 - std::log(B) - 1.5 * std::log(E);
}

// log{exp(-x) i_n(x)}, n = 0, ..., N, for the modified spherical Bessel functions i_n,
// by backward recurrence for the ratios i_n / i_(n-1).
inline void log_scaled_spherical_bessel_i(double x, int N, std::vector<double>& out) {
  out.assign(N + 1, 0.0);
  const double first = std::sqrt((N + 1.0) * (N + 1.0) + 60.0 * x) + 60.0;
  const int M = first < 5.0e7 ? (int)std::ceil(first) : 50000000;
  std::vector<double> ratio(N + 2, 0.0);
  double r = 0.0;
  for (int n = M; n >= 1; --n) {
    r = 1.0 / ((2.0 * n + 1.0) / x + r);
    if (n <= N) ratio[n] = r;
  }
  out[0] = x > 1e-8 ? std::log(-std::expm1(-2.0 * x) / (2.0 * x)) : std::log1p(-x);
  for (int n = 1; n <= N; ++n) out[n] = out[n - 1] + std::log(ratio[n]);
}

// Logarithm of the Kent normalizing constant by the series of Kent (1982), and its derivatives in
// kappa and beta. The series is also valid for 2 beta > kappa.
inline double kent_logc(double kappa, double beta, double& dk, double& db) {
  if (!(kappa > 0.0) || !std::isfinite(kappa) || !(beta >= 0.0) || !std::isfinite(beta)) {
    dk = NA_REAL; db = NA_REAL;
    return NA_REAL;
  }
  const double lhalf = std::log(0.5 * kappa);
  const double lbeta = beta > 0.0 ? std::log(beta) : R_NegInf;
  const double lfront = 0.5 * std::log(2.0 * kappa / M_PI);
  std::vector<double> lbes, lterm, lterm_k;
  double top = 0.0, sum = 0.0, sum_k = 0.0, sum_b = 0.0;
  for (int J = 64; J <= 131072; J *= 2) {
    const int last = beta > 0.0 ? J : 0;
    log_scaled_spherical_bessel_i(kappa, 2 * last + 1, lbes);
    lterm.assign(last + 1, 0.0); lterm_k.assign(last + 1, 0.0);
    top = R_NegInf;
    for (int j = 0; j <= last; ++j) {
      double lcoef = R::lgammafn(j + 0.5) - R::lgammafn(j + 1.0) - (2.0 * j + 0.5) * lhalf + lfront;
      if (j > 0) lcoef += 2.0 * j * lbeta;
      lterm[j] = lcoef + lbes[2 * j];
      lterm_k[j] = lcoef + lbes[2 * j + 1];
      if (lterm[j] > top) top = lterm[j];
    }
    sum = 0.0; sum_k = 0.0; sum_b = 0.0;
    for (int j = 0; j <= last; ++j) {
      const double t = std::exp(lterm[j] - top);
      sum += t; sum_k += std::exp(lterm_k[j] - top); sum_b += 2.0 * j * t;
    }
    if (beta <= 0.0 || lterm[last] < top - 40.0) break;
    if (J == 131072 && !(lterm[last] < top - 25.0)) {
      dk = NA_REAL; db = NA_REAL;
      return NA_REAL;
    }
  }
  dk = sum_k / sum;
  db = beta > 0.0 ? sum_b / (beta * sum) : 0.0;
  return LOG_2PI + kappa + top + std::log(sum);
}

// Kent exponent: A + b1 (u^2 - v^2) + 2 b2 u v, with (b1, b2) = h (g1, g2) and beta = |b|.
struct Oval {
  double b1, b2, beta, r, h;
  double dT;       // T'(r) / r for T(r) = tanh(r) / r
  double sech2;
};

inline Oval make_oval(double kappa, double g1, double g2) {
  Oval o;
  const double r2 = g1 * g1 + g2 * g2;
  o.r = std::sqrt(r2);
  const double th = std::tanh(o.r), ch = std::cosh(o.r);
  o.sech2 = 1.0 / (ch * ch);
  const double T = o.r > 1e-3 ? th / o.r : 1.0 - r2 / 3.0 + 2.0 * r2 * r2 / 15.0;
  o.dT = o.r > 1e-3 ? (o.r * o.sech2 - th) / (r2 * o.r) : -2.0 / 3.0 + 8.0 * r2 / 15.0;
  o.h = 0.5 * kappa * RHO_MAX * T;
  o.b1 = o.h * g1; o.b2 = o.h * g2;
  o.beta = 0.5 * kappa * RHO_MAX * th;
  return o;
}

}  // namespace

// n x K matrix of log-densities. theta has rows (mu1, mu2, mu3, g1, g2); alpha = 1 gives the
// component itself and alpha < 1 its secondary subcomponent.
// [[Rcpp::export]]
NumericMatrix cpp_logdens(NumericMatrix theta, NumericVector alpha, NumericMatrix y, int law) {
  const int n = y.nrow(), K = theta.nrow();
  NumericMatrix out(n, K);
  for (int k = 0; k < K; ++k) {
    double mu[3] = {theta(k, 0), theta(k, 1), theta(k, 2)};
    Basis b; make_basis(mu, b);
    const double g1 = theta(k, 3), g2 = theta(k, 4), al = alpha[k];
    const double k2 = b.kappa * b.kappa;
    Point p;
    if (law >= 2) {
      const Oval o = make_oval(b.kappa, g1, g2);
      const double mq = law == 3 ? al : 1.0;
      double dk, db;
      const double logc = kent_logc(al * b.kappa, mq * o.beta, dk, db);
      for (int i = 0; i < n; ++i) {
        project(b, y(i, 0), y(i, 1), y(i, 2), false, p);
        out(i, k) = -logc + al * p.A +
          mq * (o.b1 * (p.u * p.u - p.v * p.v) + 2.0 * o.b2 * p.u * p.v);
      }
    } else {
      const double c = std::sqrt(1.0 + g1 * g1 + g2 * g2);
      double lA, lB, lC;
      for (int i = 0; i < n; ++i) {
        project(b, y(i, 0), y(i, 1), y(i, 2), false, p);
        const double B = 1.0 + g1 * (p.u * p.u - p.v * p.v) + 2.0 * g2 * p.u * p.v +
          (c - 1.0) * (p.u * p.u + p.v * p.v);
        out(i, k) = law == 0 ? esag_point(al * p.A, B, al * al * k2, lA, lB)
                             : sespc_point(al * p.A, B, 1.0 + al * al * k2, lA, lB, lC);
      }
    }
  }
  return out;
}

// Negative weighted log-likelihood of one component divided by the total weight, with its gradient.
// w1: weights of the primary subcomponent; w2: weights of the secondary one (length 0 if none).
// x = (mu, g1, g2) uses the given alpha; with a sixth element eta, alpha is estimated as
// ALPHA_LO + (ALPHA_HI - ALPHA_LO) logistic(eta).
// [[Rcpp::export]]
List cpp_objective(NumericVector x, NumericMatrix y, NumericVector w1, NumericVector w2,
                   int law, double alpha) {
  const int n = y.nrow();
  const bool two = w2.size() > 0, free_alpha = x.size() == 6;
  bool usable = true;
  for (int j = 0; j < x.size(); ++j) usable = usable && std::isfinite(x[j]);
  if (usable) {
    const double norm2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    usable = norm2 > 0.0 && norm2 < MAX_CONCENTRATION * MAX_CONCENTRATION;
  }
  if (!usable) {
    return List::create(_["value"] = R_PosInf, _["gradient"] = NumericVector(x.size()));
  }
  double mu[3] = {x[0], x[1], x[2]};
  Basis b; make_basis(mu, b);
  const double g1 = x[3], g2 = x[4];
  const double s = free_alpha ? 1.0 / (1.0 + std::exp(-x[5])) : 0.0;
  const double al = !two ? 1.0 : (free_alpha ? ALPHA_LO + (ALPHA_HI - ALPHA_LO) * s : alpha);
  const double dal = (ALPHA_HI - ALPHA_LO) * s * (1.0 - s);
  const double k2 = b.kappa * b.kappa;
  double value = 0.0, wsum = 0.0, gal = 0.0;
  double gmu[3] = {0.0, 0.0, 0.0}, gg[2] = {0.0, 0.0};
  Point p;

  if (law >= 2) {
    const Oval o = make_oval(b.kappa, g1, g2);
    const double mq = (two && law == 3) ? al : 1.0;
    double dk, db, dk2 = 0.0, db2 = 0.0, logc2 = 0.0;
    const double logc = kent_logc(b.kappa, o.beta, dk, db);
    if (two) logc2 = kent_logc(al * b.kappa, mq * o.beta, dk2, db2);
    double W1 = 0.0, W2 = 0.0, sQ1 = 0.0, sQ2 = 0.0, sA = 0.0, sQ = 0.0;
    for (int i = 0; i < n; ++i) {
      const double wa = w1[i], wb = two ? w2[i] : 0.0;
      if (wa + wb <= 0.0) continue;
      project(b, y(i, 0), y(i, 1), y(i, 2), true, p);
      const double Q1 = p.u * p.u - p.v * p.v, Q2 = 2.0 * p.u * p.v;
      const double quad = o.b1 * Q1 + o.b2 * Q2;
      value += wa * (-logc + p.A + quad) + wb * (-logc2 + al * p.A + mq * quad);
      const double cA = wa + wb * al, wq = wa + wb * mq;
      const double cu = wq * (2.0 * p.u * o.b1 + 2.0 * p.v * o.b2);
      const double cv = wq * (-2.0 * p.v * o.b1 + 2.0 * p.u * o.b2);
      for (int j = 0; j < 3; ++j) gmu[j] += cA * y(i, j) + cu * p.du[j] + cv * p.dv[j];
      W1 += wa; W2 += wb; sQ1 += wq * Q1; sQ2 += wq * Q2; sA += wb * p.A; sQ += wb * quad;
    }
    wsum = W1 + W2;
    const double dkappa = -W1 * (dk + db * o.beta / b.kappa) -
      W2 * (al * dk2 + db2 * mq * o.beta / b.kappa) + (o.b1 * sQ1 + o.b2 * sQ2) / b.kappa;
    for (int j = 0; j < 3; ++j) gmu[j] += dkappa * b.mu[j] / b.kappa;
    const double h0 = 0.5 * b.kappa * RHO_MAX;
    const double dlogc_beta = W1 * db + W2 * db2 * mq;
    const double g[2] = {g1, g2};
    for (int j = 0; j < 2; ++j) {
      const double db1 = (j == 0 ? o.h : 0.0) + h0 * o.dT * g1 * g[j];
      const double db2j = (j == 1 ? o.h : 0.0) + h0 * o.dT * g2 * g[j];
      const double dbeta = o.r > 0.0 ? h0 * o.sech2 * g[j] / o.r : 0.0;
      gg[j] = sQ1 * db1 + sQ2 * db2j - dlogc_beta * dbeta;
    }
    if (two && free_alpha) {
      gal = law == 3 ? -W2 * (b.kappa * dk2 + o.beta * db2) + sA + sQ : -W2 * b.kappa * dk2 + sA;
      gal *= dal;
    }
  } else {
    const double c = std::sqrt(1.0 + g1 * g1 + g2 * g2);
    for (int i = 0; i < n; ++i) {
      const double wa = w1[i], wb = two ? w2[i] : 0.0;
      if (wa + wb <= 0.0) continue;
      project(b, y(i, 0), y(i, 1), y(i, 2), true, p);
      const double Q1 = p.u * p.u - p.v * p.v, Q2 = 2.0 * p.u * p.v, S = p.u * p.u + p.v * p.v;
      const double B = 1.0 + g1 * Q1 + g2 * Q2 + (c - 1.0) * S;
      double lA, lB, lC = 0.0, cA, cB, cmu;
      if (law == 0) {
        value += wa * esag_point(p.A, B, k2, lA, lB);
        cA = wa * lA; cB = wa * lB; cmu = -wa;
        if (wb > 0.0) {
          double lA2, lB2;
          value += wb * esag_point(al * p.A, B, al * al * k2, lA2, lB2);
          cA += wb * al * lA2; cB += wb * lB2; cmu -= wb * al * al;
          gal += wb * (lA2 * p.A - al * k2);
        }
      } else {
        value += wa * sespc_point(p.A, B, 1.0 + k2, lA, lB, lC);
        cA = wa * lA; cB = wa * lB; cmu = 2.0 * wa * lC;
      }
      const double cu = cB * (2.0 * p.u * g1 + 2.0 * p.v * g2 + 2.0 * p.u * (c - 1.0));
      const double cv = cB * (-2.0 * p.v * g1 + 2.0 * p.u * g2 + 2.0 * p.v * (c - 1.0));
      for (int j = 0; j < 3; ++j) {
        gmu[j] += cA * y(i, j) + cmu * b.mu[j] + cu * p.du[j] + cv * p.dv[j];
      }
      gg[0] += cB * (Q1 + g1 * S / c);
      gg[1] += cB * (Q2 + g2 * S / c);
      wsum += wa + wb;
    }
    gal *= dal;
  }

  NumericVector grad(x.size());
  for (int j = 0; j < 3; ++j) grad[j] = -gmu[j] / wsum;
  grad[3] = -gg[0] / wsum; grad[4] = -gg[1] / wsum;
  if (free_alpha) grad[5] = -gal / wsum;
  double val = -value / wsum;
  if (!std::isfinite(val)) val = R_PosInf;
  return List::create(_["value"] = val, _["gradient"] = grad);
}
