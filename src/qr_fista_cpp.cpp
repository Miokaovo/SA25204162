#include <Rcpp.h>
using namespace Rcpp;

//' Penalized quantile regression via FISTA (Rcpp version)
//'
//' C++ implementation of the FISTA solver for the \eqn{\ell_1}-penalized
//' quantile regression after convolution smoothing of the check loss.  It
//' mirrors the pure R function \code{\link{qr_fista}} (without observation
//' weights); the Lipschitz constant is estimated by the power method.
//'
//' @param X Numeric design matrix of dimension \eqn{n \times p}.
//' @param y Numeric response vector of length \eqn{n}.
//' @param tau Quantile level in (0, 1).
//' @param lambda Non-negative penalty parameter.
//' @param h Bandwidth of the convolution smoothing.
//' @param iter Maximum number of iterations.
//' @param tol Convergence tolerance.
//'
//' @return A numeric vector of length \eqn{p} with the estimated coefficients.
//' @export
//' @examples
//' set.seed(1)
//' X <- matrix(rnorm(60 * 5), 60, 5)
//' y <- X[, 1] + rnorm(60)
//' qr_fista_cpp(X, y, 0.5, 0.1)
// [[Rcpp::export]]
NumericVector qr_fista_cpp(NumericMatrix X, NumericVector y, double tau = 0.5,
                           double lambda = 0.1, double h = 0.05,
                           int iter = 800, double tol = 1e-4) {
  int n = X.nrow();
  int p = X.ncol();
  if (y.size() != n) {
    Rcpp::stop("'y' must have length nrow(X).");
  }

  // Lipschitz constant of the smooth loss gradient: largest eigenvalue of
  // X'X / (4 h n), estimated by the power method.
  NumericVector v(p, 1.0 / std::sqrt((double) p));
  NumericVector u(p);
  double lmax = 0.0;
  for (int it = 0; it < 40; ++it) {
    NumericVector tmp(n, 0.0);
    for (int j = 0; j < p; ++j) {
      double vj = v[j];
      for (int i = 0; i < n; ++i) tmp[i] += X(i, j) * vj;
    }
    double q = 0.0;
    for (int i = 0; i < n; ++i) q += tmp[i] * tmp[i];
    lmax = q;
    for (int j = 0; j < p; ++j) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += X(i, j) * tmp[i];
      u[j] = s;
    }
    double nrm = 0.0;
    for (int j = 0; j < p; ++j) nrm += u[j] * u[j];
    nrm = std::sqrt(nrm);
    if (nrm == 0.0) break;
    for (int j = 0; j < p; ++j) v[j] = u[j] / nrm;
  }
  double L = lmax / (4.0 * h * (double) n);
  if (!(L > 0.0)) {
    Rcpp::stop("The Lipschitz constant is zero; check the design matrix.");
  }
  double step = 1.0 / L;

  NumericVector b(p, 0.0), z(p, 0.0), bn(p), mu(n), g(p), pr(n);
  double t = 1.0;
  for (int it = 0; it < iter; ++it) {
    for (int i = 0; i < n; ++i) mu[i] = 0.0;
    for (int j = 0; j < p; ++j) {
      double zj = z[j];
      for (int i = 0; i < n; ++i) mu[i] += X(i, j) * zj;
    }
    for (int i = 0; i < n; ++i) {
      double d = (mu[i] - y[i]) / h;
      pr[i] = 1.0 / (1.0 + std::exp(d));
    }
    for (int j = 0; j < p; ++j) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += X(i, j) * (tau - pr[i]);
      g[j] = s / (double) n;
    }
    for (int j = 0; j < p; ++j) {
      double zz = z[j] - step * g[j];
      double a = std::fabs(zz) - step * lambda;
      bn[j] = a > 0.0 ? (zz > 0.0 ? a : -a) : 0.0;
    }
    double mx = 0.0;
    for (int j = 0; j < p; ++j) {
      double d = std::fabs(bn[j] - b[j]);
      if (d > mx) mx = d;
    }
    if (mx < tol) {
      for (int j = 0; j < p; ++j) b[j] = bn[j];
      break;
    }
    double tn = (1.0 + std::sqrt(1.0 + 4.0 * t * t)) / 2.0;
    for (int j = 0; j < p; ++j) {
      z[j] = bn[j] + ((t - 1.0) / tn) * (bn[j] - b[j]);
    }
    for (int j = 0; j < p; ++j) b[j] = bn[j];
    t = tn;
  }
  return b;
}
