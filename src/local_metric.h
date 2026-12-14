#ifndef LOCALMETRIC_H
#define LOCALMETRIC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

namespace ilike
{

// (C504; Ludkin & Sherlock, Hug and Hop, Section 1.1) the local covariance
// Sigma(x) from the Hessian H of the log target at x: with -H = V diag(l) V',
// Sigma = -H^-1 = V diag(1/l) V' when every eigenvalue l is above epsilon;
// otherwise Sigma = V diag(1/(|l| + epsilon)) V' (the curvature's size along
// each principal direction, whatever its sign). Kept as V and the precisions
// m (l, or |l| + epsilon), so that Sigma, its square root A = V diag(m^-1/2)
// (A A' = Sigma), A^-1 and the log determinant cost O(d^2) once made.
struct LocalMetric
{
  arma::mat V;
  arma::colvec m;
  bool valid = false;

  // (O3) always_shift: |l| + epsilon for every eigenvalue, Spall's (H^2)^1/2 + epsilon I
  static LocalMetric from_hessian(const arma::mat &H, double epsilon, bool always_shift = false)
  {
    LocalMetric metric;
    if (!H.is_finite())
      return metric;
    arma::colvec l;
    arma::mat V;
    arma::mat negative = -0.5*(H + H.t());
    if (!arma::eig_sym(l, V, negative))
      return metric;
    metric.V = V;
    metric.m = (!always_shift && (l.min() > epsilon)) ? l : arma::colvec(arma::abs(l) + epsilon);
    metric.valid = true;
    return metric;
  }

  // Sigma g
  arma::colvec sigma_times(const arma::colvec &g) const { return this->V*((this->V.t()*g)/this->m); }
  // A z (a draw from N(0, Sigma) when z ~ N(0, I))
  arma::colvec root_times(const arma::colvec &z) const { return this->V*(z/arma::sqrt(this->m)); }
  // A^-1 w
  arma::colvec root_inverse_times(const arma::colvec &w) const { return arma::sqrt(this->m) % (this->V.t()*w); }
  // A' g
  arma::colvec root_transpose_times(const arma::colvec &g) const { return (this->V.t()*g)/arma::sqrt(this->m); }
  // log |det A| = -sum(log m)/2
  double log_det_root() const { return -0.5*arma::accu(arma::log(this->m)); }
  // log N(v; 0, Sigma)
  double log_density(const arma::colvec &v) const
  {
    arma::colvec w = this->V.t()*v;
    return -0.5*double(v.n_elem)*std::log(2.0*M_PI) + 0.5*arma::accu(arma::log(this->m)) - 0.5*arma::dot(w % this->m, w);
  }
};

}

#endif
