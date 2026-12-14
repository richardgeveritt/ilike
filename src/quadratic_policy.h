#ifndef QUADRATICPOLICY_H
#define QUADRATICPOLICY_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include "parameters.h"

namespace ilike
{

// (TW3, dev/algorithms/state-space.md) A log-quadratic policy of controlled
// SMC (Heng, Bishop, Deligiannidis & Doucet; Huang, Everitt & Tamborrino):
// for k = 0, ..., T,
//
//   -log psi_k(x) = x' A_k x + b_k' x + c_k,
//
// on the state stacked as a vector (`variables`, in that order, each matrix
// by its elements), with psi_{T+1} = 1. For a Gaussian kernel N(m, S):
//
//   log K(psi_k) = log int N(x; m, S) psi_k(x) dx
//                = -(1/2) log|I + 2 S A_k| + (1/2) h' P^{-1} h - (1/2) m' S^{-1} m - c_k,
//   K^psi_k      = N(P^{-1} h, P^{-1}),  P = S^{-1} + 2 A_k,  h = S^{-1} m - b_k,
//
// which needs P positive definite. Step k is the time index of the
// particle filter minus its first index; the kernels read it from the
// filter's index variable (a schedule variable every particle shares).
class QuadraticPolicy
{
public:

  QuadraticPolicy() {}
  QuadraticPolicy(const std::vector<std::string> &variables_in,
                  const std::string &index_name_in,
                  size_t first_index_in,
                  size_t steps_in,
                  size_t dimension_in);

  // the coefficients of step k (dimension checked)
  void set_step(size_t k, const arma::mat &A_in, const arma::colvec &b_in, double c_in);
  const arma::mat& get_A(size_t k) const { return this->A[k]; }
  const arma::colvec& get_b(size_t k) const { return this->b[k]; }
  double get_c(size_t k) const { return this->c[k]; }
  size_t number_of_steps() const { return this->A.size(); }
  size_t dimension() const { return this->d; }
  const std::vector<std::string>& get_variables() const { return this->variables; }

  // the step of a particle's parameters (from the index variable)
  size_t step_of(const Parameters &parameters) const;
  size_t step_of_index(size_t time_index) const;

  // the state of `parameters` as a vector (in `variables`' order), and back
  arma::colvec stack(const Parameters &parameters) const;
  Parameters unstack(const arma::colvec &x, const Parameters &shapes) const;

  double log_value(size_t k, const arma::colvec &x) const; // log psi_k(x) (0 past the last step)
  double log_integral(size_t k, const arma::colvec &m, const arma::mat &S) const; // log K(psi_k) (0 past the last step)
  // the moments of K^psi_k (the kernel's own past the last step)
  void twisted_moments(size_t k, const arma::colvec &m, const arma::mat &S,
                       arma::colvec &mean, arma::mat &covariance) const;

  std::string describe_step(size_t k) const;

  // (SD3b) the policy with some elements of the state fixed (exact
  // observations): x' A x + b' x + c at x[fixed] = y, as a quadratic in
  // x[free]: A' = A_ff, b' = b_f + 2 A_fy y, c' = c + y' A_yy y + b_y' y
  static void restrict(const arma::mat &A_in, const arma::colvec &b_in, double c_in,
                       const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                       arma::mat &A_out, arma::colvec &b_out, double &c_out);
  // as log_integral and twisted_moments, for a kernel N(m, S) on x[free]
  // with x[fixed] = y
  double log_integral_given(size_t k, const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                            const arma::colvec &m, const arma::mat &S) const;
  void twisted_moments_given(size_t k, const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                             const arma::colvec &m, const arma::mat &S,
                             arma::colvec &mean, arma::mat &covariance) const;

  // (TW4) log int N(x; m, S) exp(-(x' A x + b' x + c)) dx; false (value
  // untouched) when S^{-1} + 2A is not positive definite
  static bool log_gaussian_integral(const arma::colvec &m, const arma::mat &S,
                                    const arma::mat &A, const arma::colvec &b, double c,
                                    double &value);
  // (TW4) the least-squares fit of V(x) = x' A x + b' x + c to values v at
  // the rows of X (n x d): features x_i x_j (i <= j), x, 1. False if there
  // are too few distinct points
  static bool fit_quadratic(const arma::mat &X, const arma::colvec &v,
                            arma::mat &A, arma::colvec &b, double &c, bool diagonal = false);
  // (TW4) psi_k <- psi_k phi (incremental refinement: the coefficients add)
  void add_to_step(size_t k, const arma::mat &A_in, const arma::colvec &b_in, double c_in);
  // psi = 1 at every step
  void reset();
  // (TW-S3) for a sampler without an index variable (the SMC sampler): the
  // step its kernels use, set by the sampler before each move
  void set_current_step(size_t k) const { this->current_step = k; }
  // (TW-S3) the state's variables and dimension, known at the first particle
  void set_state(const std::vector<std::string> &variables_in, size_t dimension_in);

protected:

  std::vector<std::string> variables;
  std::string index_name;
  size_t first_index = 0;
  size_t d = 0;
  std::vector<arma::mat> A;
  std::vector<arma::colvec> b;
  std::vector<double> c;
  mutable size_t current_step = 0;

  void check_moments(const arma::colvec &m, const arma::mat &S) const;
};

}

#endif
