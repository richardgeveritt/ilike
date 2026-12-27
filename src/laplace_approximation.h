#ifndef LAPLACEAPPROXIMATION_H
#define LAPLACEAPPROXIMATION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <Eigen/Sparse>
#include "independent_proposal_kernel.h"

namespace ilike
{

class Transform;

// (L, C552, dev/algorithms/optimisation.md) the Laplace approximation of a
// density pi(z) on R^d: N(m, Sigma), m the mode, Sigma = (-grad^2 log pi(m))^-1,
// and the log of its integral, log pi(m) + (d/2) log 2 pi + (1/2) log|Sigma|.
// pi is given by functions (log, gradient, and the Hessian, which may be
// unavailable: then central differences of the gradient), so the class serves
// Laplace() over a model's parameters now and, later, an inner approximation
// of a latent field in a factor (INLA: integrate x with laplace(…)).
struct LaplaceTarget
{
  std::function<double(const arma::colvec&)> log;
  std::function<arma::colvec(const arma::colvec&)> gradient;
  // FALSE: no second derivatives (the Hessian is then made by differences)
  std::function<bool(const arma::colvec&, arma::mat&)> hessian;
  // (I3b, C556) the Hessian as a sparse matrix (when set, Newton's method
  // and log|H| use a sparse Cholesky factor)
  std::function<void(const arma::colvec&, Eigen::SparseMatrix<double>&)> sparse_hessian;
  // (C556) with the sparse route, a part -u u' of the Hessian left out of
  // sparse_hessian (log and gradient include it): a soft sum-to-zero term,
  // whose Hessian is dense; Sherman-Morrison in the solves, the determinant
  // lemma in log|H|
  // ((C587) one column per soft term: a part -U U' of the Hessian)
  arma::mat rank_one;
  // (C558) an exact linear constraint A z = e (A's rows; none when empty):
  // the mode is sought on {A z = e}, the Gaussian is conditioned on it
  // (kriging, as R-INLA), and the integral is taken against a point mass at
  // A z = e, the limit of a soft constraint (with its normaliser)
  arma::mat constraint;
  arma::colvec constraint_value;
};

// (I3b, C559) selected inversion: the diagonal of (P + U U')^-1, conditioned
// on A z = e when A has rows, from the sparse Cholesky factor of P, without
// forming the inverse. Takahashi's recurrences give P^-1 on the pattern of the
// factor (every entry they need is on it), so the cost is that of the factor's
// columns squared, not n^2; the low-rank part (Woodbury) and the constraint
// (kriging) then correct the diagonal with k + 1 more solves.
arma::colvec selected_variances(const Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> &llt, const arma::mat &U, const arma::mat &A);

class LaplaceApproximation
{
public:
  // Newton's method with a backtracking line search from z0, stopping when the
  // gradient's norm is below tolerance (or at max_iterations); then the
  // Gaussian at the point reached. Stops with a message if pi's Hessian there
  // is not negative definite.
  void fit(const LaplaceTarget &target, const arma::colvec &z0, double tolerance, size_t max_iterations);

  // (with a constraint: chol_lower is a square root of the singular
  // covariance, not triangular, and log_density is refused)
  // (C561) above the dense limit, from the sparse factor: mode + Sigma b with
  // b = Perm' L e1 + U e2 (covariance P + U U'), conditioned by kriging
  arma::colvec draw(RandomNumberGenerator &rng) const;
  double log_density(const arma::colvec &z) const;
  // (I4 (c)) the Gaussian's log density at z, in the evidence's convention:
  // -(d - k)/2 log 2 pi - log|Sigma|/2 - (z - m)'P(z - m)/2, P the precision
  // (-grad^2 log pi at the mode; with a constraint, on its subspace, where P_c
  // is P), so that log_evidence = log pi(m) - this at m. From the dense
  // precision, or the sparse one with the low-rank part
  double log_gaussian(const arma::colvec &z) const;
  arma::mat dense_precision;   // (I4 (c)) the dense route's -grad^2 log pi at the mode
  arma::uword constraint_count = 0;

  arma::colvec mode;
  arma::mat covariance;
  // (C559) the marginal variances: covariance's diagonal, or, when the field
  // is too large for the dense covariance, from selected inversion
  arma::colvec variances;
  // L, L L' = Sigma: made on first use by draw or log_density (C559: an
  // integrated factor never needs it, and it costs O(n^3))
  mutable arma::mat chol_lower;
  double log_target = 0.0;      // log pi(m)
  double log_evidence = 0.0;    // log of the integral
  double log_det_covariance = 0.0;
  size_t iterations = 0;
  double gradient_norm = 0.0;
  bool converged = false;
  bool hessian_by_differences = false;
  bool search_by_lbfgs = false; // (L3) the search was L-BFGS (an exact gradient, no Hessian)
  // (C554) no gradient (a factor that integrates by Laplace, say): the
  // gradient by central differences of log pi, the Hessian by second differences
  bool numeric_gradient = false;
  // (C556) the sparse route was used; the precision -H at the mode (sparse);
  // the dense covariance is made only up to dense_limit elements
  bool sparse_used = false;
  bool constrained = false; // (C558)
  Eigen::SparseMatrix<double> precision;
  size_t dense_limit = 3000;

  // (I4) for the gradient through an integrated Laplace approximation: Sigma b,
  // and Sigma's entries (rows(i), columns(i)) on the Hessian's pattern. From the
  // dense covariance when there is one; above the dense limit from the sparse
  // factor (kept), by Woodbury and kriging for Sigma b, and for the entries by
  // selected inversion with the same corrections
  arma::colvec covariance_times(const arma::colvec &b) const;
  arma::colvec covariance_entries(const std::vector<arma::uword> &rows, const std::vector<arma::uword> &columns) const;
  std::shared_ptr<Eigen::SimplicialLLT<Eigen::SparseMatrix<double>>> factor;
  arma::mat low_rank;          // U (the soft term's u, and A' with a constraint)
  arma::mat constraint_rows;   // A
  // (C561) made once with the kept factor: V = P^-1 U and C = I + U'V
  // (Woodbury), W = (P + U U')^-1 A' (kriging); never changed after the fit,
  // so an approximation shared between copies is safe to read in parallel
  arma::mat woodbury_V, woodbury_C, kriging_W;

private:
  const arma::mat& root() const;
  arma::mat hessian_at(const LaplaceTarget &target, const arma::colvec &z);
  void fit_sparse(const LaplaceTarget &target, const arma::colvec &z0, double tolerance, size_t max_iterations);
  arma::colvec gradient_at(const LaplaceTarget &target, const arma::colvec &z);
};

// The Laplace approximation as an independent proposal on the model's scale:
// z ~ N(m, Sigma) on the transformed scale (stacked variables), x = x(z); its
// log density at x is log N(z(x); m, Sigma) + log|dz/dx|. Used by Laplace()
// to draw (and weight) through the importance sampler. The transform is held
// here (not as the ProposalKernel's, so that evaluate_independent_kernel is
// on x, as importance sampling calls it).
class LaplaceProposalKernel : public IndependentProposalKernel
{
public:
  LaplaceProposalKernel();
  LaplaceProposalKernel(const std::vector<std::string> &variables_in, const Parameters &shapes_in,
                        const arma::colvec &mean_in, const arma::mat &covariance_in, const Transform* transform_in);
  // (MP, dev/algorithms/kalman.md) a multivariate t with these degrees of
  // freedom, the same centre and the covariance as its scale matrix, in place
  // of the Gaussian: a proposal whose tails are heavier than the target's
  void set_degrees_of_freedom(double degrees_of_freedom_in);
  // (A, dev/algorithms/optimisation.md) the Gaussian of a Laplace approximation
  // of one variable (rows x cols) itself: draws and densities through it (its
  // sparse factor above the dense limit, an exact constraint kept: C561, C563)
  LaplaceProposalKernel(std::shared_ptr<const LaplaceApproximation> source_in, const std::string &variable_in,
                        arma::uword rows_in, arma::uword cols_in);
  // (B2 stage 2) of several variables, z = (vec x, vec u, …), with their shapes
  LaplaceProposalKernel(std::shared_ptr<const LaplaceApproximation> source_in, const std::vector<std::string> &variables_in,
                        const Parameters &shapes_in);
  virtual ~LaplaceProposalKernel();
  LaplaceProposalKernel(const LaplaceProposalKernel &another);
  void operator=(const LaplaceProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;

  double evaluate_independent_kernel(const Parameters &proposed_particle) const;
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const;
  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable,
                                            const Parameters &conditioned_on_parameters) const;
  bool gives_independent_gradient() const { return false; }
  arma::mat independent_gradient_of_log(const std::string &variable, const Parameters &proposed_particle);
  arma::mat subsample_independent_gradient_of_log(const std::string &variable, const Parameters &proposed_particle);

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);

protected:
  void make_copy(const LaplaceProposalKernel &another);
  std::vector<std::string> variables;
  Parameters shapes;            // each variable's shape (on z, the same as on x for elementwise transforms)
  arma::colvec mean;
  arma::mat chol_lower;
  arma::mat chol_inverse;       // L^-1
  double log_normaliser = 0.0;  // -(d/2) log 2 pi - (1/2) log|Sigma| (or the t's)
  double degrees_of_freedom = 0.0; // (MP) of the t; 0: Gaussian
  std::unique_ptr<Transform> transform_held;
  // (A) the approximation itself (NULL: the dense mean and covariance above)
  std::shared_ptr<const LaplaceApproximation> source;
  arma::uword rows = 0, cols = 0;
};

}

#endif
