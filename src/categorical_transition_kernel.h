#ifndef CATEGORICALTRANSITIONKERNEL_H
#define CATEGORICALTRANSITIONKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>

#include "proposal_kernel.h"
#include "particle.h"
#include "ilike_header.h"
#include "gaussian_proposal_functions_info.h"

namespace ilike
{

// (FS7) the second derivatives of a transition matrix with an adjoint held
// fixed: d/d variable2 sum_ij adjoint_ij dP_ij/d variable1 (|variable1| x |variable2|)
typedef arma::mat (*MatrixHVPPtr)(const std::string &variable1, const std::string &variable2,
                                  const arma::mat &adjoint, const Parameters &parameters);

// (FS1, dev/algorithms/state-space.md FS) the transition of a state with
// finitely many values 1..K, transition x = categorical(matrix = P): the new
// value is drawn from row x of the K x K matrix P (rows sum to 1), which may
// read the parameters, the time variables and the time's data. Its density
// log P(previous, new) makes it usable by every algorithm that uses a
// transition model (particle filters, conditional SMC, the complete-data
// density); transition_matrix gives the whole matrix to the forward filter.
// Not named "HMM...": HMMFactors etc. are the general state-space structure.
class CategoricalTransitionKernel : public ProposalKernel
{

public:

  CategoricalTransitionKernel();
  virtual ~CategoricalTransitionKernel();

  CategoricalTransitionKernel(const std::string &variable_in,
                              GetMatrixPtr matrix_in);

  CategoricalTransitionKernel(const CategoricalTransitionKernel &another);
  void operator=(const CategoricalTransitionKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  // P at these parameters (with the time's schedule variables and data
  // merged in by the caller), checked: square, and rows summing to 1. An
  // entry outside [0, 1] (or not a number) is a parameter outside the
  // model's range, not a mistake in writing it: with valid given it is set
  // to false (the density is then zero), without it the call stops (a draw
  // cannot be made). A square matrix of valid entries whose rows do not sum
  // to 1 is refused either way.
  arma::mat transition_matrix(const Parameters &parameters, bool* valid = NULL) const;
  const std::string& get_variable() const { return this->variable; }

  // (C376) the vector-Jacobian product of P when it is an expression of the
  // parameters or a template; NULL otherwise; numeric: P is numbers (no
  // parameter changes it, so its gradient is zero)
  void set_vjp(MatrixVJPPtr vjp_in) { this->vjp = vjp_in; }
  void set_numeric(bool numeric_in) { this->numeric = numeric_in; }
  bool has_parameter_gradient(const std::string &variable) const;
  arma::mat parameter_gradient_of_log(const std::string &variable,
                                      const Parameters &proposed_parameters,
                                      const Parameters &old_parameters) const;
  // (FS4) sum_ij W(i, j) d/dtheta log P(i, j) at old_parameters, for a
  // K x K weight matrix W (zero where P is zero): one vector-Jacobian
  // product with adjoint W / P (zero when P is numbers)
  arma::mat weighted_parameter_gradient_of_log(const std::string &variable, const arma::mat &weights,
                                               const Parameters &old_parameters) const;
  // (FS13) sum_ij adjoint(i, j) dP(i, j)/d variable (the vector-Jacobian product; zero for numbers)
  arma::mat adjoint_gradient(const std::string &variable, const arma::mat &adjoint, const Parameters &old_parameters) const;
  // (FS7) sum_ij W(i, j) d^2/d variable1 d variable2 log P(i, j) =
  // hvp(W / P) - sum_ij W_ij / P_ij^2 dP_ij/d variable1 dP_ij/d variable2^T
  // (zero when P is numbers; refused without P's second derivatives)
  void set_hvp(MatrixHVPPtr hvp_in) { this->hvp = hvp_in; }
  bool has_parameter_hessian() const { return this->numeric || ((this->vjp != NULL) && (this->hvp != NULL)); }
  arma::mat weighted_parameter_hessian_of_log(const std::string &variable1, const std::string &variable2, const arma::mat &weights,
                                              const Parameters &old_parameters) const;
  // (FS7) d log P(i, j)/d variable for every pair: K x K entries, each the
  // gradient as a column (vectorised), for the score's covariance
  std::vector<arma::colvec> parameter_gradients_of_log(const std::string &variable, const Parameters &old_parameters) const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  double specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                  const Parameters &old_parameters) const;
  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;

  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const Particle &particle) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const std::string &variable,
                                const Particle &particle) const;

  arma::mat specific_gradient_of_log(const std::string &variable,
                                     const Particle &proposed_particle,
                                     const Particle &old_particle);
  arma::mat specific_subsample_gradient_of_log(const std::string &variable,
                                               const Particle &proposed_particle,
                                               const Particle &old_particle);

  void make_copy(const CategoricalTransitionKernel &another);

  // the state's value (1..K) in these parameters, checked
  size_t value_of(const Parameters &parameters, size_t K, const std::string &which) const;

  std::string variable;
  GetMatrixPtr matrix = NULL;
  MatrixVJPPtr vjp = NULL;
  MatrixHVPPtr hvp = NULL; // (FS7)
  bool numeric = false;

};

}

#endif
