#ifndef SDEKERNEL_H
#define SDEKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include "proposal_kernel.h"

namespace ilike
{

// (SD1, dev/algorithms/state-space.md) the user's functions of an SDE
// dX = (A X + gamma(X)) dt + Sigma dW
typedef arma::mat (*SDEMatrixPtr)(const Parameters &parameters);
typedef arma::colvec (*SDEDriftPtr)(const arma::colvec &x, const Parameters &parameters);
typedef arma::colvec (*SDEFlowPtr)(const arma::colvec &x, double h, const Parameters &parameters);
typedef double (*SDELogJacobianPtr)(const arma::colvec &x, double h, const Parameters &parameters);
typedef arma::mat (*SDEJacobianPtr)(const arma::colvec &x, const Parameters &parameters);

// (SD1) One step of length h (the filter's time-difference variable) of a
// numerical scheme for the SDE dX = (A X + gamma(X)) dt + Sigma dW, as a
// transition kernel:
//  - Euler–Maruyama: N(x + h (A x + gamma(x)), h Sigma Sigma');
//  - Lie–Trotter (Buckwar et al.): N(e^{Ah} Gamma_h(x), C(h)), Gamma_h the
//    flow of dx/dt = gamma(x) (the user's, or RK4 with flow_steps sub-steps;
//    the identity when there is no gamma), C(h) = int_0^h e^{As} Sigma Sigma'
//    e^{A's} ds (Van Loan's block exponential);
//  - Strang: x' = Gamma_{h/2}(e^{Ah} Gamma_{h/2}(x) + xi), xi ~ N(0, C(h));
//    its density by the change of variables w = Gamma_{h/2}^{-1}(x'): log
//    N(w; e^{Ah} Gamma_{h/2}(x), C(h)) - log|det D Gamma_{h/2}(w)| (the
//    user's flow, inverse flow and log-Jacobian; or, with the drift as
//    expressions (OD5), RK4's map with flow_steps sub-steps, its derivative,
//    and its inverse by Newton's method, all of the map as computed, so that
//    the density is that of the step simulated);
//  - linear noise (OD6): N(m(h), S(h)), dm/dt = F(m), dS/dt = J S + S J' +
//    Sigma Sigma', J the Jacobian of the drift F at m, from m = x and S = 0.
// All but Strang are Gaussian (gaussian_moments), so they can be twisted.
class SDEKernel : public ProposalKernel
{
public:

  enum class Scheme { euler_maruyama, lie_trotter, strang, linear_noise };

  SDEKernel();
  virtual ~SDEKernel();
  SDEKernel(const std::string &variable_in, const std::string &time_difference_in, Scheme scheme_in);
  // (SD3) a state of several variables, stacked in this order; observed:
  // those observed exactly at the observation times (data of the same name)
  SDEKernel(const std::vector<std::string> &variables_in, const std::vector<std::string> &observed_in,
            const std::string &time_difference_in, Scheme scheme_in);

  SDEKernel(const SDEKernel &another);
  void operator=(const SDEKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  // A and Sigma: a matrix, or a function of the parameters
  void set_linear(const arma::mat &A_in) { this->A_value = A_in; this->A_function = NULL; this->has_A = true; }
  void set_linear(SDEMatrixPtr A_in) { this->A_function = A_in; this->has_A = true; }
  void set_diffusion(const arma::mat &Sigma_in) { this->Sigma_value = Sigma_in; this->Sigma_function = NULL; }
  void set_diffusion(SDEMatrixPtr Sigma_in) { this->Sigma_function = Sigma_in; }
  void set_drift(SDEDriftPtr drift_in) { this->drift = drift_in; }
  void set_flow(SDEFlowPtr flow_in) { this->flow = flow_in; }
  void set_inverse_flow(SDEFlowPtr inverse_in) { this->inverse_flow = inverse_in; }
  void set_log_jacobian(SDELogJacobianPtr log_jacobian_in) { this->log_jacobian = log_jacobian_in; }
  // (FN1) the flow, its inverse and log-Jacobian given per variable, in the
  // state's order (each a function of that variable alone): the nonlinear
  // part acts on each variable separately, so with exact observations the
  // Strang step can be inverted on the observed variables alone
  void set_flows(const std::vector<SDEFlowPtr> &flows_in) { this->flows = flows_in; }
  void set_inverse_flows(const std::vector<SDEFlowPtr> &inverse_in) { this->inverse_flows = inverse_in; }
  void set_log_jacobians(const std::vector<SDELogJacobianPtr> &log_jacobians_in) { this->log_jacobians = log_jacobians_in; }
  void set_flow_steps(size_t steps) { this->flow_steps = steps; }
  // (OD5) the whole drift F(x), in place of A x + gamma(x): gamma is then
  // F(x) - A x. The Jacobian is of what is given, F or gamma; reads(i, j) is
  // not 0 if its element i reads the state's element j
  void set_whole_drift(SDEDriftPtr drift_in) { this->whole_drift = drift_in; }
  void set_jacobian(SDEJacobianPtr jacobian_in, const arma::mat &reads) { this->jacobian = jacobian_in; this->reads_state = reads; }
  // Lie-Trotter's flow by rk45 if above 0; linear noise's solver
  void set_tolerances(double relative, double absolute) { this->tolerance = relative; this->absolute_tolerance = absolute; }
  // (C3420) these two by the implicit method, for a stiff drift
  void set_stiff(bool stiff_in) { this->stiff = stiff_in; }
  // refuses a scheme without what it needs
  void check() const;

  // (SD3) the observed variables (empty: none observed exactly)
  const std::vector<std::string> &get_observed() const { return this->observed; }
  // as a filter's transition proposal: at an observation step, the step
  // conditioned on the observed variables' data
  void set_exact_observations(bool exact_in) { this->exact = exact_in; }
  void set_observation_step(bool observing_in) { this->observing = observing_in; }
  // the observed variables' values at the step's observation time (the filter's)
  void set_observed_data(const Data* observed_data_in) { this->observed_values = observed_data_in; }
  void set_observed_values(const Data* values) { this->observed_values = values; }
  bool observed_step(const Particle &from, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                     arma::colvec &mean, arma::mat &covariance) const;
  // (SD3b) the step from `from` conditioned on the observed variables
  // taking `values`: the free elements' moments, the log density of the
  // values under the step (the model's kernel; any mode)
  void conditioned_step(const Parameters &from, const Data &values, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                        arma::colvec &mean, arma::mat &covariance, double &log_marginal) const;
  const std::vector<std::string> &get_variables() const { return this->variables; }
  Scheme get_scheme() const { return this->scheme; }
  // (SD3) the observed elements of the stack and the others, for the shapes of `like`
  void observed_split(const Parameters &like, arma::uvec &o, arma::uvec &l) const;

  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const;
  // (FN1b) Strang: Gaussian in w = flow_{h/2}^{-1}(x')
  bool coordinate_moments(const Particle &from, std::vector<std::string> &variables,
                          arma::colvec &mean, arma::mat &covariance) const;
  arma::colvec to_coordinates(const arma::colvec &x, const Parameters &like) const;
  arma::colvec to_state(const arma::colvec &w, const Parameters &like) const;
  double coordinates_log_jacobian(const arma::colvec &w, const Parameters &like, bool latent_only) const;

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

  void make_copy(const SDEKernel &another);

  double step_length(const Parameters &parameters) const;
  arma::mat A_at(const Parameters &parameters, size_t d) const;
  arma::mat Sigma_at(const Parameters &parameters) const;
  arma::colvec gamma_at(const arma::colvec &x, const Parameters &parameters) const;
  arma::colvec flow_at(const arma::colvec &x, double h, const Parameters &parameters) const;
  // (OD5) gamma as a function of x alone, with A computed once: from the
  // function given, or as F(x) - A x; and its Jacobian
  bool has_nonlinear() const { return (this->drift != NULL) || (this->whole_drift != NULL); }
  arma::colvec nonlinear_part(const arma::colvec &x, const arma::mat &A, const Parameters &parameters) const;
  // RK4's map over h, on the elements marked (the others stay), and its derivative
  bool numerical_flow() const { return (this->flow == NULL) && this->flows.empty() && (this->jacobian != NULL); }
  arma::colvec map_flow(const arma::colvec &x, double h, const Parameters &parameters, const arma::uvec &marked, arma::mat *derivative) const;
  arma::colvec map_inverse(const arma::colvec &x, double h, const Parameters &parameters, const arma::uvec &marked) const;
  arma::uvec marked(int which, const Parameters &like) const;
  void linear_noise_moments(const Parameters &parameters, const arma::colvec &x, double h, const arma::mat &A, const arma::mat &Sigma,
                            arma::colvec &mean, arma::mat &covariance) const;
  // (FN1) the Strang scheme's half flow, its inverse and log|det| of its
  // Jacobian at w (joint, or per variable); the inverse and log-Jacobian
  // on some variables only: which = 0 all, 1 the observed, 2 the others
  bool per_variable() const { return !this->flows.empty(); }
  arma::colvec strang_flow(const arma::colvec &x, double h, const Parameters &like, int which = 0) const;
  arma::colvec strang_inverse(const arma::colvec &x, double h, const Parameters &like, int which = 0) const;
  double strang_log_jacobian(const arma::colvec &w, double h, const Parameters &like, int which = 0) const;
  // the elements of each variable in the stack (start, number)
  std::vector<std::pair<arma::uword, arma::uword>> blocks(const Parameters &like) const;
  bool is_observed(const std::string &variable) const;
  // e^{Ah} and C(h)
  void ou_step(const arma::mat &A, const arma::mat &Sigma, double h, arma::mat &eAh, arma::mat &C) const;
  // the Gaussian step of Euler–Maruyama or Lie–Trotter, or Strang's inner one (from Gamma_{h/2}(x))
  void moments(const Parameters &parameters, const arma::colvec &x, arma::colvec &mean, arma::mat &covariance) const;
  Parameters shaped(const arma::colvec &x, const Parameters &like) const;
  arma::colvec stacked(const Parameters &parameters) const;
  arma::colvec observed_data() const;
  // the step conditioned on the observed elements being y: the latent ones' Gaussian
  void conditioned(const arma::colvec &mean, const arma::mat &covariance, const arma::uvec &o, const arma::uvec &l,
                   const arma::colvec &y, arma::colvec &latent_mean, arma::mat &latent_covariance) const;
  bool conditioning() const { return this->exact && this->observing && !this->observed.empty(); }

  std::vector<std::string> variables;
  std::vector<std::string> observed;
  bool exact = false;
  bool observing = false;
  Data* data = NULL;
  const Data* observed_values = NULL;
  std::string time_difference;
  Scheme scheme = Scheme::lie_trotter;
  bool has_A = false;
  arma::mat A_value;
  SDEMatrixPtr A_function = NULL;
  arma::mat Sigma_value;
  SDEMatrixPtr Sigma_function = NULL;
  SDEDriftPtr drift = NULL;
  SDEFlowPtr flow = NULL;
  SDEFlowPtr inverse_flow = NULL;
  SDELogJacobianPtr log_jacobian = NULL;
  std::vector<SDEFlowPtr> flows;
  std::vector<SDEFlowPtr> inverse_flows;
  std::vector<SDELogJacobianPtr> log_jacobians;
  size_t flow_steps = 10;
  SDEDriftPtr whole_drift = NULL;
  SDEJacobianPtr jacobian = NULL;
  arma::mat reads_state;
  double tolerance = 0.0;
  double absolute_tolerance = 0.0;
  bool stiff = false;
  Parameters* proposal_parameters = NULL;
};

}

#endif
