#ifndef MIXTUREPROPOSALKERNEL_H
#define MIXTUREPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>

#include "independent_proposal_kernel.h"
#include "resampling_scheme.h"

namespace ilike
{

// (dev/algorithms/smc.md MIS-1) An importance proposal made of J component
// proposals q_1, ..., q_J with weights alpha (multiple importance sampling,
// Veach & Guibas 1995; Medina-Aguayo & Everitt 2025, section 2).
//
// Each point carries its component's label l (1-based, the variable
// label_name). How the labels of a generation of N points are drawn is the
// allocation: one of the shared resampling schemes applied to alpha
// (multinomial: iid labels; stratified, systematic, residual: counts n_j
// close to N alpha_j). The labels are drawn once per generation
// (prepare_positions, from its own stream of the generation's seed) and
// point i takes label i (independent_simulate_at), so sequential, chunked
// and parallel runs draw the same points. A draw without a position (outside
// the first generation of IS or SMC) takes an iid label from alpha.
//
// c_j is alpha_j for iid labels, and n_j / N (the realised share) for the
// other allocations. The weight of a point is target / e(x, l), with
//   e(x, l) = c_l q_l(x) / omega_l(x),
// omega a partition of unity over the components (the heuristic):
//  - balance:  omega_l propto c_l q_l, so e = psi(x) = sum_j c_j q_j(x) (the
//              deterministic mixture, BH; with iid labels the RB estimator);
//  - power(k): omega_l propto (c_l q_l)^k;
//  - maximum:  omega_l = 1/#ties at the largest c_j q_j(x), else 0;
//  - none:     omega_l = c_l, constant, so e = q_l(x): each point weighted
//              by its own component alone (the standard MIS estimator).
// Every one gives an unbiased estimate of the normalising constant
// (Veach & Guibas, Prop. 1 of Medina-Aguayo & Everitt). Only balance does
// not read the label, so only it is a density in x alone.
class MixtureProposalKernel : public IndependentProposalKernel
{
public:

  enum class Heuristic { balance, power, maximum, none };

  MixtureProposalKernel();
  virtual ~MixtureProposalKernel();

  // (takes ownership of the components)
  MixtureProposalKernel(const std::vector<IndependentProposalKernel*> &components_in,
                        const std::vector<double> &weights_in,
                        ResamplingScheme allocation_in,
                        Heuristic heuristic_in,
                        double power_in,
                        const std::string &label_name_in,
                        bool label_given_in = false,
                        const std::vector<size_t> &groups_in = std::vector<size_t>(),
                        bool gaussian_allowed = true);

  MixtureProposalKernel(const MixtureProposalKernel &another);
  void operator=(const MixtureProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;

  double evaluate_independent_kernel(const Parameters &proposed_particle) const;
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const;

  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  Parameters independent_simulate(RandomNumberGenerator &rng,
                                  const Parameters &conditioned_on_parameters) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const Parameters &conditioned_on_parameters) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const std::string &variable) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const std::string &variable,
                                            const Parameters &conditioned_on_parameters) const;

  // the labels of a generation, drawn by position
  bool draws_by_position() const { return true; }
  void prepare_positions(size_t seed, size_t number_of_points) const;
  Parameters independent_simulate_at(RandomNumberGenerator &rng, size_t position) const;
  Parameters independent_simulate_at(RandomNumberGenerator &rng, size_t position,
                                     const Parameters &conditioned_on_parameters) const;

  arma::mat independent_gradient_of_log(const std::string &variable,
                                        const Parameters &proposed_particle);
  arma::mat subsample_independent_gradient_of_log(const std::string &variable,
                                                  const Parameters &proposed_particle);

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);

  // for the results: the label's name, the number of components, and the
  // counts n_j of the last generation drawn by position (empty if none)
  const std::string &get_label_name() const { return this->label_name; }
  size_t number_of_components() const { return this->components.size(); }
  std::vector<size_t> last_counts() const;
  bool stratified_allocation() const { return this->allocation != ResamplingScheme::multinomial; }
  // (MIS-2) only balance's e(x, l) = psi(x) is a density of x alone, the
  // start of an annealed path from the proposal
  bool density_of_x_alone() const { return (this->heuristic == Heuristic::balance) && this->groups.empty(); }
  // (MIS-4) whether the components' densities are evaluated together (all
  // Gaussian, of the same variables)
  bool uses_gaussian_path() const { return this->gaussian; }
  // (MIS-5, APIS) the Gaussian path's variables, a component's mean moved
  // (each component a Gaussian of one variable), and the path remade after
  const std::vector<std::string> &get_gaussian_variables() const { return this->gaussian_variables; }
  void set_component_mean(size_t component, const arma::colvec &mean);
  void refresh_gaussian() { this->prepare_gaussian(); }

  // (MIS-3) the extended path, on the point and its label together
  // (Medina-Aguayo & Everitt, section 3): chosen by naming the label
  // (label = …) in a run that anneals from the mixture. Then the mixture's
  // density is that of the pair, c_l q_l(x), the start of the path, and
  // log_partition_weight gives log omega_l(x), the factor nu_l(x) of the
  // extended target gamma(x) nu_l(x).
  bool extended_path_requested() const { return this->label_given; }
  void set_extended(bool extended_in) { this->extended = extended_in; }
  bool is_extended() const { return this->extended; }
  double log_partition_weight(const Parameters &proposed_particle) const;
  // (MIS-3 extras) gradients: of the mixture's density (psi, or c_l q_l on
  // the extended path) and of log omega_l, from the components' gradients
  bool independent_gradient_available(const std::string &variable) const;
  bool gives_independent_gradient() const
  {
    for (const auto &k : this->components)
      if (!k->gives_independent_gradient())
        return false;
    return true;
  }
  arma::mat log_partition_weight_gradient(const std::string &variable, const Parameters &proposed_particle) const;

protected:

  void make_copy(const MixtureProposalKernel &another);

  // the density of the point drawn, e(x, l) of the heuristic, and the
  // point's own component (J if none)
  double log_effective_density(const Parameters &proposed_particle) const;
  double heuristic_log_density(const Parameters &proposed_particle, size_t own) const;
  size_t own_component(const Parameters &proposed_particle) const;
  arma::mat component_gradient(size_t component, const std::string &variable, const Parameters &proposed_particle) const;
  arma::mat heuristic_log_density_gradient(const std::string &variable, const Parameters &proposed_particle, size_t own) const;
  // (MIS-4) log c_j + log q_j(x) for the components of partition group
  // `group` (all, for group = number of groups), -inf elsewhere
  void log_terms(const Parameters &proposed_particle, size_t group, arma::colvec &terms) const;
  void prepare_gaussian();
  void set_group_shares() const;
  size_t draw_label(RandomNumberGenerator &rng) const;
  Parameters labelled(Parameters drawn, size_t label) const;

  std::vector<std::unique_ptr<IndependentProposalKernel>> components;
  arma::colvec weights;                // alpha (sums to one)
  arma::colvec cumulative_weights;
  ResamplingScheme allocation;
  Heuristic heuristic;
  double power;
  std::string label_name;
  bool label_given = false;
  bool extended = false;

  // (MIS-4) the partial balance heuristic (Elvira et al. 2015): a fixed
  // partition of the components into groups (0-based, one per component;
  // empty: one group), each point's denominator over its own group,
  // e = sum_{j in g} c_j q_j / C_g with C_g = sum_{j in g} c_j
  std::vector<size_t> groups;
  size_t number_of_groups = 1;
  mutable arma::colvec log_group_share; // log C_g

  // (MIS-4) all-Gaussian components: q_j(x) = N(x; mu_j, Sigma_j) computed
  // together, per block of components with the same covariance and group:
  // ||R (x - mu_j)||^2 for every j of the block as one matrix operation
  // (R' R = Sigma^-1), instead of one call (and its allocations) per component
  struct GaussianBlock
  {
    arma::mat R;                  // d x d
    arma::mat whitened_means;     // d x J_b, columns R mu_j
    arma::uvec members;           // the components (indices)
    double log_constant;          // -d/2 log 2 pi - 1/2 log det Sigma
    size_t group;                 // partition group
  };
  bool gaussian = false;
  std::vector<std::string> gaussian_variables;
  size_t gaussian_dimension = 0;
  std::vector<GaussianBlock> gaussian_blocks;

  // the current generation's labels (0-based) and log c_j: set before a
  // generation is drawn (prepare_positions), read while it is drawn and
  // weighted
  mutable std::vector<size_t> labels;
  mutable arma::colvec log_c;
};

}

#endif
