#include <algorithm>
#include "hooks.h"
#include "mixture_proposal_kernel.h"
#include "smc_adaptor.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "mcmc_adaptor.h"
#include "utils.h"
#include "gaussian_independent_proposal_kernel.h"

namespace ilike
{

MixtureProposalKernel::MixtureProposalKernel()
:IndependentProposalKernel()
{
}

MixtureProposalKernel::~MixtureProposalKernel()
{
}

MixtureProposalKernel::MixtureProposalKernel(const std::vector<IndependentProposalKernel*> &components_in,
                                             const std::vector<double> &weights_in,
                                             ResamplingScheme allocation_in,
                                             Heuristic heuristic_in,
                                             double power_in,
                                             const std::string &label_name_in,
                                             bool label_given_in,
                                             const std::vector<size_t> &groups_in,
                                             bool gaussian_allowed)
:IndependentProposalKernel()
{
  this->components.reserve(components_in.size());
  for (auto k : components_in)
    this->components.emplace_back(k);
  if (this->components.empty())
    ilike::stop("mixture: needs at least one component.");
  if (weights_in.size() != components_in.size())
    ilike::stop("mixture: give one weight per component.");
  this->weights = arma::colvec(weights_in);
  if (!(this->weights.min() > 0.0))
    ilike::stop("mixture: the weights are positive.");
  this->weights = this->weights/arma::accu(this->weights);
  this->cumulative_weights = arma::cumsum(this->weights);
  this->cumulative_weights[this->cumulative_weights.n_elem - 1] = 1.0;
  this->allocation = allocation_in;
  this->heuristic = heuristic_in;
  this->power = power_in;
  this->label_name = label_name_in;
  this->label_given = label_given_in;
  for (auto &k : this->components)
    if (k->get_transform() != NULL)
      ilike::stop("mixture: a component with a transform is not written yet.");
  this->log_c = arma::log(this->weights);
  if (!groups_in.empty())
  {
    if (groups_in.size() != this->components.size())
      ilike::stop("mixture: groups gives one group per component.");
    this->groups = groups_in;
    this->number_of_groups = 1 + *std::max_element(groups_in.begin(), groups_in.end());
    for (size_t g = 0; g < this->number_of_groups; ++g)
      if (std::find(groups_in.begin(), groups_in.end(), g) == groups_in.end())
        ilike::stop("mixture: every group from 1 to the largest has at least one component.");
  }
  this->set_group_shares();
  if (gaussian_allowed)
    this->prepare_gaussian();
}

// (MIS-5, APIS) component j's mean (a Gaussian of one variable); the
// Gaussian path is remade by refresh_gaussian, once all are moved
void MixtureProposalKernel::set_component_mean(size_t component, const arma::colvec &mean)
{
  GaussianIndependentProposalKernel *g = dynamic_cast<GaussianIndependentProposalKernel*>(this->components[component].get());
  if ((g == NULL) || (this->gaussian_variables.size() != 1))
    ilike::stop("adapt = means: each component of the mixture is a Gaussian (norm, mvnorm) of one variable.");
  g->set_mean(this->gaussian_variables[0], mean);
}

// (MIS-4) log C_g = log sum_{j in g} c_j, from the current c
void MixtureProposalKernel::set_group_shares() const
{
  if (this->groups.empty())
    return;
  this->log_group_share.set_size(this->number_of_groups);
  this->log_group_share.fill(-arma::datum::inf);
  for (size_t j = 0; j < this->groups.size(); ++j)
  {
    double &total = this->log_group_share[this->groups[j]];
    double term = this->log_c[j];
    if (term == -arma::datum::inf)
      continue;
    total = (total == -arma::datum::inf) ? term : std::max(total, term) + std::log1p(std::exp(-std::abs(total - term)));
  }
}

// (MIS-4) all-Gaussian components of the same variables: blocks of
// components sharing a covariance (and a group), each block's densities at
// a point computed together. Otherwise (any other component) every
// component is evaluated by its own call.
void MixtureProposalKernel::prepare_gaussian()
{
  this->gaussian = false;
  this->gaussian_blocks.clear();
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  std::vector<std::string> variables;
  for (size_t j = 0; j < this->components.size(); ++j)
  {
    const GaussianIndependentProposalKernel *g = dynamic_cast<const GaussianIndependentProposalKernel*>(this->components[j].get());
    std::vector<std::string> these;
    arma::colvec mean;
    arma::mat covariance;
    if ((g == NULL) || !g->gaussian_moments(Particle(), these, mean, covariance))
      return;
    if (j == 0)
      variables = these;
    else if (these != variables)
      return;
    means.push_back(mean);
    covariances.push_back(covariance);
  }
  const size_t d = means[0].n_elem;
  for (size_t j = 0; j < means.size(); ++j)
  {
    if (means[j].n_elem != d)
      return;
    size_t group = this->groups.empty() ? 0 : this->groups[j];
    GaussianBlock *found = NULL;
    for (GaussianBlock &block : this->gaussian_blocks)
      if ((block.group == group) && arma::approx_equal(covariances[block.members[0]], covariances[j], "absdiff", 0.0))
        found = &block;
    if (found == NULL)
    {
      GaussianBlock block;
      arma::mat precision;
      if (!arma::inv_sympd(precision, covariances[j]) || !arma::chol(block.R, precision))
        return;
      double log_determinant = 0.0, sign = 1.0;
      arma::log_det(log_determinant, sign, covariances[j]);
      block.log_constant = -0.5*double(d)*std::log(2.0*M_PI) - 0.5*log_determinant;
      block.group = group;
      block.whitened_means.set_size(d, 0);
      this->gaussian_blocks.push_back(block);
      found = &this->gaussian_blocks.back();
    }
    found->members.resize(found->members.n_elem + 1);
    found->members[found->members.n_elem - 1] = j;
    found->whitened_means.insert_cols(found->whitened_means.n_cols, arma::colvec(found->R*means[j]));
  }
  this->gaussian_variables = variables;
  this->gaussian_dimension = d;
  this->gaussian = true;
}

// (MIS-4) log c_j + log q_j(x) for the components of group `group` (all
// when group is number_of_groups or more), -inf for the others and for
// components drawn no times
void MixtureProposalKernel::log_terms(const Parameters &proposed_particle, size_t group, arma::colvec &terms) const
{
  const size_t J = this->components.size();
  const bool all = (group >= this->number_of_groups) || this->groups.empty();
  terms.set_size(J);
  terms.fill(-arma::datum::inf);
  if (this->gaussian)
  {
    arma::colvec x = proposed_particle.get_colvec(this->gaussian_variables);
    if (x.n_elem == this->gaussian_dimension)
    {
      for (const GaussianBlock &block : this->gaussian_blocks)
      {
        if (!all && (block.group != group))
          continue;
        arma::colvec y = block.R*x;
        arma::rowvec squared = arma::sum(arma::square(block.whitened_means.each_col() - y), 0);
        for (arma::uword k = 0; k < block.members.n_elem; ++k)
        {
          size_t j = block.members[k];
          if (this->log_c[j] != -arma::datum::inf)
            terms[j] = this->log_c[j] + block.log_constant - 0.5*squared[k];
        }
      }
      return;
    }
  }
  for (size_t j = 0; j < J; ++j)
  {
    if (!all && (this->groups[j] != group))
      continue;
    if (this->log_c[j] != -arma::datum::inf)
      terms[j] = this->log_c[j] + this->components[j]->evaluate_independent_kernel(proposed_particle);
  }
}

MixtureProposalKernel::MixtureProposalKernel(const MixtureProposalKernel &another)
:IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void MixtureProposalKernel::operator=(const MixtureProposalKernel &another)
{
  if (this == &another)
    return;
  this->components.clear();
  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* MixtureProposalKernel::duplicate() const
{
  return new MixtureProposalKernel(*this);
}

ProposalKernel* MixtureProposalKernel::proposal_kernel_duplicate() const
{
  return new MixtureProposalKernel(*this);
}

IndependentProposalKernel* MixtureProposalKernel::independent_proposal_kernel_duplicate() const
{
  return new MixtureProposalKernel(*this);
}

void MixtureProposalKernel::make_copy(const MixtureProposalKernel &another)
{
  for (auto &k : another.components)
    this->components.emplace_back(k->independent_proposal_kernel_duplicate());
  this->weights = another.weights;
  this->cumulative_weights = another.cumulative_weights;
  this->allocation = another.allocation;
  this->heuristic = another.heuristic;
  this->power = another.power;
  this->label_name = another.label_name;
  this->label_given = another.label_given;
  this->extended = another.extended;
  this->groups = another.groups;
  this->number_of_groups = another.number_of_groups;
  this->log_group_share = another.log_group_share;
  this->gaussian = another.gaussian;
  this->gaussian_variables = another.gaussian_variables;
  this->gaussian_dimension = another.gaussian_dimension;
  this->gaussian_blocks = another.gaussian_blocks;
  this->labels = another.labels;
  this->log_c = another.log_c;
}

// The labels of a generation of N points: the allocation's scheme applied
// to alpha, with uniforms from a stream of the generation's seed of its own
// (so the points' streams, which start from the same seed, are untouched),
// and log c_j: log alpha_j for iid labels, else log(n_j / N).
void MixtureProposalKernel::prepare_positions(size_t seed, size_t number_of_points) const
{
  if (number_of_points == 0)
  {
    this->labels.clear();
    return;
  }
  RandomNumberGenerator allocation_rng;
  allocation_rng.seed(seed ^ size_t(0x9E3779B97F4A7C15ULL));
  arma::colvec u(number_of_points);
  for (size_t i = 0; i < number_of_points; ++i)
    u[i] = runif(allocation_rng);
  this->labels = resample_ancestors(this->allocation, this->weights, u, number_of_points);
  if (this->allocation == ResamplingScheme::multinomial)
  {
    this->log_c = arma::log(this->weights);
  }
  else
  {
    arma::colvec counts(this->components.size(), arma::fill::zeros);
    for (size_t l : this->labels)
      counts[l] += 1.0;
    this->log_c = arma::log(counts/double(number_of_points)); // -inf for a component drawn no times
  }
  this->set_group_shares();
}

std::vector<size_t> MixtureProposalKernel::last_counts() const
{
  std::vector<size_t> counts(this->components.size(), 0);
  for (size_t l : this->labels)
    counts[l] += 1;
  return counts;
}

size_t MixtureProposalKernel::draw_label(RandomNumberGenerator &rng) const
{
  double u = runif(rng);
  auto found = std::upper_bound(this->cumulative_weights.begin(), this->cumulative_weights.end(), u);
  size_t label = size_t(found - this->cumulative_weights.begin());
  return std::min(label, size_t(this->components.size() - 1));
}

Parameters MixtureProposalKernel::labelled(Parameters drawn, size_t label) const
{
  drawn[this->label_name] = arma::mat(1, 1, arma::fill::value(double(label + 1)));
  return drawn;
}

Parameters MixtureProposalKernel::independent_simulate_at(RandomNumberGenerator &rng, size_t position) const
{
  if (position >= this->labels.size())
    return this->independent_simulate(rng);
  size_t label = this->labels[position];
  return this->labelled(this->components[label]->independent_simulate(rng), label);
}

Parameters MixtureProposalKernel::independent_simulate_at(RandomNumberGenerator &rng, size_t position,
                                                          const Parameters &conditioned_on_parameters) const
{
  if (position >= this->labels.size())
    return this->independent_simulate(rng, conditioned_on_parameters);
  size_t label = this->labels[position];
  return this->labelled(this->components[label]->independent_simulate(rng, conditioned_on_parameters), label);
}

Parameters MixtureProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  size_t label = this->draw_label(rng);
  return this->labelled(this->components[label]->independent_simulate(rng), label);
}

Parameters MixtureProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                       const Parameters &conditioned_on_parameters) const
{
  size_t label = this->draw_label(rng);
  return this->labelled(this->components[label]->independent_simulate(rng, conditioned_on_parameters), label);
}

Parameters MixtureProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  return this->independent_simulate(rng);
}

Parameters MixtureProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                 const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

Parameters MixtureProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                 const std::string &variable) const
{
  return this->independent_simulate(rng);
}

Parameters MixtureProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                 const std::string &variable,
                                                                 const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

size_t MixtureProposalKernel::own_component(const Parameters &proposed_particle) const
{
  const size_t J = this->components.size();
  const arma::mat* label_value = proposed_particle.find_vector(this->label_name);
  if (label_value != NULL && label_value->n_elem == 1)
  {
    double value = (*label_value)[0];
    if (value >= 1.0 && value <= double(J))
      return size_t(value) - 1;
  }
  return J;
}

// The density of the point drawn: e(x, l) of the heuristic, or, on the
// extended path (MIS-3), that of the pair, c_l q_l(x).
double MixtureProposalKernel::log_effective_density(const Parameters &proposed_particle) const
{
  size_t own = this->own_component(proposed_particle);
  if (this->extended)
  {
    if (own == this->components.size())
      ilike::stop("mixture: the point has no component label " + this->label_name + ".");
    return this->log_c[own] + this->components[own]->evaluate_independent_kernel(proposed_particle);
  }
  return this->heuristic_log_density(proposed_particle, own);
}

// (MIS-3) log omega_l(x) = log c_l q_l(x) - log e(x, l): the extended
// target's factor nu_l(x)
double MixtureProposalKernel::log_partition_weight(const Parameters &proposed_particle) const
{
  size_t own = this->own_component(proposed_particle);
  if (own == this->components.size())
    ilike::stop("mixture: the point has no component label " + this->label_name + ".");
  double log_own = this->log_c[own] + this->components[own]->evaluate_independent_kernel(proposed_particle);
  double log_e = this->heuristic_log_density(proposed_particle, own);
  if (log_e == arma::datum::inf)
    return -arma::datum::inf; // (omega_l = 0)
  return log_own - log_e;
}

// log e(x, l): see the header. With heuristic none only the point's own
// component is evaluated.
double MixtureProposalKernel::heuristic_log_density(const Parameters &proposed_particle, size_t own) const
{
  const size_t J = this->components.size();
  if (own == J && (this->heuristic != Heuristic::balance || !this->groups.empty()))
    ilike::stop("mixture: the point has no component label " + this->label_name + " (needed by its heuristic).");

  // none: omega_j = c_j (constant), so e = q_l: the standard estimator
  if (this->heuristic == Heuristic::none)
    return this->components[own]->evaluate_independent_kernel(proposed_particle);

  // (MIS-4) the partial balance heuristic: the point's own group only,
  // e = sum_{j in g} c_j q_j / C_g
  if (!this->groups.empty())
  {
    size_t group = this->groups[own];
    arma::colvec group_terms;
    this->log_terms(proposed_particle, group, group_terms);
    return log_sum_exp(group_terms) - this->log_group_share[group];
  }

  arma::colvec terms;
  this->log_terms(proposed_particle, this->number_of_groups, terms);

  switch (this->heuristic)
  {
    case Heuristic::balance:
      return log_sum_exp(terms);
    case Heuristic::power:
    {
      // c_l q_l sum_j (c_j q_j)^k / (c_l q_l)^k
      double own_term = terms[own];
      if (own_term == -arma::datum::inf)
        return arma::datum::inf;
      return own_term + log_sum_exp(this->power*terms) - this->power*own_term;
    }
    case Heuristic::maximum:
    {
      double largest = terms.max();
      if (terms[own] < largest || largest == -arma::datum::inf)
        return arma::datum::inf; // omega_l = 0: weight zero
      double ties = double(arma::accu(terms == largest));
      return terms[own] + std::log(ties);
    }
    default:
      break;
  }
  return log_sum_exp(terms);
}

double MixtureProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  return this->log_effective_density(proposed_particle);
}

double MixtureProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  return this->log_effective_density(proposed_particle);
}

// (MIS-3 extras) the gradient of log q_j(x) in a variable (the components'
// gradients are stateless; the base class declares them non-const)
arma::mat MixtureProposalKernel::component_gradient(size_t component, const std::string &variable,
                                                    const Parameters &proposed_particle) const
{
  return const_cast<IndependentProposalKernel*>(this->components[component].get())->independent_gradient_of_log(variable, proposed_particle);
}

// the gradient of log e(x, l), with t_j = log c_j + log q_j(x) and its
// gradient that of log q_j: balance (and a group), sum_j r_j grad t_j with
// r = softmax(t) over the components in play; power(k),
// (1 - k) grad t_l + k sum_j s_j grad t_j with s = softmax(k t); maximum and
// none, grad t_l (where the weight is not zero)
arma::mat MixtureProposalKernel::heuristic_log_density_gradient(const std::string &variable,
                                                                const Parameters &proposed_particle,
                                                                size_t own) const
{
  const size_t J = this->components.size();
  if ((own == J) && ((this->heuristic != Heuristic::balance) || !this->groups.empty()))
    ilike::stop("mixture: the point has no component label " + this->label_name + " (needed by its heuristic).");
  if ((this->heuristic == Heuristic::none) || (this->heuristic == Heuristic::maximum))
    return this->component_gradient(own, variable, proposed_particle);
  arma::colvec terms;
  size_t group = this->groups.empty() ? this->number_of_groups : this->groups[own];
  this->log_terms(proposed_particle, group, terms);
  arma::colvec scaled = (this->heuristic == Heuristic::power) ? arma::colvec(this->power*terms) : terms;
  arma::colvec r = arma::exp(scaled - log_sum_exp(scaled));
  arma::mat gradient;
  for (size_t j = 0; j < J; ++j)
  {
    if (!(r[j] > 0.0))
      continue;
    arma::mat g = this->component_gradient(j, variable, proposed_particle);
    if (gradient.n_elem == 0)
      gradient = r[j]*g;
    else
      gradient = gradient + r[j]*g;
  }
  if (gradient.n_elem == 0)
    gradient = arma::zeros(arma::size(proposed_particle[variable]));
  if (this->heuristic == Heuristic::power)
    gradient = (1.0 - this->power)*this->component_gradient(own, variable, proposed_particle) + this->power*gradient;
  return gradient;
}

arma::mat MixtureProposalKernel::independent_gradient_of_log(const std::string &variable,
                                                             const Parameters &proposed_particle)
{
  size_t own = this->own_component(proposed_particle);
  if (this->extended)
  {
    if (own == this->components.size())
      ilike::stop("mixture: the point has no component label " + this->label_name + ".");
    return this->component_gradient(own, variable, proposed_particle);
  }
  return this->heuristic_log_density_gradient(variable, proposed_particle, own);
}

arma::mat MixtureProposalKernel::subsample_independent_gradient_of_log(const std::string &variable,
                                                                       const Parameters &proposed_particle)
{
  return this->independent_gradient_of_log(variable, proposed_particle);
}

bool MixtureProposalKernel::independent_gradient_available(const std::string &variable) const
{
  for (const auto &k : this->components)
    if (!k->independent_gradient_available(variable))
      return false;
  return true;
}

// (MIS-3 extras) the gradient of log omega_l = log c_l q_l - log e(x, l)
arma::mat MixtureProposalKernel::log_partition_weight_gradient(const std::string &variable,
                                                               const Parameters &proposed_particle) const
{
  size_t own = this->own_component(proposed_particle);
  if (own == this->components.size())
    ilike::stop("mixture: the point has no component label " + this->label_name + ".");
  return this->component_gradient(own, variable, proposed_particle) -
         this->heuristic_log_density_gradient(variable, proposed_particle, own);
}

void MixtureProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  for (auto &k : this->components)
    k->set_proposal_parameters(proposal_parameters_in);
}

GradientEstimatorOutput* MixtureProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> MixtureProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void MixtureProposalKernel::set_index(Index* index_in)
{
  for (auto &k : this->components)
    k->set_index(index_in);
}

void MixtureProposalKernel::set_index_if_null(Index* index_in)
{
  for (auto &k : this->components)
    k->set_index_if_null(index_in);
}

bool MixtureProposalKernel::can_be_evaluated() const
{
  for (auto &k : this->components)
    if (!k->can_be_evaluated())
      return false;
  return true;
}

void MixtureProposalKernel::set_data(Data* data_in)
{
  for (auto &k : this->components)
    k->set_data(data_in);
}

}
