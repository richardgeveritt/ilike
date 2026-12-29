#include <algorithm>
#include "hooks.h"
#include "restricted_gibbs_proposal_kernel.h"
#include "index.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "distributions.h"

namespace ilike
{

RestrictedGibbsProposalKernel::RestrictedGibbsProposalKernel()
  :ProposalKernel()
{
}

RestrictedGibbsProposalKernel::RestrictedGibbsProposalKernel(const std::string &variable_in, const std::string &order_variable_in,
                                                             const std::string &count_variable_in, const std::string &labels_variable_in,
                                                             size_t anchors_in, Index* index_in)
  :ProposalKernel()
{
  this->anchors = anchors_in;
  this->variable = variable_in;
  this->order_variable = order_variable_in;
  this->count_variable = count_variable_in;
  this->labels_variable = labels_variable_in;
  this->index.reset(index_in);
}

RestrictedGibbsProposalKernel::~RestrictedGibbsProposalKernel()
{
}

RestrictedGibbsProposalKernel::RestrictedGibbsProposalKernel(const RestrictedGibbsProposalKernel &another)
  :ProposalKernel(another)
{
  this->make_copy(another);
}

void RestrictedGibbsProposalKernel::operator=(const RestrictedGibbsProposalKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* RestrictedGibbsProposalKernel::duplicate() const
{
  return new RestrictedGibbsProposalKernel(*this);
}

ProposalKernel* RestrictedGibbsProposalKernel::proposal_kernel_duplicate() const
{
  return new RestrictedGibbsProposalKernel(*this);
}

void RestrictedGibbsProposalKernel::make_copy(const RestrictedGibbsProposalKernel &another)
{
  this->variable = another.variable;
  this->order_variable = another.order_variable;
  this->count_variable = another.count_variable;
  this->labels_variable = another.labels_variable;
  this->anchors = another.anchors;
  this->index.reset((another.index != NULL) ? another.index->duplicate() : NULL);
}

Particle RestrictedGibbsProposalKernel::move(RandomNumberGenerator &rng,
                                             const Particle &particle,
                                             const Index* new_outputs_index) const
{
  return this->propose(&rng, particle, NULL);
}

Particle RestrictedGibbsProposalKernel::move_to(const Particle &particle, const Parameters &point) const
{
  const arma::mat* reference = point.find_vector(this->variable);
  const arma::mat* order = static_cast<const Parameters&>(particle.parameters).find_vector(this->order_variable);
  const arma::mat* count = static_cast<const Parameters&>(particle.parameters).find_vector(this->count_variable);
  if ((reference == NULL) || (order == NULL) || (count == NULL))
    ilike::stop("split_merge(): the reference point lacks " + this->variable + ".");
  const size_t position = size_t((*order)(size_t((*count)(0)) - 1)) - 1;
  const double label = (*reference)(position);
  return this->propose(NULL, particle, &label);
}

Particle RestrictedGibbsProposalKernel::propose(RandomNumberGenerator* rng, const Particle &particle, const double* forced) const
{
  const std::string who = "conditional_smc(" + this->variable + ", …, sequence = split_merge())";
  Particle moved = particle;
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(moved.factor_variables.get());
  if ((factor_variables == NULL) || (this->index == NULL))
    ilike::stop(who + ": the sampler's particles need their factors as a list of outputs.");
  const Parameters &values = moved.parameters;
  const arma::mat* order = values.find_vector(this->order_variable);
  const arma::mat* count_value = values.find_vector(this->count_variable);
  const arma::mat* labels = values.find_vector(this->labels_variable);
  if ((order == NULL) || (count_value == NULL) || (labels == NULL) || (labels->n_elem == 0) || (labels->n_elem > this->anchors))
    ilike::stop(who + ": the sampler's order, step and labels are missing.");
  const size_t count = size_t((*count_value)(0));
  if ((count == 0) || (count > order->n_elem) || (this->anchors > order->n_elem))
    ilike::stop(who + ": step " + std::to_string(count) + " is outside the order of " + std::to_string(order->n_elem) + " points.");

  // the variable's matrix owned by this particle alone, changed in place (as
  // the gibbs scan does)
  {
    Parameters own;
    own[this->variable] = values[this->variable];
    moved.parameters.deep_overwrite_with_variables_in_argument(own);
  }
  arma::mat &z = moved.parameters[this->variable];
  const size_t j = size_t((*order)(count - 1)) - 1;
  if (j >= z.n_elem)
    ilike::stop(who + ": point " + std::to_string(j + 1) + " is outside " + this->variable + ".");
  const size_t row = j % z.n_rows, column = j / z.n_rows;

  // the support: the distinct labels the anchors entered before this point
  // hold in this particle, in the order of the anchors; for an anchor, also
  // the next label of the list (a new block), when there is one
  std::vector<double> support;
  const size_t before = std::min(count - 1, this->anchors);
  for (size_t k = 0; k < before; ++k)
  {
    const double label = z(size_t((*order)(k)) - 1);
    if (std::find(support.begin(), support.end(), label) == support.end())
      support.push_back(label);
  }
  if ((count <= this->anchors) && (support.size() < labels->n_elem))
    support.push_back((*labels)(support.size()));

  // the outputs at the step's count (the entering point's items now present,
  // at the label it holds), then each alternative in place
  for (auto i = this->index->begin(); i != this->index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = factor_variables->get_output(*i);
    if (output != NULL)
      output->prepare_in_place(moved.parameters);
  }
  std::vector<LikelihoodEstimatorOutput*> changed;
  auto set_label = [&](double label) {
    z(row, column) = label;
    changed.clear();
    for (auto i = this->index->begin(); i != this->index->end(); ++i)
    {
      LikelihoodEstimatorOutput* output = factor_variables->get_output(*i);
      if (output == NULL)
        continue;
      if (!output->change_in_place(moved.parameters, this->variable, row, column))
        ilike::stop(who + ": factor " + std::to_string(*i + 1) + " of the sampler cannot change one allocation in place.");
      changed.push_back(output);
    }
  };
  auto undo = [&]() {
    for (auto o = changed.rbegin(); o != changed.rend(); ++o)
      (*o)->undo_in_place();
    changed.clear();
  };
  const double old_label = z(row, column);
  std::vector<double> log_weights(support.size());
  double largest = -arma::datum::inf;
  for (size_t k = 0; k < support.size(); ++k)
  {
    set_label(support[k]);
    log_weights[k] = factor_variables->get_cached_likelihoods(this->index.get());
    largest = std::max(largest, log_weights[k]);
    undo();
  }
  z(row, column) = old_label;
  if (largest == -arma::datum::inf)
    ilike::stop(who + ": every allowed allocation of point " + std::to_string(j + 1) + " has target zero.");
  double total = 0.0;
  for (double w : log_weights)
    total = total + std::exp(w - largest);
  const double log_normaliser = largest + std::log(total);
  size_t chosen = support.size();
  if (forced != NULL)
  {
    for (size_t k = 0; k < support.size(); ++k)
      if (support[k] == *forced)
        chosen = k;
    if (chosen == support.size())
      ilike::stop(who + ": the reference's allocation of point " + std::to_string(j + 1) + " is not one the sampler allows.");
  }
  else
  {
    const double u = runif(*rng);
    chosen = support.size() - 1;
    double cumulative = 0.0;
    for (size_t k = 0; k < support.size(); ++k)
    {
      cumulative = cumulative + std::exp(log_weights[k] - log_normaliser);
      if (u < cumulative)
      {
        chosen = k;
        break;
      }
    }
  }
  set_label(support[chosen]);
  for (LikelihoodEstimatorOutput* output : changed)
    output->commit_in_place();
  changed.clear();
  moved.target_evaluated = log_weights[chosen];
  // (C208's convention: log q(old | new) − log q(new | old), the reverse
  // dropping the element with density 1)
  moved.proposal_serial = particle.proposal_serial + 1;
  moved.proposal_log_ratio = -(log_weights[chosen] - log_normaliser);
  return moved;
}

double RestrictedGibbsProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                               const Particle &old_particle) const
{
  if (proposed_particle.proposal_serial != old_particle.proposal_serial + 1)
    ilike::stop("conditional_smc(" + this->variable + ", …, sequence = split_merge()): the proposal's density is known only for the particle it proposed.");
  return -proposed_particle.proposal_log_ratio;
}

double RestrictedGibbsProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                         const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

Parameters RestrictedGibbsProposalKernel::simulate(RandomNumberGenerator &rng,
                                                   const Particle &particle) const
{
  ilike::stop("split_merge(): the restricted Gibbs proposal moves particles in place (move), not by simulate.");
}

Parameters RestrictedGibbsProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                             const Particle &particle) const
{
  return this->simulate(rng, particle);
}

Parameters RestrictedGibbsProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                             const std::string &variable,
                                                             const Particle &particle) const
{
  return this->simulate(rng, particle);
}

arma::mat RestrictedGibbsProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                  const Particle &proposed_particle,
                                                                  const Particle &old_particle)
{
  ilike::stop("split_merge(): the proposal of a discrete allocation has no gradient.");
}

arma::mat RestrictedGibbsProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                            const Particle &proposed_particle,
                                                                            const Particle &old_particle)
{
  ilike::stop("split_merge(): the proposal of a discrete allocation has no gradient.");
}

void RestrictedGibbsProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
}

GradientEstimatorOutput* RestrictedGibbsProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> RestrictedGibbsProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void RestrictedGibbsProposalKernel::set_index(Index* index_in)
{
}

void RestrictedGibbsProposalKernel::set_index_if_null(Index* index_in)
{
}

bool RestrictedGibbsProposalKernel::can_be_evaluated() const
{
  return true;
}

void RestrictedGibbsProposalKernel::set_data(Data* data_in)
{
}

}
