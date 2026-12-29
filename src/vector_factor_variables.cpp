#include <algorithm>
#include "hooks.h"
#include "vector_factor_variables.h"
#include "estimate_replay.h"
#include "annealed_likelihood_estimator_output.h"
#include "annealed_likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "index.h"
#include "particle.h"
#include "vector_factors.h"
#include "seed_partner.h"
#include "likelihood_estimator.h"
#include "exact_likelihood_estimator_output.h"
#include "smc.h"
#include "sample_store.h"

namespace ilike
{
VectorFactorVariables::VectorFactorVariables()
:FactorVariables()
{
  this->likelihood_estimator_outputs.resize(0);
  this->vector_factors = NULL;
}

VectorFactorVariables::~VectorFactorVariables()
{
}

// The outputs vector is taken by value and moved in: callers that pass a
// temporary or std::move their vector no longer have it copied.
VectorFactorVariables::VectorFactorVariables(const VectorFactors* vector_factors_in,
                                             std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in)
:FactorVariables()
{
  this->vector_factors = vector_factors_in;
  // takes ownership of the outputs
  this->likelihood_estimator_outputs.reserve(likelihood_estimator_outputs_in.size());
  for (auto i=likelihood_estimator_outputs_in.begin(); i!=likelihood_estimator_outputs_in.end(); ++i)
    this->likelihood_estimator_outputs.emplace_back(*i);
}

VectorFactorVariables::VectorFactorVariables(VectorFactors* vector_factors_in,
                                             std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in,
                                             Particle* particle_in)
:FactorVariables(particle_in)
{
  this->vector_factors = vector_factors_in;
  // takes ownership of the outputs
  this->likelihood_estimator_outputs.reserve(likelihood_estimator_outputs_in.size());
  for (auto i=likelihood_estimator_outputs_in.begin(); i!=likelihood_estimator_outputs_in.end(); ++i)
    this->likelihood_estimator_outputs.emplace_back(*i);
}

//Copy constructor for the VectorFactorVariables class.
VectorFactorVariables::VectorFactorVariables(const VectorFactorVariables &another)
:FactorVariables(another)
{
  this->make_copy(another);
}

void VectorFactorVariables::operator=(const VectorFactorVariables &another)
{
  if(this == &another){ //if a==a
    return;
  }
  this->likelihood_estimator_outputs.clear();
  
  FactorVariables::operator=(another);
  this->make_copy(another);
}

// The variables whose matrices differ between the current point and a
// proposed one (C205). A proposed point is the current one with the proposed
// variables written over: the others share the current point's matrices, so
// comparing pointers finds the changed ones without looking any name up.
// False when the two do not have the same variables in the same order (then
// each factor compares every variable it reads, as before).
static bool changed_variables(const Parameters &before,
                              const Parameters &after,
                              std::vector<std::string> &changed)
{
  changed.clear();
  if (before.vector_size() != after.vector_size())
    return false;
  auto b = before.vector_begin();
  for (auto a = after.vector_begin(); a != after.vector_end(); ++a, ++b)
  {
    if (a->first != b->first)
      return false;
    if (a->second.first.get() != b->second.first.get())
      changed.push_back(a->first);
  }
  return true;
}

FactorVariables* VectorFactorVariables::copy_with_new_outputs(const Parameters &new_parameters,
                                                             const Index* new_outputs_index) const
{
  std::vector<LikelihoodEstimatorOutput*> outputs;
  outputs.reserve(this->likelihood_estimator_outputs.size());
  std::vector<std::string> changed;
  int changed_known = -1; // (found when first needed)
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    bool new_output = std::find(new_outputs_index->begin(),
                                new_outputs_index->end(),
                                i)!=new_outputs_index->end();
    if (new_output)
    {
      outputs.push_back(this->vector_factors->get_likelihood_estimator(i)->initialise(new_parameters));
      outputs.back()->simulate_when_needed(new_parameters); // (dev/plan.md 3.21)
      outputs.back()->write_to_file_flag = false;
      if ((this->likelihood_estimator_outputs[i]!=NULL) && (this->particle!=NULL) && outputs.back()->carries_over())
      {
        if (changed_known < 0)
          changed_known = changed_variables(this->particle->parameters, new_parameters, changed) ? 1 : 0;
        outputs.back()->carry_over_from(*this->likelihood_estimator_outputs[i],
                                        this->particle->parameters,
                                        new_parameters,
                                        (changed_known == 1) ? &changed : NULL);
      }
    }
    else if (this->likelihood_estimator_outputs[i]!=NULL)
    {
      outputs.push_back(this->likelihood_estimator_outputs[i]->duplicate());
    }
    else
    {
      outputs.push_back(NULL);
    }
  }
  VectorFactorVariables* copy = new VectorFactorVariables(this->vector_factors,
                                                          std::move(outputs));
  // (C368) the redraw mode goes with the particle's copies
  copy->redraw_factors = this->redraw_factors;
  copy->redraw_variables = this->redraw_variables;
  copy->redraw_who = this->redraw_who;
  return copy;
}

FactorVariables* VectorFactorVariables::duplicate() const
{
  return( new VectorFactorVariables(*this));
}

void VectorFactorVariables::make_copy(const VectorFactorVariables &another)
{
  this->likelihood_estimator_outputs.resize(0);
  this->likelihood_estimator_outputs.reserve(another.likelihood_estimator_outputs.size());
  for (auto i=another.likelihood_estimator_outputs.begin();
       i!=another.likelihood_estimator_outputs.end();
       ++i)
  {
    if (*i!=NULL)
      this->likelihood_estimator_outputs.emplace_back((*i)->duplicate());
    else
      this->likelihood_estimator_outputs.emplace_back(nullptr);
  }
  this->vector_factors = another.vector_factors;
  this->redraw_factors = another.redraw_factors;
  this->redraw_variables = another.redraw_variables;
  this->redraw_who = another.redraw_who;
}

void VectorFactorVariables::evaluate_smcfixed_part_of_likelihoods(const Index* index)
{
  if (index==NULL)
  {
  }
  else
  {
    for (auto i=index->begin();
         i!=index->end();
         ++i)
    {
      if (this->likelihood_estimator_outputs[*i]!=NULL)
      {
        this->redraw_if_moved(*i); // (C368)
        SeedFromPartner guard(this->likelihood_estimator_outputs[*i].get(), this->paired_output(*i)); // (DA3)
        this->likelihood_estimator_outputs[*i]->evaluate_smcfixed_part(this->particle->parameters);
      }
    }
  }
}

void VectorFactorVariables::subsample_evaluate_smcfixed_part_of_likelihoods(const Index* index)
{
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      this->likelihood_estimator_outputs[*i]->subsample_evaluate_smcfixed_part(this->particle->parameters);
    }
  }
}

double VectorFactorVariables::evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index)
{
  double result = 0.0;
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    this->redraw_if_moved(*i); // (C368)
    SeedFromPartner guard(this->likelihood_estimator_outputs[*i].get(), this->paired_output(*i)); // (DA3)
    this->likelihood_estimator_outputs[*i]->evaluate_smcadaptive_part_given_smcfixed(this->particle->parameters);
    result = result + this->likelihood_estimator_outputs[*i]->log_likelihood;
    
  }
  return result;
}

// (dev/plan.md 3.21 (c2)) every factor's output (only an inner SMC that
// follows the caller's target does anything)
void VectorFactorVariables::advance_at_caller_target()
{
  for (size_t i = 0; i < this->likelihood_estimator_outputs.size(); ++i)
    if (this->likelihood_estimator_outputs[i] != NULL)
      this->likelihood_estimator_outputs[i]->advance_at_caller_target(this->particle->parameters);
}

// (dev/plan.md 3.21 (c2''), F2) as copy_with_new_outputs makes a proposal's
// new output, then evaluated at once
double VectorFactorVariables::replace_output(size_t i)
{
  double old_value = (this->likelihood_estimator_outputs[i] != NULL) ? this->likelihood_estimator_outputs[i]->log_likelihood : 0.0;
  LikelihoodEstimatorOutput* fresh = this->vector_factors->get_likelihood_estimator(i)->initialise(this->particle->parameters);
  fresh->simulate_when_needed(this->particle->parameters);
  fresh->write_to_file_flag = false;
  this->likelihood_estimator_outputs[i].reset(fresh);
  double new_value = fresh->evaluate(this->particle->parameters);
  return new_value - old_value;
}

double VectorFactorVariables::subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index)
{
  double result = 0.0;
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      this->likelihood_estimator_outputs[*i]->subsample_evaluate_smcadaptive_part_given_smcfixed(this->particle->parameters);
      result = result + this->likelihood_estimator_outputs[*i]->subsample_log_likelihood;
    }
  }
  return result;
}

std::vector<size_t> VectorFactorVariables::find_changed_exact_factors(const Index* new_outputs_index) const
{
  std::vector<size_t> changed;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    if (std::find(new_outputs_index->begin(),
                  new_outputs_index->end(),
                  i)!=new_outputs_index->end())
      continue;
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[i].get();
    if (dynamic_cast<ExactLikelihoodEstimatorOutput*>(output)==NULL)
      continue;
    LikelihoodEstimatorOutput* fresh = output->duplicate();
    double fresh_value = fresh->evaluate(this->particle->parameters);
    delete fresh;
    double cached_value = output->log_likelihood;
    if ( (fresh_value!=cached_value) &&
         !(std::abs(fresh_value-cached_value) <= 1e-8*(1.0+std::abs(fresh_value))) )
      changed.push_back(i);
  }
  return changed;
}

FactorVariables* VectorFactorVariables::subsample_copy_with_new_outputs(const Parameters &new_parameters,
                                                                       const Index* new_outputs_index) const
{
  std::vector<LikelihoodEstimatorOutput*> outputs;
  outputs.reserve(this->likelihood_estimator_outputs.size());
  for (size_t i = 0; i < this->likelihood_estimator_outputs.size(); ++i)
  {
    if (std::find(new_outputs_index->begin(), new_outputs_index->end(), i) != new_outputs_index->end())
    {
      outputs.push_back(this->vector_factors->get_likelihood_estimator(i)->initialise(new_parameters));
      outputs.back()->subsample_simulate(new_parameters);
      outputs.back()->write_to_file_flag = false;
    }
    else
      outputs.push_back((this->likelihood_estimator_outputs[i] != NULL) ? this->likelihood_estimator_outputs[i]->duplicate() : NULL);
  }
  return new VectorFactorVariables(this->vector_factors, std::move(outputs));
}

double VectorFactorVariables::subsample_get_cached_likelihoods(const Index* index) const
{
  double result = 0.0;
  for (auto i = index->begin(); i != index->end(); ++i)
    if (this->likelihood_estimator_outputs[*i] != NULL)
      result = result + this->likelihood_estimator_outputs[*i]->subsample_log_likelihood;
  return result;
}

double VectorFactorVariables::get_cached_likelihoods(const Index* index) const
{
  double result = 0.0;
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      result = result + this->likelihood_estimator_outputs[*i]->log_likelihood;
    }
  }
  return result;
}

// (C368) the estimate of factor f drawn again from its own seed when the
// variables it is redrawn for have changed since it was drawn or last
// evaluated (an annealed path's reweighting from one bridge to the next);
// the first evaluation of an output records them
void VectorFactorVariables::redraw_if_moved(size_t factor) const
{
  if (this->redraw_factors.empty() ||
      (std::find(this->redraw_factors.begin(), this->redraw_factors.end(), factor) == this->redraw_factors.end()))
    return;
  LikelihoodEstimatorOutput* current = this->likelihood_estimator_outputs[factor].get();
  if (current == NULL)
    return;
  const Parameters &parameters = this->particle->parameters;
  std::vector<arma::mat> now;
  now.reserve(this->redraw_variables.size());
  for (const std::string &name : this->redraw_variables)
    now.push_back(parameters[name]);
  if (!current->redraw_at_known)
  {
    current->redraw_at = now;
    current->redraw_at_known = true;
    return;
  }
  bool same = (current->redraw_at.size() == now.size());
  for (size_t j = 0; same && (j < now.size()); ++j)
    same = (arma::size(now[j]) == arma::size(current->redraw_at[j])) && arma::approx_equal(now[j], current->redraw_at[j], "absdiff", 0.0);
  if (same)
    return;
  if (this->vector_factors == NULL)
    ilike::stop(this->redraw_who + ": the model's factors are needed as a list.");
  LikelihoodEstimator* outer = this->vector_factors->get_likelihood_estimator(factor);
  LikelihoodEstimator* inner = estimator_of(outer);
  const LikelihoodEstimatorOutput* original = estimate_of(current);
  if (original == NULL)
    ilike::stop(this->redraw_who + ": factor " + std::to_string(factor + 1) + " has no estimate to draw again.");
  LikelihoodEstimatorOutput* redrawn = redraw_estimate(inner, parameters, *original, this->redraw_who, factor);
  VectorFactorVariables* self = const_cast<VectorFactorVariables*>(this);
  if (outer != inner)
  {
    AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(current);
    if (annealed == NULL)
    {
      delete redrawn;
      ilike::stop(this->redraw_who + ": factor " + std::to_string(factor + 1) + "'s output is not of its annealed estimator.");
    }
    annealed->set_inner_output(redrawn);
    annealed->reweight_from_inner(parameters);
    annealed->redraw_at = now;
    annealed->redraw_at_known = true;
  }
  else
  {
    redrawn->redraw_at = now;
    redrawn->redraw_at_known = true;
    self->likelihood_estimator_outputs[factor].reset(redrawn);
  }
}

double VectorFactorVariables::evaluate_likelihoods(const Index* index) const
{
  double result = 0.0;
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      this->redraw_if_moved(*i);
      SeedFromPartner guard(this->likelihood_estimator_outputs[*i].get(), this->paired_output(*i)); // (DA3)
      result = result + this->likelihood_estimator_outputs[*i]->evaluate(this->particle->parameters);
    }
  }
  return result;
}

void VectorFactorVariables::set_values_from_summary(const Index* index, const double* values, const Parameters &parameters)
{
  size_t offset = 0;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output == NULL)
      continue;
    output->log_likelihood = output->smcadaptive_from_summary(values + offset, parameters);
    offset = offset + size_t(output->adaptive_summary_size());
  }
}

// (DA3) factor i's partner by common seeds (NULL: none, or no pairs at all)
const LikelihoodEstimatorOutput* VectorFactorVariables::paired_output(size_t i) const
{
  if ((this->vector_factors == NULL) || !this->vector_factors->has_seed_partners())
    return NULL;
  return seed_partner_of(this->likelihood_estimator_outputs, i);
}

bool VectorFactorVariables::simulation_pending(const Index* index) const
{
  if ((this->vector_factors == NULL) || !this->vector_factors->can_defer())
    return false; // (no estimator defers its draws: one flag, not a loop)
  for (auto i=index->begin(); i!=index->end(); ++i)
    if ((this->likelihood_estimator_outputs[*i]!=NULL) && this->likelihood_estimator_outputs[*i]->simulation_pending())
      return true;
  return false;
}

// (dev/plan.md 3.21) early rejection: the outputs that have made their draws
// (priors, exact factors, plates) first, in index order; then, while the sum
// plus the upper bounds of the outputs not yet evaluated can still reach the
// threshold, the outputs with deferred draws, each told how low it may go
double VectorFactorVariables::evaluate_likelihoods_with_threshold(const Index* index, double threshold, bool &below) const
{
  below = false;
  double result = 0.0;
  std::vector<LikelihoodEstimatorOutput*> pending;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    if (this->likelihood_estimator_outputs[*i] != NULL)
      this->redraw_if_moved(*i);
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output == NULL)
      continue;
    if (output->simulation_pending())
      pending.push_back(output);
    else
    {
      SeedFromPartner guard(output, this->paired_output(*i)); // (DA3)
      result = result + output->evaluate(this->particle->parameters);
    }
  }
  if (pending.empty())
    return result; // (the same sum, in the same order, as evaluate_likelihoods)
  if (result == -arma::datum::inf)
  {
    below = true; // (e.g. a prior that is zero: nothing more is needed)
    return -arma::datum::inf;
  }
  // later[k]: the sum of the upper bounds of the pending outputs after k
  // (summed, not found by subtraction: inf - inf would be meaningless)
  std::vector<double> later(pending.size() + 1, 0.0);
  for (size_t k = pending.size(); k > 0; --k)
    later[k - 1] = later[k] + pending[k - 1]->log_upper_bound(this->particle->parameters);
  for (size_t k = 0; k < pending.size(); ++k)
  {
    if (result + later[k] < threshold)
    {
      below = true;
      return -arma::datum::inf;
    }
    double remaining = later[k + 1];
    bool output_below = false;
    double value;
    {
      // (DA3) a paired factor from its partner's seed
      const LikelihoodEstimatorOutput* partner = NULL;
      if ((this->vector_factors != NULL) && this->vector_factors->has_seed_partners())
        for (size_t j = 0; j < this->likelihood_estimator_outputs.size(); ++j)
          if (this->likelihood_estimator_outputs[j].get() == pending[k])
            partner = this->paired_output(j);
      SeedFromPartner guard(pending[k], partner);
      value = pending[k]->evaluate_with_threshold(this->particle->parameters, threshold - result - remaining, output_below);
    }
    if (output_below)
    {
      below = true;
      return -arma::datum::inf;
    }
    result = result + value;
  }
  if (result < threshold)
    below = true;
  return result;
}

double VectorFactorVariables::subsample_evaluate_likelihoods(const Index* index) const
{
  double result = 0.0;
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      result = result + this->likelihood_estimator_outputs[*i]->subsample_evaluate(this->particle->parameters);
    }
  }
  return result;
}

arma::mat VectorFactorVariables::direct_get_gradient_of_log(const std::string &variable) const
{
  arma::mat current_parameter = this->particle->parameters[variable];
  arma::mat result(current_parameter.n_rows,current_parameter.n_cols);
  for (auto i=this->likelihood_estimator_outputs.begin();
       i!=this->likelihood_estimator_outputs.end();
       ++i)
  {
    if (*i!=NULL)
    {
      result = result + (*i)->get_gradient_of_log(variable,
                                                  this->particle->parameters);
    }
  }
  return result;
}

arma::mat VectorFactorVariables::direct_subsample_get_gradient_of_log(const std::string &variable) const
{
  arma::mat current_parameter = this->particle->parameters[variable];
  arma::mat result(current_parameter.n_rows,current_parameter.n_cols);
  for (auto i=this->likelihood_estimator_outputs.begin();
       i!=this->likelihood_estimator_outputs.end();
       ++i)
  {
    if (*i!=NULL)
    {
      result = result + (*i)->subsample_get_gradient_of_log(variable,
                                                            this->particle->parameters);
    }
  }
  return result;
}

arma::mat VectorFactorVariables::direct_get_gradient_of_log(const Index* index,
                                                            const std::string &variable) const
{
  // (C1762) every caller passes an index today; a future NULL stops with a
  // message instead of crashing
  if (index==NULL)
    ilike::stop("VectorFactorVariables::direct_get_gradient_of_log: internal: no index of factors given (for all factors, use the version without an index).");
  arma::mat current_parameter = this->particle->parameters[variable];
  arma::mat result(current_parameter.n_rows,current_parameter.n_cols);
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      result = result + this->likelihood_estimator_outputs[*i]->get_gradient_of_log(variable,
                                                                                    this->particle->parameters);
    }
  }
  return result;
}

// (C532) as direct_get_gradient_of_log, each likelihood plate's gradient a
// minibatch estimate
std::vector<arma::mat> VectorFactorVariables::direct_get_subsampled_gradients_of_log(const Index* index,
                                                                                     const std::vector<std::string> &variables,
                                                                                     size_t m,
                                                                                     RandomNumberGenerator &rng,
                                                                                     const Parameters &x) const
{
  return this->direct_get_control_variate_gradients_of_log(index, variables, m, rng, x, x, {});
}

// (C533) with control variates: a factor with a gradient at the centre gives
// its centred estimate, the others as without
std::vector<arma::mat> VectorFactorVariables::direct_get_control_variate_gradients_of_log(const Index* index,
                                                                                          const std::vector<std::string> &variables,
                                                                                          size_t m,
                                                                                          RandomNumberGenerator &rng,
                                                                                          const Parameters &x,
                                                                                          const Parameters &centre,
                                                                                          const std::map<std::string, std::map<size_t, arma::mat>> &full) const
{
  std::vector<arma::mat> result(variables.size());
  std::vector<const std::map<size_t, arma::mat>*> centred(variables.size(), NULL);
  for (size_t k = 0; k < variables.size(); ++k)
  {
    const arma::mat &current_parameter = x[variables[k]];
    result[k].zeros(current_parameter.n_rows, current_parameter.n_cols);
    auto found = full.find(variables[k]);
    if (found != full.end())
      centred[k] = &found->second;
  }
  std::vector<const arma::mat*> full_at_centre(variables.size());
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output == NULL)
      continue;
    // (a factor has a gradient at the centre for every variable, or for none)
    bool all = !variables.empty();
    for (size_t k = 0; all && (k < variables.size()); ++k)
    {
      all = (centred[k] != NULL) && (centred[k]->count(*i) > 0);
      if (all)
        full_at_centre[k] = &centred[k]->at(*i);
    }
    const std::vector<arma::mat> gradients = all ? output->get_control_variate_gradients_of_log(variables, x, m, rng, centre, full_at_centre)
                                                 : output->get_subsampled_gradients_of_log(variables, x, m, rng);
    for (size_t k = 0; k < variables.size(); ++k)
      result[k] = result[k] + gradients[k];
  }
  return result;
}

// (C533) each subsampling factor's full gradient at the centre (C895: as
// the factor gives it for its centred estimate; an annealed one's unscaled)
std::map<size_t, arma::mat> VectorFactorVariables::subsampled_gradients_at(const Index* index,
                                                                           const std::string &variable,
                                                                           size_t m,
                                                                           const Parameters &centre) const
{
  std::map<size_t, arma::mat> full;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if ((output != NULL) && output->subsamples(m))
      full[*i] = output->get_control_variate_centre_gradient(variable, centre);
  }
  return full;
}

// several variables at once (C204): each factor in the index is asked once
// for all of them, and the gradients are summed over the factors
std::vector<arma::mat> VectorFactorVariables::direct_get_gradients_of_log(const Index* index,
                                                                         const std::vector<std::string> &variables) const
{
  return this->direct_get_gradients_of_log_at(index, variables, this->particle->parameters);
}

// at a given point (the factors' gradients are functions of the parameters
// they are given; C208)
std::vector<arma::mat> VectorFactorVariables::direct_get_gradients_of_log_at(const Index* index,
                                                                            const std::vector<std::string> &variables,
                                                                            const Parameters &at) const
{
  std::vector<arma::mat> result(variables.size());
  for (size_t k = 0; k < variables.size(); ++k)
  {
    const arma::mat &current_parameter = at[variables[k]];
    result[k].zeros(current_parameter.n_rows, current_parameter.n_cols);
  }
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      std::vector<arma::mat> factor_gradients = this->likelihood_estimator_outputs[*i]->get_gradients_of_log(variables, at);
      for (size_t k = 0; k < variables.size(); ++k)
        result[k] = result[k] + factor_gradients[k];
    }
  }
  return result;
}

// (C501) the factors' Hessians summed, at a given point
arma::mat VectorFactorVariables::direct_get_hessian_of_log_at(const Index* index,
                                                              const std::vector<std::string> &variables,
                                                              const Parameters &at) const
{
  arma::uword total = 0;
  for (const std::string &variable : variables)
    total = total + at[variable].n_elem;
  arma::mat result(total, total, arma::fill::zeros);
  for (auto i = index->begin(); i != index->end(); ++i)
    if (this->likelihood_estimator_outputs[*i] != NULL)
      result = result + this->likelihood_estimator_outputs[*i]->get_hessian_of_log(variables, at);
  return result;
}

// (C222) each factor in one pass where it can, else evaluated and asked for
// its gradients separately; the values summed in the index's order, as
// evaluate_likelihoods
double VectorFactorVariables::evaluate_likelihoods_with_gradients(const Index* index,
                                                                  const std::vector<std::string> &variables,
                                                                  std::vector<arma::mat> &gradients)
{
  const Parameters &at = this->particle->parameters;
  gradients.resize(variables.size());
  for (size_t k = 0; k < variables.size(); ++k)
  {
    const arma::mat &current_parameter = at[variables[k]];
    gradients[k].zeros(current_parameter.n_rows, current_parameter.n_cols);
  }
  double result = 0.0;
  std::vector<arma::mat> factor_gradients;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output == NULL)
      continue;
    double value;
    if (!output->evaluate_with_gradients(at, variables, value, factor_gradients))
    {
      value = output->evaluate(at);
      factor_gradients = output->get_gradients_of_log(variables, at);
    }
    result = result + value;
    for (size_t k = 0; k < variables.size(); ++k)
      gradients[k] = gradients[k] + factor_gradients[k];
  }
  return result;
}

arma::mat VectorFactorVariables::direct_subsample_get_gradient_of_log(const Index* index,
                                                                      const std::string &variable) const
{
  arma::mat current_parameter = this->particle->parameters[variable];
  arma::mat result(current_parameter.n_rows,current_parameter.n_cols);
  for (auto i=index->begin();
       i!=index->end();
       ++i)
  {
    if (this->likelihood_estimator_outputs[*i]!=NULL)
    {
      result = result + this->likelihood_estimator_outputs[*i]->subsample_get_gradient_of_log(variable,
                                                                                              this->particle->parameters);
    }
  }
  return result;
}

const Factors* VectorFactorVariables::get_factors() const
{
  return this->vector_factors;
}

void VectorFactorVariables::forget_you_were_already_written_to_file()
{
  for (size_t i=0;
       i<this->likelihood_estimator_outputs.size();
       ++i)
  {
    this->likelihood_estimator_outputs[i]->forget_you_were_already_written_to_file();
  }
}

bool VectorFactorVariables::recycle_all_outputs(const Factors* factors,
                                                const Parameters &new_parameters)
{
  // what factors->simulate_factor_variables(new_parameters) returns: every
  // output initialised and simulated at new_parameters. All outputs are
  // reinitialised before any is simulated, so that a failure (an output that
  // cannot be reused) happens before any random numbers are used: the caller
  // then makes new objects, which use exactly the random numbers new objects
  // would.
  if ((factors == NULL) || (factors != this->vector_factors))
    return false;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[i].get();
    if ((output == NULL) || !output->reinitialise(new_parameters))
      return false;
  }
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    this->likelihood_estimator_outputs[i]->simulate(new_parameters);
    this->likelihood_estimator_outputs[i]->write_to_file_flag = false;
  }
  return true;
}

// (C2840) before this object is destroyed: each output may hand its
// objects to its estimator
void VectorFactorVariables::give_objects_for_reuse()
{
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
    if (this->likelihood_estimator_outputs[i] != NULL)
      this->likelihood_estimator_outputs[i]->give_objects_for_reuse();
}

void VectorFactorVariables::redo_carry_over(const FactorVariables* source_in,
                                            const Parameters &new_parameters,
                                            const Index* index)
{
  const VectorFactorVariables* source = dynamic_cast<const VectorFactorVariables*>(source_in);
  if ((source == NULL) || (source->particle == NULL) ||
      (source->likelihood_estimator_outputs.size() != this->likelihood_estimator_outputs.size()))
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    const LikelihoodEstimatorOutput* previous = source->likelihood_estimator_outputs[*i].get();
    // (every variable compared: which ones the step changed is not known here)
    if ((output != NULL) && (previous != NULL) && output->carries_over())
      output->carry_over_from(*previous, source->particle->parameters, new_parameters, NULL);
  }
}

bool VectorFactorVariables::recycle_with_new_outputs(const FactorVariables* source_in,
                                                     const Parameters &new_parameters,
                                                     const Index* new_outputs_index)
{
  const VectorFactorVariables* source = dynamic_cast<const VectorFactorVariables*>(source_in);
  if ((source == NULL) || (source->vector_factors != this->vector_factors) ||
      (source->likelihood_estimator_outputs.size() != this->likelihood_estimator_outputs.size()))
    return false;
  // as copy_with_new_outputs, output by output
  std::vector<std::string> changed;
  int changed_known = -1; // (found when first needed)
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[i].get();
    bool new_output = std::find(new_outputs_index->begin(),
                                new_outputs_index->end(),
                                i)!=new_outputs_index->end();
    if (new_output)
    {
      if ((output == NULL) || !output->reinitialise(new_parameters))
        return false;
      output->simulate_when_needed(new_parameters); // (dev/plan.md 3.21)
      if ((source->likelihood_estimator_outputs[i]!=NULL) && (source->particle!=NULL) && output->carries_over())
      {
        if (changed_known < 0)
          changed_known = changed_variables(source->particle->parameters, new_parameters, changed) ? 1 : 0;
        output->carry_over_from(*source->likelihood_estimator_outputs[i],
                                source->particle->parameters,
                                new_parameters,
                                (changed_known == 1) ? &changed : NULL);
      }
    }
    else if (source->likelihood_estimator_outputs[i]!=NULL)
    {
      if ((output == NULL) || !output->assign_from(*source->likelihood_estimator_outputs[i]))
        return false;
    }
    else if (output != NULL)
    {
      return false;
    }
  }
  // (C368) the redraw mode and each output's record, as a copy would have them
  // (a fresh output records where it is first evaluated)
  this->redraw_factors = source->redraw_factors;
  this->redraw_variables = source->redraw_variables;
  this->redraw_who = source->redraw_who;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[i].get();
    if (output == NULL)
      continue;
    const bool new_output = std::find(new_outputs_index->begin(), new_outputs_index->end(), i) != new_outputs_index->end();
    const LikelihoodEstimatorOutput* previous = source->likelihood_estimator_outputs[i].get();
    if (new_output || (previous == NULL))
    {
      output->redraw_at.clear();
      output->redraw_at_known = false;
    }
    else
    {
      output->redraw_at = previous->redraw_at;
      output->redraw_at_known = previous->redraw_at_known;
    }
  }
  return true;
}

// (dev/efficiency.md W5, route F) a factor kept through the points: its
// summary has size 0 and its value is the factor evaluated afresh
static bool kept_through_points(const LikelihoodEstimatorOutput* output)
{
  const LikelihoodEstimator* estimator = (output == NULL) ? NULL : output->get_likelihood_estimator();
  return (estimator != NULL) && estimator->restores_by_evaluating();
}

// (U7 item 10) an annealed factor whose power reads the point's variables:
// its summary is its value, and the power is computed at the point's variables
static bool power_reads_point(const LikelihoodEstimatorOutput* output)
{
  const AnnealedLikelihoodEstimator* estimator =
    (output == NULL) ? NULL : dynamic_cast<const AnnealedLikelihoodEstimator*>(output->get_likelihood_estimator());
  return (estimator != NULL) && estimator->power_reads_points();
}

bool VectorFactorVariables::summaries_need_points(const Index* index) const
{
  if (index == NULL)
    return false;
  for (auto i=index->begin(); i!=index->end(); ++i)
    if ((*i < this->likelihood_estimator_outputs.size()) &&
        (kept_through_points(this->likelihood_estimator_outputs[*i].get()) ||
         power_reads_point(this->likelihood_estimator_outputs[*i].get())))
      return true;
  return false;
}

int VectorFactorVariables::adaptive_summary_size(const Index* index) const
{
  if (index==NULL)
    return -1;
  int size = 0;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    const LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output==NULL)
      return -1;
    int n = output->adaptive_summary_size();
    if (n < 0)
      return -1;
    size = size + n;
  }
  return size;
}

void VectorFactorVariables::adaptive_summary(const Index* index, double* values) const
{
  size_t offset = 0;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    const LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    output->adaptive_summary(values + offset);
    offset = offset + size_t(output->adaptive_summary_size());
  }
}

double VectorFactorVariables::smcadaptive_from_summary(const Index* index,
                                                       const double* values,
                                                       const Parameters &parameters) const
{
  // as evaluate_smcadaptive_part_given_smcfixed_likelihoods: the same sum in
  // the same order
  double result = 0.0;
  size_t offset = 0;
  if (!this->redraw_factors.empty())
    ilike::stop(this->redraw_who + ": an estimate drawn again at each value cannot be weighted from a summary (an adaptive target); give the path a fixed schedule.");
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    const LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (kept_through_points(output))
      ilike::stop("VectorFactorVariables::smcadaptive_from_summary: a factor is kept through the points, which are not given.");
    result = result + output->smcadaptive_from_summary(values + offset, parameters);
    offset = offset + size_t(output->adaptive_summary_size());
  }
  return result;
}

bool VectorFactorVariables::restore_from_summary(const Index* index,
                                                const Index* other_index,
                                                const double* values,
                                                const Parameters &parameters,
                                                const Parameters* variables)
{
  // (W5, route F) the variables at which a factor kept through the points is
  // evaluated: the point's, with the restore's schedule (a shallow copy of
  // the particle's parameters, the schedule's matrices replacing its own)
  if (!this->redraw_factors.empty())
    ilike::stop(this->redraw_who + ": an estimate drawn again at each value cannot be restored from a summary; give the path a fixed schedule.");
  Parameters with_schedule;
  bool have_variables = (variables != NULL);
  size_t offset = 0;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (output==NULL)
      return false;
    if (kept_through_points(output))
    {
      // the state its evaluation at these variables leaves (as on the rich
      // path: a plate's terms are all computed, so moves that change one
      // element in place update only the terms reading it)
      if (!have_variables)
      {
        if (this->particle == NULL)
          return false;
        with_schedule = this->particle->parameters;
        with_schedule.merge_with_fixed(parameters);
        variables = &with_schedule;
        have_variables = true;
      }
      if (!output->reinitialise(*variables))
        return false;
      output->evaluate_smcfixed_part(*variables);
      output->evaluate_smcadaptive_part_given_smcfixed(*variables);
      continue; // (its summary has size 0)
    }
    if (power_reads_point(output))
    {
      // (U7 item 10) its power at the particle's variables with the schedule
      if (!have_variables)
      {
        if (this->particle == NULL)
          return false;
        with_schedule = this->particle->parameters;
        with_schedule.merge_with_fixed(parameters);
        variables = &with_schedule;
        have_variables = true;
      }
      output->restore_from_summary(values + offset, *variables);
    }
    else
      output->restore_from_summary(values + offset, parameters);
    offset = offset + size_t(output->adaptive_summary_size());
  }
  if (other_index!=NULL)
  {
    for (auto i=other_index->begin(); i!=other_index->end(); ++i)
    {
      LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
      if ((output==NULL) || !output->reinitialise(this->particle->parameters))
        return false;
      output->simulate(this->particle->parameters);
      output->write_to_file_flag = false;
    }
  }
  return true;
}

bool VectorFactorVariables::repoint_to(const Factors* factors)
{
  const VectorFactors* vector_factors_in = dynamic_cast<const VectorFactors*>(factors);
  if ((vector_factors_in == NULL) ||
      (vector_factors_in->number_of_likelihood_estimators() != this->likelihood_estimator_outputs.size()))
    return false;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    if ((this->likelihood_estimator_outputs[i] != NULL) &&
        !this->likelihood_estimator_outputs[i]->repoint_estimator(vector_factors_in->get_likelihood_estimator(i)))
      return false;
  }
  this->vector_factors = vector_factors_in;
  return true;
}

void VectorFactorVariables::smcadaptive_from_summaries(const Index* index,
                                                         const double* values,
                                                         size_t stride,
                                                         size_t n,
                                                         const Parameters &parameters,
                                                         double* results,
                                                         const SampleStore* points,
                                                         size_t first_point) const
{
  // as smcadaptive_from_summary for each point: the same sum, in the same
  // order (results start at 0.0 and each output's value is added in turn)
  std::fill(results, results + n, 0.0);
  std::vector<double> values_of_output(n);
  // (W5, route F) the variables of a point with the trial schedule, where a
  // factor kept through the points is evaluated, by an output of its own
  // (made here: nothing shared is written, so chunks may run in parallel)
  Parameters point_parameters;
  bool point_parameters_made = false;
  std::vector<std::pair<const LikelihoodEstimatorOutput*, size_t>> reading_points;
  size_t offset = 0;
  for (auto i=index->begin(); i!=index->end(); ++i)
  {
    const LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[*i].get();
    if (kept_through_points(output))
    {
      if (points == NULL)
        ilike::stop("VectorFactorVariables::smcadaptive_from_summaries: a factor is kept through the points, which are not given.");
      if (!point_parameters_made)
      {
        point_parameters.merge_with_fixed(parameters);
        point_parameters_made = true;
      }
      std::unique_ptr<LikelihoodEstimatorOutput> scratch(output->duplicate());
      for (size_t j = 0; j < n; ++j)
      {
        points->assign_into(first_point + j, point_parameters);
        scratch->reinitialise(point_parameters);
        scratch->evaluate_smcfixed_part(point_parameters);
        scratch->evaluate_smcadaptive_part_given_smcfixed(point_parameters);
        results[j] = results[j] + scratch->log_likelihood;
      }
      continue; // (its summary has size 0)
    }
    if (power_reads_point(output))
    {
      // (U7 item 10) its value from the summary, its power at the point's
      // variables: done below, each point's variables assigned once for all
      // such factors
      reading_points.emplace_back(output, offset);
      offset = offset + size_t(output->adaptive_summary_size());
      continue;
    }
    output->smcadaptive_from_summaries(values + offset, stride, n, parameters, values_of_output.data());
    for (size_t j = 0; j < n; ++j)
      results[j] = results[j] + values_of_output[j];
    offset = offset + size_t(output->adaptive_summary_size());
  }
  if (!reading_points.empty())
  {
    if (points == NULL)
      ilike::stop("VectorFactorVariables::smcadaptive_from_summaries: a factor's power reads the points, which are not given.");
    if (!point_parameters_made)
      point_parameters.merge_with_fixed(parameters);
    // (only the variables the powers read)
    std::vector<std::string> names;
    for (const auto &item : reading_points)
      for (const std::string &name : dynamic_cast<const AnnealedLikelihoodEstimator*>(item.first->get_likelihood_estimator())->get_power_point_variables())
        if (std::find(names.begin(), names.end(), name) == names.end())
          names.push_back(name);
    const std::vector<size_t> positions = points->variable_positions(names);
    for (size_t j = 0; j < n; ++j)
    {
      points->assign_positions_into(first_point + j, point_parameters, positions);
      for (const auto &item : reading_points)
        results[j] = results[j] + item.first->smcadaptive_from_summary(values + item.second + j*stride, point_parameters);
    }
  }
}

bool VectorFactorVariables::may_be_negative() const
{
  for (auto i = this->likelihood_estimator_outputs.begin(); i != this->likelihood_estimator_outputs.end(); ++i)
    if ((*i != NULL) && ((*i)->get_likelihood_estimator() != NULL) && (*i)->get_likelihood_estimator()->may_be_negative())
      return true;
  return false;
}

double VectorFactorVariables::sign() const
{
  double product = 1.0;
  for (auto i = this->likelihood_estimator_outputs.begin(); i != this->likelihood_estimator_outputs.end(); ++i)
    if (*i != NULL)
      product = product * (*i)->sign;
  return product;
}

bool VectorFactorVariables::has_compact_values() const
{
  for (auto i = this->likelihood_estimator_outputs.begin(); i != this->likelihood_estimator_outputs.end(); ++i)
  {
    if ((*i)->compact_size() == 0)
      return false;
  }
  return true;
}

size_t VectorFactorVariables::number_of_compact_values() const
{
  size_t n = 0;
  for (auto i = this->likelihood_estimator_outputs.begin(); i != this->likelihood_estimator_outputs.end(); ++i)
    n += (*i)->compact_size();
  return n;
}

void VectorFactorVariables::compact_values(double *values) const
{
  size_t offset = 0;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    this->likelihood_estimator_outputs[i]->compact_values(values + offset);
    offset += this->likelihood_estimator_outputs[i]->compact_size();
  }
}

void VectorFactorVariables::write_compact_values(const std::string &directory_name,
                                                 const std::string &index,
                                                 const double *values) const
{
  this->write_compact(directory_name, index, values, false);
}

void VectorFactorVariables::write_compact_values_with_current(const std::string &directory_name,
                                                              const std::string &index,
                                                              const double *values) const
{
  this->write_compact(directory_name, index, values, true);
}

// (DA1) a surrogate's output is not written (LikelihoodEstimator::not_written)
static bool not_written(const LikelihoodEstimatorOutput* output)
{
  if (output == NULL)
    return false;
  const LikelihoodEstimator* estimator = output->get_likelihood_estimator();
  return (estimator != NULL) && estimator->not_written;
}

void VectorFactorVariables::write_compact(const std::string &directory_name,
                                          const std::string &index,
                                          const double *values,
                                          bool with_current) const
{
  // the same directories as write_to_file, built once per directory
  if (!this->factor_directories)
    this->factor_directories.reset(new FactorDirectories());
  FactorDirectories &cache = *this->factor_directories;
  if ( (cache.names.size() != this->likelihood_estimator_outputs.size()) ||
       (cache.directory != directory_name) )
  {
    cache.directory = directory_name;
    cache.names.clear();
    for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
      cache.names.push_back(directory_name + "/factor" + std::to_string(i+1));
  }
  // (C2340: each record's own length, which may not be that of the output now)
  size_t offset = 0;
  for (size_t i=0; i<this->likelihood_estimator_outputs.size(); ++i)
  {
    LikelihoodEstimatorOutput* output = this->likelihood_estimator_outputs[i].get();
    if (not_written(output))
    {
      offset += output->record_size(values + offset);
      continue;
    }
    // (as write_to_file_with_current) a run that follows the caller is
    // written from the current state, which the caller has weighted since
    const LikelihoodEstimator* algorithm = with_current ? output->get_likelihood_estimator() : NULL;
    if ((algorithm != NULL) && algorithm->is_written_while_following())
      output->write_to_file(cache.names[i], index);
    else
      output->write_compact_values(cache.names[i], index, values + offset);
    offset += output->record_size(values + offset);
  }
}

void VectorFactorVariables::write_to_file(const std::string &directory_name,
                                          const std::string &index) const
{
  for (size_t i=0;
       i<this->likelihood_estimator_outputs.size();
       ++i)
  {
    if (not_written(this->likelihood_estimator_outputs[i].get()))
      continue;
    std::string factor_directory_name = directory_name + "/factor" + std::to_string(i+1);
    this->likelihood_estimator_outputs[i]->write_to_file(factor_directory_name,
                                                         index);
  }
}

// (dev/algorithms/active-subspaces.md AS6) the outputs of factors that follow
// the caller's annealing with their points kept come from the current state
// (weighted at the caller's latest target); every other output is this stored
// state's own, as write_to_file
void VectorFactorVariables::write_to_file_with_current(const std::string &directory_name,
                                                       const std::string &index,
                                                       const FactorVariables* current) const
{
  const VectorFactorVariables* now = dynamic_cast<const VectorFactorVariables*>(current);
  for (size_t i=0;
       i<this->likelihood_estimator_outputs.size();
       ++i)
  {
    std::string factor_directory_name = directory_name + "/factor" + std::to_string(i+1);
    LikelihoodEstimatorOutput* own = this->likelihood_estimator_outputs[i].get();
    if (not_written(own))
      continue;
    LikelihoodEstimatorOutput* written = own;
    if ((now != NULL) && (i < now->likelihood_estimator_outputs.size()) && (now->likelihood_estimator_outputs[i] != NULL))
    {
      const LikelihoodEstimator* algorithm = now->likelihood_estimator_outputs[i]->get_likelihood_estimator();
      if ((algorithm != NULL) && algorithm->is_written_while_following())
        written = now->likelihood_estimator_outputs[i].get();
    }
    written->write_to_file(factor_directory_name, index);
  }
}

void VectorFactorVariables::close_ofstreams()
{
  for (size_t i=0;
       i<this->likelihood_estimator_outputs.size();
       ++i)
  {
    this->likelihood_estimator_outputs[i]->close_ofstreams();
  }
}
LikelihoodEstimatorOutput* VectorFactorVariables::get_output(size_t i) const
{
  return this->likelihood_estimator_outputs[i].get();
}

void VectorFactorVariables::renew_random_numbers(const Index* index, const Parameters &parameters)
{
  if (index == NULL)
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
    if ((this->likelihood_estimator_outputs[*i] != NULL) && this->likelihood_estimator_outputs[*i]->carries_random_numbers())
      this->replace_with_new_output(*i, parameters);
}

std::unique_ptr<LikelihoodEstimatorOutput> VectorFactorVariables::replace_with_new_output(size_t i,
                                                                                          const Parameters &parameters)
{
  std::unique_ptr<LikelihoodEstimatorOutput> old = std::move(this->likelihood_estimator_outputs[i]);
  LikelihoodEstimatorOutput* output = this->vector_factors->get_likelihood_estimator(i)->initialise(parameters);
  output->simulate(parameters);
  output->write_to_file_flag = false;
  this->likelihood_estimator_outputs[i].reset(output);
  return old;
}

void VectorFactorVariables::put_back_output(size_t i, std::unique_ptr<LikelihoodEstimatorOutput> output)
{
  this->likelihood_estimator_outputs[i] = std::move(output);
}

// (M3) each output of index remakes its fresh part
void VectorFactorVariables::redraw_on_final_step(const Index* index)
{
  if ((index == NULL) || (this->particle == NULL))
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
    if (this->likelihood_estimator_outputs[*i] != NULL)
      this->likelihood_estimator_outputs[*i]->redraw_on_final_step(this->particle->parameters);
}

// (M4) each output of index re-evaluated at its own draws
void VectorFactorVariables::refresh_after_smc_adapt(const Index* index)
{
  if ((index == NULL) || (this->particle == NULL))
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
    if (this->likelihood_estimator_outputs[*i] != NULL)
      this->likelihood_estimator_outputs[*i]->refresh_after_smc_adapt(this->particle->parameters);
}

}
