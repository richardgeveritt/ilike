#include <algorithm>
#include "hooks.h"
#include "model_jump_transformation.h"
#include "involution_step.h"
#include "jump_factors.h"
#include "smc_output.h"
#include "particles.h"
#include "particle.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "factors.h"
#include "index.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "estimate_replay.h"
#include "annealed_likelihood_estimator_output.h"

namespace ilike
{

ModelJumpTransformation::ModelJumpTransformation(InvolutionFunctions* functions_in,
                                                 const std::string &indicator_in,
                                                 const std::vector<std::string> &variables_in,
                                                 const std::vector<double> &models_in,
                                                 Factors* factors_in,
                                                 const Index* index_in,
                                                 const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                                                 const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                                                 RandomNumberGenerator* rng_in,
                                                 size_t check_in,
                                                 bool marginal_in)
  : functions(functions_in), indicator(indicator_in), variables(variables_in), models(models_in),
    factors(factors_in), index(index_in), proposals_to_transform_for(proposals_to_transform_for_in),
    proposals_to_find_gradient_for(proposals_to_find_gradient_for_in), rng(rng_in), check(check_in),
    marginal(marginal_in)
{
}

static double largest_difference(const arma::mat &a, const arma::mat &b)
{
  if (a.n_elem == 0)
    return 0.0;
  return arma::abs(a - b).max() / (1.0 + std::max(arma::abs(a).max(), arma::abs(b).max()));
}

ModelJumpTransformation::~ModelJumpTransformation()
{
}

static bool jump_prefixed(const std::string &name)
{
  return name.compare(0, std::string(jump_prefix).size(), jump_prefix) == 0;
}

// the state without a transition's own names (the prefixed auxiliary
// variables, ilike_tsmc_from and ilike_tsmc_reversed)
static Parameters model_state(const Parameters &parameters)
{
  Parameters state = parameters;
  std::vector<std::string> names = state.get_vector_variables();
  for (const std::string &name : names)
    if (jump_prefixed(name) || (name == tsmc_from_name) || (name == tsmc_reversed_name) || tsmc_seed_named(name))
      state.erase_variable(name);
  return state;
}

// (x', u') = phi(xi), xi = (x, k', u): the particle's parameters at model k'
// (a copy of state, which shares the fixed entries, the sequence's variable
// among them, as every particle does), with u' and k (as <k>_proposed) under
// the prefix; checked (on the first `check` draws) that the jump back undoes it
Parameters ModelJumpTransformation::mapped(const Parameters &state, const Parameters &xi, double k, double k_new,
                                           const std::vector<std::string> &existing,
                                           const std::vector<std::string> &auxiliary_names)
{
  const std::string to_name = this->indicator + "_proposed";
  Parameters image = this->functions->map(xi);
  Parameters jumped = state;
  for (const std::string &v : this->variables)
  {
    const arma::mat* value = static_cast<const Parameters&>(image).find_vector(v);
    if (value == NULL)
      ilike::stop("sequence = models(…): the transform does not return " + v + ".");
    jumped.overwrite_variable(v, *value);
  }
  jumped.overwrite_variable(this->indicator, arma::mat(1, 1, arma::fill::value(k_new)));
  std::vector<std::string> reverse_names;
  for (const std::string &name : image.get_vector_variables())
  {
    if ((std::find(this->variables.begin(), this->variables.end(), name) != this->variables.end()) ||
        (name == this->indicator) || (name == to_name) ||
        (std::find(existing.begin(), existing.end(), name) != existing.end()))
      continue;
    reverse_names.push_back(name);
  }
  // (C463) the jump back, from xi' = (x', k, u'), must give back x's entries
  // in the model before the jump, and u
  if (this->functions->checked() && (this->checked_draws < this->check))
  {
    ++this->checked_draws;
    Parameters xi_image = jumped.deep_copy();
    xi_image[to_name] = arma::mat(1, 1, arma::fill::value(k));
    for (const std::string &name : reverse_names)
      xi_image[name] = static_cast<const Parameters&>(image)[name];
    Parameters back = this->functions->map(xi_image);
    const std::string wrong = "sequence = models(…, transform = rj(…)): the map for the jump back does not undo the map for the jump: "
                              "applying both does not give back ";
    for (const std::string &v : this->variables)
    {
      const arma::mat &before = static_cast<const Parameters&>(xi)[v];
      const arma::mat* again = static_cast<const Parameters&>(back).find_vector(v);
      const size_t active = std::min(size_t(std::lround(k)), size_t(before.n_elem));
      if ((again == NULL) || (again->n_elem < active) ||
          (largest_difference(arma::mat(arma::vectorise(*again)).head_rows(active), arma::mat(arma::vectorise(before)).head_rows(active)) > 1e-8))
        ilike::stop(wrong + v + ".");
    }
    for (const std::string &name : auxiliary_names)
    {
      const arma::mat* again = static_cast<const Parameters&>(back).find_vector(name);
      const arma::mat &drawn = static_cast<const Parameters&>(xi)[name];
      if ((again == NULL) || (arma::size(*again) != arma::size(drawn)) || (largest_difference(*again, drawn) > 1e-8))
        ilike::stop(wrong + "the auxiliary variable " + name + ".");
    }
  }
  for (const std::string &name : reverse_names)
    jumped.overwrite_variable(std::string(jump_prefix) + name, static_cast<const Parameters&>(image)[name]);
  jumped.overwrite_variable(std::string(jump_prefix) + to_name, arma::mat(1, 1, arma::fill::value(k)));
  return jumped;
}

// a particle of the generation made again at its new parameters, evaluated at
// the current target (that is its previous target: weight 1); its move
// output (the chain's stored iterations, which are what is written out)
// replaced by the new state alone, as the first generation's particles are
void ModelJumpTransformation::find_estimated_factors()
{
  if (this->estimated_found)
    return;
  this->estimated_found = true;
  const VectorFactors* list = dynamic_cast<const VectorFactors*>(this->factors);
  const MappedBackFactor* start = find_mapped_back_factor(this->factors);
  if ((list == NULL) || (start == NULL))
    return;
  for (size_t f = 0; f < list->number_of_likelihood_estimators(); ++f)
  {
    LikelihoodEstimator* estimator = list->get_likelihood_estimator(f);
    if ((estimator == NULL) || !estimator->value_is_estimated())
      continue;
    check_estimate_kind(estimator, "sequence = models(…): factor " + std::to_string(f + 1));
    this->estimated.push_back(f);
    const std::vector<size_t> &inner = start->get_inner_factors();
    if (std::find(inner.begin(), inner.end(), f) != inner.end())
      this->jump_estimated.push_back(f);
  }
}

// (U7 item 9, the extended target of C373's design (ii)) each estimate's
// random numbers are part of the particle: they are kept where the point
// they estimate at is unchanged, or drawn again from a record
void ModelJumpTransformation::remake(Particles &generation, size_t p, const Parameters &parameters,
                                     Estimates estimates, const Parameters* records)
{
  Particle &particle = generation[p]->back();
  Particle remade(parameters, this->factors, this->proposals_to_transform_for, this->proposals_to_find_gradient_for);
  this->find_estimated_factors();
  if (!this->estimated.empty())
  {
    VectorFactorVariables* to = dynamic_cast<VectorFactorVariables*>(remade.factor_variables.get());
    const VectorFactorVariables* from = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
    if ((to == NULL) || (from == NULL))
      ilike::stop("sequence = models(…): the model's factors are needed as a list of outputs.");
    for (size_t f : this->estimated)
    {
      const bool jump = (std::find(this->jump_estimated.begin(), this->jump_estimated.end(), f) != this->jump_estimated.end());
      if (!jump || (estimates == Estimates::carry_all))
        to->put_back_output(f, std::unique_ptr<LikelihoodEstimatorOutput>(from->get_output(f)->duplicate()));
      else if (estimates == Estimates::records_jump)
      {
        const arma::mat* record = (records != NULL) ? records->find_vector(tsmc_seed_name(f)) : NULL;
        if (record == NULL)
          ilike::stop("sequence = models(…): factor " + std::to_string(f + 1) + "'s record of random numbers is missing at the end of the transition.");
        redraw_factor_from_record(remade, arma::vectorise(*record), f, "sequence = models(…)");
      }
      // (fresh_jump: the new model's estimate as drawn by the constructor)
    }
  }
  remade.evaluate_likelihoods(this->index);
  // (U7 item 10) the bridge factors skip their values where their power is
  // 0, as it is here at the start of the transition; the weights at the next
  // targets, computed from the particles' summaries (flat generations), need
  // them, so they are evaluated now (the whole-particle weights would
  // evaluate them at the first of those targets anyway)
  {
    VectorFactorVariables* outputs = dynamic_cast<VectorFactorVariables*>(remade.factor_variables.get());
    if (outputs != NULL)
      for (size_t f = 0; f < outputs->number_of_outputs(); ++f)
        if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(outputs->get_output(f)))
          annealed->evaluate_skipped_fixed_part(remade.parameters);
  }
  remade.previous_target_evaluated = remade.target_evaluated;
  remade.tuning = particle.tuning;
  generation.particles[p].reset(new SinglePointMoveOutput(std::move(remade)));
}

// the integer i if s is within 1e-6 of it: the Sequencer's bisection takes a
// schedule point as reached within a tiny fraction of the step, about 1e-9,
// without setting the value to it exactly (such a value is the model point);
// -1 otherwise
static long model_point(double s)
{
  const double nearest = std::round(s);
  return (std::abs(s - nearest) > 1e-6) ? -1 : long(nearest);
}

// (U7 item 10) where the jump acts (the start of a transition; and the end
// of a transition down): there a flat generation is made whole first
bool ModelJumpTransformation::acts_at(const SMCOutput* current_state, double s) const
{
  const long point = model_point(s);
  return (point >= 1) && (size_t(point) < this->models.size());
}

bool ModelJumpTransformation::acts_after_weighting(const SMCOutput* current_state, double s) const
{
  const long point = model_point(s);
  if ((point < 2) || (size_t(point) > this->models.size()))
    return false;
  return this->models[size_t(point) - 1] < this->models[size_t(point) - 2];
}

void ModelJumpTransformation::transform_at(SMCOutput* current_state, double s)
{
  const long point = model_point(s);
  if ((point < 1) || (size_t(point) >= this->models.size()))
    return;
  const size_t i = size_t(point);
  Particles &generation = current_state->back();
  if (generation.is_flat())
    ilike::stop("sequence = models(…): the particles are not kept whole (an SMC with transformations keeps rich generations).");
  // (stage 2) the estimate at model m_i, recorded once (as the particles jump)
  if (this->log_evidences.size() < i)
    this->log_evidences.resize(i, arma::datum::nan);
  this->log_evidences[i - 1] = current_state->log_likelihood;
  const double k_old = this->models[i - 1];
  const double k_new = this->models[i];
  // (C463) to a smaller model: the bridges on the old (larger) model's side
  const bool down = (k_new < k_old);
  const std::string to_name = this->indicator + "_proposed";
  bool changed = false;
  for (size_t p = 0; p < generation.size(); ++p)
  {
    Particle &particle = generation[p]->back();
    const arma::mat* from = particle.parameters.find_vector(tsmc_from_name);
    if ((from != NULL) && ((*from)(0) == double(i)))
      continue; // (jumped already)
    const arma::mat* k = particle.parameters.find_vector(this->indicator);
    if ((k == NULL) || ((*k)(0) != k_old))
      ilike::stop("sequence = models(" + this->indicator + ", …): a particle is not at model " + std::to_string(int(k_old)) +
                 " where the transform to the next model starts.");
    // the state, without the previous transition's names, the model's names
    // (to tell u from them), and xi = (x, k', u), u ~ q(. | x, k')
    Parameters state = model_state(particle.parameters);
    std::vector<std::string> existing = state.get_vector_variables();
    Parameters xi = state.deep_copy();
    xi[to_name] = arma::mat(1, 1, arma::fill::value(k_new));
    Parameters u = this->functions->draw(*this->rng, xi);
    std::vector<std::string> auxiliary_names = u.get_vector_variables();
    for (const std::string &name : auxiliary_names)
    {
      if (std::find(existing.begin(), existing.end(), name) != existing.end())
        ilike::stop("sequence = models(…): the transform's auxiliary variable " + name + " has the name of a variable of the model.");
      xi[name] = static_cast<const Parameters&>(u)[name];
    }
    Parameters jumped;
    if (down)
    {
      // (x, u) kept at the old model, with k' (as <k>_proposed) and u under the
      // prefix: the start of the bridges, pi(k, x) q(u | x); the map is
      // applied at their end (transform_after_weighting)
      jumped = state;
      for (const std::string &name : auxiliary_names)
        jumped.overwrite_variable(std::string(jump_prefix) + name, static_cast<const Parameters&>(u)[name]);
      jumped.overwrite_variable(std::string(jump_prefix) + to_name, arma::mat(1, 1, arma::fill::value(k_new)));
      jumped.overwrite_variable(tsmc_reversed_name, arma::mat(1, 1, arma::fill::value(1.0)));
    }
    else
      // the jumped particles have exactly the density f0, the start of the bridges
      jumped = this->mapped(state, xi, k_old, k_new, existing, auxiliary_names);
    jumped.overwrite_variable(tsmc_from_name, arma::mat(1, 1, arma::fill::value(double(i))));
    // (U7 item 9) the records of the smaller model's estimates, held through
    // the bridges (f0 draws them again wherever the particle maps back to):
    // going up, the particle's own (s_old); going down, fresh ones (s_new),
    // drawn at the image the bridges start from
    this->find_estimated_factors();
    if (!this->jump_estimated.empty())
    {
      const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
      const VectorFactors* list = dynamic_cast<const VectorFactors*>(this->factors);
      Parameters image;
      if (down)
        image = this->mapped(state, xi, k_old, k_new, existing, auxiliary_names);
      for (size_t f : this->jump_estimated)
      {
        arma::colvec record;
        if (down)
        {
          LikelihoodEstimator* estimator = estimator_of(list->get_likelihood_estimator(f));
          std::unique_ptr<LikelihoodEstimatorOutput> fresh(estimator->initialise(image));
          fresh->write_to_file_flag = false;
          fresh->simulate(image);
          fresh->evaluate(image);
          record = seed_record(*fresh, "sequence = models(…)", f);
        }
        else
        {
          const LikelihoodEstimatorOutput* own = estimate_of(outputs->get_output(f));
          if (own == NULL)
            ilike::stop("sequence = models(…): factor " + std::to_string(f + 1) + " has no estimate to hold through the transition.");
          record = seed_record(*own, "sequence = models(…)", f);
          // (as C373 checks its templates) the bridges' own copy of the
          // estimator, drawn from the record at the particle's point, must
          // give the particle's estimate: on the first draws of each transition
          if (p < 10)
          {
            const MappedBackFactor* start = find_mapped_back_factor(this->factors);
            const std::vector<size_t> &inner = start->get_inner_factors();
            const size_t j = size_t(std::find(inner.begin(), inner.end(), f) - inner.begin());
            delete replay_estimate(estimator_of(start->inner_estimator(j)), particle.parameters, *own, "sequence = models(…)", f);
            // (and the record itself: drawn again from it, the same estimate)
            std::unique_ptr<LikelihoodEstimatorOutput> again(redraw_from_record(estimator_of(start->inner_estimator(j)), particle.parameters,
                                                                                record, "sequence = models(…)", f));
            const double a = again->log_likelihood, b = own->log_likelihood;
            if (!((a == b) || (std::abs(a - b) <= 1e-10*std::max(1.0, std::abs(b)))))
              ilike::stop("sequence = models(…): factor " + std::to_string(f + 1) + "'s estimate, drawn again from its record of random numbers, "
                         "is not the same (" + std::to_string(a) + " against " + std::to_string(b) + ").");
          }
        }
        jumped.overwrite_variable(tsmc_seed_name(f), arma::mat(record));
      }
    }
    this->remake(generation, p, jumped, down ? Estimates::carry_all : Estimates::fresh_jump);
    changed = true;
  }
  if (changed)
    generation.forget_adaptive_summaries();
}

// (C463) the end of a transition to a smaller model, run on the old model's
// side: at s = i + 1 the target is the new model through the map, pi(k',
// phi(x, u)) q(u' | .) / |J|, so (x', u') = phi(x, u) has the new model's
// extended target pi(k', x') q(u' | x') exactly (weight 1); the particles
// are then as at the end of a transition to a larger model
void ModelJumpTransformation::transform_after_weighting(SMCOutput* current_state, double s)
{
  const long point = model_point(s);
  if ((point < 2) || (size_t(point) > this->models.size()))
    return;
  const size_t i = size_t(point) - 1;
  const double k_old = this->models[i - 1];
  const double k_new = this->models[i];
  if (k_new > k_old)
    return;
  Particles &generation = current_state->back();
  const std::string to_name = this->indicator + "_proposed";
  bool changed = false;
  for (size_t p = 0; p < generation.size(); ++p)
  {
    Particle &particle = generation[p]->back();
    const arma::mat* reversed = particle.parameters.find_vector(tsmc_reversed_name);
    const arma::mat* from = particle.parameters.find_vector(tsmc_from_name);
    if ((reversed == NULL) || ((*reversed)(0) == 0.0) || (from == NULL) || ((*from)(0) != double(i)))
      continue;
    // (C464) marginal routes: at s = i + 1 the target is f0(x), the average
    // over the routes r of f0(x, r) = pi(k', z_r) q(u_r | z_r)/|J| (the
    // routes' probability 1/R included). Drawing r with probability
    // f0(x, r)/sum_r' f0(x, r') gives (x, r) the joint density f0(x, r)/R,
    // which is the conditional routes' f0 with the route uniform; the map
    // then makes it the new model's extended target as below: weight 1
    if (this->marginal)
    {
      const MappedBackFactor* start = find_mapped_back_factor(this->factors);
      if (start == NULL)
        ilike::stop("sequence = models(…, routes = marginal): the bridges' factors are missing.");
      const arma::colvec values = start->route_log_values(particle.parameters);
      arma::colvec probabilities = arma::exp(values - values.max());
      probabilities /= arma::accu(probabilities);
      const double draw = runif(*this->rng);
      size_t r = 0;
      double cumulative = probabilities(0);
      while ((r + 1 < probabilities.n_elem) && (draw >= cumulative))
        cumulative += probabilities(++r);
      particle.parameters.overwrite_variable(std::string(jump_prefix) + this->functions->route_name(),
                                             arma::mat(1, 1, arma::fill::value(double(r))));
    }
    Parameters state = model_state(particle.parameters);
    std::vector<std::string> existing = state.get_vector_variables();
    // xi = (x, k', u): the prefixed names without their prefix
    Parameters xi = state.deep_copy();
    std::vector<std::string> auxiliary_names;
    for (auto v = particle.parameters.vector_begin(); v != particle.parameters.vector_end(); ++v)
      if (jump_prefixed(v->first))
      {
        const std::string name = v->first.substr(std::string(jump_prefix).size());
        xi[name] = *v->second.first;
        if (name != to_name)
          auxiliary_names.push_back(name);
      }
    Parameters jumped = this->mapped(state, xi, k_old, k_new, existing, auxiliary_names);
    jumped.overwrite_variable(tsmc_from_name, arma::mat(1, 1, arma::fill::value(double(i))));
    // (U7 item 9) the new model's estimates are those f0 had here, from s_new.
    // The particle is now at the smaller model with the larger one through
    // the map as its f0 (with power 1 - t, which is not quite 0 where the
    // bisection reached s = i + 1 only to within its tolerance): that f0's
    // records are the larger model's own estimates, as at the start of a
    // transition up
    const Parameters records = particle.parameters;
    this->find_estimated_factors();
    if (!this->jump_estimated.empty())
    {
      const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
      for (size_t f : this->jump_estimated)
      {
        const LikelihoodEstimatorOutput* own = estimate_of(outputs->get_output(f));
        if (own == NULL)
          ilike::stop("sequence = models(…): factor " + std::to_string(f + 1) + " has no estimate to hold through the transition.");
        jumped.overwrite_variable(tsmc_seed_name(f), arma::mat(seed_record(*own, "sequence = models(…)", f)));
      }
    }
    this->remake(generation, p, jumped, Estimates::records_jump, &records);
    changed = true;
  }
  if (changed)
    generation.forget_adaptive_summaries();
}

}
