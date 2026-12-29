#include <cmath>
#include "hooks.h"
#include "zero_target.h"
#include "annealed_latent_step.h"
#include "estimate_replay.h"
#include "particle.h"
#include "index.h"
#include "factor_variables.h"
#include "vector_factor_variables.h"
#include "vector_factors.h"
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "mcmc.h"

namespace ilike
{

AnnealedLatentStep::AnnealedLatentStep(size_t bridges_in, SMCPath* path_in, Index* state_index_in,
                                       const std::vector<size_t> &kernel_in)
  : annealing(bridges_in, path_in, state_index_in, kernel_in)
{
  if ((bridges_in > 0) && (path_in == NULL))
    ilike::stop("annealed(…): the path's SMC was not built.");
}

AnnealedLatentStep::AnnealedLatentStep(const AnnealedLatentStep &another)
  : annealing(another.annealing)
{
}

AnnealedLatentStep::~AnnealedLatentStep()
{
}

RatioStep* AnnealedLatentStep::duplicate() const
{
  return new AnnealedLatentStep(*this);
}

double AnnealedLatentStep::draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const
{
  ilike::stop("AnnealedLatentStep::draw: an annealed move's step changes the state (draw_state).");
}

void AnnealedLatentStep::link_kernel(const std::vector<const MCMC*> &cycle)
{
  this->annealing.link_kernel(cycle, "annealed");
}

double AnnealedLatentStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const
{
  // the variables the proposal changed: theta and theta'
  std::vector<std::string> names;
  Parameters start, end;
  {
    const Parameters &before = current.parameters;
    const Parameters &after = proposed.parameters;
    for (auto a = after.vector_begin(); a != after.vector_end(); ++a)
    {
      const arma::mat* b = before.find_vector(a->first);
      if ((b == NULL) || (b->n_elem != a->second.first->n_elem))
        continue;
      if ((b == a->second.first.get()) || arma::approx_equal(*b, *a->second.first, "absdiff", 0.0))
        continue;
      names.push_back(a->first);
      start[a->first] = *b;
      end[a->first] = *a->second.first;
    }
  }
  // (the new state is made on a copy of the current particle)
  Particle annealed = current;
  if (names.empty())
  {
    // (the proposal changed nothing: the new state is the current one)
    proposed = std::move(annealed);
    return 0.0;
  }
  const double cached = annealed.get_cached_likelihoods(index);
  // (from a current point of zero target, any rule for the next state leaves
  // the target invariant, which puts no mass there: the move without a path,
  // accepted if the new target is positive; a path could not start there,
  // its first weight being infinite)
  const bool use_path = (this->annealing.bridges > 0) && (cached != -arma::datum::inf);
  double log_ratio = 0.0;
  // (C368, dev/algorithms/conditional-smc.md C4 case B) the estimates the
  // move's factors include (they read the moved variables): drawn again from
  // their own seeds at each new value (common random numbers), so that each
  // ratio is Zhat(theta_{k+1}, u, s)/Zhat(theta_k, u, s) with the same s
  std::vector<size_t> redrawn;
  VectorFactorVariables* annealed_variables = dynamic_cast<VectorFactorVariables*>(annealed.factor_variables.get());
  if (!use_path)
  {
    // (no bridges: r = q-ratio x gamma_1(x_0)/gamma_0(x_0), the estimate at
    // theta' from the chain's own seed)
    const VectorFactors* factors = (annealed_variables != NULL) ? dynamic_cast<const VectorFactors*>(annealed_variables->get_factors()) : NULL;
    bool any = false;
    if (factors != NULL)
      for (auto i = index->begin(); i != index->end(); ++i)
        if ((factors->get_likelihood_estimator(*i) != NULL) && factors->get_likelihood_estimator(*i)->value_is_estimated())
          any = true;
    if (any)
    {
      for (size_t f : estimated_factors_of(current, "annealed(…)"))
        for (auto i = index->begin(); i != index->end(); ++i)
          if (*i == f)
            redrawn.push_back(f);
      for (size_t f : redrawn)
        if (annealed_variables->get_output(f) != NULL)
          annealed_variables->get_output(f)->redraw_at_known = false;
      annealed_variables->set_redraw(redrawn, names, "annealed(…)");
      annealed.evaluate_likelihoods(index); // (records theta for each; a drawn estimate keeps its value)
    }
    for (const std::string &name : names)
      annealed.parameters.overwrite_variable(name, end[name]);
  }
  else
  {
    // (dev/algorithms/conditional-smc.md C4, case A) factors that are
    // estimates and do not read theta: along the path each is a fixed factor
    // of the state's other variables and its random numbers, so the path's
    // first point takes the chain's estimates and the new state takes the
    // path's last point's (drawn again from their seeds), the kernel's moves
    // being pseudo-marginal; an estimate reading theta (case B) is refused
    const std::vector<size_t> estimated = estimated_factors_of(current, "annealed(…, bridges = K)");
    // (C368, case B) those that read the moved variables (the move's factors)
    // are drawn again from their own seeds at each bridge; those that do not
    // (case A) are fixed factors of the kernel's variables along the path
    for (size_t f : estimated)
      for (auto i = index->begin(); i != index->end(); ++i)
        if (*i == f)
          redrawn.push_back(f);
    // the path: the general engine with one particle from the current state
    Particle end_particle;
    log_ratio = estimated.empty()
      ? this->annealing.path->single_state(rng, annealed.parameters, names, start, end, current.tuning)
      : this->annealing.path->single_state(rng, annealed.parameters, names, start, end, current.tuning, &current, estimated, &end_particle, redrawn);
    if (std::isnan(log_ratio) || (log_ratio == -arma::datum::inf))
      return -arma::datum::inf;
    // (the outputs carried over from the current particle's: the state changed)
    if ((annealed.factor_variables != NULL) && (current.factor_variables != NULL))
      annealed.factor_variables->redo_carry_over(current.factor_variables.get(), annealed.parameters, this->annealing.state_index.get());
    // (C4) the new state's estimates: the path's last point's
    for (size_t f : estimated)
      replay_factor(annealed, end_particle, f, "annealed(…, bridges = K)");
  }
  // (cached transforms and gradients belong to the old state: made again for
  // the new one, as a new particle's are)
  annealed.current_proposal_store.clear();
  annealed.simulate_proposal_variables(annealed.proposals_to_transform_for_pointer, annealed.proposals_to_find_gradient_for_pointer);
  // the move's factors at the new state (with no bridges, the whole ratio);
  // after a path, which changed the latent variables too, every factor (the
  // particle's cached values, read by the next moves)
  if (use_path && (this->annealing.state_index != NULL))
  {
    const double all = annealed.evaluate_likelihoods(this->annealing.state_index.get());
    if ((all == -arma::datum::inf) || std::isnan(all))
      return -arma::datum::inf;
  }
  const double now = use_path ? annealed.get_cached_likelihoods(index) : annealed.evaluate_likelihoods(index);
  if ((now == -arma::datum::inf) || std::isnan(now))
    return -arma::datum::inf;
  if (!use_path)
    log_ratio = leaves_zero_target(now, cached) ? arma::datum::inf : now - cached;
  if (!redrawn.empty() && !use_path)
    annealed_variables->set_redraw(std::vector<size_t>(), std::vector<std::string>(), ""); // (the chain's particle: not redrawn by other moves)
  proposed = std::move(annealed);
  return log_ratio;
}

}
