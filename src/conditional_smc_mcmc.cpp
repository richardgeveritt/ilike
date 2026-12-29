#include "coupled_draws.h"
#include "hooks.h"
#include <typeinfo>
#include "conditional_smc_mcmc.h"
#include "complete_data_ssm_factor.h"
#include "particle_filter.h"
#include "smc_output.h"
#include "particle.h"
#include "index.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "exact_likelihood_estimator.h"
#include "latent_candidates.h"

namespace ilike
{

ConditionalSMCMCMC::ConditionalSMCMCMC()
:MetropolisHastingsMCMC()
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                                       const std::string &variable_in, size_t factor_in, size_t particles_in, bool backward_in,
                                       bool ancestor_sampling_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), variable(variable_in), factor(factor_in), particles(particles_in),
 backward(backward_in), ancestor_sampling(ancestor_sampling_in)
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                                       const std::string &variable_in, size_t factor_in, size_t particles_in, bool backward_in,
                                       bool ancestor_sampling_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), variable(variable_in), factor(factor_in), particles(particles_in),
 backward(backward_in), ancestor_sampling(ancestor_sampling_in)
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                                       const LatentCandidates &candidates_in, size_t particles_in, const AnnealedPathKernel &sampler_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), variable(candidates_in.get_variable()), particles(particles_in),
 on_model_variable(true), candidates(candidates_in), sampler(sampler_in)
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                                       const LatentCandidates &candidates_in, size_t particles_in, const AnnealedPathKernel &sampler_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), variable(candidates_in.get_variable()), particles(particles_in),
 on_model_variable(true), candidates(candidates_in), sampler(sampler_in)
{
}

ConditionalSMCMCMC::~ConditionalSMCMCMC()
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(const ConditionalSMCMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void ConditionalSMCMCMC::operator=(const ConditionalSMCMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

void ConditionalSMCMCMC::make_copy(const ConditionalSMCMCMC &another)
{
  this->variable = another.variable;
  this->factor = another.factor;
  this->particles = another.particles;
  this->backward = another.backward;
  this->ancestor_sampling = another.ancestor_sampling;
  this->resampling_scheme = another.resampling_scheme;
  this->resampling_scheme_given = another.resampling_scheme_given;
  if (another.filter != NULL)
    this->filter.reset(static_cast<ParticleFilter*>(another.filter->smc_duplicate()));
  else
    this->filter.reset();
  this->on_model_variable = another.on_model_variable;
  this->candidates = another.candidates;
  this->sampler = another.sampler;
  this->subspace = another.subspace;
}

Kernel* ConditionalSMCMCMC::duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

MCMC* ConditionalSMCMCMC::mcmc_duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

MetropolisHastingsMCMC* ConditionalSMCMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

const CompleteDataSSMFactor* ConditionalSMCMCMC::find_factor(const Particle &particle) const
{
  const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
  const ExactLikelihoodEstimator* exact = (output != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(output->get_likelihood_estimator()) : NULL;
  const CompleteDataSSMFactor* found = NULL;
  if (exact != NULL)
    for (size_t i = 0; (i < exact->number_of_likelihood_factors()) && (found == NULL); ++i)
      found = dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i));
  if (found == NULL)
    ilike::stop("conditional_smc: factor " + std::to_string(this->factor + 1) + " is not ssm(inner, path = …).");
  return found;
}

// (the reference is cleared however the run ends)
namespace
{
struct ReferenceGuard
{
  SMC* filter;
  ~ReferenceGuard() { filter->clear_reference(); }
};
// (C366) a scheme given to the move, on the factor's own SMC for its
// conditional run only
struct SchemeGuard
{
  SMC* filter;
  ResamplingScheme scheme;
  bool given;
  ~SchemeGuard() { filter->set_resampling_scheme(scheme, given); }
};
}

Particle ConditionalSMCMCMC::move(RandomNumberGenerator &rng,
                                  const Particle &particle) const
{
  if (this->on_model_variable)
    return this->move_on_model_variable(rng, particle);
  {
    const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
    const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
    if (dynamic_cast<const SMCOutput*>(output) != NULL)
      return this->move_on_estimated_factor(rng, particle);
  }
  const CompleteDataSSMFactor* ssm = this->find_factor(particle);
  const std::string who = "conditional_smc(" + ssm->label() + ", …)";
  if (this->filter == NULL)
  {
    this->filter.reset(static_cast<ParticleFilter*>(ssm->get_filter()->smc_duplicate()));
    this->filter->check_conditional_run(who);
    this->filter->set_number_of_particles(this->particles);
    this->filter->set_compact_stored_output(false);
    this->filter->set_lag(this->filter->number_of_times() + 1);
    if ((this->backward || this->ancestor_sampling) && !this->filter->has_backward_density())
      ilike::stop(who + ": path = backward and path = ancestor_sampling need the density of the transition model "
                 "(evaluate_log_transition_model, or a built-in transition); path = ancestral does not.");
    this->filter->set_ancestor_sampling(this->ancestor_sampling);
    if (this->resampling_scheme_given)
      this->filter->set_resampling_scheme(this->resampling_scheme);
  }
  // (unbiased MCMC, UM-8.6) a coupled step: the filter's draws recorded or
  // coupled (multinomial ancestors each coupled maximally; UM-20 the other
  // schemes' with common uniforms and a common order)
  if (this->coupled_draws != NULL)
    this->filter->set_coupled_draws(this->coupled_draws);
  else
    this->filter->set_coupled_draws(NULL);
  // ((B3) the path: one variable per state variable of the inner file)
  this->filter->set_reference(ssm->states_of(particle.parameters));
  ReferenceGuard guard{this->filter.get()};
  const Parameters conditioned = ssm->conditioned_on(particle.parameters);
  std::unique_ptr<SMCOutput> run(this->filter->run(conditioned));
  if (run->number_of_stored_generations() != this->filter->number_of_times())
    ilike::stop(who + ": the filter's run kept " + std::to_string(run->number_of_stored_generations()) + " generations, not " +
               std::to_string(this->filter->number_of_times()) + ".");
  Parameters drawn;
  this->filter->set_coupled_draws(NULL);
  ssm->write_path(*run, run->select_path(rng, this->backward, conditioned, this->coupled_draws), drawn, who);
  bool same = true;
  for (const std::string &v : ssm->get_path_variables())
  {
    const arma::mat &path = static_cast<const Parameters&>(drawn)[v];
    const arma::mat &current = static_cast<const Parameters&>(particle.parameters)[v];
    if ((path.n_rows != current.n_rows) || (path.n_cols != current.n_cols))
      ilike::stop(who + ": the filter's state " + v + " has " + std::to_string(path.n_cols) + " elements, while " + v +
                 " has " + std::to_string(current.n_cols) + " columns.");
    same = same && arma::approx_equal(path, current, "absdiff", 0.0);
  }
  if (same)
  {
    Particle unchanged = particle;
    unchanged.set_acceptance(this->proposal.get(), false);
    return unchanged;
  }
  Particle moved = particle;
  for (const std::string &v : ssm->get_path_variables())
    moved.parameters.overwrite_variable(v, static_cast<const Parameters&>(drawn)[v]);
  moved.evaluate_likelihoods(this->index.get());
  LatentCandidates::remake_stores(moved);
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

// (CS5) the PMCMC update on a factor whose current run is kept:
// pf(…, path = x), or (CS2b-2) integrate x with smc(…, keep = true), whose
// run is an SMC sampler's (its final points are x's values)
Particle ConditionalSMCMCMC::move_on_estimated_factor(RandomNumberGenerator &rng, const Particle &particle) const
{
  const std::string who = "conditional_smc(" + LatentCandidates::listed(this->variable) + ", …)";
  // ((B3) pf(…, path = [x, v]): the path's state variables, drawn together)
  const std::vector<std::string> names = LatentCandidates::split_names(this->variable);
  if (this->ancestor_sampling)
    ilike::stop(who + ": path = ancestor_sampling is not available on pf(…, path = " + LatentCandidates::listed(this->variable) + "), whose run the move "
               "makes the factor's current one (ancestor sampling is a partially collapsed step; its order with the PMMH moves "
               "is not settled). Use path = ancestral or path = backward.");
  Particle moved = particle;
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(moved.factor_variables.get());
  SMCOutput* current = dynamic_cast<SMCOutput*>(factor_variables->get_output(this->factor));
  SMC* filter = dynamic_cast<SMC*>(current->get_likelihood_estimator());
  ParticleFilter* particle_filter = dynamic_cast<ParticleFilter*>(filter);
  if (filter == NULL)
    ilike::stop(who + ": factor " + std::to_string(this->factor + 1) + " has no run of an SMC algorithm to condition on.");
  // (dev/algorithms/active-subspaces.md AS6) as for sample_path
  if (filter->follows_caller())
    ilike::stop(who + ": factor " + std::to_string(this->factor + 1) + " follows the outer annealing (anneal = inside), and a "
               "conditional run of it is not available.");
  filter->check_conditional_run(who);
  const std::string kind = (particle_filter != NULL) ? "pf(…, path = " + LatentCandidates::listed(this->variable) + ")"
                                                     : "integrate " + this->variable + " with smc(…)";
  if ((this->particles != 0) && (this->particles != filter->get_number_of_particles()))
    ilike::stop(who + ": on " + kind + " the conditional run is the factor's, with " +
               std::to_string(filter->get_number_of_particles()) + " particles (leave particles out, or give that number).");
  if (this->backward && (particle_filter == NULL))
    ilike::stop(who + ": path = backward is for a particle filter (an SMC sampler's moves have no density, and only its final "
               "points matter): use path = ancestral.");
  if (this->backward && !filter->has_backward_density())
    ilike::stop(who + ": path = backward needs the density of the transition model (evaluate_log_transition_model, or a "
               "built-in transition); path = ancestral does not.");
  // (a filter's generations are its times; a sampler's, as many as its run
  // made, all kept: the conditional run, through the same fixed sequence,
  // makes as many)
  const size_t T = (particle_filter != NULL) ? particle_filter->number_of_times() : current->number_of_stored_generations();
  if ((T == 0) || (current->number_of_stored_generations() != T))
    ilike::stop(who + ": the factor's run kept " + std::to_string(current->number_of_stored_generations()) + " generations, not " +
               std::to_string(T) + ".");
  // k given the current run (the reference: a path of that run), by its ancestors
  Parameters visible_storage;
  const Parameters &conditioned = filter->visible(moved.parameters, visible_storage);
  std::vector<size_t> reference_indices = current->select_path(rng, false, conditioned, this->coupled_reference_draws);
  std::vector<Parameters> reference(T);
  for (size_t t = 0; t < T; ++t)
  {
    Parameters point = current->stored_point(t, reference_indices[t]);
    for (const std::string &v : names)
    {
      const arma::mat* state = static_cast<const Parameters&>(point).find_vector(v);
      if (state == NULL)
        ilike::stop(who + ": the inner algorithm's points have no variable " + v + " (a path takes the names of the inner states).");
      reference[t][v] = *state;
    }
  }
  // the factor's filter run conditionally at the current parameters
  filter->set_reference(reference);
  std::unique_ptr<SMCOutput> run;
  {
    ReferenceGuard guard{filter};
    SchemeGuard scheme_guard{filter, filter->get_resampling_scheme(), filter->is_resampling_scheme_given()};
    if (this->resampling_scheme_given)
      filter->set_resampling_scheme(this->resampling_scheme);
    // (UM-17) in a coupled step, the conditional run's resampling coupled
    struct ClearCoupled { SMC* smc; ~ClearCoupled() { smc->set_coupled_draws(NULL); } } clear_coupled{filter};
    filter->set_coupled_draws(this->coupled_draws);
    run.reset(filter->run(conditioned));
  }
  run->write_to_file_flag = false;
  if (run->number_of_stored_generations() != T)
    ilike::stop(who + ": the conditional run kept " + std::to_string(run->number_of_stored_generations()) + " generations, not " +
               std::to_string(T) + ".");
  // the new value: a filter's path (one row per time), or a sampler's final point
  std::vector<size_t> chosen = run->select_path(rng, this->backward, conditioned, this->coupled_draws);
  std::vector<arma::mat> paths;
  Parameters point;
  if (particle_filter == NULL)
    point = run->stored_point(T - 1, chosen[T - 1]);
  for (const std::string &v : names)
  {
    arma::mat path;
    if (particle_filter != NULL)
      path = run->path_matrix(chosen, v, who);
    else
    {
      const arma::mat* found = static_cast<const Parameters&>(point).find_vector(v);
      if (found == NULL)
        ilike::stop(who + ": the inner algorithm's points have no variable " + v + ".");
      path = *found;
    }
    const arma::mat* x = static_cast<const Parameters&>(moved.parameters).find_vector(v);
    if ((x == NULL) || (x->n_rows != path.n_rows) || (x->n_cols != path.n_cols))
      ilike::stop(who + ": " + v + " needs an initial value of " + std::to_string(path.n_rows) + " x " +
                 std::to_string(path.n_cols) + " (initial_values)" + ((particle_filter != NULL) ? ", one row per time." : "."));
    paths.push_back(path);
  }
  // the run is now the factor's current one (and its estimate the current estimate)
  factor_variables->put_back_output(this->factor, std::unique_ptr<LikelihoodEstimatorOutput>(run.release()));
  for (size_t j = 0; j < names.size(); ++j)
    moved.parameters.overwrite_variable(names[j], paths[j]);
  if ((this->index != NULL) && (this->index->begin() != this->index->end()))
    moved.evaluate_likelihoods(this->index.get());
  LatentCandidates::remake_stores(moved);
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

// (CS2b-4) the Gibbs update of the extended target of the conditional
// sampler (Del Moral, Doucet & Jasra 2006; properties 3-5 of lecture 9 with
// the last generation's point in place of the path): the reference given u
// (made backwards: for reversible kernels the backward kernels are the
// kernels), the other particles given the reference (the conditional run),
// and the index given the run (the final weights)
Particle ConditionalSMCMCMC::move_on_model_variable(RandomNumberGenerator &rng, const Particle &particle) const
{
  const std::string who = "conditional_smc(" + this->variable + ", …)";
  // (dev/algorithms/conditional-smc.md C2) factors reading u that are
  // estimates: each point of the sampler carries its own estimate (the same
  // random numbers), from the chain's into the reference and from the chosen
  // point back into the chain, drawn again from their seeds
  const std::vector<size_t> estimated = this->candidates.estimated_factors(particle);
  if (!this->sampler.path)
    ilike::stop(who + ": the move's sampler was not built.");
  const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(this->variable);
  if (current == NULL)
    ilike::stop(who + ": " + this->variable + " has no value (initial_values).");
  // the first generation: the current u (replaced by the reference's first
  // point) and N - 1 draws from u's statements given theta; (AS13 step 3) on
  // a subspace, N - 1 draws of theta's active part given its inactive part,
  // the first target being theta's prior on that line
  std::vector<arma::mat> starts;
  if (this->subspace)
  {
    if ((current->n_rows != this->subspace->theta_rows()) || (current->n_cols != this->subspace->theta_cols()))
      ilike::stop(who + ": " + this->variable + " does not have the shape of subspace " + this->subspace->get_name() + "'s variable.");
    starts.push_back(*current);
    const arma::colvec x = arma::vectorise(*current);
    for (size_t n = 1; n < this->particles; ++n)
      starts.push_back(arma::reshape(arma::mat(this->subspace->active_conditional_draw(rng, x)), current->n_rows, current->n_cols));
  }
  else
    starts = this->candidates.draw(rng, particle.parameters, *current);
  if (starts.size() != this->particles)
    ilike::stop(who + ": " + std::to_string(starts.size()) + " starting points for " + std::to_string(this->particles) + " particles.");
  Particle chosen_particle;
  arma::mat chosen = estimated.empty()
    ? this->sampler.path->conditional_state(rng, particle.parameters, this->variable, starts, particle.tuning,
                                            NULL, std::vector<size_t>(), NULL, this->coupled_draws)
    : this->sampler.path->conditional_state(rng, particle.parameters, this->variable, starts, particle.tuning,
                                            &particle, estimated, &chosen_particle, this->coupled_draws);
  if ((chosen.n_rows != current->n_rows) || (chosen.n_cols != current->n_cols))
    ilike::stop(who + ": the sampler's point of " + this->variable + " has another size than " + this->variable + ".");
  if (arma::approx_equal(chosen, *current, "absdiff", 0.0))
  {
    Particle same = particle;
    same.set_acceptance(this->proposal.get(), false);
    return same;
  }
  Particle moved = particle;
  if (estimated.empty())
    this->candidates.install_whole(moved, chosen);
  else
    this->candidates.install_whole_with_estimates(moved, chosen, chosen_particle, estimated);
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

void ConditionalSMCMCMC::move_in_place(RandomNumberGenerator &rng,
                                       Particle &particle) const
{
  particle = this->move(rng, particle);
}

void ConditionalSMCMCMC::move_in_place(RandomNumberGenerator &rng,
                                       Particle &particle,
                                       Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void ConditionalSMCMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                                Particle &particle,
                                                Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle ConditionalSMCMCMC::subsample_move(RandomNumberGenerator &rng,
                                            const Particle &particle) const
{
  ilike::stop("conditional_smc with subsampling is not available.");
}

}

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.6)

bool ConditionalSMCMCMC::can_couple(std::string &why) const
{
  if (typeid(*this) != typeid(ConditionalSMCMCMC))
    return MCMC::can_couple(why);
  if (this->adapts())
  {
    why = "the move adapts as the chain runs; the kernel of a coupled pair must stay the same";
    return false;
  }
  return true;
}

void ConditionalSMCMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                               Particle &x,
                                               Particle &y,
                                               Particle &scratch_x,
                                               Particle &scratch_y) const
{
  // the filter's random numbers from the same fresh seeds in both runs (the
  // particles propagated with common random numbers), the move's own from one
  // fresh stream. (UM-17) On a path of ssm(…) the filter is the move's copy of
  // the factor's: its generator and seed counter set here. On a kept run
  // (pf(…, path = x)) it is the factor's own, whose sources EstimateStreams
  // sets with those of any other estimated factor; on a model variable the
  // conditional sampler draws from the move's stream.
  RandomNumberGenerator* filter_rng = NULL;
  size_t* filter_seed = NULL;
  if (!this->on_model_variable)
  {
    const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(x.factor_variables.get());
    const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
    if (dynamic_cast<const SMCOutput*>(output) == NULL)
    {
      const CompleteDataSSMFactor* ssm = this->find_factor(x);
      filter_rng = ssm->get_filter()->get_rng_pointer();
      filter_seed = ssm->get_filter()->get_seed_pointer();
    }
  }
  const size_t generator_seed = size_t(rng()), counter = size_t(rng()), move_seed = size_t(rng());
  auto set_sources = [&](size_t a, size_t b) {
    if (filter_rng != NULL)
      filter_rng->seed(a);
    if (filter_seed != NULL)
      *filter_seed = b;
  };
  CoupledCategoricalDraws draws, reference_draws;
  draws.generator.seed(size_t(rng()));
  reference_draws.generator.seed(size_t(rng()));
  EstimateStreams estimates(x);
  estimates.fresh(rng);
  struct Clear
  {
    const ConditionalSMCMCMC* move;
    ~Clear() { move->coupled_draws = NULL; move->coupled_reference_draws = NULL; }
  } clear{this};
  this->coupled_draws = &draws;
  this->coupled_reference_draws = &reference_draws;
  set_sources(generator_seed, counter);
  RandomNumberGenerator stream_x;
  stream_x.seed(move_seed);
  Particle moved_x = this->move(stream_x, x);
  draws.following = true;
  reference_draws.following = true;
  set_sources(generator_seed, counter);
  estimates.repeat();
  RandomNumberGenerator stream_y;
  stream_y.seed(move_seed);
  Particle moved_y = this->move(stream_y, y);
  set_sources(size_t(rng()), size_t(rng()));
  estimates.fresh(rng);
  x = std::move(moved_x);
  y = std::move(moved_y);
}

}

namespace ilike
{

// (UM-8.6) at the start of a coupled pair, before any move: the refusals that
// depend on what the move runs on (since UM-20 every resampling scheme is
// coupled, so none is about the scheme). (Made here, not only in a coupled step, so that the
// refusal does not depend on whether a run reaches one: a pair can meet
// without any.)
void ConditionalSMCMCMC::check_coupled_start(const Particle &x) const
{
  // (UM-17) on a model variable: any resampling scheme (UM-20)
  if (this->on_model_variable)
    return;
  const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(x.factor_variables.get());
  const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
  // (UM-17) on a kept run: a particle filter's (pf(…, path = x)) or (UM-18)
  // an SMC sampler's (integrate u with smc(…, keep = true)), whose random
  // numbers, its inner moves' included, all come from the factor's generator
  // and seed counter (the estimate sources the coupled step sets in common),
  // (any resampling scheme since UM-20)
  if (const SMCOutput* kept = dynamic_cast<const SMCOutput*>(output))
  {
    const SMC* run = dynamic_cast<const SMC*>(kept->get_likelihood_estimator());
    const std::string who = "conditional_smc(" + LatentCandidates::listed(this->variable) + ", ...)";
    if (run == NULL)
      ilike::stop("unbiased MCMC: " + who + ": the kept run is not an SMC algorithm's.");
    return;
  }
  // (on a path of ssm(…): any resampling scheme since UM-20; ancestor
  // sampling's own need for multinomial is the filter's refusal)
  this->find_factor(x);
}

}

