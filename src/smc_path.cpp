#include <algorithm>
#include "hooks.h"
#include "smc_path.h"
#include "smc_mcmc_move.h"
#include "smc_output.h"
#include "factors.h"
#include "index.h"
#include "mcmc.h"
#include "particle.h"
#include "move_output.h"
#include "independent_proposal_kernel.h"

namespace ilike
{

SMCPath::SMCPath()
{
}

SMCPath::SMCPath(SMCMCMCMove* smc_in,
                 Factors* draw_factors_in,
                 Index* draw_index_in,
                 MCMC* draw_mcmc_in,
                 const std::vector<std::string> &variables_in,
                 const std::vector<std::string> &normaliser_in)
  : smc(smc_in), draw_factors(draw_factors_in), draw_index(draw_index_in), draw_mcmc(draw_mcmc_in),
    variables(variables_in), normaliser(normaliser_in)
{
  if (this->smc != NULL)
  {
    this->smc->set_path_run(true);
    this->pool_idle.push_back(this->smc.get());
  }
}

SMCPath::~SMCPath()
{
}

SMCPath::SMCPath(const SMCPath &another)
{
  // (the original only: a copy's pool starts with it)
  if (another.smc != NULL)
  {
    this->smc.reset(static_cast<SMCMCMCMove*>(another.smc->smc_duplicate()));
    this->pool_idle.push_back(this->smc.get());
  }
  if (another.draw_factors != NULL)
    this->draw_factors.reset(another.draw_factors->duplicate());
  if (another.draw_index != NULL)
    this->draw_index.reset(another.draw_index->duplicate());
  if (another.draw_mcmc != NULL)
    this->draw_mcmc.reset(another.draw_mcmc->mcmc_duplicate());
  if (another.base != NULL)
    this->base.reset(another.base->independent_proposal_kernel_duplicate());
  this->variables = another.variables;
  this->normaliser = another.normaliser;
  this->kept = another.kept;
  this->geometric = another.geometric;
  this->held_variables = another.held_variables;
}

void SMCPath::set_base(IndependentProposalKernel* base_in)
{
  this->base.reset(base_in);
}

Parameters SMCPath::draw_base(RandomNumberGenerator &rng, const Parameters &given) const
{
  if (this->base == NULL)
    ilike::stop("unnormalised(…) { … }: the base measure's simulator was not built.");
  Parameters drawn = this->base->independent_simulate(rng, given);
  Parameters output;
  for (const std::string &v : this->variables)
    output[v] = drawn[v];
  return output;
}

SMCMCMCMove* SMCPath::acquire() const
{
  std::unique_lock<std::mutex> lock(this->pool_mutex);
  if (!this->pool_idle.empty())
  {
    SMCMCMCMove* idle = this->pool_idle.back();
    this->pool_idle.pop_back();
    return idle;
  }
  // every copy is in use: wait for one, and copy it for this run (the pool
  // grows by one, so a thread waits only while the pool is growing)
  this->pool_freed.wait(lock, [this] { return !this->pool_idle.empty(); });
  SMCMCMCMove* idle = this->pool_idle.back();
  this->pool_idle.pop_back();
  lock.unlock();
  SMCMCMCMove* copy = static_cast<SMCMCMCMove*>(idle->smc_duplicate());
  lock.lock();
  this->pool_copies.emplace_back(copy);
  this->pool_idle.push_back(idle);
  lock.unlock();
  this->pool_freed.notify_one();
  return copy;
}

void SMCPath::release(SMCMCMCMove* smc_in) const
{
  {
    std::lock_guard<std::mutex> lock(this->pool_mutex);
    this->pool_idle.push_back(smc_in);
  }
  this->pool_freed.notify_one();
}

void SMCPath::link_kernel(const std::vector<const MCMC*> &moves)
{
  std::lock_guard<std::mutex> lock(this->pool_mutex);
  if (this->smc != NULL)
    this->smc->link_kernel(moves);
  for (auto &copy : this->pool_copies)
    copy->link_kernel(moves);
}

double SMCPath::log_evidence(RandomNumberGenerator &rng, const Parameters &at) const
{
  if (this->smc == NULL)
    ilike::stop("normalise = …: this distribution's inner SMC was not built.");
  Lease lease(this);
  RandomNumberGenerator local_rng(rng);
  size_t local_seed = size_t(rng());
  local_rng.seed(local_seed);
  lease.smc->redirect_random_numbers(&local_rng, &local_seed);
  Parameters conditioned;
  for (const std::string &name : this->normaliser)
    conditioned[name] = at[name];
  std::unique_ptr<SMCOutput> output(lease.smc->run(conditioned));
  return output->log_likelihood;
}

AnnealedPath* SMCPath::duplicate() const
{
  return new SMCPath(*this);
}

double SMCPath::single(RandomNumberGenerator &rng, Parameters &state,
                       const Parameters &start, const Parameters &end) const
{
  std::vector<Parameters> states(1, state);
  double log_ratio = this->population(rng, states, start, end);
  for (const std::string &v : this->variables)
    state[v] = states[0][v];
  return log_ratio;
}

// the path's run from the given points, with the parameters `names` moved
// from their values in start to those in end; the points are made the last
// generation's
double SMCPath::run_from(RandomNumberGenerator &rng, std::vector<Parameters> &points,
                         const std::vector<std::string> &names,
                         const Parameters &start, const Parameters &end,
                         const ParticleTuning* tuning,
                         const Particle* chain, const std::vector<size_t> &estimated, Particle* end_particle,
                         const std::vector<size_t> &redrawn, const Particle* jump_templates) const
{
  if (this->smc == NULL)
    ilike::stop("engine = smc(…): this distribution's inner SMC was not built.");
  Lease lease(this);
  SMCMCMCMove* run_smc = lease.smc;
  run_smc->set_caller_tuning(tuning);
  // the run's random numbers: a stream of its own, seeded from rng (the SMC
  // seeds its generators from its seed counter)
  RandomNumberGenerator local_rng(rng);
  size_t local_seed = size_t(rng());
  local_rng.seed(local_seed);
  run_smc->redirect_random_numbers(&local_rng, &local_seed);

  Parameters a, b;
  for (const std::string &name : names)
  {
    a[name] = start[name];
    b[name] = end[name];
  }
  run_smc->set_path(names, a, b, this->geometric);
  run_smc->set_initial_particles(points, true);
  // (C4) the first point with the chain's estimates
  run_smc->set_initial_estimates(chain, estimated);
  // (C368, case B) the estimates reading the path's variables drawn again
  // from their own seeds at each bridge (common random numbers)
  run_smc->set_redraw(redrawn, names);
  // (C373) annealed reversible jump: the mapped-back factor's estimates
  // drawn again from the smaller model's particle's seeds
  std::unique_ptr<SMCOutput> output;
  try
  {
    if (jump_templates != NULL)
      run_smc->give_jump_templates(jump_templates, "rj(…, bridges = K)");
    // (the run given parameters resets the sequencer to the schedule's start)
    output.reset(run_smc->run(Parameters()));
  }
  catch (...)
  {
    run_smc->set_initial_estimates(NULL, std::vector<size_t>());
    run_smc->set_redraw(std::vector<size_t>(), std::vector<std::string>());
    if (jump_templates != NULL)
      run_smc->give_jump_templates(NULL, "");
    throw;
  }
  run_smc->set_initial_estimates(NULL, std::vector<size_t>());
  run_smc->set_redraw(std::vector<size_t>(), std::vector<std::string>());
  if (jump_templates != NULL)
    run_smc->give_jump_templates(NULL, "");
  double log_ratio = output->log_likelihood;
  run_smc->set_caller_tuning(NULL);
  // the states at the end of the path (the last generation's points; (W3)
  // kept flat after waste-free moves on flat generations)
  Particles &last = output->back();
  for (size_t i = 0; (i < points.size()) && (i < last.size()); ++i)
  {
    const Parameters final_parameters = run_smc->point_of(last, i);
    for (auto v = points[i].vector_begin(); v != points[i].vector_end(); ++v)
      v->second.first = std::make_shared<arma::mat>(final_parameters[v->first]);
  }
  // (C4) the last point with its own estimates
  if (end_particle != NULL)
  {
    if (last.is_flat() || (last.size() == 0))
      ilike::stop("annealed: the path's last generation was kept flat, without its point's estimates.");
    *end_particle = last[0]->back();
  }
  return log_ratio;
}

double SMCPath::population(RandomNumberGenerator &rng, std::vector<Parameters> &states,
                           const Parameters &start, const Parameters &end,
                           double threshold) const
{
  std::vector<Parameters> points;
  points.reserve(states.size());
  for (const Parameters &state : states)
  {
    Parameters point;
    for (const std::string &v : this->variables)
      point[v] = state[v];
    points.push_back(point);
  }
  double log_ratio = this->run_from(rng, points, this->normaliser, start, end);
  for (size_t i = 0; i < states.size(); ++i)
    for (const std::string &v : this->variables)
      states[i][v] = points[i][v];
  return log_ratio;
}

double SMCPath::single_state(RandomNumberGenerator &rng, Parameters &state,
                             const std::vector<std::string> &names,
                             const Parameters &start, const Parameters &end,
                             const ParticleTuning* tuning,
                             const Particle* chain, const std::vector<size_t> &estimated, Particle* end_particle,
                             const std::vector<size_t> &redrawn, const Particle* jump_templates) const
{
  // the state's variables other than the path's (and the fixed ones, which
  // the SMC's own parameters supply)
  Parameters point;
  for (auto v = state.vector_begin(); v != state.vector_end(); ++v)
    if (!v->second.second && (std::find(names.begin(), names.end(), v->first) == names.end()))
      point[v->first] = *v->second.first;
  // (C3410) and those of the sequence outside, which the SMC's own do not have
  for (const std::string &name : this->held_variables)
    if (const arma::mat* value = static_cast<const Parameters&>(state).find_vector(name))
      point[name] = *value;
  std::vector<Parameters> points(1, point);
  double log_ratio = this->run_from(rng, points, names, start, end, tuning, chain, estimated, end_particle, redrawn, jump_templates);
  for (auto v = points[0].vector_begin(); v != points[0].vector_end(); ++v)
    if (std::find(this->held_variables.begin(), this->held_variables.end(), v->first) == this->held_variables.end())
      state.overwrite_variable(v->first, *v->second.first);
  for (const std::string &name : names)
    state.overwrite_variable(name, end[name]);
  return log_ratio;
}

arma::mat SMCPath::conditional_state(RandomNumberGenerator &rng, const Parameters &state, const std::string &variable,
                                     const std::vector<arma::mat> &starts, const ParticleTuning* tuning,
                                     const Particle* chain, const std::vector<size_t> &estimated, Particle* chosen_particle,
                                     CoupledCategoricalDraws* coupled) const
{
  if (this->smc == NULL)
    ilike::stop("conditional_smc(" + variable + ", …): the move's sampler was not built.");
  Lease lease(this);
  SMCMCMCMove* run_smc = lease.smc;
  run_smc->set_caller_tuning(tuning);
  // (the run's random numbers: a stream of its own, as run_from's)
  RandomNumberGenerator local_rng(rng);
  size_t local_seed = size_t(rng());
  local_rng.seed(local_seed);
  run_smc->redirect_random_numbers(&local_rng, &local_seed);
  // the first generation: the state's variables, u set to each start, but not
  // (CS2b-4b) the sequence's parameter, which the sequencer sets at each
  // target. (A2) The fixed ones are copied too: inside an annealed move's
  // bridge the path holds its parameters (theta at the bridge's value) fixed,
  // and the SMC's own parameters do not have them; where they do (the model's
  // fixed values), the SMC's own are merged over these, with the same values
  const std::string &sequenced = run_smc->schedule_variable();
  const arma::mat* chain_value = state.find_vector(sequenced);
  if (chain_value != NULL)
  {
    // (the last target must be u's full conditional in the model: the
    // sequence ends at the chain's own value of its parameter)
    const double last = run_smc->final_schedule_point();
    if ((chain_value->n_elem != 1) || ((*chain_value)(0) != last))
    {
      run_smc->set_caller_tuning(NULL);
      ilike::stop("conditional_smc(" + variable + ", …, sequence = parameter(" + sequenced + ", …)): the sequence ends at " +
                 std::to_string(last) + ", but the chain's value of " + sequenced + " is not that: the last target must be " +
                 variable + "'s full conditional in the model, so give " + sequenced + " that value (initial_values).");
    }
  }
  Parameters point;
  for (auto v = state.vector_begin(); v != state.vector_end(); ++v)
    if (v->first != sequenced)
      point[v->first] = *v->second.first;
  std::vector<Parameters> points;
  points.reserve(starts.size());
  for (const arma::mat &start : starts)
  {
    Parameters p = point.deep_copy();
    p[variable] = start;
    points.push_back(std::move(p));
  }
  // (UM-17) the coupled draws on the leased run only for this run
  struct ClearCoupled { SMCMCMCMove* smc; ~ClearCoupled() { smc->set_coupled_draws(NULL); } } clear_coupled{run_smc};
  run_smc->set_coupled_draws(coupled);
  arma::mat chosen = run_smc->run_conditionally_from(points, variable, chain, estimated, chosen_particle);
  run_smc->set_caller_tuning(NULL);
  return chosen;
}

void SMCPath::draw(RandomNumberGenerator &rng, Parameters &state, const Parameters &at, size_t sweeps) const
{
  if (this->draw_mcmc == NULL)
    ilike::stop("simulate = sweeps(m): this distribution's MCMC kernel was not built.");
  Parameters point;
  for (const std::string &v : this->variables)
    point[v] = state[v];
  for (const std::string &name : this->normaliser)
    point[name] = at[name];
  this->draw_factors->setup(point);
  Particle particle(point, this->draw_factors.get(), NULL, NULL);
  particle.evaluate_likelihoods(this->draw_index.get());
  for (size_t k = 0; k < sweeps; ++k)
    this->draw_mcmc->move_in_place(rng, particle);
  for (const std::string &v : this->variables)
    state[v] = particle.parameters[v];
}


void SMCPath::set_resampling_scheme(ResamplingScheme scheme)
{
  std::lock_guard<std::mutex> lock(this->pool_mutex);
  if (this->smc != NULL)
    this->smc->set_resampling_scheme(scheme);
  for (auto &copy : this->pool_copies)
    copy->set_resampling_scheme(scheme);
}

}
