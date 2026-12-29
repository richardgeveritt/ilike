#include "coupled_draws.h"
#include "hooks.h"
#include "latent_candidates.h"
#include <algorithm>
#include <numeric>
#include <unordered_map>
#include <sstream>
#include "smc_output.h"
#include "particle_filter.h"

#include "factor_variables.h"
#include "utils.h"
#include "pareto_smoothing.h"
#include "smc.h"
#include "importance_sampler.h"
#include "smc_mcmc_move.h"
#include "smc_marginal.h"
#include "smc_generic.h"
#include "filesystem.h"
#include "move_output.h"
#include "ilike_hdf5_utils.h"

namespace ilike
{
SMCOutput::SMCOutput()
:LikelihoodEstimatorOutput()
{
  this->estimator = NULL;
  this->smc_iteration = 0;
  this->iteration_written_to_file = -1;
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

SMCOutput::~SMCOutput()
{
  
}

SMCOutput::SMCOutput(SMC* estimator_in,
                     size_t lag_in,
                     size_t lag_proposed_in,
                     const std::string &results_name_in)
:LikelihoodEstimatorOutput()
{
  this->log_likelihood_pre_last_step = 0.0;
  if (lag_in<2)
  {
    this->lag = 2;
  }
  else
  {
    this->lag = lag_in;
  }
  this->output_lag = lag_in;
  this->lag_proposed = lag_proposed_in;
  this->estimator = estimator_in;
  this->results_name = results_name_in;
  this->smc_iteration = 0;
  this->iteration_written_to_file = -1;
  this->start_time = std::chrono::high_resolution_clock::now();
}

//Copy constructor for the SMCOutput class.
SMCOutput::SMCOutput(const SMCOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void SMCOutput::operator=(const SMCOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->all_particles.clear();
  this->all_proposed.clear();
  
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* SMCOutput::duplicate() const
{
  return( new SMCOutput(*this));
}

SMCOutput* SMCOutput::smc_duplicate() const
{
  return( new SMCOutput(*this));
}

// (dev/bugs.md, 2026-11-29) a particle's previous_self points to its
// ancestor in the previous generation, and a copied particle keeps the
// pointer: in a copied output it would point into the source output's
// generation, which may be destroyed, or its particles recycled as spares,
// before the copy weights its last generation by the transition density (a
// filter whose proposal is not the transition: HMMFactorVariables reads
// previous_self). Each copied particle that points into the source's previous
// generation is pointed into the copy's, at the same position (the ancestor's
// position first, from the generation's ancestor_variables; otherwise found)
static void relink_previous_selves(GenerationStore &copied, const GenerationStore &source)
{
  for (size_t g = 1; (g < copied.size()) && (g < source.size()); ++g)
  {
    const Particles &source_before = source[g - 1];
    Particles &copied_before = copied[g - 1];
    size_t n_before = source_before.particles.size();
    if ((n_before == 0) || (copied_before.particles.size() != n_before) || copied[g].particles.empty())
      continue;
    std::unordered_map<const Particle*, size_t> position; // (made only if needed)
    for (size_t i = 0; i < copied[g].particles.size(); ++i)
    {
      if (copied[g].particles[i] == NULL)
        continue;
      Particle &particle = copied[g].particles[i]->back();
      if (particle.previous_self == NULL)
        continue;
      size_t k = n_before;
      if ((i < source_before.ancestor_variables.size()) && (source_before.ancestor_variables[i] < n_before) &&
          (source_before.particles[source_before.ancestor_variables[i]] != NULL) &&
          (&source_before.particles[source_before.ancestor_variables[i]]->back() == particle.previous_self))
        k = source_before.ancestor_variables[i];
      else
      {
        if (position.empty())
          for (size_t j = 0; j < n_before; ++j)
            if (source_before.particles[j] != NULL)
              position[&source_before.particles[j]->back()] = j;
        auto found = position.find(particle.previous_self);
        if (found != position.end())
          k = found->second;
      }
      if ((k < n_before) && (copied_before.particles[k] != NULL))
        particle.previous_self = &copied_before.particles[k]->back();
    }
  }
}

void SMCOutput::make_copy(const SMCOutput &another)
{
  this->pending = another.pending;
  this->drawn_chunk_size = another.drawn_chunk_size;
  this->cached_gradient_points = another.cached_gradient_points;
  this->cached_point_gradients = another.cached_point_gradients;
  this->cn_normals = another.cn_normals;
  this->cn_resampling = another.cn_resampling;
  this->cn_move_pending = another.cn_move_pending;
  this->rqmc_key = another.rqmc_key;
  this->fitted_policy = another.fitted_policy;
  this->mean_sign_found = another.mean_sign_found;
  this->mean_sign_signed = another.mean_sign_signed;
  this->found_mean_sign = another.found_mean_sign;
  this->eves = another.eves;
  this->eves_of = another.eves_of;
  this->generations_added = another.generations_added;
  this->log_eve_factor = another.log_eve_factor;
  this->resamplings = another.resamplings;
  this->eves_lost = another.eves_lost;
  this->relative_variance_found = another.relative_variance_found;
  this->found_relative_variance = another.found_relative_variance;
  this->found_distinct_ancestors = another.found_distinct_ancestors;
  this->caught_up = another.caught_up;
  this->committed_log_likelihood = another.committed_log_likelihood;
  this->followed_steps = another.followed_steps;
  this->latest_generation_weighted = another.latest_generation_weighted;
  this->next_ratio_known = another.next_ratio_known;
  this->next_log_ratio = another.next_log_ratio;
  this->all_particles = another.all_particles;
  relink_previous_selves(this->all_particles, another.all_particles);
  this->all_proposed = another.all_proposed;
  this->lag = another.lag;
  this->output_lag = another.output_lag;
  this->lag_proposed = another.lag_proposed;
  this->estimator = another.estimator;
  this->log_likelihood_pre_last_step = another.log_likelihood_pre_last_step;
  this->results_name = another.results_name;
  this->smc_iteration = another.smc_iteration;
  this->iteration_written_to_file = another.iteration_written_to_file;
  this->start_time = another.start_time;
  this->times = another.times;
  this->llhds = another.llhds;
  this->compact_generations = another.compact_generations;
  this->compacted = another.compacted;
}

void SMCOutput::simulate()
{
  this->estimator->simulate_smc(this);
}

void SMCOutput::evaluate_smcfixed_part()
{
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate_smc(this);
  }
  else
  {
    this->estimator->evaluate_smcfixed_part_smc(this);
  }
}

void SMCOutput::evaluate_smcadaptive_part_given_smcfixed()
{
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate_smcadaptive_part_given_smcfixed_smc(this);
  }
}

void SMCOutput::simulate(const Parameters &given_parameters)
{
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->simulate_smc(this, parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

// (dev/plan.md 3.21) a proposed particle's run, deferred to evaluation when
// the estimator allows it
void SMCOutput::simulate_when_needed(const Parameters &given_parameters)
{
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  // (C2, C4) a new draw to come: not a finished estimate
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  if (this->estimator->crank_nicolson_sd > 0.0)
  {
    // (C307) a new u, unless carry_over_from gives the current one
    this->cn_normals.clear();
    this->cn_resampling.clear();
    this->cn_move_pending = false;
    this->pending = true;
    return;
  }
  if (this->estimator->defers_simulation())
  {
    this->pending = true;
    return;
  }
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->simulate_smc(this, parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

bool SMCOutput::weighted_mean_sign(double &mean_sign) const
{
  if (this->mean_sign_found)
  {
    mean_sign = this->found_mean_sign;
    return this->mean_sign_signed;
  }
  return this->compute_weighted_mean_sign(mean_sign);
}

bool SMCOutput::compute_weighted_mean_sign(double &mean_sign) const
{
  mean_sign = 1.0;
  if (this->all_particles.empty())
    return false;
  const Particles &last = this->all_particles.back();
  if (last.is_flat())
  {
    // (a generation made in chunks: the points' signs kept with it)
    if (last.flat_signs.n_elem == 0)
      return false;
    arma::colvec w = last.unnormalised_log_weights;
    if (w.n_elem != last.flat_signs.n_elem)
      w = last.flat_incremental_log_weights;
    if (w.n_elem != last.flat_signs.n_elem)
      return false;
    w = arma::exp(w - log_sum_exp(w));
    mean_sign = arma::dot(w, last.flat_signs);
    return true;
  }
  if ((last.particles.size() == 0) || !last.particles[0])
    return false;
  // (a run without a results folder keeps no record of its moves, and so no
  // signs in one: they are then read from the particles' current estimates.
  // Without them the evidence was that of the absolute values)
  const bool recorded = last.particles[0]->records_signs();
  if (!recorded)
  {
    const Particle &first = last.particles[0]->back();
    if ((first.factor_variables == NULL) || !first.factor_variables->may_be_negative())
      return false;
  }
  std::vector<double> signs;
  for (auto &p : last.particles)
  {
    if (!recorded)
    {
      const Particle &particle = p->back();
      signs.push_back((particle.factor_variables != NULL) ? particle.factor_variables->sign() : 1.0);
      continue;
    }
    // (the sign of the particle's current estimate: a chain's last point)
    std::vector<double> chain;
    p->fill_signs(chain);
    signs.push_back(chain.empty() ? 1.0 : chain.back());
  }
  // (the final target's weights: the unnormalised log weights, previous
  // normalised weights plus increments, normalised here)
  arma::colvec w = last.unnormalised_log_weights;
  if (w.n_elem != signs.size())
    w = last.normalised_log_weights;
  if (w.n_elem != signs.size())
    return false;
  w = arma::exp(w - log_sum_exp(w));
  mean_sign = 0.0;
  for (size_t i = 0; i < signs.size(); ++i)
    mean_sign += w(i) * signs[i];
  return true;
}

bool SMCOutput::carries_over() const
{
  return (this->estimator != NULL) && (this->estimator->crank_nicolson_sd > 0.0);
}

void SMCOutput::carry_over_from(const LikelihoodEstimatorOutput &previous,
                                const Parameters &previous_parameters,
                                const Parameters &new_parameters,
                                const std::vector<std::string>* changed)
{
  if (!this->carries_over())
    return;
  const SMCOutput* source = dynamic_cast<const SMCOutput*>(&previous);
  if (source == NULL)
    return;
  this->cn_normals = source->cn_normals;
  this->cn_resampling = source->cn_resampling;
  this->cn_move_pending = true;
}

// (dev/plan.md 3.21 (c2)) the caller's move stage: the estimator takes the
// random part of its step at the caller's current target
void SMCOutput::advance_at_caller_target(const Parameters &given_parameters)
{
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  this->estimator->advance_at_caller_target_smc(this, parameters);
}

void SMCOutput::run_if_pending(const Parameters &given_parameters)
{
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  if (!this->pending)
    return;
  this->pending = false;
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->simulate_smc(this, parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

double SMCOutput::evaluate_with_threshold(const Parameters &given_parameters, double threshold, bool &below)
{
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  below = false;
  if (!this->pending)
    return this->evaluate(parameters);
  this->pending = false;
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  const double value = this->estimator->run_with_threshold(this, parameters, threshold, below);
  this->end_draw(this->estimator->get_seed_pointer());
  return value;
}

void SMCOutput::evaluate_smcfixed_part(const Parameters &given_parameters)
{
  if (this->estimate_complete && !this->pending)
    return;
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  this->run_if_pending(parameters);
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate_smc(this, parameters);
  }
  else
  {
    this->estimator->evaluate_smcfixed_part_smc(this, parameters);
  }
}

void SMCOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &given_parameters)
{
  if (this->estimate_complete && !this->pending)
    return;
  Parameters visible_storage;
  const Parameters &parameters = this->estimator->visible(given_parameters, visible_storage);
  this->run_if_pending(parameters);
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate_smcadaptive_part_given_smcfixed_smc(this,parameters);
  }
}

// (C2810) every factor's output has these, for moves on subsamples of the data;
// an SMC has no steps of that kind
static void no_smc_on_subsamples()
{
  ilike::stop("An SMC sampler or particle filter as a factor is not available on subsamples of the data.");
}

void SMCOutput::subsample_simulate()
{
  no_smc_on_subsamples();
}

void SMCOutput::subsample_evaluate_smcfixed_part()
{
  no_smc_on_subsamples();
}

void SMCOutput::subsample_evaluate_smcadaptive_part_given_smcfixed()
{
  no_smc_on_subsamples();
}

void SMCOutput::subsample_simulate(const Parameters &)
{
  no_smc_on_subsamples();
}

void SMCOutput::subsample_evaluate_smcfixed_part(const Parameters &)
{
  no_smc_on_subsamples();
}

void SMCOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &)
{
  no_smc_on_subsamples();
}

Parameters SMCOutput::stored_point(size_t g, size_t i) const
{
  if (!this->compacted)
    return this->all_particles[g][i]->back().parameters;
  const CompactGeneration &generation = this->compact_generations[g];
  // (CS2b-1) particle i's columns are its stored states (an SMC sampler's
  // particle may keep its MCMC chain: output_lengths), the last its point
  if (i >= generation.output_lengths.size())
    ilike::stop("A path through an SMC run: a stored generation has fewer points than its weights.");
  size_t column = 0;
  for (size_t j = 0; j <= i; ++j)
    column += size_t(generation.output_lengths[j]);
  if ((column == 0) || (column > generation.points_transposed.n_cols))
    ilike::stop("A path through an SMC run: a stored generation's particle " + std::to_string(i) + " has no point.");
  i = column - 1;
  Parameters point;
  size_t row = 0;
  for (size_t v = 0; v < this->estimator->vector_variables.size(); ++v)
  {
    const size_t n = this->estimator->vector_variable_sizes[v];
    point[this->estimator->vector_variables[v]] = arma::mat(generation.points_transposed.submat(row, i, row + n - 1, i));
    row += n;
  }
  return point;
}

std::vector<size_t> SMCOutput::select_path(RandomNumberGenerator &rng, bool backward, const Parameters &conditioned,
                                           CoupledCategoricalDraws* coupled) const
{
  const size_t G = this->number_of_stored_generations();
  if (G == 0)
    ilike::stop("A path through an SMC run needs its generations kept.");
  if (!this->compacted)
    for (const Particles &generation : this->all_particles)
      if (generation.flat)
        ilike::stop("A path through an SMC run needs its particles kept individually.");
  // a generation's weights (unnormalised: a run inside a factor ends without
  // normalising its last generation's; the draws need them only up to a
  // constant per generation) and its number of points
  auto weights = [this](size_t g) -> const arma::colvec& {
    return this->compacted ? this->compact_generations[g].unnormalised_log_weights : this->all_particles[g].unnormalised_log_weights;
  };
  // a point as a particle, for the backward density (a compacted point with the caller's parameters)
  auto particle_at = [this, &conditioned](size_t g, size_t i) -> Particle {
    if (!this->compacted)
      return this->all_particles[g][i]->back();
    Parameters point = this->stored_point(g, i);
    point.merge_with_fixed(conditioned, this->estimator->get_schedule_parameters());
    return Particle(point);
  };
  std::vector<size_t> chosen(G, 0);
  const arma::colvec &last = weights(G - 1);
  if (last.n_elem == 0)
    ilike::stop("A path through an SMC run needs its last generation's weights.");
  chosen[G - 1] = LatentCandidates::draw_from(rng, arma::rowvec(last.t()));
  if (coupled != NULL)
    chosen[G - 1] = coupled->couple_one("final", probabilities_of_log_weights(last), chosen[G - 1]);
  Particle after = backward ? particle_at(G - 1, chosen[G - 1]) : Particle();
  for (size_t g = G - 1; g > 0; --g)
  {
    const arma::colvec &earlier = weights(g - 1);
    if (backward)
    {
      // (the moves into generation g at g's time and data)
      this->estimator->set_generation_context(g);
      arma::rowvec log_weights(earlier.n_elem);
      for (size_t j = 0; j < earlier.n_elem; ++j)
      {
        if (!this->compacted)
          log_weights[j] = earlier[j] + this->estimator->log_backward_density(after, this->all_particles[g - 1][j]->back());
        else
          log_weights[j] = earlier[j] + this->estimator->log_backward_density(after, particle_at(g - 1, j));
      }
      chosen[g - 1] = LatentCandidates::draw_from(rng, log_weights);
      if (coupled != NULL)
        chosen[g - 1] = coupled->couple_one("backward " + std::to_string(g - 1), probabilities_of_log_weights(arma::colvec(log_weights.t())),
                                            chosen[g - 1]);
      after = particle_at(g - 1, chosen[g - 1]);
    }
    else
    {
      // (a compacted generation keeps the ancestors of its particles in the previous one)
      const std::vector<size_t> &ancestors = this->compacted ? this->compact_generations[g].ancestors
                                                             : this->all_particles[g - 1].ancestor_variables;
      if (ancestors.size() <= chosen[g])
        ilike::stop("A path through an SMC run needs each generation's ancestors.");
      chosen[g - 1] = ancestors[chosen[g]];
    }
  }
  return chosen;
}

arma::mat SMCOutput::path_matrix(const std::vector<size_t> &chosen, const std::string &variable, const std::string &who) const
{
  arma::mat path;
  for (size_t g = 0; g < chosen.size(); ++g)
  {
    Parameters point = this->stored_point(g, chosen[g]);
    const arma::mat* found = static_cast<const Parameters&>(point).find_vector(variable);
    if (found == NULL)
      ilike::stop(who + ": the inner algorithm's points have no variable " + variable + " (it takes the name of the inner state).");
    if (g == 0)
      path.set_size(chosen.size(), found->n_elem);
    if (found->n_elem != path.n_cols)
      ilike::stop(who + ": " + variable + " changes size between times.");
    path.row(g) = arma::rowvec(arma::vectorise(*found).t());
  }
  return path;
}

// (LW) before a generation is added: a new run (no generation yet) starts
// the Eves afresh; otherwise the generation before the latest one has its
// final ancestors, and they are applied
void SMCOutput::start_or_advance_eves()
{
  if (this->all_particles.empty())
  {
    this->eves.clear();
    this->eves_of = 0;
    this->generations_added = 0;
    this->log_eve_factor = 0.0;
    this->resamplings = 0;
    this->eves_lost = false;
    this->relative_variance_found = false;
    this->found_relative_variance = arma::datum::nan;
    this->found_distinct_ancestors = 0;
  }
  else
    this->advance_eves();
  this->generations_added = this->generations_added + 1;
}

// (LW) bring the Eves up to the latest generation: each generation before it,
// from the one they describe, that was resampled maps them through its
// ancestors (eves[i] <- eves[a_i]) and adds log(u/(u - 1)) to the factor, u
// its independent units. A generation already dropped (never, with the
// output keeping two) loses them: no estimate is then made.
void SMCOutput::advance_eves()
{
  if (this->eves_lost || (this->generations_added == 0))
    return;
  const size_t latest = this->generations_added - 1;
  while (this->eves_of < latest)
  {
    const size_t behind = latest - this->eves_of;
    if (behind >= this->all_particles.size())
    {
      this->eves_lost = true;
      return;
    }
    const Particles &generation = this->all_particles[this->all_particles.size() - 1 - behind];
    if (generation.resampled_flag)
    {
      const size_t n = generation.size();
      const size_t units = (generation.chains > 0) ? generation.chains : n;
      const std::vector<size_t> &ancestors = generation.ancestor_variables;
      if ((units < 2) || ancestors.empty() || (!this->eves.empty() && (this->eves.size() != n)))
      {
        this->eves_lost = true;
        return;
      }
      std::vector<size_t> next(ancestors.size());
      for (size_t i = 0; i < ancestors.size(); ++i)
      {
        if (ancestors[i] >= n)
        {
          this->eves_lost = true;
          return;
        }
        next[i] = this->eves.empty() ? ancestors[i] : this->eves[ancestors[i]];
      }
      this->eves.swap(next);
      this->log_eve_factor = this->log_eve_factor + std::log(double(units)/double(units - 1));
      this->resamplings = this->resamplings + 1;
    }
    this->eves_of = this->eves_of + 1;
  }
}

bool SMCOutput::relative_variance(double &value, size_t &distinct_ancestors) const
{
  // (a run that kept its points, without terminate(): made now, if the Eves
  // are up to date, as for importance sampling's single generation)
  if (!this->relative_variance_found)
    return this->compute_relative_variance(value, distinct_ancestors);
  value = this->found_relative_variance;
  distinct_ancestors = this->found_distinct_ancestors;
  return std::isfinite(value);
}

// (LW) Lee & Whiteley (2018), eq. (3), with phi the final generation's weight
// (accumulated since the last resampling): var(Zhat)/Z^2 is estimated by
// V/eta(phi)^2 = 1 - c (N/(N - P)) (1 - sum_e S_e^2), with W the normalised
// final weights, S_e the sum of W over the particles whose Eve is e, c the
// product of u/(u - 1) over the resampled generations, and P the states per
// unit of the final generation (1, or the chains' length). Every particle its
// own Eve and no resampling: (N sum W^2 - 1)/(N - 1), importance sampling's.
bool SMCOutput::compute_relative_variance(double &value, size_t &distinct_ancestors) const
{
  if (this->eves_lost || this->all_particles.empty() || (this->generations_added == 0) ||
      (this->eves_of + 1 != this->generations_added))
    return false;
  const Particles &last = this->all_particles.back();
  const size_t N = last.size();
  if (N < 2)
    return false;
  // the weights the final particles carry: the reweighted generation's, or,
  // for a generation moved after the last weighting, those carried to it
  arma::colvec w;
  if (last.unnormalised_log_weights.n_elem == N)
    w = last.unnormalised_log_weights;
  else if (last.previous_normalised_log_weights.n_elem == N)
    w = last.previous_normalised_log_weights;
  else if (last.normalised_log_weights.n_elem == N)
    w = last.normalised_log_weights;
  else if (last.is_flat() && (last.flat_incremental_log_weights.n_elem == N))
    w = last.flat_incremental_log_weights;
  else
    return false;
  // (an auxiliary filter's look-ahead at the next observation is not part of Zhat)
  if ((last.lookahead_log_values.n_elem == N) && (last.unnormalised_log_weights.n_elem == N))
    w = w - last.lookahead_log_values;
  const double total = log_sum_exp(w);
  if (!std::isfinite(total))
    return false;
  arma::colvec W = arma::exp(w - total);
  if (!this->eves.empty() && (this->eves.size() != N))
    return false;
  size_t largest = 0;
  for (size_t i = 0; i < N; ++i)
    largest = std::max(largest, this->eves.empty() ? i : this->eves[i]);
  std::vector<double> S(largest + 1, 0.0);
  std::vector<char> present(largest + 1, 0);
  for (size_t i = 0; i < N; ++i)
  {
    const size_t e = this->eves.empty() ? i : this->eves[i];
    S[e] += W[i];
    present[e] = 1;
  }
  double sum_of_squares = 0.0;
  distinct_ancestors = 0;
  for (size_t e = 0; e <= largest; ++e)
  {
    sum_of_squares += S[e]*S[e];
    distinct_ancestors += present[e];
  }
  const size_t units = (last.chains > 0) ? last.chains : N;
  if (units < 2)
    return false;
  const double P = double(N)/double(units);
  value = 1.0 - std::exp(this->log_eve_factor)*(double(N)/(double(N) - P))*(1.0 - sum_of_squares);
  return std::isfinite(value);
}

// (SMC² memory, item 1 (ii)) a generation takes its spares only while its
// particles are made; those it has not taken by the time the next generation
// is added are never used. Each holds a whole chain's last state, an inner
// filter included in SMC², so they are freed now rather than kept until the
// generation is dropped (a move that makes its particles without spares, as
// the moves in chunks do, left all N of them alive for two more steps).
void SMCOutput::free_untaken_spares()
{
  if (!this->all_particles.empty())
  {
    std::vector<std::unique_ptr<MoveOutput>> none;
    this->all_particles.back().spare.swap(none);
  }
}

void SMCOutput::flatten_previous_generation(std::vector<std::unique_ptr<MoveOutput>> &freed)
{
  if (this->all_particles.size() < 2)
    return;
  if (!(this->all_particles.end() - 2)->make_flat(this->estimator->vector_variables, freed))
    return;
  // the latest particles' ancestors are gone: nothing may point to them
  for (auto &p : this->all_particles.back().particles)
    p->back().previous_self = NULL;
}

Particles* SMCOutput::add_particles()
{
  this->start_or_advance_eves();
  this->free_untaken_spares();
  const bool first_generation = this->all_particles.empty();
  size_t num_to_pop_front = std::max<int>(0,this->all_particles.size()-this->lag-this->beside+1);
  // the objects of the dropped generation are kept for the new one to reuse
  // when the algorithm can (SMC::reuses_particle_objects)
  std::vector<std::unique_ptr<MoveOutput>> recycled;
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    if (this->estimator->reuses_particle_objects() && recycled.empty())
      recycled.swap(this->all_particles.front().particles);
    this->all_particles.pop_front();
  }
  this->all_particles.push_back(Particles());
  this->all_particles.back().spare.swap(recycled);
  // (C2840, C3190) a new run: the objects a dropped run left
  // (SMC::keep_dropped_generations), for the first generation
  if (first_generation)
    this->estimator->offer_first_generation_spares(this->all_particles.back());
  this->all_particles.back().reserve(this->estimator->number_of_particles);
  return &this->all_particles.back();
}

Particles* SMCOutput::add_particles(Particles* most_recent_particles)
{
  this->start_or_advance_eves();
  this->free_untaken_spares();
  size_t num_to_pop_front = std::max<int>(0,this->all_particles.size()-this->lag-this->beside+1);
  // the objects of the dropped generation are kept for the new one to reuse
  // when the algorithm can (SMC::reuses_particle_objects)
  std::vector<std::unique_ptr<MoveOutput>> recycled;
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    if (this->estimator->reuses_particle_objects() && recycled.empty())
      recycled.swap(this->all_particles.front().particles);
    this->all_particles.pop_front();
  }
  this->all_particles.push_back(Particles());
  this->all_particles.back().spare.swap(recycled);
  // (C3190) a new run's second generation, which has no generation of its own
  // to give up: the chain objects a dropped run left, when its sampler keeps
  // them (SMC with MCMC moves)
  if ((num_to_pop_front == 0) && (this->all_particles.size() == 2) && this->estimator->keeps_dropped_chains())
    this->estimator->offer_second_generation_spares(this->all_particles.back());
  this->all_particles.back().reserve(this->estimator->number_of_particles);
  
  if ((this->all_particles.end()-2)->resampled_flag==true)
  {
    this->all_particles.back().previous_normalised_log_weights.fill(-log(double(this->estimator->number_of_particles)));
  }
  else
  {
    this->all_particles.back().previous_normalised_log_weights = most_recent_particles->normalised_log_weights;
  }
  
  return &this->all_particles.back();
}

void SMCOutput::begin_moved_copies()
{
  this->moved_copies_ancestors = this->all_particles.back().ancestor_variables;
  this->beside = (this->lag > 2) ? 1 : 0;
}

void SMCOutput::end_moved_copies()
{
  if (this->all_particles.size() < 2)
    return;
  if (this->beside > 0)
  {
    // (the Eves brought past the copies, which were not resampled)
    this->advance_eves();
    this->all_particles.erase_before_last();
    this->beside = 0;
    // the new particles' pointers, from the copies to what they are copies of
    Particles &before = *(this->all_particles.end() - 2);
    Particles &latest = this->all_particles.back();
    for (size_t i = 0; i < latest.particles.size(); ++i)
    {
      const bool known = (i < before.ancestor_variables.size()) && (before.ancestor_variables[i] < before.particles.size());
      latest.particles[i]->back().previous_self = known ? &before.particles[before.ancestor_variables[i]]->back() : NULL;
    }
  }
  else
    (this->all_particles.end() - 2)->ancestor_variables = this->moved_copies_ancestors;
}

void SMCOutput::add_proposed_particles(const Particles &latest_proposed_particles)
{
  size_t num_to_pop_front = std::max<int>(0,this->all_proposed.size()-lag_proposed-1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->all_proposed.pop_front();
  }
  this->all_proposed.push_back(latest_proposed_particles);
}

Particles SMCOutput::back() const
{
  return this->all_particles.back();
}

Particles& SMCOutput::back()
{
  return this->all_particles.back();
}

GenerationStore::iterator SMCOutput::end()
{
  return this->all_particles.end();
}

GenerationStore::const_iterator SMCOutput::end() const
{
  return this->all_particles.end();
}

double SMCOutput::calculate_latest_log_normalising_constant_ratio()
{
  if ((this->estimator != NULL) && this->estimator->is_pareto_smoothing())
  {
    Particles &generation = this->all_particles.back();
    bool smooth = true;
    const int when = this->estimator->get_pareto_smoothing_when();
    if (when == 3)
    {
      // (P7) use = adaptation: a smoothed copy for the adaptors only
      generation.adaptation_log_weights = generation.unnormalised_log_weights;
      generation.raw_pareto_k = pareto_smooth_log_weights_above(generation.adaptation_log_weights,
                                                                this->estimator->get_pareto_smoothing_above());
      smooth = false;
    }
    else if (when != 0)
    {
      // (Tan, Walker & Everitt) decide the resampling on the raw weights,
      // smooth only at the steps that resample (1) or that do not (2)
      const bool resample = this->estimator->wants_resampling(generation);
      generation.resampling_decision = resample ? 1 : 0;
      smooth = ((when == 1) == resample);
    }
    if (smooth)
      generation.raw_pareto_k = pareto_smooth_log_weights_above(generation.unnormalised_log_weights,
                                                                this->estimator->get_pareto_smoothing_above());
  }
  return this->all_particles.back().calculate_log_normalising_constant();
}

void SMCOutput::update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights)
{
  this->all_particles.back().update_weights(latest_unnormalised_log_incremental_weights);
}

void SMCOutput::normalise_and_resample_weights()
{
  // (CS5) a run kept in compact form has no rich generations left to weight
  // (SMC::run ends with this after the run has terminated and compacted)
  if (this->compacted)
    return;
  this->log_likelihood_pre_last_step = this->log_likelihood;
  this->all_particles.back().normalise_weights();
  this->resample();
  
  if (this->results_name!="")
    this->write(results_name);
}

void SMCOutput::set_time_and_reset_start()
{
  this->set_time();
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

void SMCOutput::resample()
{
  this->estimator->resample(this);
}

LikelihoodEstimator* SMCOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

size_t SMCOutput::number_of_smc_iterations() const
{
  return this->all_particles.size();
}

arma::mat SMCOutput::get_gradient_of_log(const std::string &variable,
                                         const Parameters &x)
{
  // (R2c) integrate u with is(…, as = P): the gradient with the points held
  ImportanceSampler* sampler = dynamic_cast<ImportanceSampler*>(this->estimator);
  if ((sampler != NULL) && sampler->has_points_variable())
    return sampler->gradient_of_log_estimate(x, variable, this);
  // (generalised-bayes.md GB-19 S2) an ABC likelihood through a generator
  if ((sampler != NULL) && sampler->has_abc_gradient())
    return sampler->abc_gradient_of_log(x, variable, this);
  ilike::stop("SMCOutput::get_gradient_of_log - not yet implemented.");
}

arma::mat SMCOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                   const Parameters &x)
{
  ilike::stop("SMCOutput::get_gradient_of_log - not yet implemented.");
}

void SMCOutput::set_time()
{
  size_t num_to_pop_front = std::max<int>(0,this->times.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->times.pop_front();
  }
  
  std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed_time = end_time - this->start_time;
  
  if (this->times.size()>0)
    this->times.push_back(elapsed_time.count()+this->times.back());
  else
    this->times.push_back(elapsed_time.count());
}

void SMCOutput::set_latest_llhd(double llhd_in)
{
  if (this->llhds.empty())
    this->llhds.push_back(llhd_in);
  else
    this->llhds.back() = llhd_in;
}

void SMCOutput::set_llhd(double llhd_in)
{
  size_t num_to_pop_front = std::max<int>(0,this->llhds.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->llhds.pop_front();
  }
  this->llhds.push_back(llhd_in);
}

void SMCOutput::forget_you_were_already_written_to_file()
{
  this->iteration_written_to_file = -1;
}

void SMCOutput::count_divergences(size_t &divergent, size_t &iterations) const
{
  divergent = 0;
  iterations = 0;
  if (this->all_particles.empty())
    return;
  for (auto &p : this->all_particles.back().particles)
    if (p)
      p->count_divergences(divergent, iterations);
}

void SMCOutput::count_bound_violations(size_t &violations) const
{
  violations = 0;
  if (this->all_particles.empty())
    return;
  for (auto &p : this->all_particles.back().particles)
    if (p)
      p->count_bound_violations(violations);
}

// (C415) MCMC with thin larger than the number of iterations it made keeps
// no point: there is then nothing to write
bool SMCOutput::stored_nothing() const
{
  if (this->all_particles.empty() || (this->all_particles.back().size() == 0))
    return false;
  return arma::accu(this->all_particles.back().get_output_lengths()) == 0.0;
}

void SMCOutput::terminate()
{
  this->run_terminated = true; // (GB-16)
  // (LW) the variance estimate of the evidence, while the final particles are here
  if (!this->relative_variance_found)
  {
    this->advance_eves();
    double value = arma::datum::nan;
    size_t distinct = 0;
    if (this->compute_relative_variance(value, distinct))
    {
      this->found_relative_variance = value;
      this->found_distinct_ancestors = distinct;
    }
    this->relative_variance_found = true;
  }
  // (U9 R5) the signed runs' weighted mean sign, while the final particles are here
  if (!this->mean_sign_found)
  {
    this->mean_sign_signed = this->compute_weighted_mean_sign(this->found_mean_sign);
    this->mean_sign_found = true;
  }
  // Keep the output_lag most recent generations. (These used to be removed
  // from the back, i.e. the newest ones: with one generation to store, the
  // final generation was dropped and the one before was written as if it
  // were the final one, B24.)
  if (this->all_particles.size()>this->output_lag)
    this->all_particles.pop_front(this->all_particles.size()-this->output_lag);
  
  while (this->llhds.size()>this->output_lag)
  {
    this->llhds.pop_front();
  }
  
  while (this->times.size()>this->output_lag)
  {
    this->times.pop_front();
  }

  if (this->estimator->compact_stored_output)
    this->compact();
}

void SMCOutput::compact()
{
  this->fill_compact_generations(0);
  // the rich particles are no longer needed: (C2840, C3190) the sampler keeps
  // their objects for its next runs (the run is finished, on the thread that
  // ran it), the rest are freed
  this->give_objects_for_reuse();
  this->all_particles.clear();
  this->compacted = true;
}

// the compact records of the stored generations first, …, last − 1 (to the
// end by default); with renormalise, the normalised weights computed from the
// unnormalised ones (C434: a following filter's trial sets only those)
void SMCOutput::fill_compact_generations(size_t first, size_t last, bool renormalise)
{
  this->compact_generations.clear();
  size_t number_stored = this->all_particles.size();
  if (last > number_stored)
    last = number_stored;
  size_t ncols = 0;
  for (auto v : this->estimator->vector_variable_sizes)
    ncols += v;
  for (size_t g = first; g < last; ++g)
  {
    Particles &particles = this->all_particles[g];
    // (WS, WP) only the chains' final states are written
    particles.keep_only_final_states();
    CompactGeneration generation;
    generation.iteration = this->smc_iteration - (number_stored - 1 - g);
    arma::rowvec ol = particles.get_output_lengths();
    generation.output_lengths.assign(ol.begin(), ol.end());
    size_t total = size_t(arma::accu(ol));
    generation.points_transposed.set_size(ncols, total);
    size_t column = 0;
    if (particles.is_flat() && (total > 0))
      particles.flat_points.fill_transposed(this->estimator->vector_variables,
                                            generation.points_transposed, 0);
    for (auto &p : particles.particles)
      column += p->fill_vector_points_transposed(this->estimator->vector_variables,
                                                 generation.points_transposed, column);
    generation.unnormalised_log_weights = particles.unnormalised_log_weights;
    generation.normalised_log_weights = particles.normalised_log_weights;
    if (renormalise && (particles.unnormalised_log_weights.n_elem > 0))
      generation.normalised_log_weights = particles.unnormalised_log_weights - log_sum_exp(particles.unnormalised_log_weights);
    if (g > 0)
      generation.ancestors = this->all_particles[g-1].ancestor_variables;
    generation.incremental_log_likelihood = particles.log_normalising_constant_ratio;
    generation.ess = particles.ess;
    generation.raw_pareto_k = particles.raw_pareto_k;
    generation.resampled = static_cast<int>(particles.resampled_flag);
    std::ostringstream oss;
    oss << particles.schedule_parameters;
    generation.schedule_parameters = oss.str();
    this->compact_generations.push_back(std::move(generation));
  }
}

void SMCOutput::write_compact_nested(const std::string &dir_name)
{
  this->write_compact_nested(dir_name, this->log_likelihood,
                             this->times.empty() ? 0.0 : this->times.back(),
                             this->compact_generations);
}

void SMCOutput::write_compact_nested(const std::string &dir_name,
                                     double log_likelihood_in,
                                     double time_in,
                                     const std::vector<CompactGeneration> &generations)
{
  // One file per outer iteration (directory dir_name + "_smc"), shared by the
  // outer points written one after another: each stored inner generation's
  // points, weights, ancestors and output lengths are appended, so they are
  // concatenated over the outer points; log_likelihood, time and the
  // per-generation scalars have one value per outer point.
  std::string directory_name = dir_name + "_smc";
  if (!this->estimator->h5_file)
  {
    if (!directory_exists(directory_name))
      make_directory(directory_name);
    this->estimator->h5_file_path = directory_name + "/output.h5";
    this->estimator->h5_file = h5_open_or_create(this->estimator->h5_file_path);
    auto root = this->estimator->h5_file->getGroup("/");
    if (!root.hasAttribute("variable_names"))
    {
      h5_set_str_attr(root, "variable_names", this->estimator->vector_variables);
      std::vector<size_t> vsizes(this->estimator->vector_variable_sizes.begin(),
                                 this->estimator->vector_variable_sizes.end());
      h5_set_sizet_attr(root, "variable_sizes", vsizes);
      h5_set_sizet_attr(root, "nested_external_points", {1});
    }
    this->estimator->nested_schedule_parameters.clear();
    this->estimator->nested_runs_written = 0;
    if (this->estimator->h5_file->exist("log_likelihood"))
      this->estimator->nested_runs_written = this->estimator->h5_file->getDataSet("log_likelihood").getDimensions()[0];
  }
  HighFive::File &hf = *this->estimator->h5_file;
  // (C367) the appends held in the estimator's buffer and written in blocks
  // (each h5_append_* opens, extends and closes its dataset, flushing a chunk:
  // most of a PMMH run with a kept path went there); groups and strings are
  // made at once, as before
  H5AppendBuffer &buffer = this->estimator->h5_buffer;
  buffer.value("log_likelihood", log_likelihood_in);
  buffer.value("time", time_in);
  // (C3320) the iterations this run has: with adaptive targets, or a run that
  // ends early, the runs differ in them, and a group holds only the runs that
  // reached it (load_smc_output finds from these which ones; a run's first
  // stored iteration has no ancestors)
  buffer.integer("nested_first_iteration", generations.empty() ? 0 : static_cast<int>(generations.front().iteration + 1));
  buffer.integer("nested_last_iteration", generations.empty() ? -1 : static_cast<int>(generations.back().iteration + 1));
  const size_t run = this->estimator->nested_runs_written;
  this->estimator->nested_runs_written = run + 1;
  for (auto &generation : generations)
  {
    std::string group = "iteration/" + std::to_string(generation.iteration + 1);
    HighFive::Group grp = h5_ensure_group(hf, group);
    buffer.rows(group + "/vector_points", generation.points_transposed.memptr(),
                generation.points_transposed.n_cols, generation.points_transposed.n_rows);
    buffer.doubles(group + "/unnormalised_log_weights", generation.unnormalised_log_weights.memptr(), generation.unnormalised_log_weights.n_elem);
    buffer.doubles(group + "/normalised_log_weights", generation.normalised_log_weights.memptr(), generation.normalised_log_weights.n_elem);
    if (!generation.ancestors.empty())
    {
      std::vector<double> ancestors(generation.ancestors.begin(), generation.ancestors.end());
      buffer.doubles(group + "/ancestor_index", ancestors.data(), ancestors.size());
    }
    buffer.doubles(group + "/output_lengths", generation.output_lengths.data(), generation.output_lengths.size());
    buffer.value(group + "/incremental_log_likelihood", generation.incremental_log_likelihood);
    buffer.value(group + "/ess", generation.ess);
    if (this->estimator->is_pareto_smoothing()) // (P7 stage 3)
      buffer.value(group + "/pareto_k_raw", generation.raw_pareto_k);
    buffer.integer(group + "/resampled", generation.resampled);
    // (C3320) the group's schedule parameters are its first run's; those of a
    // run with others (adaptive targets) are written beside them, with the run
    // (counted from 0), so a fixed sequence writes nothing more
    auto found = this->estimator->nested_schedule_parameters.find(generation.iteration);
    if (found == this->estimator->nested_schedule_parameters.end())
    {
      std::string of_group = generation.schedule_parameters;
      if (grp.exist("schedule_parameters"))
        grp.getDataSet("schedule_parameters").read(of_group);
      else
        h5_write_string(grp, "schedule_parameters", of_group);
      found = this->estimator->nested_schedule_parameters.emplace(generation.iteration, of_group).first;
    }
    if (found->second != generation.schedule_parameters)
    {
      buffer.integer(group + "/other_schedule_runs", static_cast<int>(run));
      buffer.string(group + "/other_schedule_parameters", generation.schedule_parameters);
    }
  }
  if (buffer.full())
    buffer.flush(hf);
}

// The generation a run that follows its caller writes (write_to_file): its
// latest; for a particle filter whose latest is only propagated (not yet
// weighted by an observation), the one before
bool SMCOutput::following_written_generation(size_t &g) const
{
  if (this->all_particles.empty())
    return false;
  g = this->all_particles.size() - 1;
  bool filter = (dynamic_cast<const ParticleFilter*>(this->estimator) != NULL);
  if (filter && !this->latest_generation_weighted && (g > 0))
    g = g - 1;
  return true;
}

// (SMC² memory, dev/efficiency.md, 2026-12-16; C2360) The compact record of a
// run that follows its caller (SMC²'s particle filter, rare-event ABC-SMC²'s
// inner SMC, an importance sampler with its points kept): what write_to_file writes for it,
// as numbers, so that the caller's MCMC chain can store numbers instead of a
// copy of the filter for each state it keeps. Layout: [0] the record's length,
// [1] 1 if there is a generation to write (0: nothing is written), [2] the
// log-likelihood, [3] the time, [4] the generation's incremental
// log-likelihood, [5] its ESS, [6] whether it was resampled, [7] the raw
// weights' k-hat when smoothing (P7 stage 3; NaN otherwise), then N
// unnormalised log weights, N normalised log weights (as write_to_file gives
// them), and the N points (d numbers each, as write_to_file's columns; an SMC
// sampler's particle is a chain of moves: its latest state). The record must have the same size for every state
// of a chain. (C2340) That holds with the exchange step too: it changes N
// between the caller's steps, once their chains have ended. But a chain may be
// written after that, when its current filter has another N: hence the length
// in the record. Other runs have no record (0) and are stored whole.
// (C2340) the numbers before the weights and points in the record of a run
// that follows its caller, and the numbers in one of its points
static const size_t following_record_header = 8;

static size_t following_state_size(const std::vector<size_t> &sizes)
{
  size_t d = 0;
  for (size_t v : sizes)
    d += v;
  return d;
}

size_t SMCOutput::compact_size() const
{
  if ((this->estimator == NULL) || !this->estimator->written_while_following)
    return 0;
  // (C2340) the output's own number of particles: with the exchange step the
  // filter may since have been given another, for the outputs it makes next
  const size_t N = this->all_particles.empty() ? this->estimator->number_of_particles : (this->all_particles.end() - 1)->size();
  return following_record_header + N*(following_state_size(this->estimator->vector_variable_sizes) + 2);
}

void SMCOutput::compact_values(double *values) const
{
  const size_t size = this->compact_size();
  std::fill(values, values + size, 0.0);
  values[0] = double(size);
  size_t g = 0;
  if (!this->following_written_generation(g))
    return;
  const size_t d = following_state_size(this->estimator->vector_variable_sizes);
  const size_t N = (size - following_record_header)/(d + 2);
  // (MoveOutput::back() gives a reference only from a non-const output; it is
  // only read here)
  Particles &particles = const_cast<SMCOutput*>(this)->all_particles[g];
  if ((particles.size() != N) || (particles.unnormalised_log_weights.n_elem != N))
    ilike::stop("SMCOutput::compact_values: the generation to record does not have the filter's number of points (internal error).");
  values[1] = 1.0;
  values[2] = this->log_likelihood;
  values[3] = this->times.empty() ? 0.0 : this->times.back();
  values[4] = particles.log_normalising_constant_ratio;
  values[5] = particles.ess;
  values[6] = static_cast<double>(static_cast<int>(particles.resampled_flag));
  values[7] = particles.raw_pareto_k;
  double* unnormalised = values + following_record_header;
  double* normalised = unnormalised + N;
  double* points = normalised + N;
  // (a filter's normalised weights are recomputed; another sampler's are
  // written as they are: write_to_file)
  const bool filter = (dynamic_cast<const ParticleFilter*>(this->estimator) != NULL);
  if (!filter && (particles.normalised_log_weights.n_elem != N))
    ilike::stop("SMCOutput::compact_values: the generation to record does not have a normalised weight for each point (internal error).");
  const double log_total = filter ? log_sum_exp(particles.unnormalised_log_weights) : 0.0;
  for (size_t i = 0; i < N; ++i)
  {
    unnormalised[i] = particles.unnormalised_log_weights[i];
    normalised[i] = filter ? particles.unnormalised_log_weights[i] - log_total : particles.normalised_log_weights[i];
  }
  if (particles.is_flat())
  {
    // (the generation before the latest, kept as numbers: the same columns)
    arma::mat columns(points, d, N, false, true);
    particles.flat_points.fill_transposed(this->estimator->vector_variables, columns, 0);
    return;
  }
  for (size_t i = 0; i < N; ++i)
  {
    arma::rowvec point = particles.particles[i]->back().get_rowvec(this->estimator->vector_variables);
    if (point.n_elem != d)
      ilike::stop("SMCOutput::compact_values: a point does not have the filter's dimension (internal error).");
    std::copy(point.begin(), point.end(), points + i*d);
  }
}

void SMCOutput::write_compact_values(const std::string &directory_name,
                                     const std::string &index,
                                     const double *values)
{
  // as write_to_file for a filter that follows its caller, from the record
  if (values[1] == 0.0)
    return;
  // (C2340: the record's own number of particles)
  const size_t d = following_state_size(this->estimator->vector_variable_sizes);
  const size_t N = (this->record_size(values) - following_record_header)/(d + 2);
  CompactGeneration generation;
  generation.iteration = 0;
  generation.incremental_log_likelihood = values[4];
  generation.ess = values[5];
  generation.raw_pareto_k = values[7];
  generation.resampled = static_cast<int>(values[6]);
  generation.unnormalised_log_weights = arma::colvec(values + following_record_header, N);
  generation.normalised_log_weights = arma::colvec(values + following_record_header + N, N);
  generation.points_transposed = arma::mat(values + following_record_header + 2*N, d, N);
  generation.output_lengths.assign(N, 1.0);
  generation.schedule_parameters = "";
  std::vector<CompactGeneration> generations;
  generations.push_back(std::move(generation));
  this->write_compact_nested(directory_name, values[2], values[3], generations);
}

void SMCOutput::write_to_file(const std::string &dir_name,
                              const std::string &index)
{
  // A nested run kept in compact form (SMC::compact_stored_output).
  if (this->compacted)
  {
    if (!this->compact_generations.empty())
      this->write_compact_nested(dir_name);
    return;
  }
  // (dev/algorithms/active-subspaces.md AS6, C433; C434) a run that follows
  // the caller's sequence, in the same compact layout; the particles stay, to
  // be weighted again or advanced at the caller's next target. An importance
  // sampler or SMC sampler writes its latest generation (its points weighted
  // at the caller's target, or resampled and moved by moves that keep it). A
  // particle filter writes its most recent generation weighted by an
  // observation: its latest if the trial at the caller's target (or the last
  // commit) weighted it, otherwise the one before (the latest is then the
  // propagated, predictive one), with its normalised weights recomputed
  if (this->estimator->written_while_following)
  {
    size_t g = 0;
    if (this->following_written_generation(g))
    {
      bool filter = (dynamic_cast<const ParticleFilter*>(this->estimator) != NULL);
      this->fill_compact_generations(g, g + 1, filter);
      // one record per run, all in the same group: the nested layout puts
      // each outer state's run at the same place in every group it has, so
      // runs at different generations (a chain's earlier states and its
      // current one) must not go to different groups. The group's schedule
      // string would hold only the first run's: left out
      // and one point per particle: its latest state, the one its weight
      // belongs to (an SMC sampler's particle stores the chain of its moves;
      // the loader expects the same number of points in every run)
      Particles &particles = this->all_particles[g];
      size_t n = particles.size();
      for (auto &generation : this->compact_generations)
      {
        generation.iteration = 0;
        generation.schedule_parameters = "";
        generation.ancestors.clear();
        if (!particles.is_flat() && (n > 0) && (particles.particles.size() == n))
        {
          arma::rowvec first = particles.particles[0]->back().get_rowvec(this->estimator->vector_variables);
          arma::mat points(first.n_elem, n);
          for (size_t i = 0; i < n; ++i)
            points.col(i) = particles.particles[i]->back().get_rowvec(this->estimator->vector_variables).t();
          generation.points_transposed = points;
          generation.output_lengths.assign(n, 1.0);
        }
      }
      this->write_compact_nested(dir_name);
      this->compact_generations.clear();
    }
    return;
  }
  // (C367) appends held from compact runs written before this run's
  this->estimator->flush_h5_buffer();

  // (generalised-bayes.md GB-16) an ABC likelihood's run writes a flat record
  // for this caller's point (its estimate, and with store_output its
  // simulations for the caller's final generation)
  if (this->estimator->writes_flat_records())
  {
    this->estimator->buffer_flat_record(*this, dir_name);
    return;
  }

  // An output set to store no iterations (e.g. the importance sampler inside
  // an ABC likelihood, built without store_output) writes nothing. (Such an
  // output may still hold particles: an ABC likelihood whose tolerance is set
  // by an outer SMC keeps its simulations to reweight them.)
  if (this->output_lag == 0)
    return;

  std::string directory_name = dir_name + "_smc";

  if (!directory_exists(directory_name))
  {
    make_directory(directory_name);
  }
  
  // Open or create the HDF5 file once per algorithm run
  if (!this->estimator->h5_file)
  {
    this->estimator->h5_file_path = directory_name + "/output.h5";
    this->estimator->h5_file = h5_open_or_create(this->estimator->h5_file_path);
    
    // Store variable names/sizes as root attributes (constant across all
    // iterations): every variable, or those chosen with store (IF4, C421)
    auto root = this->estimator->h5_file->getGroup("/");
    std::vector<std::string> written;
    std::vector<size_t> vsizes;
    this->estimator->written_variables(written, vsizes);
    h5_set_str_attr(root, "variable_names", written);
    h5_set_sizet_attr(root, "variable_sizes", vsizes);
  }
  std::vector<std::string> written_names;
  std::vector<size_t> written_sizes;
  this->estimator->written_variables(written_names, written_sizes);
  
  HighFive::File &hf = *this->estimator->h5_file;
  
  // for each iteration left to write
  for (size_t iteration = this->iteration_written_to_file+1;
       iteration<this->smc_iteration+1;
       ++iteration)
  {
    size_t distance_from_end = this->smc_iteration-iteration;
    
    if (this->all_particles.size() > distance_from_end)
    {
      size_t deque_index = this->all_particles.size()-1-distance_from_end;

      // (WS, WP) only the chains' final states are written
      this->all_particles[deque_index].keep_only_final_states();

      // all_particles, llhds and times hold one entry per stored SMC
      // iteration and must stay aligned.
      if ((deque_index >= this->llhds.size()) || (deque_index >= this->times.size()))
      {
        ilike::stop("SMCOutput::write_to_file: output for SMC iteration " +
                   std::to_string(iteration+1) + " is incomplete (" +
                   std::to_string(this->all_particles.size()) + " particle sets, " +
                   std::to_string(this->llhds.size()) + " log-likelihoods, " +
                   std::to_string(this->times.size()) + " times).");
      }

      // ---- top-level extendable datasets ----
      h5_append_double(hf, "log_likelihood", this->llhds[deque_index]);
      h5_append_double(hf, "time",           this->times[deque_index]);
      
      // output_lengths: one row per iteration (one value per particle)
      arma::rowvec ol = this->all_particles[deque_index].get_output_lengths();
      std::vector<double> ol_vec(ol.begin(), ol.end());
      h5_append_row(hf, "output_lengths", ol_vec);
      
      // ---- per-iteration group ----
      std::string iter_grp_path = "iteration/" + std::to_string(iteration + 1);
      HighFive::Group iter_grp = h5_ensure_group(hf, iter_grp_path);
      
      h5_write_scalar_double(iter_grp, "incremental_log_likelihood",
                              this->all_particles[deque_index].log_normalising_constant_ratio);
      h5_write_scalar_int(iter_grp, "resampled",
                           static_cast<int>(this->all_particles[deque_index].resampled_flag));
      h5_write_scalar_double(iter_grp, "ess",
                              this->all_particles[deque_index].ess);
      // (OA1) the conditional ESS of this generation's reweighting
      h5_write_scalar_double(iter_grp, "cess",
                              this->all_particles[deque_index].cess);
      // (P7 stage 3) with smoothing, the raw weights' k-hat (the weights
      // written are the smoothed ones)
      if (this->estimator->is_pareto_smoothing())
        h5_write_scalar_double(iter_grp, "pareto_k_raw",
                                this->all_particles[deque_index].raw_pareto_k);
      // (AS9) each subspace's k at this target (and the ESS rule's median ESS)
      if (!this->all_particles[deque_index].subspace_names.empty())
      {
        const Particles &g = this->all_particles[deque_index];
        std::string joined;
        for (size_t j = 0; j < g.subspace_names.size(); ++j)
          joined += (j ? "," : "") + g.subspace_names[j];
        h5_write_string(iter_grp, "subspace_names", joined);
        h5_write_vec(iter_grp, "subspace_dimensions", arma::colvec(g.subspace_dimensions));
        h5_write_vec(iter_grp, "subspace_median_ess", arma::colvec(g.subspace_median_ess));
      }
      
      // schedule_parameters as a string
      {
        std::ostringstream oss;
        oss << this->all_particles[deque_index].schedule_parameters;
        h5_write_string(iter_grp, "schedule_parameters", oss.str());
      }
      
      // vector_points: all particle rows in one matrix. Its size is known
      // (rows: the summed output lengths; columns: the summed variable sizes),
      // so each particle's rows are copied straight into it (the matrices
      // used to be collected in a vector first and then copied again).
      {
        size_t total_rows = size_t(arma::accu(ol));
        size_t ncols = 0;
        for (auto s : written_sizes)
          ncols += s;
        if (total_rows > 0 && ncols > 0)
        {
          // one column per point; written as a (points x columns) dataset
          arma::mat combined_transposed(ncols, total_rows);
          size_t column_offset = 0;
          if (this->all_particles[deque_index].is_flat())
          {
            this->all_particles[deque_index].flat_points.fill_transposed(written_names,
                                                                         combined_transposed,
                                                                         0);
            column_offset = total_rows;
          }
          for (auto& p : this->all_particles[deque_index].particles)
          {
            size_t remaining = total_rows - column_offset;
            if (size_t(p->length()) > remaining)
              ilike::stop("SMCOutput::write_to_file: a particle's points do not match the expected output size.");
            column_offset += p->fill_vector_points_transposed(written_names,
                                                              combined_transposed,
                                                              column_offset);
          }
          if (column_offset != total_rows)
            ilike::stop("SMCOutput::write_to_file: the particles' points do not match the stored output lengths.");
          h5_write_mat_transposed(iter_grp, "vector_points", combined_transposed);
        }
      }
      
      // adaptation output of adapting MCMC moves (dev/plan.md 3.2): a trace
      // row for each stored point (aligned with vector_points) and the
      // state at the end of each chain; column names as root attributes
      {
        const auto &particles = this->all_particles[deque_index].particles;
        const MoveOutput* first_adapting = NULL;
        for (auto &p : particles)
        {
          if (p->adaptation_trace_columns() > 0)
          {
            first_adapting = p.get();
            break;
          }
        }
        if ( (first_adapting!=NULL) && !this->all_particles[deque_index].is_flat() )
        {
          // the columns: those of every chain. A chain in which an adapting
          // move was never used (moves drawn at random) lacks that move's,
          // and has NaN there.
          std::vector<std::string> trace_names, final_names;
          size_t total_rows = 0;
          for (auto &p : particles)
          {
            total_rows += p->length();
            if ((p->adaptation_trace_columns() == 0) && (p->adaptation_final_columns() == 0))
              continue;
            std::vector<std::string> chain_trace_names, chain_final_names;
            p->adaptation_names(chain_trace_names, chain_final_names);
            add_missing_names(trace_names, chain_trace_names);
            add_missing_names(final_names, chain_final_names);
          }
          arma::mat trace_transposed(trace_names.size(), total_rows);
          arma::mat final_transposed(final_names.size(), particles.size());
          trace_transposed.fill(arma::datum::nan);
          final_transposed.fill(arma::datum::nan);
          size_t column_offset = 0;
          for (size_t i=0; i<particles.size(); ++i)
          {
            const size_t rows = particles[i]->length();
            const size_t trace_columns = particles[i]->adaptation_trace_columns(), final_columns = particles[i]->adaptation_final_columns();
            std::vector<std::string> chain_trace_names, chain_final_names;
            if ((trace_columns > 0) || (final_columns > 0))
              particles[i]->adaptation_names(chain_trace_names, chain_final_names);
            if ((trace_columns > 0) && (rows > 0))
            {
              arma::mat chain_trace(trace_columns, rows);
              if (particles[i]->fill_adaptation_trace_transposed(chain_trace, 0)!=rows)
                ilike::stop("SMCOutput::write_to_file: a chain's adaptation trace does not match its stored points.");
              const std::vector<size_t> positions = positions_of_names(chain_trace_names, trace_names);
              for (size_t c=0; c<trace_columns; ++c)
                trace_transposed(positions[c], arma::span(column_offset, column_offset + rows - 1)) = chain_trace.row(c);
            }
            if (final_columns > 0)
            {
              arma::mat chain_final(final_columns, 1);
              particles[i]->fill_adaptation_final(chain_final, 0);
              const std::vector<size_t> positions = positions_of_names(chain_final_names, final_names);
              for (size_t c=0; c<final_columns; ++c)
                final_transposed(positions[c], i) = chain_final(c, 0);
            }
            column_offset += rows;
          }
          h5_write_mat_transposed(iter_grp, "adaptation_trace", trace_transposed);
          h5_write_mat_transposed(iter_grp, "adaptation_final", final_transposed);
          auto root = hf.getGroup("/");
          h5_set_str_attr(root, "adaptation_trace_names", trace_names);
          h5_set_str_attr(root, "adaptation_final_names", final_names);
        }
      }

      // per-iteration diagnostics (nuts; C212): a row for each stored point,
      // aligned with vector_points
      {
        const auto &particles = this->all_particles[deque_index].particles;
        const MoveOutput* first = NULL;
        for (auto &p : particles)
        {
          if (p->diagnostics_columns() > 0)
          {
            first = p.get();
            break;
          }
        }
        if ( (first!=NULL) && !this->all_particles[deque_index].is_flat() )
        {
          size_t columns = first->diagnostics_columns();
          size_t total_rows = 0;
          for (auto &p : particles)
            total_rows += p->length();
          arma::mat transposed(columns, total_rows, arma::fill::zeros);
          size_t column_offset = 0;
          for (size_t i=0; i<particles.size(); ++i)
          {
            if (particles[i]->diagnostics_columns()!=columns)
              ilike::stop("SMCOutput::write_to_file: not every chain has the same diagnostics.");
            size_t rows = particles[i]->fill_diagnostics_transposed(transposed, column_offset);
            if (rows!=particles[i]->length())
              ilike::stop("SMCOutput::write_to_file: a chain's diagnostics do not match its stored points.");
            column_offset += rows;
          }
          h5_write_mat_transposed(iter_grp, "diagnostics", transposed);
          std::vector<std::string> names;
          first->diagnostics_names(names);
          auto root = hf.getGroup("/");
          h5_set_str_attr(root, "diagnostics_names", names);
        }
        // (C528, C534) the records moves left: PDMP skeletons (rows which,
        // iteration, time, kind, x, v) and Langevin gradients (which,
        // iteration, x, g), which the chain's (or particle's) number; root
        // attributes list each kind's variables
        if (!this->all_particles[deque_index].is_flat())
        {
          std::vector<std::string> names, skeleton_variables, gradient_variables, tgradient_variables;
          for (auto &p : particles)
            p->record_names(names);
          for (const std::string &name : names)
          {
            if (name.compare(0, 9, "skeleton_") == 0)
              skeleton_variables.push_back(name.substr(9));
            else if (name.compare(0, 9, "gradient_") == 0)
              gradient_variables.push_back(name.substr(9));
            else if (name.compare(0, 10, "tgradient_") == 0) // (C597) on a transformed scale
              tgradient_variables.push_back(name.substr(10));
            std::vector<double> all;
            size_t width = 0;
            for (size_t i=0; i<particles.size(); ++i)
            {
              std::vector<double> rows;
              size_t own_width = 0;
              size_t n = particles[i]->fill_record(name, rows, own_width);
              if (n == 0)
                continue;
              width = own_width;
              for (size_t r=0; r<n; ++r)
              {
                all.push_back(double(i + 1));
                all.insert(all.end(), rows.begin() + r*own_width, rows.begin() + (r + 1)*own_width);
              }
            }
            if (width == 0)
              continue;
            arma::mat transposed(all.data(), width + 1, all.size()/(width + 1));
            h5_write_mat_transposed(iter_grp, name, transposed);
          }
          auto root = hf.getGroup("/");
          if (!skeleton_variables.empty())
            h5_set_str_attr(root, "skeleton_variables", skeleton_variables);
          if (!gradient_variables.empty())
            h5_set_str_attr(root, "gradient_variables", gradient_variables);
          if (!tgradient_variables.empty())
            h5_set_str_attr(root, "tgradient_variables", tgradient_variables);
        }
      }

      // (dev/plan.md 3.22 U9 R2) the sign of each stored point (signed
      // pseudo-marginal MCMC), aligned with vector_points
      {
        // (decided from the first particle: all have the same factors, so
        // that other runs pay one call per generation, not one per particle)
        const auto &particles = this->all_particles[deque_index].particles;
        const Particles &generation = this->all_particles[deque_index];
        if (generation.is_flat() && (generation.flat_signs.n_elem > 0))
          h5_write_vec(iter_grp, "signs", generation.flat_signs);
        bool any = !particles.empty() && particles[0]->records_signs();
        if (any && !generation.is_flat())
        {
          std::vector<double> signs;
          for (auto &p : particles)
          {
            size_t rows = p->fill_signs(signs);
            if (rows != p->length())
              ilike::stop("SMCOutput::write_to_file: a chain's signs do not match its stored points.");
          }
          h5_write_vec(iter_grp, "signs", arma::colvec(signs));
        }
      }

      // weights
      h5_write_vec(iter_grp, "normalised_log_weights",
                   this->all_particles[deque_index].normalised_log_weights);
      h5_write_vec(iter_grp, "unnormalised_log_weights",
                   this->all_particles[deque_index].unnormalised_log_weights);
      // (generalised-bayes.md GB-16b) the weights before this generation's
      // reweighting: those of its points at the previous target, where a moved
      // generation's factor records are (continue_SMC without stored simulations)
      if (this->all_particles[deque_index].previous_normalised_log_weights.n_elem ==
          this->all_particles[deque_index].normalised_log_weights.n_elem)
        h5_write_vec(iter_grp, "previous_normalised_log_weights",
                     this->all_particles[deque_index].previous_normalised_log_weights);
      // (TW5) with a look-ahead, the generation approximates the filtering
      // distribution times H_t: its filtering weights are W_t / H_t
      {
        const Particles &generation = this->all_particles[deque_index];
        if ((generation.lookahead_log_values.n_elem > 0) &&
            (generation.lookahead_log_values.n_elem == generation.unnormalised_log_weights.n_elem))
          h5_write_vec(iter_grp, "filtering_log_weights",
                       arma::colvec(generation.unnormalised_log_weights - generation.lookahead_log_values));
      }
      
      // ancestor_index from previous iteration's ancestor_variables
      if (deque_index > 0)
      {
        const auto& av = this->all_particles[deque_index-1].ancestor_variables;
        std::vector<size_t> ai(av.begin(), av.end());
        h5_write_intvec(iter_grp, "ancestor_index", ai);
      }
      else
      {
        h5_write_intvec(iter_grp, "ancestor_index", {});
      }
      
      // nested factor outputs: each creates its own output.h5 in a subdirectory
      // (skipped when the algorithm was asked not to write them)
      if (this->estimator->write_factor_output)
      {
      // (C2250) a particle without factor outputs writes nothing: without
      // this, a generation whose outputs the moves took would be left out of
      // the files with no message
      if (this->all_particles[deque_index].factors_handed_over)
        ilike::stop("SMC output: the factor outputs of iteration " + std::to_string(iteration + 1) + " cannot be written, because the MCMC moves have already passed them on to the next iteration's particles (internal error).");
      // (generalised-bayes.md GB-16) the factors are told when this is the
      // run's final generation (after terminate(), the last one stored)
      const bool final_generation = this->run_terminated && (distance_from_end == 0);
      if (final_generation)
        this->estimator->set_factors_writing_final_generation(true);
      std::string smc_iteration_directory = directory_name + "/iteration" + std::to_string(iteration+1);
      if (!directory_exists(smc_iteration_directory))
      {
        make_directory(smc_iteration_directory);
      }
      Particles &generation = this->all_particles[deque_index];
      if (generation.is_flat())
      {
        // as write_factors would have written for each particle
        if (generation.flat_record_writer!=NULL)
        {
          // each particle's stored points in turn (one for importance
          // sampling, a chain's stored states after MCMC moves), all under
          // the particle's index
          arma::rowvec lengths = generation.get_output_lengths();
          size_t row = 0;
          for (size_t i = 0; i<generation.size(); ++i)
          {
            std::string particle_index = std::to_string(i);
            for (size_t j = 0; j<size_t(lengths[i]); ++j, ++row)
              generation.flat_record_writer->write_compact_values(smc_iteration_directory,
                                                                  particle_index,
                                                                  generation.flat_points.extras_of(row));
          }
        }
        else if (generation.flat_factor_variables.size()==generation.size())
        {
          for (size_t i = 0; i<generation.size(); ++i)
            generation.flat_factor_variables[i]->write_to_file(smc_iteration_directory,
                                                              std::to_string(i));
        }
        else if (generation.size()>0)
        {
          ilike::stop("SMCOutput::write_to_file: the factor outputs of this generation were not kept.");
        }
      }
      for (size_t i = 0;
           i<generation.particles.size();
           ++i)
      {
        generation.particles[i]->write_factors(smc_iteration_directory,
                                               std::to_string(i));
      }
      // (GB-16: the flag stays up until the records are flushed, below)
      }
      
      this->close_ofstreams(deque_index);
      if (this->run_terminated && (distance_from_end == 0) && this->estimator->write_factor_output)
        this->estimator->set_factors_writing_final_generation(false); // (GB-16)
    }
  }
  
  this->iteration_written_to_file = this->smc_iteration;
  // the algorithm's per-step records (esjd tuning, SMC^2's exchange step):
  // appended to the same file, then dropped from memory
  this->estimator->write_step_records(hf);
}

void SMCOutput::close_ofstreams()
{
  // HDF5 file stays open across iterations; reset at algorithm end (the
  // appends still held written first, C367).
  this->estimator->flush_h5_buffer();
  this->estimator->flush_flat_records(); // (GB-16)
  this->estimator->h5_file.reset();
  
  for (auto i = this->all_particles.begin();
       i!=this->all_particles.end();
       ++i)
  {
    i->close_ofstreams();
  }
}

void SMCOutput::close_ofstreams(size_t deque_index)
{
  // Keep HDF5 file open; only close particles' nested outputs.
  this->all_particles[deque_index].close_ofstreams();
}

void SMCOutput::increment_smc_iteration()
{
  this->smc_iteration = this->smc_iteration + 1;
}

void SMCOutput::decrement_smc_iteration()
{
  this->smc_iteration = this->smc_iteration - 1;
}

void SMCOutput::print(std::ostream &os) const
{
  os << "all_particles" << std::endl << "(" << std::endl;
  GenerationStore::const_iterator it = this->all_particles.begin();
  for (it=this->all_particles.begin();it!=this->all_particles.end();++it)
  {
    if (it==this->all_particles.begin())
      os << *it;
    else
      os << std::endl << "," << std::endl << *it;
  }
  os << std::endl << ")" << std::endl;
  
  os << "all_proposed" << std::endl << "(" << std::endl;
  for (it=this->all_proposed.begin();it!=this->all_proposed.end();++it)
  {
    if (it==this->all_proposed.begin())
      os << *it;
    else
      os << std::endl << "," << std::endl << *it;
  }
  os << std::endl << ")" << std::endl;
  
}

// Adaptive summary (dev/plan.md 2.6a): only when smcfixed, where the adaptive
// part leaves log_likelihood as the smcfixed part set it.
int SMCOutput::adaptive_summary_size() const
{
  // smcfixed: the adaptive part leaves log_likelihood as the smcfixed part
  // set it. An importance sampler reweighted at the caller's target (the ABC
  // likelihood under a tolerance sequence): its single flat generation's
  // summaries — the number of values per point s, then each point's s
  // values, its previous target and its previous normalised log weight —
  // from which smcadaptive_from_summary computes the log normalising
  // constant at a trial target exactly as the reweighting would
  // (ImportanceSampler::evaluate_smcadaptive_part_given_smcfixed_smc with
  // weight_from_summaries_if_possible, update_weights and
  // calculate_log_normalising_constant).
  if (this->estimator->smcfixed_flag)
    return 1;
  if (!this->estimator->reweights_at_caller_target() || (this->all_particles.size() != 1))
    return -1;
  const Particles &generation = this->all_particles.back();
  size_t N = generation.size();
  if (!generation.is_flat() || (generation.adaptive_summary_state != 1) ||
      (generation.adaptive_summary_evaluator == NULL) ||
      (generation.adaptive_previous_targets.n_elem != N) ||
      (generation.previous_normalised_log_weights.n_elem != N))
    return -1;
  return int(1 + generation.adaptive_summaries.n_rows*N + 2*N);
}

void SMCOutput::adaptive_summary(double *values) const
{
  if (this->estimator->smcfixed_flag)
  {
    values[0] = this->log_likelihood;
    return;
  }
  const Particles &generation = this->all_particles.back();
  size_t N = generation.size();
  size_t s = generation.adaptive_summaries.n_rows;
  values[0] = double(s);
  std::copy(generation.adaptive_summaries.memptr(), generation.adaptive_summaries.memptr() + s*N, values + 1);
  std::copy(generation.adaptive_previous_targets.memptr(), generation.adaptive_previous_targets.memptr() + N, values + 1 + s*N);
  std::copy(generation.previous_normalised_log_weights.memptr(), generation.previous_normalised_log_weights.memptr() + N, values + 1 + s*N + N);
}

double SMCOutput::smcadaptive_from_summary(const double *values,
                                           const Parameters &parameters) const
{
  if (this->estimator->smcfixed_flag)
    return values[0];
  // this output's own generation supplies the evaluator (factor variables of
  // the inner sampler's factors) and the index; the numbers come from values
  const Particles &generation = this->all_particles.back();
  const FactorVariables* evaluator = generation.adaptive_summary_evaluator;
  const Index* index = generation.adaptive_summary_index;
  size_t N = generation.size();
  size_t s = size_t(values[0]);
  const double *summaries = values + 1;
  const double *previous_targets = values + 1 + s*N;
  const double *previous_weights = values + 1 + s*N + N;
  arma::colvec weights(N);
  std::vector<double> targets(N);
  if (N > 0)
    evaluator->smcadaptive_from_summaries(index, summaries, s, N, parameters, targets.data());
  for (size_t i = 0; i < N; ++i)
  {
    double a = targets[i];
    if (a==-arma::datum::inf)
      weights[i] = -arma::datum::inf;
    else
      weights[i] = a - previous_targets[i];
  }
  // as Particles::update_weights and calculate_log_normalising_constant
  arma::colvec previous(const_cast<double*>(previous_weights), N, false, true);
  arma::colvec unnormalised = previous + weights;
  return log_sum_exp(unnormalised);
}

// (C2840, C3190; AL-1) called by a move that has dropped this output's
// particle, just before the output is destroyed: its generations' particle
// objects to its sampler (SMC::keep_dropped_generations), which keeps them
// or leaves them here to be freed; their pointers to the generation before
// are cleared or overwritten when they are used again. A flat or compacted
// generation has no objects.
void SMCOutput::give_objects_for_reuse()
{
  if ((this->estimator == NULL) || this->all_particles.empty())
    return;
  Particles &latest = this->all_particles.back();
  if (latest.is_flat() || latest.particles.empty())
    return;
  std::vector<std::unique_ptr<MoveOutput>>* previous = NULL;
  if (this->all_particles.size() >= 2)
  {
    Particles &before = *(this->all_particles.end() - 2);
    if (!before.is_flat() && !before.particles.empty())
      previous = &before.particles;
  }
  this->estimator->keep_dropped_generations(latest.particles, previous);
}

bool SMCOutput::repoint_estimator(LikelihoodEstimator* estimator_in)
{
  // compacted or flat generations are repointed to its factors; a rich one
  // (a filter that follows the caller's target keeps its last generation,
  // dev/efficiency.md item 3) has each particle repointed to it: its factor
  // variables, the schedule variables its parameters share with the filter's
  // sequencer, and its proposal lists
  SMC* smc = dynamic_cast<SMC*>(estimator_in);
  if (smc == NULL)
    return false;
  if (smc == this->estimator)
    return true; // (already its: made by it, or repointed to it)
  ParticleHome home;
  home.factors = smc->factors.get();
  home.schedule = &smc->sequencer.schedule_parameters;
  home.proposals_to_transform_for = &smc->proposals_to_transform_for;
  home.proposals_to_find_gradient_for = &smc->proposals_to_find_gradient_for;
  if (const SMCMCMCMove* sampler = dynamic_cast<const SMCMCMCMove*>(smc))
    home.mcmc = sampler->get_moves(); // (C2370)
  for (auto g = this->all_particles.begin(); g != this->all_particles.end(); ++g)
  {
    if (g->particles.size() > 0)
    {
      if (!g->repoint_rich_to(home))
        return false;
    }
    else if (!g->repoint_flat_to(smc->factors.get(), smc->get_weighting_index()))
      return false;
  }
  for (auto g = this->all_proposed.begin(); g != this->all_proposed.end(); ++g)
  {
    if (g->size() > 0)
      return false;
  }
  this->estimator = smc;
  return true;
}


const Particles& SMCOutput::stored_generation(size_t g) const
{
  if (this->compacted)
    ilike::stop("SMCOutput::stored_generation: the run's generations were compacted (internal error).");
  if (g >= this->all_particles.size())
    ilike::stop("SMCOutput::stored_generation: generation " + std::to_string(g) + " was not stored (internal error).");
  return this->all_particles[g];
}
}
