#include <cmath>
#include "hooks.h"
#include "estimate_replay.h"

#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "annealed_likelihood_estimator.h"
#include "annealed_likelihood_estimator_output.h"
#include "particle.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"
#include "smc.h"
#include "smc_output.h"
#include "importance_sampler.h"
#include "particle_filter.h"
#include "smc_mcmc_move.h"
#include "density_likelihood_estimator.h"
#include "ensemble_kalman_filter.h"
#include "unnormalised_normaliser_estimator.h"

namespace ilike
{

const LikelihoodEstimatorOutput* estimate_of(const LikelihoodEstimatorOutput* output)
{
  const AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(output);
  return (annealed != NULL) ? annealed->get_inner_output() : output;
}

LikelihoodEstimator* estimator_of(LikelihoodEstimator* estimator)
{
  AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator);
  return (annealed != NULL) ? annealed->get_inner_estimator() : estimator;
}

void check_estimate_kind(LikelihoodEstimator* outer, const std::string &named)
{
  LikelihoodEstimator* estimator = estimator_of(outer);
  // (C382) an estimate that may be negative (signed pseudo-marginal) is
  // taken: the chain's target is |phi Zhat q| with the sign a function of the
  // state; the samplers weight by |Zhat| and the replay compares signs
  const UnnormalisedNormaliserEstimator* normaliser = dynamic_cast<const UnnormalisedNormaliserEstimator*>(estimator);
  if ((normaliser != NULL) && normaliser->tempered())
    ilike::stop(named + "is an estimated normalising constant under data tempering, whose replicates are drawn as they enter "
               "the target; not available with this move yet.");
  // (GB6) and a scoring rule's correlated block-Poisson estimate
  const DensityLikelihoodEstimator* debiased = dynamic_cast<const DensityLikelihoodEstimator*>(estimator);
  if ((debiased != NULL) && debiased->carries_seeds())
    ilike::stop(named + "is a correlated block-Poisson estimate of a scoring rule, which carries its blocks' seeds between "
               "iterations; not available with this move yet (block_poisson(…, correlated = false) is).");
  if ((normaliser != NULL) && normaliser->carries_seeds())
    ilike::stop(named + "is a correlated block-Poisson estimate, which carries its blocks' seeds between iterations; not available "
               "with this move yet (block_poisson(…, correlated = false) is).");
  // (C2: the kinds whose output keeps its estimate when evaluated again: a
  // finished run of an importance sampler, particle filter or SMC sampler
  // (SMCOutput::estimate_complete), and a synthetic likelihood, whose
  // evaluation reads only its stored simulations)
  const SMC* smc = dynamic_cast<const SMC*>(estimator);
  const bool kind_known = (dynamic_cast<const ImportanceSampler*>(estimator) != NULL) ||
                          (dynamic_cast<const ParticleFilter*>(estimator) != NULL) ||
                          (dynamic_cast<const SMCMCMCMove*>(estimator) != NULL) ||
                          (dynamic_cast<const DensityLikelihoodEstimator*>(estimator) != NULL) ||
                          (dynamic_cast<const EnsembleKalmanFilter*>(estimator) != NULL) || (normaliser != NULL);
  if (!kind_known)
    ilike::stop(named + "is an estimate of a kind the move does not take yet: it takes estimates by importance sampling, "
               "particle filters, SMC samplers, ensemble Kalman filters, synthetic likelihoods and estimated normalising constants.");
  // (C382) an ensemble Kalman filter whose members' random numbers are
  // carried between iterations (correlated = …) draws from them, not from
  // its seed counter alone
  const EnsembleKalman* enk = dynamic_cast<const EnsembleKalman*>(estimator);
  if ((enk != NULL) && enk->correlated)
    ilike::stop(named + "is a correlated estimate (correlated = …), which carries its own random numbers; "
               "not available with this move yet.");
  if ((smc != NULL) && (smc->crank_nicolson_sd > 0.0))
    ilike::stop(named + "is a correlated estimate (correlated = crank_nicolson(…)), which carries its own random numbers; "
               "not available with this move yet.");
}

std::vector<size_t> estimated_factors_of(const Particle &particle, const std::string &who)
{
  std::vector<size_t> estimated;
  if (particle.factor_variables == NULL)
    return estimated;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return estimated;
  for (size_t f = 0; f < factors->number_of_likelihood_estimators(); ++f)
  {
    LikelihoodEstimator* outer = factors->get_likelihood_estimator(f);
    if ((outer == NULL) || !outer->value_is_estimated())
      continue;
    check_estimate_kind(outer, who + ": factor " + std::to_string(f + 1) + " ");
    estimated.push_back(f);
  }
  return estimated;
}

static bool same_value(double a, double b)
{
  if (std::isnan(a) || std::isnan(b))
    return std::isnan(a) && std::isnan(b);
  if (!std::isfinite(a) || !std::isfinite(b))
    return a == b;
  // (C3: equal up to rounding: a run following the caller's target and a
  // fixed run take the log of the mean weight by different routes)
  return std::fabs(a - b) <= 1e-10*(1.0 + std::fabs(a));
}

LikelihoodEstimatorOutput* replay_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor, const Parameters* original_parameters)
{
  // (C3) where the comparison is made: the original's parameters (an
  // estimate weighted again along a parameter sequence has a value at each
  // of its values; the replay is compared at the original's, then evaluated
  // at the target's)
  const Parameters &compared_at = (original_parameters != NULL) ? *original_parameters : parameters;
  const std::string named = who + ": factor " + std::to_string(factor + 1);
  if (!original.drawn_seed_known)
    ilike::stop(named + "'s estimate has no record of the random numbers it was drawn from, so it cannot be carried to the "
               "move's sampler (an estimate restored from a summary, or of a kind the move does not take).");
  size_t* counter = estimator->get_seed_pointer();
  if (counter == NULL)
    ilike::stop(named + ": its estimator has no seed counter.");
  const size_t saved = *counter;
  *counter = original.drawn_seed;
  // (an SMC estimator's run is made in chunks, each with its own stream:
  // the same chunk size as the original's, which early rejection makes
  // smaller, gives the same streams)
  SMC* smc = dynamic_cast<SMC*>(estimator);
  const SMCOutput* original_run = dynamic_cast<const SMCOutput*>(&original);
  const size_t saved_chunk_size = (smc != NULL) ? smc->get_chunk_size() : 0;
  if ((smc != NULL) && (original_run != NULL) && (original_run->drawn_chunk_size > 0))
    smc->set_chunk_size(original_run->drawn_chunk_size);
  // (a particle filter's or SMC sampler's run goes on when it is evaluated,
  // from a seed of its own: that part from that seed)
  // ((C382) any estimate whose run goes on at evaluation records it)
  const bool two_parts = original.drawn_run_seed_known;
  // ((C382) and the generator's state, for an estimate that draws from it
  // as a running stream; restored afterwards)
  RandomNumberGenerator* stream = estimator->get_rng_pointer();
  const bool streams = (stream != NULL) && original.drawn_stream_known;
  RandomNumberGenerator saved_stream;
  if (streams)
  {
    saved_stream = *stream;
    *stream = original.drawn_stream;
  }
  LikelihoodEstimatorOutput* output = estimator->initialise(parameters);
  output->simulate(parameters);
  if (two_parts)
    *counter = original.drawn_run_seed;
  if (streams && original.drawn_run_stream_known)
    *stream = original.drawn_run_stream;
  output->evaluate(compared_at);
  output->write_to_file_flag = false;
  *counter = saved;
  if (streams)
    *stream = saved_stream;
  // (the original's value at the same parameters: evaluated again, which
  // for a finished estimate keeps its value and for one following the
  // caller's target weights its points again, drawing nothing)
  std::unique_ptr<LikelihoodEstimatorOutput> original_there(original.duplicate());
  original_there->evaluate(compared_at);
  if (smc != NULL)
    smc->set_chunk_size(saved_chunk_size);
  const bool same_seeds = two_parts ? (output->drawn_run_seed_known && (output->drawn_run_seeds_used == original.drawn_run_seeds_used))
                                    : (output->drawn_seeds_used == original.drawn_seeds_used);
  if (!output->drawn_seed_known || !same_seeds ||
      !same_value(output->log_likelihood, original_there->log_likelihood) || (output->sign != original_there->sign))
  {
    const double got = output->log_likelihood;
    delete output;
    ilike::stop(named + ": its estimate drawn again from the same seed is not the same (log " + std::to_string(got) + " against " +
               std::to_string(original_there->log_likelihood) + "), so its random numbers do not come from its seed counter alone; the move "
               "needs the same random numbers on both sides.");
  }
  if (original_parameters != NULL)
    output->evaluate(parameters);
  return output;
}

LikelihoodEstimatorOutput* redraw_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor)
{
  const std::string named = who + ": factor " + std::to_string(factor + 1);
  if (!original.drawn_seed_known)
    ilike::stop(named + "'s estimate has no record of the random numbers it was drawn from, so it cannot be drawn again at "
               "other parameters from the same ones.");
  size_t* counter = estimator->get_seed_pointer();
  if (counter == NULL)
    ilike::stop(named + ": its estimator has no seed counter.");
  const size_t saved = *counter;
  *counter = original.drawn_seed;
  SMC* smc = dynamic_cast<SMC*>(estimator);
  const SMCOutput* original_run = dynamic_cast<const SMCOutput*>(&original);
  const size_t saved_chunk_size = (smc != NULL) ? smc->get_chunk_size() : 0;
  if ((smc != NULL) && (original_run != NULL) && (original_run->drawn_chunk_size > 0))
    smc->set_chunk_size(original_run->drawn_chunk_size);
  const bool two_parts = original.drawn_run_seed_known;
  RandomNumberGenerator* stream = estimator->get_rng_pointer();
  const bool streams = (stream != NULL) && original.drawn_stream_known;
  RandomNumberGenerator saved_stream;
  if (streams)
  {
    saved_stream = *stream;
    *stream = original.drawn_stream;
  }
  LikelihoodEstimatorOutput* output = NULL;
  try
  {
    output = estimator->initialise(parameters);
    output->simulate(parameters);
    if (two_parts)
      *counter = original.drawn_run_seed;
    if (streams && original.drawn_run_stream_known)
      *stream = original.drawn_run_stream;
    output->evaluate(parameters);
  }
  catch (...)
  {
    *counter = saved;
    if (streams)
      *stream = saved_stream;
    if (smc != NULL)
      smc->set_chunk_size(saved_chunk_size);
    delete output;
    throw;
  }
  output->write_to_file_flag = false;
  *counter = saved;
  if (streams)
    *stream = saved_stream;
  if (smc != NULL)
    smc->set_chunk_size(saved_chunk_size);
  return output;
}

static VectorFactorVariables* factor_variables_of(const Particle &particle, const std::string &who)
{
  VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (variables == NULL)
    ilike::stop(who + ": the model's factors are needed as a list of outputs.");
  return variables;
}

// the output of factor f of target replaced by `replayed` (an estimate of
// f's estimator, or of the one inside an annealed one), evaluated there
static void put_estimate(Particle &target, VectorFactorVariables* to, LikelihoodEstimator* outer, LikelihoodEstimator* inner,
                         LikelihoodEstimatorOutput* replayed, size_t factor, const std::string &who)
{
  LikelihoodEstimatorOutput* current = to->get_output(factor);
  AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(current);
  if (outer != inner)
  {
    if (annealed == NULL)
    {
      delete replayed;
      ilike::stop(who + ": factor " + std::to_string(factor + 1) + "'s output is not of its annealed estimator.");
    }
    annealed->set_inner_output(replayed);
    annealed->reweight_from_inner(target.parameters);
  }
  else
    to->put_back_output(factor, std::unique_ptr<LikelihoodEstimatorOutput>(replayed));
}

void redraw_factor(Particle &target, const LikelihoodEstimatorOutput &original, size_t factor, const std::string &who)
{
  VectorFactorVariables* to = factor_variables_of(target, who);
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(to->get_factors());
  if (factors == NULL)
    ilike::stop(who + ": the model's factors are needed as a list.");
  LikelihoodEstimator* outer = factors->get_likelihood_estimator(factor);
  LikelihoodEstimator* inner = estimator_of(outer);
  put_estimate(target, to, outer, inner, redraw_estimate(inner, target.parameters, original, who, factor), factor, who);
}

arma::colvec seed_record(const LikelihoodEstimatorOutput &output, const std::string &who, size_t factor)
{
  const std::string named = who + ": factor " + std::to_string(factor + 1);
  if (!output.drawn_seed_known)
    ilike::stop(named + "'s estimate has no record of the random numbers it was drawn from, so they cannot be held through the "
               "transition's bridges.");
  if (output.drawn_stream_known || output.drawn_run_stream_known)
    ilike::stop(named + "'s estimate also draws from a running generator (as the ensemble Kalman filter does), which cannot "
               "be held through the transition's bridges yet.");
  // (each seed as its two 32-bit halves: the counters are 64-bit and
  // reach far beyond 2^53, which a double holds exactly)
  const SMCOutput* run = dynamic_cast<const SMCOutput*>(&output);
  const uint64_t seed = output.drawn_seed, run_seed = output.drawn_run_seed;
  arma::colvec record(6);
  record(0) = double(seed >> 32);
  record(1) = double(seed & 0xffffffffULL);
  record(2) = output.drawn_run_seed_known ? 1.0 : 0.0;
  record(3) = double(run_seed >> 32);
  record(4) = double(run_seed & 0xffffffffULL);
  record(5) = (run != NULL) ? double(run->drawn_chunk_size) : 0.0;
  return record;
}

LikelihoodEstimatorOutput* redraw_from_record(LikelihoodEstimator* estimator, const Parameters &parameters,
                                              const arma::colvec &record, const std::string &who, size_t factor)
{
  if (record.n_elem != 6)
    ilike::stop(who + ": factor " + std::to_string(factor + 1) + "'s record of random numbers is not of the expected form.");
  std::unique_ptr<LikelihoodEstimatorOutput> original(estimator->initialise(parameters));
  original->write_to_file_flag = false;
  original->drawn_seed = size_t((uint64_t(record(0)) << 32) | uint64_t(record(1)));
  original->drawn_seed_known = true;
  original->drawn_run_seed_known = (record(2) != 0.0);
  original->drawn_run_seed = size_t((uint64_t(record(3)) << 32) | uint64_t(record(4)));
  SMCOutput* run = dynamic_cast<SMCOutput*>(original.get());
  if (run != NULL)
    run->drawn_chunk_size = size_t(record(5));
  return redraw_estimate(estimator, parameters, *original, who, factor);
}

void redraw_factor_from_record(Particle &target, const arma::colvec &record, size_t factor, const std::string &who)
{
  VectorFactorVariables* to = factor_variables_of(target, who);
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(to->get_factors());
  if (factors == NULL)
    ilike::stop(who + ": the model's factors are needed as a list.");
  LikelihoodEstimator* outer = factors->get_likelihood_estimator(factor);
  LikelihoodEstimator* inner = estimator_of(outer);
  put_estimate(target, to, outer, inner, redraw_from_record(inner, target.parameters, record, who, factor), factor, who);
}

void replay_factor(Particle &target, const Particle &source, size_t factor, const std::string &who)
{
  VectorFactorVariables* to = factor_variables_of(target, who);
  VectorFactorVariables* from = factor_variables_of(source, who);
  const LikelihoodEstimatorOutput* original = estimate_of(from->get_output(factor));
  if (original == NULL)
    ilike::stop(who + ": factor " + std::to_string(factor + 1) + " has no estimate to carry.");
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(to->get_factors());
  if (factors == NULL)
    ilike::stop(who + ": the model's factors are needed as a list.");
  LikelihoodEstimator* outer = factors->get_likelihood_estimator(factor);
  LikelihoodEstimator* inner = estimator_of(outer);
  LikelihoodEstimatorOutput* replayed = replay_estimate(inner, target.parameters, *original, who, factor, &source.parameters);
  put_estimate(target, to, outer, inner, replayed, factor, who);
}

}
