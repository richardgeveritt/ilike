#include <cmath>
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

static bool same_value(double a, double b)
{
  if (std::isnan(a) || std::isnan(b))
    return std::isnan(a) && std::isnan(b);
  return a == b;
}

LikelihoodEstimatorOutput* replay_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor)
{
  const std::string named = who + ": factor " + std::to_string(factor + 1);
  if (!original.drawn_seed_known)
    Rcpp::stop(named + "'s estimate has no record of the random numbers it was drawn from, so it cannot be carried to the "
               "move's sampler (an estimate restored from a summary, or of a kind the move does not take).");
  size_t* counter = estimator->get_seed_pointer();
  if (counter == NULL)
    Rcpp::stop(named + ": its estimator has no seed counter.");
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
  LikelihoodEstimatorOutput* output = estimator->initialise(parameters);
  output->simulate(parameters);
  output->evaluate(parameters);
  output->write_to_file_flag = false;
  *counter = saved;
  if (smc != NULL)
    smc->set_chunk_size(saved_chunk_size);
  if (!output->drawn_seed_known || (output->drawn_seeds_used != original.drawn_seeds_used) ||
      !same_value(output->log_likelihood, original.log_likelihood) || (output->sign != original.sign))
  {
    const double got = output->log_likelihood;
    delete output;
    Rcpp::stop(named + ": its estimate drawn again from the same seed is not the same (log " + std::to_string(got) + " against " +
               std::to_string(original.log_likelihood) + "), so its random numbers do not come from its seed counter alone; the move "
               "needs the same random numbers on both sides.");
  }
  return output;
}

static VectorFactorVariables* factor_variables_of(const Particle &particle, const std::string &who)
{
  VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (variables == NULL)
    Rcpp::stop(who + ": the model's factors are needed as a list of outputs.");
  return variables;
}

void replay_factor(Particle &target, const Particle &source, size_t factor, const std::string &who)
{
  VectorFactorVariables* to = factor_variables_of(target, who);
  VectorFactorVariables* from = factor_variables_of(source, who);
  const LikelihoodEstimatorOutput* original = estimate_of(from->get_output(factor));
  if (original == NULL)
    Rcpp::stop(who + ": factor " + std::to_string(factor + 1) + " has no estimate to carry.");
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(to->get_factors());
  if (factors == NULL)
    Rcpp::stop(who + ": the model's factors are needed as a list.");
  LikelihoodEstimator* outer = factors->get_likelihood_estimator(factor);
  LikelihoodEstimator* inner = estimator_of(outer);
  LikelihoodEstimatorOutput* replayed = replay_estimate(inner, target.parameters, *original, who, factor);
  LikelihoodEstimatorOutput* current = to->get_output(factor);
  AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(current);
  if (outer != inner)
  {
    if (annealed == NULL)
    {
      delete replayed;
      Rcpp::stop(who + ": factor " + std::to_string(factor + 1) + "'s output is not of its annealed estimator.");
    }
    annealed->set_inner_output(replayed);
    annealed->reweight_from_inner(target.parameters);
  }
  else
    to->put_back_output(factor, std::unique_ptr<LikelihoodEstimatorOutput>(replayed));
}

}
