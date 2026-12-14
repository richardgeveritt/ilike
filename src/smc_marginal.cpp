#include <numeric>
#include "smc_marginal.h"
#include "smc_mcmc_move.h"
#include "smc_output.h"
#include "smc_criterion.h"
#include "smc_termination.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "sequential_smc_worker.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "vector_factors.h"
#include "factor_variables.h"
#include "independent_proposal_kernel.h"
#include "chunk_parallel.h"

namespace ilike
{
SMCMarginal::SMCMarginal()
:SMCGeneric()
{
}

SMCMarginal::SMCMarginal(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         ProposalKernel* kernel_in,
                         SMCCriterion* adaptive_resampling_in,
                         SMCCriterion* adaptive_target_in,
                         size_t number_of_bisections_in,
                         SMCTermination* termination_in,
                         const std::vector<std::string> &sequence_variables_in,
                         const std::vector<std::vector<double>> &schedules_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         Index* without_cancelled_index,
                         const Index* full_index,
                         bool proposal_is_evaluated_in,
                         const std::string &results_name_in)
:SMCGeneric(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, kernel_in, NULL,
            adaptive_resampling_in, adaptive_target_in, number_of_bisections_in, termination_in,
            sequence_variables_in, schedules_in, likelihood_estimators_in, proposal_in,
            without_cancelled_index, full_index, proposal_is_evaluated_in, results_name_in)
{
}

SMCMarginal::SMCMarginal(const SMCMarginal &another)
:SMCGeneric(another)
{
}

SMCMarginal::~SMCMarginal(void)
{
}

void SMCMarginal::operator=(const SMCMarginal &another)
{
  if(this == &another)
    return;
  SMCGeneric::operator=(another);
}

SMC* SMCMarginal::smc_duplicate() const
{
  return( new SMCMarginal(*this));
}

LikelihoodEstimator* SMCMarginal::duplicate() const
{
  return( new SMCMarginal(*this));
}

double SMCMarginal::correct_to_previous_target(SMCOutput* current_state)
{
  Particles &current = current_state->back();
  Particles &previous = *(current_state->end()-2);
  const size_t n = current.size();
  // the mixture's weights: the previous generation's own normalised weights,
  // before its resampling (which only chose the ancestors)
  const arma::colvec &w = previous.normalised_log_weights;
  arma::colvec terms(previous.size());
  arma::colvec c(n);
  for (size_t i = 0; i < n; ++i)
  {
    Particle &particle = current[i]->back();
    // the factors that cancel in the sequence's weights (the prior): here
    // the particles come from the mixture, not the prior, so they are part
    // of π_{t−1}. Evaluated first, in evaluate_new_generation: outside the
    // prior's support the weight is 0 and nothing else is evaluated
    double cancelled = this->cancelled_values[i];
    if (cancelled == -arma::datum::inf)
    {
      particle.previous_target_evaluated = -arma::datum::inf;
      c[i] = -arma::datum::inf;
      continue;
    }
    // the others at the current (previous) target: the schedule holds ν_{t−1}
    double sequence_part = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    particle.previous_target_evaluated = sequence_part;
    for (size_t j = 0; j < previous.size(); ++j)
      terms[j] = w[j] + this->proposal_kernel->evaluate_kernel(particle, previous[j]->back());
    c[i] = current.previous_normalised_log_weights[i] + cancelled + sequence_part - log_sum_exp(terms);
  }
  double log_estimate = log_sum_exp(c);
  if (log_estimate == -arma::datum::inf)
    Rcpp::stop("SMC_marginal: every particle has zero weight at the previous target after the move (the kernel's draws all fall where the target is zero).");
  current.previous_normalised_log_weights = c - log_estimate;
  return log_estimate;
}

}
