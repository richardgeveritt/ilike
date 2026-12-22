#include "coupled_draws.h"
#include "nan_weights.h"
#include "reproject_transformation.h"
#include "model_jump_transformation.h"
#include "importance_sampler.h"
#include <numeric>
#include <random>
#include <algorithm>
#include "smc_mcmc_move.h"
#include "path_cache_transformation.h"
#include "estimate_replay.h"
#include "importance_sampler.h"
#include "symmetric_scan_mcmc.h"
#include "single_point_move_output.h"
#include "adaptive_iterations_mcmc_termination.h"
#include "esjd_adaptor.h"
#include "score_fit_adaptor.h"
#include "filesystem.h"
#include <fstream>
#include "ensemble_factor_variables.h"
#include "chunk_parallel.h"
#include "progress_reporter.h"
#include <sstream>
#include <mutex>
#include <memory>
#include "factors.h"
#include "factor_variables.h"
#include "smc_output.h"
#include "cess_smc_criterion.h"
#include "exact_likelihood_estimator.h"
#include "annealed_likelihood_estimator.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "sequential_smc_worker.h"
#include "mcmc.h"
#include "move_output.h"
#include "standard_mcmc_output.h"
#include "custom_distribution_proposal_kernel.h"
#include "vector_factors.h"
#include "fitted_surrogate_estimator.h"
#include "multifidelity_likelihood_estimator.h"
#include "annealed_likelihood_estimator_output.h"
#include "vector_index.h"
#include "latent_candidates.h"
#include "particle_filter.h"
#include "vector_factor_variables.h"

namespace ilike
{

// The factors in full_index that are not in used_index: those the SMC never
// evaluates because they cancel in its weights (typically the prior, when the
// prior is the initial proposal). Returns NULL if there are none. The caller
// owns the result.
Index* make_cancelled_index(const Index* full_index,
                                   const Index* used_index)
{
  if ( (full_index==NULL) || (used_index==NULL) )
    return NULL;
  std::vector<size_t> cancelled;
  for (auto i=full_index->begin(); i!=full_index->end(); ++i)
  {
    if (std::find(used_index->begin(), used_index->end(), *i)==used_index->end())
      cancelled.push_back(*i);
  }
  if (cancelled.size()==0)
    return NULL;
  return new VectorIndex(cancelled);
}

SMCMCMCMove::SMCMCMCMove()
:SMC()
{
  this->mcmc.reset();
  this->index.reset();
  this->cancelled_index.reset();
}

// Multiple MCMC chains.
SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                         EvaluateLogDistributionPtr evaluate_log_prior_in,
                         const std::vector<Parameters> &initial_points_in,
                         const arma::colvec &log_probabilities_of_initial_values_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in,
     seed_in,
     data_in,
     algorithm_parameters,
     initial_points_in.size(),
     lag_in,
     lag_proposed_in,
     mcmc_in->get_proposals(),
     -1.0,
     false,
     true,
     true,
     transform_proposed_particles,
     results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<LikelihoodEstimator*> likelihood_estimators;
  std::vector<size_t> indices;
  likelihood_estimators.reserve(1);
  likelihood_estimators.push_back(new ExactLikelihoodEstimator(rng_in,
                                                               seed_in,
                                                               data_in,
                                                               evaluate_log_prior_in,
                                                               evaluate_log_likelihood_in,
                                                               true));
  indices.push_back(0);
  this->index.reset(new VectorIndex(indices));
  
  this->factors.reset(new VectorFactors(likelihood_estimators));
  
  this->particle_simulator.reset();
  
  this->initial_particles = initial_points_in;
  this->log_probabilities_of_initial_values = log_probabilities_of_initial_values_in;
  this->proposed_particles_inputted = true;
  
  if (initial_points_in.size()==0)
    Rcpp::stop("SMCMCMCMove::SMCMCMCMove - need more than one initialising point.");

  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  std::string variable_in = "power";
  SMCCriterion* smc_criterion = new CESSSMCCriterion(-1.0);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              25,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  VectorIndex mcmc_index(indices); // set_index copies it
  this->mcmc->set_index(&mcmc_index);
  this->mcmc_at_last_step = true;
}

// Multiple MCMC chains.
SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         Index* without_cancelled_index,
                         Index* full_index,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in,
     seed_in,
     data_in,
     algorithm_parameters,
     number_of_particles_in,
     lag_in,
     lag_proposed_in,
     mcmc_in->get_proposals(),
     -1.0,
     true,
     true,
     true,
     transform_proposed_particles,
     results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  
  this->index.reset(without_cancelled_index);
  
  this->factors.reset(new VectorFactors(likelihood_estimators_in));
  
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));
  
  this->proposed_particles_inputted = false;

  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  std::string variable_in = "power";
  SMCCriterion* smc_criterion = new CESSSMCCriterion(-1.0);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              25,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  if (this->mcmc!=NULL)
    this->mcmc->set_index_if_null(full_index);
  this->cancelled_index.reset(make_cancelled_index(full_index, without_cancelled_index));
  this->mcmc_at_last_step = true;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         const std::vector<Parameters> &initial_points_in,
                         const arma::colvec &log_probabilities_of_initial_values_in,
                         Index* without_cancelled_index,
                         Index* full_index,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in,
     seed_in,
     data_in,
     algorithm_parameters,
     initial_points_in.size(),
     lag_in,
     lag_proposed_in,
     mcmc_in->get_proposals(),
     -1.0,
     false,
     true,
     true,
     transform_proposed_particles,
     results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  
  this->index.reset(without_cancelled_index);
  
  this->factors.reset(new VectorFactors(likelihood_estimators_in));
  
  this->particle_simulator.reset();
  
  this->initial_particles = initial_points_in;
  
  this->log_probabilities_of_initial_values = log_probabilities_of_initial_values_in;
  this->proposed_particles_inputted = true;
  
  if (initial_points_in.size()==0)
    Rcpp::stop("SMCMCMCMove::SMCMCMCMove - need more than one initialising point.");

  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  std::string variable_in = "power";
  SMCCriterion* smc_criterion = new CESSSMCCriterion(-1.0);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              100,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  if (this->mcmc!=NULL)
    this->mcmc->set_index_if_null(full_index);
  this->cancelled_index.reset(make_cancelled_index(full_index, without_cancelled_index));
  this->mcmc_at_last_step = true;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                         EvaluateLogDistributionPtr evaluate_log_prior_in,
                         SimulateDistributionPtr simulate_proposal_in,
                         EvaluateLogDistributionPtr evaluate_log_proposal_in,
                         bool mcmc_at_last_step_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, mcmc_in->get_proposals(), -1.0, true, true, true, transform_proposed_particles, results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  
  IndependentProposalKernel* proposal = new CustomDistributionProposalKernel(simulate_proposal_in,
                                                                             evaluate_log_proposal_in);
  proposal->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<LikelihoodEstimator*> likelihood_estimators;
  std::vector<size_t> indices;
  likelihood_estimators.reserve(1);
  likelihood_estimators.push_back(new ExactLikelihoodEstimator(rng_in,
                                                               seed_in,
                                                               data_in,
                                                               evaluate_log_prior_in,
                                                               evaluate_log_likelihood_in,
                                                               true));
  indices.push_back(0);
  this->index.reset(new VectorIndex(indices));
  
  this->factors.reset(new VectorFactors(likelihood_estimators));
  
  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal,
                                                            likelihood_estimators));

  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  std::string variable_in = "power";
  SMCCriterion* smc_criterion = new CESSSMCCriterion(-1.0);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              25,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  VectorIndex mcmc_index(indices); // set_index copies it
  this->mcmc->set_index(&mcmc_index);
  this->mcmc_at_last_step = mcmc_at_last_step_in;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         double resampling_desired_ess_in,
                         double annealing_desired_cess_in,
                         size_t number_of_bisections_in,
                         EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                         EvaluateLogDistributionPtr evaluate_log_prior_in,
                         SimulateDistributionPtr simulate_proposal_in,
                         EvaluateLogDistributionPtr evaluate_log_proposal_in,
                         bool mcmc_at_last_step_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, mcmc_in->get_proposals(), resampling_desired_ess_in, true, true, true, transform_proposed_particles, results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  
  std::string variable_in = "power";
  
  // Need to construct LikelihoodEstimator to read in to this constructor.
  IndependentProposalKernel* proposal = new CustomDistributionProposalKernel(simulate_proposal_in,
                                                                             evaluate_log_proposal_in);
  proposal->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<LikelihoodEstimator*> likelihood_estimators;
  std::vector<size_t> indices;
  
  // Prior times likelihood.
  ExactLikelihoodEstimator* prior_times_likelihood = new ExactLikelihoodEstimator(rng_in,
                                                                                  seed_in,
                                                                                  data_in,
                                                                                  evaluate_log_prior_in,
                                                                                  evaluate_log_likelihood_in,
                                                                                  true);
  
  PowerFunctionPtr power = annealing_power;
  
  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  prior_times_likelihood,
                                                                  power,
                                                                  variable_in,
                                                                  false));
  indices.push_back(0);
  
  // Proposal.
  ExactLikelihoodEstimator* proposal_for_evaluation = new ExactLikelihoodEstimator(rng_in,
                                                                                   seed_in,
                                                                                   data_in,
                                                                                   proposal,
                                                                                   true);
  
  PowerFunctionPtr second_power = annealing_one_minus_power;

  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  proposal_for_evaluation,
                                                                  second_power,
                                                                  variable_in,
                                                                  false));
  
  indices.push_back(1);
  this->index.reset(new VectorIndex(indices));

  this->factors.reset(new VectorFactors(likelihood_estimators));
  
  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal,
                                                            likelihood_estimators));
  
  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  SMCCriterion* smc_criterion = new CESSSMCCriterion(annealing_desired_cess_in);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              number_of_bisections_in,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  VectorIndex mcmc_index(indices); // set_index copies it
  this->mcmc->set_index(&mcmc_index);
  this->mcmc_at_last_step = mcmc_at_last_step_in;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         double resampling_desired_ess_in,
                         double annealing_desired_cess_in,
                         size_t number_of_bisections_in,
                         const std::vector<double> &temperatures_in,
                         EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                         EvaluateLogDistributionPtr evaluate_log_prior_in,
                         SimulateDistributionPtr simulate_proposal_in,
                         EvaluateLogDistributionPtr evaluate_log_proposal_in,
                         bool mcmc_at_last_step_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, mcmc_in->get_proposals(), resampling_desired_ess_in, true, true, true, transform_proposed_particles, results_name_in)
{
  this->chunk_size = grain_size_in;
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  std::string variable_in = "power";
  // Need to construct LikelihoodEstimator to read in to this constructor.
  IndependentProposalKernel* proposal = new CustomDistributionProposalKernel(simulate_proposal_in,
                                                                             evaluate_log_proposal_in);
  proposal->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<LikelihoodEstimator*> likelihood_estimators;
  std::vector<size_t> indices;
  
  // Prior times likelihood.
  ExactLikelihoodEstimator* prior_times_likelihood = new ExactLikelihoodEstimator(rng_in,
                                                                                  seed_in,
                                                                                  data_in,
                                                                                  evaluate_log_prior_in,
                                                                                  evaluate_log_likelihood_in,
                                                                                  true);
  
  PowerFunctionPtr power = annealing_power;
  
  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  prior_times_likelihood,
                                                                  power,
                                                                  variable_in,
                                                                  false));
  indices.push_back(0);
  
  // Proposal.
  ExactLikelihoodEstimator* proposal_for_evaluation = new ExactLikelihoodEstimator(rng_in,
                                                                                   seed_in,
                                                                                   data_in,
                                                                                   proposal,
                                                                                   true);
  
  PowerFunctionPtr second_power = annealing_one_minus_power;

  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  proposal_for_evaluation,
                                                                  second_power,
                                                                  variable_in,
                                                                  false));
  
  indices.push_back(1);
  this->index.reset(new VectorIndex(indices));
  
  this->factors.reset(new VectorFactors(likelihood_estimators));

  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal,
                                                            likelihood_estimators));
  
  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  std::vector<double> schedule_in;
  schedule_in.reserve(temperatures_in.size()+1);
  schedule_in.push_back(0.0);
  for (size_t i=0; i<temperatures_in.size(); ++i)
  {
    schedule_in.push_back(temperatures_in[i]);
  }
  
  SMCCriterion* smc_criterion = new CESSSMCCriterion(annealing_desired_cess_in);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              variable_in,
                              number_of_bisections_in,
                              smc_criterion);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  VectorIndex mcmc_index(indices); // set_index copies it
  this->mcmc->set_index(&mcmc_index);
  this->mcmc_at_last_step = mcmc_at_last_step_in;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         double resampling_desired_ess_in,
                         double annealing_desired_cess_in,
                         size_t number_of_bisections_in,
                         SMCTermination* termination_in,
                         const std::string &sequence_variable_in,
                         const std::vector<double> &schedule_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         bool proposal_is_evaluated_in,
                         bool smcfixed_flag_in,
                         bool sequencer_limit_is_fixed_in,
                         bool mcmc_at_last_step_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, mcmc_in->get_proposals(), resampling_desired_ess_in, proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
{
  this->chunk_size = grain_size_in;
  
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<size_t> indices;
  indices.reserve(likelihood_estimators_in.size());
  for (size_t i=0; i<likelihood_estimators_in.size(); ++i)
    indices.push_back(i);
  this->index.reset(new VectorIndex(indices));
  
  this->factors.reset(new VectorFactors(likelihood_estimators_in));

  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));
  
  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  SMCCriterion* smc_criterion = new CESSSMCCriterion(annealing_desired_cess_in);
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              sequence_variable_in,
                              number_of_bisections_in,
                              smc_criterion,
                              termination_in);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  if (this->mcmc!=NULL)
  {
    VectorIndex mcmc_index(indices); // set_index_if_null copies it
    this->mcmc->set_index_if_null(&mcmc_index);
  }
  this->mcmc_at_last_step = mcmc_at_last_step_in;
}

SMCMCMCMove::SMCMCMCMove(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         size_t lag_proposed_in,
                         MCMC* mcmc_in,
                         SMCCriterion* adaptive_resampling_in,
                         SMCCriterion* adaptive_target_in,
                         size_t number_of_bisections_in,
                         SMCTermination* termination_in,
                         const std::vector<std::string> &sequence_variables_in,
                         const std::vector<std::vector<double>> &schedules_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         Index* without_cancelled_index,
                         Index* full_index,
                         bool proposal_is_evaluated_in,
                         bool smcfixed_flag_in,
                         bool sequencer_limit_is_fixed_in,
                         bool mcmc_at_last_step_in,
                         bool transform_proposed_particles,
                         bool parallel_in,
                         size_t grain_size_in,
                         const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, mcmc_in->get_proposals(), adaptive_resampling_in, proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
{
  this->chunk_size = grain_size_in;
  
  mcmc_in->set_proposal_parameters(&this->algorithm_parameters);
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  
  this->index.reset(without_cancelled_index);
  
  this->factors.reset(new VectorFactors(likelihood_estimators_in));

  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));

  this->parallel = parallel_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  SMCCriterion* smc_criterion = adaptive_target_in;
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedules_in,
                              sequence_variables_in,
                              number_of_bisections_in,
                              smc_criterion,
                              termination_in);
  
  this->mcmc.reset(mcmc_in);
  this->cancelled_index.reset();
  if (this->mcmc!=NULL)
    this->mcmc->set_index_if_null(full_index);
  this->cancelled_index.reset(make_cancelled_index(full_index, without_cancelled_index));
  
  this->mcmc_at_last_step = mcmc_at_last_step_in;
}

//Copy constructor for the SMCMCMCMove class.
SMCMCMCMove::SMCMCMCMove(const SMCMCMCMove &another)
:SMC(another)
{
  this->make_copy(another);
}

//Destructor for the SMCMCMCMove class.
SMCMCMCMove::~SMCMCMCMove()
{
  this->mcmc.reset();
  
  this->index.reset();
  
  this->cancelled_index.reset();
}

void SMCMCMCMove::operator=(const SMCMCMCMove &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->mcmc.reset();
  
  this->index.reset();
  
  this->cancelled_index.reset();
  
  SMC::operator=(another);
  this->make_copy(another);
}

SMC* SMCMCMCMove::smc_duplicate(void) const
{
  return( new SMCMCMCMove(*this));
}

LikelihoodEstimator* SMCMCMCMove::duplicate() const
{
  return( new SMCMCMCMove(*this));
}

void SMCMCMCMove::take_proposals(bool transform)
{
  if (this->mcmc==NULL)
    return;
  this->use_own_proposals(this->mcmc->get_proposals(), transform);
}

void SMCMCMCMove::link_kernel(const std::vector<const MCMC*> &moves)
{
  SymmetricScanMCMC* scan = dynamic_cast<SymmetricScanMCMC*>(this->mcmc.get());
  if (scan == NULL)
    Rcpp::stop("SMCMCMCMove::link_kernel: an annealed path's moves are a symmetric scan.");
  bool transform = !this->proposals_to_transform_for.empty();
  scan->link(moves);
  this->take_proposals(transform);
}

std::vector<Parameters> SMCMCMCMove::reference_backwards(const Parameters &end, const std::string &variable,
                                                         const Particle* chain, const std::vector<size_t> &estimated)
{
  // a fixed schedule: generation 0 at its first point, generation g (g >= 1)
  // made by the moves at its point g (after reweighting to it); the last
  // point only reweights, unless the moves also run there
  if (this->sequencer.schedules.size() != 1)
    Rcpp::stop("A conditional run with its reference made backwards needs one schedule variable.");
  const std::vector<double> &schedule = this->sequencer.schedules.back();
  if (schedule.size() < 2)
    Rcpp::stop("A conditional run with its reference made backwards needs a schedule of at least two points.");
  const size_t G = schedule.size() - (this->mcmc_at_last_step ? 0 : 1);
  const arma::mat* last = end.find_vector(variable);
  if (last == NULL)
    Rcpp::stop("A conditional run's reference: the point has no variable " + variable + ".");
  std::vector<Parameters> reference(G);
  reference[G - 1][variable] = *last;
  if (!estimated.empty() && (chain == NULL))
    Rcpp::stop("A conditional run with estimated factors needs the chain's particle.");
  // (C3) an estimate whose target the sequence changes (sequence =
  // parameter(epsilon, …), epsilon read by its data term) is weighted again
  // at each value with the same random numbers (case b): an importance
  // sampler that follows the caller's target keeps its points and does
  // this; an inner SMC sampler following it would draw at each value instead
  for (size_t f : estimated)
  {
    const VectorFactors* factors = dynamic_cast<const VectorFactors*>(this->factors.get());
    const SMC* inner = (factors != NULL) ? dynamic_cast<const SMC*>(estimator_of(factors->get_likelihood_estimator(f))) : NULL;
    if ((inner != NULL) && inner->follows_caller() && (dynamic_cast<const ImportanceSampler*>(inner) == NULL))
      Rcpp::stop("conditional_smc(" + variable + ", …, sequence = parameter(…)): factor " + std::to_string(f + 1) + ", which reads " + variable +
                 " and the sequence's parameter, is an estimate that draws again at each value of the parameter (an inner SMC "
                 "sampler or filter following it); only estimates by importance sampling, weighted again at each value with the "
                 "same points, are available with a parameter sequence.");
  }
  // ((C4) waste-free chains with estimates: the reference chain's states are
  // particles with their own estimates; the 1.5% excess first seen came from
  // the factors sharing the run's generator and seed counter, now separate
  // (SMC::separate_factor_random_numbers, C363))
  std::vector<Particle> estimates(estimated.empty() ? 0 : G);
  if ((G == 1) && estimated.empty())
    return reference;
  // (A2) the reference's random numbers: a block of seeds of its own, as the
  // workers take one per use. The run that follows starts from given points,
  // which use no seeds, so without this its first move step re-seeded its
  // generator at the seed this stream started from and replayed the
  // reference's numbers: particle i's move at the first step repeated the
  // reference's i-th backward kernel step, tying them together (u's variance
  // 0.513 against 0.5 with three particles, two bridges and kernel steps of 0.3)
  this->rng->seed(*this->seed);
  *this->seed = *this->seed + this->number_of_particles;
  // (the particle reads the schedule parameters, which the sequencer changes in place)
  Particle particle(end, this->factors.get(), &this->proposals_to_transform_for, &this->proposals_to_find_gradient_for,
                    Parameters(), this->sequencer.schedule_parameters);
  const double saved = this->sequencer.last_value();
  // (C2) the last point's estimates: the chain's own, drawn again here from
  // their seeds (the same random numbers), not new ones
  if (!estimated.empty())
  {
    // (C3) drawn again and compared at the schedule's last point, the
    // chain's own target (an estimate weighted again along a parameter
    // sequence reads the sequence's current value), then weighted at the
    // last generation's point
    this->sequencer.set_last_value(schedule.back());
    for (size_t f : estimated)
      replay_factor(particle, *chain, f, "conditional_smc(" + variable + ", …)");
    this->sequencer.set_last_value(schedule[G - 1]);
    particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
    particle.evaluate_likelihoods(this->index.get());
    estimates[G - 1] = particle;
    if (G == 1)
    {
      this->sequencer.set_last_value(saved);
      this->set_reference_estimates(estimates, estimated);
      return reference;
    }
  }
  // (CS2b-3) waste-free chains (M chains of P states): each generation's
  // reference is a chain, the reference point at a uniform position p of
  // chain 0 and the states before it a backward chain of p kernel steps
  // (one iteration each, as the waste-free move makes them), whose first
  // state is the previous generation's reference point
  const size_t M = this->waste_free_chains;
  const size_t P = (M > 0) ? this->number_of_particles/M : 0;
  this->reference_chain_states.clear();
  this->reference_rows.clear();
  if (M > 0)
  {
    if ((M >= this->number_of_particles) || ((this->number_of_particles % M) != 0))
      Rcpp::stop("A conditional run with waste-free chains: the number of chains must divide the number of particles, with at least two states each.");
    this->reference_chain_states.resize(G);
    this->reference_rows.assign(G, 0);
  }
  Particle scratch;
  // (dev/engine.md SS-Q2) a plain run (no waste-free chains, no estimated
  // factors): the last point is evaluated once (evaluate_likelihoods computes
  // the fixed parts too), and each earlier point, made by the kernel at the
  // next generation's target, holds its fixed parts already, so only the
  // parts that read the schedule are evaluated again; each evaluated point is
  // kept for the forward run. The values are the same as before.
  const bool plain = (M == 0) && estimated.empty();
  this->reference_points_evaluated.clear();
  if (plain)
    this->reference_points_evaluated.resize(G);
  for (size_t g = G - 1; g > 0; --g)
  {
    this->sequencer.set_last_value(schedule[g]);
    if (plain)
    {
      if (g == G - 1)
        particle.evaluate_likelihoods(this->index.get());
      else
        particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
      this->reference_points_evaluated[g] = particle;
    }
    else
    {
      particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
      particle.evaluate_likelihoods(this->index.get());
    }
    if (M > 0)
    {
      if (this->cancelled_index != NULL)
        particle.evaluate_likelihoods(this->cancelled_index.get());
      const size_t p = size_t(std::floor(double(P)*runif(*this->rng)));
      std::vector<Particle> &chain = this->reference_chain_states[g];
      chain.assign(std::min(p, P - 1) + 1, Particle());
      this->reference_rows[g] = chain.size() - 1;
      chain.back() = particle;
      for (size_t k = chain.size() - 1; k > 0; --k)
      {
        this->mcmc->move_in_place(*this->rng, particle, scratch);
        this->mcmc->evaluate_unadjusted_factors(particle); // (C538)
        chain[k - 1] = particle;
      }
    }
    else
    {
      std::unique_ptr<MoveOutput> moved(this->move(*this->rng, particle));
      particle = moved->back();
    }
    reference[g - 1][variable] = static_cast<const Parameters&>(particle.parameters)[variable];
    if (!estimated.empty())
      estimates[g - 1] = particle;
  }
  this->sequencer.set_last_value(saved);
  if (!estimated.empty())
    this->set_reference_estimates(estimates, estimated);
  return reference;
}

namespace
{
struct ClearReference
{
  SMC* smc;
  ~ClearReference() { smc->clear_reference(); }
};
}

arma::mat SMCMCMCMove::run_conditionally_from(std::vector<Parameters> &points, const std::string &variable,
                                              const Particle* chain, const std::vector<size_t> &estimated, Particle* chosen)
{
  if (points.empty())
    Rcpp::stop("A conditional run needs its first generation.");
  // (the factors set up for these points before the reference is made)
  this->set_initial_particles(points, true);
  this->setup(Parameters());
  this->initialised = true;
  std::vector<Parameters> reference = this->reference_backwards(points[0], variable, chain, estimated);
  this->initial_particles[0].overwrite_variable(variable, static_cast<const Parameters&>(reference[0])[variable]);
  this->set_reference(reference);
  // (set_reference keeps the estimates reference_backwards set; clear_reference, at the end, clears both)
  std::unique_ptr<SMCOutput> output;
  {
    ClearReference guard{this};
    output.reset(this->run(Parameters()));
  }
  this->reference_chain_states.clear();
  this->reference_rows.clear();
  this->reference_points_evaluated.clear();
  output->write_to_file_flag = false;
  Particles &last = output->back();
  if (last.normalised_log_weights.n_elem != this->number_of_particles)
    Rcpp::stop("A conditional run's last generation has " + std::to_string(last.normalised_log_weights.n_elem) + " weights, not " +
               std::to_string(this->number_of_particles) + ".");
  size_t k = LatentCandidates::draw_from(*this->rng, arma::rowvec(last.normalised_log_weights.t()));
  // (unbiased MCMC, UM-17) in a coupled step, the final draw coupled maximally
  if (this->coupled_draws != NULL)
    k = this->coupled_draws->couple_one("final", probabilities_of_log_weights(last.normalised_log_weights), k);
  // (CS2b-3: a generation made by waste-free chains may be kept flat)
  const Parameters point = this->point_of(last, k);
  if (chosen != NULL)
  {
    if (last.is_flat())
      Rcpp::stop("A conditional run with estimated factors: its last generation was kept flat, without the points' estimates.");
    *chosen = last[k]->back();
  }
  return point[variable];
}

void SMCMCMCMove::set_caller_tuning(const ParticleTuning* tuning)
{
  if (SymmetricScanMCMC* scan = dynamic_cast<SymmetricScanMCMC*>(this->mcmc.get()))
    scan->set_caller_tuning(tuning);
}

void SMCMCMCMove::set_subspaces(const std::map<std::string, std::shared_ptr<SubspaceBasis>> &subspaces_in,
                                Index* likelihood_index_in, const std::string &annealing_variable_in)
{
  this->subspaces = subspaces_in;
  this->subspace_likelihood_index.reset(likelihood_index_in);
  this->subspace_annealing_variable = annealing_variable_in;
}

// (AS11) parameters with the annealing variable (if any) set to 1
static Parameters at_power_one(const Parameters &parameters, const std::string &annealing_variable)
{
  Parameters at = parameters.deep_copy();
  if (!annealing_variable.empty() && (at.find_vector(annealing_variable) != NULL))
  {
    at.erase_variable(annealing_variable);
    at.overwrite_variable(annealing_variable, arma::mat(1, 1, arma::fill::value(1.0)));
  }
  return at;
}

// (AS11) a fixed subspace of a points variable T with no reprojection, made
// as a vector variable's subspace with estimate = prior is: C = the mean of
// g g' over the draws, g the likelihood's gradient at a draw of theta,
// each draw weighted equally; the draws are `draws` draws from theta's
// Gaussian prior (the same generator and seed as a vector's subspace), or
// with no draws every point of the initial particles (prior draws too).
// The gradients are the integrated factor's per-point gradients, as the
// reprojection uses.
// (AS13) the draws part: `draws` draws from theta's Gaussian prior put into
// T (the other variables as in template_parameters), their per-point gradients
static void add_prior_draw_gradients(const Parameters &template_parameters, SubspaceBasis &basis, ImportanceSampler &sampler,
                                     const std::string &annealing_variable, std::vector<arma::rowvec> &rows)
{
  const std::string &T_name = basis.get_variable();
  Parameters at = at_power_one(template_parameters, annealing_variable);
  const arma::colvec &mean = basis.prior_mean_vector();
  const arma::mat root = arma::chol(arma::symmatu(basis.prior_covariance_matrix()), "lower");
  std::mt19937_64 engine(1);
  std::normal_distribution<double> normal(0.0, 1.0);
  arma::mat draws(basis.prior_draws(), mean.n_elem);
  for (arma::uword m = 0; m < draws.n_rows; ++m)
  {
    arma::colvec z(mean.n_elem);
    for (arma::uword j = 0; j < z.n_elem; ++j)
      z[j] = normal(engine);
    draws.row(m) = (mean + root*z).t();
  }
  at.erase_variable(T_name);
  at.overwrite_variable(T_name, draws);
  std::vector<arma::mat> gradients;
  sampler.point_gradients(at, gradients);
  for (const arma::mat &g : gradients)
  {
    arma::rowvec r = arma::vectorise(g).t();
    if (r.is_finite())
      rows.push_back(r);
  }
}

// C = the mean of g g' over the rows, the basis from it
static void estimate_points_basis_from_rows(SubspaceBasis &basis, const std::vector<arma::rowvec> &rows)
{
  if (rows.empty())
    Rcpp::stop("subspace " + basis.get_name() + " = active_subspace(" + basis.get_variable() + ", …, estimate = prior): no prior draw has a finite gradient.");
  arma::mat G(rows.size(), rows[0].n_elem);
  for (size_t r = 0; r < rows.size(); ++r)
    G.row(r) = rows[r];
  basis.estimate_from(arma::mat(G.t()*G)/double(rows.size()));
}

static void estimate_prior_points_subspace(SMCOutput* current_state, SubspaceBasis &basis, ImportanceSampler &sampler,
                                           const std::string &annealing_variable)
{
  Particles &generation = current_state->back();
  const size_t M = generation.size();
  if (M == 0)
    return;
  auto parameters_of = [&generation](size_t m) -> Parameters {
    return generation.is_flat() ? generation.flat_points.parameters_at(m) : generation.particles[m]->back().parameters;
  };
  std::vector<arma::rowvec> rows;
  if (basis.prior_draws() > 0)
    add_prior_draw_gradients(parameters_of(0), basis, sampler, annealing_variable, rows);
  else
    for (size_t m = 0; m < M; ++m)
    {
      std::vector<arma::mat> gradients;
      sampler.point_gradients(at_power_one(parameters_of(m), annealing_variable), gradients);
      for (const arma::mat &g : gradients)
      {
        arma::rowvec r = arma::vectorise(g).t();
        if (r.is_finite())
          rows.push_back(r);
      }
    }
  estimate_points_basis_from_rows(basis, rows);
}

// (AS13) the initial particles of a subspace of points T with no reprojection
// (a fixed basis): the extended target at power 0 is p(a) prod_n p(i_n | a),
// the rows sharing an active part, but the rows were drawn independently from
// theta's prior, and no move changes a row's active part except by the
// shift common to all rows. So, once the basis is estimated (here, from
// prior draws or from these initial points), each particle keeps row 1 and
// its other rows are drawn from the prior given row 1's active part: at power
// 0 an exact draw from the first target (the rows are exchangeable, so which
// row is kept does not matter), as the first reprojection is for adaptive
// AS-SMC.
void SMCMCMCMove::share_initial_active_parts(SMCOutput* current_state)
{
  if (this->prior_points_subspaces.empty())
    return;
  Particles &generation = current_state->back();
  if (generation.is_flat())
    Rcpp::stop("subspace of points: the particles are not kept whole.");
  for (auto &entry : this->prior_points_subspaces)
  {
    if (!entry.first->is_estimated())
      estimate_prior_points_subspace(current_state, *entry.first, *entry.second, this->subspace_annealing_variable);
    for (size_t m = 0; m < generation.particles.size(); ++m)
      redraw_from_kept_point(generation.particles[m]->back(), 0, *entry.first, *this->rng, this->factors.get(), this->index.get(),
                             &this->proposals_to_transform_for, &this->proposals_to_find_gradient_for);
  }
}

void SMCMCMCMove::add_prior_points_subspace(std::shared_ptr<SubspaceBasis> basis, ImportanceSampler* sampler)
{
  this->prior_points_subspaces.push_back(std::make_pair(basis, sampler));
}

void SMCMCMCMove::estimate_subspaces(SMCOutput* current_state)
{
  for (auto &kv : this->subspaces)
    // (AS7: a points variable's subspace is estimated by its reprojection,
    // or once (AS11, below))
    if (kv.second->points() == 0)
      kv.second->estimate(current_state, this->factors.get(), this->subspace_likelihood_index.get(), this->subspace_annealing_variable,
                          this->sequencer.schedule_parameters, this->rng);
  for (auto &entry : this->prior_points_subspaces)
    if (!entry.first->is_estimated())
      estimate_prior_points_subspace(current_state, *entry.first, *entry.second, this->subspace_annealing_variable);
}

void SMCMCMCMove::estimate_subspaces_before_run(const Parameters &template_parameters)
{
  for (auto &kv : this->subspaces)
    if ((kv.second->points() == 0) && !kv.second->is_estimated())
      kv.second->estimate_from_prior_draws(template_parameters, this->factors.get(), this->subspace_likelihood_index.get(),
                                           this->subspace_annealing_variable);
  // a points subspace: from its integrated factor's per-point gradients (AS11)
  for (auto &entry : this->prior_points_subspaces)
    if (!entry.first->is_estimated())
    {
      if (entry.first->prior_draws() == 0)
        Rcpp::stop("subspace " + entry.first->get_name() + ": estimated before the run only from prior draws (draws = n).");
      std::vector<arma::rowvec> rows;
      add_prior_draw_gradients(template_parameters, *entry.first, *entry.second, this->subspace_annealing_variable, rows);
      estimate_points_basis_from_rows(*entry.first, rows);
    }
}

// (AS9) each subspace's k (and the ESS rule's median ESS), on the generation
// it was chosen from, for the output (see the note in simulate_smc)
void SMCMCMCMove::record_subspaces(Particles &generation)
{
  if (this->subspaces.empty())
    return;
  generation.subspace_names.clear();
  generation.subspace_dimensions.clear();
  generation.subspace_median_ess.clear();
  for (auto &kv : this->subspaces)
    if (kv.second->is_estimated())
    {
      generation.subspace_names.push_back(kv.first);
      generation.subspace_dimensions.push_back(double(kv.second->get_k()));
      generation.subspace_median_ess.push_back(kv.second->get_median_ess());
    }
}

// (AS7, stage 1) the TSMC transformations: each particle transformed, its log
// weight increment added to its weight; the latest log-likelihood (the
// evidence) gains the log of the weighted mean of the increments (0 for a
// transformation of weight 1, as the reprojection)
void SMCMCMCMove::apply_transformations(SMCOutput* current_state, bool initial)
{
  if (this->transformations.empty())
    return;
  Particles &generation = current_state->back();
  size_t n = generation.size();
  arma::colvec increments(n, arma::fill::zeros);
  for (auto &transformation : this->transformations)
    // (AS10) those run before the weights run in transform_before_weighting,
    // at every step; (C454) the first step's runs on the initial particles,
    // so they do not run here as well (that was a second reprojection of the
    // same particles at the same power: at power 0 the first step's
    // reprojection alone, one point kept and the others drawn given its active
    // part, is an exact draw from the first target in its basis, whether or
    // not the rows shared an active part before)
    if (!transformation->before_weighting())
      transformation->transform(current_state, increments, initial);
  if (arma::any(increments != 0.0))
  {
    arma::colvec before = generation.unnormalised_log_weights;
    generation.unnormalised_log_weights = before + increments;
    replace_nan_weights(generation.unnormalised_log_weights, increments, before); // (C570)
    double change = log_sum_exp(generation.unnormalised_log_weights) - log_sum_exp(before);
    current_state->log_likelihood = current_state->log_likelihood + change;
    current_state->set_latest_llhd(current_state->log_likelihood);
  }
}

void SMCMCMCMove::add_population_adaptation()
{
  if (!this->factors->adapts_from_population())
    return;
  if (!this->factors->refreshes_after_adapt())
    Rcpp::stop("SMC_with_MCMC: sav(…, at = adaptive) moves theta_hat between steps, so each particle's estimate must be re-evaluated at its own "
               "draws; that is written for path = nodes(…) (sav(at = adaptive, path = nodes(…))), or give at = a value.");
  this->add_transformation(std::make_shared<PathCacheTransformation>(this->factors.get(), this->index.get()));
}

void SMCMCMCMove::final_step_redraws(SMCOutput* current_state)
{
  if (!this->factors->redraws_on_final_step())
    return;
  this->factors->set_final_step(true);
  Particles &generation = current_state->back();
  const size_t n = generation.size();
  arma::colvec increments(n, arma::fill::zeros);
  for (size_t i = 0; i < n; ++i)
  {
    Particle &particle = generation[i]->back();
    double before = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    particle.factor_variables->redraw_on_final_step(this->index.get());
    particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
    double after = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    increments[i] = ((before == -arma::datum::inf) || (after == -arma::datum::inf)) ? -arma::datum::inf : after - before;
  }
  this->factors->set_final_step(false);
  // a generation just moved carries its previous normalised weights (its
  // own are those plus the increment); a reweighted one adds the increment to
  // its weights; either way the evidence gains the log of the weighted mean
  // of exp(increment)
  arma::colvec before_weights = this->last_step_moved ? arma::colvec(generation.previous_normalised_log_weights)
                                                      : arma::colvec(generation.unnormalised_log_weights);
  arma::colvec after_weights = before_weights + increments;
  replace_nan_weights(after_weights, increments, before_weights); // (C570) a NaN target is zero density
  if (this->last_step_moved)
    generation.update_weights(increments);
  else
    generation.unnormalised_log_weights = after_weights;
  double change = log_sum_exp(after_weights) - log_sum_exp(before_weights);
  current_state->log_likelihood = current_state->log_likelihood + change;
  current_state->set_latest_llhd(current_state->log_likelihood);
}

void SMCMCMCMove::add_reprojection(std::shared_ptr<SubspaceBasis> basis, ImportanceSampler* sampler, const std::string &annealing_variable,
                                   bool before_weighting)
{
  this->add_transformation(std::make_shared<ReprojectTransformation>(basis, sampler, this->factors.get(), this->index.get(),
                                                                     &this->proposals_to_transform_for, &this->proposals_to_find_gradient_for,
                                                                     this->rng, this->seed, annealing_variable, before_weighting));
}

void SMCMCMCMove::add_model_jump(InvolutionFunctions* functions, const std::string &indicator,
                                 const std::vector<std::string> &variables, const std::vector<double> &models, size_t check,
                                 bool marginal)
{
  this->add_transformation(std::make_shared<ModelJumpTransformation>(functions, indicator, variables, models,
                                                                     this->factors.get(), this->index.get(),
                                                                     &this->proposals_to_transform_for,
                                                                     &this->proposals_to_find_gradient_for, this->rng, check, marginal));
}

std::vector<double> SMCMCMCMove::model_log_evidences(double final_log_likelihood) const
{
  for (auto &transformation : this->transformations)
    if (const ModelJumpTransformation* jump = dynamic_cast<const ModelJumpTransformation*>(transformation.get()))
    {
      std::vector<double> output = jump->model_log_evidences();
      output.push_back(final_log_likelihood);
      return output;
    }
  return std::vector<double>();
}

void SMCMCMCMove::transform_at_schedule_point(SMCOutput* current_state, double current_value)
{
  for (auto &transformation : this->transformations)
    if (transformation->at_schedule_point())
    {
      if (current_state->back().is_flat() && transformation->acts_at(current_state, current_value))
        this->make_generation_whole(current_state->back());
      transformation->transform_at(current_state, current_value);
    }
}

void SMCMCMCMove::make_generation_whole(Particles &generation) const
{
  if (!generation.is_flat())
    return;
  const size_t N = generation.flat_size;
  const Parameters &restore_parameters =
    generation.adaptive_summaries_used ? generation.last_trial_schedule : this->sequencer.schedule_parameters;
  std::vector<std::unique_ptr<MoveOutput>> whole(N);
  for (size_t i = 0; i < N; ++i)
  {
    Particle particle;
    this->restore_particle(particle, generation, i, restore_parameters);
    whole[i].reset(new SinglePointMoveOutput(std::move(particle)));
  }
  // (the flat stores go; the weights, ancestors and resampling variables stay)
  generation.clear_flat();
  generation.particles = std::move(whole);
}

// the values of `values` written into the matrices of `target` (in place: the
// particles share the sequencer's schedule-variable matrices)
static void set_schedule_in_place(Parameters &target, const Parameters &values)
{
  std::vector<std::string> names = values.get_vector_variables();
  for (auto i = names.begin(); i != names.end(); ++i)
    target[*i] = values[*i];
}

// (AS10) The SMC paper's order of adaptive AS-SMC (its Algorithm 5 and
// section "Weight update"): the next target has been chosen from the
// particles' current points (the bisection has left trial weights for it).
// The reprojection runs now, on the previous target's particles: the schedule
// is set back to the previous target, so the points' weights (for u and the
// basis) are at its power and the remade particles are evaluated at it (their
// previous_target_evaluated); then the chosen target is restored and the
// weights are computed again, at the new points. Each reprojection has weight
// 1 for the previous target, and the new incremental weight is the ratio of
// the two targets at the points the particle now holds, so the step is exact.
void SMCMCMCMove::transform_before_weighting(SMCOutput* current_state, const Parameters &previous_schedule)
{
  std::vector<std::shared_ptr<SMCTransformation>> before;
  for (auto &transformation : this->transformations)
    if (transformation->before_weighting())
      before.push_back(transformation);
  if (before.empty())
    return;
  Particles &generation = current_state->back();
  if (generation.is_flat())
    Rcpp::stop("transformation = reproject(…): the particles are not kept whole (an SMC with transformations keeps rich generations).");
  Parameters chosen = this->sequencer.schedule_parameters.deep_copy();
  set_schedule_in_place(this->sequencer.schedule_parameters, previous_schedule);
  try
  {
    for (auto &transformation : before)
      if (ReprojectTransformation* reproject = dynamic_cast<ReprojectTransformation*>(transformation.get()))
        reproject->transform_before_weighting(current_state, chosen);
  }
  catch (...)
  {
    set_schedule_in_place(this->sequencer.schedule_parameters, chosen);
    throw;
  }
  // the remade particles were evaluated at the previous target
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    particle.previous_target_evaluated = particle.target_evaluated;
  }
  set_schedule_in_place(this->sequencer.schedule_parameters, chosen);
  // the weights for the chosen target, at the new points (the summaries the
  // bisection used were of the old points)
  generation.forget_adaptive_summaries();
  this->the_worker->smcadaptive_given_smcfixed_weight(this->index.get(), generation);
  generation.update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
}

void SMCMCMCMove::make_copy(const SMCMCMCMove &another)
{
  this->starting_log_evidence = another.starting_log_evidence;
  // (AS7: the transformations shared by the copies)
  this->transformations = another.transformations;
  this->prior_points_subspaces = another.prior_points_subspaces;
  // (R2a: the bases shared by the copies)
  this->subspaces = another.subspaces;
  if (another.subspace_likelihood_index != NULL)
    this->subspace_likelihood_index.reset(another.subspace_likelihood_index->duplicate());
  else
    this->subspace_likelihood_index.reset();
  this->subspace_annealing_variable = another.subspace_annealing_variable;
  if (another.mcmc!=NULL)
    this->mcmc.reset(another.mcmc->mcmc_duplicate());
  else
    this->mcmc.reset();
  // (stage A) the proposals whose stores the particles make (SMC's copy
  // copied the pointers, which are into another's kernel): this copy's own
  this->take_proposals(!another.proposals_to_transform_for.empty());
  this->path_run = another.path_run;
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
  
  if (another.cancelled_index!=NULL)
    this->cancelled_index.reset(another.cancelled_index->duplicate());
  else
    this->cancelled_index.reset();
  
  this->mcmc_at_last_step = another.mcmc_at_last_step;
  this->move_only_after_resampling = another.move_only_after_resampling;
  this->follows_caller_target = another.follows_caller_target;
  this->followed_variable = another.followed_variable;
  this->followed_targets = another.followed_targets;
  // (the tuned kernels are this copy's own: found again)
  this->tuners.clear();
  this->tuners_found = false;
  this->particle_tunings.clear();
  if (another.held_update)
    this->held_update.reset(another.held_update->duplicate());
  else
    this->held_update.reset();
}

// (ML) SAEM and the score step: theta's start in the schedule parameters
// (before the first generation is simulated, so that every particle shares
// it); rich generations, since the update reads each particle
void SMCMCMCMove::set_held_update(HeldParameterUpdate* update_in, const Parameters &start_values, bool hold_sequence_at_end)
{
  this->held_update.reset(update_in);
  if (update_in == NULL)
    return;
  update_in->start(this->sequencer.schedule_parameters, start_values);
  this->force_rich_generations = true;
  // (ML4) with ratio weights and the section's own sequence (annealing),
  // the sequence stays at its end once there, and the update ends the run
  if (update_in->reweights() && hold_sequence_at_end)
    this->sequencer.set_hold_at_end(true);
  if (update_in->reweights())
    update_in->set_weighting_index(this->index.get());
  // (ML1c) the update's evaluations in parallel when the moves' are (the
  // factors evaluated by several threads at once: rich_chunk_mode 1)
  update_in->set_parallel(this->parallel && (this->rich_chunk_mode() == 1), this->number_of_threads);
}

// (L4) the generation just reweighted from power p0 to p (p0 >= 1): each
// particle's objective is its incremental log weight / (p - p0), the
// annealed factors' sum at power 1 (above power 1 the proposal's path factor
// has power 0 and a prior's excess factor the same increment as the
// likelihood's); the best so far kept, with its parameters
void SMCMCMCMove::track_best(const Particles &generation)
{
  const arma::mat* found = generation.schedule_parameters.find_vector(this->best_power_variable);
  if (found == NULL)
    return;
  const double power = (*found)(0);
  const double previous = this->best_previous_power;
  this->best_previous_power = power;
  if (!(previous >= 1.0) || !(power > previous))
    return;
  const size_t N = this->number_of_particles;
  const arma::colvec &increments = (generation.incremental_log_weights.n_elem == N) ? generation.incremental_log_weights
                                                                                       : generation.flat_incremental_log_weights;
  if (increments.n_elem != N)
    return;
  for (size_t i = 0; i < N; ++i)
  {
    const double objective = increments(i)/(power - previous);
    if (std::isfinite(objective) && (objective > this->best_objective))
    {
      this->best_objective = objective;
      // (a flat generation made by moves keeps its chains' final states in
      // flat_final_points, every stored iteration in flat_points: as
      // restore_particle reads it)
      if (generation.is_flat())
      {
        const SampleStore &points = (generation.flat_final_points.size() > 0) ? generation.flat_final_points : generation.flat_points;
        this->best_parameters = points.parameters_at(i).deep_copy();
      }
      else
        this->best_parameters = generation[i]->back().parameters.deep_copy();
    }
  }
}

// esjd (C211): the tuned kernels' values for this move step, and each
// particle's rows; with a summary of the values in output.h5 (group tuning)
// (L1) the sequential worker's hooks, while a conditioned run moves
ParticleTuning* SMCMCMCMove::tuning_of(size_t i)
{
  if (!this->tuning_in_worker || this->tuners.empty() || (i >= this->particle_tunings.size()))
    return NULL;
  return &this->particle_tunings[i];
}

void SMCMCMCMove::score_tuning(size_t i, const Parameters &before, const Parameters &after)
{
  if (!this->tuning_in_worker)
    return;
  for (auto &t : this->tuners)
    t.second->score(i, before, after, this->particle_tunings[i]);
}

void SMCMCMCMove::prepare_tuning(SMCOutput* current_state, bool conditioned)
{
  // (A2) a path's SMC tunes nothing: its moves' tuning is the caller's
  if (this->path_run)
    return;
  if (!this->tuners_found)
  {
    this->tuners_found = true;
    this->tuners.clear();
    for (const ProposalKernel* kernel : this->mcmc->get_proposals())
    {
      SMCAdaptor* adaptor = kernel->get_smc_adaptor();
      std::vector<SMCAdaptor*> adaptors;
      if (CompositeSMCAdaptor* composite = dynamic_cast<CompositeSMCAdaptor*>(adaptor))
        adaptors = composite->get_parts();
      else if (adaptor != NULL)
        adaptors.push_back(adaptor);
      for (SMCAdaptor* a : adaptors)
        if (ESJDAdaptor* tuner = dynamic_cast<ESJDAdaptor*>(a))
          this->tuners.push_back(std::make_pair(kernel->get_instance_index(), tuner));
    }
  }
  if (this->tuners.empty())
    return;
  if (this->chains_only)
    for (auto &t : this->tuners)
      if (t.second->is_choice())
        Rcpp::stop("choose([...]) is used in SMC_with_MCMC, where the particles show which proposal moves them best "
                   "(in MCMC each chain would keep the proposal drawn at its start).");
  if (this->waste_free_chains > 0)
    Rcpp::stop("smc_adapt = esjd(…) is not available with waste-free SMC.");
  // ((L1) a conditioned run moves rich particles through the sequential
  // worker, which reads the tunings: no restriction on the factors)
  if (!conditioned && !this->can_move_flat() && (this->rich_chunk_mode() == 0))
    Rcpp::stop("smc_adapt = esjd(…) is not available for this model's SMC moves (the factors must be exact, "
               "annealed, or support parallel chunks or copies).");

  size_t N = this->number_of_particles;
  // its own stream from the run's seed (the moves' streams are unchanged)
  RandomNumberGenerator tuning_rng(*this->the_worker->get_rng());
  tuning_rng.seed(this->the_worker->get_seed() ^ 0x5DEECE66DULL);
  for (auto &t : this->tuners)
    t.second->update(tuning_rng, current_state, N);
  // pretune (C223): trial moves from each particle's starting state (as the
  // move starts it: its ancestor, restored on a flat generation, with the
  // cancelled factors evaluated)
  bool trials = false;
  for (auto &t : this->tuners)
    trials = trials || t.second->needs_trial_moves();
  if (trials)
  {
    Particles &generation = current_state->back();
    bool from_flat = generation.is_flat();
    const Parameters &restore_parameters =
      (from_flat && generation.adaptive_summaries_used) ? generation.last_trial_schedule
                                                         : this->sequencer.schedule_parameters;
    auto start = [&](size_t i) -> Particle {
      size_t ancestor = generation.ancestor_variables[i];
      Particle particle;
      if (from_flat)
        this->restore_particle(particle, generation, ancestor, restore_parameters);
      else
        particle = generation[ancestor]->back();
      if (this->cancelled_index != NULL)
        particle.evaluate_likelihoods(this->cancelled_index.get());
      return particle;
    };
    for (auto &t : this->tuners)
      if (t.second->needs_trial_moves())
        t.second->trial_moves(tuning_rng, N, start);
  }
  if (this->particle_tunings.size() != N)
    this->particle_tunings.resize(N);
  for (size_t i = 0; i < N; ++i)
  {
    ParticleTuning &tuning = this->particle_tunings[i];
    tuning.rows.clear();
    for (auto &t : this->tuners)
    {
      ParticleTuning::Row row;
      row.instance = t.first;
      row.values = t.second->column(i);
      row.adaptor = t.second;
      row.choice = t.second->is_choice();
      tuning.rows.push_back(row);
    }
  }

  // the values' summary, one row per move step and tuned kernel (written to
  // output.h5 with the output: write_step_records)
  if (!this->results_name.empty())
  {
    for (size_t k = 0; k < this->tuners.size(); ++k)
    {
      TuningRecord record;
      record.step = this->tuners[k].second->get_updates();
      record.tuner = k + 1;
      record.variable = stacked_display_name(this->tuners[k].second->get_variable());
      this->tuners[k].second->summary(record.names, record.numbers);
      this->tuning_records.push_back(std::move(record));
    }
  }
}

// the per-step records kept since the last write: group tuning/<tuner> (an
// attribute variable; datasets step and one per statistic) and group
// inner_particles/<factor> (datasets step, acceptance_rate,
// particles_before, particles_after), one value appended per step
void SMCMCMCMove::write_step_records(HighFive::File &file)
{
  for (const TuningRecord &record : this->tuning_records)
  {
    std::string group = "tuning/" + std::to_string(record.tuner);
    HighFive::Group grp = h5_ensure_group(file, group);
    if (!grp.hasAttribute("variable"))
    {
      h5_set_str_attr(grp, "variable", std::vector<std::string>(1, record.variable));
      h5_set_str_attr(grp, "statistics", record.names); // (their order, for the loader)
    }
    h5_append_double(file, group + "/step", double(record.step));
    for (size_t j = 0; j < record.names.size(); ++j)
      h5_append_double(file, group + "/" + record.names[j], record.numbers[j]);
  }
  this->tuning_records.clear();
  for (const ExchangeRecord &record : this->exchange_records)
  {
    std::string group = "inner_particles/" + std::to_string(record.factor);
    h5_ensure_group(file, group);
    h5_append_double(file, group + "/step", double(record.step));
    h5_append_double(file, group + "/acceptance_rate", record.acceptance_rate);
    h5_append_double(file, group + "/particles_before", double(record.before));
    h5_append_double(file, group + "/particles_after", double(record.after));
  }
  this->exchange_records.clear();
}

SMCOutput* SMCMCMCMove::specific_run()
{
  SMCOutput* simulation = this->initialise_smc();
  // progress (dev/plan.md 3.11): MCMC() counts iterations over the chains;
  // SMC shows the position along its sequence of targets (percent)
  double progress_total = 100.0;
  std::string progress_name = "SMC";
  if (this->progress_counts_iterations)
  {
    size_t iterations = (this->mcmc != NULL) ? this->mcmc->known_number_of_iterations() : 0;
    progress_total = (iterations > 0) ? double(iterations)*double(this->number_of_particles) : -1.0;
    progress_name = "MCMC";
  }
  ProgressScope progress(this->show_progress, progress_total, progress_name);
  this->simulate_smc(simulation);
  this->evaluate_smc(simulation);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* SMCMCMCMove::specific_initialise_smc()
{
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  output->log_likelihood = this->starting_log_evidence; // (DC-a)
  return output;
}

int SMCMCMCMove::rich_chunk_mode() const
{
  if ((dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL) ||
      (this->mcmc == NULL) || (this->factors == NULL))
    return 0;
  if (this->factors->supports_parallel_chunks())
    return 1;
  if (this->factors->supports_parallel_copies())
    return 2;
  return 0;
}

// (dev/efficiency.md item 3) the copies mode run sequentially: rather than a
// copy of the factors per group (whose outputs, and the particles moved from,
// would have to be copied and repointed), the SMC's own factors draw from the
// group's generator and seed counter, which give the draws a copy would make
// (each particle's are seeded from its own stream, and the results do not
// depend on how the chunks are grouped); the factors' own generator and seed
// counter, those of the SMC (an estimator and its factors draw from the
// same), are put back afterwards, also if the moves stop with an error
struct FactorsDrawingFromGroup
{
  Factors* factors;
  RandomNumberGenerator* own_rng;
  size_t* own_seed;
  FactorsDrawingFromGroup(Factors* factors_in, RandomNumberGenerator* group_rng, size_t* group_seed,
                          RandomNumberGenerator* own_rng_in, size_t* own_seed_in)
  : factors(factors_in), own_rng(own_rng_in), own_seed(own_seed_in)
  {
    if (this->factors != NULL)
      this->factors->redirect_random_numbers(group_rng, group_seed);
  }
  ~FactorsDrawingFromGroup()
  {
    if (this->factors != NULL)
      this->factors->redirect_random_numbers(this->own_rng, this->own_seed);
  }
};

void SMCMCMCMove::move_rich_in_chunks(Particles* next_particles,
                                      Particles* current_particles,
                                      bool copies)
{
  // SequentialSMCWorker::specific_move and the seed bookkeeping of
  // SMCWorker::move, grain_size particles at a time, each chunk with its own
  // stream, each particle's MoveOutput put in its own slot. A kernel that
  // adapts is copied for every chain (C98), which touches a static counter
  // of the kernels: such runs are chunked but not parallel.
  SMCWorker* worker = this->the_worker.get();
  size_t N = this->number_of_particles;
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  bool in_parallel = this->parallel && !this->mcmc->adapts();
  if (this->parallel && !in_parallel)
    this->parallel_refused = true;
  next_particles->particles.clear();
  next_particles->particles.resize(N);
  // (SMC² memory) this route makes its particles without the recycled
  // spares; freed now, not kept (each a chain's state, filter included)
  next_particles->spare.clear();

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);

  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     // the group's copy of the factors, drawing from its own
                     // generator and seed counter (run sequentially, the
                     // SMC's own factors drawing from them: FactorsDrawingFromGroup)
                     std::unique_ptr<Factors> own_factors;
                     RandomNumberGenerator group_rng;
                     size_t group_seed = 0;
                     const Factors* factors_for_group = this->factors.get();
                     const bool group_copy = copies && in_parallel;
                     std::unique_ptr<FactorsDrawingFromGroup> drawing;
                     if (group_copy)
                     {
                       own_factors.reset(this->factors->duplicate());
                       own_factors->redirect_random_numbers(&group_rng, &group_seed);
                       factors_for_group = own_factors.get();
                     }
                     else if (copies)
                       drawing.reset(new FactorsDrawingFromGroup(this->factors.get(), &group_rng, &group_seed, this->factor_rng_pointer(), this->factor_seed_pointer()));
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       size_t first = k*B;
                       size_t n = std::min(B, N - first);
                       RandomNumberGenerator local_rng(streams[k]);
                       for (size_t i = first; i < first + n; ++i)
                       {
                         const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[i]]->back();
                         MoveOutput* moved;
                         bool tuned = !this->tuners.empty();
                         if (copies)
                         {
                           // (C270) the group's generator too, from the
                           // particle's seed: an estimator that draws from it
                           // directly (the ensemble filter's measurement
                           // noise) then draws the same numbers whatever the
                           // grouping of the chunks (one group when run
                           // sequentially, several in parallel)
                           group_seed = size_t(local_rng());
                           group_rng.seed(group_seed);
                         }
                         if (group_copy)
                         {
                           Particle start = ancestor;
                           if (tuned)
                             start.tuning = &this->particle_tunings[i];
                           if ((start.factor_variables != NULL) && !start.factor_variables->repoint_to(factors_for_group))
                             Rcpp::stop("SMCMCMCMove::move_rich_in_chunks: the factors could not be repointed.");
                           moved = this->move(local_rng, start);
                           // what is kept outlives the group's copy
                           if (!moved->repoint_to(this->factors.get()))
                             Rcpp::stop("SMCMCMCMove::move_rich_in_chunks: the factors could not be repointed.");
                         }
                         else if (tuned)
                         {
                           Particle start = ancestor;
                           start.tuning = &this->particle_tunings[i];
                           moved = this->move(local_rng, start);
                         }
                         else
                         {
                           moved = this->move(local_rng, ancestor);
                         }
                         if (tuned)
                         {
                           for (auto &t : this->tuners)
                             t.second->score(i, ancestor.parameters, moved->back().parameters, this->particle_tunings[i]);
                           moved->back().tuning = NULL;
                         }
                         moved->back().previous_self = &ancestor;
                         next_particles->particles[i].reset(moved);
                       }
                     }
                   },
                   [&](size_t chunks_done)
                   {
                     if (this->progress_counts_iterations)
                     {
                       size_t iterations = this->mcmc->known_number_of_iterations();
                       ProgressReporter::instance().update(double(std::min(N, chunks_done*B))*double(iterations));
                     }
                   });

  if (copies && !in_parallel)
    this->repoint_after_drawing_from_group(next_particles);

  // as SMCWorker::move
  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
}

// (dev/efficiency.md item 3) after moves run sequentially in the copies mode
// (FactorsDrawingFromGroup): an output made while the factors drew from the
// group's generator may keep that generator (an ensemble filter's output has
// its own copy of the filter, which takes the filter's generator), so every
// kept particle is repointed to the SMC's factors, now drawing from their
// own again (for an output already pointing to them, only the generator)
void SMCMCMCMove::repoint_after_drawing_from_group(Particles* next_particles)
{
  for (auto i = next_particles->particles.begin(); i != next_particles->particles.end(); ++i)
    if ((*i != NULL) && !(*i)->repoint_to(this->factors.get()))
      Rcpp::stop("SMCMCMCMove: the factors could not be repointed after the moves.");
}

// (C2020) as can_simulate_flat, for a generation kept whole: the factors
// allow chunks (rich_chunk_mode), and nothing between the simulation and the
// SMC-fixed parts needs the whole generation (subspaces, transformations, the
// screens' surrogates, latent fields started from the generation, given or
// copied points, a reference, SAEM's or the score step's update, coupled
// pairs, draws by position or with a stream per point)
bool SMCMCMCMove::can_simulate_rich_in_chunks() const
{
  return !this->proposed_particles_inputted && (this->particle_simulator != NULL) && (this->initial_points == 0) &&
    (this->number_of_particles > 0) && this->field_starts.empty() && this->prior_points_subspaces.empty() &&
    this->transformations.empty() && !this->held_update && !this->coupled_pairs && this->reference.empty() &&
    ((this->mcmc == NULL) || (this->mcmc->get_surrogate_index() == NULL)) && !this->has_per_point_streams() &&
    !this->particle_simulator->draws_by_position() && (this->rich_chunk_mode() > 0);
}

// (C2020) the first generation, kept whole: what SequentialSMCWorker::
// specific_simulate, SMCWorker::simulate's seed bookkeeping and smcfixed_weight
// do, grain_size particles at a time, each chunk with its own stream (as
// simulate_generation_in_chunks does for a flat generation): in mode 2 each
// group of chunks has its own copy of the factors, each particle's draws
// from a seed counter set from its chunk's stream (kept for its SMC-fixed
// part), and the outputs kept are repointed to the main factors
void SMCMCMCMove::simulate_rich_in_chunks(SMCOutput* current_state)
{
  Particles* generation = current_state->add_particles();
  this->run_started_from_given = false;
  this->run_started_from_first_target = false;
  SMCWorker* worker = this->the_worker.get();
  const size_t N = this->number_of_particles;
  const size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  const size_t K = (N + B - 1)/B;
  const bool copies = (this->rich_chunk_mode() == 2);
  const bool in_parallel = this->parallel;
  const Index* index = this->index.get();

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);
  // the seed bookkeeping and resampling variables of SMCWorker::simulate
  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  generation->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);

  std::vector<std::unique_ptr<MoveOutput>> made(N);
  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     std::unique_ptr<Factors> own_factors;
                     RandomNumberGenerator group_rng;
                     size_t group_seed = 0;
                     const Factors* factors_for_group = this->factors.get();
                     std::unique_ptr<FactorsDrawingFromGroup> drawing;
                     if (copies && in_parallel)
                     {
                       own_factors.reset(this->factors->duplicate());
                       own_factors->redirect_random_numbers(&group_rng, &group_seed);
                       factors_for_group = own_factors.get();
                     }
                     else if (copies)
                       drawing.reset(new FactorsDrawingFromGroup(this->factors.get(), &group_rng, &group_seed,
                                                                 this->factor_rng_pointer(), this->factor_seed_pointer()));
                     Factors* drawing_factors = own_factors ? own_factors.get() : this->factors.get();
                     std::vector<size_t> point_seeds(B, 0);
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       const size_t first = k*B;
                       const size_t n = std::min(B, N - first);
                       RandomNumberGenerator local_rng(streams[k]);
                       std::vector<Particle> particles(n);
                       for (size_t j = 0; j < n; ++j)
                       {
                         if (copies)
                         {
                           group_seed = size_t(local_rng());
                           group_rng.seed(group_seed);
                         }
                         particles[j] = this->particle_simulator->simulate(local_rng, factors_for_group,
                                                                           &this->proposals_to_transform_for,
                                                                           &this->proposals_to_find_gradient_for,
                                                                           this->sequencer.schedule_parameters);
                         if (this->proposal_is_evaluated == true)
                           particles[j].previous_target_evaluated = this->particle_simulator->evaluate(particles[j]);
                         // (B2) a variable a factor owns that the draw did not
                         // give (a latent path), from the chunk's stream
                         if (factors_for_group->has_missing(particles[j].parameters))
                         {
                           drawing_factors->draw_missing(local_rng, particles[j].parameters);
                           LatentCandidates::remake_stores(particles[j]);
                         }
                         if (copies)
                           point_seeds[j] = group_seed;
                       }
                       for (size_t j = 0; j < n; ++j)
                       {
                         if (copies)
                         {
                           group_seed = point_seeds[j];
                           group_rng.seed(group_seed);
                         }
                         particles[j].evaluate_smcfixed_part_of_likelihoods(index);
                         // what is kept outlives the group's copy
                         if (own_factors && (particles[j].factor_variables != NULL) &&
                             !particles[j].factor_variables->repoint_to(this->factors.get()))
                           Rcpp::stop("SMCMCMCMove::simulate_rich_in_chunks: the factors could not be repointed.");
                         made[first + j].reset(new SinglePointMoveOutput(std::move(particles[j])));
                       }
                     }
                   });
  if (copies && !in_parallel)
  {
    for (auto &m : made)
      if ((m != NULL) && !m->repoint_to(this->factors.get()))
        Rcpp::stop("SMCMCMCMove::simulate_rich_in_chunks: the factors could not be repointed.");
  }
  for (auto &m : made)
    generation->push_back(m.release());
  this->complete_first_generation(*generation);
  generation->initialise_weights(); // (as SMC::simulate_proposal ends)
  this->smcfixed_done_in_chunks = true;
}

bool SMCMCMCMove::can_simulate_flat() const
{
  // the first generation can be simulated flat when the moves can start
  // from it (can_move_flat), its smcfixed parts use no random numbers and
  // give summaries, and the particles are simulated (not given)
  // ((L1) not when a latent field is to be started from its simulator: that
  // is done on the whole particles of the first generation)
  // ((DA4) not with initial_points: the first generation is A points copied)
  return !this->proposed_particles_inputted && (this->particle_simulator != NULL) && this->field_starts.empty() &&
    (this->initial_points == 0) &&
    (this->number_of_particles > 0) && this->can_move_flat() &&
    this->factors->supports_flat_generations(this->index.get());
}

bool SMCMCMCMove::can_move_flat() const
{
  // Conditions (dev/plan.md 2.6a, G3): the moves read the cached factor
  // values (so the cancelled factors are evaluated before each run, as in
  // move()); one kernel shared by all chains (no adaptation); a run length
  // fixed in advance (iterations(n): no termination reading the chain); and
  // every factor restorable from its summary (the SMC's factors) or
  // reinitialisable (the cancelled ones).
  // (CS2b-2: a conditional run keeps rich generations, for its particle 0)
  if (this->force_rich_generations || this->move_only_after_resampling || !this->reference.empty())
    return false;
  // (DA2) surrogates are not restored from a flat point's summaries
  if ((this->mcmc != NULL) && (this->mcmc->get_surrogate_index() != NULL))
    return false;
  return this->flat_move_conditions();
}

std::string SMCMCMCMove::flat_move_obstacle() const
{
  if (this->force_rich_generations)
    return "this SMC keeps its generations rich";
  if (this->move_only_after_resampling)
    return "the particles move only after resampling";
  if (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL)
    return "this SMC's worker cannot keep flat generations";
  if (this->mcmc == NULL)
    return "there are no moves";
  if (!this->mcmc->reads_cached_factors())
    return "a move does not read the factors' cached values";
  if (this->mcmc->adapts())
    return "a move adapts (adaptive moves need each chain's own history)";
  if (this->mcmc->known_number_of_iterations() == 0)
    return "the moves' number of iterations is not fixed";
  std::vector<std::string> diagnostics;
  this->mcmc->diagnostic_names(diagnostics);
  if (!diagnostics.empty())
    return "a move records per-iteration diagnostics (e.g. nuts)";
  if (this->factors == NULL)
    return "there are no factors";
  return this->factors->flat_move_obstacle(this->index.get(), this->cancelled_index.get());
}

bool SMCMCMCMove::flat_move_conditions() const
{
  if (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL)
    return false;
  if ((this->mcmc == NULL) || !this->mcmc->reads_cached_factors() || this->mcmc->adapts())
    return false;
  if (this->mcmc->known_number_of_iterations() == 0)
    return false;
  // moves with per-iteration diagnostics (nuts, C212) record them in each
  // chain's output, so they run on the rich path (a nuts iteration costs many
  // gradients: the flat path's saving is negligible there)
  std::vector<std::string> diagnostics;
  this->mcmc->diagnostic_names(diagnostics);
  if (!diagnostics.empty())
    return false;
  if ((this->factors == NULL) || !this->factors->supports_flat_moves(this->index.get(), this->cancelled_index.get()))
    return false;
  return true;
}

void SMCMCMCMove::restore_particle(Particle &particle,
                                   const Particles &generation,
                                   size_t row,
                                   const Parameters &restore_parameters) const
{
  // What a copy of the rich ancestor would be, for everything the moves
  // read: its variables (the SMC sequence variables stay shared with the
  // sequencer, as in every particle of this SMC), its factor outputs as its
  // last evaluation left them, and a new proposal store (gradients and
  // transforms are recomputed from the variables when needed).
  if (particle.parameters.vector_size() == 0)
    particle.parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  // a generation made by moves keeps its chains' final states; one simulated
  // from the proposal keeps its points (one per particle)
  const SampleStore &points = (generation.flat_final_points.size() > 0) ? generation.flat_final_points
                                                                        : generation.flat_points;
  points.assign_into(row, particle.parameters);
  if (particle.factor_variables == NULL)
    particle.factor_variables.reset(this->factors->simulate_factor_variables(particle.parameters));
  particle.factor_variables->set_particle(&particle);
  if (!particle.factor_variables->restore_from_summary(this->index.get(),
                                                      this->cancelled_index.get(),
                                                      generation.adaptive_summaries.colptr(row),
                                                      restore_parameters))
    Rcpp::stop("SMCMCMCMove::restore_particle: the factors of a particle could not be restored.");
  if (particle.ensemble_factor_variables != NULL)
  {
    particle.ensemble_factor_variables.reset();
    particle.ensemble_factor_variables.reset();
  }
  particle.current_proposal_store.clear();
  particle.simulate_proposal_variables(&this->proposals_to_transform_for,
                                       &this->proposals_to_find_gradient_for);
  particle.accepted_outputs.clear();
  particle.previous_self = NULL;
  particle.previous_target_evaluated = generation.adaptive_previous_targets[row];
  particle.target_evaluated = generation.adaptive_previous_targets[row];
  particle.subsample_previous_target_evaluated = 0.0;
  particle.subsample_target_evaluated = 0.0;
  particle.previous_ensemble_target_evaluated = 0.0;
  particle.subsample_previous_ensemble_target_evaluated = 0.0;
  particle.ensemble_target_evaluated = 0.0;
  particle.subsample_ensemble_target_evaluated = 0.0;
}

void SMCMCMCMove::move_waste_free(Particles* next_particles,
                                  Particles* current_particles,
                                  size_t generation)
{
  // Waste-free SMC (Dau & Chopin 2020, Algorithm 2; dev/plan.md 2.7). The N
  // weighted points of the current generation give M ancestors, by
  // stratified resampling with the generation's first M resampling
  // variables; chain m starts at ancestor a_m and makes P - 1 = N/M - 1 MCMC
  // moves (the MCMC termination is not used); all its P states, the
  // ancestor included, are particles of the next generation, each with the
  // values a moved particle carries (its variables, factor records, adaptive
  // summary and its target over the SMC's index, the next weights' previous
  // target). The ancestor of particle m*P + s is a_m. Chunks are groups of
  // chains, each with its own stream; in parallel when asked.
  WasteFreeChains plan = this->plan_waste_free_chains(next_particles, current_particles, generation);
  const size_t N = this->number_of_particles, M = plan.M, P = plan.P, B = plan.B, K = plan.K;
  const std::vector<size_t> &chain_ancestors = plan.ancestors;
  const bool conditional = (plan.reference_chain != NULL);
  const std::vector<Particle>* reference_chain = plan.reference_chain;
  bool from_flat = current_particles->is_flat();
  const Parameters &restore_parameters =
    (from_flat && current_particles->adaptive_summaries_used) ? current_particles->last_trial_schedule
                                                               : this->sequencer.schedule_parameters;

  next_particles->flat = true;
  next_particles->flat_size = N;
  next_particles->adaptive_previous_targets.set_size(N);

  bool keep_records = this->write_factor_output;
  size_t number_of_records = 0;
  int summary_size = -1;
  std::once_flag setup;

  std::vector<RandomNumberGenerator> &streams = plan.streams;

  auto keep_state = [&](Particle &state, size_t row, std::vector<double> &records)
  {
    const FactorVariables* factor_variables = state.factor_variables.get();
    int size = (factor_variables == NULL) ? -1 : factor_variables->adaptive_summary_size(this->index.get());
    std::call_once(setup, [&]()
    {
      if (keep_records && (state.factor_variables != NULL))
      {
        if (!state.factor_variables->has_compact_values())
          Rcpp::stop("SMCMCMCMove::move_waste_free: a factor has no compact record.");
        number_of_records = state.factor_variables->number_of_compact_values();
        next_particles->flat_points.set_number_of_extra_columns(number_of_records);
        next_particles->flat_record_writer.reset(state.factor_variables->duplicate());
        next_particles->flat_record_writer->set_particle(NULL);
      }
      next_particles->flat_points.prepare(state.parameters, N);
      if (size < 0)
        Rcpp::stop("SMCMCMCMove::move_waste_free: a factor has no adaptive summary.");
      summary_size = size;
      next_particles->adaptive_summaries.set_size(size_t(summary_size), N);
      next_particles->flat_summary_evaluator.reset(factor_variables->duplicate());
      next_particles->flat_summary_evaluator->set_particle(NULL);
      next_particles->adaptive_summary_evaluator = next_particles->flat_summary_evaluator.get();
      next_particles->adaptive_summary_index = this->index.get();
      next_particles->adaptive_summary_state = 1;
    });
    if (size != summary_size)
      Rcpp::stop("SMCMCMCMove::move_waste_free: the particles' adaptive summaries differ in size.");
    if (number_of_records > 0)
    {
      records.resize(number_of_records);
      state.factor_variables->compact_values(records.data());
      next_particles->flat_points.set_point(row, state.parameters, records.data());
    }
    else
    {
      next_particles->flat_points.set_point(row, state.parameters);
    }
    if (summary_size > 0)
      factor_variables->adaptive_summary(this->index.get(), next_particles->adaptive_summaries.colptr(row));
    next_particles->adaptive_previous_targets[row] = state.get_cached_likelihoods(this->index.get());
  };

  run_chunk_groups(0, K, this->parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     Particle current;
                     Particle scratch;
                     std::vector<double> records;
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       size_t first = k*B;
                       size_t n = std::min(B, M - first);
                       RandomNumberGenerator local_rng(streams[k]);
                       for (size_t m = first; m < first + n; ++m)
                       {
                         size_t ancestor = chain_ancestors[m];
                         if (from_flat)
                           this->restore_particle(current, *current_particles, ancestor, restore_parameters);
                         else
                           current = (*current_particles)[ancestor]->back();
                         if (this->cancelled_index != NULL)
                           current.evaluate_likelihoods(this->cancelled_index.get());
                         keep_state(current, m*P, records);
                         size_t s = 1;
                         if (conditional && (m == 0))
                         {
                           // (CS2b-3) the reference's states, then forwards from the reference point
                           for (; s < reference_chain->size(); ++s)
                           {
                             current = (*reference_chain)[s];
                             current.tell_factors_to_forget_they_were_already_written_to_file();
                             keep_state(current, s, records);
                           }
                         }
                         for (; s < P; ++s)
                         {
                           this->mcmc->move_in_place(local_rng, current, scratch);
                           this->mcmc->evaluate_unadjusted_factors(current); // (C538: each state is kept)
                           current.tell_factors_to_forget_they_were_already_written_to_file();
                           keep_state(current, m*P + s, records);
                         }
                       }
                     }
                   });

  this->finish_waste_free_step(next_particles);
}

Parameters SMCMCMCMove::point_of(const Particles &generation, size_t i) const
{
  if (!generation.is_flat())
    return generation.particles[i]->back().parameters;
  Particle point;
  this->restore_particle(point, generation, i, this->sequencer.schedule_parameters);
  return point.parameters;
}

// (dev/efficiency.md W2) why the rich waste-free move cannot run ("" if it can)
std::string SMCMCMCMove::rich_waste_free_obstacle() const
{
  if (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL)
    return "this SMC's worker cannot make waste-free chains";
  if (this->mcmc == NULL)
    return "there are no moves";
  if (this->mcmc->adapts())
    return "a move adapts (a waste-free chain's kernel is fixed during the step)";
  if (this->move_only_after_resampling)
    return "the particles move only after resampling";
  return "";
}

void SMCMCMCMove::waste_free_step(Particles* next_particles, Particles* current_particles, size_t generation,
                                  bool flat_possible, const std::string &who)
{
  if (this->adaptive_termination() != NULL)
    Rcpp::stop(who + " needs a fixed number of MCMC iterations, not adaptive_iterations.");
  if (flat_possible)
  {
    this->move_waste_free(next_particles, current_particles, generation);
    return;
  }
  const std::string rich = this->rich_waste_free_obstacle();
  if (!rich.empty())
  {
    const std::string flat = this->flat_move_obstacle();
    Rcpp::stop(who + " is not available here: " + rich + (flat.empty() ? std::string() : " (and for flat generations: " + flat + ")") + ".");
  }
  this->move_waste_free_rich(next_particles, current_particles, generation);
}

static bool particle_moved(const Particle &now, const Particle &before);

// (dev/efficiency.md W2) the waste-free move with every state kept as a rich
// particle: the chains of W1's plan (the same ancestors, rows and streams as
// the flat move), each state a copy of the chain's particle after its move
// (its factor outputs as the move left them, its target over the SMC's index
// cached for the next weights), the ancestor itself as state 0. It needs no
// summaries, so it serves factors that change with a parameter sequence. In
// a conditional run (CS2b-3) chain 0's states up to the reference point are
// the reference chain's. Chunks of chains run in groups, in parallel when the
// factors allow it (with a copy of the factors per group, as
// move_rich_in_chunks), each chunk with its own stream: parallel = sequential.
void SMCMCMCMove::move_waste_free_rich(Particles* next_particles,
                                       Particles* current_particles,
                                       size_t generation)
{
  if (current_particles->is_flat())
    Rcpp::stop("SMCMCMCMove::move_waste_free_rich: the current generation is flat.");
  WasteFreeChains plan = this->plan_waste_free_chains(next_particles, current_particles, generation);
  const size_t N = this->number_of_particles, M = plan.M, P = plan.P, B = plan.B, K = plan.K;
  const int mode = this->rich_chunk_mode();
  const bool copies = (mode == 2);
  const bool in_parallel = this->parallel && (mode > 0);
  if (this->parallel && !in_parallel)
    this->parallel_refused = true;
  next_particles->particles.clear();
  next_particles->particles.resize(N);
  next_particles->spare.clear(); // (SMC² memory, as move_rich_in_chunks)
  // (W4) each chunk's moves and accepted moves (a chunk is run by one group)
  std::vector<size_t> moves_in_chunk(K, 0), accepted_in_chunk(K, 0);

  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     std::unique_ptr<Factors> own_factors;
                     RandomNumberGenerator group_rng;
                     size_t group_seed = 0;
                     const Factors* factors_for_group = this->factors.get();
                     // (item 3) run sequentially, the SMC's own factors draw
                     // from the group's generator: no copies, no repointing
                     const bool group_copy = copies && in_parallel;
                     std::unique_ptr<FactorsDrawingFromGroup> drawing;
                     if (group_copy)
                     {
                       own_factors.reset(this->factors->duplicate());
                       own_factors->redirect_random_numbers(&group_rng, &group_seed);
                       factors_for_group = own_factors.get();
                     }
                     else if (copies)
                       drawing.reset(new FactorsDrawingFromGroup(this->factors.get(), &group_rng, &group_seed, this->factor_rng_pointer(), this->factor_seed_pointer()));
                     auto use_group_factors = [&](Particle &particle) {
                       if (group_copy && (particle.factor_variables != NULL) && !particle.factor_variables->repoint_to(factors_for_group))
                         Rcpp::stop("SMCMCMCMove::move_waste_free_rich: the factors could not be repointed.");
                     };
                     Particle current;
                     Particle scratch;
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       size_t first = k*B;
                       size_t n = std::min(B, M - first);
                       RandomNumberGenerator local_rng(plan.streams[k]);
                       for (size_t m = first; m < first + n; ++m)
                       {
                         const Particle &ancestor = (*current_particles)[plan.ancestors[m]]->back();
                         // a kept state: a copy pointing at the SMC's own factors
                         auto keep = [&](const Particle &state, size_t row) {
                           Particle kept = state;
                           if (group_copy && (kept.factor_variables != NULL) && !kept.factor_variables->repoint_to(this->factors.get()))
                             Rcpp::stop("SMCMCMCMove::move_waste_free_rich: the factors could not be repointed.");
                           kept.target_evaluated = kept.get_cached_likelihoods(this->index.get());
                           kept.previous_self = &ancestor;
                           kept.tuning = NULL;
                           next_particles->particles[row].reset(new SinglePointMoveOutput(std::move(kept)));
                         };
                         current = ancestor;
                         current.tuning = NULL;
                         if (this->cancelled_index != NULL)
                           current.evaluate_likelihoods(this->cancelled_index.get());
                         keep(current, m*P);
                         size_t s = 1;
                         if ((plan.reference_chain != NULL) && (m == 0))
                         {
                           for (; s < plan.reference_chain->size(); ++s)
                           {
                             current = (*plan.reference_chain)[s];
                             current.tell_factors_to_forget_they_were_already_written_to_file();
                             keep(current, s);
                           }
                         }
                         use_group_factors(current);
                         for (; s < P; ++s)
                         {
                           if (copies)
                           {
                             group_seed = size_t(local_rng());
                             group_rng.seed(group_seed);
                           }
                           this->mcmc->move_in_place(local_rng, current, scratch);
                           this->mcmc->evaluate_unadjusted_factors(current); // (C538: each state is kept)
                           current.tell_factors_to_forget_they_were_already_written_to_file();
                           moves_in_chunk[k] += 1;
                           if (particle_moved(current, next_particles->particles[m*P + s - 1]->back()))
                             accepted_in_chunk[k] += 1;
                           keep(current, m*P + s);
                         }
                       }
                     }
                   });

  size_t moves = 0, accepted = 0;
  for (size_t k = 0; k < K; ++k)
  {
    moves += moves_in_chunk[k];
    accepted += accepted_in_chunk[k];
  }
  this->last_waste_free_acceptance = (moves > 0) ? double(accepted)/double(moves) : 0.0;
  if (copies && !in_parallel)
    this->repoint_after_drawing_from_group(next_particles);
  this->finish_waste_free_step(next_particles);
}

// (dev/efficiency.md W1) the chains of a waste-free step, shared by the flat
// move (move_waste_free) and the rich one (W2): M ancestors from the N
// weighted points of the current generation (stratified with its first M
// resampling variables; in a conditional run (CS2b-3) chain 0 from the
// previous reference point's row and the others multinomial, each from its
// own uniform resampling variable), the ancestor of every particle of the
// next generation (m*P + s from a_m), equal weights for the next generation
// (every step resamples), and the chunks (groups of chains) with a stream each
SMCMCMCMove::WasteFreeChains SMCMCMCMove::plan_waste_free_chains(Particles* next_particles,
                                                                 Particles* current_particles,
                                                                 size_t generation) const
{
  WasteFreeChains plan;
  SMCWorker* worker = this->the_worker.get();
  const size_t N = this->number_of_particles;
  const size_t M = this->waste_free_chains;
  if ((M == 0) || (M > N) || ((N % M) != 0))
    Rcpp::stop("SMC_with_MCMC: waste_free_chains must divide the number of particles.");
  const size_t P = N/M;
  plan.M = M;
  plan.P = P;
  plan.B = ((this->chunk_size == 0) || (this->chunk_size > M)) ? M : this->chunk_size;
  plan.K = (M + plan.B - 1)/plan.B;

  arma::colvec weights = exp(current_particles->normalised_log_weights - log_sum_exp(current_particles->normalised_log_weights));
  arma::colvec cumulative = cumsum(weights/arma::accu(weights));
  plan.ancestors.assign(M, 0);
  if (!this->reference.empty())
  {
    if ((generation == 0) || (generation >= this->reference_rows.size()) || (generation >= this->reference_chain_states.size()))
      Rcpp::stop("A conditional run with waste-free chains has more generations than its reference.");
    plan.reference_chain = &this->reference_chain_states[generation];
    if (plan.reference_chain->empty() || (plan.reference_chain->size() > P))
      Rcpp::stop("A conditional run with waste-free chains: the reference chain does not fit the chains of the run.");
    const size_t r = this->reference_rows[generation - 1];
    plan.ancestors[0] = r;
    const bool multinomial = !this->is_resampling_scheme_given() || (this->get_resampling_scheme() == ResamplingScheme::multinomial);
    if ((this->coupled_draws != NULL) && !multinomial)
    {
      // (unbiased MCMC, UM-21) a coupled run with a scheme that draws its
      // ancestors jointly: as below (the rows in a uniformly random order
      // for stratified, then the scheme conditional on chain 0 keeping row
      // r), with the order and the scheme's uniforms from fresh streams
      // seeded from the run's generator, which is then used by the same
      // amount whatever the weights; the other chains' ancestors put in a
      // uniformly random order, recorded (chain X) or paired with X's (chain
      // Y), as conditional_resample does (UM-20)
      RandomNumberGenerator rows, common, extra, order;
      rows.seed(size_t((*this->rng)()));
      common.seed(size_t((*this->rng)()));
      extra.seed(size_t((*this->rng)()));
      order.seed(size_t((*this->rng)()));
      std::vector<size_t> row_order(N);
      for (size_t i = 0; i < N; ++i)
        row_order[i] = i;
      if (this->get_resampling_scheme() == ResamplingScheme::stratified)
        for (size_t i = N; i > 1; --i)
          std::swap(row_order[i - 1], row_order[std::min(size_t(runif(rows)*double(i)), i - 1)]);
      arma::colvec shuffled(N);
      size_t r_at = 0;
      for (size_t i = 0; i < N; ++i)
      {
        shuffled[i] = weights[row_order[i]];
        if (row_order[i] == r)
          r_at = i;
      }
      std::vector<size_t> drawn;
      coupled_conditional_resample_ancestors_at(this->get_resampling_scheme(), shuffled/arma::accu(shuffled), r_at, common, extra, drawn, M);
      for (size_t m = 0; m < M; ++m)
        plan.ancestors[m] = row_order[drawn[m]];
      this->coupled_draws->arrange("waste-free " + std::to_string(generation), plan.ancestors, 1, order);
    }
    else if (multinomial)
    {
      // the other chains multinomially (each independently, from its own
      // stored uniform)
      for (size_t m = 1; m < M; ++m)
      {
        double v = current_particles->resampling_variables[m];
        size_t a = 0;
        while ((a < N - 1) && (cumulative[a] < v))
          a = a + 1;
        plan.ancestors[m] = a;
      }
      // (unbiased MCMC, UM-21) a coupled run: these independent draws
      // recorded (chain X) or coupled maximally with X's (chain Y)
      if (this->coupled_draws != NULL)
        this->coupled_draws->couple("waste-free " + std::to_string(generation), weights/arma::accu(weights), plan.ancestors, 1);
    }
    else
    {
      // (C385, conditional-smc.md D1) the run's scheme conditional on chain 0
      // keeping the reference's row r, with r where it is in the order
      // (resampling_scheme.cpp: moving it to the front made stratified and
      // systematic depend on which row is the reference, and biased them)
      // (stratified: the rows in a uniformly random order first: the reference chain is
      // always chain 0, so its row is always among the first P, and an
      // order-dependent scheme (stratified) then saw it at a place no other
      // row has; it came out biased (u's mean about 0.8% low, z near -3 in
      // each of seven runs). Shuffled, the scheme is still unbiased.)
      // Systematic needs no shuffle: its points U + i/M, U uniform, are
      // invariant in law under any rotation of the order, so the reference's
      // place does not matter (exact without it, and it keeps systematic's
      // better mixing); residual and multinomial do not depend on the order.
      std::vector<size_t> order(N);
      for (size_t i = 0; i < N; ++i)
        order[i] = i;
      if (this->get_resampling_scheme() == ResamplingScheme::stratified)
        for (size_t i = N; i > 1; --i)
          std::swap(order[i - 1], order[std::min(size_t(runif(*this->rng)*double(i)), i - 1)]);
      arma::colvec shuffled(N);
      size_t r_at = 0;
      for (size_t i = 0; i < N; ++i)
      {
        shuffled[i] = weights[order[i]];
        if (order[i] == r)
          r_at = i;
      }
      std::vector<size_t> drawn;
      conditional_resample_ancestors_at(this->get_resampling_scheme(), shuffled/arma::accu(shuffled), r_at, *this->rng, drawn, M);
      for (size_t m = 0; m < M; ++m)
        plan.ancestors[m] = order[drawn[m]];
    }
  }
  else if (this->get_resampling_scheme() == ResamplingScheme::stratified)
  {
    size_t j = 0;
    for (size_t m = 0; m < M; ++m)
    {
      double v = (current_particles->resampling_variables[m] + double(m))/double(M);
      while ((j < N - 1) && (cumulative[j] < v))
        j = j + 1;
      plan.ancestors[m] = j;
    }
  }
  else
  {
    // (C366) M chains' ancestors by the run's other scheme, from the same uniforms
    plan.ancestors = resample_ancestors(this->get_resampling_scheme(), weights/arma::accu(weights), current_particles->resampling_variables, M);
  }
  current_particles->ancestor_variables.assign(N, 0);
  for (size_t m = 0; m < M; ++m)
    for (size_t s = 0; s < P; ++s)
      current_particles->ancestor_variables[m*P + s] = plan.ancestors[m];
  current_particles->resampled_flag = true;
  // (LW) the next generation is M chains: M units in the variance estimate
  next_particles->chains = M;
  // every step resamples: the new particles start with equal weights
  // (add_particles copied the current weights if the resampling criterion
  // had not resampled)
  next_particles->previous_normalised_log_weights.set_size(N);
  next_particles->previous_normalised_log_weights.fill(-log(double(N)));

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  plan.streams = chunk_streams(first_stream, plan.K);
  return plan;
}

// the seed bookkeeping after a waste-free step, as SMCWorker::move's
void SMCMCMCMove::finish_waste_free_step(Particles* next_particles)
{
  SMCWorker* worker = this->the_worker.get();
  const size_t N = this->number_of_particles;
  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
}

void SMCMCMCMove::move_flat(Particles* next_particles,
                            Particles* current_particles)
{
  // The steps of SequentialSMCWorker::specific_move with this->move() and
  // MCMC::run for each particle, then the seed bookkeeping of SMCWorker::move.
  // The chunks run in order, or in parallel (G4, G5), each with its own
  // stream and writing only its own particles' rows: a chain of
  // `iterations` moves stores iterations/thin states, so particle i's states
  // are rows [i*m, (i+1)*m) of the chain store.
  SMCWorker* worker = this->the_worker.get();
  size_t N = this->number_of_particles;
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  size_t iterations = this->mcmc->known_number_of_iterations();
  size_t thin = std::max<size_t>(this->mcmc->get_thin(), 1);
  size_t burn_in = this->mcmc->get_burn_in();
  size_t m = (iterations > burn_in) ? (iterations - burn_in)/thin : 0; // (IF3, C420)
  bool from_flat = current_particles->is_flat();
  // the factor values a rich generation's particles held after the target
  // was chosen: those of the last trial target (SMC::finish_weighting_from_summaries)
  const Parameters &restore_parameters =
    (from_flat && current_particles->adaptive_summaries_used) ? current_particles->last_trial_schedule
                                                               : this->sequencer.schedule_parameters;

  // (WP, dev/algorithms/smc.md) each particle is its chain's final state:
  // only that state is stored (MCMC runs store every state)
  const bool final_only = this->final_states_only();
  const size_t stored_per_chain = final_only ? std::min<size_t>(m, 1) : m;
  next_particles->flat = true;
  next_particles->flat_size = N;
  next_particles->flat_output_lengths.assign(N, double(stored_per_chain));
  next_particles->adaptive_previous_targets.set_size(N);

  bool keep_records = this->write_factor_output;
  size_t number_of_records = 0;
  int summary_size = -1;
  // the first state to be stored, and the first particle to finish, fix the
  // layouts (every particle gives the same; set_point checks it)
  std::once_flag chain_setup;
  std::once_flag final_setup;

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);

  // a stored state, in row `row` of the chain store (as StandardMCMCOutput::record)
  auto store_state = [&](size_t row, Particle &current, std::vector<double> &records)
  {
    std::call_once(chain_setup, [&]()
    {
      if (keep_records && (current.factor_variables != NULL))
      {
        if (!current.factor_variables->has_compact_values())
          Rcpp::stop("SMCMCMCMove::move_flat: a factor has no compact record.");
        number_of_records = current.factor_variables->number_of_compact_values();
        next_particles->flat_points.set_number_of_extra_columns(number_of_records);
        next_particles->flat_record_writer.reset(current.factor_variables->duplicate());
        next_particles->flat_record_writer->set_particle(NULL);
      }
      next_particles->flat_points.prepare(current.parameters, N*stored_per_chain);
    });
    if (number_of_records > 0)
    {
      records.resize(number_of_records);
      current.factor_variables->compact_values(records.data());
      next_particles->flat_points.set_point(row, current.parameters, records.data());
    }
    else
    {
      next_particles->flat_points.set_point(row, current.parameters);
    }
  };

  auto run_chunk = [&](size_t k, Particle &current, Particle &scratch, std::vector<double> &records)
  {
    size_t first = k*B;
    size_t n = std::min(B, N - first);
    RandomNumberGenerator local_rng(streams[k]);

    for (size_t i = first; i < first + n; ++i)
    {
      size_t ancestor = current_particles->ancestor_variables[i];
      if (from_flat)
        this->restore_particle(current, *current_particles, ancestor, restore_parameters);
      else
        current = (*current_particles)[ancestor]->back();

      // as move(): the cancelled factors, then the run
      if (this->cancelled_index != NULL)
        current.evaluate_likelihoods(this->cancelled_index.get());
      // (esjd, C211: the particle's own tuning, and where it starts)
      bool tuned = !this->tuners.empty();
      Parameters before;
      if (tuned)
      {
        current.tuning = &this->particle_tunings[i];
        before = current.parameters;
      }

      size_t stored = 0;
      bool evaluated = true; // (C538: whether current's unadjusted factors are evaluated)
      for (size_t iteration = 1; iteration <= iterations; ++iteration)
      {
        this->mcmc->move_in_place(local_rng, current, scratch);
        evaluated = false;
        current.tell_factors_to_forget_they_were_already_written_to_file();
        if ((iteration % 1024) == 0)
        {
          check_interrupt(); // in long chains (dev/plan.md 3.11)
          if (this->progress_counts_iterations)
            ProgressReporter::instance().update(double(i)*double(iterations) + double(iteration));
        }
        if ((iteration <= burn_in) || ((thin > 1) && (((iteration - burn_in) % thin) != 0)))
          continue;
        if (final_only)
          continue;
        this->mcmc->evaluate_unadjusted_factors(current); // (C538: a kept state's record)
        evaluated = true;
        store_state(i*m + stored, current, records);
        ++stored;
      }

      if (tuned)
      {
        for (auto &t : this->tuners)
          t.second->score(i, before, current.parameters, this->particle_tunings[i]);
        current.tuning = NULL;
      }
      if (!evaluated)
        this->mcmc->evaluate_unadjusted_factors(current); // (C538)
      // (WP) the chain's final state, the particle's only stored one
      if (final_only && (stored_per_chain == 1))
        store_state(i, current, records);
      // as move(): the target over the SMC's index, which becomes the
      // particle's previous target (set_previous_target_evaluated_to_target_evaluated)
      double target = current.get_cached_likelihoods(this->index.get());
      const FactorVariables* factor_variables = current.factor_variables.get();
      int size = (factor_variables == NULL) ? -1 : factor_variables->adaptive_summary_size(this->index.get());
      std::call_once(final_setup, [&]()
      {
        next_particles->flat_final_points.prepare(current.parameters, N);
        if (size < 0)
          Rcpp::stop("SMCMCMCMove::move_flat: a factor has no adaptive summary.");
        summary_size = size;
        next_particles->adaptive_summaries.set_size(size_t(summary_size), N);
        next_particles->flat_summary_evaluator.reset(factor_variables->duplicate());
        next_particles->flat_summary_evaluator->set_particle(NULL);
        next_particles->adaptive_summary_evaluator = next_particles->flat_summary_evaluator.get();
        next_particles->adaptive_summary_index = this->index.get();
        next_particles->adaptive_summary_state = 1;
      });
      next_particles->flat_final_points.set_point(i, current.parameters);
      if (size != summary_size)
      {
        Rcpp::stop("SMCMCMCMove::move_flat: the particles' adaptive summaries differ in size.");
      }
      if (summary_size > 0)
        factor_variables->adaptive_summary(this->index.get(), next_particles->adaptive_summaries.colptr(i));
      next_particles->adaptive_previous_targets[i] = target;
    }
  };

  // the moves read the kernels and factors only (C98; checked by
  // supports_flat_moves, which admits exact and annealed-exact factors only)
  bool in_parallel = this->parallel && (this->factors != NULL) && this->factors->supports_parallel_chunks();
  if (this->parallel && !in_parallel)
    this->parallel_refused = true;
  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     Particle current;
                     Particle scratch;
                     std::vector<double> records;
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                       run_chunk(k, current, scratch, records);
                   },
                   [&](size_t chunks_done)
                   {
                     if (this->progress_counts_iterations)
                       ProgressReporter::instance().update(double(std::min(N, chunks_done*B))*double(iterations));
                   });

  // as SMCWorker::move
  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
}

// (WP, dev/algorithms/smc.md; owner, 2026-12-17) In an SMC with MCMC moves
// each particle is its chain's final state, in the output and for the
// adaptors (with waste-free chains every state is a particle). The chains'
// earlier states are draws for the previous target, which the particle's
// weight does not cover, so they are not kept. MCMC runs (chains_only),
// waste-free and coupled chains keep every state.
bool SMCMCMCMove::final_states_only() const
{
  return !this->chains_only && (this->waste_free_chains == 0) && !this->coupled_pairs;
}

// (WP) a generation whose chains recorded more than their final states (moves
// that adapt or record diagnostics record every state): the writers keep the
// final ones (Particles::keep_only_final_states)
void SMCMCMCMove::mark_final_states(Particles &generation) const
{
  generation.final_states_only = false;
  if (!this->final_states_only() || generation.is_flat() || (generation.size() == 0))
    return;
  generation.final_states_only = (generation.get_output_lengths().max() > 1.0);
}

// (dev/algorithms/smc.md OA2a) a flat copy of a generation: its points and
// unnormalised log weights, which is what the population adaptors read
// (population_points and population_weights, covariance_tools.cpp)
static Particles adaptor_population(const Particles &generation)
{
  Particles population;
  population.flat = true;
  if (generation.is_flat())
    population.flat_points = generation.flat_points;
  else
    for (const auto &particle : generation.particles)
      population.flat_points.append(particle->back().parameters);
  population.flat_size = population.flat_points.size();
  population.unnormalised_log_weights = generation.unnormalised_log_weights;
  return population;
}

void SMCMCMCMove::adapt_moves(SMCOutput* current_state)
{
  const size_t call = this->adaptation_calls++;
  if (this->adaptation_record)
  {
    this->adaptation_record->populations.push_back(adaptor_population(current_state->back()));
    this->adaptation_record->schedule.push_back(this->sequencer.has_schedule() ? this->sequencer.last_value() : arma::datum::nan);
  }
  if (this->adaptation_source == NULL)
  {
    this->mcmc->smc_adapt(current_state);
    return;
  }
  // the previous round's population for this step (chosen in R, by the
  // nearest position on the path's barrier scale)
  if (call >= this->adaptation_map.size())
    Rcpp::stop("SMC_with_MCMC with rounds: this round has more steps than the previous round's populations were matched to.");
  const size_t entry = this->adaptation_map[call];
  if (entry >= this->adaptation_source->populations.size())
    Rcpp::stop("SMC_with_MCMC with rounds: a step is matched to a population the previous round did not record.");
  SMCOutput stand_in;
  stand_in.hold_generation(this->adaptation_source->populations[entry]);
  this->mcmc->smc_adapt(&stand_in);
}

std::string SMCMCMCMove::surrogate_obstacle() const
{
  if (!this->transformations.empty())
    return "transformations or jumps between models change the particles between steps";
  if (!this->subspaces.empty() || !this->prior_points_subspaces.empty())
    return "subspaces are estimated from each step's particles";
  if (this->held_update)
    return "parameters are updated from each step's particles (saem or pgd)";
  if (this->coupled_pairs)
    return "it runs coupled pairs of chains";
  if (!this->reference.empty())
    return "it is a conditional run";
  if ((this->waste_free_chains > 0) && (this->mcmc != NULL) && this->mcmc->refreshes_screens())
    return "waste-free chains are used with refresh = TRUE (their moves do not refresh the surrogates)";
  return "";
}

void SMCMCMCMove::evaluate_surrogates(Particles &generation)
{
  const std::string obstacle = this->surrogate_obstacle();
  if (!obstacle.empty())
    Rcpp::stop("surrogate factors (screen = […]) in SMC with MCMC moves: not available when " + obstacle + ".");
  if (generation.is_flat())
    this->make_generation_whole(generation);
  const Index* surrogates = this->mcmc->get_surrogate_index();
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    // through the factors: the particle's target value is left as it is
    if (particle.factor_variables != NULL)
      particle.factor_variables->evaluate_likelihoods(surrogates);
  }
}

void SMCMCMCMove::update_multifidelity_between_steps()
{
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  if (vector_factors == NULL)
    return;
  for (size_t f = 0; f < vector_factors->number_of_likelihood_estimators(); ++f)
  {
    LikelihoodEstimator* estimator = vector_factors->get_likelihood_estimator(f);
    if (const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(estimator))
      estimator = annealed->get_annealed_estimator();
    if (MultifidelityLikelihoodEstimator* mf = dynamic_cast<MultifidelityLikelihoodEstimator*>(estimator))
      mf->update_between_steps();
  }
}

void SMCMCMCMove::refit_fitted_surrogates(Particles &generation)
{
  const Index* surrogates = (this->mcmc != NULL) ? this->mcmc->get_surrogate_index() : NULL;
  if ((surrogates == NULL) || (generation.size() == 0))
    return;
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  if (vector_factors == NULL)
    return;
  for (auto f = surrogates->begin(); f != surrogates->end(); ++f)
  {
    LikelihoodEstimator* estimator = vector_factors->get_likelihood_estimator(*f);
    if (const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(estimator))
      estimator = annealed->get_annealed_estimator();
    FittedSurrogateEstimator* fitted = dynamic_cast<FittedSurrogateEstimator*>(estimator);
    if (fitted == NULL)
      continue;
    if (generation.is_flat())
      this->make_generation_whole(generation);
    // the variables at each particle against its (unannealed) value of lik
    const size_t target = fitted->get_target_factor();
    std::vector<arma::colvec> rows;
    std::vector<double> values;
    for (size_t i = 0; i < generation.size(); ++i)
    {
      Particle &particle = generation[i]->back();
      const VectorFactorVariables* variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
      if (variables == NULL)
        continue;
      const LikelihoodEstimatorOutput* output = variables->get_output(target);
      if (output == NULL)
        continue;
      if (const AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(output))
        output = annealed->get_annealed_output();
      if ((output == NULL) || !std::isfinite(output->log_likelihood))
        continue;
      rows.push_back(fitted->features(particle.parameters));
      values.push_back(output->log_likelihood);
    }
    if (rows.empty())
      continue;
    arma::mat feature_rows(rows.size(), rows[0].n_elem);
    for (size_t r = 0; r < rows.size(); ++r)
      feature_rows.row(r) = rows[r].t();
    if (!fitted->refit(feature_rows, arma::colvec(values)))
      continue;
    // every particle's value of the surrogate at the new fit
    VectorIndex one(std::vector<size_t>(1, *f));
    for (size_t i = 0; i < generation.size(); ++i)
    {
      Particle &particle = generation[i]->back();
      if (particle.factor_variables != NULL)
        particle.factor_variables->evaluate_likelihoods(&one);
    }
  }
}

void SMCMCMCMove::update_annealed_surrogates(Particles &generation)
{
  const Index* surrogates = (this->mcmc != NULL) ? this->mcmc->get_surrogate_index() : NULL;
  if (surrogates == NULL)
    return;
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  if (vector_factors == NULL)
    return;
  // only the annealed ones: another surrogate's value does not change along
  // the sequence, and evaluating an estimate's output again (a filter's)
  // would not give its value again
  std::vector<size_t> annealed;
  for (auto f = surrogates->begin(); f != surrogates->end(); ++f)
    if (dynamic_cast<const AnnealedLikelihoodEstimator*>(vector_factors->get_likelihood_estimator(*f)) != NULL)
      annealed.push_back(*f);
  if (annealed.empty())
    return;
  if (generation.is_flat())
    this->make_generation_whole(generation);
  VectorIndex annealed_index(annealed);
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    if (particle.factor_variables != NULL)
      particle.factor_variables->evaluate_smcadaptive_part_given_smcfixed_likelihoods(&annealed_index);
  }
}

void SMCMCMCMove::prepare_screen_tolerance()
{
  const MCMC::ScreenPass* pass = (this->mcmc != NULL) ? this->mcmc->get_screen_pass() : NULL;
  if (pass == NULL)
    return;
  // a placeholder until the first pilot (the first generation's surrogate
  // values are reset at the chosen tolerance by restore_from_summary)
  if (this->sequencer.schedule_parameters.find_vector(pass->variable) == NULL)
    this->sequencer.schedule_parameters[pass->variable] = 1.0;
}

void SMCMCMCMove::choose_screen_tolerance(Particles &generation)
{
  const MCMC::ScreenPass* pass = (this->mcmc != NULL) ? this->mcmc->get_screen_pass() : NULL;
  if (pass == NULL)
    return;
  const Index* first = this->mcmc->first_stage_factors();
  if ((first == NULL) || (generation.size() == 0))
    return;
  if (generation.is_flat())
    this->make_generation_whole(generation);
  const size_t n = generation.size();
  // trial proposals (discarded), and each point's first-stage summary
  std::vector<Particle> trials(n);
  std::vector<double> log_terms(n, 0.0);
  std::vector<bool> made(n, false);
  int m = -1;
  for (size_t i = 0; i < n; ++i)
  {
    Particle &current = generation[i]->back();
    if (current.factor_variables == NULL)
      continue;
    // (the factors that cancel in the weights, the priors when they are the
    // importance proposal, are evaluated only on a move's copy of the
    // particle, just before its run: here first, or the first step's ratios
    // read them unevaluated; through the factors, the target value is left)
    if (this->cancelled_index != NULL)
      current.factor_variables->evaluate_likelihoods(this->cancelled_index.get());
    made[i] = this->mcmc->screen_trial(*this->rng, current, trials[i], log_terms[i]);
    if (!made[i])
      Rcpp::stop("smc_adapt = pass(" + pass->variable + ", …): this move cannot make the pilot's trial proposals.");
    if (m < 0)
      m = current.factor_variables->adaptive_summary_size(first);
  }
  if (m < 0)
    Rcpp::stop("smc_adapt = pass(" + pass->variable + ", …): the first stage's factors cannot be evaluated again at another "
               "tolerance from what they stored (use an ABC sbi(…) surrogate).");
  arma::mat current_summaries(std::max(m, 1), n, arma::fill::zeros), trial_summaries(std::max(m, 1), n, arma::fill::zeros);
  for (size_t i = 0; i < n; ++i)
  {
    if (!made[i])
      continue;
    generation[i]->back().factor_variables->adaptive_summary(first, current_summaries.colptr(i));
    trials[i].factor_variables->adaptive_summary(first, trial_summaries.colptr(i));
  }
  // the expected number passing the first stage at tolerance eps
  Parameters at = this->sequencer.schedule_parameters.deep_copy();
  auto passing = [&](double eps) {
    at[pass->variable] = eps;
    double count = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      if (!made[i])
        continue;
      const double now = generation[i]->back().factor_variables->smcadaptive_from_summary(first, current_summaries.colptr(i), at);
      const double then = trials[i].factor_variables->smcadaptive_from_summary(first, trial_summaries.colptr(i), at);
      if (then == -arma::datum::inf)
        continue;
      const double log_alpha = log_terms[i] + then - now;
      if (std::isnan(log_alpha))
        continue;
      count += (log_alpha >= 0.0) ? 1.0 : std::exp(log_alpha);
    }
    return count;
  };
  const double A = double(pass->passing);
  double high = 1.0;
  while ((passing(high) < A) && (high < 1e12))
    high = 2.0 * high;
  double low = 0.0;
  for (size_t k = 0; k < 60; ++k)
  {
    const double mid = 0.5 * (low + high);
    if (passing(mid) < A)
      low = mid;
    else
      high = mid;
  }
  // the chosen tolerance, in place (the particles share the matrix), and the
  // particles' first-stage values at it
  this->sequencer.schedule_parameters[pass->variable] = high;
  for (size_t i = 0; i < n; ++i)
    if (made[i])
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(generation[i]->back().factor_variables.get());
      if (variables == NULL)
        Rcpp::stop("smc_adapt = pass(" + pass->variable + ", …): not available with this model's factors.");
      variables->set_values_from_summary(first, current_summaries.colptr(i), this->sequencer.schedule_parameters);
    }
  // (reuse = TRUE, Everitt & Rowińska) each trial is the particle's first
  // move: its first stage's values at the chosen tolerance, then decided
  // through the stages (the move's iterations follow as usual)
  if (pass->reuse)
  {
    for (size_t i = 0; i < n; ++i)
    {
      if (!made[i])
        continue;
      VectorFactorVariables* trial_variables = dynamic_cast<VectorFactorVariables*>(trials[i].factor_variables.get());
      if (trial_variables == NULL)
        Rcpp::stop("smc_adapt = pass(" + pass->variable + ", …, reuse = TRUE): not available with this model's factors.");
      trial_variables->set_values_from_summary(first, trial_summaries.colptr(i), this->sequencer.schedule_parameters);
      if (!this->mcmc->move_from_trial(*this->rng, generation[i]->back(), trials[i]))
        Rcpp::stop("smc_adapt = pass(" + pass->variable + ", …, reuse = TRUE): available for metropolis, metropolis_hastings "
                   "and independent_mh moves (not exchange).");
    }
  }
}

std::string SMCMCMCMove::adaptation_obstacle() const
{
  if (this->waste_free_chains > 0)
    return "waste_free_chains is used";
  if ((this->mcmc != NULL) && this->mcmc->adapts())
    return "a move adapts within each step (adapt = ...)";
  if (!this->subspaces.empty() || !this->prior_points_subspaces.empty())
    return "subspaces are estimated from each step's particles";
  if (!this->transformations.empty())
    return "transformations are estimated from each step's particles";
  if (this->held_update)
    return "parameters are updated from each step's particles (saem or pgd)";
  if (this->factors && this->factors->adapts_from_population())
    return "a factor adapts to each step's particles (at = adaptive)";
  if (this->mcmc != NULL)
    for (const ProposalKernel* kernel : this->mcmc->get_proposals())
    {
      SMCAdaptor* adaptor = kernel->get_smc_adaptor();
      std::vector<SMCAdaptor*> adaptors;
      if (CompositeSMCAdaptor* composite = dynamic_cast<CompositeSMCAdaptor*>(adaptor))
        adaptors = composite->get_parts();
      else if (adaptor != NULL)
        adaptors.push_back(adaptor);
      for (SMCAdaptor* a : adaptors)
      {
        if (dynamic_cast<ESJDAdaptor*>(a) != NULL)
          return "smc_adapt = esjd(...) is used (it tunes on trial moves of the current particles)";
        if (dynamic_cast<ScoreFitSMCAdaptor*>(a) != NULL)
          return "smc_adapt = score_fit(...) is used (it needs the current particles' scores)";
      }
    }
  return "";
}

void SMCMCMCMove::simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    this->prepare_screen_tolerance(); // (DA4)
    if (this->estimator_record)
      this->estimator_record->reset();
    if (this->schedule_history)
      *this->schedule_history = ScheduleHistory();
    // (dev/algorithms/smc.md OA2a) the adaptor populations: recorded afresh,
    // or given from another run's record, only where nothing else in a step
    // depends on its own particles
    this->adaptation_calls = 0;
    if (this->adaptation_record)
      *this->adaptation_record = AdaptationRecord();
    if (this->adaptation_record || this->adaptation_source)
    {
      const std::string obstacle = this->adaptation_obstacle();
      if (!obstacle.empty())
        Rcpp::stop("SMC_with_MCMC with rounds: not available when " + obstacle +
                   " (each round takes its moves' tuning from the previous round's particles).");
    }
    // Simulate from the proposal: in chunks, kept flat with each point's
    // adaptive summary, when the moves that follow can start from a flat
    // generation (dev/plan.md 2.6a; the points are kept to be moved)
    if (this->can_simulate_flat())
    {
      this->simulate_generation_in_chunks(current_state, NULL, true, this->index.get(), true);
    }
    else if (this->can_simulate_rich_in_chunks())
    {
      this->simulate_rich_in_chunks(current_state); // (C2020)
    }
    else
    {
      // ((ML1c) not for saem's or pgd's first draw from the prior, whole
      // particles: cheap beside the steps, which are in parallel; nor for
      // unbiased MCMC's starting points, cheap beside the pairs; (C1764,
      // owner: "Skip first generation") nor given initial values, which are
      // only evaluated, cheap beside the chains that are run in parallel)
      if (this->parallel && !this->held_update && !this->coupled_pairs && !this->proposed_particles_inputted)
        this->parallel_refused = true;
      this->simulate_proposal(current_state);
    }
    // (AS13) a prior points subspace: the initial rows share an active part
    this->share_initial_active_parts(current_state);
    // (AS7) the transformations of the initial particles (the first
    // reprojection: an exact draw from the first target in the first basis)
    this->apply_transformations(current_state, true);
    this->record_subspaces(current_state->back());
    // (DA2) the screens' surrogates at the first generation's points
    if ((this->mcmc != NULL) && (this->mcmc->get_surrogate_index() != NULL))
      this->evaluate_surrogates(current_state->back());
  }
  else
  {
    // (dev/plan.md 3.21 (c2)) the factors' inner states that follow this
    // SMC's target take the random part of their step (rare-event
    // ABC-SMC^2), before resampling, as in arXiv:2211.02172's algorithm 4
    this->advance_inner_states(current_state);
    this->last_step_moved = false;
    this->last_waste_free_acceptance = -1.0;

    // After the weighting, and before resampling and the moves, the weighted
    // generation approximates the current target (as in every SMC: SMC with
    // MCMC moves, generic SMC, particle filters), and its output row is
    // labelled with that target. Whatever is estimated from it here (a
    // subspace and its k, an adaptor's tuning) is that target's, and the moves
    // that follow are invariant for it. There is no off-by-one to correct here.

    // (R2a) the subspaces the moves read, from this step's particles
    this->estimate_subspaces(current_state);
    // (AS7) the TSMC transformations (e.g. the reprojection to a new subspace)
    this->apply_transformations(current_state);
    // (AS9) k on this generation (see the note above)
    this->record_subspaces(current_state->back());
    // (L4) the best particle so far, by this step's weights
    if (!this->best_power_variable.empty())
      this->track_best(current_state->back());
    // update MCMC proposals (OA2a: or from another run's recorded population)
    this->adapt_moves(current_state);
    
    current_state->normalise_and_resample_weights();
    // (c2') no move at a step without resampling, if asked
    if (this->move_only_after_resampling && !current_state->back().resampled_flag)
    {
      this->carry_generation(current_state);
      current_state->increment_smc_iteration();
      return;
    }
    // each particle's own tuning values (esjd, C211)
    this->prepare_tuning(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    this->refit_fitted_surrogates(*current_particles); // (DA5)
    this->update_multifidelity_between_steps(); // (DA4)
    this->update_annealed_surrogates(*current_particles); // (DA2)
    this->choose_screen_tolerance(*current_particles); // (DA4)
    Particles* next_particles = current_state->add_particles(current_particles);
    
    // (dev/plan.md 3.21 (c5)) the chains' iterations need not be stored when
    // the output is not written: only their final states are used (MCMC runs
    // and waste-free SMC use them all). (UM-18, a fault found on the way) A
    // kept run (integrate u with smc(…, keep = true)) is read again by
    // conditional_smc and sample_path, so its points are stored whether or not
    // the output is written: before, with write_factor_output = FALSE (the
    // default of unbiased_MCMC) its stored generations had no points.
    this->mcmc->set_store_iterations(this->chains_only || (this->waste_free_chains > 0) || this->outputs_written ||
                                     (this->lag == SMC::all_generations));
    this->mcmc->set_store_final_only(this->final_states_only()); // (WP)
    // (dev/plan.md 3.21 (c3)) adaptive_iterations: a pilot pass of one
    // iteration first
    this->start_adaptive_moves();
    if (this->coupled_pairs)
    {
      // (unbiased MCMC, UM-8.1) the chains are lagged coupled pairs
      this->move_coupled_pairs(next_particles,
                               current_particles);
    }
    else if (this->waste_free_chains > 0)
    {
      // (dev/efficiency.md W2) flat where the flat move applies, else rich
      this->waste_free_step(next_particles, current_particles, current_state->get_smc_iteration() + 1,
                            this->can_move_flat(), "SMC_with_MCMC: waste_free_chains");
    }
    else if (this->can_move_flat())
    {
      this->move_flat(next_particles,
                      current_particles);
    }
    else if (this->rich_chunk_mode() > 0)
    {
      this->move_rich_in_chunks(next_particles,
                                current_particles,
                                this->rich_chunk_mode() == 2);
    }
    else
    {
      if (this->parallel)
        this->parallel_refused = true;
      this->the_worker->move(next_particles,
                             current_particles);
    }
    this->finish_adaptive_moves(next_particles);
    this->last_step_moved = true;
    
    current_state->increment_smc_iteration();
    
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void SMCMCMCMove::evaluate_smc(SMCOutput* current_state)
{
  this->evaluate_smcfixed_part_smc(current_state);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void SMCMCMCMove::evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  // a flat generation's smcfixed parts were evaluated when it was simulated
  if (current_state->back().is_flat())
    return;
  // (C2020) so were those of a first generation simulated in chunks
  if (this->smcfixed_done_in_chunks)
  {
    this->smcfixed_done_in_chunks = false;
    return;
  }
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
}

void SMCMCMCMove::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    Rcpp::stop("SMCMCMCMove::evaluate_smcadaptive_part_given_smcfixed_smc - need fixed sequencer limit if we are not conditioning on parameters.");
  
  // iterate until stop.
  bool terminate = FALSE;
  bool first_step = true;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    // (U7, C461) TSMC's jump to the next model, at a model's point, so that
    // the next target is chosen with the jumped particles (the particles are
    // at the previous target: the start of the schedule at the first step,
    // when the schedule already holds the first target chosen)
    this->transform_at_schedule_point(current_state, first_step ? this->sequencer.first_point() : this->sequencer.last_value());
    this->sequencer.find_desired_criterion(current_state);
    // (AS10) the previous target, for the transformations run before the
    // weights: the start of the schedule at the first step (where the initial
    // particles are), else the target the schedule now holds
    Parameters previous_schedule = first_step ? this->sequencer.start_target_schedule() : this->sequencer.schedule_parameters.deep_copy();
    // (ML) SAEM or the score step: theta's update from the generation just
    // moved, before the weighting at the next target re-evaluates every factor
    // at the new theta
    const bool held_step = this->held_update && !first_step;
    if (held_step && !this->held_update->reweights())
      this->held_update->update(*this->rng, current_state->back(), this->sequencer.schedule_parameters);
    first_step = false;
    // (involves evaluating adaptive weights, using Sequencer)
    this->sequencer.find_next_target_bisection(current_state,this->index.get());
    // (ML4) with ratio weights (SMCs-LVM), theta's step after the next
    // target's power is chosen (with theta fixed), shortened to keep the
    // conditional ESS of the whole increment; then the generation is
    // weighted again, at the new theta
    if (held_step && this->held_update->reweights())
    {
      this->held_update->update(*this->rng, current_state->back(), this->sequencer.schedule_parameters);
      // (the factors that do not read the sequence's variable are cached as
      // SMC-fixed parts, evaluated after each move: theta's priors among
      // them, so they are evaluated again at the new theta)
      this->the_worker->smcfixed_weight(this->index.get(), current_state->back());
      this->weight_for_adapting_sequence(this->index.get(), current_state->back());
      // (the change of theta's factors that the weights leave out: the
      // prior's, when the prior is the first proposal)
      arma::colvec weights = this->the_worker->get_unnormalised_log_incremental_weights();
      const arma::colvec &left_out = this->held_update->unweighted_change();
      if (left_out.n_elem == weights.n_elem)
        weights = weights + left_out;
      current_state->back().update_weights(weights);
    }
    this->transform_before_weighting(current_state, previous_schedule);
    this->finish_weighting_from_summaries(this->index.get(), current_state->back());
    // (C463) TSMC: the end of a transition to a smaller model (the map,
    // weight 1), before the generation is recorded at its target
    for (auto &transformation : this->transformations)
      if (transformation->at_schedule_point())
      {
        if (current_state->back().is_flat() && transformation->acts_after_weighting(current_state, this->sequencer.last_value()))
          this->make_generation_whole(current_state->back());
        transformation->transform_after_weighting(current_state, this->sequencer.last_value());
      }
    // (WP) the output keeps each particle's final state
    this->mark_final_states(current_state->back());
    if (this->show_progress && !this->progress_counts_iterations)
    {
      std::string status;
      double fraction = this->sequencer.progress_fraction(status);
      std::ostringstream text;
      text << "target " << current_state->number_of_smc_iterations() + 1 << ", " << status
           << ", ESS " << int(current_state->back().ess);
      ProgressReporter::instance().update((fraction < 0.0) ? 0.0 : 100.0*fraction, text.str());
    }
    
    const double previous_log_normalising_constant = current_state->log_likelihood;
    current_state->log_likelihood = current_state->log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    // (ML4) the running estimate, at this generation's theta
    if (this->held_update && this->held_update->reweights())
      this->held_update->record_generation(current_state->log_likelihood,
                                           this->sequencer.has_schedule() ? this->sequencer.last_value() : arma::datum::nan);
    // (NS-H) an extra estimator: this step's reweighted generation
    if (this->estimator_record)
      this->estimator_record->after_weighting(current_state->back(), previous_log_normalising_constant, previous_schedule, this->sequencer.schedule_parameters);
    // (OA1) this step's conditional ESS, kept with the generation (and so
    // written with it) and, when asked for, in the run's schedule history
    current_state->back().calculate_cess();
    if (this->schedule_history && this->sequencer.has_schedule())
    {
      if (this->schedule_history->schedule.empty())
        this->schedule_history->schedule.push_back(this->sequencer.first_point());
      this->schedule_history->schedule.push_back(this->sequencer.last_value());
      this->schedule_history->cess.push_back(current_state->back().cess);
      this->schedule_history->particles.push_back(double(current_state->back().incremental_log_weights.n_elem));
    }
    // One log-likelihood and one time per stored particle set: recorded here,
    // before the termination check, so that the particle set written out by
    // the final MCMC move below has both.
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time_and_reset_start();
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    // check termination, using sequencer (NS-H: remaining(eps) reads the
    // record's score)
    // (ML3) or SAEM's or the score step's own end (its steps stopped by
    // converged(score = …), and the generations held at the average done)
    if (((this->termination_reads_record && this->estimator_record) ?
         this->sequencer.check_termination(this->estimator_record->termination_score()) :
         this->sequencer.check_termination()) ||
        (this->held_update && this->held_update->finished()))
    {
      
      if (this->mcmc_at_last_step)
      {
        this->simulate_smc(current_state);
        current_state->set_llhd(current_state->log_likelihood);
        current_state->set_time_and_reset_start();
      }
      else
        this->last_step_moved = false;
      // (M4) the last step's fresh draws (sav(…, path = nodes(…, exact = true)))
      this->final_step_redraws(current_state);
      // (NS-H) the final generation
      if (this->estimator_record)
        this->estimator_record->at_end(current_state->back(), this->last_step_moved, current_state->log_likelihood);
      current_state->terminate();
      break;
    }
    
    this->simulate_smc(current_state);
    this->exchange_inner_filters(current_state); // (dev/plan.md 3.21 (c2''), F2)
    current_state->back().set_previous_target_evaluated_to_target_evaluated();
  }
}

MoveOutput* SMCMCMCMove::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  // The MCMC moves read their acceptance-ratio denominators from the
  // particle's per-factor cache, so every factor in the target must have been
  // evaluated at the current parameters. The SMC has evaluated the factors in
  // its own index; evaluate the ones it skipped (cancelled_index) here. Only
  // those are evaluated, so random (pseudo-marginal) factors the SMC has
  // already estimated are not re-estimated.
  // A chain of unadjusted moves only never reads cached values, so nothing is
  // evaluated before it. (C538, smc.md UA-SMC) After it, the factors its
  // unadjusted moves left unevaluated are evaluated: the next weights need the
  // particle's target (before, they read the fresh outputs' zeros).
  if (!this->mcmc->reads_cached_factors())
  {
    MoveOutput* output = this->mcmc->run(rng, particle);
    this->mcmc->evaluate_unadjusted_factors(output->back());
    output->back().target_evaluated = output->back().get_cached_likelihoods(this->index.get());
    return output;
  }
  
  MoveOutput* output;
  if (this->cancelled_index!=NULL)
  {
    Particle start = particle;
    start.evaluate_likelihoods(this->cancelled_index.get());
    output = this->mcmc->run(rng, std::move(start)); // (its own copy: moved in, c6)
  }
  else
  {
    output = this->mcmc->run(rng, particle);
  }
  // (C538) a sweep's unadjusted moves' factors (no other move reads them)
  this->mcmc->evaluate_unadjusted_factors(output->back());
  
  // The SMC uses target_evaluated (over its own index) in its next weight
  // update, so set it from the cache rather than leaving whatever the last
  // move happened to store there.
  output->back().target_evaluated = output->back().get_cached_likelihoods(this->index.get());
  return output;
}

// (dev/plan.md 3.21 (c6), step 2) as move, the chain run in spare
bool SMCMCMCMove::reuses_particle_objects() const
{
  return this->mcmc && this->mcmc->reads_cached_factors() && !this->mcmc->adapts();
}

MoveOutput* SMCMCMCMove::move_reusing(RandomNumberGenerator &rng,
                                      const Particle &particle,
                                      MoveOutput* spare) const
{
  if (!this->reuses_particle_objects())
  {
    delete spare;
    return this->move(rng, particle);
  }
  MoveOutput* output;
  if (this->cancelled_index!=NULL)
  {
    Particle start = particle;
    start.evaluate_likelihoods(this->cancelled_index.get());
    output = this->mcmc->run_reusing(rng, std::move(start), spare); // (moved in, c6)
  }
  else
  {
    output = this->mcmc->run_reusing(rng, particle, spare);
  }
  this->mcmc->evaluate_unadjusted_factors(output->back()); // (C538)
  output->back().target_evaluated = output->back().get_cached_likelihoods(this->index.get());
  return output;
}

SMCOutput* SMCMCMCMove::specific_run(const Parameters &conditioned_on_parameters)
{
  SMCOutput* simulation = this->initialise_smc(conditioned_on_parameters);
  this->simulate_smc(simulation, conditioned_on_parameters);
  this->evaluate_smc(simulation, conditioned_on_parameters);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* SMCMCMCMove::specific_initialise_smc(const Parameters &conditioned_on_parameters)
{
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  output->log_likelihood = this->starting_log_evidence; // (DC-a, DC-d: the root of a tree inside a factor)
  return output;
}

void SMCMCMCMove::simulate_smc(SMCOutput* current_state,
                               const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    this->prepare_screen_tolerance(); // (DA4)
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
    // (CS2b-2) a conditional run: particle 0 the reference's first point
    if (!this->reference.empty())
      this->install_reference(current_state->back(), 0, true);
  }
  else
  {
    this->advance_inner_states(current_state); // (dev/plan.md 3.21 (c2))

    // update MCMC proposals
    if (this->adaptation_record || this->adaptation_source)
      Rcpp::stop("SMC_with_MCMC with rounds: not available with fixed parameters or subsampling.");
    this->mcmc->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    // (c2') no move at a step without resampling, if asked
    if (this->move_only_after_resampling && !current_state->back().resampled_flag)
    {
      this->carry_generation(current_state);
      current_state->increment_smc_iteration();
      return;
    }
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    this->refit_fitted_surrogates(*current_particles); // (DA5)
    this->update_multifidelity_between_steps(); // (DA4)
    this->update_annealed_surrogates(*current_particles); // (DA2)
    this->choose_screen_tolerance(*current_particles); // (DA4)
    Particles* next_particles = current_state->add_particles(current_particles);
    this->mcmc->set_store_iterations(this->chains_only || this->outputs_written || (this->lag == SMC::all_generations)); // (c5: stored only when written; UM-18: or kept)
    this->mcmc->set_store_final_only(this->final_states_only()); // (WP)
    this->start_adaptive_moves(); // (dev/plan.md 3.21 (c3))
    // (CS2b-3; dev/efficiency.md W3) waste-free chains in the runs of this
    // overload too: in a factor, a move or an annealed path (sav(…,
    // waste_free = M): before W3 its runs moved as an ordinary SMC) and in a
    // conditional run (conditional_smc(u, …, waste_free = M)). (W2) Flat
    // where the flat move applies (its restored particles would not carry the
    // caller's parameters, so only when there are none), else rich.
    if (this->waste_free_chains > 0)
    {
      const bool flat_possible = (conditioned_on_parameters.vector_size() == 0) && !this->force_rich_generations &&
                                 !this->move_only_after_resampling && this->flat_move_conditions();
      this->waste_free_step(next_particles, current_particles, current_state->get_smc_iteration() + 1, flat_possible,
                            this->reference.empty() ? std::string("waste_free = M (an inner SMC's waste-free chains)")
                                                    : std::string("conditional_smc(…, waste_free = M): waste-free chains"));
    }
    else
    {
      // (L1, dev/algorithms/optimisation.md) each particle's own tuning (esjd),
      // as the main runs' moves have it: built before the moves, read by the
      // sequential worker, the jumps scored after
      this->prepare_tuning(current_state, true);
      this->tuning_in_worker = !this->tuners.empty();
      this->the_worker->move(next_particles,
                             current_particles);
      this->tuning_in_worker = false;
    }
    this->finish_adaptive_moves(next_particles);
    // (CS2b-2) a conditional run: particle 0 the reference's point of this
    // generation, evaluated at the current target as a moved particle is (the
    // next weights use its evaluations: the target's parts, and the target
    // itself, which becomes the previous target); (CS2b-3) with waste-free
    // chains the reference chain was placed by move_waste_free
    if (!this->reference.empty() && (this->waste_free_chains == 0))
    {
      // (the new generation's index: the steps made so far plus one, not the
      // generations stored, which a run keeping only its last few (lag) caps)
      const size_t t = current_state->get_smc_iteration() + 1;
      this->install_reference(*next_particles, t, false);
      Particle &reference_particle = (*next_particles)[0]->back();
      // (dev/engine.md SS-Q2) a plain run: the reference point's factor values
      // at this target were computed by reference_backwards; copied, not
      // evaluated again (the same values)
      VectorFactorVariables* to = dynamic_cast<VectorFactorVariables*>(reference_particle.factor_variables.get());
      const VectorFactorVariables* from = (t < this->reference_points_evaluated.size()) ?
        dynamic_cast<const VectorFactorVariables*>(this->reference_points_evaluated[t].factor_variables.get()) : NULL;
      if ((to != NULL) && (from != NULL))
      {
        for (auto f = this->index->begin(); f != this->index->end(); ++f)
          to->put_back_output(*f, std::unique_ptr<LikelihoodEstimatorOutput>(from->get_output(*f)->duplicate()));
        reference_particle.forget_gradients();
        reference_particle.target_evaluated = reference_particle.get_cached_likelihoods(this->index.get());
      }
      else
      {
        reference_particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
        reference_particle.evaluate_likelihoods(this->index.get());
      }
    }
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void SMCMCMCMove::evaluate_smc(SMCOutput* current_state,
                               const Parameters &conditioned_on_parameters)
{
  this->evaluate_smcfixed_part_smc(current_state,
                                   conditioned_on_parameters);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state,
                                                     conditioned_on_parameters);
}

void SMCMCMCMove::evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                             const Parameters &conditioned_on_parameters)
{
  // (dev/engine.md SS-Q2) a plain conditional run's first generation was
  // evaluated in full at the first target (finish_initial_particles), at the
  // same points: its fixed parts are already there
  if (!this->reference_points_evaluated.empty() && this->run_started_from_first_target &&
      (current_state->number_of_smc_iterations() == 1) && !current_state->back().is_flat())
    return;
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
}

void SMCMCMCMove::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                               const Parameters &conditioned_on_parameters)
{
  if (this->follows_caller_target)
  {
    // (dev/plan.md 3.21 (c2)) a new output is run through the caller's
    // targets so far; afterwards an evaluation is a trial at the caller's
    // current (candidate) target: the log likelihood at the last target it
    // was advanced to, times the estimate of the ratio from its weighted
    // points (no random numbers, so the caller's bisection may try any target)
    if (!current_state->caught_up)
    {
      this->follow_from_start(current_state, conditioned_on_parameters);
      return;
    }
    // (an estimate of zero stays zero: its points cannot be reweighted)
    double ratio = (current_state->committed_log_likelihood == -arma::datum::inf) ? 0.0 :
      this->step_to_target(current_state, this->followed_target(conditioned_on_parameters));
    current_state->log_likelihood = current_state->committed_log_likelihood + ratio;
    current_state->set_latest_llhd(current_state->log_likelihood); // (the latest generation's, as weighted now)
    return;
  }
  // set sequencer to have values from conditioned_on_parameters
  current_state->begin_run_draw(this->get_seed_pointer()); // (C2)
  if (!this->sequencer_limit_is_fixed)
    this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  else
    this->sequencer.reset();
  
  // iterate until stop.
  bool terminate = FALSE;
  bool first_step = true;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    this->sequencer.find_desired_criterion(current_state);
    
    // (AS10) the previous target, for the transformations run before the
    // weights (the start of the schedule at the first step)
    Parameters previous_schedule = first_step ? this->sequencer.start_target_schedule() : this->sequencer.schedule_parameters.deep_copy();
    first_step = false;
    // (involves evaluating adaptive weights, using Sequencer)
    this->sequencer.find_next_target_bisection(current_state,
                                               this->index.get());
    this->transform_before_weighting(current_state, previous_schedule);
    this->finish_weighting_from_summaries(this->index.get(), current_state->back());
    // (WP) the output keeps each particle's final state
    this->mark_final_states(current_state->back());
    current_state->log_likelihood = current_state->log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_time_and_reset_start();

    // (dev/plan.md 3.21 (c4)) early stopping in an MCMC move's proposal
    if (!std::isnan(this->run_threshold) &&
        (current_state->log_likelihood + this->remaining_maximum(conditioned_on_parameters) < this->run_threshold))
    {
      this->run_stopped = true;
      current_state->terminate();
      break;
    }

    // check termination, using sequencer
    if (this->sequencer.check_termination())
    {
      if (this->mcmc_at_last_step)
      {
        this->simulate_smc(current_state,conditioned_on_parameters);
        current_state->set_llhd(current_state->log_likelihood);
        current_state->set_time_and_reset_start();
      }
      current_state->terminate();
      // (C2) a finished run of a fixed sequence keeps its estimate when
      // evaluated again (the adaptive part is the run: it would go on
      // drawing); and the seeds the run's part after simulate used
      if (this->sequencer_limit_is_fixed)
      {
        current_state->estimate_complete = true;
        if (current_state->drawn_run_seed_known)
          current_state->drawn_run_seeds_used = *this->get_seed_pointer() - current_state->drawn_run_seed;
      }
      break;
    }
    
    this->simulate_smc(current_state, conditioned_on_parameters);
    
    current_state->back().set_previous_target_evaluated_to_target_evaluated();
  }
}

void SMCMCMCMove::subsample_simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    this->prepare_screen_tolerance(); // (DA4)
    // Simulate from the proposal.
    this->simulate_proposal(current_state);
  }
  else
  {
    // update MCMC proposals
    if (this->adaptation_record || this->adaptation_source)
      Rcpp::stop("SMC_with_MCMC with rounds: not available with fixed parameters or subsampling.");
    this->mcmc->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    this->refit_fitted_surrogates(*current_particles); // (DA5)
    this->update_multifidelity_between_steps(); // (DA4)
    this->update_annealed_surrogates(*current_particles); // (DA2)
    this->choose_screen_tolerance(*current_particles); // (DA4)
    Particles* next_particles = current_state->add_particles(current_particles);
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void SMCMCMCMove::subsample_simulate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    this->prepare_screen_tolerance(); // (DA4)
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
  }
  else
  {
    // update MCMC proposals
    if (this->adaptation_record || this->adaptation_source)
      Rcpp::stop("SMC_with_MCMC with rounds: not available with fixed parameters or subsampling.");
    this->mcmc->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    this->refit_fitted_surrogates(*current_particles); // (DA5)
    this->update_multifidelity_between_steps(); // (DA4)
    this->update_annealed_surrogates(*current_particles); // (DA2)
    this->choose_screen_tolerance(*current_particles); // (DA4)
    Particles* next_particles = current_state->add_particles(current_particles);
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void SMCMCMCMove::subsample_evaluate_smc(SMCOutput* current_state)
{
  this->subsample_evaluate_smcfixed_part_smc(current_state);
  this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void SMCMCMCMove::subsample_evaluate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  this->subsample_evaluate_smcfixed_part_smc(current_state,
                                             conditioned_on_parameters);
  this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state,
                                                               conditioned_on_parameters);
}

void SMCMCMCMove::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                              current_state->back());
}

void SMCMCMCMove::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                                       const Parameters &conditioned_on_parameters)
{
  this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                              current_state->back());
}

void SMCMCMCMove::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  // set sequencer to have values from conditioned_on_parameters
  
  // need to do something with sequencer for each particle
  
  // either set sequencer with paraneters - for now, just setting an end point is fine, but could make it more sophisticated
  
  // or reset sequencer
  
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    this->sequencer.find_desired_criterion(current_state);
    
    // (involves evaluating adaptive weights, using Sequencer)
    this->sequencer.subsample_find_next_target_bisection(current_state,
                                                         this->index.get());
    
    current_state->subsample_log_likelihood = current_state->subsample_log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();

    // check termination, using sequencer
    if (this->sequencer.check_termination())
    {
      if (this->mcmc_at_last_step)
      {
        // The final move targets the same (subsampled) distribution as the
        // other moves of this run.
        this->subsample_simulate_smc(current_state);
        current_state->set_llhd(current_state->subsample_log_likelihood);
        current_state->set_time_and_reset_start();
      }
      current_state->terminate();
      break;
    }
    
    this->subsample_simulate_smc(current_state);
    
    current_state->back().subsample_set_previous_target_evaluated_to_target_evaluated();
  }
}

void SMCMCMCMove::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                                         const Parameters &conditioned_on_parameters)
{
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  else
    this->sequencer.reset();
  
  // need to do something with sequencer for each particle
  
  // either set sequencer with paraneters - for now, just setting an end point is fine, but could make it more sophisticated
  
  // or reset sequencer
  
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    this->sequencer.find_desired_criterion(current_state);
    
    // (involves evaluating adaptive weights, using Sequencer)
    this->sequencer.subsample_find_next_target_bisection(current_state,
                                                         this->index.get());
    
    current_state->subsample_log_likelihood = current_state->subsample_log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();

    // check termination, using sequencer
    if (this->sequencer.check_termination())
    {
      if (this->mcmc_at_last_step)
      {
        // The final move targets the same (subsampled) distribution as the
        // other moves of this run.
        this->subsample_simulate_smc(current_state, conditioned_on_parameters);
        current_state->set_llhd(current_state->subsample_log_likelihood);
        current_state->set_time_and_reset_start();
      }
      current_state->terminate();
      break;
    }
    
    this->subsample_simulate_smc(current_state,
                                 conditioned_on_parameters);
    
    current_state->back().subsample_set_previous_target_evaluated_to_target_evaluated();
  }
}

void SMCMCMCMove::weight_for_adapting_sequence(const Index* index,
                                               Particles &current_particles)
{
  // from the generation's adaptive summaries when available (dev/plan.md
  // 2.6a, G2; the bisection calls this once per trial target)
  this->weight_from_summaries_if_possible(this->index.get(),
                                          current_particles);
  // (ML) the held-parameter updates' generations are not reweighted: the
  // factors were evaluated at the new target (their cached values, for the
  // moves), with no weight; (ML4) unless weights = ratio
  if (this->held_update && !this->held_update->reweights())
    this->the_worker->set_unnormalised_log_incremental_weights(arma::colvec(current_particles.size(), arma::fill::zeros));
}

MoveOutput* SMCMCMCMove::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  return this->mcmc->subsample_run(rng,
                                   particle);
}

void SMCMCMCMove::subsample_weight_for_adapting_sequence(const Index* index,
                                                         Particles &current_particles)
{
  this->the_worker->subsample_smcadaptive_given_smcfixed_weight(this->index.get(),
                                                                current_particles);
}


// --- rare-event ABC-SMC^2: the inner SMC following the caller's target
// (dev/plan.md 3.21 (c2); arXiv:2211.02172, algorithms 2 and 4) -------------

void SMCMCMCMove::set_follows_caller_target(const std::string &variable)
{
  this->follows_caller_target = true;
  this->followed_variable = variable;
  // the caller re-evaluates this factor at each of its targets
  this->smcfixed_flag = false;
  // each point is reweighted and moved through its own particle
  this->force_rich_generations = true;
}

double SMCMCMCMove::followed_target(const Parameters &conditioned_on_parameters) const
{
  return conditioned_on_parameters[this->followed_variable][0];
}

// reweight the latest generation from its previous target to `target` (the
// points read it through the sequencer's shared schedule parameters, merged
// after the caller's parameters): the weights start again from the step's
// starting weights on each call, so trials leave nothing behind; returns the
// log of the estimated ratio of likelihoods
double SMCMCMCMove::step_to_target(SMCOutput *current_state, double target)
{
  this->sequencer.schedule_parameters[this->followed_variable] = target;
  this->weight_for_adapting_sequence(this->index.get(), current_state->back());
  current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
  return current_state->calculate_latest_log_normalising_constant_ratio();
}

// the entries of a generation just made (one log likelihood and one time per
// generation, as SMCOutput's writing expects); a later reweighting of the same
// generation replaces its log likelihood
static void record_generation(SMCOutput *current_state)
{
  current_state->set_llhd(current_state->committed_log_likelihood);
  current_state->set_time_and_reset_start();
}

// a step at the current target: reweight to it (the trial the caller has just
// made, now kept), then resample and move u (the MCMC kernel at this target)
void SMCMCMCMove::advance_at_current_target(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  double target = this->followed_target(conditioned_on_parameters);
  // an estimate of zero (every point outside the kernel) stays zero, and its
  // weights cannot be normalised: the state stops there (the caller's
  // particle has weight zero)
  if (current_state->committed_log_likelihood != -arma::datum::inf)
  {
    current_state->committed_log_likelihood += this->step_to_target(current_state, target);
    current_state->back().set_previous_target_evaluated_to_target_evaluated();
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    current_state->set_latest_llhd(current_state->committed_log_likelihood);
    if (current_state->committed_log_likelihood != -arma::datum::inf)
    {
      this->simulate_smc(current_state, conditioned_on_parameters);
      current_state->back().set_previous_target_evaluated_to_target_evaluated();
      record_generation(current_state);
    }
  }
  current_state->log_likelihood = current_state->committed_log_likelihood;
}

// the caller's move stage: the caller's chosen target joins the targets so
// far (every caller particle is at the same one), and this output steps to it
void SMCMCMCMove::advance_at_caller_target_smc(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  if (!this->follows_caller_target || !current_state->caught_up)
    return;
  double target = this->followed_target(conditioned_on_parameters);
  if (this->followed_targets.empty() || (this->followed_targets.back() != target))
    this->followed_targets.push_back(target);
  this->advance_at_current_target(current_state, conditioned_on_parameters);
}

// a new output (its points just drawn from u's distribution given theta): the
// same steps as an output that has followed the caller from its start, so
// that both have the same law (the pseudo-marginal ratio of the caller's
// moves needs this): reweighted, resampled and moved at each of the targets
// the caller has advanced to so far (none, for an output made at the
// caller's start: it is then the draws themselves, unweighted). Its value is
// then a trial at the caller's current target if it is not among those —
// as for an output made at the caller's start, which the caller evaluates at
// a first target its sequencer may still change (an adaptive schedule
// searches from there in either direction), so nothing is kept at it.
void SMCMCMCMove::follow_from_start(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  double current = this->followed_target(conditioned_on_parameters);
  current_state->committed_log_likelihood = 0.0;
  record_generation(current_state); // (the first generation's entries)
  for (size_t k = 0; k < this->followed_targets.size(); ++k)
  {
    current_state->committed_log_likelihood += this->step_to_target(current_state, this->followed_targets[k]);
    current_state->back().set_previous_target_evaluated_to_target_evaluated();
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    current_state->set_latest_llhd(current_state->committed_log_likelihood);
    if (current_state->committed_log_likelihood == -arma::datum::inf)
      break; // (an estimate of zero stays zero)
    this->simulate_smc(current_state, conditioned_on_parameters);
    current_state->back().set_previous_target_evaluated_to_target_evaluated();
    record_generation(current_state);
  }
  current_state->caught_up = true;
  current_state->log_likelihood = current_state->committed_log_likelihood;
  if ((current_state->committed_log_likelihood != -arma::datum::inf) &&
      (this->followed_targets.empty() || (this->followed_targets.back() != current)))
  {
    current_state->log_likelihood += this->step_to_target(current_state, current);
    current_state->set_latest_llhd(current_state->log_likelihood);
  }
}

// at this SMC's move stage: the inner states of the particles' factors
void SMCMCMCMove::advance_inner_states(SMCOutput *current_state)
{
  if ((this->factors == NULL) || !this->factors->advances_at_caller_target())
    return;
  Particles &generation = current_state->back();
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    if (particle.factor_variables != NULL)
      particle.factor_variables->advance_at_caller_target();
  }
}


// --- SMC^2's exchange step (dev/plan.md 3.21 (c2''), F2; Chopin, Jacob &
// Papaspiliopoulos §3.6.1) ---------------------------------------------------
//
// After the moves of a step that is not the last: the acceptance rate p (the
// fraction of particles that moved). For each particle filter in the factors
// that has increase = exchange(below, multiply, max): if p < below, the
// caller's target is at a whole observation, and the filter is below its
// limit, the filter's number of particles is multiplied, and each particle
// gets a new filter of the new size through the same observations. The
// extended target keeps its marginal (the same ψ-integral for any number of
// filter particles), so this is an importance-sampling step with weight
// u = Zhat_new/Zhat_old (backward kernel ψ, as in the paper): the weights are
// multiplied by u and renormalised, and log sum_m W_m u_m (expectation 0 in
// u's mean, i.e. log 1) is added to the evidence, as for any reweighting.
static bool particle_moved(const Particle &now, const Particle &before);

void SMCMCMCMove::exchange_inner_filters(SMCOutput *current_state)
{
  if ((this->factors == NULL) || !this->last_step_moved)
    return;
  VectorFactors* vector_factors = dynamic_cast<VectorFactors*>(this->factors.get());
  if (vector_factors == NULL)
    return;
  Particles &generation = current_state->back();
  size_t N = generation.size();
  if ((N == 0) || generation.is_flat())
    return;
  // (C267) any filter that offers the exchange step (a particle or an
  // ensemble Kalman filter)
  std::vector<std::pair<size_t, LikelihoodEstimator*>> filters;
  for (size_t j = 0; j < vector_factors->number_of_likelihood_estimators(); ++j)
  {
    LikelihoodEstimator* filter = vector_factors->get_likelihood_estimator(j);
    if ((filter != NULL) && filter->has_exchange())
      filters.push_back(std::make_pair(j, filter));
  }
  if (filters.empty())
    return;

  // (dev/efficiency.md W4) after a waste-free step every state's previous
  // self is its chain's ancestor, so the fraction of particles that differ
  // from it would count a state as moved if any move up the chain was
  // accepted: there the rate is the waste-free step's own, the fraction of
  // its moves that were accepted (the PMMH kernel's acceptance rate)
  double acceptance_rate;
  if (this->last_waste_free_acceptance >= 0.0)
    acceptance_rate = this->last_waste_free_acceptance;
  else
  {
    size_t moved = 0;
    for (size_t i = 0; i < N; ++i)
    {
      const Particle &now = generation[i]->back();
      if ((now.previous_self != NULL) && particle_moved(now, *now.previous_self))
        ++moved;
    }
    acceptance_rate = double(moved)/double(N);
  }

  for (auto &f : filters)
  {
    size_t j = f.first;
    LikelihoodEstimator* filter = f.second;
    size_t before = filter->get_number_of_inner_particles();
    size_t new_size = filter->exchange_size(acceptance_rate, generation[0]->back().parameters);
    if (new_size > 0)
    {
      filter->set_number_of_inner_particles(new_size);
      arma::colvec log_u(N);
      for (size_t i = 0; i < N; ++i)
      {
        Particle &particle = generation[i]->back();
        VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
        if (variables == NULL)
          Rcpp::stop("SMC^2: the exchange step needs the particles' factor variables.");
        double change = variables->replace_output(j);
        if (std::isnan(change))
          change = -arma::datum::inf; // (an old estimate of zero stays at weight zero)
        log_u[i] = change;
        particle.target_evaluated = particle.target_evaluated + change;
      }
      arma::colvec weights = generation.previous_normalised_log_weights + log_u;
      double log_mean = log_sum_exp(weights);
      if (log_mean == -arma::datum::inf)
        Rcpp::stop("SMC^2: after the exchange step every particle has weight zero.");
      generation.previous_normalised_log_weights = weights - log_mean;
      current_state->log_likelihood = current_state->log_likelihood + log_mean;
    }
    // one record per step and filter (written to output.h5 with the output)
    if (!this->results_name.empty())
      this->exchange_records.push_back(ExchangeRecord{current_state->get_smc_iteration(), j + 1, acceptance_rate,
                                                      before, filter->get_number_of_inner_particles()});
  }
}


// --- adaptive number of MCMC iterations (dev/plan.md 3.21 (c3); South,
// Pettitt & Drovandi 2019, as in arXiv:2211.02172 §3.3.3) --------------------

AdaptiveIterationsMCMCTermination* SMCMCMCMove::adaptive_termination() const
{
  if (this->mcmc == NULL)
    return NULL;
  return dynamic_cast<AdaptiveIterationsMCMCTermination*>(this->mcmc->get_termination());
}

void SMCMCMCMove::start_adaptive_moves()
{
  AdaptiveIterationsMCMCTermination* termination = this->adaptive_termination();
  if (termination == NULL)
    return;
  if (this->chains_only)
    Rcpp::stop("adaptive_iterations chooses the number of iterations of each SMC step from the particles: "
               "it is for SMC moves, not MCMC (use iterations(n)).");
  termination->set_iterations(1);
}

// TRUE if a particle's own (non-fixed) variables differ from its ancestor's
static bool particle_moved(const Particle &now, const Particle &before)
{
  for (const std::string &name : now.parameters.get_nonfixed_vector_variables())
  {
    const arma::mat &x = now.parameters[name];
    const arma::mat &y = before.parameters[name];
    if ((x.n_rows != y.n_rows) || (x.n_cols != y.n_cols) || arma::any(arma::vectorise(x != y)))
      return true;
  }
  return false;
}

// after the pilot pass: the acceptance rate p (the fraction of particles that
// moved), then R - 1 more iterations from each particle, R = ceil(log c /
// log(1 - p)) (sequentially, with their own seeds; each particle's output is
// replaced by the longer chain's, whose start was the pilot's state)
void SMCMCMCMove::finish_adaptive_moves(Particles* next_particles)
{
  AdaptiveIterationsMCMCTermination* termination = this->adaptive_termination();
  if (termination == NULL)
    return;
  size_t N = next_particles->size();
  size_t moved = 0;
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &now = (*next_particles)[i]->back();
    if ((now.previous_self != NULL) && particle_moved(now, *now.previous_self))
      ++moved;
  }
  double acceptance_rate = (N == 0) ? 0.0 : double(moved)/double(N);
  size_t R = termination->iterations_for(acceptance_rate);
  if (R > 1)
  {
    termination->set_iterations(R - 1);
    RandomNumberGenerator local_rng(*this->rng);
    size_t seed = this->the_worker->get_seed();
    local_rng.seed(seed);
    for (size_t i = 0; i < N; ++i)
    {
      Particle &start = (*next_particles)[i]->back();
      const Particle* ancestor = start.previous_self;
      MoveOutput* longer = this->move(local_rng, start);
      longer->back().previous_self = ancestor;
      next_particles->particles[i].reset(longer);
    }
    this->the_worker->set_seed(seed + N);
  }
  termination->set_iterations(1);
}


// --- early stopping in rare-event ABC-MCMC (dev/plan.md 3.21 (c4)) ----------

// only for ABC kernels (the lowering's flag) and tolerances that never increase
void SMCMCMCMove::set_stops_early(bool kernels_only)
{
  this->stops_early = false;
  if (!kernels_only || this->sequencer.schedules.empty())
    return;
  const std::vector<double> &schedule = this->sequencer.schedules.back();
  for (size_t k = 1; k < schedule.size(); ++k)
    if (schedule[k] > schedule[k - 1])
      return;
  this->stops_early = true;
}

// log max K_T - log max K_s: the factors' maxima at the final tolerance and at
// the current one (+Inf if one is not known: no stop)
double SMCMCMCMove::remaining_maximum(const Parameters &conditioned_on_parameters) const
{
  if ((this->factors == NULL) || this->sequencer.variable_names.empty() || this->sequencer.schedules.empty())
    return arma::datum::inf;
  const std::string &variable = this->sequencer.variable_names.back();
  // (the schedule's value first: merge keeps the first set's value of a name)
  Parameters at_current = this->sequencer.schedule_parameters.deep_copy().merge(conditioned_on_parameters);
  double current = this->factors->log_maximum(this->index.get(), at_current);
  Parameters at_final = at_current.deep_copy();
  at_final[variable] = this->sequencer.schedules.back().back();
  double final_maximum = this->factors->log_maximum(this->index.get(), at_final);
  if (!std::isfinite(current) || !std::isfinite(final_maximum))
    return arma::datum::inf;
  return final_maximum - current;
}

double SMCMCMCMove::run_with_threshold(SMCOutput* simulation,
                                       const Parameters &conditioned_on_parameters,
                                       double threshold,
                                       bool &below)
{
  this->run_threshold = threshold;
  this->run_stopped = false;
  this->simulate_smc(simulation, conditioned_on_parameters);
  double value = simulation->evaluate(conditioned_on_parameters);
  this->run_threshold = arma::datum::nan;
  below = this->run_stopped;
  this->run_stopped = false;
  return below ? -arma::datum::inf : value;
}


// (dev/plan.md 3.21 (c2')) the next generation without moves: each particle
// copied (its weight carried on; not resampled, so its own ancestor), and
// the next resampling's random numbers drawn as a move would (the same seeds)
void SMCMCMCMove::check_conditional_run(const std::string &who) const
{
  if (this->follows_caller_target)
    Rcpp::stop(who + ": an SMC sampler following its caller's sequence (SMC^2) cannot be run conditionally.");
  if (this->waste_free_chains > 0)
    Rcpp::stop(who + ": waste-free chains in a conditional run are not written yet.");
  if (this->move_only_after_resampling)
    Rcpp::stop(who + ": an SMC sampler that moves only after resampling cannot be run conditionally (whether it moves would depend "
               "on the whole population, the reference's weight included).");
  if ((this->mcmc != NULL) && this->mcmc->adapts())
    Rcpp::stop(who + ": an SMC sampler whose moves are tuned from the population cannot be run conditionally (the reference "
               "is fixed before the run): give the moves fixed settings.");
}

void SMCMCMCMove::carry_generation(SMCOutput* current_state)
{
  Particles* current_particles = &current_state->back();
  Particles* next_particles = current_state->add_particles(current_particles);
  next_particles->chains = current_particles->chains; // (LW) its units are the current generation's
  size_t N = current_particles->size();
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[i]]->back();
    next_particles->push_back(new SinglePointMoveOutput(ancestor));
    next_particles->back()->back().previous_self = &ancestor;
  }
  this->the_worker->set_seed(this->the_worker->get_seed() + this->the_worker->get_number_of_particles());
  this->rng->seed(this->the_worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  this->the_worker->set_seed(this->the_worker->get_seed() + this->the_worker->get_number_of_particles());
}

}


namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.1)

void SMCMCMCMove::set_coupled_pairs(size_t length, size_t lag, const std::vector<std::string> &unmoved, size_t cap)
{
  if ((this->number_of_particles % 2) != 0)
    Rcpp::stop("unbiased MCMC: the chains come in pairs (an even number of chains).");
  if (lag < 1)
    Rcpp::stop("unbiased MCMC: the lag is at least 1.");
  std::string why;
  if (!this->mcmc->can_couple(why))
    Rcpp::stop("unbiased MCMC: " + why + ".");
  if (!this->mcmc->can_meet())
    Rcpp::stop("unbiased MCMC: the chains would never meet: no move makes the two chains' proposals coincide (coupling = common "
               "only brings the chains closer). Add a move whose proposals can be coupled to meet, such as a random walk.");
  // (UM-8.4) estimates: both chains' drawn from the same random numbers, so the
  // factors must say where their estimators draw them from
  if ((this->factors != NULL) && this->factors->any_estimate())
  {
    std::vector<RandomNumberGenerator*> generators;
    std::vector<size_t*> seeds;
    size_t number_of_factors = 0;
    if (!this->factors->estimate_sources(generators, seeds, number_of_factors))
      Rcpp::stop("unbiased MCMC: a factor's value is an estimate whose random numbers the coupling cannot reach (the factors of a "
                 "state-space model); not available yet.");
    if (this->factors->adapts_from_population() || this->factors->advances_at_caller_target())
      Rcpp::stop("unbiased MCMC: a factor's estimator changes as the algorithm runs (set from a population, or following an SMC's "
                 "target); the kernel of a coupled pair must stay the same.");
  }
  // the pairs need each chain's particle (not the flat form of a generation)
  this->force_rich_generations = true;
  this->coupled_pairs.reset(new CoupledPairs());
  this->coupled_pairs->length = length;
  this->coupled_pairs->lag = lag;
  this->coupled_pairs->unmoved = unmoved;
  if ((cap > 0) && ((cap < length) || (cap <= lag)))
    Rcpp::stop("unbiased MCMC: the cap is at least the length and more than the lag.");
  this->coupled_pairs->cap = cap;
}

const std::vector<bool>& SMCMCMCMove::get_pairs_met() const
{
  if (!this->coupled_pairs)
    Rcpp::stop("SMCMCMCMove::get_pairs_met: not a run of coupled pairs.");
  return this->coupled_pairs->met;
}

const std::vector<size_t>& SMCMCMCMove::get_meeting_times() const
{
  if (!this->coupled_pairs)
    Rcpp::stop("SMCMCMCMove::get_meeting_times: not a run of coupled pairs.");
  return this->coupled_pairs->meeting_times;
}

void SMCMCMCMove::move_coupled_pairs(Particles* next_particles,
                                     Particles* current_particles)
{
  // As move_rich_in_chunks, with pairs in place of chains: chunks of
  // grain_size pairs, each with its own stream, so that a parallel run gives
  // the sequential run's results.
  SMCWorker* worker = this->the_worker.get();
  const size_t N = this->number_of_particles;
  const size_t P = N/2;
  const size_t B = ((this->chunk_size == 0) || (this->chunk_size > P)) ? P : this->chunk_size;
  const size_t K = (P + B - 1)/B;
  const bool in_parallel = this->parallel && (this->rich_chunk_mode() == 1) && !this->mcmc->adapts();
  if (this->parallel && !in_parallel)
    this->parallel_refused = true;
  next_particles->particles.clear();
  next_particles->particles.resize(N);
  next_particles->spare.clear(); // (SMC² memory, as move_rich_in_chunks)
  std::vector<size_t> &meeting_times = this->coupled_pairs->meeting_times;
  meeting_times.assign(P, 0);
  const size_t length = this->coupled_pairs->length;
  const size_t lag = this->coupled_pairs->lag;
  const size_t cap = this->coupled_pairs->cap;
  // (one char per pair, written by the pair's own thread; std::vector<bool>
  // packs bits, which threads must not write side by side)
  std::vector<char> met(P, 1);

  // (UM-10) a variable that no move changes keeps each chain's starting value,
  // so a pair whose chains start apart in it could never meet: refused here,
  // before any pair runs (and outside the parallel loop)
  for (const std::string &v : this->coupled_pairs->unmoved)
    for (size_t p = 0; p < P; ++p)
    {
      const Particle &x = (*current_particles)[current_particles->ancestor_variables[2*p]]->back();
      const Particle &y = (*current_particles)[current_particles->ancestor_variables[2*p + 1]]->back();
      const arma::mat* a = x.parameters.find_vector(v);
      const arma::mat* b = y.parameters.find_vector(v);
      if ((a == NULL) || (b == NULL))
        continue;
      if ((a->n_rows == b->n_rows) && (a->n_cols == b->n_cols) && arma::approx_equal(*a, *b, "absdiff", 0.0))
        continue;
      Rcpp::stop("unbiased MCMC: no move changes " + v + ", and the two chains of a pair start with different values of it, so "
                 "they could never meet. Add a move on " + v + ", or start every chain at the same value of it (initial_values).");
    }

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);

  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       const size_t first = k*B;
                       const size_t n = std::min(B, P - first);
                       RandomNumberGenerator local_rng(streams[k]);
                       for (size_t p = first; p < first + n; ++p)
                       {
                         const Particle &ancestor_x = (*current_particles)[current_particles->ancestor_variables[2*p]]->back();
                         const Particle &ancestor_y = (*current_particles)[current_particles->ancestor_variables[2*p + 1]]->back();
                         Particle x = ancestor_x;
                         Particle y = ancestor_y;
                         // (as SMCMCMCMove::move) the factors the SMC skipped
                         if (this->cancelled_index != NULL)
                         {
                           x.evaluate_likelihoods(this->cancelled_index.get());
                           y.evaluate_likelihoods(this->cancelled_index.get());
                         }
                         MoveOutput* x_output = NULL;
                         MoveOutput* y_output = NULL;
                         bool pair_met = true;
                         meeting_times[p] = this->mcmc->run_coupled_pair(local_rng, std::move(x), std::move(y), length, lag,
                                                                         cap, pair_met, &x_output, &y_output);
                         met[p] = pair_met ? 1 : 0;
                         x_output->back().target_evaluated = x_output->back().get_cached_likelihoods(this->index.get());
                         y_output->back().target_evaluated = y_output->back().get_cached_likelihoods(this->index.get());
                         x_output->back().previous_self = &ancestor_x;
                         y_output->back().previous_self = &ancestor_y;
                         next_particles->particles[2*p].reset(x_output);
                         next_particles->particles[2*p + 1].reset(y_output);
                       }
                     }
                   },
                   [&](size_t chunks_done)
                   {
                     if (this->progress_counts_iterations)
                       ProgressReporter::instance().update(double(std::min(P, chunks_done*B))*double(length));
                   });
  this->coupled_pairs->met.assign(met.begin(), met.end());

  // as SMCWorker::move
  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
}

}
