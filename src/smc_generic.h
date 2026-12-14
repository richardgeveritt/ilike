#ifndef SMCGENERIC_H
#define SMCGENERIC_H

#include "smc.h"
#include "proposal_kernel.h"

namespace ilike
{

class SMCOutput;
class MoveOutput;
class Index;

class SMCGeneric : public SMC
{
public:
  
  SMCGeneric();
  
  SMCGeneric(RandomNumberGenerator* rng_in,
             size_t* seed_in,
             Data* data_in,
             size_t number_of_particles_in,
             size_t lag_in,
             size_t lag_proposed_in,
             double resampling_desired_ess_in,
             const std::vector<double> &temperatures_in,
             ProposalKernel* proposal_kernel_in,
             ProposalKernel* L_kernel_in,
             EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
             EvaluateLogDistributionPtr evaluate_log_prior_in,
             SimulateDistributionPtr simulate_proposal_in,
             EvaluateLogDistributionPtr evaluate_log_proposal_in,
             bool transform_proposed_particles,
             bool parallel_in,
             size_t grain_size_in,
             const std::string &results_name_in);
  // (T1 stage b, dev/algorithms/conditional-smc.md) Del Moral, Doucet &
  // Jasra's sampler on given factors: targets the factors in index_in (of
  // factors_in, both owned) at successive values of schedule_variable_in,
  // each step resampling (relative ESS below resampling_desired_ess_in),
  // moving each particle by proposal_kernel_in and weighting by
  // γ_t(x_t) L(x_{t−1} | x_t) / (γ_{t−1}(x_{t−1}) K(x_t | x_{t−1})), the
  // proposal's density as it gives it (owned kernels). Run by run_given.
  SMCGeneric(RandomNumberGenerator* rng_in,
             size_t* seed_in,
             Data* data_in,
             size_t number_of_particles_in,
             double resampling_desired_ess_in,
             Factors* factors_in,
             Index* index_in,
             const std::string &schedule_variable_in,
             ProposalKernel* proposal_kernel_in,
             ProposalKernel* L_kernel_in);
  // (T1 stage b) a run from given points (taken as draws from the first
  // target, all weighted equally) through the schedule's values; with a
  // reference (one point per value) the run is conditional: particle 0
  // continues the reference (the proposal's move_to), and its ancestor is
  // particle 0 (SMC::resample's conditional resampling). Returns a particle
  // of the last generation drawn by the final weights.
  // (T1 stage c) each step's schedule is a set of variables (the schedule
  // variable and any others the factors read, e.g. a power), each a number;
  // every step names the same variables.
  Particle run_given(RandomNumberGenerator &rng, const std::vector<Parameters> &points,
                     const std::vector<Parameters> &schedule, const std::vector<Parameters> &reference);

  SMCGeneric(const SMCGeneric &another);
  virtual ~SMCGeneric();
  
  void operator=(const SMCGeneric &another);
  SMC* smc_duplicate() const;
  LikelihoodEstimator* duplicate() const;
  
  MoveOutput* move(RandomNumberGenerator &rng,
                   const Particle &particle) const;

  void weight_for_adapting_sequence(const Index* index,
                                    Particles &current_particles);

  MoveOutput* subsample_move(RandomNumberGenerator &rng,
                             const Particle &particle) const;

  void subsample_weight_for_adapting_sequence(const Index* index,
                                              Particles &current_particles);

protected:
  
  SMCOutput* specific_run();
  
  SMCOutput* specific_initialise_smc();
  void simulate_smc(SMCOutput* simulation);
  
  void evaluate_smc(SMCOutput* simulation);
  void evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);
  
  void mcmc_move(SMCOutput* current_state);
  
  SMCOutput* specific_run(const Parameters &parameters);
  SMCOutput* specific_initialise_smc(const Parameters &parameters);
  void simulate_smc(SMCOutput* simulation,
                    const Parameters &conditioned_on_parameters);
  
  void evaluate_smc(SMCOutput* simulation,
                    const Parameters &conditioned_on_parameters);
  void evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                  const Parameters &conditioned_on_parameters);
  void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                    const Parameters &conditioned_on_parameters);

  void subsample_simulate_smc(SMCOutput* simulation);
  
  void subsample_simulate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  
  void subsample_evaluate_smc(SMCOutput* simulation);
  void subsample_evaluate_smc(SMCOutput* simulation,
                              const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation);
  void subsample_evaluate_smcfixed_part_smc(SMCOutput* simulation,
                                            const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation);
  void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* simulation,
                                                              const Parameters &conditioned_on_parameters);

  void make_copy(const SMCGeneric &another);
  
  // stored here
  std::unique_ptr<ProposalKernel> proposal_kernel;
  std::unique_ptr<ProposalKernel> L_kernel;
  
  // Stored here.
  //SMCCriterion* smc_criterion;
  
  // stored here
  std::unique_ptr<Index> index;
  // (T1 stage b) built from factors (run by run_given), and the schedule's variable
  bool on_factors = false;
  std::string schedule_variable;
};

}

#endif
