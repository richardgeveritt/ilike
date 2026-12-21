#ifndef IMPORTANCESAMPLER_H
#define IMPORTANCESAMPLER_H

#include "smc.h"
#include "simulation_jacobian.h"
#include "ilike_header.h"
#include "distributions.h"
#include "parameters.h"

namespace ilike
{

  class SMCOutput;
  class MoveOutput;
  class IndependentProposalKernel;

  class ImportanceSampler : public SMC
  {
  public:
    ImportanceSampler();
    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                      SimulateDistributionPtr simulate_prior_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                      EvaluateLogDistributionPtr evaluate_log_prior_in,
                      SimulateDistributionPtr simulate_proposal_in,
                      EvaluateLogDistributionPtr evaluate_log_proposal_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      EvaluateLogLikelihoodPtr evaluate_log_likelihood_in,
                      EvaluateLogDistributionPtr evaluate_log_prior_in,
                      IndependentProposalKernel *proposal_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      const std::string &target_variable_in,
                      const std::vector<LikelihoodEstimator *> &likelihood_estimators_in,
                      IndependentProposalKernel *proposal_in,
                      Index* without_cancelled_index,
                      bool proposal_is_evaluated_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool sequencer_limit_is_fixed_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      const std::string &target_variable_in,
                      double target_value_in,
                      const std::vector<LikelihoodEstimator *> &likelihood_estimators_in,
                      IndependentProposalKernel *proposal_in,
                      Index* without_cancelled_index,
                      bool proposal_is_evaluated_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool sequencer_limit_is_fixed_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    // used in abc
    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      const std::string &target_variable_in,
                      const std::vector<std::string> &measurement_variables_in,
                      const std::string &scale_variable_in,
                      const arma::colvec &scale_in,
                      const std::vector<LikelihoodEstimator *> &likelihood_estimators_in,
                      IndependentProposalKernel *proposal_in,
                      bool proposal_is_evaluated_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool sequencer_limit_is_fixed_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    // used in abc
    ImportanceSampler(RandomNumberGenerator *rng_in,
                      size_t *seed_in,
                      Data *data_in,
                      const Parameters &algorithm_parameters_in,
                      size_t number_of_particles_in,
                      const std::string &target_variable_in,
                      double target_value_in,
                      const std::vector<std::string> &measurement_variables_in,
                      const std::string &scale_variable_in,
                      const arma::colvec &scale_in,
                      const std::vector<LikelihoodEstimator *> &likelihood_estimators_in,
                      IndependentProposalKernel *proposal_in,
                      bool proposal_is_evaluated_in,
                      bool store_output,
                      bool smcfixed_flag_in,
                      bool sequencer_limit_is_fixed_in,
                      bool transform_proposed_particles,
                      bool parallel_in,
                      size_t grain_size_in,
                      const std::string &results_name_in);

    ImportanceSampler(const ImportanceSampler &another);
    virtual ~ImportanceSampler();

    void operator=(const ImportanceSampler &another);
    SMC *smc_duplicate() const;
    LikelihoodEstimator *duplicate() const;

    // G5 (dev/plan.md 2.6b): an inner importance sampler (e.g. an ABC
    // likelihood's) can be copied per thread when its generations are flat
    // (nothing of a run points to its rich particles) and not stored.
    bool supports_parallel_copies() const;
    const Index* get_weighting_index() const { return this->index.get(); }
    bool reweights_at_caller_target() const { return !this->sequencer_limit_is_fixed; }
    // (mcmc-kernels.md BA-3) the largest the estimate can be: with a fixed
    // target and the proposal not evaluated (the simulator itself, as in an
    // ABC likelihood), the estimate is the mean of the points' weights, each
    // at most the factors' maximum (the kernel's height). +inf otherwise.
    // (Not log_maximum: that would switch on early rejection and early
    // stopping for existing ABC runs and change their output.)
    double coin_log_bound(const Parameters &parameters) const;

    // (dev/plan.md 3.21, step (b)) inside a factor that the caller's SMC
    // sequence changes (integrate u with is(…) under an ABC tolerance
    // sequence): the points are kept, and each evaluation weights them at the
    // caller's current target (the factors read it through the shared
    // parameters), as in the ABC-SMC of arXiv:2211.02172 (alg. 3)
    void set_follows_caller_target(bool follows)
    {
      this->follows_caller_target = follows;
      this->smcfixed_flag = !follows;
    }

    // (dev/algorithms/active-subspaces.md R2c) integrate u with is(…, as = P):
    // the points are the rows of the variable P in the caller's parameters
    // (u = row n), not drawn; and the gradient of the estimate's log in the
    // caller's variables (the points held): sum_n w_n grad log l(., u^n), or
    // for P itself, row n = w_n grad_u log l(., u^n)
    void set_points_variable(const std::string &points_variable_in, const std::string &points_target_in)
    {
      this->points_variable = points_variable_in;
      this->points_target = points_target_in;
    }
    // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc: the points are
    // u's transform (target_in = u) of randomised Sobol' points, then set up
    // as given points (scramble as RQMCPoints', 0 for independent draws)
    void set_random_numbers(int scramble_in, SimulateIndependentProposalPtr transform_in, const std::string &target_in)
    {
      this->random_numbers = scramble_in;
      this->rqmc_transform = transform_in;
      this->points_target = target_in;
    }
    bool has_points_variable() const { return !this->points_variable.empty(); }
    const std::string& get_points_variable() const { return this->points_variable; }
    // (AS7) at the caller's parameters x, each point's value (its weight's log)
    // and gradient in the integrated variable
    void point_values_and_gradients(const Parameters &x, arma::colvec &values, std::vector<arma::mat> &gradients);
    // (AS9) the same, the values only
    void point_values(const Parameters &x, arma::colvec &values);
    // (C447) each point's log l at power 1 from the values cached in an outer
    // particle (its output of this factor, made when the particle was last
    // evaluated at its current points): no likelihood evaluations. False if
    // they are not available (then use point_values).
    bool cached_point_values(const Particle &outer, arma::colvec &values) const;
    // (C447) each point's gradient of log l (power 1 in x), without
    // evaluating the likelihood (the factors' gradients are functions of the
    // point)
    void point_gradients(const Parameters &x, std::vector<arma::mat> &gradients);
    // (C452) own: this factor's output in the particle at x; if it holds the
    // values of x's points, the weights come from it and only the gradients
    // are evaluated
    // (C453) and the points' gradients cached in own across targets
    arma::mat gradient_of_log_estimate(const Parameters &x, const std::string &variable, SMCOutput* own = NULL);
    // common_power (C453): the power at x if every factor is annealed with
    // the same, non-constant power (so the gradient scales with it), else NaN
    bool output_point_values(const SMCOutput &own, const Parameters &x, arma::colvec &values, double* common_power = NULL) const;

    MoveOutput *move(RandomNumberGenerator &rng,
                     const Particle &particle) const;

    void weight_for_adapting_sequence(const Index *index,
                                      Particles &current_particles);

    MoveOutput *subsample_move(RandomNumberGenerator &rng,
                               const Particle &particle) const;

    void subsample_weight_for_adapting_sequence(const Index *index,
                                                Particles &current_particles);

  protected:
    SMCOutput *specific_run();

    // Chunked importance sampling (dev/plan.md 2.6a, G1): when the target is
    // fixed, the points are simulated and weighted in chunks of chunk_size
    // with one set of reused particle objects, and the generation is kept in
    // flat form (numbers) instead of one rich particle per point.
    bool can_run_in_chunks() const;
    void simulate_and_weight_in_chunks(SMCOutput *current_state);

    // The same for a run conditioned on parameters whose target may change
    // after simulation (dev/plan.md 2.6a, G2: the importance sampler inside
    // an ABC likelihood, reweighted at every new tolerance): each point's
    // smcfixed part is evaluated as soon as it is simulated and its adaptive
    // summary kept, so that the generation is flat and every weighting is
    // done from the summaries.
    bool can_run_flat_conditioned() const;

    // (dev/plan.md 3.21) as a likelihood estimator with a single target and
    // a fixed scale (each point's weight final once it is simulated): its
    // run is deferred to evaluation, and may stop early
    bool defers_simulation() const;
    bool simulate_smc_with_threshold(SMCOutput* simulation,
                                     const Parameters &conditioned_on_parameters,
                                     double threshold);

    // The chunk loop. conditioned_on_parameters: NULL for an unconditioned
    // run. summarise: keep adaptive summaries (otherwise the weights at the
    // fixed target).
    void simulate_in_chunks(SMCOutput *current_state,
                            const Parameters* conditioned_on_parameters,
                            bool summarise);

    // Whether the chunks of a run may be processed in parallel (G4).
    bool can_run_in_parallel() const;

    SMCOutput *specific_initialise_smc();

    void simulate_smc(SMCOutput *simulation);
    void evaluate_smc(SMCOutput *simulation);
    void evaluate_smcfixed_part_smc(SMCOutput *simulation);
    void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *simulation);

    SMCOutput *specific_run(const Parameters &conditioned_on_parameters);

    SMCOutput *specific_initialise_smc(const Parameters &conditioned_on_parameters);

    void simulate_smc(SMCOutput *simulation,
                      const Parameters &conditioned_on_parameters);

    void evaluate_smc(SMCOutput *simulation,
                      const Parameters &conditioned_on_parameters);
    void evaluate_smcfixed_part_smc(SMCOutput *simulation,
                                    const Parameters &conditioned_on_parameters);
    void evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *simulation,
                                                      const Parameters &conditioned_on_parameters);

    void subsample_simulate_smc(SMCOutput *simulation);

    void subsample_evaluate_smc(SMCOutput *simulation);
    void subsample_evaluate_smcfixed_part_smc(SMCOutput *simulation);
    void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *simulation);

    void subsample_simulate_smc(SMCOutput *simulation,
                                const Parameters &conditioned_on_parameters);
    void subsample_evaluate_smc(SMCOutput *simulation,
                                const Parameters &conditioned_on_parameters);
    void subsample_evaluate_smcfixed_part_smc(SMCOutput *simulation,
                                              const Parameters &conditioned_on_parameters);
    void subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *simulation,
                                                                const Parameters &conditioned_on_parameters);

    // This sets the scale of the abc kernel: function could be generalised to do other types of adaptation once the points are simulated
    void set_abc_scale(Particles* particles);
    void set_target_from_parameters(const Parameters &parameters);

    void make_copy(const ImportanceSampler &another);

    // the estimate at the caller's current target from the kept points: a
    // function of the points and the target only, so that a caller's
    // bisection over targets can try values in any order
    void weight_at_caller_target(SMCOutput *current_state, const Parameters &caller_parameters);
    bool follows_caller_target = false;
    std::string points_variable;
    std::string points_target;
    void simulate_from_points(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
    int random_numbers = 0;
    SimulateIndependentProposalPtr rqmc_transform = NULL;
    void simulate_from_rqmc(SMCOutput *current_state, const Parameters &conditioned_on_parameters);
    // (shared by the two above) the points given, weighted as draws from u's prior
    void setup_given_points(SMCOutput *current_state, std::vector<Parameters> &points, const Parameters &conditioned_on_parameters);
  public:
    bool follows_caller() const { return this->follows_caller_target; } // (C3)
    // (generalised-bayes.md GB-16) an ABC likelihood (sbi(...)): each
    // caller's point writes its estimate (log_likelihood) and, with
    // store_output = TRUE, for the caller's final generation, its simulated
    // data or summaries (the variables its kernel reads: "simulations", one
    // row per point, simulation_rows of them), from which continue_SMC makes
    // the estimate again (restore_simulations)
    void set_abc_records(bool store_simulations_in);
    bool writes_flat_records() const { return this->abc_records; }
    void buffer_flat_record(SMCOutput &output, const std::string &directory_name);
    void flush_flat_records();
    void set_writing_final_generation(bool final_in) { this->writing_final_generation = final_in; }
    void restore_simulations(SMCOutput *output, const arma::mat &simulations, const Parameters &conditioned_on_parameters);
    // (GB-19 S2) an ABC likelihood through a generator: its simulator and
    // Jacobian and the summaries' Jacobian, and the gradient of its estimate,
    // log mean_j K(s_j): sum_j w_j (d log K / d s_j) (d s_j / d theta), w_j the
    // kernel's normalised weights
    void set_simulation_functions(GeneratorJacobianPtr generator_jacobian_in, SummaryJacobianPtr summary_jacobian_in,
                                  SimulateModelPtr generator_simulate_in)
    {
      this->abc_generator_jacobian = generator_jacobian_in;
      this->abc_summary_jacobian = summary_jacobian_in;
      this->abc_generator_simulate = generator_simulate_in;
      // (the gradient reads the simulations, so the last generation is kept:
      // an ABC run writes only its flat records, so nothing more is written)
      if ((generator_jacobian_in != NULL) && (this->lag == 0))
        this->set_lag(1);
    }
    // (GB-19 S3b1) with covariates: the generator's Jacobian and simulator given the data
    void set_simulation_given_data(std::shared_ptr<const SimulationGivenData> given_in, SummaryJacobianPtr summary_jacobian_in)
    {
      this->abc_given_data = given_in;
      this->abc_summary_jacobian = summary_jacobian_in;
      if (given_in && given_in->has_jacobian() && (this->lag == 0))
        this->set_lag(1);
    }
    bool gradient_available(const std::string &variable) const { return this->has_abc_gradient(); }
    bool has_abc_gradient() const
    {
      return this->abc_records && ((this->abc_generator_jacobian != NULL) || (this->abc_generator_vjp != NULL) ||
                                   (this->abc_given_data && this->abc_given_data->has_jacobian()));
    }
    // (GB-21) a generator's reverse-mode vector-Jacobian product
    void set_generator_vjp(GeneratorVJPPtr vjp_in)
    {
      this->abc_generator_vjp = vjp_in;
      if ((vjp_in != NULL) && (this->lag == 0))
        this->set_lag(1);
    }
    arma::mat abc_gradient_of_log(const Parameters &x, const std::string &variable, SMCOutput *own);
  protected:
    GeneratorJacobianPtr abc_generator_jacobian = NULL;
    SummaryJacobianPtr abc_summary_jacobian = NULL;
    SimulateModelPtr abc_generator_simulate = NULL;
    std::shared_ptr<const SimulationGivenData> abc_given_data; // (GB-19 S3b1; null without covariates)
    GeneratorVJPPtr abc_generator_vjp = NULL; // (GB-21)
    bool abc_records = false;
    bool abc_store_simulations = false;
    bool writing_final_generation = false;
    std::string abc_record_path;
    std::vector<double> pending_abc_values;
    std::vector<double> pending_abc_simulations;
    size_t abc_simulation_rows = 0;
    size_t abc_simulation_columns = 0;

    // stored here
    // owned (dev/plan.md 3.5, CH3)
    std::unique_ptr<Index> index;

  };
}

#endif
