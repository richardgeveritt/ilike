#include <algorithm>
#include "annealed_likelihood_estimator_output.h"
#include "annealed_likelihood_estimator.h"
#include "importance_sampler.h"
#include "abc_likelihood_estimator.h"
#include "pareto_smoothing.h"
#include "nan_weights.h"
#include "vector_factor_variables.h"
#include "smc_worker.h"
#include "sequential_smc_worker.h"
#include "smc_output.h"
#include "utils.h"
#include "filesystem.h"
#include "ilike_hdf5_utils.h"
#include "exact_likelihood_estimator.h"
#include "parameter_particle_simulator.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "independent_proposal_kernel.h"
#include "custom_distribution_proposal_kernel.h"
#include "vector_factors.h"
#include "vector_index.h"
#include "positive_smc_criterion.h"
#include "factor_variables.h"
#include "chunk_parallel.h"
#include "progress_reporter.h"
#include <mutex>
#include "particle_simulator.h"
#include "rqmc_transform.h"
#include <memory>

namespace ilike
{
  ImportanceSampler::ImportanceSampler()
      : SMC()
  {
    this->index.reset();
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), false, smcfixed_flag_in, true, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    IndependentProposalKernel *proposal = new CustomDistributionProposalKernel(simulate_prior_in);
    proposal->set_proposal_parameters(&this->algorithm_parameters);

    std::vector<size_t> indices;
    std::vector<LikelihoodEstimator *> likelihood_estimators;
    likelihood_estimators.reserve(1);
    likelihood_estimators.push_back(new ExactLikelihoodEstimator(rng_in,
                                                                 seed_in,
                                                                 data_in,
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
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                "",
                                25,
                                smc_criterion);
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), true, smcfixed_flag_in, true, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    IndependentProposalKernel *proposal = new CustomDistributionProposalKernel(simulate_proposal_in,
                                                                               evaluate_log_proposal_in);
    proposal->set_proposal_parameters(&this->algorithm_parameters);

    std::vector<LikelihoodEstimator *> likelihood_estimators;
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
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                "",
                                25,
                                smc_criterion);
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), true, smcfixed_flag_in, true, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    proposal_in->set_proposal_parameters(&this->algorithm_parameters);
    std::vector<size_t> indices;
    std::vector<LikelihoodEstimator *> likelihood_estimators;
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
    this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                              likelihood_estimators));

    this->parallel = parallel_in;
    this->the_worker.reset(new SequentialSMCWorker(this));

    std::vector<double> schedule_in;
    schedule_in.push_back(0.0);
    schedule_in.push_back(1.0);
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                "",
                                25,
                                smc_criterion);
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    proposal_in->set_proposal_parameters(&this->algorithm_parameters);

    this->index.reset(without_cancelled_index);

    this->factors.reset(new VectorFactors(likelihood_estimators_in));

    // Need to construct LikelihoodEstimator to read in to this constructor.
    this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                              likelihood_estimators_in));

    this->parallel = parallel_in;
    this->the_worker.reset(new SequentialSMCWorker(this));

    std::vector<double> schedule_in;
    schedule_in.push_back(1.0);
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                target_variable_in,
                                100,
                                smc_criterion);
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    proposal_in->set_proposal_parameters(&this->algorithm_parameters);

    this->index.reset(without_cancelled_index);

    this->factors.reset(new VectorFactors(likelihood_estimators_in));

    // Need to construct LikelihoodEstimator to read in to this constructor.
    this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                              likelihood_estimators_in));

    this->parallel = parallel_in;
    this->the_worker.reset(new SequentialSMCWorker(this));

    std::vector<double> schedule_in;
    schedule_in.push_back(target_value_in);
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                target_variable_in,
                                25,
                                smc_criterion);
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    proposal_in->set_proposal_parameters(&this->algorithm_parameters);

    std::vector<size_t> indices;
    indices.reserve(likelihood_estimators_in.size());
    for (size_t i = 0; i < likelihood_estimators_in.size(); ++i)
      indices.push_back(i);
    this->index.reset(new VectorIndex(indices));

    this->factors.reset(new VectorFactors(likelihood_estimators_in));

    // Need to construct LikelihoodEstimator to read in to this constructor.
    this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                              likelihood_estimators_in));

    this->parallel = parallel_in;
    this->the_worker.reset(new SequentialSMCWorker(this));

    std::vector<double> schedule_in;
    schedule_in.push_back(1.0);
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                target_variable_in,
                                100,
                                smc_criterion);

    // sort out ABC scaling

    size_t data_size = 0;
    for (auto i = measurement_variables_in.begin();
         i != measurement_variables_in.end();
         ++i)
    {
      data_size = data_size + (*this->data)[*i].n_elem;
    }

    // if scale variable is not set, we are not using a scale at all, and we set it to be ones
    if (scale_variable_in == "")
    {
      this->sequencer.scale_variable = "default_scale";
      arma::colvec scale = arma::colvec(data_size);
      scale.fill(1.0);
      this->sequencer.schedule_parameters[this->sequencer.scale_variable] = scale;
      this->sequencer.find_scale = false;
    }
    else // if the scale variable is set, then either we have read in a valid scale, or it must be estimated through simulation
    {
      this->sequencer.scale_variable = scale_variable_in;

      if (scale_in.n_elem == data_size)
      {
        this->sequencer.schedule_parameters[this->sequencer.scale_variable] = scale_in;
        this->sequencer.find_scale = false;
      }
      else
      {
        Rcpp::stop("Scale variable is set, but the scale is not the correct size (it does not match the dimensions of the observed data).");
      }
    }
  }

  ImportanceSampler::ImportanceSampler(RandomNumberGenerator *rng_in,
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
                                       const std::string &results_name_in)
      : SMC(rng_in, seed_in, data_in, algorithm_parameters_in, number_of_particles_in, size_t(store_output), 0, std::vector<const ProposalKernel *>(), double(number_of_particles_in), proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
  {
    this->chunk_size = grain_size_in;
    proposal_in->set_proposal_parameters(&this->algorithm_parameters);

    std::vector<size_t> indices;
    indices.reserve(likelihood_estimators_in.size());
    for (size_t i = 0; i < likelihood_estimators_in.size(); ++i)
      indices.push_back(i);
    this->index.reset(new VectorIndex(indices));

    this->factors.reset(new VectorFactors(likelihood_estimators_in));

    // Need to construct LikelihoodEstimator to read in to this constructor.
    this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                              likelihood_estimators_in));

    this->parallel = parallel_in;
    this->the_worker.reset(new SequentialSMCWorker(this));

    std::vector<double> schedule_in;
    schedule_in.push_back(target_value_in);
    SMCCriterion *smc_criterion = new PositiveSMCCriterion();
    this->sequencer = Sequencer(this->the_worker.get(),
                                schedule_in,
                                target_variable_in,
                                25,
                                smc_criterion);

    // sort out ABC scaling

    size_t data_size = 0;
    for (auto i = measurement_variables_in.begin();
         i != measurement_variables_in.end();
         ++i)
    {
      data_size = data_size + (*this->data)[*i].n_elem;
    }

    // if scale variable is not set, we are not using a scale at all, and we set it to be ones
    if (scale_variable_in == "")
    {
      this->sequencer.scale_variable = "default_scale";
      arma::colvec scale = arma::colvec(data_size);
      scale.fill(1.0);
      this->sequencer.schedule_parameters[this->sequencer.scale_variable] = scale;
      this->sequencer.find_scale = false;
    }
    else // if the scale variable is set, then either we have read in a valid scale, or it must be estimated through simulation
    {
      this->sequencer.scale_variable = scale_variable_in;

      if (scale_in.n_elem == data_size)
      {
        this->sequencer.schedule_parameters[this->sequencer.scale_variable] = scale_in;
        this->sequencer.find_scale = false;
      }
      else
      {
        Rcpp::stop("Scale variable is set, but the scale is not the correct size (it does not match the dimensions of the observed data).");
      }
    }
  }

  // Copy constructor for the ImportanceSampler class.
  ImportanceSampler::ImportanceSampler(const ImportanceSampler &another)
      : SMC(another)
  {
    this->make_copy(another);
  }

  // Destructor for the ImportanceSampler class.
  ImportanceSampler::~ImportanceSampler()
  {
    this->index.reset();
  }

  void ImportanceSampler::operator=(const ImportanceSampler &another)
  {
    if (this == &another)
    { // if a==a
      return;
    }

    this->index.reset();

    SMC::operator=(another);
    this->make_copy(another);
  }

  // Set the sequence variable (e.g. the ABC tolerance) to the value the
  // caller passes in parameters. The particles see it because they share the
  // sequencer's schedule_parameters (assignment writes into the shared matrix).
  void ImportanceSampler::set_target_from_parameters(const Parameters &parameters)
  {
    const std::string &variable = this->sequencer.variable_names.back();
    // (stops with a message naming the variable if the caller does not set it)
    double value = parameters[variable][0];
    this->sequencer.schedule_parameters[variable] = value;
  }

  void ImportanceSampler::set_abc_scale(Particles *particles)
  {
    if (this->sequencer.find_scale == true)
    {
      arma::mat packed_members;
      std::vector<arma::rowvec> partially_packed_members_row;
      // can be done in parallel
      for (auto i = particles->particles.begin();
           i != particles->particles.end();
           ++i)
      {
        arma::colvec packed_parameters = (*i)->back().get_colvec(this->sequencer.scale_variables);
        partially_packed_members_row.push_back(arma::conv_to<arma::rowvec>::from(packed_parameters));
      }

      // must be serial
      for (size_t i = 0;
           i < partially_packed_members_row.size();
           ++i)
      {
        if (i == 0)
        {
          packed_members = partially_packed_members_row[i];
        }
        else
        {
          packed_members = join_cols(packed_members, partially_packed_members_row[i]);
        }
      }

      arma::colvec abc_scale = arma::stddev(packed_members, 0, 0);
      for (size_t i = 0;
           i < abc_scale.n_elem;
           ++i)
      {
        if (abc_scale[i] == 0.0)
          abc_scale[i] = 1.0;
      }
      this->sequencer.schedule_parameters[this->sequencer.scale_variable] = abc_scale;
    }
  }

  SMC *ImportanceSampler::smc_duplicate() const
  {
    return (new ImportanceSampler(*this));
  }

  LikelihoodEstimator *ImportanceSampler::duplicate() const
  {
    return (new ImportanceSampler(*this));
  }

  void ImportanceSampler::make_copy(const ImportanceSampler &another)
  {
    this->follows_caller_target = another.follows_caller_target;
    this->points_variable = another.points_variable;
    this->points_target = another.points_target;
    this->random_numbers = another.random_numbers;
    this->rqmc_transform = another.rqmc_transform;
    if (another.index != NULL)
      this->index.reset(another.index->duplicate());
    else
      this->index.reset();
    // (GB-16)
    this->abc_records = another.abc_records;
    this->abc_store_simulations = another.abc_store_simulations;
    this->abc_generator_jacobian = another.abc_generator_jacobian; // (GB-19 S2)
    this->abc_summary_jacobian = another.abc_summary_jacobian;
    this->abc_generator_simulate = another.abc_generator_simulate;
    this->abc_given_data = another.abc_given_data; // (GB-19 S3b1)
    this->abc_generator_vjp = another.abc_generator_vjp; // (GB-21)
  }

  // (generalised-bayes.md GB-16) an ABC likelihood's records: the estimate of
  // each caller's point, and with store_output its simulations for the
  // caller's final generation (the nested generations are no longer written:
  // their layout kept only one point's run per generation)
  void ImportanceSampler::set_abc_records(bool store_simulations_in)
  {
    this->abc_records = true;
    this->abc_store_simulations = store_simulations_in;
  }

  void ImportanceSampler::buffer_flat_record(SMCOutput &output, const std::string &directory_name)
  {
    if (this->abc_record_path.empty())
    {
      std::string folder = directory_name + "_smc";
      if (!directory_exists(folder))
        make_directory(folder);
      this->abc_record_path = folder + "/output.h5";
    }
    this->pending_abc_values.push_back(output.log_likelihood);
    if (!(this->abc_store_simulations && this->writing_final_generation) || (output.number_of_smc_iterations() == 0))
      return;
    std::vector<std::string> names;
    std::vector<size_t> sizes;
    this->written_variables(names, sizes);
    Particles &generation = output.back();
    arma::mat points;
    if (generation.is_flat())
      points = generation.flat_points.matrix_of(names);
    else
    {
      for (size_t i = 0; i < generation.particles.size(); ++i)
      {
        arma::rowvec row = generation.particles[i]->back().get_rowvec(names);
        if (i == 0)
          points.set_size(generation.particles.size(), row.n_elem);
        points.row(i) = row;
      }
    }
    if ((this->abc_simulation_rows == 0) && (points.n_rows > 0))
    {
      this->abc_simulation_rows = points.n_rows;
      this->abc_simulation_columns = points.n_cols;
    }
    if ((points.n_rows != this->abc_simulation_rows) || (points.n_cols != this->abc_simulation_columns))
      Rcpp::stop("an ABC likelihood's simulations: not the same number for every point (store_output = TRUE).");
    for (arma::uword i = 0; i < points.n_rows; ++i)
      for (arma::uword k = 0; k < points.n_cols; ++k)
        this->pending_abc_simulations.push_back(points(i, k));
  }

  void ImportanceSampler::flush_flat_records()
  {
    if (this->abc_record_path.empty() || this->pending_abc_values.empty())
      return;
    std::shared_ptr<HighFive::File> file = h5_open_or_create(this->abc_record_path);
    h5_append_doubles(*file, "log_likelihood", this->pending_abc_values);
    if (!this->pending_abc_simulations.empty())
    {
      h5_append_rows(*file, "simulations", this->pending_abc_simulations, this->abc_simulation_rows*this->abc_simulation_columns);
      std::vector<std::string> names;
      std::vector<size_t> sizes;
      this->written_variables(names, sizes);
      HighFive::Group root = file->getGroup("/");
      h5_set_sizet_attr(root, "simulation_rows", {this->abc_simulation_rows});
      h5_set_str_attr(root, "variable_names", names);
      h5_set_sizet_attr(root, "variable_sizes", sizes);
    }
    this->pending_abc_values.clear();
    this->pending_abc_simulations.clear();
    this->abc_record_path.clear();
  }

  // (GB-16) continue_SMC: the estimate made again from the stored run's
  // simulations (one row per point, the written variables in order), as a
  // generation from given points (as is(..., as = u) makes one), then weighted
  void ImportanceSampler::restore_simulations(SMCOutput *output, const arma::mat &simulations,
                                              const Parameters &conditioned_on_parameters)
  {
    std::vector<std::string> names;
    std::vector<size_t> sizes;
    this->written_variables(names, sizes);
    size_t columns = 0;
    for (size_t size : sizes)
      columns += size;
    if ((simulations.n_cols != columns) || (simulations.n_rows != this->number_of_particles))
      Rcpp::stop("continue_SMC: the stored ABC simulations are " + std::to_string(simulations.n_rows) + " of " +
                 std::to_string(simulations.n_cols) + " numbers, and the factor's are " + std::to_string(this->number_of_particles) +
                 " of " + std::to_string(columns) + ".");
    std::vector<Parameters> points(simulations.n_rows);
    for (arma::uword i = 0; i < simulations.n_rows; ++i)
    {
      arma::uword at = 0;
      for (size_t v = 0; v < names.size(); ++v)
      {
        points[i][names[v]] = arma::mat(simulations.row(i).subvec(at, at + sizes[v] - 1).t());
        at += sizes[v];
      }
    }
    this->setup_given_points(output, points, conditioned_on_parameters);
    this->evaluate_smc(output, conditioned_on_parameters);
  }

  // (generalised-bayes.md GB-19 S2) the gradient of an ABC estimate, log of
  // the mean over the simulations of the kernel K(s_j) (the generation's
  // weights): sum_j w_j (d log K / d s_j) (d s_j / d variable), with w_j the
  // normalised weights and d s_j / d variable through the summaries' and the
  // generator's Jacobians at the simulation's noise
  arma::mat ImportanceSampler::abc_gradient_of_log(const Parameters &x, const std::string &variable, SMCOutput *own)
  {
    const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
    const ABCLikelihoodEstimator* abc = (vector_factors != NULL) ? dynamic_cast<const ABCLikelihoodEstimator*>(vector_factors->get_likelihood_estimator(0)) : NULL;
    if ((abc == NULL) || (abc->get_abc_kernel() == NULL))
      Rcpp::stop("the gradient of an ABC likelihood: no ABC kernel.");
    const arma::mat &value = x[variable];
    arma::rowvec total(value.n_elem, arma::fill::zeros);
    if ((own == NULL) || (own->number_of_smc_iterations() == 0))
      return arma::mat(arma::size(value), arma::fill::zeros);
    Particles &generation = own->back();
    // (the kernel's weights normalised here: the generation's own normalised
    // weights are not set when the estimate is made)
    const arma::colvec unnormalised = generation.unnormalised_log_weights;
    const double top = unnormalised.max();
    if (!std::isfinite(top))
      return arma::mat(arma::size(value), arma::fill::zeros);
    const arma::colvec log_w = unnormalised - (top + std::log(arma::accu(arma::exp(unnormalised - top))));
    for (arma::uword j = 0; j < log_w.n_elem; ++j)
    {
      const double w = std::exp(log_w(j));
      if (!(w > 0.0))
        continue;
      // (the simulation's own variables first, then the generation's schedule
      // (its tolerance), then the caller's, each only where missing)
      const Parameters simulation = generation.is_flat() ? generation.flat_points.parameters_at(j) : generation.particles[j]->back().parameters;
      const Parameters point = simulation.merge(generation.schedule_parameters).merge(x);
      const arma::mat* noise = point.find_vector("ilike_noise");
      if (noise == NULL)
        Rcpp::stop("the gradient of an ABC likelihood: a simulation's noise was not kept.");
      arma::rowvec kernel = abc->get_abc_kernel()->log_kernel_gradient(point);
      // (generalised-bayes.md GB-21) a reverse-mode vector-Jacobian product:
      // the kernel's derivative (its covariates' columns dropped, when it
      // compares (covariate, response) rows) times the generator's Jacobian, in one sweep
      if ((this->abc_generator_vjp != NULL) || (this->abc_given_data && ((this->abc_given_data->vjp != NULL) || (this->abc_given_data->forecast_vjp != NULL))))
      {
        if (this->abc_given_data && !this->abc_given_data->covariates.empty())
        {
          const std::vector<std::string> &compared = abc->get_abc_kernel()->get_data_variables();
          if (std::find(compared.begin(), compared.end(), this->abc_given_data->covariates[0]) != compared.end())
          {
            arma::uword covariate_elements = 0;
            for (const std::string &covariate : this->abc_given_data->covariates)
              covariate_elements += (*this->abc_given_data->data)[covariate].n_elem;
            kernel = kernel.tail(kernel.n_elem - covariate_elements);
          }
        }
        const arma::rowvec part = this->abc_given_data
          ? simulation_vjp_given_data(*this->abc_given_data, this->abc_summary_jacobian, variable, x, arma::vectorise(*noise), w*kernel)
          : simulation_vjp(this->abc_generator_jacobian, this->abc_generator_vjp, this->abc_summary_jacobian, this->abc_generator_simulate,
                           variable, x, arma::vectorise(*noise), w*kernel);
        if (part.n_elem != value.n_elem)
          Rcpp::stop("the gradient of an ABC likelihood: a simulation's vector-Jacobian product has the wrong size.");
        total += part;
        continue;
      }
      const arma::mat jacobian = this->abc_given_data
        ? simulation_jacobian_given_data(*this->abc_given_data, this->abc_summary_jacobian, variable, x, arma::vectorise(*noise))
        : simulation_jacobian(this->abc_generator_jacobian, this->abc_summary_jacobian, this->abc_generator_simulate,
                              variable, x, arma::vectorise(*noise));
      // (GB-19 S3b1) a discrepancy compares (covariate, response) rows, the
      // covariates' columns first: their Jacobian is zero, so their part of
      // the kernel's derivative is dropped
      if (this->abc_given_data && (kernel.n_elem > jacobian.n_rows))
      {
        arma::uword covariate_elements = 0;
        for (const std::string &covariate : this->abc_given_data->covariates)
          covariate_elements += (*this->abc_given_data->data)[covariate].n_elem;
        if (kernel.n_elem == jacobian.n_rows + covariate_elements)
          kernel = kernel.tail(jacobian.n_rows);
      }
      if ((jacobian.n_rows != kernel.n_elem) || (jacobian.n_cols != value.n_elem))
        Rcpp::stop("the gradient of an ABC likelihood: a simulation's Jacobian has the wrong size.");
      total += w*kernel*jacobian;
    }
    arma::mat gradient = total;
    gradient.reshape(value.n_rows, value.n_cols);
    return gradient;
  }

  SMCOutput *ImportanceSampler::specific_run()
  {
    SMCOutput *simulation = this->initialise_smc();
    ProgressScope progress(this->show_progress, double(this->number_of_particles), "Importance sampling");
    if (this->parallel && !this->can_run_in_chunks())
      this->parallel_refused = true;
    if (this->can_run_in_chunks())
    {
      this->progress_counts_points = this->show_progress;
      this->simulate_and_weight_in_chunks(simulation);
      this->progress_counts_points = false;
      this->evaluate_smcadaptive_part_given_smcfixed_smc(simulation);
    }
    else
    {
      this->simulate_smc(simulation);
      this->evaluate_smc(simulation);
    }
    simulation->normalise_and_resample_weights();
    return simulation;
  }

  bool ImportanceSampler::can_run_in_chunks() const
  {
    // The weights computed while a chunk is simulated must be the final ones,
    // so the target must be fixed: one schedule point and a criterion that
    // always accepts it (no bisection), and no scale computed from all the
    // points (ABC). Weighting at other targets is G2 (adaptive summaries).
    // (following a caller's target, c5: flat when every factor gives
    // summaries, checked below; otherwise rich)
    if (this->force_rich_generations || this->proposed_particles_inputted)
      return false;
    if ((this->particle_simulator == NULL) || (this->number_of_particles == 0))
      return false;
    if (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL)
      return false;
    if (!this->sequencer_limit_is_fixed || this->sequencer.find_scale)
      return false;
    if ((this->sequencer.schedules.size() != 1) || (this->sequencer.schedules.back().size() != 1))
      return false;
    if (dynamic_cast<const PositiveSMCCriterion*>(this->sequencer.criterion.get()) == NULL)
      return false;
    return true;
  }

  void ImportanceSampler::simulate_and_weight_in_chunks(SMCOutput *current_state)
  {
    this->simulate_in_chunks(current_state, NULL, false);
  }

  bool ImportanceSampler::can_run_flat_conditioned() const
  {
    // Moving the smcfixed part to simulation time leaves every random number
    // unchanged only if that part uses none (checked per estimator), and
    // weighting from summaries needs every factor of the index to have one.
    if (this->force_rich_generations || this->proposed_particles_inputted)
      return false;
    if ((this->particle_simulator == NULL) || (this->number_of_particles == 0))
      return false;
    if (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL)
      return false;
    if (this->sequencer.find_scale)
      return false;
    if ((this->factors == NULL) || !this->factors->supports_flat_generations(this->index.get()))
      return false;
    return true;
  }

  bool ImportanceSampler::defers_simulation() const
  {
    // ((DA3) a run paired by common seeds has whole generations, with a
    // stream per point, and defers too: its draws are made at its first
    // evaluation, from its partner's seed when that has made its draws, so a
    // screened proposal draws it only after passing the screens)
    return this->sequencer_limit_is_fixed && !this->proposal_is_evaluated &&
      (this->can_run_flat_conditioned() || this->per_point_streams);
  }

  double ImportanceSampler::coin_log_bound(const Parameters &parameters) const
  {
    // (as simulate_smc_with_threshold's bound below, without its conditions
    // for running flat, which do not change the estimate: a scale found from
    // the points (find_scale) changes the kernel, so it has no bound)
    if (!this->sequencer_limit_is_fixed || this->proposal_is_evaluated || (this->factors == NULL) ||
        this->sequencer.find_scale)
      return arma::datum::inf;
    return this->factors->log_maximum(this->index.get(), this->sequencer.schedule_parameters.merge(parameters));
  }

  // (dev/plan.md 3.21) the estimate is the mean of N weights, each at most
  // M = the sum of the factors' maxima (an ABC kernel's largest value): after
  // n points with weights summing to S it is at most (S + (N - n) e^M)/N, so
  // the run stops when the log of that is below threshold. The points are
  // made in chunks with their own random-number streams, so a run that does
  // not stop is the run without the check, except for the chunk size, which
  // is made small enough (16 chunks) for the check to be useful.
  bool ImportanceSampler::simulate_smc_with_threshold(SMCOutput* simulation,
                                                      const Parameters &conditioned_on_parameters,
                                                      double threshold)
  {
    // (the factors' maxima and values read the sequence's variable and, for
    // generated factors, the caller's parameters (c5): the schedule first,
    // since merge keeps the first value of a name)
    const Parameters schedule_parameters = this->sequencer.schedule_parameters.merge(conditioned_on_parameters);
    double M = (this->factors != NULL) ? this->factors->log_maximum(this->index.get(), schedule_parameters) : arma::datum::inf;
    size_t N = this->number_of_particles;
    if (!std::isfinite(M) || (N == 0) || !this->can_run_flat_conditioned())
    {
      this->simulate_smc(simulation, conditioned_on_parameters);
      return false;
    }
    double log_N = std::log(double(N));
    double S = -arma::datum::inf;
    size_t done_before = 0;
    std::vector<double> values;
    const Index* index = this->index.get();
    auto log_add = [](double a, double b) {
      if (a == -arma::datum::inf) return b;
      if (b == -arma::datum::inf) return a;
      double top = std::max(a, b);
      return top + std::log(std::exp(a - top) + std::exp(b - top));
    };
    this->chunk_stop = [&](Particles &generation, size_t done) -> bool
    {
      size_t count = done - done_before;
      if ((count > 0) && (generation.adaptive_summary_evaluator != NULL))
      {
        values.resize(count);
        size_t stride = generation.adaptive_summaries.n_rows;
        generation.adaptive_summary_evaluator->smcadaptive_from_summaries(index,
                                                                         generation.adaptive_summaries.memptr() + done_before*stride,
                                                                         stride, count, schedule_parameters, values.data());
        for (size_t j = 0; j < count; ++j)
          S = log_add(S, values[j]);
      }
      done_before = done;
      double rest = (done < N) ? std::log(double(N - done)) + M : -arma::datum::inf;
      return log_add(S, rest) - log_N < threshold;
    };
    size_t chunk_size = this->chunk_size;
    size_t small = (N + 15)/16;
    if ((this->chunk_size == 0) || (this->chunk_size > small))
      this->chunk_size = small;
    this->simulate_smc(simulation, conditioned_on_parameters);
    this->chunk_size = chunk_size;
    this->chunk_stop = nullptr;
    return this->chunk_stopped;
  }

  void ImportanceSampler::simulate_in_chunks(SMCOutput *current_state,
                                             const Parameters* conditioned_on_parameters,
                                             bool summarise)
  {
    this->simulate_generation_in_chunks(current_state,
                                        conditioned_on_parameters,
                                        summarise,
                                        this->index.get(),
                                        this->lag > 0);
  }

  bool ImportanceSampler::can_run_in_parallel() const
  {
    // Chunks may run at the same time if nothing they call shares mutable
    // state, or if each group can have its own copy of what does (G5).
    return (this->factors != NULL) &&
      (this->factors->supports_parallel_chunks() || this->factors->supports_parallel_copies());
  }

  bool ImportanceSampler::supports_parallel_copies() const
  {
    // (dev/algorithms/active-subspaces.md R2c) points from P: a copy draws
    // nothing but the resampling variables (from the redirected seed counter),
    // and its rich generation is repointed to this estimator
    // (SMCOutput::repoint_estimator), whether or not it follows the caller
    if (this->has_points_variable())
      return (this->factors != NULL) && this->factors->supports_parallel_copies();
    // (not when following the caller's target, c5: its outputs keep their
    // points between the caller's steps, tied to this estimator)
    return !this->follows_caller_target && this->can_run_flat_conditioned() && (this->lag == 0) &&
      (this->factors != NULL) && this->factors->supports_parallel_copies();
  }

  SMCOutput *ImportanceSampler::specific_initialise_smc()
  {
    SMCOutput *output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
    return output;
  }

  void ImportanceSampler::simulate_smc(SMCOutput *current_state)
  {
    this->simulate_proposal(current_state);
  }

  void ImportanceSampler::evaluate_smc(SMCOutput *current_state)
  {
    //

    this->evaluate_smcfixed_part_smc(current_state);
    this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
  }

  void ImportanceSampler::evaluate_smcfixed_part_smc(SMCOutput *current_state)
  {

    this->the_worker->smcfixed_weight(this->index.get(),
                                      current_state->back());

  }

  void ImportanceSampler::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *current_state)
  {
    if (this->follows_caller_target)
    {
      this->weight_at_caller_target(current_state, this->sequencer.schedule_parameters);
      return;
    }

    this->set_abc_scale(&current_state->back());

    this->sequencer.find_next_target_bisection(current_state, this->index.get());

    current_state->log_likelihood = current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters;

    current_state->set_time_and_reset_start();

    current_state->terminate();
    current_state->estimate_complete = true; // (C2)
  }

  MoveOutput *ImportanceSampler::move(RandomNumberGenerator &rng,
                                      const Particle &particle) const
  {
    return new SinglePointMoveOutput(std::move(particle));
  }

  void ImportanceSampler::weight_for_adapting_sequence(const Index *index,
                                                       Particles &current_particles)
  {
    if (current_particles.is_flat())
    {
      if (current_particles.adaptive_summary_state == 1)
      {
        // from the adaptive summaries kept when it was simulated
        this->weight_from_summaries_if_possible(index, current_particles);
      }
      else
      {
        // weights computed while the generation was simulated (at its only
        // target: see can_run_in_chunks)
        this->the_worker->set_unnormalised_log_incremental_weights(current_particles.flat_incremental_log_weights);
      }
      return;
    }
    this->the_worker->smcadaptive_given_smcfixed_weight(index,
                                                        current_particles);
  }

  // (dev/plan.md 3.21, step (b)) the points were drawn from the prior of the
  // variable integrated out, which is the proposal and cancels, so each
  // point's weight at the current target is its value of the other factors
  // (the data's densities, which read the caller's target, e.g. an ABC
  // tolerance, through the shared parameters): the estimate is their mean.
  // The points are kept (no terminate()), to be weighted again at the
  // caller's next target.
  void ImportanceSampler::weight_at_caller_target(SMCOutput *current_state, const Parameters &caller_parameters)
  {
    Particles &generation = current_state->back();
    size_t n = generation.size();
    double log_likelihood = -arma::datum::inf;
    if (n > 0)
    {
      arma::colvec values(n);
      if (generation.is_flat())
      {
        // (c5) from the points' summaries (an ABC kernel: two numbers each),
        // at the caller's target, which the parameters hold
        if ((generation.adaptive_summary_state != 1) || (generation.adaptive_summary_evaluator == NULL))
          Rcpp::stop("ImportanceSampler::weight_at_caller_target: the generation has no summaries.");
        size_t stride = generation.adaptive_summaries.n_rows;
        generation.adaptive_summary_evaluator->smcadaptive_from_summaries(this->index.get(), generation.adaptive_summaries.memptr(),
                                                                         stride, n, caller_parameters, values.memptr());
      }
      else
      {
        for (size_t i = 0; i < n; ++i)
          values[i] = generation[i]->back().evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
      }
      { arma::colvec none; replace_nan_weights(values, none, none); } // (C570) a NaN target is zero density
      // (P7 stage 3) integrate u with is(…, smoothing = pareto)
      double raw_pareto_k = arma::datum::nan;
      if (this->pareto_smoothing && (this->pareto_smoothing_when == 0))
        raw_pareto_k = pareto_smooth_log_weights_above(values, this->pareto_smoothing_above);
      generation.raw_pareto_k = raw_pareto_k;
      log_likelihood = log_sum_exp(values) - std::log(double(n));
      // (AS6) keep = true: the points' weights at the caller's current power,
      // to be written (the proposal, the prior of the variable integrated
      // out, cancels, so each weight is the point's value; the estimate is
      // their log mean)
      if (this->written_while_following)
      {
        generation.unnormalised_log_weights = values - std::log(double(n));
        generation.calculate_log_normalising_constant();
        generation.normalise_weights();
      }
    }
    current_state->log_likelihood = log_likelihood;
    current_state->set_llhd(log_likelihood);
  }

  SMCOutput *ImportanceSampler::specific_run(const Parameters &conditioned_on_parameters)
  {
    SMCOutput *simulation = this->initialise_smc(conditioned_on_parameters);
    this->simulate_smc(simulation, conditioned_on_parameters);
    this->evaluate_smc(simulation, conditioned_on_parameters);
    simulation->normalise_and_resample_weights();
    return simulation;
  }

  SMCOutput *ImportanceSampler::specific_initialise_smc(const Parameters &conditioned_on_parameters)
  {
    SMCOutput *output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
    return output;
  }

  // (R2c) the points from the rows of the caller's variable P (u = row n),
  // weighted as if drawn from u's prior (which cancels): no random numbers but
  // the resampling variables, from a stream of the run's seed
  void ImportanceSampler::simulate_from_points(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
  {
    const arma::mat* P = conditioned_on_parameters.find_vector(this->points_variable);
    if (P == NULL)
      Rcpp::stop("integrate " + this->points_target + " with is(…, as = " + this->points_variable + "): no " + this->points_variable + " in the parameters.");
    if (P->n_rows != this->number_of_particles)
      Rcpp::stop("integrate " + this->points_target + " with is(points = " + std::to_string(this->number_of_particles) + ", as = " +
                 this->points_variable + "): " + this->points_variable + " has " + std::to_string(P->n_rows) + " rows, one per point.");
    std::vector<Parameters> points(P->n_rows);
    for (arma::uword n = 0; n < P->n_rows; ++n)
      points[n][this->points_target] = arma::mat(P->row(n).t());
    this->setup_given_points(current_state, points, conditioned_on_parameters);
  }

  // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc: point n is u's
  // transform of Sobol' point n (a new randomisation for each estimate, its
  // key drawn from the sampler's generator), u drawn from its distribution
  // given the caller's parameters, so weighted as given points are
  void ImportanceSampler::simulate_from_rqmc(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
  {
    const uint64_t key = (*this->rng)();
    std::vector<arma::mat> drawn = rqmc_transformed_points(this->rqmc_transform, *this->rng, conditioned_on_parameters, this->points_target,
                                                           this->number_of_particles, key, this->random_numbers,
                                                           "integrate " + this->points_target + " with is(…, random_numbers = rqmc)");
    std::vector<Parameters> points(drawn.size());
    for (size_t n = 0; n < drawn.size(); ++n)
      points[n][this->points_target] = drawn[n];
    this->setup_given_points(current_state, points, conditioned_on_parameters);
  }

  void ImportanceSampler::setup_given_points(SMCOutput *current_state, std::vector<Parameters> &points,
                                             const Parameters &conditioned_on_parameters)
  {
    arma::colvec log_probabilities(points.size(), arma::fill::zeros);
    Particles* next_particles = current_state->add_particles();
    next_particles->setup(points, log_probabilities, this->factors.get(), &this->proposals_to_transform_for,
                          &this->proposals_to_find_gradient_for, conditioned_on_parameters, this->sequencer.schedule_parameters);
    if ((this->rng != NULL) && (this->seed != NULL))
    {
      size_t z = *this->seed + 2*size_t(0x9E3779B97F4A7C15ULL);
      z = (z ^ (z >> 30))*size_t(0xBF58476D1CE4E5B9ULL);
      z = (z ^ (z >> 27))*size_t(0x94D049BB133111EBULL);
      RandomNumberGenerator stream(*this->rng);
      stream.seed(z ^ (z >> 31));
      next_particles->simulate_resampling_variables(stream);
    }
    current_state->back().initialise_weights();
  }

  // (R2c) the estimate's gradient at the caller's parameters x (any point: an
  // HMC trajectory asks the starting particle's outputs at other points, as
  // the factors' gradients are functions of the parameters given, C208): each
  // point is x with u = row n of x's P, its value (the weight) and gradient
  // from a particle of the inner factors made there
  void ImportanceSampler::point_values_and_gradients(const Parameters &x, arma::colvec &values, std::vector<arma::mat> &gradients)
  {
    const arma::mat* P = x.find_vector(this->points_variable);
    if (P == NULL)
      Rcpp::stop("integrate " + this->points_target + " with is(…, as = " + this->points_variable + "): no " + this->points_variable + " in the parameters.");
    const arma::uword n = P->n_rows;
    values.set_size(n);
    gradients.assign(n, arma::mat());
    for (arma::uword i = 0; i < n; ++i)
    {
      Parameters at = x;
      at.overwrite_variable(this->points_target, arma::mat(P->row(i).t()));
      at.merge_with_fixed(this->sequencer.schedule_parameters);
      Particle point(at, this->factors.get(), NULL, NULL);
      point.evaluate_smcfixed_part_of_likelihoods(this->index.get());
      values[i] = point.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
      const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(point.factor_variables.get());
      if (factor_variables == NULL)
        Rcpp::stop("integrate … with is(…, as = …): the gradient is not available for this model.");
      gradients[i] = factor_variables->direct_get_gradients_of_log_at(this->index.get(), std::vector<std::string>{this->points_target}, point.parameters)[0];
    }
  }

  void ImportanceSampler::point_values(const Parameters &x, arma::colvec &values)
  {
    const arma::mat* P = x.find_vector(this->points_variable);
    if (P == NULL)
      Rcpp::stop("integrate " + this->points_target + " with is(…, as = " + this->points_variable + "): no " + this->points_variable + " in the parameters.");
    const arma::uword n = P->n_rows;
    values.set_size(n);
    for (arma::uword i = 0; i < n; ++i)
    {
      Parameters at = x;
      at.overwrite_variable(this->points_target, arma::mat(P->row(i).t()));
      at.merge_with_fixed(this->sequencer.schedule_parameters);
      Particle point(at, this->factors.get(), NULL, NULL);
      point.evaluate_smcfixed_part_of_likelihoods(this->index.get());
      values[i] = point.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    }
  }

  bool ImportanceSampler::cached_point_values(const Particle &outer, arma::colvec &values) const
  {
    const VectorFactorVariables* outer_variables = dynamic_cast<const VectorFactorVariables*>(outer.factor_variables.get());
    if ((outer_variables == NULL) || (this->index == NULL))
      return false;
    // this factor's output in the outer particle (matched by its points variable)
    const SMCOutput* mine = NULL;
    for (size_t i = 0; (i < outer_variables->number_of_outputs()) && (mine == NULL); ++i)
      if (const SMCOutput* output = dynamic_cast<const SMCOutput*>(outer_variables->get_output(i)))
        if (const ImportanceSampler* sampler = dynamic_cast<const ImportanceSampler*>(output->get_likelihood_estimator()))
          if (sampler->has_points_variable() && (sampler->get_points_variable() == this->points_variable))
            mine = output;
    if ((mine == NULL) || (mine->number_of_smc_iterations() == 0))
      return false;
    const Particles &points = mine->back();
    const arma::mat* P = outer.parameters.find_vector(this->points_variable);
    if (points.is_flat() || (P == NULL) || (points.size() != P->n_rows))
      return false;
    values.set_size(points.size());
    for (size_t n = 0; n < points.size(); ++n)
    {
      const Particle &point = points[n]->back();
      const VectorFactorVariables* inner = dynamic_cast<const VectorFactorVariables*>(point.factor_variables.get());
      if (inner == NULL)
        return false;
      // (the cached point must be row n of the particle's points: e.g. not
      // for particles just drawn, whose factor was evaluated by its own draws)
      const arma::mat* cached = point.parameters.find_vector(this->points_target);
      if ((cached == NULL) || (cached->n_elem != P->n_cols) || !arma::approx_equal(arma::vectorise(*cached), arma::vectorise(P->row(n)), "absdiff", 0.0))
        return false;
      double value = 0.0;
      for (auto i = this->index->begin(); i != this->index->end(); ++i)
      {
        const LikelihoodEstimatorOutput* output = inner->get_output(*i);
        if (output == NULL)
          continue;
        // an annealed factor: its inner value is log l at power 1 (unless its
        // power is a constant, or it may skip its evaluation at power 0)
        if (const AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(output))
        {
          const AnnealedLikelihoodEstimator* estimator = dynamic_cast<const AnnealedLikelihoodEstimator*>(annealed->get_likelihood_estimator());
          if ((estimator == NULL) || estimator->skips_at_zero() || (annealed->get_inner_output() == NULL))
            return false;
          value += estimator->uses_constant_power() ? output->log_likelihood : annealed->get_inner_output()->log_likelihood;
        }
        else
          value += output->log_likelihood;
      }
      values[n] = value;
    }
    return true;
  }

  void ImportanceSampler::point_gradients(const Parameters &x, std::vector<arma::mat> &gradients)
  {
    const arma::mat* P = x.find_vector(this->points_variable);
    if (P == NULL)
      Rcpp::stop("integrate " + this->points_target + " with is(…, as = " + this->points_variable + "): no " + this->points_variable + " in the parameters.");
    const arma::uword n = P->n_rows;
    gradients.assign(n, arma::mat());
    for (arma::uword i = 0; i < n; ++i)
    {
      Parameters at = x;
      at.overwrite_variable(this->points_target, arma::mat(P->row(i).t()));
      at.merge_with_fixed(this->sequencer.schedule_parameters);
      Particle point(at, this->factors.get(), NULL, NULL);
      const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(point.factor_variables.get());
      if (factor_variables == NULL)
        Rcpp::stop("integrate … with is(…, as = …): the gradient is not available for this model.");
      gradients[i] = factor_variables->direct_get_gradients_of_log_at(this->index.get(), std::vector<std::string>{this->points_target}, point.parameters)[0];
    }
  }

  // (C452) the values the points' weights use, log l(theta_n) at x's power
  // (as evaluate_smcadaptive_part_given_smcfixed_likelihoods gives them),
  // from this factor's output own instead of evaluating them again: each
  // point's factors' values, an annealed factor's from its inner value (log l
  // at power 1, which does not depend on the target) times the power at x.
  // False (and nothing used) unless own holds exactly x's points, each
  // evaluated.
  bool ImportanceSampler::output_point_values(const SMCOutput &own, const Parameters &x, arma::colvec &values, double* common_power) const
  {
    if (common_power != NULL)
      *common_power = arma::datum::nan;
    if ((this->index == NULL) || (own.number_of_smc_iterations() == 0))
      return false;
    const Particles &points = own.back();
    const arma::mat* P = x.find_vector(this->points_variable);
    if (points.is_flat() || (P == NULL) || (points.size() != P->n_rows))
      return false;
    Parameters at = x;
    at.merge_with_fixed(this->sequencer.schedule_parameters);
    values.set_size(points.size());
    double common = arma::datum::nan;
    bool scalable = true;
    for (size_t n = 0; n < points.size(); ++n)
    {
      const Particle &point = points[n]->back();
      const VectorFactorVariables* inner = dynamic_cast<const VectorFactorVariables*>(point.factor_variables.get());
      if (inner == NULL)
        return false;
      const arma::mat* cached = point.parameters.find_vector(this->points_target);
      if ((cached == NULL) || (cached->n_elem != P->n_cols) || !arma::approx_equal(arma::vectorise(*cached), arma::vectorise(P->row(n)), "absdiff", 0.0))
        return false;
      double value = 0.0;
      for (auto i = this->index->begin(); i != this->index->end(); ++i)
      {
        const LikelihoodEstimatorOutput* output = inner->get_output(*i);
        if (output == NULL)
          return false;
        if (const AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(output))
        {
          const AnnealedLikelihoodEstimator* estimator = dynamic_cast<const AnnealedLikelihoodEstimator*>(annealed->get_likelihood_estimator());
          if ((estimator == NULL) || estimator->skips_at_zero() || (annealed->get_inner_output() == NULL))
            return false;
          const double power = estimator->power_at(at);
          if (power != 0.0)
            value += power*annealed->get_inner_output()->log_likelihood;
          if (estimator->uses_constant_power() || (!std::isnan(common) && (power != common)))
            scalable = false;
          common = power;
        }
        else
        {
          value += output->log_likelihood;
          scalable = false;
        }
      }
      values[n] = value;
    }
    if ((common_power != NULL) && scalable)
      *common_power = common;
    // (a point of zero likelihood has log l = -inf, as when evaluated)
    return !values.has_nan();
  }

  arma::mat ImportanceSampler::gradient_of_log_estimate(const Parameters &x, const std::string &variable, SMCOutput* own)
  {
    const arma::mat* P = x.find_vector(this->points_variable);
    if (P == NULL)
      Rcpp::stop("integrate " + this->points_target + " with is(…, as = " + this->points_variable + "): no " + this->points_variable + " in the parameters.");
    const arma::uword n = P->n_rows;
    arma::colvec values(n);
    std::vector<arma::mat> gradients(n);
    const std::string differentiated = (variable == this->points_variable) ? this->points_target : variable;
    if (differentiated == this->points_target)
    {
      double power = arma::datum::nan;
      if ((own != NULL) && this->output_point_values(*own, x, values, &power))
      {
        // (C453) the gradients at power p are p times those at power 1: from
        // the cache if it is of these points, else taken and cached
        const bool scalable = !std::isnan(power) && (power != 0.0);
        if (scalable && (own->cached_point_gradients.size() == n) && (own->cached_gradient_points.n_rows == P->n_rows) &&
            (own->cached_gradient_points.n_cols == P->n_cols) && arma::approx_equal(own->cached_gradient_points, *P, "absdiff", 0.0))
        {
          for (arma::uword i = 0; i < n; ++i)
            gradients[i] = power*own->cached_point_gradients[i];
        }
        else
        {
          this->point_gradients(x, gradients);
          if (scalable)
          {
            own->cached_gradient_points = *P;
            own->cached_point_gradients.resize(n);
            for (arma::uword i = 0; i < n; ++i)
              own->cached_point_gradients[i] = gradients[i]/power;
          }
        }
      }
      else
        this->point_values_and_gradients(x, values, gradients);
    }
    else
      for (arma::uword i = 0; i < n; ++i)
      {
        Parameters at = x;
        at.overwrite_variable(this->points_target, arma::mat(P->row(i).t()));
        at.merge_with_fixed(this->sequencer.schedule_parameters);
        Particle point(at, this->factors.get(), NULL, NULL);
        point.evaluate_smcfixed_part_of_likelihoods(this->index.get());
        values[i] = point.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
        const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(point.factor_variables.get());
        if (factor_variables == NULL)
          Rcpp::stop("integrate … with is(…, as = …): the gradient is not available for this model.");
        gradients[i] = factor_variables->direct_get_gradients_of_log_at(this->index.get(), std::vector<std::string>{differentiated}, point.parameters)[0];
      }
    arma::colvec w = arma::exp(values - log_sum_exp(values));
    if (variable == this->points_variable)
    {
      arma::mat gradient(n, P->n_cols, arma::fill::zeros);
      for (arma::uword i = 0; i < n; ++i)
        if (w[i] > 0.0)
          gradient.row(i) = w[i]*arma::vectorise(gradients[i]).t();
      return gradient;
    }
    arma::mat gradient;
    for (arma::uword i = 0; i < n; ++i)
    {
      if (gradient.n_elem == 0)
        gradient.zeros(arma::size(gradients[i]));
      if (w[i] > 0.0)
        gradient += w[i]*gradients[i];
    }
    return gradient;
  }

  void ImportanceSampler::simulate_smc(SMCOutput *current_state,
                                       const Parameters &conditioned_on_parameters)
  {
    if (!this->points_variable.empty())
    {
      this->simulate_from_points(current_state, conditioned_on_parameters);
      return;
    }
    if (this->random_numbers != 0)
    {
      this->simulate_from_rqmc(current_state, conditioned_on_parameters);
      return;
    }
    if (this->can_run_flat_conditioned())
    {
      this->simulate_in_chunks(current_state, &conditioned_on_parameters, true);
    }
    else
    {
      if (this->parallel)
        this->parallel_refused = true;
      this->simulate_proposal(current_state, conditioned_on_parameters);
    }
  }

  void ImportanceSampler::evaluate_smc(SMCOutput *current_state,
                                       const Parameters &conditioned_on_parameters)
  {

    this->evaluate_smcfixed_part_smc(current_state, conditioned_on_parameters);
    this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state, conditioned_on_parameters);
  }

  void ImportanceSampler::evaluate_smcfixed_part_smc(SMCOutput *current_state,
                                                     const Parameters &conditioned_on_parameters)
  {
    // a flat generation's smcfixed parts were evaluated when it was simulated
    if (current_state->back().is_flat())
      return;

    this->the_worker->smcfixed_weight(this->index.get(),
                                      current_state->back());
  }

  void ImportanceSampler::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *current_state,
                                                                       const Parameters &conditioned_on_parameters)
  {
    if (this->follows_caller_target)
    {
      this->weight_at_caller_target(current_state, conditioned_on_parameters);
      return;
    }
    if (!this->sequencer_limit_is_fixed)
    {
      // The target (e.g. the ABC tolerance) is set by the caller, through
      // conditioned_on_parameters. An importance sampler has a single target,
      // so it is reweighted directly at that value: no bisection, and no state
      // carried over from previous calls (this object is shared by every
      // particle of the calling algorithm).
      this->set_target_from_parameters(conditioned_on_parameters);
      this->set_abc_scale(&current_state->back());
      this->weight_for_adapting_sequence(this->index.get(),
                                         current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    }
    else
    {
      this->sequencer.reset();
      this->set_abc_scale(&current_state->back());
      this->sequencer.find_next_target_bisection(current_state, this->index.get());
    }

    current_state->log_likelihood = current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters;

    current_state->set_time_and_reset_start();

    // When the target is set by the caller (e.g. an ABC tolerance chosen by an
    // outer SMC), the simulations are kept: the caller reweights them at
    // new targets. terminate() would discard every stored particle set when
    // no output is stored.
    if (this->sequencer_limit_is_fixed)
    {
      current_state->terminate();
      current_state->estimate_complete = true; // (C2)
    }
  }

  void ImportanceSampler::subsample_simulate_smc(SMCOutput *current_state)
  {
    this->simulate_proposal(current_state);
  }

  void ImportanceSampler::subsample_simulate_smc(SMCOutput *current_state,
                                                 const Parameters &conditioned_on_parameters)
  {
    this->simulate_proposal(current_state, conditioned_on_parameters);
  }

  void ImportanceSampler::subsample_evaluate_smc(SMCOutput *current_state)
  {

    this->subsample_evaluate_smcfixed_part_smc(current_state);
    this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
  }

  void ImportanceSampler::subsample_evaluate_smc(SMCOutput *current_state,
                                                 const Parameters &conditioned_on_parameters)
  {

    this->subsample_evaluate_smcfixed_part_smc(current_state, conditioned_on_parameters);
    this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state, conditioned_on_parameters);
  }

  void ImportanceSampler::subsample_evaluate_smcfixed_part_smc(SMCOutput *current_state)
  {

    this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                                current_state->back());
  }

  void ImportanceSampler::subsample_evaluate_smcfixed_part_smc(SMCOutput *current_state,
                                                               const Parameters &conditioned_on_parameters)
  {

    this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                                current_state->back());
  }

  void ImportanceSampler::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *current_state)
  {
    // set sequencer to have values from conditioned_on_parameters

    this->set_abc_scale(&current_state->back());

    this->sequencer.subsample_find_next_target_bisection(current_state, this->index.get());

    // A subsample run returns subsample_log_likelihood (see LikelihoodEstimatorOutput::subsample_evaluate).
    current_state->subsample_log_likelihood = current_state->calculate_latest_log_normalising_constant_ratio();

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters;

    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();

    current_state->terminate();
    current_state->estimate_complete = true; // (C2)
  }

  void ImportanceSampler::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput *current_state,
                                                                                 const Parameters &conditioned_on_parameters)
  {
    if (!this->sequencer_limit_is_fixed)
    {
      // As in evaluate_smcadaptive_part_given_smcfixed_smc: single target set
      // by the caller.
      this->set_target_from_parameters(conditioned_on_parameters);
      this->set_abc_scale(&current_state->back());
      this->the_worker->subsample_smcadaptive_given_smcfixed_weight(this->index.get(),
                                                                    current_state->back());
      current_state->back().update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    }
    else
    {
      this->sequencer.reset();
      this->set_abc_scale(&current_state->back());
      this->sequencer.subsample_find_next_target_bisection(current_state, this->index.get());
    }

    // A subsample run returns subsample_log_likelihood (see LikelihoodEstimatorOutput::subsample_evaluate).
    current_state->subsample_log_likelihood = current_state->calculate_latest_log_normalising_constant_ratio();

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters;

    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();

    // When the target is set by the caller (e.g. an ABC tolerance chosen by an
    // outer SMC), the simulations are kept: the caller reweights them at
    // new targets. terminate() would discard every stored particle set when
    // no output is stored.
    if (this->sequencer_limit_is_fixed)
    {
      current_state->terminate();
      current_state->estimate_complete = true; // (C2)
    }
  }

  MoveOutput *ImportanceSampler::subsample_move(RandomNumberGenerator &rng,
                                                const Particle &particle) const
  {
    return new SinglePointMoveOutput(std::move(particle));
  }

  void ImportanceSampler::subsample_weight_for_adapting_sequence(const Index *index,
                                                                 Particles &current_particles)
  {
    this->the_worker->subsample_smcadaptive_given_smcfixed_weight(index,
                                                                  current_particles);
  }

  // Comment for later...
  // IS: simulate
  // SMC w MCMC: t=1 simulate, t>1 loop resample-move, then weight, until stopping point reached with resample-move being the final step
  // PF/SMC: t=1 simulate, t>1 resample, sim prop, then weight, until stopping point reached with sim prop being final step
  // void ImportanceSampler::smc_simulate(SMCOutput* current_state)
  //{
  // this->output->add_proposed_particles(particles);

}
