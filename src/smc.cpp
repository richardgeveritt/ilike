#include <algorithm>
#include "hooks.h"
#include "vector_index.h"
#include "annealed_likelihood_estimator_output.h"
#include "density_likelihood_estimator_output.h"
#include "coupled_draws.h"
#include "vector_factors.h"
#include <cstdlib>
#include "latent_candidates.h"
#include "smc.h"
#include "vector_factor_variables.h"
#include "parameter_particle_simulator.h"
#include "independent_proposal_kernel.h"
#include "estimate_replay.h"
#include "likelihood_estimator_output.h"
#include "particle_filter.h"
#include "importance_sampler.h"
#include "kalman_filter.h"
#include "kalman_filter_output.h"
#include "ensemble_kalman_filter.h"
#include "ensemble_kalman_output.h"
#include "annealed_likelihood_estimator.h"
#include "progress_reporter.h"
#include <mutex>
#include "chunk_parallel.h"
#include "factors_drawing_from_group.h"
#include "particle_tuning.h"

#include "utils.h"
#include "smc_worker.h"
#include "sequential_smc_worker.h"
#include "smc_output.h"
#include "smc_criterion.h"
#include "ess_smc_criterion.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "particle_simulator.h"
#include "smc_termination.h"
#include "ess_smc_criterion.h"
#include "factor_variables.h"
#include "ancestor_hand_over.h"
#include "transform.h"
#include "factors.h"
#include "jump_factors.h"

namespace ilike
{
SMC::SMC()
:LikelihoodEstimator()
{
  this->particle_simulator.reset();
  this->setup_default_ancestor_variables();
  this->initialised = false;
  this->the_worker.reset();
  this->resampling_criterion.reset();
}

SMC::SMC(RandomNumberGenerator* rng_in,
         size_t* seed_in,
         Data* data_in,
         const Parameters &algorithm_parameters_in,
         size_t number_of_particles_in,
         size_t lag_in,
         size_t lag_proposed_in,
         const std::vector<const ProposalKernel*> proposals_in,
         double resampling_desired_ess_in,
         bool proposal_is_evaluated_in,
         //EvaluateLogDistributionPtr evaluate_log_proposal_in,
         bool smcfixed_flag_in,
         bool sequencer_limit_is_fixed_in,
         bool transform_proposed_particles,
         const std::string &results_name_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, algorithm_parameters_in, smcfixed_flag_in)
{
  this->number_of_particles = number_of_particles_in;
  this->lag = lag_in;
  this->lag_proposed = lag_proposed_in;
  this->sequencer_limit_is_fixed = sequencer_limit_is_fixed_in;
  this->proposal_is_evaluated = proposal_is_evaluated_in;
  this->resampling_criterion.reset(new ESSSMCCriterion(resampling_desired_ess_in));
  this->proposed_particles_inputted = false;
  this->particle_simulator.reset();
  this->setup_default_ancestor_variables();
  this->results_name = results_name_in;
  
  this->initialised = false;
  // Set up worker?
  
  this->proposals_to_find_gradient_for = proposals_in;
  if (transform_proposed_particles)
    this->proposals_to_transform_for = proposals_in;
  else
    this->proposals_to_transform_for = std::vector<const ProposalKernel*>();
  
  this->the_worker.reset();
}

SMC::SMC(RandomNumberGenerator* rng_in,
         size_t* seed_in,
         Data* data_in,
         const Parameters &algorithm_parameters_in,
         size_t number_of_particles_in,
         size_t lag_in,
         size_t lag_proposed_in,
         const std::vector<const ProposalKernel*> proposals_in,
         SMCCriterion* adaptive_resampling_method_in,
         bool proposal_is_evaluated_in,
         //EvaluateLogDistributionPtr evaluate_log_proposal_in,
         bool smcfixed_flag_in,
         bool sequencer_limit_is_fixed_in,
         bool transform_proposed_particles,
         const std::string &results_name_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, algorithm_parameters_in, smcfixed_flag_in)
{
  this->number_of_particles = number_of_particles_in;
  this->lag = lag_in;
  this->lag_proposed = lag_proposed_in;
  this->sequencer_limit_is_fixed = sequencer_limit_is_fixed_in;
  this->proposal_is_evaluated = proposal_is_evaluated_in;
  this->resampling_criterion.reset(adaptive_resampling_method_in);
  this->proposed_particles_inputted = false;
  this->particle_simulator.reset();
  this->setup_default_ancestor_variables();
  this->results_name = results_name_in;
  
  this->initialised = false;
  // Set up worker?
  
  this->proposals_to_find_gradient_for = proposals_in;
  if (transform_proposed_particles)
    this->proposals_to_transform_for = proposals_in;
  else
    this->proposals_to_transform_for = std::vector<const ProposalKernel*>();
  
  this->the_worker.reset();
}

SMC::SMC(const SMC &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

// (defined here, not in smc.h, where MoveOutput is only declared: deleting
// through an incomplete type would not run its virtual destructor)
MoveOutput* SMC::move_reusing(RandomNumberGenerator &rng,
                              const Particle &particle,
                              MoveOutput* spare) const
{
  delete spare;
  return this->move(rng, particle);
}

// (C2840, C3190; AL-1) Most runs of a sampler inside an MCMC move (a particle
// filter in PMMH or SMC^2, rare-event ABC's inner SMC) are dropped whole, and
// the next proposal's run made the same objects again from nothing. A dropped
// run's objects are kept here instead: its latest generation for a new run's
// first generation (dropped_points: a particle filter's, whose later steps
// are made in its circulating free_points) or, when this sampler keeps
// dropped chains, for a new run's second generation, whose moves have no
// generation of their own to give up (dropped_chains), and then the
// generation before it for the first generation. At most one generation in
// each store, for this sampler object: only the thread running it calls these
// (each group of chains in parallel has its own copy of the factors). What is
// not kept stays in the output, to be freed with it.
void SMC::keep_dropped_generations(std::vector<std::unique_ptr<MoveOutput>> &latest,
                                   std::vector<std::unique_ptr<MoveOutput>> *previous)
{
  std::vector<std::unique_ptr<MoveOutput>>* given[2] = {&latest, previous};
  for (std::vector<std::unique_ptr<MoveOutput>>* objects : given)
  {
    if ((objects == NULL) || objects->empty())
      continue;
    if (this->keeps_dropped_chains() && this->dropped_chains.empty())
      this->dropped_chains.swap(*objects);
    else if (this->dropped_points.empty())
      this->dropped_points.swap(*objects);
  }
}

void SMC::offer_first_generation_spares(Particles &generation)
{
  if (!this->dropped_points.empty() && generation.spare.empty())
    generation.spare.swap(this->dropped_points);
}

void SMC::offer_second_generation_spares(Particles &generation)
{
  if (!this->dropped_chains.empty() && generation.spare.empty())
    generation.spare.swap(this->dropped_chains);
}

SMC::~SMC()
{
  // (C367) appends still held (e.g. a run stopped by an interrupt before its
  // output was closed): written, not lost
  try
  {
    this->flush_h5_buffer();
  }
  catch (...)
  {
  }
  
  this->the_worker.reset();
  
  this->resampling_criterion.reset();
  
  this->particle_simulator.reset();

}

void SMC::operator=(const SMC &another)
{
  if(this == &another)
    return;
  
  this->the_worker.reset();
  
  this->resampling_criterion.reset();
  
  this->particle_simulator.reset();

  this->make_copy(another);
}

void SMC::make_copy(const SMC &another)
{
  // (C3190) made with this object's factors: a copy starts with none
  this->dropped_points.clear();
  this->dropped_chains.clear();
  this->factors_separated = false;
  this->write_factor_output = another.write_factor_output;
  this->stored_variables = another.stored_variables;
  this->crank_nicolson_sd = another.crank_nicolson_sd;
  this->random_numbers = another.random_numbers;
  this->outputs_written = another.outputs_written;
  this->compact_stored_output = another.compact_stored_output;
  this->written_while_following = another.written_while_following;
  this->chunk_size = another.chunk_size;
  this->force_rich_generations = another.force_rich_generations;
  this->parallel = another.parallel;
  this->per_point_streams = another.per_point_streams;
  this->initial_points = another.initial_points;
  this->number_of_threads = another.number_of_threads;
  this->waste_free_chains = another.waste_free_chains;
  this->waste_free_chunk_size = another.waste_free_chunk_size;

  if (another.the_worker!=NULL)
    this->the_worker.reset(another.the_worker->duplicate());
  else
    this->the_worker.reset();
  
  if (another.resampling_criterion!=NULL)
    this->resampling_criterion.reset(another.resampling_criterion->duplicate());
  else
    this->resampling_criterion.reset();
  
  if (another.particle_simulator!=NULL)
    this->particle_simulator.reset(another.particle_simulator->duplicate());
  else
    this->particle_simulator.reset();
  // (C2, bug found 2026-11-30) the copied proposal read the original's
  // parameters (the constructors point it at algorithm_parameters): a copy
  // outliving the original (a conditional sampler's integrated factor) read
  // freed memory
  if (ParameterParticleSimulator* simulator = dynamic_cast<ParameterParticleSimulator*>(this->particle_simulator.get()))
    simulator->repoint_proposal_parameters(&another.algorithm_parameters, &this->algorithm_parameters);
  // (C363) the copied factors drew from another's own generator and counter
  // when another had separated them (pointers into another, which may be
  // gone): the copy's run generator until its setup separates them again
  if (another.factors_separated && (this->factors != NULL))
    this->factors->redirect_random_numbers(this->rng, this->seed);

  this->sequencer = another.sequencer;
  // B29: the copy's worker and sequencer work for the copy, and its schedule
  // variables are its own (Sequencer's copy shares the matrices, and the
  // sequencer writes into them in place)
  if (this->the_worker!=NULL)
    this->the_worker->set_smc(this);
  this->sequencer.set_worker(this->the_worker.get());
  this->sequencer.schedule_parameters = another.sequencer.schedule_parameters.deep_copy();
  
  this->sequencer_limit_is_fixed = another.sequencer_limit_is_fixed;
  this->number_of_particles = another.number_of_particles;
  this->lag = another.lag;
  this->reference = another.reference;
  this->hidden_variables = another.hidden_variables;
  this->inner_states = another.inner_states;
  this->ancestor_sampling = another.ancestor_sampling;
  this->run_conditionally_too = another.run_conditionally_too;
  this->resampling_scheme = another.resampling_scheme;
  this->resampling_scheme_given = another.resampling_scheme_given;
  this->pareto_smoothing = another.pareto_smoothing;
  this->pareto_smoothing_when = another.pareto_smoothing_when;
  this->pareto_smoothing_above = another.pareto_smoothing_above;
  this->lag_proposed = another.lag_proposed;
  this->proposal_is_evaluated = another.proposal_is_evaluated;
  this->proposed_particles_inputted = another.proposed_particles_inputted;
  this->initial_particles = another.initial_particles;
  this->initial_particles_once = another.initial_particles_once;
  this->initial_from_first_target = another.initial_from_first_target;
  this->start_leaves_out = another.start_leaves_out;
  this->vector_variables = another.vector_variables;
  this->any_variables = another.any_variables;
  this->vector_variable_sizes = another.vector_variable_sizes;
  this->default_ancestor_variables = another.default_ancestor_variables;
  this->log_probabilities_of_initial_values = another.log_probabilities_of_initial_values;
  this->initialised = another.initialised;
  this->results_name = another.results_name;
  
  this->proposals_to_transform_for = another.proposals_to_transform_for;
  this->proposals_to_find_gradient_for = another.proposals_to_find_gradient_for;
}

//Particles SMC::is_step() const
//{
// The way in which this is done is determined by what is set in model_and_algorithm.
//this->model_and_algorithm;

// One choice will use an RcppParallel worker.
//  return Particles();
//}

// Parameters SMC::single_particle_is_step() const
// {
//   //Parameters result = this->model_and_algorithm->simulate_priors->simulate();
//
//   return Parameters();
//
// }

SMCOutput* SMC::run()
{
  
  if (this->initialised==false)
  {
    this->setup();
    this->initialised = true;
  }
  
  return this->specific_run();
}

SMCOutput* SMC::run(const Parameters &given_parameters)
{
  // (CS4) without the caller's value of a variable the points hold
  Parameters storage;
  const Parameters &conditioned_on_parameters = this->visible(given_parameters, storage);
  this->setup(conditioned_on_parameters);
  return this->specific_run(conditioned_on_parameters);
}

LikelihoodEstimatorOutput* SMC::initialise()
{
  return this->initialise_smc();
}

SMCOutput* SMC::initialise_smc()
{
  if (this->initialised==false)
  {
    this->setup();
    this->initialised = true;
  }
  
  return this->specific_initialise_smc();
}

void SMC::setup()
{
  this->separate_factor_random_numbers(); // (C363)
  this->setup_variables();
}

void SMC::setup(const Parameters &parameters)
{
  this->separate_factor_random_numbers(); // (C363)
  this->setup_variables(parameters);
}

void SMC::setup_variables()
{
  Parameters dummy_parameters;
  
  if (this->proposed_particles_inputted)
  {
    dummy_parameters = this->initial_particles[0];
    refuse_sequence_names(this->sequence_names, dummy_parameters.get_nonfixed_vector_variables());
    dummy_parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  }
  else
  {
    std::vector<std::string> drawn;
    dummy_parameters = std::move(this->particle_simulator->simulate_noting(*this->rng,
                                                                           this->factors.get(),
                                                                           &this->proposals_to_transform_for,
                                                                           &this->proposals_to_find_gradient_for,
                                                                           this->sequencer.schedule_parameters,
                                                                           drawn).parameters);
    refuse_sequence_names(this->sequence_names, drawn); // (C5240)
  }
  
  // (dev/algorithms/conditional-smc.md B2) a variable a factor owns that the
  // point lacks (a latent path the chains will be given at the start) is
  // drawn here too, so that it is one of the variables stored, with its size
  if ((this->factors != NULL) && this->factors->has_missing(dummy_parameters))
    this->factors->draw_missing(*this->rng, dummy_parameters, false);
  this->vector_variables = dummy_parameters.get_nonfixed_vector_variables();
  this->any_variables = dummy_parameters.get_nonfixed_any_variables();
  
  this->vector_variable_sizes = dummy_parameters.get_variable_n_elems(this->vector_variables);
  if (!this->stored_variables.empty())
  {
    // (IF4) a chosen variable the run does not have is refused before running
    std::vector<std::string> names;
    std::vector<size_t> sizes;
    this->written_variables(names, sizes);
  }
  
  if (this->factors!=NULL)
    this->factors->setup(dummy_parameters);
  
}

// (IF4, C421) the chosen variables, each checked against the run's
void SMC::written_variables(std::vector<std::string> &names, std::vector<size_t> &sizes) const
{
  names.clear();
  sizes.clear();
  for (const std::string &chosen : this->stored_variables)
    if (std::find(this->vector_variables.begin(), this->vector_variables.end(), chosen) == this->vector_variables.end())
    {
      std::string all;
      for (const std::string &v : this->vector_variables)
        all += (all.empty() ? "" : ", ") + v;
      ilike::stop("store: " + chosen + " is not a variable of the run (its variables: " + all + ").");
    }
  for (size_t v = 0; v < this->vector_variables.size(); ++v)
    if (this->stored_variables.empty() ||
        (std::find(this->stored_variables.begin(), this->stored_variables.end(), this->vector_variables[v]) != this->stored_variables.end()))
    {
      names.push_back(this->vector_variables[v]);
      sizes.push_back(this->vector_variable_sizes[v]);
    }
}

void SMC::setup_variables(const Parameters &parameters)
{
  Parameters dummy_parameters;
  if (this->proposed_particles_inputted)
  {
    dummy_parameters = this->initial_particles[0];
    dummy_parameters.merge_with_fixed(parameters);
    dummy_parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  }
  else
  {
    dummy_parameters = std::move(this->particle_simulator->simulate(*this->rng,
                                                                    this->factors.get(),
                                                                    &this->proposals_to_transform_for,
                                                                    &this->proposals_to_find_gradient_for,
                                                                    parameters,
                                                                    this->sequencer.schedule_parameters).parameters);
  }
  // (dev/algorithms/conditional-smc.md B2) a variable a factor owns that the
  // point lacks (a latent path the chains will be given at the start) is
  // drawn here too, so that it is one of the variables stored, with its size
  if ((this->factors != NULL) && this->factors->has_missing(dummy_parameters))
    this->factors->draw_missing(*this->rng, dummy_parameters, false);
  this->vector_variables = dummy_parameters.get_nonfixed_vector_variables();
  this->any_variables = dummy_parameters.get_nonfixed_any_variables();
  
  this->vector_variable_sizes = dummy_parameters.get_variable_n_elems(this->vector_variables);
  if (!this->stored_variables.empty())
  {
    // (IF4) a chosen variable the run does not have is refused before running
    std::vector<std::string> names;
    std::vector<size_t> sizes;
    this->written_variables(names, sizes);
  }
  
  if (this->factors!=NULL)
    this->factors->setup(dummy_parameters);
}

bool SMC::simulate_smc_with_threshold(SMCOutput* simulation,
                                     const Parameters &conditioned_on_parameters,
                                     double threshold)
{
  this->simulate_smc(simulation, conditioned_on_parameters);
  return false;
}

double SMC::run_with_threshold(SMCOutput* simulation,
                               const Parameters &conditioned_on_parameters,
                               double threshold,
                               bool &below)
{
  below = this->simulate_smc_with_threshold(simulation, conditioned_on_parameters, threshold);
  if (below)
    return -arma::datum::inf;
  return simulation->evaluate(conditioned_on_parameters);
}

void SMC::simulate_generation_in_chunks(SMCOutput *current_state,
                                       const Parameters* conditioned_on_parameters,
                                       bool summarise,
                                       const Index* index,
                                       bool keep_points)
  {
    // What simulate_smc + evaluate_smcfixed_part_smc + the weighting step of
    // the bisection do (SequentialSMCWorker::specific_simulate,
    // SMCWorker::simulate, smcfixed_weight, smcadaptive_given_smcfixed_weight),
    // B points at a time. Per chunk the phases keep their order (simulate all
    // B, then the smcfixed parts, then the weights or summaries). Chunk k uses
    // its own random-number stream (chunk_streams). Three modes (dev/plan.md
    // 2.6a G4, 2.6b G5):
    //  - independent: no factor uses random numbers or keeps run state; every
    //    chunk (chunk 0 included) may run in parallel, sharing the factors;
    //  - copies: some factors run an inner algorithm; each group of chunks
    //    gets its own copy of the factors, drawing from its own generator, and
    //    each point's inner runs draw from a seed counter set from the point's
    //    chunk stream (and kept with the point between its simulation and its
    //    smcfixed part), so the results do not depend on the threads;
    //  - shared: anything else; sequential, in the original order (the seed
    //    bookkeeping of SMCWorker::simulate after chunk 0's simulations), so
    //    that with one chunk the results are those of the per-particle path.
    // In the first two modes the seed bookkeeping is done first (after the
    // chunk streams have been taken from the seed: it does not touch them),
    // and the first point to be kept fixes the layout of what is kept.
    SMCWorker* worker = this->the_worker.get();
    size_t N = this->number_of_particles;
    size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
    size_t K = (N + B - 1)/B;

    enum Mode { independent, copies, shared };
    Mode mode = shared;
    if ((this->factors != NULL) && this->factors->supports_parallel_chunks())
      mode = independent;
    else if ((this->factors != NULL) && this->factors->supports_parallel_copies())
      mode = copies;
    bool in_parallel = this->parallel && (mode != shared);
    if (this->parallel && !in_parallel)
      this->parallel_refused = true;

    Particles* generation = current_state->add_particles();
    generation->flat = true;
    generation->flat_size = N;
    if (!summarise)
      generation->flat_incremental_log_weights.set_size(N);

    // What is kept of each point: its variables and factor outputs only if
    // keep_points (an estimator inside a factor stores no generations; an SMC
    // keeps its first generation's points to move them).
    bool keep_factor_output = keep_points && this->write_factor_output;
    bool compact_records = false;
    size_t number_of_records = 0;
    int summary_size = -1;
    std::once_flag store_setup;
    std::once_flag summary_setup;
    std::once_flag sign_setup;
    bool signed_points = false;
    // (U9 R5) each point's sign, when its factor estimates may be negative
    // (decided once per generation, from the first point to get here: the
    // points share their factors, so other runs pay one check per generation)
    auto record_sign = [&](size_t point, const Particle &slot)
    {
      std::call_once(sign_setup, [&]()
      {
        signed_points = (slot.factor_variables != NULL) && slot.factor_variables->may_be_negative();
        if (signed_points)
          generation->flat_signs.ones(N);
      });
      if (signed_points)
        generation->flat_signs[point] = slot.factor_variables->sign();
    };

    RandomNumberGenerator first_stream(*worker->get_rng());
    first_stream.seed(worker->get_seed());
    // (MIS-1) a proposal drawing by position (a mixture's labels): its labels
    // for the generation, from the seed the per-particle path uses, so that
    // the points are the same; asked once per generation
    const bool by_position = this->particle_simulator->draws_by_position();
    if (by_position)
      this->particle_simulator->prepare_positions(worker->get_seed(), N);
    current_state->drawn_chunk_size = B; // (C2: a replay of this estimate uses the same chunks, hence the same streams)
    std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);

    auto seed_bookkeeping = [&]()
    {
      // the seed bookkeeping and resampling variables of SMCWorker::simulate
      worker->set_seed(worker->get_seed() + N);
      this->rng->seed(worker->get_seed());
      generation->simulate_resampling_variables(*this->rng);
      worker->set_seed(worker->get_seed() + N);
    };

    // What a group of chunks works with: the factors (the main ones, or the
    // group's copy), its particle objects, and in copies mode the generator
    // and seed counter its copy draws from.
    struct Workspace
    {
      std::unique_ptr<Factors> own_factors;
      const Factors* factors = NULL;
      RandomNumberGenerator rng;
      size_t seed = 0;
      std::vector<size_t> point_seeds;
      std::vector<Particle> slots;
      std::vector<double> records;
    };
    auto make_workspace = [&](Workspace &w)
    {
      if (mode == copies)
      {
        w.own_factors.reset(this->factors->duplicate());
        w.own_factors->redirect_random_numbers(&w.rng, &w.seed);
        w.factors = w.own_factors.get();
        w.point_seeds.assign(B, 0);
      }
      else
      {
        w.factors = this->factors.get();
      }
      w.slots.resize(B);
    };

    // One chunk: simulate, evaluate and keep points [first, first + n).
    auto run_chunk = [&](size_t k, Workspace &w)
    {
      size_t first = k*B;
      size_t n = std::min(B, N - first);
      RandomNumberGenerator local_rng(streams[k]);
      std::vector<Particle> &slots = w.slots;

      for (size_t j = 0; j < n; ++j)
      {
        if (mode == copies)
        {
          w.seed = size_t(local_rng());
          w.rng.seed(w.seed); // (C270: as in SMCMCMCMove::move_rich_in_chunks)
        }
        if (by_position && (conditioned_on_parameters == NULL))
          this->particle_simulator->simulate_into_at(first + j, local_rng,
                                                     slots[j],
                                                     w.factors,
                                                     &this->proposals_to_transform_for,
                                                     &this->proposals_to_find_gradient_for,
                                                     this->sequencer.schedule_parameters);
        else if (by_position)
          this->particle_simulator->simulate_into_at(first + j, local_rng,
                                                     slots[j],
                                                     w.factors,
                                                     &this->proposals_to_transform_for,
                                                     &this->proposals_to_find_gradient_for,
                                                     *conditioned_on_parameters,
                                                     this->sequencer.schedule_parameters);
        else if (conditioned_on_parameters == NULL)
          this->particle_simulator->simulate_into(local_rng,
                                                  slots[j],
                                                  w.factors,
                                                  &this->proposals_to_transform_for,
                                                  &this->proposals_to_find_gradient_for,
                                                  this->sequencer.schedule_parameters);
        else
          this->particle_simulator->simulate_into(local_rng,
                                                  slots[j],
                                                  w.factors,
                                                  &this->proposals_to_transform_for,
                                                  &this->proposals_to_find_gradient_for,
                                                  *conditioned_on_parameters,
                                                  this->sequencer.schedule_parameters);
        if (this->proposal_is_evaluated == true)
          slots[j].previous_target_evaluated = this->particle_simulator->evaluate(slots[j]);
        // (B2) a variable a factor owns that the draw did not give (a latent
        // path): drawn by that factor from the chunk's stream, only if missing
        if (w.factors->has_missing(slots[j].parameters))
        {
          Factors* drawing = w.own_factors ? w.own_factors.get() : this->factors.get(); // (the factors w.factors points to)
          // (C2900) the draw's density joins the proposal's
          slots[j].previous_target_evaluated += drawing->draw_missing(local_rng, slots[j].parameters, this->weights_first_generation());
          LatentCandidates::remake_stores(slots[j]);
        }
        if (mode == copies)
          w.point_seeds[j] = w.seed;
      }

      if ((mode == shared) && (k == 0))
        seed_bookkeeping();

      for (size_t j = 0; j < n; ++j)
      {
        if (mode == copies)
          w.seed = w.point_seeds[j];
        slots[j].evaluate_smcfixed_part_of_likelihoods(index);
      }

      if (summarise)
      {
        for (size_t j = 0; j < n; ++j)
        {
          const FactorVariables* factor_variables = slots[j].factor_variables.get();
          int size = (factor_variables == NULL) ? -1 : factor_variables->adaptive_summary_size(index);
          std::call_once(summary_setup, [&]()
          {
            if (size < 0)
              ilike::stop("SMC::simulate_generation_in_chunks: a factor has no adaptive summary.");
            summary_size = size;
            generation->adaptive_summaries.set_size(size_t(summary_size), N);
            generation->adaptive_previous_targets.set_size(N);
            generation->flat_summary_evaluator.reset(factor_variables->duplicate());
            generation->flat_summary_evaluator->set_particle(NULL);
            if ((mode == copies) && !generation->flat_summary_evaluator->repoint_to(this->factors.get()))
              ilike::stop("SMC::simulate_generation_in_chunks: the factors could not be repointed.");
            generation->adaptive_summary_evaluator = generation->flat_summary_evaluator.get();
            generation->adaptive_summary_index = index;
            generation->adaptive_summary_state = 1;
          });
          if (size != summary_size)
            ilike::stop("SMC::simulate_generation_in_chunks: the points' adaptive summaries differ in size.");
          if (summary_size > 0)
            factor_variables->adaptive_summary(index, generation->adaptive_summaries.colptr(first + j));
          generation->adaptive_previous_targets[first + j] = slots[j].previous_target_evaluated;
          record_sign(first + j, slots[j]);
        }
      }
      else
      {
        for (size_t j = 0; j < n; ++j)
        {
          double a = slots[j].evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
          double b = slots[j].previous_target_evaluated;
          generation->flat_incremental_log_weights[first + j] = (a == -arma::datum::inf) ? -arma::datum::inf : a - b;
          record_sign(first + j, slots[j]);
        }
      }

      if (!keep_points)
        return;
      for (size_t j = 0; j < n; ++j)
      {
        Particle &slot = slots[j];
        size_t point = first + j;
        std::call_once(store_setup, [&]()
        {
          if (keep_factor_output && (slot.factor_variables != NULL))
          {
            compact_records = slot.factor_variables->has_compact_values();
            if (compact_records)
            {
              number_of_records = slot.factor_variables->number_of_compact_values();
              generation->flat_points.set_number_of_extra_columns(number_of_records);
              generation->flat_record_writer.reset(slot.factor_variables->duplicate());
              generation->flat_record_writer->set_particle(NULL);
              // summarised points have not been weighted yet: their records
              // are recomputed once the target has been chosen
              generation->flat_records_from_summaries = summarise;
              if ((mode == copies) && !generation->flat_record_writer->repoint_to(this->factors.get()))
                ilike::stop("SMC::simulate_generation_in_chunks: the factors could not be repointed.");
            }
            else
            {
              generation->flat_factor_variables.clear();
              generation->flat_factor_variables.resize(N);
            }
          }
          generation->flat_points.prepare(slot.parameters, N);
        });
        if (compact_records)
        {
          w.records.resize(number_of_records);
          slot.factor_variables->compact_values(w.records.data());
          generation->flat_points.set_point(point, slot.parameters, w.records.data());
        }
        else
        {
          generation->flat_points.set_point(point, slot.parameters);
          if (keep_factor_output && (slot.factor_variables != NULL))
          {
            // keep this point's factor outputs whole (repointed to the main
            // factors, which outlive the group's copy); the slot gets new ones
            slot.factor_variables->set_particle(NULL);
            if ((mode == copies) && !slot.factor_variables->repoint_to(this->factors.get()))
              ilike::stop("SMC::simulate_generation_in_chunks: the factors could not be repointed.");
            generation->flat_factor_variables[point] = std::move(slot.factor_variables);
          }
        }
      }
    };

    // (dev/plan.md 3.21) a stop check after each chunk, when they run one
    // after another
    this->chunk_stopped = false;
    auto stop_after = [&](size_t k) -> bool
    {
      if (!this->chunk_stop || in_parallel || this->chunk_stopped)
        return this->chunk_stopped;
      if (this->chunk_stop(*generation, std::min(N, (k + 1)*B)))
        this->chunk_stopped = true;
      return this->chunk_stopped;
    };

    if (mode == shared)
    {
      Workspace w;
      make_workspace(w);
      for (size_t k = 0; k < K; ++k)
      {
        run_chunk(k, w);
        if (stop_after(k))
          break;
        if (this->progress_counts_points)
          ProgressReporter::instance().update(double(std::min(N, (k + 1)*B)));
        check_interrupt();
      }
    }
    else
    {
      seed_bookkeeping();
      std::function<void(size_t)> after_wave;
      if (this->progress_counts_points)
        after_wave = [&](size_t chunks_done) { ProgressReporter::instance().update(double(std::min(N, chunks_done*B))); };
      run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                       [&](size_t group, size_t first_chunk, size_t end_chunk)
                       {
                         Workspace w;
                         make_workspace(w);
                         for (size_t k = first_chunk; k < end_chunk; ++k)
                         {
                           if (this->chunk_stopped)
                             break;
                           run_chunk(k, w);
                           stop_after(k);
                         }
                         // the slots' factor variables belong to the group's
                         // copy of the factors: delete them first
                         w.slots.clear();
                       },
                       after_wave);
    }

    if (this->chunk_stopped)
      return; // (stopped early: the generation is incomplete and is not used)
    generation->initialise_weights();
  }

void SMC::weight_from_summaries_if_possible(const Index* index,
                                            Particles &current_particles)
{
  // (a conditional run's rich generation has slot 0 replaced by the reference
  // after the move, so its summaries are stale; (CS2b-3) a flat one, made by
  // waste-free chains with the reference chain in place, has its own)
  if (this->force_rich_generations || (!this->reference.empty() && !current_particles.is_flat()) ||
      (dynamic_cast<SequentialSMCWorker*>(this->the_worker.get()) == NULL) ||
      !current_particles.prepare_adaptive_summaries(index))
  {
    this->the_worker->smcadaptive_given_smcfixed_weight(index, current_particles);
    return;
  }
  // as SequentialSMCWorker::smcadaptive_given_smcfixed_weight
  size_t n = current_particles.size();
  arma::colvec weights(n);
  const FactorVariables* evaluator = current_particles.adaptive_summary_evaluator;
  const Parameters &schedule_parameters = this->sequencer.schedule_parameters;
  std::vector<double> targets(n);
  // in parallel when asked: each particle's value depends only on its own
  // summary (no random numbers, nothing shared is written), so the values
  // are the same in any order
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > n)) ? n : this->chunk_size;
  size_t K = (B == 0) ? 0 : (n + B - 1)/B;
  size_t stride = current_particles.adaptive_summaries.n_rows;
  const double* summaries = current_particles.adaptive_summaries.memptr();
  // (dev/efficiency.md W5, route F) a factor kept through the points is
  // evaluated at each point's variables (a flat generation's: its chains'
  // final states, or its simulated points), in parallel only if the factors
  // may be evaluated by several threads at once
  const SampleStore* points = NULL;
  bool in_parallel = this->parallel;
  if (evaluator->summaries_need_points(index))
  {
    points = (current_particles.flat_final_points.size() > 0) ? &current_particles.flat_final_points
                                                              : &current_particles.flat_points;
    if (this->parallel && !this->factors->supports_parallel_chunks())
    {
      in_parallel = false;
      this->parallel_refused = true;
    }
  }
  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     size_t first = first_chunk*B;
                     size_t last = std::min(n, end_chunk*B);
                     if (last > first)
                       evaluator->smcadaptive_from_summaries(index,
                                                             summaries + first*stride,
                                                             stride,
                                                             last - first,
                                                             schedule_parameters,
                                                             targets.data() + first,
                                                             points,
                                                             first);
                   });
  for (size_t i = 0; i < n; ++i)
  {
    double a = targets[i];
    double b = current_particles.adaptive_previous_targets[i];
    if (a==-arma::datum::inf)
      weights[i] = -arma::datum::inf;
    else
      weights[i] = a - b;
  }
  this->the_worker->set_unnormalised_log_incremental_weights(weights);
  current_particles.adaptive_summaries_used = true;
  current_particles.last_trial_schedule = schedule_parameters.deep_copy();
}

// Write the values of `values` into the matrices of `target` (in place: the
// particles share the sequencer's schedule-variable matrices).
static void assign_schedule_values(Parameters &target, const Parameters &values)
{
  std::vector<std::string> names = values.get_vector_variables();
  for (auto i = names.begin(); i != names.end(); ++i)
    target[*i] = values[*i];
}

void SMC::finish_weighting_from_summaries(const Index* index,
                                          Particles &current_particles)
{
  if (!current_particles.adaptive_summaries_used)
    return;
  // a flat generation has no cached values to bring up to date; it keeps
  // last_trial_schedule, at which its next moves restore its factor values;
  // records taken before its target was chosen are recomputed as the values
  // the last weighting would have left (factors restored from the summaries)
  if (current_particles.is_flat())
  {
    if (current_particles.flat_records_from_summaries &&
        (current_particles.flat_record_writer != NULL) &&
        (current_particles.adaptive_summary_state == 1))
    {
      FactorVariables* writer = current_particles.flat_record_writer.get();
      std::vector<double> records(writer->number_of_compact_values());
      // (W5, route F) a factor kept through the points is evaluated at the
      // point's variables with that schedule
      const bool by_points = writer->summaries_need_points(index);
      const SampleStore &points = (current_particles.flat_final_points.size() > 0) ? current_particles.flat_final_points
                                                                                 : current_particles.flat_points;
      Parameters point_parameters;
      if (by_points)
        point_parameters.merge_with_fixed(current_particles.last_trial_schedule);
      for (size_t i = 0; i < current_particles.size(); ++i)
      {
        if (by_points)
          points.assign_into(i, point_parameters);
        if (!writer->restore_from_summary(index,
                                          NULL,
                                          current_particles.adaptive_summaries.colptr(i),
                                          current_particles.last_trial_schedule,
                                          by_points ? &point_parameters : NULL))
          ilike::stop("SMC::finish_weighting_from_summaries: the factor records could not be recomputed.");
        writer->compact_values(records.data());
        current_particles.flat_points.set_extras(i, records.data());
      }
    }
    return;
  }
  current_particles.adaptive_summaries_used = false;
  Parameters chosen = this->sequencer.schedule_parameters.deep_copy();
  assign_schedule_values(this->sequencer.schedule_parameters, current_particles.last_trial_schedule);
  this->the_worker->smcadaptive_given_smcfixed_weight(index, current_particles);
  current_particles.update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
  assign_schedule_values(this->sequencer.schedule_parameters, chosen);
}

// (dev/plan.md 3.22 U4) particles to start the next run from
void SMC::set_initial_particles(const std::vector<Parameters> &points, bool from_first_target)
{
  if (points.size() != this->number_of_particles)
    ilike::stop("SMC: " + std::to_string(points.size()) + " starting particles were given for " +
               std::to_string(this->number_of_particles) + " particles.");
  this->initial_particles = points;
  this->log_probabilities_of_initial_values = arma::colvec(points.size(), arma::fill::zeros);
  this->proposed_particles_inputted = true;
  this->initial_particles_once = true;
  this->initial_from_first_target = from_first_target;
}

// (every factor is evaluated, since later steps use the values; the ones left
// out only stay out of the sum)
double SMC::evaluate_start(Particle &particle, const Index* index) const
{
  const double whole = particle.evaluate_likelihoods(index);
  if (this->start_leaves_out.empty())
    return whole;
  std::vector<size_t> kept;
  for (auto i = index->begin(); i != index->end(); ++i)
    if (std::find(this->start_leaves_out.begin(), this->start_leaves_out.end(), size_t(*i)) == this->start_leaves_out.end())
      kept.push_back(size_t(*i));
  if (kept.empty())
    return 0.0;
  VectorIndex start(kept);
  return particle.get_cached_likelihoods(&start);
}

// (generalised-bayes.md GB-16) the factors are told when the final
// generation is written (store_output = TRUE writes its simulations then)
void SMC::set_factors_writing_final_generation(bool final_in)
{
  if (this->factors)
    this->factors->set_writing_final_generation(final_in);
}

// (smc2.md CF, continue_SMC) the stored filters of factor f; a particle
// or ensemble Kalman filter whose stored runs had more particles (SMC^2's
// exchange step) is given that number now, before the particles' filters are made
void SMC::set_initial_filters(size_t factor, const StoredFilters &stored)
{
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  LikelihoodEstimator* estimator = (vector_factors != NULL) ? vector_factors->get_likelihood_estimator(factor) : NULL;
  if (AnnealedLikelihoodEstimator* annealed = dynamic_cast<AnnealedLikelihoodEstimator*>(estimator))
    estimator = annealed->get_inner_estimator();
  if (ParticleFilter* filter = dynamic_cast<ParticleFilter*>(estimator))
  {
    if ((stored.log_likelihoods.n_elem == 0) || (stored.log_weights.n_elem % stored.log_likelihoods.n_elem != 0))
      ilike::stop("continue_SMC: the stored filter of factor " + std::to_string(factor + 1) + " does not have the same number of particles for each point.");
    const size_t N = stored.log_weights.n_elem/stored.log_likelihoods.n_elem;
    if (N != filter->get_number_of_inner_particles())
    {
      if (!filter->has_exchange())
        ilike::stop("continue_SMC: the stored filter of factor " + std::to_string(factor + 1) + " has " + std::to_string(N) +
                   " particles, and the filter now has " + std::to_string(filter->get_number_of_inner_particles()) + ".");
      filter->set_number_of_particles(N);
    }
  }
  else if (EnsembleKalmanFilter* filter = dynamic_cast<EnsembleKalmanFilter*>(estimator))
  {
    // (C2340) likewise its number of members
    if ((stored.log_likelihoods.n_elem == 0) || (stored.points.n_cols % stored.log_likelihoods.n_elem != 0))
      ilike::stop("continue_SMC: the stored ensembles of factor " + std::to_string(factor + 1) + " do not have the same number of members for each point.");
    const size_t M = stored.points.n_cols/stored.log_likelihoods.n_elem;
    if (M != filter->get_number_of_inner_particles())
    {
      if (!filter->has_exchange())
        ilike::stop("continue_SMC: the stored ensembles of factor " + std::to_string(factor + 1) + " have " + std::to_string(M) +
                   " members, and the filter now has " + std::to_string(filter->get_number_of_inner_particles()) + ".");
      filter->set_number_of_inner_particles(M);
    }
  }
  else if (dynamic_cast<KalmanFilter*>(estimator) == NULL)
    ilike::stop("continue_SMC: factor " + std::to_string(factor + 1) + " is not a particle, Kalman or ensemble Kalman filter.");
  this->initial_filters[factor] = stored;
}

// after particles given by set_initial_particles are set up: with
// from_first_target, each one's value at the first target (the schedule's
// first point) is its previous target, so the first incremental weight is
// the ratio of the next target to the first. They are used once.
void SMC::separate_factor_random_numbers()
{
  this->factors_separated = false;
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  if ((vector_factors == NULL) || (this->rng == NULL) || (this->seed == NULL))
    return;
  bool estimated = false;
  for (size_t f = 0; (f < vector_factors->number_of_likelihood_estimators()) && !estimated; ++f)
  {
    const LikelihoodEstimator* estimator = vector_factors->get_likelihood_estimator(f);
    estimated = (estimator != NULL) && estimator->is_estimate();
  }
  if (!estimated)
    return;
  // (a counter far from the run's: splitmix64 of the run's current value)
  size_t z = *this->seed + size_t(0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30))*size_t(0xBF58476D1CE4E5B9ULL);
  z = (z ^ (z >> 27))*size_t(0x94D049BB133111EBULL);
  this->separate_factor_seed = z ^ (z >> 31);
  this->separate_factor_rng = *this->rng;
  this->separate_factor_rng.seed(this->separate_factor_seed);
  this->factors->redirect_random_numbers(&this->separate_factor_rng, &this->separate_factor_seed);
  this->factors_separated = true;
}

RandomNumberGenerator* SMC::factor_rng_pointer()
{
  return this->factors_separated ? &this->separate_factor_rng : this->rng;
}

size_t* SMC::factor_seed_pointer()
{
  return this->factors_separated ? &this->separate_factor_seed : this->seed;
}

void SMC::give_jump_templates(const Particle* other, const std::string &who)
{
  ilike::set_jump_templates(this->factors.get(), other, who);
}

void SMC::finish_initial_particles(Particles &particles)
{
  if (!this->initial_particles_once)
    return;
  // (C368) redraw mode for the estimates reading a path's variables
  if (!this->redraw_factors.empty())
    for (size_t i = 0; i < particles.size(); ++i)
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[i]->back().factor_variables.get());
      if (variables == NULL)
        ilike::stop("annealed(…): the path's particles need the model's factors as a list.");
      variables->set_redraw(this->redraw_factors, this->redraw_variables, "annealed(…, bridges = K)");
    }
  // (C4) the first point's estimates: the source's (the chain's), drawn
  // again here from their seeds, before anything weighs the point
  if ((this->initial_estimates_source != NULL) && !this->initial_estimated_factors.empty())
  {
    if (particles.is_flat() || (particles.size() == 0))
      ilike::stop("A run with estimates carried into its first point needs its particles kept individually.");
    // (C368) at the schedule's first point, where the point is (the sequencer
    // is already at the next; an estimate reading a path's moved variables
    // draws there)
    double next = this->sequencer.last_value();
    this->sequencer.set_last_value(this->sequencer.first_point());
    try
    {
      for (size_t f : this->initial_estimated_factors)
        replay_factor(particles[0]->back(), *this->initial_estimates_source, f, "annealed");
    }
    catch (...)
    {
      this->sequencer.set_last_value(next);
      throw;
    }
    this->sequencer.set_last_value(next);
  }
  // (RL2) a continuation's prequential terms of the old rows: the stored run's
  for (const auto &item : this->initial_terms)
  {
    if (item.second.n_rows != particles.size())
      ilike::stop("continue_SMC: the stored terms have " + std::to_string(item.second.n_rows) + " rows for " +
                 std::to_string(particles.size()) + " particles.");
    for (size_t i = 0; i < particles.size(); ++i)
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[i]->back().factor_variables.get());
      LikelihoodEstimatorOutput* output = (variables != NULL) ? variables->get_output(item.first) : NULL;
      if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(output))
        output = annealed->get_inner_output();
      DensityLikelihoodEstimatorOutput* density = dynamic_cast<DensityLikelihoodEstimatorOutput*>(output);
      // (generalised-bayes.md GB4-R) with the stored draw seed: the old rows
      // with a stored term kept (their forecasts not drawn; their part of the
      // gradient the stored one, when kept), the others drawn again from it.
      // (A factor kept with seeds drew nothing at the restart; a particle whose
      // record has no seed draws its forecasts now, as the restart did before.)
      auto seeds = this->initial_row_seeds.find(item.first);
      const bool seeded = (seeds != this->initial_row_seeds.end());
      if ((density != NULL) && seeded && ((seeds->second.n_rows != particles.size()) || (seeds->second.n_cols != 2) ||
                                          !seeds->second.row(i).is_finite()))
        density->simulate(particles[i]->back().parameters.merge(this->sequencer.schedule_parameters));
      else if ((density != NULL) && seeded)
      {
        auto gradients = this->initial_row_gradients.find(item.first);
        const arma::rowvec gradient = ((gradients != this->initial_row_gradients.end()) && (gradients->second.n_rows == particles.size()))
                                      ? arma::rowvec(gradients->second.row(i)) : arma::rowvec();
        density->restore_row_seed((uint64_t(seeds->second(i, 0)) << 32) | uint64_t(seeds->second(i, 1)), item.second.row(i),
                                  gradient, particles[i]->back().parameters, item.first + 1);
      }
      if ((density == NULL) || !density->set_stored_terms(item.second.row(i)))
        ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a prequential scoring rule, so it has no stored terms.");
    }
  }
  this->initial_terms.clear();
  this->initial_row_seeds.clear();
  this->initial_row_gradients.clear();
  // (smc2.md CF) a continuation's filters at the stored run's end
  for (const auto &item : this->initial_filters)
  {
    const StoredFilters &stored = item.second;
    for (size_t i = 0; i < particles.size(); ++i)
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[i]->back().factor_variables.get());
      LikelihoodEstimatorOutput* output = (variables != NULL) ? variables->get_output(item.first) : NULL;
      if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(output))
        output = annealed->get_inner_output();
      if (SMCOutput* run = dynamic_cast<SMCOutput*>(output))
      {
        ParticleFilter* filter = dynamic_cast<ParticleFilter*>(run->get_likelihood_estimator());
        if (filter == NULL)
          ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a particle filter.");
        if (stored.log_likelihoods.n_elem != particles.size())
          ilike::stop("continue_SMC: the stored filters of factor " + std::to_string(item.first + 1) + " are for " +
                     std::to_string(stored.log_likelihoods.n_elem) + " particles, not " + std::to_string(particles.size()) + ".");
        const size_t N = stored.log_weights.n_elem/particles.size();
        filter->restore_following(run, particles[i]->back().parameters, stored.points.cols(i*N, (i + 1)*N - 1),
                                  stored.log_weights.subvec(i*N, (i + 1)*N - 1), stored.log_likelihoods(i), stored.committed);
      }
      else if (KalmanFilterOutput* kalman = dynamic_cast<KalmanFilterOutput*>(output))
      {
        KalmanFilter* filter = dynamic_cast<KalmanFilter*>(kalman->get_likelihood_estimator());
        if (filter == NULL)
          ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a Kalman filter.");
        // (with the stored states, one column each: the mean then the
        // covariance; without them, the filter is run again through the
        // committed observations)
        if (stored.points.n_cols == 0)
          filter->restore_following(kalman, stored.committed);
        else
        {
          const size_t d = filter->state_size();
          if ((stored.points.n_cols != particles.size()) || (stored.points.n_rows != d + d*d) ||
              (stored.committed_log_likelihoods.n_elem != particles.size()))
            ilike::stop("continue_SMC: the stored Kalman filters of factor " + std::to_string(item.first + 1) +
                       " are not one state of the filter's size for each of the " + std::to_string(particles.size()) + " particles.");
          arma::colvec column = stored.points.col(i);
          filter->restore_following(kalman, stored.committed, column.subvec(0, d - 1),
                                    arma::reshape(column.subvec(d, d + d*d - 1), d, d), stored.committed_log_likelihoods(i));
        }
      }
      else if (EnsembleKalmanOutput* ensemble = dynamic_cast<EnsembleKalmanOutput*>(output))
      {
        EnsembleKalmanFilter* filter = dynamic_cast<EnsembleKalmanFilter*>(ensemble->get_likelihood_estimator());
        if (filter == NULL)
          ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not an ensemble Kalman filter.");
        if ((stored.log_likelihoods.n_elem != particles.size()) || (stored.committed_log_likelihoods.n_elem != particles.size()) ||
            (stored.points.n_cols % particles.size() != 0))
          ilike::stop("continue_SMC: the stored ensembles of factor " + std::to_string(item.first + 1) + " are not one for each of the " +
                     std::to_string(particles.size()) + " particles.");
        const size_t M = stored.points.n_cols/particles.size();
        filter->restore_following(ensemble, particles[i]->back().parameters, stored.points.cols(i*M, (i + 1)*M - 1),
                                  stored.log_likelihoods(i), stored.committed_log_likelihoods(i), stored.committed);
      }
      else
        ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a filter that follows the data sequence.");
    }
  }
  const bool restored_filters = !this->initial_filters.empty();
  this->initial_filters.clear();
  // (generalised-bayes.md GB-16) a continuation's simulation-based factors:
  // each particle's estimate made again from the stored run's simulations
  std::map<size_t, StoredSimulations> restored_simulations;
  restored_simulations.swap(this->initial_simulations);
  // (GB-19 S3b4) per exchanged factor, each particle's value at the old rows
  // from its stored simulations
  std::map<size_t, arma::colvec> exchanged_values;
  for (const auto &item : restored_simulations)
  {
    const StoredSimulations &stored = item.second;
    // (generalised-bayes.md GB-16b) a factor that kept no simulations: the
    // stored estimates are the exchange's references, and nothing is put back
    if (stored.exchange && (stored.reference.n_elem > 0))
    {
      if (stored.reference.n_elem != particles.size())
        ilike::stop("continue_SMC: the stored estimates of factor " + std::to_string(item.first + 1) + " are " +
                   std::to_string(stored.reference.n_elem) + ", for " + std::to_string(particles.size()) + " particles.");
      exchanged_values[item.first] = stored.reference;
      continue;
    }
    if ((stored.simulations.n_rows != particles.size()) ||
        (stored.rows == 0) || (stored.simulations.n_cols % stored.rows != 0) ||
        ((stored.noise.n_elem > 0) && ((stored.noise.n_rows != particles.size()) || (stored.noise.n_cols % stored.rows != 0))))
      ilike::stop("continue_SMC: the stored simulations of factor " + std::to_string(item.first + 1) + " are not one set for each of the " +
                 std::to_string(particles.size()) + " particles.");
    const arma::uword columns = stored.simulations.n_cols/stored.rows;
    const arma::uword noise_columns = (stored.noise.n_elem > 0) ? stored.noise.n_cols/stored.rows : 0;
    for (size_t i = 0; i < particles.size(); ++i)
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[i]->back().factor_variables.get());
      LikelihoodEstimatorOutput* output = (variables != NULL) ? variables->get_output(item.first) : NULL;
      if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(output))
        output = annealed->get_inner_output();
      // (one simulation after another in the row: columns values each)
      const arma::mat simulations = arma::reshape(stored.simulations.row(i), columns, stored.rows).t();
      DensityLikelihoodEstimatorOutput* density = dynamic_cast<DensityLikelihoodEstimatorOutput*>(output);
      SMCOutput* run = dynamic_cast<SMCOutput*>(output);
      ImportanceSampler* abc = (run != NULL) ? dynamic_cast<ImportanceSampler*>(run->get_likelihood_estimator()) : NULL;
      if (stored.exchange)
      {
        if (density == NULL)
          ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a scoring rule with covariates.");
        if (i == 0)
          exchanged_values[item.first] = arma::colvec(particles.size());
        exchanged_values[item.first](i) = density->value_at_old_rows(simulations);
      }
      else if (density != NULL)
      {
        const arma::mat noise = (noise_columns > 0) ? arma::mat(arma::reshape(stored.noise.row(i), noise_columns, stored.rows).t()) : arma::mat();
        density->restore_simulations(simulations, noise, stored.variable_sizes, particles[i]->back().parameters);
      }
      else if ((abc != NULL) && abc->writes_flat_records())
        abc->restore_simulations(run, simulations, particles[i]->back().parameters);
      else
        ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " is not a simulation-based likelihood whose simulations can be put back.");
    }
  }
  if (this->initial_from_first_target)
  {
    const Index* index = this->get_weighting_index();
    if (index == NULL)
      ilike::stop("SMC: starting particles from the first target need a weighting index.");
    // (at the schedule's first point: the sequencer is already at the next)
    double next = this->sequencer.last_value();
    this->sequencer.set_last_value(this->sequencer.first_point());
    for (size_t i = 0; i < particles.size(); ++i)
      particles[i]->back().previous_target_evaluated = this->evaluate_start(particles[i]->back(), index);
    // (generalised-bayes.md GB-19 S3b4, the SMC^2 exchange step) a scoring
    // rule with covariates has drawn new simulations s' of all the rows; the
    // stored s, of the old rows, is distributed as the stored run's last
    // target says given theta, so weighting by exp(V(theta, s') - V(theta, s))
    // at that target (the old rows) makes (theta, s') distributed as it says
    // too. The weight goes into the first step's: the particle's previous
    // target is taken as its value with s, so the step's incremental weight
    // is the usual one times the exchange's
    for (const auto &item : exchanged_values)
      for (size_t i = 0; i < particles.size(); ++i)
      {
        VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[i]->back().factor_variables.get());
        LikelihoodEstimatorOutput* output = (variables != NULL) ? variables->get_output(item.first) : NULL;
        if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(output))
          output = annealed->get_inner_output();
        if (output == NULL)
          ilike::stop("continue_SMC: factor " + std::to_string(item.first + 1) + " has no output to weigh.");
        particles[i]->back().previous_target_evaluated -= output->log_likelihood - item.second(i);
      }
    // (smc2.md CF; found by the mixed-sequence tests, 2026-12-19) a filter
    // commits an observation at the start of the step after the one that
    // weighted it (advance_inner_states). A stored run that ended on its
    // last observation (its schedule's last two points not both at it) kept
    // that observation weighted only, and the continuation's first step,
    // from this restored generation, has no such start: commit it here, at
    // the first point, as the stored run's next step would have (nothing
    // to do for a filter already committed there)
    if (restored_filters)
      for (size_t i = 0; i < particles.size(); ++i)
        if (particles[i]->back().factor_variables != NULL)
          particles[i]->back().factor_variables->advance_at_caller_target();
    // (GB-16) an MMD's observation term is that of all the data, so the
    // restored values at the old rows differ from the stored run's by one
    // constant: kept, for continue_SMC to move the stored evidence by it
    for (const auto &item : restored_simulations)
      if ((particles.size() > 0) && !item.second.exchange)
      {
        VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(particles[0]->back().factor_variables.get());
        LikelihoodEstimatorOutput* output = variables->get_output(item.first);
        if (AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<AnnealedLikelihoodEstimatorOutput*>(output))
          output = annealed->get_inner_output();
        DensityLikelihoodEstimatorOutput* density = dynamic_cast<DensityLikelihoodEstimatorOutput*>(output);
        this->restored_shifts[item.first] = (density != NULL) ? density->restored_value_shift() : 0.0;
      }
    this->sequencer.set_last_value(next);
  }
  else if (!exchanged_values.empty())
    ilike::stop("continue_SMC: new simulations at the restart need the run to start from the stored run's last target.");
  this->initial_particles.clear();
  this->proposed_particles_inputted = false;
  this->initial_particles_once = false;
  this->initial_from_first_target = false;
}

// (dev/algorithms/conditional-smc.md B2) the first generation's particles
// lacking a variable that a factor owns (a latent path, or u kept by an inner
// sampler) get it drawn by that factor, before anything is evaluated. The
// draws take a block of seeds of their own, and only when some particle lacks
// a variable, so other runs' random numbers are unchanged.
void SMC::complete_first_generation(Particles &generation)
{
  if ((this->factors == NULL) || generation.is_flat() || (generation.size() == 0))
    return;
  // (L1) which fields the starting values give (drawn ones are replaced)
  std::vector<std::vector<bool>> given;
  if (!this->field_starts.empty())
  {
    given.assign(generation.size(), std::vector<bool>(this->field_starts.size(), false));
    if (this->run_started_from_given)
      for (size_t i = 0; i < generation.size(); ++i)
        for (size_t f = 0; f < this->field_starts.size(); ++f)
          given[i][f] = generation[i]->back().parameters.find_vector(this->field_starts[f].variable) != NULL;
  }
  bool any = false;
  for (size_t i = 0; (i < generation.size()) && !any; ++i)
    any = this->factors->has_missing(generation[i]->back().parameters);
  if (!any)
  {
    this->start_fields(generation, given);
    return;
  }
  this->rng->seed(*this->seed);
  *this->seed = *this->seed + this->number_of_particles;
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    if (!this->factors->has_missing(particle.parameters))
      continue;
    // (C2900) the draw's density joins the proposal's, in runs that weight
    particle.previous_target_evaluated += this->factors->draw_missing(*this->rng, particle.parameters, this->weights_first_generation());
    LatentCandidates::remake_stores(particle);
  }
  this->start_fields(generation, given);
}

// (L1) each latent field not given, from its simulator at the particle's
// parameters: an exact draw (falling back to sweeps if it cannot be made,
// e.g. coupling from the past at a large beta), or sweeps from the field drawn
// from the base measure. From a stream of its own seed, as draw_missing.
// (DA3) the pair would be drawn independently there, losing the common seeds
// that the delayed acceptance's stages rely on
void SMC::refuse_seed_partners(const std::vector<size_t> &factors, const std::string &what) const
{
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(this->factors.get());
  if ((vector_factors == NULL) || !vector_factors->has_seed_partners())
    return;
  for (size_t f : factors)
    if ((f < vector_factors->number_of_likelihood_estimators()) &&
        (vector_factors->get_likelihood_estimator(f) != NULL) &&
        (vector_factors->get_likelihood_estimator(f)->seed_partner >= 0))
      ilike::stop("factor " + std::to_string(f + 1) + " shares its random numbers with another (sbi(…, seeds = …)), "
                 "which is not available with " + what + ".");
}

void SMC::start_fields(Particles &generation, const std::vector<std::vector<bool>> &given)
{
  if (this->field_starts.empty() || (generation.size() == 0))
    return;
  this->rng->seed(*this->seed);
  *this->seed = *this->seed + this->number_of_particles;
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    bool changed = false;
    for (size_t f = 0; f < this->field_starts.size(); ++f)
    {
      const FieldStart &start = this->field_starts[f];
      if (given[i][f] || (particle.parameters.find_vector(start.variable) == NULL))
        continue;
      bool drawn = false;
      if (start.exact != NULL)
      {
        try
        {
          Parameters draw = start.exact(*this->rng, particle.parameters, *this->current_data);
          arma::mat field = draw[start.variable];
          if (!field.has_nan())
          {
            particle.parameters[start.variable] = field;
            drawn = true;
          }
        }
        catch (std::exception &)
        {
        }
      }
      if (!drawn && (start.sweep != NULL))
      {
        for (size_t k = 0; k < std::max(start.sweeps, size_t(1)); ++k)
          start.sweep(*this->rng, particle.parameters, *this->current_data);
        drawn = true;
      }
      changed = changed || drawn;
    }
    if (changed)
      LatentCandidates::remake_stores(particle);
  }
}

// (C365) The resampling variables of a first generation given by
// set_initial_particles. SMCWorker::simulate draws them for a simulated
// generation; given points are set up without it, so they held zeros and the
// first resampling was systematic with offset 0 (deterministic, not
// unbiased). They are drawn here from a stream of their own, seeded from the
// second term of the splitmix64 sequence at the run's current seed (the first,
// + one golden-ratio step, is C363's factor generator), without advancing the
// seed counter: runs that never read them draw exactly the numbers they did.
static void draw_given_resampling_variables(Particles &particles, const RandomNumberGenerator* rng, const size_t* seed)
{
  if ((rng == NULL) || (seed == NULL))
    return;
  size_t z = *seed + 2*size_t(0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30))*size_t(0xBF58476D1CE4E5B9ULL);
  z = (z ^ (z >> 27))*size_t(0x94D049BB133111EBULL);
  RandomNumberGenerator stream(*rng);
  stream.seed(z ^ (z >> 31));
  particles.simulate_resampling_variables(stream);
}

const IndependentProposalKernel* SMC::get_importance_proposal() const
{
  const ParameterParticleSimulator* simulator = dynamic_cast<const ParameterParticleSimulator*>(this->particle_simulator.get());
  return (simulator != NULL) ? simulator->get_proposal() : NULL;
}

std::vector<std::string> SMC::variables_drawn_by_proposal(const Parameters &conditioned_on_parameters) const
{
  const IndependentProposalKernel* proposal = this->proposed_particles_inputted ? NULL : this->get_importance_proposal();
  if (proposal == NULL)
    return std::vector<std::string>();
  RandomNumberGenerator probe;
  probe.seed(1);
  // (a proposal that reads the sequence is given its values, as in the run)
  if (proposal->reads_sequence())
    return proposal->independent_simulate(probe, conditioned_on_parameters.merge(this->sequencer.schedule_parameters)).get_vector_variables();
  return proposal->independent_simulate(probe, conditioned_on_parameters).get_vector_variables();
}

void SMC::replace_importance_proposal(const IndependentProposalKernel* proposal_in)
{
  ParameterParticleSimulator* simulator = dynamic_cast<ParameterParticleSimulator*>(this->particle_simulator.get());
  if (simulator == NULL)
    ilike::stop("this algorithm does not draw its first generation from an importance proposal (internal error).");
  simulator->replace_proposal(proposal_in);
}

// (C2760) The first generation, for a run of its own (NULL) and one given
// values. initial_points, and factors restored from a stored run, are a run of
// its own's.
void SMC::simulate_first_generation(SMCOutput* current_state, const Parameters* conditioned_on_parameters)
{
  const bool standalone = (conditioned_on_parameters == NULL);
  // Simulate from proposal.
  Particles* next_particles = current_state->add_particles();
  this->run_started_from_given = this->proposed_particles_inputted;
  this->run_started_from_first_target = false;
  
  if (standalone && !this->proposed_particles_inputted && (this->initial_points > 0) && (this->initial_points < this->number_of_particles))
  {
    // (DA4) A points, their factors evaluated (complete estimates, so the
    // copies' evaluations draw nothing more), each copied N/A times, then
    // the generation's resampling uniforms drawn for all N
    const size_t N = this->number_of_particles;
    const size_t A = this->initial_points;
    this->number_of_particles = A;
    this->the_worker->simulate(next_particles);
    this->number_of_particles = N;
    const Index* weighting_index = this->get_weighting_index();
    if (weighting_index == NULL)
      ilike::stop("initial_points: not available for this algorithm.");
    for (size_t i = 0; i < A; ++i)
    {
      Particle &particle = (*next_particles)[i]->back();
      particle.evaluate_smcfixed_part_of_likelihoods(weighting_index);
      particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(weighting_index);
    }
    for (size_t copy = 1; copy < N/A; ++copy)
      for (size_t i = 0; i < A; ++i)
        next_particles->push_back((*next_particles)[i]->back());
    next_particles->resampling_variables.set_size(N);
    draw_given_resampling_variables(*next_particles, this->rng, this->seed);
    this->complete_first_generation(*next_particles);
  }
  else if (!this->proposed_particles_inputted)
  {
    if (standalone)
      this->the_worker->simulate(next_particles);
    else
      this->the_worker->simulate(next_particles, *conditioned_on_parameters);
    this->complete_first_generation(*next_particles);
  }
  else
  {
    // (GB-16) the restored factors draw no simulations now: theirs are put
    // back from the stored run in finish_initial_particles
    std::vector<size_t> restored;
    if (standalone)
    {
      for (const auto &item : this->initial_simulations)
        if (!item.second.exchange) // (GB-19 S3b4: those draw new simulations of all the rows)
          restored.push_back(item.first);
      // (generalised-bayes.md GB4-R) and a forecast factor kept with its seeds:
      // its old rows are kept or drawn again from them in finish_initial_particles
      for (const auto &item : this->initial_row_seeds)
        restored.push_back(item.first);
    }
    if (!restored.empty() && this->factors)
      this->factors->set_skipped_simulations(restored);
    if (standalone)
      next_particles->setup(this->initial_particles,
                            this->log_probabilities_of_initial_values,
                            this->factors.get(),
                            &this->proposals_to_transform_for,
                            &this->proposals_to_find_gradient_for,
                            this->sequencer.schedule_parameters);
    else
      next_particles->setup(this->initial_particles,
                            this->log_probabilities_of_initial_values,
                            this->factors.get(),
                            &this->proposals_to_transform_for,
                            &this->proposals_to_find_gradient_for,
                            *conditioned_on_parameters,
                            this->sequencer.schedule_parameters);
    if (!restored.empty() && this->factors)
      this->factors->set_skipped_simulations(std::vector<size_t>());
    draw_given_resampling_variables(*next_particles, this->rng, this->seed);
    this->run_started_from_first_target = this->initial_from_first_target;
    this->complete_first_generation(*next_particles);
    this->finish_initial_particles(*next_particles);
  }
  
  current_state->back().initialise_weights();
}

void SMC::simulate_proposal(SMCOutput* current_state)
{
  this->simulate_first_generation(current_state, NULL);
}

LikelihoodEstimatorOutput* SMC::initialise(const Parameters &conditioned_on_parameters)
{
  return this->initialise_smc(conditioned_on_parameters);
}

SMCOutput* SMC::initialise_smc(const Parameters &given_parameters)
{
  Parameters storage;
  const Parameters &conditioned_on_parameters = this->visible(given_parameters, storage);
  if (this->initialised==false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  
  return this->specific_initialise_smc(conditioned_on_parameters);
}

void SMC::simulate_proposal(SMCOutput* current_state,
                            const Parameters &conditioned_on_parameters)
{
  this->simulate_first_generation(current_state, &conditioned_on_parameters);
}

bool SMC::wants_resampling(const Particles &generation) const
{
  if (this->sorted_resampling())
    return true;
  return (*this->resampling_criterion.get())(generation) < 0.0;
}

namespace
{
// the particles in a uniformly random order, from a stream of its own seeded
// from the run's generator
std::vector<size_t> shuffled_rows(RandomNumberGenerator &rng, size_t N)
{
  RandomNumberGenerator rows;
  rows.seed(size_t(rng()));
  std::vector<size_t> order(N);
  for (size_t i = 0; i < N; ++i)
    order[i] = i;
  for (size_t i = N; i > 1; --i)
    std::swap(order[i - 1], order[std::min(size_t(runif(rows)*double(i)), i - 1)]);
  return order;
}
}

void SMC::resample(SMCOutput* current_state)
{
  if (this->sorted_resampling())
  {
    if (this->resampling_scheme_given)
      ilike::stop(this->sorted_resampling_name() + ": its resampling is at every step, on sorted particles, so resampling_scheme cannot be chosen.");
    this->correlated_resample(current_state);
    return;
  }
  auto current_particles_iterator = current_state->end()-1;
  
  // Check criterion to see if we resample. (P7 stage 3) a decision already
  // taken on the raw weights, before smoothing that depends on it, is kept.
  const bool resample_now = (current_particles_iterator->resampling_decision >= 0)
                              ? (current_particles_iterator->resampling_decision == 1)
                              : ((*this->resampling_criterion.get())(*current_particles_iterator)<0.0);
  if (resample_now)
  {
    // Sample ancestor variables.
    current_particles_iterator->resampled_flag = true;
    if (!this->reference.empty())
      this->conditional_resample(*current_particles_iterator, current_state->number_of_smc_iterations() - 1);
    else
    {
      const ResamplingScheme scheme = this->run_conditionally_too ? this->conditional_scheme() : this->resampling_scheme;
      if (this->run_conditionally_too && (scheme == ResamplingScheme::stratified))
      {
        // (C3730) on shuffled particles, as in the conditional runs
        Particles &generation = *current_particles_iterator;
        const std::vector<size_t> order = shuffled_rows(*this->rng, generation.size());
        arma::colvec w = arma::exp(generation.normalised_log_weights - generation.normalised_log_weights.max());
        arma::colvec shuffled(order.size());
        for (size_t i = 0; i < order.size(); ++i)
          shuffled[i] = w[order[i]];
        generation.ancestor_variables = resample_ancestors(scheme, shuffled/arma::accu(shuffled), generation.resampling_variables, order.size());
        for (size_t &a : generation.ancestor_variables)
          a = order[a];
      }
      else
        current_particles_iterator->resample(scheme);
    }
  }
  else
  {
    current_particles_iterator->ancestor_variables = this->default_ancestor_variables;
  }
}

// (CS2, C366) conditional resampling: particle 0 keeps its own ancestor (the
// reference path continues), the others are drawn by the run's scheme given
// that (Chopin & Singh 2015)
ResamplingScheme SMC::conditional_scheme() const
{
  // (CS5) ancestor sampling redraws particle 0's ancestor from its conditional
  // given the others, which is weight times transition only when the others
  // were drawn independently of it: multinomial
  if (this->ancestor_sampling)
  {
    if (this->resampling_scheme_given && (this->resampling_scheme != ResamplingScheme::multinomial))
      ilike::stop("conditional_smc(…, path = ancestor_sampling): ancestor sampling needs resampling_scheme = multinomial (it redraws the "
                 "reference's ancestor given the others, which is valid only when they were drawn independently); "
                 "resampling_scheme = " + resampling_scheme_name(this->resampling_scheme) + " was given.");
    return ResamplingScheme::multinomial;
  }
  // (C3730) systematic unless given: valid with the reference in front,
  // since its law is unchanged by a rotation of the particles' order.
  // Stratified's is not, so it needs the particles shuffled (below)
  return this->resampling_scheme_given ? this->resampling_scheme : ResamplingScheme::systematic;
}

void SMC::conditional_resample(Particles &generation, size_t g)
{
  const size_t N = generation.size();
  arma::colvec w = arma::exp(generation.normalised_log_weights - generation.normalised_log_weights.max());
  // (C366) the run's scheme, conditional on particle 0 keeping ancestor 0
  // (resampling_scheme.cpp; multinomial draws exactly as before)
  const ResamplingScheme scheme = this->conditional_scheme();
  // (C3730) stratified resampling depends on the particles' order, and the
  // reference is always particle 0: without a shuffle the scheme is not the
  // unconditional one's law given the reference, and the move was biased (as
  // waste-free chains' was, C385). r_at: where the shuffle puts it
  std::vector<size_t> row_order;
  size_t r_at = 0;
  if (scheme == ResamplingScheme::stratified)
  {
    row_order = shuffled_rows(*this->rng, N);
    arma::colvec shuffled(N);
    for (size_t i = 0; i < N; ++i)
    {
      shuffled[i] = w[row_order[i]];
      if (row_order[i] == 0)
        r_at = i;
    }
    w = shuffled;
  }
  auto unshuffle = [&]() {
    if (!row_order.empty())
      for (size_t &a : generation.ancestor_variables)
        a = row_order[a]; };
  if ((this->coupled_draws != NULL) && (scheme != ResamplingScheme::multinomial))
  {
    // (unbiased MCMC, UM-20) a coupled run with a scheme that draws its
    // ancestors jointly: the scheme's uniforms from fresh streams seeded from
    // the run's generator (the same in both chains, and the run's own stream
    // used by the same amount whatever the weights), then the ancestors of
    // particles 1, ..., N - 1 put in a uniformly random order, recorded
    // (chain X) or paired with X's (chain Y)
    RandomNumberGenerator common, extra, order;
    common.seed(size_t((*this->rng)()));
    extra.seed(size_t((*this->rng)()));
    order.seed(size_t((*this->rng)()));
    if (row_order.empty())
      coupled_conditional_resample_ancestors(scheme, w / arma::accu(w), common, extra, generation.ancestor_variables);
    else
      coupled_conditional_resample_ancestors_at(scheme, w / arma::accu(w), r_at, common, extra, generation.ancestor_variables);
    unshuffle();
    this->coupled_draws->arrange("arrange " + std::to_string(g), generation.ancestor_variables, 1, order);
  }
  else
  {
    if (row_order.empty())
      conditional_resample_ancestors(scheme, w / arma::accu(w), *this->rng, generation.ancestor_variables);
    else
      conditional_resample_ancestors_at(scheme, w / arma::accu(w), r_at, *this->rng, generation.ancestor_variables);
    unshuffle();
    // (unbiased MCMC, UM-8.6) a coupled run: the ancestors of particles 1, ...,
    // N - 1 recorded (chain X) or coupled maximally with X's (chain Y)
    if (this->coupled_draws != NULL)
      this->coupled_draws->couple("resample " + std::to_string(g), w / arma::accu(w), generation.ancestor_variables, 1);
  }
  // (CS5) ancestor sampling: particle 0's ancestor drawn with probability
  // proportional to w_g^j p(x_{g+1}^ref | x_g^j) (Lindsten, Jordan & Schön
  // 2014), the reference's next state put in a copy of particle 0's variables
  if (this->ancestor_sampling && (g + 1 < this->reference.size()))
  {
    Particle next(static_cast<const Parameters&>(generation[0]->back().parameters));
    const Parameters &values = this->reference[g + 1];
    for (auto i = values.vector_begin(); i != values.vector_end(); ++i)
      next.parameters.overwrite_variable(i->first, *i->second.first);
    // (the move into generation g + 1 at its time and data, then back to g's)
    this->set_generation_context(g + 1);
    arma::rowvec log_weights(N);
    for (size_t j = 0; j < N; ++j)
      log_weights[j] = generation.normalised_log_weights[j] + this->log_backward_density(next, generation[j]->back());
    this->set_generation_context(g);
    generation.ancestor_variables[0] = LatentCandidates::draw_from(*this->rng, log_weights);
    if (this->coupled_draws != NULL)
      generation.ancestor_variables[0] = this->coupled_draws->couple_one("ancestor " + std::to_string(g),
                                                                         probabilities_of_log_weights(arma::colvec(log_weights.t())),
                                                                         generation.ancestor_variables[0]);
  }
}

// (CS2) particle 0 of the generation set to the reference's values; what it
// cached at its old values is made again (the initial proposal's density,
// which the first weights subtract; its proposals' stores). Its factors are
// evaluated when the generation is weighted.
void SMC::install_reference(Particles &generation, size_t t, bool initial)
{
  if (this->reference.empty())
    return;
  if (t >= this->reference.size())
    ilike::stop("A conditional SMC run has more generations (" + std::to_string(t + 1) + ") than its reference path (" +
               std::to_string(this->reference.size()) + ").");
  if (generation.size() == 0)
    ilike::stop("A conditional SMC run needs its particles kept individually.");
  Particle &particle = generation[0]->back();
  const Parameters &values = this->reference[t];
  for (auto i = values.vector_begin(); i != values.vector_end(); ++i)
    particle.parameters.overwrite_variable(i->first, *i->second.first);
  // (C2) the reference point's own estimates (its outputs of the estimated
  // factors, copies: the outputs belong to this run's factors)
  if (!this->reference_estimated_factors.empty())
  {
    if (t >= this->reference_estimates.size())
      ilike::stop("A conditional SMC run's reference has no estimates for generation " + std::to_string(t + 1) + ".");
    VectorFactorVariables* to = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
    const VectorFactorVariables* from = dynamic_cast<const VectorFactorVariables*>(this->reference_estimates[t].factor_variables.get());
    if ((to == NULL) || (from == NULL))
      ilike::stop("A conditional SMC run with estimated factors needs the factors as a list of outputs.");
    for (size_t f : this->reference_estimated_factors)
      to->put_back_output(f, std::unique_ptr<LikelihoodEstimatorOutput>(from->get_output(f)->duplicate()));
  }
  if (initial && !this->run_started_from_given && this->proposal_is_evaluated)
    particle.previous_target_evaluated = this->particle_simulator->evaluate(particle);
  particle.current_proposal_store.clear();
  particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
  // (CS2b-4) a first generation given to the run (a conditional sampler built
  // inside a move: the reference and draws from u's own distribution) is not
  // weighted by the proposal: as finish_initial_particles did for the given
  // points, its previous target is the first target's value (or zero)
  if (initial && this->run_started_from_given)
  {
    if (this->run_started_from_first_target)
    {
      const Index* index = this->get_weighting_index();
      double next = this->sequencer.last_value();
      this->sequencer.set_last_value(this->sequencer.first_point());
      particle.previous_target_evaluated = this->evaluate_start(particle, index);
      this->sequencer.set_last_value(next);
    }
    else
      particle.previous_target_evaluated = 0.0;
  }
  // (CS2b-2) slot 0 as a single point: a move's output (an MCMC chain) keeps
  // its stored states apart from its current point, and the stored output
  // (the compact store, the lineage of the next reference) is made from the
  // states; with the reference put only in the current point, the stored
  // run kept the point the move had made
  if (dynamic_cast<SinglePointMoveOutput*>(generation[0]) == NULL)
    generation.particles[0].reset(new SinglePointMoveOutput(Particle(particle)));
}

double SMC::draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted)
{
  std::string names;
  for (const std::string &v : this->hidden_variables)
    names += (names.empty() ? "" : ", ") + v;
  if (this->hidden_variables.size() > 1)
    names = "[" + names + "]";
  const std::string who = "a first value of " + names;
  for (const std::string &v : this->hidden_variables)
    if (parameters.find_vector(v) != NULL)
      ilike::stop(who + ": " + v + " has a value but the rest does not: give all of " + names + " in initial_values, or none.");
  std::unique_ptr<SMCOutput> run(this->run(parameters));
  run->write_to_file_flag = false;
  const size_t G = run->number_of_stored_generations();
  if (G == 0)
    ilike::stop(who + ": the run kept no generations.");
  std::vector<size_t> chosen = run->select_path(rng, false, parameters);
  const bool filter = (dynamic_cast<ParticleFilter*>(this) != NULL);
  Parameters point;
  if (!filter)
    point = run->stored_point(G - 1, chosen[G - 1]);
  for (const std::string &v : this->hidden_variables)
  {
    if (filter)
      parameters.overwrite_variable(v, run->path_matrix(chosen, v, who));
    else
    {
      const arma::mat* found = static_cast<const Parameters&>(point).find_vector(v);
      if (found == NULL)
        ilike::stop(who + ": the inner algorithm's points have no variable " + v + ".");
      parameters.overwrite_variable(v, *found);
    }
  }
  return 0.0;
}

void SMC::setup_default_ancestor_variables()
{
  // Set ancestor variables to be 1:n.
  this->default_ancestor_variables.clear();
  this->default_ancestor_variables.reserve(this->number_of_particles);
  for (size_t i=0; i<this->number_of_particles; ++i)
  {
    this->default_ancestor_variables.push_back(i);
  }
}

void SMC::specific_change_data(Data* new_data)
{
  
}

void SMC::set_outputs_written(bool written)
{
  this->outputs_written = written;
  if (this->factors != NULL)
    this->factors->set_outputs_written(written && this->write_factor_output);
}


int SMC::factor_chunk_mode() const
{
  if ((dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get()) == NULL) || (this->factors == NULL))
    return 0;
  if (this->factors->supports_parallel_chunks())
    return 1;
  if (this->factors->supports_parallel_copies())
    return 2;
  return 0;
}

void SMC::move_particles_in_chunks(Particles* next_particles,
                                   Particles* current_particles,
                                   bool copies,
                                   bool in_parallel,
                                   const std::vector<ParticleTuning>* tunings,
                                   const std::function<void(size_t, const Particle&, MoveOutput&)> &after_move,
                                   const std::function<void(size_t)> &after_wave,
                                   bool hand_over)
{
  // SequentialSMCWorker::specific_move and the seed bookkeeping of
  // SMCWorker::move, grain_size particles at a time, each chunk with its own
  // stream, each particle's MoveOutput put in its own slot.
  SMCWorker* worker = this->the_worker.get();
  size_t N = this->number_of_particles;
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  next_particles->particles.clear();
  next_particles->particles.resize(N);
  // (SMC² memory) this route makes its particles without the recycled
  // spares; freed now, not kept (each a chain's state, filter included)
  next_particles->spare.clear();

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);
  AncestorHandOver starts(*current_particles, current_particles->ancestor_variables, hand_over);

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
                         if (group_copy || hand_over || (tunings != NULL))
                         {
                           Particle start = starts.start_from(current_particles->ancestor_variables[i]);
                           if (tunings != NULL)
                             start.tuning = &(*tunings)[i];
                           if (group_copy && (start.factor_variables != NULL) && !start.factor_variables->repoint_to(factors_for_group))
                             ilike::stop("SMC::move_particles_in_chunks: the factors could not be repointed.");
                           moved = this->move_from(local_rng, std::move(start));
                           // what is kept outlives the group's copy
                           if (group_copy && !moved->repoint_to(this->factors.get()))
                             ilike::stop("SMC::move_particles_in_chunks: the factors could not be repointed.");
                         }
                         else
                         {
                           moved = this->move(local_rng, ancestor);
                         }
                         if (after_move)
                           after_move(i, ancestor, *moved);
                         if (tunings != NULL)
                           moved->back().tuning = NULL;
                         moved->back().previous_self = &ancestor;
                         next_particles->particles[i].reset(moved);
                       }
                     }
                   },
                   [&](size_t chunks_done)
                   {
                     if (after_wave)
                       after_wave(std::min(N, chunks_done*B));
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
void SMC::repoint_after_drawing_from_group(Particles* next_particles)
{
  for (auto i = next_particles->particles.begin(); i != next_particles->particles.end(); ++i)
    if ((*i != NULL) && !(*i)->repoint_to(this->factors.get()))
      ilike::stop("SMC: the factors could not be repointed after the moves.");
}
}
