#include "ensemble_kalman.h"
#include "hooks.h"
#include "ensemble_kalman_output.h"
#include "move_output.h"
#include "ensemble_kalman_worker.h"
#include "measurement_covariance_estimator.h"
#include "measurement_covariance_estimator_output.h"
#include "independent_proposal_kernel.h"
#include "ensemble_factor_variables.h"
#include "ensemble_factors.h"
#include "ensemble_shifter.h"
#include "ensemble_sequencer.h"
#include "sequencer.h"
#include "factors.h"
#include "transform.h"
#include "chunk_parallel.h"

namespace ilike
{
EnsembleKalman::EnsembleKalman()
:LikelihoodEstimator()
{
  this->proposal.reset();
  this->ensemble_factors.reset();
  this->ensemble_shifter.reset();
  this->proposed_particles_inputted = false;
  this->transform = NULL;
  
  this->initialised = false;
  this->reciprocal_schedule_scale = 0.0;
  
  this->the_worker.reset();
}

EnsembleKalman::EnsembleKalman(RandomNumberGenerator* rng_in,
                               size_t* seed_in,
                               Data* data_in,
                               size_t number_of_ensemble_members_in,
                               size_t lag_in,
                               EnsembleShifter* shifter_in,
                               std::shared_ptr<Transform> transform_in,
                               bool smcfixed_flag_in,
                               bool sequencer_limit_is_fixed_in,
                               const std::string &results_name_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->number_of_ensemble_members = number_of_ensemble_members_in;
  if (this->number_of_ensemble_members<=1)
    ilike::stop("EnsembleKalman::EnsembleKalman - number of ensemble members must be more than 1.");
  
  this->lag = lag_in;
  this->sequencer_limit_is_fixed = sequencer_limit_is_fixed_in;
  
  this->proposal.reset();
  this->ensemble_factors.reset();
  this->ensemble_shifter.reset(shifter_in);
  
  this->results_name = results_name_in;
  
  this->proposed_particles_inputted = false;
  
  this->transform = transform_in;
  
  this->initialised = false;
  this->reciprocal_schedule_scale = 0.0;
  
  this->the_worker.reset();
}

EnsembleKalman::~EnsembleKalman()
{
  
  this->proposal.reset();
  
  this->ensemble_factors.reset();
  
  this->ensemble_shifter.reset();
  
  this->the_worker.reset();
  
}

//Copy constructor for the EnsembleKalman class.
EnsembleKalman::EnsembleKalman(const EnsembleKalman &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void EnsembleKalman::operator=(const EnsembleKalman &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->proposal.reset();
  
  this->ensemble_factors.reset();
  
  this->ensemble_shifter.reset();
  
  this->the_worker.reset();

  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

void EnsembleKalman::make_copy(const EnsembleKalman &another)
{
  this->number_of_ensemble_members = another.number_of_ensemble_members;
  this->lag = another.lag;
  this->sequencer_limit_is_fixed = another.sequencer_limit_is_fixed;
  
  this->reciprocal_schedule_scale = another.reciprocal_schedule_scale;

  if (another.proposal!=NULL)
    this->proposal.reset(another.proposal->independent_proposal_kernel_duplicate());
  else
    this->proposal.reset();
  
  if (another.ensemble_factors!=NULL)
    this->ensemble_factors.reset(another.ensemble_factors->duplicate());
  else
    this->ensemble_factors.reset();
  
  if (another.ensemble_shifter!=NULL)
    this->ensemble_shifter.reset(another.ensemble_shifter->duplicate());
  else
    this->ensemble_shifter.reset();
  
  if (another.the_worker!=NULL)
    this->the_worker.reset(another.the_worker->duplicate());
  else
    this->the_worker.reset();
  this->the_worker->set_enk(this);
  
  this->transform = another.transform;
  
  this->packing_instructions = another.packing_instructions;
  this->vector_variables = another.vector_variables;
  this->any_variables = another.any_variables;
  this->vector_variable_sizes = another.vector_variable_sizes;
  this->results_name = another.results_name;
  
  this->sequencer = another.sequencer;
  
  this->proposed_particles_inputted = another.proposed_particles_inputted;
  this->initial_ensemble = another.initial_ensemble;
  
  this->initialised = another.initialised;
  this->correlated = another.correlated;
  this->refresh_members = another.refresh_members;
  this->member_seeds = NULL;
  this->crank_nicolson_sd = another.crank_nicolson_sd;
  this->cn_normals = NULL;
  this->cn_latent = NULL;
  this->random_numbers = another.random_numbers;
  this->rqmc_points = another.rqmc_points;
  this->parallel = another.parallel; // (C2070)
  this->chunk_size = another.chunk_size;
  this->number_of_threads = another.number_of_threads;
}

double EnsembleKalman::run_with_threshold(EnsembleKalmanOutput* simulation,
                                          const Parameters &conditioned_on_parameters,
                                          double threshold,
                                          bool &below)
{
  below = false;
  return simulation->evaluate(conditioned_on_parameters);
}

EnsembleKalmanOutput* EnsembleKalman::run()
{
  this->setup();
  return this->specific_run();
}

EnsembleKalmanOutput* EnsembleKalman::run(const Parameters &conditioned_on_parameters)
{
  this->setup(conditioned_on_parameters);
  return this->specific_run(conditioned_on_parameters);
}

LikelihoodEstimatorOutput* EnsembleKalman::initialise()
{
  return this->ensemble_kalman_initialise();
}

EnsembleKalmanOutput* EnsembleKalman::ensemble_kalman_initialise()
{
  if (this->initialised==false)
  {
    this->setup();
    this->initialised = true;
  }
  
  return this->specific_ensemble_kalman_initialise();
}

void EnsembleKalman::setup()
{
  this->setup_variables();
}

void EnsembleKalman::setup(const Parameters &parameters)
{
  this->setup_variables(parameters);
}

void EnsembleKalman::setup_variables()
{
  Parameters dummy_parameters;
  if (this->proposed_particles_inputted)
  {
    dummy_parameters = this->initial_ensemble[0];
  }
  else
  {
    dummy_parameters = this->proposal->independent_simulate(*this->rng);
  }
  refuse_sequence_names(this->sequence_names, dummy_parameters.get_nonfixed_vector_variables()); // (C5240)
  
  this->vector_variables = dummy_parameters.get_vector_variables();
  this->packing_instructions.set_info(dummy_parameters,this->vector_variables);
  this->any_variables = dummy_parameters.get_any_variables();
  
  this->vector_variable_sizes = dummy_parameters.get_variable_n_elems(this->vector_variables);
  
  dummy_parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  if (this->factors!=NULL)
    this->factors->setup(dummy_parameters);
  
  if (this->ensemble_factors!=NULL)
    this->ensemble_factors->setup(dummy_parameters);
}

void EnsembleKalman::setup_variables(const Parameters &parameters)
{
  Parameters dummy_parameters;
  if (this->proposed_particles_inputted)
  {
    dummy_parameters = this->initial_ensemble[0];
  }
  else
  {
    dummy_parameters = this->proposal->independent_simulate(*this->rng,
                                                            parameters);
  }
  
  this->vector_variables = dummy_parameters.get_vector_variables();
  this->packing_instructions.set_info(dummy_parameters,this->vector_variables);
  this->any_variables = dummy_parameters.get_any_variables();
  
  this->vector_variable_sizes = dummy_parameters.get_variable_n_elems(this->vector_variables);
  
  dummy_parameters.merge_with_fixed(parameters);
  dummy_parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  if (this->factors!=NULL)
    this->factors->setup(dummy_parameters);
  
  if (this->ensemble_factors!=NULL)
    this->ensemble_factors->setup(dummy_parameters);
}

void EnsembleKalman::set_packing_instructions()
{
  Parameters dummy_parameters;
  if (this->proposed_particles_inputted)
  {
    dummy_parameters = this->initial_ensemble[0];
  }
  else
  {
    dummy_parameters = this->proposal->independent_simulate(*this->rng);
  }
  
  this->vector_variables = dummy_parameters.get_vector_variables();
  this->packing_instructions.set_info(dummy_parameters,this->vector_variables);
}

LikelihoodEstimatorOutput* EnsembleKalman::initialise(const Parameters &conditioned_on_parameters)
{
  return this->ensemble_kalman_initialise(conditioned_on_parameters);
}

EnsembleKalmanOutput* EnsembleKalman::ensemble_kalman_initialise(const Parameters &conditioned_on_parameters)
{
  
  if (this->initialised==false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  return this->specific_ensemble_kalman_initialise(conditioned_on_parameters);
}

void EnsembleKalman::simulate_proposal(EnsembleKalmanOutput* current_state,
                                       const Index* index)
{
  // Simulate from proposal.
  // (dev/algorithms/kalman.md QM-4) a new run: a new randomisation of the
  // quasi-random points, from the seed counter the members' generator is
  // seeded from (set by the run's seed, and moved on by every run)
  if (this->random_numbers != 0)
    this->rqmc_points.key = uint64_t(*this->get_seed_pointer()) * 0xd1b54a32d192ed03ULL + 0x632be59bd9b4e019ULL;
  Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
  
  if (!this->proposed_particles_inputted)
  {
    
    this->the_worker->simulate(next_ensemble,
                               index);
  }
  else if (this->uses_compact_members())
  {
    this->compact_from_points(next_ensemble, NULL); // (C281)
  }
  else
  {
    next_ensemble->setup(this->initial_ensemble,
                         this->ensemble_factors.get(),
                         this->sequencer.schedule_parameters);
  }
  
  current_state->back().log_normalising_constant_ratio = 0.0;
}

void EnsembleKalman::simulate_proposal(EnsembleKalmanOutput* current_state,
                                       const Index* index,
                                       const Parameters &conditioned_on_parameters)
{
  // Simulate from proposal.
  //Ensemble* next_ensemble = current_state->add_ensemble();
  // (dev/algorithms/kalman.md QM-4) a new run: a new randomisation of the
  // quasi-random points, from the seed counter the members' generator is
  // seeded from (set by the run's seed, and moved on by every run)
  if (this->random_numbers != 0)
    this->rqmc_points.key = uint64_t(*this->get_seed_pointer()) * 0xd1b54a32d192ed03ULL + 0x632be59bd9b4e019ULL;
  Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
  if (!this->proposed_particles_inputted)
  {
    this->the_worker->simulate(next_ensemble,
                               index,
                               conditioned_on_parameters);
  }
  else if (this->uses_compact_members())
  {
    this->compact_from_points(next_ensemble, &conditioned_on_parameters); // (C281)
  }
  else
  {
    next_ensemble->setup(this->initial_ensemble,
                         this->ensemble_factors.get(),
                         conditioned_on_parameters,
                         this->sequencer.schedule_parameters);
  }
  current_state->back().log_normalising_constant_ratio = 0.0;
}

void EnsembleKalman::simulate_ensemble_member(RandomNumberGenerator &rng,
                                              Particle* new_particle,
                                              const Parameters &sequencer_parameters) const
{
  if (this->transform==NULL)
  {
    new_particle->setup(this->proposal->independent_simulate(rng),
                        this->ensemble_factors.get(),
                        sequencer_parameters);
  }
  else
  {
    new_particle->setup(this->transform->transform(this->proposal->independent_simulate(rng)),
                        this->ensemble_factors.get(),
                        sequencer_parameters);
  }

  // Outputs are created here, with memory managed by Particle hereafter.
  //return Particle(simulated_parameters, this->ensemble_factors.get());
}

void EnsembleKalman::simulate_ensemble_member(RandomNumberGenerator &rng,
                                              Particle* new_particle,
                                              const Parameters &sequencer_parameters,
                                              const Parameters &conditioned_on_parameters) const
{
  if (this->transform==NULL)
  {
    new_particle->setup(this->proposal->independent_simulate(rng,
                                                             conditioned_on_parameters),
                        this->ensemble_factors.get(),
                        conditioned_on_parameters,
                        sequencer_parameters);
  }
  else
  {
    new_particle->setup(this->transform->transform(this->proposal->independent_simulate(rng,
                                                                                        conditioned_on_parameters)),
                        this->ensemble_factors.get(),
                        conditioned_on_parameters,
                        sequencer_parameters);
  }

  // Outputs are created here, with memory managed by Particle hereafter.
  //return Particle(simulated_parameters, this->ensemble_factors.get(), conditioned_on_parameters);
}

void EnsembleKalman::find_measurement_covariances(EnsembleKalmanOutput* simulation)
{
  simulation->back().find_measurement_covariances();
}

void EnsembleKalman::set_reciprocal_schedule_scale(double reciprocal_schedule_scale_in)
{
  this->reciprocal_schedule_scale = reciprocal_schedule_scale_in;
}

void EnsembleKalman::specific_change_data(Data* new_data)
{
  
}

// (C279, C280) Compact ensembles: the members are rows (dev/plan.md,
// "members stored compactly"). Used when the method's own conditions hold
// (compact_conditions) and every measurement factor is a Gaussian data
// model computed directly (a predicted measurement h(x) and a Gaussian noise
// draw), there is no transform, no initial ensemble is given, the members
// hold only the state variables (no other variable, nothing that is not a
// matrix), and the developer switch ILIKE_RICH_ENSEMBLES is not set (C281:
// an initial ensemble may be given, as MFDS gives one) (it keeps
// member objects, to compare the two paths). The draws are the member
// objects' draws, in the same order: the transition from the move's
// generator, member by member, and each member's measurement noise from the
// estimators' generator, factor by factor.
bool EnsembleKalman::uses_compact_members() const
{
  if (this->compact_decision < 0)
  {
    bool compact = (getenv("ILIKE_RICH_ENSEMBLES") == NULL) &&
      this->compact_conditions() &&
      ((this->transform == NULL) || this->compact_allows_transform()) &&
      (this->ensemble_factors != NULL) &&
      this->ensemble_factors->supports_compact_members() &&
      this->any_variables.empty() && !this->vector_variables.empty() &&
      (this->vector_variables == this->packing_instructions.states_names);
    this->compact_decision = compact ? 1 : 0;
  }
  return this->compact_decision == 1;
}

// a member's state from its row, into a member whose other variables (the
// outer parameters, the schedule) are set already
void EnsembleKalman::compact_member_state(const Ensemble* ensemble, size_t i, Particle &member) const
{
  const arma::colvec packed = ensemble->packed_members.row(i).t();
  for (size_t j = 0; j < this->packing_instructions.states_names.size(); ++j)
    member.parameters[this->packing_instructions.states_names[j]] = this->packing_instructions.state(j, packed);
}

// a member's rows from its variables: its state (packed as pack does), and
// each measurement factor's predicted measurement and noise (as the member's
// outputs simulate them)
void EnsembleKalman::compact_member_rows(Ensemble* ensemble, size_t i, const Parameters &parameters)
{
  CompactMemberWork work = this->own_work(ensemble);
  this->compact_member_rows_with(work, i, parameters);
}

// (C2070) as compact_member_rows, through the given work's measurement
// factors and into its rows
void EnsembleKalman::compact_member_rows_with(CompactMemberWork &work, size_t i, const Parameters &parameters)
{
  size_t row = i - work.first_row;
  arma::colvec state = parameters.get_colvec(this->packing_instructions.states_names);
  arma::mat &packed = *work.packed;
  if (packed.n_cols != state.n_elem)
    packed.set_size(packed.n_rows, state.n_elem);
  packed.row(row) = state.t();
  for (size_t j = 0; j < work.measurement_states->size(); ++j)
  {
    arma::colvec measurement_state, noise;
    work.factors->compact_simulate(j, parameters, measurement_state, noise);
    arma::mat &states = (*work.measurement_states)[j];
    arma::mat &noises = (*work.noise)[j];
    if (states.n_cols != measurement_state.n_elem)
      states.set_size(states.n_rows, measurement_state.n_elem);
    if (noises.n_cols != noise.n_elem)
      noises.set_size(noises.n_rows, noise.n_elem);
    states.row(row) = measurement_state.t();
    noises.row(row) = noise.t();
  }
}

// a new compact ensemble: initial (the outer parameters given), or the next
// one for a move (they are the current ensemble's); its members' shared
// variables (the outer parameters and the schedule, as member objects merge
// them in); and the first scratch member pointed at them and at the current
// schedule (C277)
void EnsembleKalman::start_compact_ensemble(Ensemble* next_ensemble,
                                                  const Ensemble* current_ensemble,
                                                  const Parameters* conditioned_on_parameters)
{
  size_t N = this->number_of_ensemble_members;
  size_t J = this->ensemble_factors->number_of_measurement_factors();
  next_ensemble->compact = true;
  next_ensemble->members.clear();
  next_ensemble->spare.clear();
  next_ensemble->packed_members.set_size(N, 0);
  next_ensemble->compact_measurement_states.assign(J, arma::mat(N, 0));
  next_ensemble->compact_noise.assign(J, arma::mat(N, 0));
  if (current_ensemble != NULL)
  {
    next_ensemble->compact_fixed_parameters = current_ensemble->compact_fixed_parameters;
  }
  else
  {
    next_ensemble->compact_fixed_parameters = Parameters();
    if (conditioned_on_parameters != NULL)
      next_ensemble->compact_fixed_parameters.merge_with_fixed(*conditioned_on_parameters,
                                                              this->sequencer.schedule_parameters);
    else
      next_ensemble->compact_fixed_parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  }
  this->compact_current = Particle();
  this->compact_current.parameters = next_ensemble->compact_fixed_parameters;
  if (this->compact_points_at_schedule())
    this->compact_current.parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  this->compact_next = Particle();
}

// (C281) a compact ensemble from the given initial points (MFDS), as
// Ensemble::setup makes members from them: each point with the outer
// parameters (if any) and the schedule merged in, its predicted measurement
// and noise simulated, point by point
void EnsembleKalman::compact_from_points(Ensemble* next_ensemble,
                                         const Parameters* conditioned_on_parameters)
{
  this->start_compact_ensemble(next_ensemble, NULL, conditioned_on_parameters);
  size_t N = this->initial_ensemble.size();
  next_ensemble->packed_members.set_size(N, 0);
  for (size_t j = 0; j < next_ensemble->compact_measurement_states.size(); ++j)
  {
    next_ensemble->compact_measurement_states[j].set_size(N, 0);
    next_ensemble->compact_noise[j].set_size(N, 0);
  }
  next_ensemble->unnormalised_log_weights = arma::colvec(N);
  if (this->members_in_chunks() && (N == this->number_of_ensemble_members))
  {
    // (C2070) in chunks of members
    this->compact_members_in_chunks(NULL, N, this->compact_current, next_ensemble->packed_members,
                                    next_ensemble->compact_measurement_states, next_ensemble->compact_noise,
                                    [&](RandomNumberGenerator* rng, CompactMemberWork &work, size_t i)
                                    {
                                      Parameters point = this->initial_ensemble[i];
                                      if (conditioned_on_parameters != NULL)
                                        point.merge_with_fixed(*conditioned_on_parameters);
                                      point.merge_with_fixed(this->sequencer.schedule_parameters);
                                      this->compact_member_rows_with(work, i, point);
                                    });
    return;
  }
  for (size_t i = 0; i < N; ++i)
  {
    Parameters point = this->initial_ensemble[i];
    if (conditioned_on_parameters != NULL)
      point.merge_with_fixed(*conditioned_on_parameters);
    point.merge_with_fixed(this->sequencer.schedule_parameters);
    this->compact_member_rows(next_ensemble, i, point);
  }
}

// a member drawn from the proposal (as simulate_ensemble_member draws it,
// without a transform) and its rows
void EnsembleKalman::simulate_compact_member(RandomNumberGenerator &rng,
                                                   Ensemble* next_ensemble,
                                                   size_t i,
                                                   const Parameters* conditioned_on_parameters)
{
  CompactMemberWork work = this->own_work(next_ensemble);
  this->simulate_compact_member_with(rng, work, i, conditioned_on_parameters);
}

// (C2070) as simulate_compact_member, through the given work's proposal,
// scratch member, measurement factors and rows
void EnsembleKalman::simulate_compact_member_with(RandomNumberGenerator &rng,
                                                  CompactMemberWork &work,
                                                  size_t i,
                                                  const Parameters* conditioned_on_parameters)
{
  IndependentProposalKernel* draw = (work.draw != NULL) ? work.draw : this->proposal.get();
  Parameters drawn = (conditioned_on_parameters != NULL) ? draw->independent_simulate(rng, *conditioned_on_parameters)
                                                         : draw->independent_simulate(rng);
  if (this->transform != NULL)
    drawn = this->transform->transform(drawn); // (C281, MFDS: as simulate_ensemble_member)
  for (auto v = drawn.vector_begin(); v != drawn.vector_end(); ++v)
    work.current->parameters[v->first] = *v->second.first;
  this->compact_member_rows_with(work, i, work.current->parameters);
}

// (C2070) the method's own objects, writing into the ensemble's rows
EnsembleKalman::CompactMemberWork EnsembleKalman::own_work(Ensemble* ensemble)
{
  CompactMemberWork work;
  work.factors = this->ensemble_factors.get();
  work.current = &this->compact_current;
  work.next = &this->compact_next;
  work.packed = &ensemble->packed_members;
  work.measurement_states = &ensemble->compact_measurement_states;
  work.noise = &ensemble->compact_noise;
  return work;
}

void EnsembleKalman::move_compact_member(RandomNumberGenerator &rng,
                                         const Ensemble* current_ensemble,
                                         size_t i,
                                         Ensemble* next_ensemble)
{
  CompactMemberWork work = this->own_work(next_ensemble);
  this->move_compact_member_with(rng, current_ensemble, i, work);
}

bool EnsembleKalman::members_in_chunks() const
{
  return (this->chunk_size > 0) &&
    (this->number_of_ensemble_members > this->chunk_size) &&
    this->uses_compact_members() &&
    (this->member_seeds == NULL) && (this->cn_normals == NULL) && (this->random_numbers == 0);
}

// (C2070) The members' own work, chunk by chunk (dev/efficiency.md 3.1).
// Random numbers: a member's work draws from two generators, the one passed
// to it (the transition, or the initial draw), and the measurement factors'
// (each predicted measurement's noise), which is the method's generator. In
// the sequential code both run on across the members in order. Here chunk k
// takes the first stream jumped k times (chunk_streams) for the first; for
// the second, chunk 0 the method's generator itself, and chunk k > 0 the
// same stream as its first (C2090), or, where there is no first (MFDS's
// predicted members and initial points), the method's generator jumped k
// times. So chunk 0 draws exactly what the first members draw sequentially,
// and each chunk's numbers depend only on the seed and k: the results are
// the same whether the chunks run in parallel or not, but differ from the
// one-chunk run when there are several chunks.
// Objects: the measurement factors (with the filter's transition) keep
// state between calls (the parameters a draw was set up for), so each
// parallel group of chunks works on its own copy, with its own scratch
// members; the last chunk works on the method's own factors, as the last
// members do sequentially, so that they are left set up as before. Each
// chunk writes its own rows, which are put together on this thread.
void EnsembleKalman::compact_members_in_chunks(const RandomNumberGenerator* member_stream_first,
                                               size_t N,
                                               const Particle &scratch,
                                               arma::mat &packed,
                                               std::vector<arma::mat> &measurement_states,
                                               std::vector<arma::mat> &noise,
                                               const std::function<void(RandomNumberGenerator*, CompactMemberWork&, size_t)> &body)
{
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  size_t J = measurement_states.size();
  std::vector<RandomNumberGenerator> member_streams;
  if (member_stream_first != NULL)
    member_streams = chunk_streams(*member_stream_first, K);
  // (C2090) chunks k > 0 draw their noise from their member stream when
  // there is one (one jump per chunk instead of two: a long jump costs about
  // a microsecond, which showed in very cheap filters); otherwise from the
  // method's generator jumped k times
  std::vector<RandomNumberGenerator> noise_streams;
  if (member_streams.empty())
    noise_streams = chunk_streams(*this->rng, K);
  std::vector<size_t> noise_seeds(K, 0);

  bool in_parallel = this->parallel && (this->number_of_threads > 1) && (K > 1) && (ilike_parallel_depth() == 0);
  size_t groups = in_parallel ? std::min(this->number_of_threads, K) : 1;

  // each group's own objects (made here, on this thread)
  struct GroupObjects
  {
    std::unique_ptr<EnsembleFactors> factors;
    std::unique_ptr<IndependentProposalKernel> draw;
    Particle current;
    Particle next;
  };
  std::vector<GroupObjects> objects(in_parallel ? groups : 0);
  for (GroupObjects &o : objects)
  {
    o.factors.reset(this->ensemble_factors->duplicate());
    if (this->proposal != NULL)
      o.draw.reset(this->proposal->independent_proposal_kernel_duplicate());
    o.current.parameters = scratch.parameters.deep_copy_nonfixed();
  }

  // each chunk's rows
  struct ChunkRows
  {
    arma::mat packed;
    std::vector<arma::mat> measurement_states;
    std::vector<arma::mat> noise;
  };
  // (C2090) without threads the chunks write straight into the rows, as
  // the one-chunk code does (no chunk buffers, no copy)
  std::vector<ChunkRows> rows(in_parallel ? K : 0);
  if (!in_parallel)
  {
    if (packed.n_rows != N)
      packed.set_size(N, 0);
    for (size_t j = 0; j < J; ++j)
    {
      if (measurement_states[j].n_rows != N)
        measurement_states[j].set_size(N, 0);
      if (noise[j].n_rows != N)
        noise[j].set_size(N, 0);
    }
  }
  for (size_t k = 0; k < rows.size(); ++k)
  {
    size_t n = std::min(B, N - k*B);
    rows[k].packed.set_size(n, 0);
    rows[k].measurement_states.assign(J, arma::mat(n, 0));
    rows[k].noise.assign(J, arma::mat(n, 0));
  }

  // the method's own factors draw from the method's generator again
  // afterwards, also when a chunk stops with an error
  struct Restore
  {
    EnsembleKalman* enk;
    ~Restore() { enk->ensemble_factors->redirect_random_numbers(enk->get_rng_pointer(), enk->get_seed_pointer()); }
  } restore{this};

  run_chunk_groups(0, K, in_parallel, groups,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       bool own = (!in_parallel) || (k == K - 1);
                       CompactMemberWork work;
                       work.factors = own ? this->ensemble_factors.get() : objects[group].factors.get();
                       work.draw = own ? NULL : objects[group].draw.get();
                       work.current = in_parallel ? &objects[group].current : &this->compact_current;
                       work.next = in_parallel ? &objects[group].next : &this->compact_next;
                       work.packed = in_parallel ? &rows[k].packed : &packed;
                       work.measurement_states = in_parallel ? &rows[k].measurement_states : &measurement_states;
                       work.noise = in_parallel ? &rows[k].noise : &noise;
                       work.first_row = in_parallel ? k*B : 0;
                       RandomNumberGenerator* member_rng = member_streams.empty() ? NULL : &member_streams[k];
                       if (k == 0)
                         work.factors->redirect_random_numbers(this->get_rng_pointer(), this->get_seed_pointer());
                       else if (member_rng != NULL)
                         work.factors->redirect_random_numbers(member_rng, &noise_seeds[k]);
                       else
                         work.factors->redirect_random_numbers(&noise_streams[k], &noise_seeds[k]);
                       for (size_t i = k*B; i < std::min(N, (k + 1)*B); ++i)
                         body(member_rng, work, i);
                     }
                   });

  // the rows, put together
  if (!in_parallel)
    return;
  if (rows[0].packed.n_cols > 0)
  {
    packed.set_size(N, rows[0].packed.n_cols);
    for (size_t k = 0; k < K; ++k)
      packed.rows(k*B, k*B + rows[k].packed.n_rows - 1) = rows[k].packed;
  }
  for (size_t j = 0; j < J; ++j)
  {
    measurement_states[j].set_size(N, rows[0].measurement_states[j].n_cols);
    noise[j].set_size(N, rows[0].noise[j].n_cols);
    for (size_t k = 0; k < K; ++k)
    {
      measurement_states[j].rows(k*B, k*B + rows[k].measurement_states[j].n_rows - 1) = rows[k].measurement_states[j];
      noise[j].rows(k*B, k*B + rows[k].noise[j].n_rows - 1) = rows[k].noise[j];
    }
  }
}

// (C264) defined here, where MoveOutput is complete (its virtual destructor)
MoveOutput* EnsembleKalman::move_reusing(RandomNumberGenerator &rng,
                                         Particle &particle,
                                         MoveOutput* spare)
{
  delete spare;
  return this->move(rng, particle);
}

}
