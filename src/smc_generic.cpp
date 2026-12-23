#include <algorithm>
#include <numeric>
#include "smc_generic.h"
#include "smc_output.h"
#include "cess_smc_criterion.h"
#include "positive_smc_criterion.h"
#include "exact_likelihood_estimator.h"
#include "annealed_likelihood_estimator.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "sequential_smc_worker.h"
#include "mcmc.h"
#include "quadratic_policy.h"
#include "twisted_kernel.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "vector_factors.h"
#include "custom_distribution_proposal_kernel.h"
#include "vector_index.h"
#include "latent_candidates.h"
#include "particles.h"
#include "smc_mcmc_move.h"
#include "smc_criterion.h"
#include "smc_termination.h"
#include "factor_variables.h"
#include "independent_proposal_kernel.h"
#include "symmetric_proposal_kernel.h"
#include "chunk_parallel.h"
#include "smc_adaptor.h"
#include "mcmc.h"

namespace ilike
{
SMCGeneric::SMCGeneric()
:SMC()
{
  this->index.reset();
}

SMCGeneric::SMCGeneric(RandomNumberGenerator* rng_in,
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
                       const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, Parameters(), number_of_particles_in, lag_in, lag_proposed_in, proposal_kernel_in->get_proposals(), resampling_desired_ess_in, true, false, true, transform_proposed_particles, results_name_in)
{
  proposal_kernel_in->set_proposal_parameters(&this->algorithm_parameters);
  L_kernel_in->set_proposal_parameters(&this->algorithm_parameters);
  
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
                                                                                  TRUE);
  
  PowerFunctionPtr power = annealing_power;
  
  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  prior_times_likelihood,
                                                                  power,
                                                                  variable_in,
                                                                  true));
  indices.push_back(0);
  
  // Proposal.
  ExactLikelihoodEstimator* proposal_for_evaluation = new ExactLikelihoodEstimator(rng_in,
                                                                                   seed_in,
                                                                                   data_in,
                                                                                   evaluate_log_proposal_in,
                                                                                   TRUE);
  
  PowerFunctionPtr second_power = annealing_one_minus_power;
  
  likelihood_estimators.push_back(new AnnealedLikelihoodEstimator(rng_in,
                                                                  seed_in,
                                                                  data_in,
                                                                  proposal_for_evaluation,
                                                                  second_power,
                                                                  variable_in,
                                                                  true));
  indices.push_back(1);
  this->index.reset(new VectorIndex(indices));

  this->factors.reset(new VectorFactors(likelihood_estimators));
  
  // Need to construct LikelihoodEstimator to read in to this constructor.
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal,
                                                            likelihood_estimators));
  
  if (parallel_in==TRUE)
  {
  }
  else
  {
    this->the_worker.reset(new SequentialSMCWorker(this));
  }
  
  SMCCriterion* smc_criterion = new PositiveSMCCriterion();
  this->sequencer = Sequencer(this->the_worker.get(),
                              temperatures_in,
                              variable_in,
                              25,
                              smc_criterion);
  
  this->proposal_kernel.reset(proposal_kernel_in);
  this->L_kernel.reset(L_kernel_in);
}

SMCGeneric::SMCGeneric(RandomNumberGenerator* rng_in,
                       size_t* seed_in,
                       Data* data_in,
                       size_t number_of_particles_in,
                       double resampling_desired_ess_in,
                       Factors* factors_in,
                       Index* index_in,
                       const std::string &schedule_variable_in,
                       ProposalKernel* proposal_kernel_in,
                       ProposalKernel* L_kernel_in)
:SMC(rng_in, seed_in, data_in, Parameters(), number_of_particles_in, 2, 2, proposal_kernel_in->get_proposals(), resampling_desired_ess_in,
     false, false, true, false, "")
{
  this->factors.reset(factors_in);
  this->index.reset(index_in);
  this->on_factors = true;
  this->schedule_variable = schedule_variable_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  this->sequencer = Sequencer(this->the_worker.get(),
                              std::vector<double>{0.0, 1.0},
                              schedule_variable_in,
                              25,
                              new PositiveSMCCriterion());
  this->proposal_kernel.reset(proposal_kernel_in);
  this->L_kernel.reset(L_kernel_in);
}

// (TW-S0) the full algorithm on the model's factors (SMC_marginal's
// constructor, moved here: SMCMarginal now derives from this class)
SMCGeneric::SMCGeneric(RandomNumberGenerator* rng_in,
                       size_t* seed_in,
                       Data* data_in,
                       const Parameters &algorithm_parameters,
                       size_t number_of_particles_in,
                       size_t lag_in,
                       ProposalKernel* kernel_in,
                       ProposalKernel* L_kernel_in,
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
// the previous generation is read when the new one is weighted: at least two
// are kept (the lag), whatever is stored
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, std::max<size_t>(lag_in, 2),
     std::max<size_t>(lag_in, 2), kernel_in->get_proposals(), adaptive_resampling_in, proposal_is_evaluated_in,
     true, true, false, results_name_in)
{
  kernel_in->set_proposal_parameters(&this->algorithm_parameters);
  if (L_kernel_in != NULL)
    L_kernel_in->set_proposal_parameters(&this->algorithm_parameters);
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);

  this->index.reset(without_cancelled_index);
  this->cancelled_index.reset(make_cancelled_index(full_index, without_cancelled_index));
  this->all_index.reset(full_index->duplicate());

  this->factors.reset(new VectorFactors(likelihood_estimators_in));

  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));

  this->parallel = false;
  this->the_worker.reset(new SequentialSMCWorker(this));

  this->sequencer = Sequencer(this->the_worker.get(),
                              schedules_in,
                              sequence_variables_in,
                              number_of_bisections_in,
                              adaptive_target_in,
                              termination_in);

  this->proposal_kernel.reset(kernel_in);
  this->L_kernel.reset(L_kernel_in);
}

namespace
{
struct ClearGenericReference
{
  SMC* smc;
  ~ClearGenericReference() { smc->clear_reference(); }
};
}

Particle SMCGeneric::run_given(RandomNumberGenerator &rng, const std::vector<Parameters> &points,
                               const std::vector<Parameters> &schedule, const std::vector<Parameters> &reference)
{
  // (set before the particles are made at the first step: they share the
  // schedule's matrices, so later values reach them)
  auto set_step = [this](const Parameters &step) {
    for (auto v = step.vector_begin(); v != step.vector_end(); ++v)
      this->sequencer.set_schedule_value(v->first, (*v->second.first)(0));
  };
  if (!this->on_factors)
    Rcpp::stop("SMCGeneric::run_given: the sampler was not built on factors.");
  if (schedule.empty() || (!reference.empty() && (reference.size() != schedule.size())))
    Rcpp::stop("SMCGeneric::run_given: a schedule, and a reference of the same length, are needed.");
  set_step(schedule[0]);
  this->set_initial_particles(points, false);
  this->setup(Parameters());
  this->initialised = true;
  if (!reference.empty())
    this->set_reference(reference);
  ClearGenericReference guard{this};
  std::unique_ptr<SMCOutput> output(new SMCOutput(this, this->lag, this->lag_proposed, ""));
  output->write_to_file_flag = false;
  // the first generation: the given points, at the first target, equally weighted
  this->simulate_proposal(output.get());
  {
    Particles &first = output->back();
    for (size_t i = 0; i < first.size(); ++i)
      first[i]->back().evaluate_likelihoods(this->index.get());
    output->update_weights(arma::colvec(this->number_of_particles, arma::fill::zeros));
  }
  arma::colvec weights(this->number_of_particles);
  for (size_t t = 1; t < schedule.size(); ++t)
  {
    Rcpp::checkUserInterrupt();
    set_step(schedule[t]);
    output->normalise_and_resample_weights();
    Particles* current = &output->back();
    Particles* next = output->add_particles(current);
    for (size_t i = 0; i < this->number_of_particles; ++i)
    {
      const Particle &old = (*current)[current->ancestor_variables[i]]->back();
      Particle moved = ((i == 0) && !reference.empty()) ? this->proposal_kernel->move_to(old, reference[t])
                                                        : this->proposal_kernel->move(rng, old);
      weights(i) = moved.target_evaluated + this->L_kernel->evaluate_kernel(old, moved)
                   - old.target_evaluated - this->proposal_kernel->evaluate_kernel(moved, old);
      if (std::isnan(weights(i)))
        weights(i) = -arma::datum::inf;
      next->push_back(new SinglePointMoveOutput(std::move(moved)));
    }
    next->simulate_resampling_variables(rng); // (for an unconditioned scheme's next resampling)
    output->update_weights(weights);
    output->log_likelihood = output->log_likelihood + output->calculate_latest_log_normalising_constant_ratio();
    output->increment_smc_iteration();
  }
  Particles &last = output->back();
  last.normalise_weights();
  const size_t k = LatentCandidates::draw_from(rng, arma::rowvec(last.normalised_log_weights.t()));
  return last[k]->back();
}

//Copy constructor for the SMCGeneric class.
SMCGeneric::SMCGeneric(const SMCGeneric &another)
:SMC(another)
{
  this->make_copy(another);
}

//Destructor for the SMCGeneric class.
SMCGeneric::~SMCGeneric()
{
  this->proposal_kernel.reset();
  
  this->L_kernel.reset();
  
  this->index.reset();
}

void SMCGeneric::operator=(const SMCGeneric &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->proposal_kernel.reset();
  
  this->L_kernel.reset();
  
  this->index.reset();
  
  SMC::operator=(another);
  this->make_copy(another);
}

SMC* SMCGeneric::smc_duplicate() const
{
  return( new SMCGeneric(*this));
}

LikelihoodEstimator* SMCGeneric::duplicate() const
{
  return( new SMCGeneric(*this));
}

void SMCGeneric::make_copy(const SMCGeneric &another)
{
  this->step_log_estimates = another.step_log_estimates;
  this->kernel_leaves_prior = another.kernel_leaves_prior;
  this->kernel_leaves_likelihood = another.kernel_leaves_likelihood;
  this->met_zero_prior = false;
  this->met_zero_likelihood = false;
  this->starting_log_evidence = another.starting_log_evidence;
  this->average_steps = another.average_steps;
  if (another.proposal_kernel!=NULL)
    this->proposal_kernel.reset(another.proposal_kernel->proposal_kernel_duplicate());
  else
    this->proposal_kernel.reset();
  // (the lists SMC's copy made point into another's kernel)
  if (this->proposal_kernel!=NULL)
    this->use_own_proposals(this->proposal_kernel->get_proposals(), !another.proposals_to_transform_for.empty());
  
  if (another.L_kernel!=NULL)
    this->L_kernel.reset(another.L_kernel->proposal_kernel_duplicate());
  else
    this->L_kernel.reset();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
  this->on_factors = another.on_factors;
  this->schedule_variable = another.schedule_variable;
  if (another.cancelled_index!=NULL)
    this->cancelled_index.reset(another.cancelled_index->duplicate());
  else
    this->cancelled_index.reset();
  if (another.all_index!=NULL)
    this->all_index.reset(another.all_index->duplicate());
  else
    this->all_index.reset();
  this->cancelled_values = another.cancelled_values;
  if (another.rejuvenation != NULL)
    this->rejuvenation.reset(another.rejuvenation->mcmc_duplicate());
  else
    this->rejuvenation.reset();
  this->rejuvenating = false;
  // (TW-S3) a copy shares the policy (its twisted kernel, duplicated above, points at it)
  this->policy = another.policy;
  this->controlled_runs = another.controlled_runs;
  this->controlled = another.controlled;
  this->in_pilot = false;
  this->twist_step = 0;
}

void SMCGeneric::for_each_particle(size_t n, bool in_parallel, const std::function<void(size_t)> &body) const
{
  if (!in_parallel || (this->number_of_threads <= 1))
  {
    for (size_t i = 0; i < n; ++i)
      body(i);
    return;
  }
  // more groups than threads (a group has nothing of its own to set up), so
  // that a fast core takes more of them than a slow one
  const size_t groups = 4*this->number_of_threads;
  const size_t B = std::max<size_t>(1, (n + groups - 1)/groups);
  run_chunk_groups(0, (n + B - 1)/B, true, groups,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t i = first_chunk*B; i < std::min(n, end_chunk*B); ++i)
                       body(i);
                   });
}

bool SMCGeneric::factors_are_exact() const
{
  return (this->factors != NULL) && this->factors->supports_parallel_chunks();
}

// the current target at a particle some children were moved from: the factors
// in the sequence's weights, and those that cancel there
double SMCGeneric::target_at_ancestor(Particle &ancestor) const
{
  double value = ancestor.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
  if (this->cancelled_index != NULL)
    value = value + ancestor.evaluate_likelihoods(this->cancelled_index.get());
  return value;
}

// Before the kernel moves from the resampled particles: at each one that has
// children, once, (1) the current target, for the children's weights (which
// evaluated it again for every child, and with it forgot the gradient the
// move had computed there, computed again for every child too), and (2) in a
// parallel run, what the kernel reads there (a gradient, the point on the
// kernel's scale): both are kept in the ancestor, so that the moves, on one
// thread, are cheap, and the children's weights, on several, only read it.
// Estimated factors keep the evaluation at each child's weight.
void SMCGeneric::prepare_ancestors(Particles &generation)
{
  this->ancestor_targets.reset();
  if (!this->factors_are_exact())
    return;
  std::vector<size_t> ancestors(generation.ancestor_variables.begin(), generation.ancestor_variables.end());
  std::sort(ancestors.begin(), ancestors.end());
  ancestors.erase(std::unique(ancestors.begin(), ancestors.end()), ancestors.end());
  const bool targets = this->weight_reads_ancestor();
  const bool kernel_reads = this->parallel && !this->kernel_terms_cancel();
  if (targets)
    this->ancestor_targets.set_size(generation.size());
  if (!targets && !kernel_reads)
    return;
  this->for_each_particle(ancestors.size(), this->parallel, [&](size_t k)
  {
    Particle &ancestor = generation[ancestors[k]]->back();
    if (targets)
      this->ancestor_targets[ancestors[k]] = this->target_at_ancestor(ancestor);
    if (kernel_reads)
      this->proposal_kernel->evaluate_kernel(ancestor, ancestor);
  });
}

bool SMCGeneric::supports_parallel_copies() const
{
  // (as SMCMCMCMove's: nothing learnt in one run may be left for the next)
  if (!this->compact_stored_output || !this->reference.empty() || (this->lag == SMC::all_generations) ||
      (this->policy != nullptr) || (this->proposal_kernel == NULL) || (this->L_kernel != NULL) ||
      (this->factors == NULL) || !this->factors->supports_parallel_copies() || this->factors->adapts_from_population())
    return false;
  for (const ProposalKernel* kernel : static_cast<const ProposalKernel*>(this->proposal_kernel.get())->get_proposals())
    if ((kernel->get_smc_adaptor() != NULL) && !kernel->get_smc_adaptor()->starts_afresh())
      return false;
  return (this->rejuvenation == NULL) || (!this->rejuvenation->adapts() && this->rejuvenation->starts_afresh() &&
    (this->rejuvenation->get_surrogate_index() == NULL) && (this->rejuvenation->get_screen_pass() == NULL));
}

void SMCGeneric::start_afresh()
{
  for (const ProposalKernel* kernel : static_cast<const ProposalKernel*>(this->proposal_kernel.get())->get_proposals())
    if (kernel->get_smc_adaptor() != NULL)
      kernel->get_smc_adaptor()->start_run();
  if (this->rejuvenation != NULL)
    this->rejuvenation->start_run();
}

bool SMCGeneric::kernel_terms_cancel() const
{
  return (this->L_kernel == NULL) && (this->proposal_kernel->get_transform() == NULL) &&
    (dynamic_cast<const SymmetricProposalKernel*>(this->proposal_kernel.get()) != NULL);
}

// (TW-S0) the backward-kernel correction: the new particle x' was drawn from
// K(. | x) at the current target pi (the schedule holds it), x its ancestor:
//   c_i = v_i + log pi(x') + log L(x | x') - log pi(x) - log K(x' | x),
// the weight of Del Moral, Doucet & Jasra with the move at a fixed target.
// pi includes the factors that cancel in the sequence's weights (the prior).
// L = reverse: L(x | x') = K(x | x'); with a symmetric kernel (no transform)
// the two kernel terms cancel and are not evaluated. log sum exp(c) estimates
// the ratio of the normalising constants (1): the running estimate is the
// one before the move plus it.
double SMCGeneric::correct_to_previous_target(SMCOutput* current_state)
{
  Particles &current = current_state->back();
  Particles &previous = *(current_state->end()-2);
  const size_t n = current.size();
  const bool symmetric = this->kernel_terms_cancel();
  arma::colvec c(n);
  // (each particle's weight reads its ancestor, whose target and gradients
  // prepare_ancestors has stored, and changes only the particle itself, so
  // the particles can be shared between threads)
  const bool prepared = (this->ancestor_targets.n_elem == previous.size());
  const bool in_parallel = this->parallel && prepared;
  if (this->parallel && !in_parallel)
    this->parallel_refused = true;
  this->for_each_particle(n, in_parallel, [&](size_t i)
  {
    Particle &particle = current[i]->back();
    double cancelled = this->cancelled_values[i];
    if (cancelled == -arma::datum::inf)
    {
      particle.previous_target_evaluated = -arma::datum::inf;
      c[i] = -arma::datum::inf;
      return;
    }
    double sequence_part = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    particle.previous_target_evaluated = sequence_part;
    Particle &ancestor = previous[previous.ancestor_variables[i]]->back();
    // the ancestor's target value at the same target
    double ancestor_target = prepared ? this->ancestor_targets[previous.ancestor_variables[i]]
                                      : this->target_at_ancestor(ancestor);
    double kernels = 0.0;
    if (!symmetric)
    {
      double backward = (this->L_kernel == NULL) ? this->proposal_kernel->evaluate_kernel(ancestor, particle)
                                                 : this->L_kernel->evaluate_kernel(ancestor, particle);
      kernels = backward - this->proposal_kernel->evaluate_kernel(particle, ancestor);
    }
    c[i] = current.previous_normalised_log_weights[i] + cancelled + sequence_part + kernels - ancestor_target;
    // (TW-S3) the look-ahead the ancestor's weight carried, divided out
    if (this->policy != nullptr)
      c[i] = c[i] - this->lookahead_values(previous.ancestor_variables[i]);
    if (std::isnan(c[i]))
      c[i] = -arma::datum::inf;
  });
  // (TW-S3) the step's record: the moved particles and their potential so far
  if (this->policy != nullptr)
  {
    if (this->twist_step >= this->twist_records.size())
      Rcpp::stop(this->who() + ": more moves than the policy has steps (internal error).");
    ControlledStep &record = this->twist_records[this->twist_step];
    record.X.set_size(n, this->policy->dimension());
    for (size_t i = 0; i < n; ++i)
      record.X.row(i) = this->policy->stack(current[i]->back().parameters).t();
    record.log_potential = c - current.previous_normalised_log_weights;
    this->twist_step = this->twist_step + 1;
  }
  // (after the record: the policy is fitted without this factor's noise)
  // (C2260) zeros not known beforehand: from the first one met (each gives a
  // weight of 0, so the particles are read again only when there is one)
  const size_t to_read = c.has_nonfinite() ? n : 0;
  for (size_t i = 0; i < to_read; ++i)
  {
    const double prior = this->cancelled_values[i], likelihood = current[i]->back().previous_target_evaluated;
    if (std::isnan(prior) || (prior == -arma::datum::inf))
      this->met_zero_prior = true;
    else if (std::isnan(likelihood) || (likelihood == -arma::datum::inf))
      this->met_zero_likelihood = true;
  }
  if (this->kernel_leaves_prior || this->kernel_leaves_likelihood || this->met_zero_prior || this->met_zero_likelihood)
    this->divide_by_backward_mass(current, c, in_parallel);
  double log_ratio = log_sum_exp(c);
  if (log_ratio == -arma::datum::inf)
  {
    current.previous_normalised_log_weights = c;
    return log_ratio; // (all zero: see run_steps)
  }
  current.previous_normalised_log_weights = c - log_ratio;
  return current_state->log_likelihood + log_ratio;
}

// (C2240) The weight pi(x') L(x | x')/{pi(x) K(x' | x)} has mean Z only when
// L(. | x') puts all its mass where pi > 0: its mean is the integral of
// pi(x') L(support | x') dx'. When K reversed can step outside the prior's
// support, L is K reversed cut to the support, L(x | x')/L(support | x'), so
// each weight is divided by p = L(support | x'). p is not known, but the
// number N of draws from L(. | x') up to the first one inside the support is
// geometric with mean 1/p, so multiplying the weight by N keeps the evidence
// unbiased. Particles of weight 0 need no draw (and the ancestor of any
// other lies inside, so p > 0).
// (C2260) The same where the likelihood is zero in places: a draw is then
// inside when the whole current target is positive, so the likelihood is
// evaluated (or estimated) at each draw inside the prior's support. That is
// paid only by a run whose likelihood is known to have zeros the kernel can
// reach, or that has met one.
// In chunks of a fixed size, each with its own stream: the same numbers
// whatever the threads.
void SMCGeneric::divide_by_backward_mass(Particles &generation, arma::colvec &c, bool in_parallel)
{
  const ProposalKernel* backward = (this->L_kernel == NULL) ? this->proposal_kernel.get() : this->L_kernel.get();
  const bool likelihood_too = this->kernel_leaves_likelihood || this->met_zero_likelihood;
  const size_t n = generation.size();
  const size_t B = 64;
  const size_t K = (n + B - 1)/B;
  RandomNumberGenerator first_stream(*this->the_worker->get_rng());
  first_stream.seed(this->the_worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);
  run_chunk_groups(0, K, in_parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       RandomNumberGenerator local_rng(streams[k]);
                       auto is_zero = [](double value) { return std::isnan(value) || (value == -arma::datum::inf); };
                       for (size_t i = k*B; i < std::min(n, (k + 1)*B); ++i)
                       {
                         if (c[i] == -arma::datum::inf)
                           continue;
                         const Particle &particle = generation[i]->back();
                         size_t draws = 0;
                         bool inside;
                         do
                         {
                           Particle drawn = backward->move(local_rng, particle, this->all_index.get());
                           inside = (this->cancelled_index == NULL) || !is_zero(drawn.evaluate_likelihoods(this->cancelled_index.get()));
                           if (inside && likelihood_too)
                           {
                             drawn.evaluate_smcfixed_part_of_likelihoods(this->index.get());
                             inside = !is_zero(drawn.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get()));
                           }
                           draws = draws + 1;
                           if (draws % 1000 == 0)
                             check_interrupt();
                         }
                         while (!inside);
                         c[i] = c[i] + std::log(double(draws));
                       }
                     }
                   });
  this->the_worker->set_seed(this->the_worker->get_seed() + n);
}

SMCOutput* SMCGeneric::specific_run()
{
  SMCOutput* simulation = this->initialise_smc();
  this->simulate_smc(simulation);
  this->evaluate_smc(simulation);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* SMCGeneric::specific_initialise_smc()
{
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  output->log_likelihood = this->starting_log_evidence; // (DC-d)
  return output;
}

void SMCGeneric::simulate_smc(SMCOutput* current_state)
{
  this->simulate_step(current_state, NULL);
}

// (TW-S4) one step, of a run given the caller's parameters or not
void SMCGeneric::simulate_step(SMCOutput* current_state, const Parameters* conditioned_on_parameters)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // (TW-S3) the pilot runs and fits, then this run under the fitted policy
    if (this->controlled && !this->in_pilot)
    {
      struct Guard { bool &flag; Guard(bool &f) : flag(f) { flag = true; } ~Guard() { flag = false; } } guard(this->in_pilot);
      this->controlled_runs.iterate(this, *this->policy, conditioned_on_parameters);
    }
    if (this->policy != nullptr)
      this->start_twisted_run();
    // (C2220) kept with the run until its evaluation (run_steps), before
    // which other outer points' pilot runs may change the sampler's
    if ((conditioned_on_parameters != NULL) && this->controlled && !this->in_pilot)
      current_state->fitted_policy = std::make_shared<const QuadraticPolicy>(*this->policy);
    // the first generation, from the prior (or the importance proposal)
    if (conditioned_on_parameters == NULL)
      this->simulate_proposal(current_state);
    else
      this->simulate_proposal(current_state, *conditioned_on_parameters);
    // (drawn from the prior: none outside its support)
    this->cancelled_values.reset();
    // (M1) factors set from the population (sav(at = adaptive)): from these
    // equally weighted draws, for the first reweighting
    this->factors->smc_adapt(current_state->back());
  }
  else
  {
    // K tuned from the weighted generation, which approximates the current
    // target (smc_adapt), before resampling chooses the components
    this->proposal_kernel->smc_adapt(current_state);
    // (M1) and the factors (sav(at = adaptive): theta_hat the weighted mean),
    // fixed until the next step, so every new particle's estimate uses it
    this->factors->smc_adapt(current_state->back());

    if (this->rejuvenation != NULL)
      this->rejuvenation->smc_adapt(current_state);
    // (TW-S3) the untwisted kernel (the backward kernel) adapts as the
    // forward kernel's base does
    if ((this->policy != nullptr) && (this->L_kernel != NULL))
      this->L_kernel->smc_adapt(current_state);

    // (TW-S3) the look-ahead at the next target, before resampling
    if (this->policy != nullptr)
      this->add_twisting_lookahead(current_state);

    current_state->normalise_and_resample_weights();

    Particles* current_particles = &current_state->back();
    // (TW-S2) the rejuvenation: a generation of the resampled particles,
    // each moved by the MCMC moves at the current target, with the same
    // weights (1/P after resampling) and itself as ancestor
    if (this->rejuvenation != NULL)
    {
      Particles* rejuvenated = current_state->add_particles(current_particles);
      this->rejuvenating = true;
      // in chunks when a grain size is given (not inside a factor) and the
      // factors allow it, as SMC with MCMC moves moves whole particles
      const int mode = (this->chunk_size > 0) ? this->factor_chunk_mode() : 0;
      const bool in_parallel = this->parallel && (mode > 0) && !this->rejuvenation->adapts();
      if (this->parallel && !in_parallel)
        this->parallel_refused = true;
      try
      {
        if (mode > 0)
          this->move_particles_in_chunks(rejuvenated, current_particles, mode == 2, in_parallel);
        else
          this->the_worker->move(rejuvenated, current_particles);
      }
      catch (...)
      {
        this->rejuvenating = false;
        throw;
      }
      this->rejuvenating = false;
      const size_t P = rejuvenated->size();
      rejuvenated->normalised_log_weights = rejuvenated->previous_normalised_log_weights;
      rejuvenated->unnormalised_log_weights = rejuvenated->previous_normalised_log_weights;
      rejuvenated->incremental_log_weights = arma::colvec(P, arma::fill::zeros);
      rejuvenated->ancestor_variables.resize(P);
      std::iota(rejuvenated->ancestor_variables.begin(), rejuvenated->ancestor_variables.end(), 0);
      rejuvenated->resampled_flag = false;
      rejuvenated->schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
      current_particles = rejuvenated;
    }
    Particles* next_particles = current_state->add_particles(current_particles);
    this->prepare_ancestors(*current_particles);
    this->the_worker->move(next_particles,
                           current_particles);

    this->evaluate_new_generation(*next_particles);
    current_state->increment_smc_iteration();
  }
}

void SMCGeneric::evaluate_new_generation(Particles &generation)
{
  const size_t n = generation.size();
  this->cancelled_values = arma::colvec(n, arma::fill::zeros);
  this->for_each_particle(n, this->parallel && this->factors_are_exact(), [&](size_t i)
  {
    Particle &particle = generation[i]->back();
    if (this->cancelled_index != NULL)
      this->cancelled_values[i] = particle.evaluate_likelihoods(this->cancelled_index.get());
    if (this->cancelled_values[i] != -arma::datum::inf)
      particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
  });
}

void SMCGeneric::evaluate_smc(SMCOutput* current_state)
{
  this->evaluate_smcfixed_part_smc(current_state);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void SMCGeneric::evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  if (this->parallel && this->factors_are_exact())
  {
    Particles &first = current_state->back();
    this->for_each_particle(first.size(), true, [&](size_t i) { first[i]->back().evaluate_smcfixed_part_of_likelihoods(this->index.get()); });
    return;
  }
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
}

void SMCGeneric::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  if (!this->sequencer_limit_is_fixed)
    Rcpp::stop("SMCGeneric::evaluate_smcadaptive_part_given_smcfixed_smc - need fixed sequencer limit if we are not conditioning on parameters.");
  this->run_steps(current_state, NULL);
}

// (TW-S4) the steps of a run, given the caller's parameters or not
void SMCGeneric::run_steps(SMCOutput* current_state, const Parameters* conditioned_on_parameters)
{
  // log Σ exp(c): the estimate of the previous target's normalising constant
  // from the newest particles (0 for the first generation: its previous
  // weights are 1/P and its previous target the first, a normalised prior)
  // ((DC-d) at the root of divide-and-conquer SMC, its children's evidence)
  double log_previous_estimate = this->starting_log_evidence;
  this->step_log_estimates.clear();
  // (an estimator that may be copied: each run from the same settings; here,
  // since a chunk of outer points simulates all its first generations first)
  if ((conditioned_on_parameters != NULL) && this->supports_parallel_copies())
    this->start_afresh();
  // (C2220) for the same reason, what the sampler holds may be another
  // run's: its prior screening (this first generation, drawn from the prior,
  // has none), and with twisting its policy, step count and records
  this->cancelled_values.reset();
  this->met_zero_prior = false;
  this->met_zero_likelihood = false;
  if (current_state->fitted_policy != nullptr)
  {
    *this->policy = *current_state->fitted_policy; // (the twisted kernel points at the sampler's)
    current_state->fitted_policy.reset();
    this->start_twisted_run();
  }
  while (true)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    this->sequencer.find_desired_criterion(current_state);
    this->sequencer.find_next_target_bisection(current_state, this->index.get());

    // Z_t's estimate, made afresh at each step
    current_state->log_likelihood = log_previous_estimate + current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time_and_reset_start();
    this->step_log_estimates.push_back(current_state->log_likelihood); // (MIS-5, P2)

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    // (C2260) the first generation, drawn from the prior, shows the
    // likelihood's zeros before any move
    if (this->weight_reads_ancestor() && (this->step_log_estimates.size() == 1))
      this->met_zero_likelihood = current_state->back().incremental_log_weights.has_nonfinite();

    if (this->sequencer.check_termination())
    {
      // (TW-S3) the last move's potential: its reweighting to the final target
      if ((this->policy != nullptr) && (this->twist_step > 0))
      {
        if (this->twist_step != this->twist_records.size())
          Rcpp::stop(this->who() + ": the run made " + std::to_string(this->twist_step) + " moves, the policy has " +
                     std::to_string(this->twist_records.size()) + " steps (internal error).");
        ControlledStep &record = this->twist_records[this->twist_step - 1];
        record.log_potential = record.log_potential + current_state->back().incremental_log_weights;
      }
      // (M3) the last step: factors that reuse earlier steps' draws (sav(…,
      // path = nodes(…, exact = true))) remake those parts with fresh draws,
      // made once and shared, and the step's weights at the final target
      // and its evidence are made again from them
      if (this->factors->redraws_on_final_step())
      {
        this->factors->set_final_step(true);
        Particles &last = current_state->back();
        const bool screened = (this->cancelled_values.n_elem == last.size());
        for (size_t i = 0; i < last.size(); ++i)
        {
          if (screened && (this->cancelled_values[i] == -arma::datum::inf))
            continue;
          Particle &particle = last[i]->back();
          particle.factor_variables->redraw_on_final_step(this->index.get());
          particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
        }
        this->weight_for_adapting_sequence(this->index.get(), last);
        last.update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
        current_state->log_likelihood = log_previous_estimate + current_state->calculate_latest_log_normalising_constant_ratio();
        current_state->set_llhd(current_state->log_likelihood);
        this->step_log_estimates.back() = current_state->log_likelihood;
        this->factors->set_final_step(false);
      }
      current_state->terminate();
      break;
    }

    // (C2280) every weight zero. With the ancestors' weights the estimate is
    // a product over the steps, so it is 0 whatever is done next (as SMC with
    // MCMC moves gives)
    if (current_state->log_likelihood == -arma::datum::inf)
    {
      if ((conditioned_on_parameters == NULL) || this->weight_reads_ancestor())
      {
        current_state->terminate();
        break;
      }
      // marginal weighting estimates each constant from the newest generation
      // alone, so ending here with 0 would lose the later estimate and bias
      // it. The mixture the next generation is drawn from may have any
      // weights: those before this reweighting, or equal ones
      Particles &generation = current_state->back();
      generation.unnormalised_log_weights = generation.previous_normalised_log_weights;
      if (generation.calculate_log_normalising_constant() == -arma::datum::inf)
      {
        generation.unnormalised_log_weights.zeros();
        generation.calculate_log_normalising_constant();
      }
    }

    this->simulate_step(current_state, conditioned_on_parameters);
    log_previous_estimate = this->correct_to_previous_target(current_state);
    // (C2280) a run of its own has nothing to give; as a factor, the outer
    // algorithm goes on, with an estimate of 0 if the run ends so
    if ((log_previous_estimate == -arma::datum::inf) && (conditioned_on_parameters == NULL))
      Rcpp::stop(this->who() + ": every particle has zero weight after the move (the kernel's draws all fall where the target is zero).");
  }
}

MoveOutput* SMCGeneric::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  if (this->rejuvenating)
  {
    // (TW-S2) the MCMC moves at the current target: every factor evaluated
    // there first (the moves read the cached values and the target), as
    // SMC with MCMC moves does
    Particle start = particle;
    start.target_evaluated = start.evaluate_likelihoods(this->all_index.get());
    MoveOutput* output = this->rejuvenation->run(rng, std::move(start));
    this->rejuvenation->evaluate_unadjusted_factors(output->back());
    return output;
  }
  // (the new particle's estimates deferred to their first evaluation, which
  // evaluate_new_generation skips outside the prior's support)
  return new SinglePointMoveOutput(this->proposal_kernel->move(rng, particle, this->all_index.get()));
}

void SMCGeneric::weight_for_adapting_sequence(const Index* index,
                                               Particles &current_particles)
{
  // the reweighting from π_{t−1} to the trial target (the correction is in
  // the previous weights and previous_target_evaluated); particles outside
  // the prior's support (generations after the first) keep weight 0 without
  // their factors being evaluated
  const size_t n = current_particles.size();
  const bool screened = (this->cancelled_values.n_elem == n); // (empty for the first generation)
  arma::colvec incremental(n);
  for (size_t i = 0; i < n; ++i)
  {
    if (screened && (this->cancelled_values[i] == -arma::datum::inf))
    {
      incremental[i] = -arma::datum::inf;
      continue;
    }
    Particle &particle = current_particles[i]->back();
    double a = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    incremental[i] = (a == -arma::datum::inf) ? -arma::datum::inf : a - particle.previous_target_evaluated;
  }
  this->the_worker->set_unnormalised_log_incremental_weights(incremental);
}

// --- not written: runs conditioned on parameters, and subsampling ----------

static void generic_not_written(const std::string &who, const std::string &what)
{
  Rcpp::stop(who + ": " + what + " is not written yet.");
}

// (TW-S4) a run given the caller's parameters (an SMC inside a factor:
// integrate u with smc(…, weighting = backward | marginal)): the same steps,
// the first generation drawn given them, and the sequence started afresh at
// each run (as SMC with MCMC moves does)
SMCOutput* SMCGeneric::specific_run(const Parameters &conditioned_on_parameters)
{
  SMCOutput* simulation = this->initialise_smc(conditioned_on_parameters);
  this->simulate_smc(simulation, conditioned_on_parameters);
  this->evaluate_smc(simulation, conditioned_on_parameters);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* SMCGeneric::specific_initialise_smc(const Parameters &conditioned_on_parameters)
{
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  output->log_likelihood = this->starting_log_evidence; // (DC-d)
  return output;
}

void SMCGeneric::simulate_smc(SMCOutput* current_state,
                              const Parameters &conditioned_on_parameters)
{
  this->simulate_step(current_state, &conditioned_on_parameters);
}

void SMCGeneric::evaluate_smc(SMCOutput* current_state,
                              const Parameters &conditioned_on_parameters)
{
  this->evaluate_smcfixed_part_smc(current_state, conditioned_on_parameters);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state, conditioned_on_parameters);
}

void SMCGeneric::evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                            const Parameters &conditioned_on_parameters)
{
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
}

void SMCGeneric::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                              const Parameters &conditioned_on_parameters)
{
  current_state->begin_run_draw(this->get_seed_pointer()); // (C2)
  if (!this->sequencer_limit_is_fixed)
    this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  else
    this->sequencer.reset();
  this->run_steps(current_state, &conditioned_on_parameters);
}

void SMCGeneric::subsample_simulate_smc(SMCOutput* current_state)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smc(SMCOutput* current_state)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_simulate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                                       const Parameters &conditioned_on_parameters)
{
  generic_not_written(this->who(), "subsampling");
}

void SMCGeneric::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                                         const Parameters &conditioned_on_parameters)
{
  generic_not_written(this->who(), "subsampling");
}

MoveOutput* SMCGeneric::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  generic_not_written(this->who(), "subsampling");
  return NULL;
}

void SMCGeneric::subsample_weight_for_adapting_sequence(const Index* index,
                                                         Particles &current_particles)
{
  generic_not_written(this->who(), "subsampling");
}


void SMCGeneric::set_rejuvenation(MCMC* mcmc_in)
{
  this->rejuvenation.reset(mcmc_in);
}

// --- (TW-S3) controlled SMC for static targets --------------------------------

void SMCGeneric::set_controlled(const ControlledSettings &settings, size_t moves)
{
  if ((this->L_kernel != NULL) || (this->policy != nullptr))
    Rcpp::stop(this->who() + ": twisting needs weighting = backward(reverse) (internal error).");
  if (this->rejuvenation != NULL)
    Rcpp::stop(this->who() + ": twisting with moves beside the kernel (rejuvenation) is not written yet: the look-ahead would "
               "have to be at the rejuvenated particles, and the moves invariant for the twisted target.");
  if (settings.direct)
    Rcpp::stop(this->who() + ": twisting = controlled(refine = \"direct\") is for particle filters; an SMC sampler refines incrementally.");
  if (settings.rule == ControlledSettings::Rule::iapf)
    Rcpp::stop(this->who() + ": twisting = iapf(…) is for particle filters (its rule doubles the particles); use controlled(…).");
  if (moves == 0)
    Rcpp::stop(this->who() + ": twisting needs at least one move (a schedule of at least three values).");
  // the policy's variables and dimension are set at the first particle
  this->policy = std::make_shared<QuadraticPolicy>(std::vector<std::string>(), std::string(""), 0, moves, 0);
  // the untwisted kernel stays, as the backward kernel (L = K reversed, and
  // the proposal lists keep pointing at it); the forward kernel is it twisted
  this->L_kernel.reset(this->proposal_kernel.release());
  this->proposal_kernel.reset(new TwistedKernel(this->L_kernel->proposal_kernel_duplicate(), this->policy));
  this->proposal_kernel->set_proposal_parameters(&this->algorithm_parameters);
  this->use_own_proposals(this->proposal_kernel->get_proposals(), !this->proposals_to_transform_for.empty());
  this->controlled = true;
  this->controlled_runs = ControlledRuns(settings, this->number_of_particles);
}

void SMCGeneric::start_twisted_run()
{
  this->twist_step = 0;
  this->lookahead_values.reset();
  this->twist_records.assign(this->policy->number_of_steps(), ControlledStep());
}

// after the next target is chosen, before resampling: H(x) = K(psi_k)(x) at
// each particle of the newest generation (the kernel at the new target), added
// to its weight and, as log sum_i W_i H(x_i), to the evidence; the kernel's
// moments are the previous record's next-step moments
void SMCGeneric::add_twisting_lookahead(SMCOutput* current_state)
{
  Particles &generation = current_state->back();
  const size_t N = generation.size();
  const size_t k = this->twist_step;
  if (k >= this->policy->number_of_steps())
    Rcpp::stop(this->who() + ": more moves than the policy has steps: twisting needs a fixed schedule (internal error).");
  this->policy->set_current_step(k);
  std::vector<std::string> variables;
  arma::colvec H(N);
  if (k > 0)
  {
    ControlledStep &previous = this->twist_records[k - 1];
    if (previous.next_mean.size() != N)
    {
      previous.next_mean.resize(N);
      previous.next_covariance.resize(N);
    }
  }
  auto look_ahead = [&](size_t i, std::vector<std::string> &variables)
  {
    arma::colvec m;
    arma::mat S;
    if (!this->L_kernel->gaussian_moments(generation[i]->back(), variables, m, S))
      Rcpp::stop(this->who() + ": twisting needs a kernel with Gaussian moments: langevin(…) with an exact gradient, or a Gaussian random walk "
                 "(norm_rw, mvnorm_rw), without a transform.");
    if (this->policy->dimension() == 0)
      this->policy->set_state(variables, m.n_elem);
    if (i == 0)
      this->twist_records[k].check_covariance = S;
    if (k > 0)
    {
      ControlledStep &previous = this->twist_records[k - 1];
      previous.next_mean[i] = m;
      previous.next_covariance[i] = S;
    }
    H(i) = this->policy->log_integral(k, m, S);
  };
  // the first particle on this thread: it sets the policy's variables
  if (N > 0)
    look_ahead(0, variables);
  this->for_each_particle((N > 0) ? N - 1 : 0, this->parallel && this->factors_are_exact(), [&](size_t i)
  {
    std::vector<std::string> own_variables;
    look_ahead(i + 1, own_variables);
  });
  arma::colvec &w = generation.unnormalised_log_weights;
  const double before = log_sum_exp(w);
  w = w + H;
  current_state->log_likelihood = current_state->log_likelihood + log_sum_exp(w) - before;
  if (k > 0)
  {
    ControlledStep &previous = this->twist_records[k - 1];
    previous.log_potential = previous.log_potential + generation.incremental_log_weights + H;
  }
  this->lookahead_values = H;
}

SMCOutput* SMCGeneric::controlled_pilot_run(const Parameters* conditioned_on_parameters)
{
  // (WS) the fit reads every generation of a pilot run: a filter or
  // sampler used as a factor compacts its runs, so not its pilot runs
  struct KeepRich { bool &flag; bool saved; KeepRich(bool &f) : flag(f), saved(f) { flag = false; } ~KeepRich() { flag = saved; } }
    keep_rich(this->compact_stored_output);
  std::unique_ptr<SMCOutput> run(new SMCOutput(this, this->lag, this->lag_proposed, ""));
  this->sequencer.reset();
  if (conditioned_on_parameters == NULL)
  {
    this->simulate_smc(run.get());
    this->evaluate_smc(run.get());
  }
  else
  {
    // (TW-S4) given the caller's parameters
    this->simulate_smc(run.get(), *conditioned_on_parameters);
    this->evaluate_smc(run.get(), *conditioned_on_parameters);
  }
  return run.release();
}

std::vector<ControlledStep> SMCGeneric::controlled_records(const SMCOutput &run, bool direct)
{
  if (direct)
    Rcpp::stop(this->who() + ": refine = \"direct\" is for particle filters (internal error).");
  return this->twist_records;
}

void SMCGeneric::controlled_set_number_of_particles(size_t n)
{
  if (n != this->number_of_particles)
    Rcpp::stop(this->who() + ": the number of particles cannot change between the iterations (internal error).");
}

void SMCGeneric::controlled_after_iterations()
{
  this->sequencer.reset();
}
}
