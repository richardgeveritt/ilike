#include "dc_likelihood_estimator.h"
#include "hooks.h"
#include "dc_smc.h"

namespace ilike
{

DCLikelihoodEstimator::DCLikelihoodEstimator()
  :LikelihoodEstimator()
{
}

DCLikelihoodEstimator::DCLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                             const RecipeValue &model_in, const RecipeValue &parameters_in,
                                             const Parameters &algorithm_parameters_in, size_t number_of_particles_in,
                                             const RecipeValue &mcmc_termination_in, const RecipeValue &mcmc_weights_in,
                                             const RecipeValue &smc_sequencer_method_in, const RecipeValue &adaptive_target_in,
                                             bool parallel_in, size_t number_of_threads_in, size_t grain_size_in)
  :LikelihoodEstimator(rng_in, seed_in, data_in, algorithm_parameters_in, false)
{
  this->model = model_in;
  this->parameters = parameters_in;
  this->algorithm_parameters = algorithm_parameters_in;
  this->number_of_particles = number_of_particles_in;
  this->mcmc_termination = mcmc_termination_in;
  this->mcmc_weights = mcmc_weights_in;
  this->smc_sequencer_method = smc_sequencer_method_in;
  this->adaptive_target = adaptive_target_in;
  this->parallel = parallel_in;
  this->number_of_threads = number_of_threads_in;
  this->grain_size = grain_size_in;
}

DCLikelihoodEstimator::~DCLikelihoodEstimator()
{
}

DCLikelihoodEstimator::DCLikelihoodEstimator(const DCLikelihoodEstimator &another)
  :LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void DCLikelihoodEstimator::operator=(const DCLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* DCLikelihoodEstimator::duplicate() const
{
  return new DCLikelihoodEstimator(*this);
}

void DCLikelihoodEstimator::make_copy(const DCLikelihoodEstimator &another)
{
  this->model = another.model;
  this->parameters = another.parameters;
  this->algorithm_parameters = another.algorithm_parameters;
  this->number_of_particles = another.number_of_particles;
  this->mcmc_termination = another.mcmc_termination;
  this->mcmc_weights = another.mcmc_weights;
  this->smc_sequencer_method = another.smc_sequencer_method;
  this->adaptive_target = another.adaptive_target;
  this->parallel = another.parallel;
  this->number_of_threads = another.number_of_threads;
  this->grain_size = another.grain_size;
  this->the_tree.reset(); // (a copy makes its own, with its own data and stream)
}

LikelihoodEstimatorOutput* DCLikelihoodEstimator::initialise()
{
  return new DCLikelihoodEstimatorOutput(this);
}

LikelihoodEstimatorOutput* DCLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return new DCLikelihoodEstimatorOutput(this);
}

void DCLikelihoodEstimator::setup()
{
}

void DCLikelihoodEstimator::setup(const Parameters &parameters)
{
}

void DCLikelihoodEstimator::specific_change_data(Data* new_data)
{
  this->the_tree.reset();
}

DCSMC* DCLikelihoodEstimator::tree()
{
  if (!this->the_tree)
  {
    this->the_tree.reset(new DCSMC(this->rng, this->seed, this->data, this->model, this->parameters, this->algorithm_parameters,
                                   this->number_of_particles, this->mcmc_termination, this->mcmc_weights,
                                   this->smc_sequencer_method, this->adaptive_target));
    // (fewer draws of u's prior: the fits are made afresh at each theta)
    this->the_tree->set_fit_draws(200);
    this->the_tree->set_parallel(this->parallel, this->number_of_threads, this->grain_size);
  }
  return this->the_tree.get();
}

double DCLikelihoodEstimator::estimate_once(const Parameters &parameters)
{
  // (the run's seed, from the estimator's counter, advanced once per estimate. A
  // node's stream is seeded from the run's seed plus the node's number, so the
  // counter is mixed first (splitmix64): with the counter itself, node k of one
  // estimate had the random numbers of node k + 1 of the estimate before)
  uint64_t mixed = uint64_t(*this->seed) + 0x9E3779B97F4A7C15ULL;
  mixed = (mixed ^ (mixed >> 30))*0xBF58476D1CE4E5B9ULL;
  mixed = (mixed ^ (mixed >> 27))*0x94D049BB133111EBULL;
  const size_t run_seed = size_t(mixed ^ (mixed >> 31));
  *this->seed = *this->seed + 1;
  return this->tree()->log_evidence(run_seed, parameters);
}

DCLikelihoodEstimatorOutput::DCLikelihoodEstimatorOutput()
  :LikelihoodEstimatorOutput()
{
}

DCLikelihoodEstimatorOutput::DCLikelihoodEstimatorOutput(DCLikelihoodEstimator* estimator_in)
  :LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
}

DCLikelihoodEstimatorOutput::~DCLikelihoodEstimatorOutput()
{
}

DCLikelihoodEstimatorOutput::DCLikelihoodEstimatorOutput(const DCLikelihoodEstimatorOutput &another)
  :LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void DCLikelihoodEstimatorOutput::operator=(const DCLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* DCLikelihoodEstimatorOutput::duplicate() const
{
  return new DCLikelihoodEstimatorOutput(*this);
}

void DCLikelihoodEstimatorOutput::make_copy(const DCLikelihoodEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->estimate = another.estimate;
  this->simulated = another.simulated;
}

// (without the outer parameters the tree cannot run: the estimate is made
// when it is first evaluated, given them)
void DCLikelihoodEstimatorOutput::simulate()
{
  this->simulated = false;
}

// the estimate: the tree run given the parameters (its random numbers from the
// estimator's seed counter, recorded as an SMC's are)
void DCLikelihoodEstimatorOutput::simulate(const Parameters &parameters)
{
  this->begin_draw(this->estimator->get_seed_pointer());
  this->estimate = this->estimator->estimate_once(parameters);
  this->simulated = true;
  this->end_draw(this->estimator->get_seed_pointer());
}

void DCLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (!this->simulated)
    this->simulate(parameters);
}

void DCLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (!this->simulated)
    this->simulate(parameters);
  this->log_likelihood = this->estimate;
}

void DCLikelihoodEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("integrate … with smc(…, tree = …): subsampling is not available.");
}

void DCLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("integrate … with smc(…, tree = …): subsampling is not available.");
}

void DCLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("integrate … with smc(…, tree = …): subsampling is not available.");
}

LikelihoodEstimator* DCLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat DCLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("integrate … with smc(…, tree = …): the estimate has no gradient; use moves without gradients (e.g. metropolis).");
}

arma::mat DCLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("integrate … with smc(…, tree = …): the estimate has no gradient; use moves without gradients (e.g. metropolis).");
}

void DCLikelihoodEstimatorOutput::print(std::ostream &os) const
{
  os << "divide-and-conquer SMC estimate " << this->estimate << std::endl;
}

}
