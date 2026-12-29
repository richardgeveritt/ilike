#include "plate_likelihood_estimator.h" // (tempering_permutation)
#include "hooks.h"
#include "density_likelihood_estimator.h"
#include "gaussian_density_estimator.h"
#include "density_likelihood_estimator_output.h"
#include "density_likelihood_estimator_worker.h"
#include "density_estimator.h"
#include "parameter_particle_simulator.h"
#include "sequential_density_likelihood_estimator_worker.h"
#include "independent_proposal_kernel.h"
#include "scoring_rule_density_estimator.h"
#include "forecast_simulator.h"
#include "custom_independent_proposal_kernel.h"
#include "data_simulator.h"
#include "pro_factors.h"
#include <typeinfo>
#include "block_poisson.h"
#include "density_estimator_output.h"
#include "utils.h"

namespace ilike
{
DensityLikelihoodEstimator::DensityLikelihoodEstimator()
:LikelihoodEstimator()
{
}

DensityLikelihoodEstimator::DensityLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                       size_t* seed_in,
                                                       Data* data_in,
                                                       const Parameters &algorithm_parameters_in,
                                                       size_t number_of_points_in,
                                                       bool smcfixed_flag_in,
                                                       DensityEstimator* density_estimator_in,
                                                       IndependentProposalKernel* proposal_in,
                                                       bool make_subsample_version_in,
                                                       bool store_output_in,
                                                       bool parallel_in,
                                                       size_t grain_size_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, algorithm_parameters_in, smcfixed_flag_in)
{
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  this->density_estimator.reset(density_estimator_in);
  if (make_subsample_version_in==true)
    this->subsample_density_estimator.reset(density_estimator_in->duplicate());
  else
    this->subsample_density_estimator.reset();
  this->proposal.reset(proposal_in);
  this->subsample_proposal.reset();
  this->number_of_points = number_of_points_in;
  
  this->store_output = store_output_in;
  
  // (there is no parallel worker for these estimators: parallel = true left
  // the worker unset, and the first simulation crashed R)
  if (parallel_in==TRUE)
    ilike::stop("parallel = true is not available for sl(…) or the scoring rules (energy_score, kernel_score, mmd): their simulations "
               "run one after another. Leave it out.");
  this->the_worker.reset(new SequentialDensityLikelihoodEstimatorWorker(this));
}

DensityLikelihoodEstimator::~DensityLikelihoodEstimator()
{
  this->density_estimator.reset();
  
  this->subsample_density_estimator.reset();
  
  this->the_worker.reset();
  
  this->proposal.reset();
  
  this->subsample_proposal.reset();
  
}

//Copy constructor for the DensityLikelihoodEstimator class.
DensityLikelihoodEstimator::DensityLikelihoodEstimator(const DensityLikelihoodEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void DensityLikelihoodEstimator::operator=(const DensityLikelihoodEstimator &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->density_estimator.reset();
  
  this->subsample_density_estimator.reset();
  
  this->the_worker.reset();
  
  this->proposal.reset();
  
  this->subsample_proposal.reset();

  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* DensityLikelihoodEstimator::duplicate() const
{
  return( new DensityLikelihoodEstimator(*this));
}

// (dev/efficiency.md, parallel sbi factors) simulators known to keep no state
// between simulations, and to draw only from the generator they are given
static bool simulates_without_state(const IndependentProposalKernel* simulator)
{
  if (simulator == NULL)
    return false;
  const std::type_info &kind = typeid(*simulator);
  if ((kind == typeid(CustomIndependentProposalKernel)) || (kind == typeid(ForecastSimulator)) ||
      (kind == typeid(DataSimulator)))
    return true;
  if (kind == typeid(CopiesSimulator))
    return simulates_without_state(static_cast<const CopiesSimulator*>(simulator)->get_inner());
  return false;
}

bool DensityLikelihoodEstimator::supports_parallel_copies() const
{
  return simulates_without_state(this->proposal.get()) &&
    ((this->subsample_proposal == NULL) || simulates_without_state(this->subsample_proposal.get()));
}

void DensityLikelihoodEstimator::make_copy(const DensityLikelihoodEstimator &another)
{
  if (another.density_estimator!=NULL)
    this->density_estimator.reset(another.density_estimator->duplicate());
  else
    this->density_estimator.reset();
  
  if (another.subsample_density_estimator!=NULL)
    this->subsample_density_estimator.reset(another.subsample_density_estimator->duplicate());
  else
    this->subsample_density_estimator.reset();
  
  if (another.the_worker!=NULL)
    this->the_worker.reset(another.the_worker->duplicate());
  else
    this->the_worker.reset();
  // (C2, bug found 2026-11-30) the copied worker pointed at the original
  // estimator, so the copy drew from the original's generator and seed
  // counter (and read freed memory once the original was gone), as SMC's
  // workers did before B29
  if (this->the_worker != NULL)
    this->the_worker->set_dle(this);
  
  if (another.proposal!=NULL)
    this->proposal.reset(another.proposal->independent_proposal_kernel_duplicate());
  else
    this->proposal.reset();
  // (C2) pointed at this copy's parameters, not the original's
  repoint_proposal_parameters(this->proposal.get(), &another.algorithm_parameters, &this->algorithm_parameters);
  
  if (another.subsample_proposal!=NULL)
    this->subsample_proposal.reset(another.subsample_proposal->independent_proposal_kernel_duplicate());
  else
    this->subsample_proposal.reset();
  
  this->store_output = another.store_output;

  this->number_of_points = another.number_of_points;
  
  this->variables = another.variables;
  // (GB4) data tempering of a prequential rule (missing from the copy until GB6)
  this->tempering_variable = another.tempering_variable;
  this->tempering_anneal = another.tempering_anneal;
  // (GB6) the block-Poisson estimate's settings
  this->block_poisson = another.block_poisson;
  this->block_poisson_blocks = another.block_poisson_blocks;
  this->block_poisson_pilots = another.block_poisson_pilots;
  this->block_poisson_mean = another.block_poisson_mean;
  this->block_poisson_correlated = another.block_poisson_correlated;
  // (dev/efficiency.md, parallel sbi factors) the layout of the outputs'
  // records, found by setup or by the first outputs, so that a copy's outputs
  // make records of the same size as the original's (the values waiting to
  // be written stay with the original)
  this->gradient_record_variables = another.gradient_record_variables;
  this->gradient_record_sizes = another.gradient_record_sizes;
  this->gradient_record_size = another.gradient_record_size;
  this->point_columns = another.point_columns;
  this->term_columns = another.term_columns;
  this->writing_final_generation = another.writing_final_generation;
  this->simulation_rows = another.simulation_rows;
  this->simulation_columns = another.simulation_columns;
  this->noise_columns = another.noise_columns;
  this->simulation_variable_sizes = another.simulation_variable_sizes;
}

// double DensityLikelihoodEstimator::estimate_log_likelihood(const List &inputs,
//                                                          const List &auxiliary_variables) const
// {
//   return this->func(inputs,this->observed_data);
// }

LikelihoodEstimatorOutput* DensityLikelihoodEstimator::initialise()
{
  return new DensityLikelihoodEstimatorOutput(this,
                                              this->density_estimator.get(),
                                              this->subsample_density_estimator.get(),
                                              this->store_output);
}

LikelihoodEstimatorOutput* DensityLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return new DensityLikelihoodEstimatorOutput(this,
                                              this->density_estimator.get(),
                                              this->subsample_density_estimator.get(),
                                              this->store_output);
}

void DensityLikelihoodEstimator::setup()
{
  this->variables = this->proposal->independent_simulate(*this->rng).get_vector_variables();
}

void DensityLikelihoodEstimator::setup(const Parameters &parameters)
{
  this->variables = this->proposal->independent_simulate(*this->rng,
                                                         parameters).get_vector_variables();
  // (generalised-bayes.md GB4-R) a forecast with a gradient keeps, with each
  // record, the gradient of its rows wholly in, for the model's parameters
  this->gradient_record_variables.clear();
  this->gradient_record_sizes.clear();
  this->gradient_record_size = 0;
  if (this->draws_rows_when_in() && this->density_estimator->has_generator_jacobian())
    for (const std::string &name : parameters.get_vector_variables())
    {
      if ((name.compare(0, 6, "ilike_") == 0) || (name == this->tempering_variable))
        continue;
      this->gradient_record_variables.push_back(name);
      this->gradient_record_sizes.push_back(parameters[name].n_elem);
      this->gradient_record_size += parameters[name].n_elem;
    }
}

void DensityLikelihoodEstimator::specific_change_data(Data* new_data)
{
}

double DensityLikelihoodEstimator::predictive_loss(const std::vector<Parameters> &particles,
                                                   const arma::colvec &normalised_log_weights,
                                                   size_t points_per_particle,
                                                   RandomNumberGenerator &rng,
                                                   const Data &test) const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  if (rule == NULL)
    ilike::stop("a predictive score is for a factor with a scoring rule (energy_score, kernel_score or mmd).");
  if (particles.size() != normalised_log_weights.n_elem)
    ilike::stop("a predictive score: one weight per particle is needed.");
  if (points_per_particle < 1)
    ilike::stop("a predictive score: at least one simulation per particle is needed.");
  // (generalised-bayes.md GB-19 S3b2) with covariates the simulations are
  // whole data sets at the test data's covariates, by a copy of the
  // simulator given the test data
  Data test_data = test;
  std::unique_ptr<IndependentProposalKernel> test_simulator;
  if (rule->has_covariate_rows())
  {
    test_simulator.reset(this->proposal->independent_proposal_kernel_duplicate());
    test_simulator->set_data(&test_data);
  }
  const IndependentProposalKernel* simulator = test_simulator ? test_simulator.get() : this->proposal.get();
  std::vector<Parameters> pooled;
  pooled.reserve(particles.size()*points_per_particle);
  std::vector<double> weights;
  weights.reserve(particles.size()*points_per_particle);
  const double top = normalised_log_weights.max();
  for (size_t k = 0; k < particles.size(); ++k)
  {
    const double w = std::exp(normalised_log_weights(k) - top);
    if (!(w > 0.0))
      continue;
    std::vector<Parameters> points;
    simulator->independent_simulate_many(rng, particles[k], points_per_particle, points);
    for (Parameters &point : points)
    {
      pooled.push_back(point);
      weights.push_back(w/double(points_per_particle));
    }
  }
  arma::colvec v(weights);
  v = v/arma::accu(v);
  arma::mat x = vector_of_parameters_to_mat(rule->get_variables(), pooled);
  // the rule with the training data's bandwidth, and (mmd) the test
  // observations' own term
  ScoringRuleDensityEstimator on_test(*rule);
  on_test.prepare(test);
  const arma::mat y = on_test.observation_rows(test);
  if (!rule->has_covariate_rows())
    return on_test.loss_of(x, v, y);
  // (GB-19 S3b2) each test row against its own predictive: row t of the
  // pooled simulations (element (t, c) of a simulation at t + c * rows)
  const arma::uword terms = y.n_rows, d = y.n_cols;
  const arma::uword stride = on_test.row_stride(x, y), offset = stride - terms;
  double total = 0.0;
  arma::mat forecasts(x.n_rows, d);
  for (arma::uword t = 0; t < terms; ++t)
  {
    for (arma::uword c = 0; c < d; ++c)
      forecasts.col(c) = x.col(offset + t + c*stride);
    total += on_test.loss_of(forecasts, v, y.row(t));
  }
  return total;
}

bool DensityLikelihoodEstimator::gradient_available(const std::string &variable) const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  if (rule != NULL)
    return rule->has_gradient() && !this->block_poisson;
  // (generalised-bayes.md GB-19 S2) a synthetic likelihood through a generator
  const GaussianDensityEstimator* gaussian = dynamic_cast<const GaussianDensityEstimator*>(this->density_estimator.get());
  return (gaussian != NULL) && gaussian->has_generator_jacobian() && !gaussian->get_unbiased(); // (S3b1: or given the data)
}

// (GB-19 S2) a generator's simulator and Jacobian and the summaries' Jacobian
void DensityLikelihoodEstimator::set_simulation_functions(GeneratorJacobianPtr generator_jacobian_in, SummaryJacobianPtr summary_jacobian_in,
                                                          SimulateModelPtr generator_simulate_in)
{
  if (this->density_estimator)
    this->density_estimator->set_simulation_functions(generator_jacobian_in, summary_jacobian_in, generator_simulate_in);
  if (this->subsample_density_estimator)
    this->subsample_density_estimator->set_simulation_functions(generator_jacobian_in, summary_jacobian_in, generator_simulate_in);
}

// (generalised-bayes.md GB-21) a generator's reverse-mode vector-Jacobian product
void DensityLikelihoodEstimator::set_generator_vjp(GeneratorVJPPtr vjp_in)
{
  if (this->density_estimator)
    this->density_estimator->set_generator_vjp(vjp_in);
  if (this->subsample_density_estimator)
    this->subsample_density_estimator->set_generator_vjp(vjp_in);
}

// (GB-19 S3) a generator given the data (covariates): its Jacobian and
// simulator, and (S3b1) the summaries' Jacobian
void DensityLikelihoodEstimator::set_simulation_given_data(std::shared_ptr<const SimulationGivenData> given_in,
                                                           SummaryJacobianPtr summary_jacobian_in)
{
  if (this->density_estimator)
    this->density_estimator->set_simulation_given_data(given_in, summary_jacobian_in);
  if (this->subsample_density_estimator)
    this->subsample_density_estimator->set_simulation_given_data(given_in, summary_jacobian_in);
}

void DensityLikelihoodEstimator::set_data_tempering(const std::string &variable_in, bool anneal_in, bool random_order_in, size_t seed_in)
{
  ScoringRuleDensityEstimator* rule = dynamic_cast<ScoringRuleDensityEstimator*>(this->density_estimator.get());
  if (rule == NULL)
    ilike::stop("data tempering takes in the observations of a scoring rule (sbi(energy_score | kernel_score | mmd(…), …)), not "
               "those of another simulation-based likelihood.");
  if (this->block_poisson)
    ilike::stop("data tempering of a debiased scoring rule (debias = block_poisson(…)) is not available.");
  // (GB11) a rule that is not prequential takes in its observations in a
  // random order (the same permutation as a plate's, from the seed) or as given
  // (GB4-M) a rule scored row by row too: each term conditions on observed
  // data only, so the sum does not depend on the order the terms enter in
  if (random_order_in)
    rule->set_tempering_order(tempering_permutation(rule->number_of_terms(*this->data), seed_in));
  this->tempering_variable = variable_in;
  this->tempering_anneal = anneal_in;
  this->smcfixed_flag = false; // (the value changes along the sequence, from the same simulations)
}

void DensityLikelihoodEstimator::tempering_point(const Parameters &parameters, size_t terms, long &k, double &r) const
{
  double phi = parameters[this->tempering_variable](0);
  if (!(phi > 0.0))
    phi = 0.0;
  if (phi > 1.0)
    phi = 1.0;
  const double x = double(terms)*phi;
  r = 0.0;
  if (this->tempering_anneal)
  {
    k = long(std::floor(x));
    if (k >= long(terms))
      k = long(terms);
    else
      r = x - double(k);
  }
  else
  {
    k = long(std::ceil(x));
    if (k > long(terms))
      k = long(terms);
  }
}

bool DensityLikelihoodEstimator::draws_rows_when_in() const
{
  if (!this->is_data_tempered() || this->block_poisson)
    return false;
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  return (rule != NULL) && rule->is_prequential() && !rule->has_covariate_rows() &&
         (dynamic_cast<const ForecastSimulator*>(this->proposal.get()) != NULL);
}

void DensityLikelihoodEstimator::set_block_poisson(size_t blocks_in, double mean_in, size_t pilots_in, bool correlated_in)
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  // (generalised-bayes.md GB-19 S3b2) a rule scored row by row with
  // covariates is debiased as any other: each estimate of the loss is the sum
  // of the rows' losses from a fresh batch of whole data sets
  if ((rule == NULL) || (rule->is_prequential() && !rule->has_covariate_rows()))
    ilike::stop("debias = block_poisson(…) is for a scoring rule (energy_score, kernel_score or mmd) that is not prequential.");
  if ((blocks_in < 1) || !(mean_in > 0.0) || (pilots_in < 1))
    ilike::stop("debias = block_poisson(blocks, mean, pilots): blocks >= 1, mean > 0 and pilots >= 1.");
  this->block_poisson = true;
  this->block_poisson_blocks = blocks_in;
  this->block_poisson_mean = mean_in;
  this->block_poisson_pilots = pilots_in;
  this->block_poisson_correlated = correlated_in;
}

double DensityLikelihoodEstimator::block_poisson_log_estimate(const Parameters &parameters, std::vector<uint64_t> &seeds,
                                                              bool &refresh_one, double &sign) const
{
  const size_t L = this->block_poisson_blocks;
  block_poisson_seeds(seeds, refresh_one, L + 1, *this->rng);
  // one estimate of X = rate * loss, from number_of_points fresh simulations
  auto estimate = [&](RandomNumberGenerator &generator) -> double {
    std::vector<Parameters> points;
    points.reserve(this->number_of_points);
    this->proposal->independent_simulate_many(generator, parameters, this->number_of_points, points);
    std::unique_ptr<DensityEstimatorOutput> fitted(this->density_estimator->initialise());
    fitted->fit(points);
    return -fitted->evaluate(*this->data);
  };
  // the lower point, from the pilots (their own seed)
  RandomNumberGenerator pilot(*this->rng);
  pilot.seed(seeds[L]);
  arma::colvec pilots(this->block_poisson_pilots);
  for (size_t r = 0; r < this->block_poisson_pilots; ++r)
    pilots(r) = estimate(pilot);
  if (!pilots.is_finite())
  {
    sign = 1.0;
    return -arma::datum::inf;
  }
  const double lower = -arma::mean(pilots) - this->block_poisson_mean*double(L);
  // the blocks' estimates
  std::vector<std::vector<double>> x(L);
  for (size_t l = 0; l < L; ++l)
  {
    RandomNumberGenerator block(*this->rng);
    block.seed(seeds[l]);
    int chi = rpois(block, this->block_poisson_mean);
    for (int h = 0; h < chi; ++h)
      x[l].push_back(estimate(block));
  }
  return block_poisson_log_abs(x, this->block_poisson_mean, lower, sign);
}

}
