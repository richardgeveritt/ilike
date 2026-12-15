#include "density_likelihood_estimator.h"
#include "density_likelihood_estimator_output.h"
#include "density_likelihood_estimator_worker.h"
#include "density_estimator.h"
#include "parameter_particle_simulator.h"
#include "sequential_density_likelihood_estimator_worker.h"
#include "independent_proposal_kernel.h"
#include "scoring_rule_density_estimator.h"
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
  
  if (parallel_in==TRUE)
  {
  }
  else
  {
    this->the_worker.reset(new SequentialDensityLikelihoodEstimatorWorker(this));
  }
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
    Rcpp::stop("a predictive score is for a factor with a scoring rule (energy_score, kernel_score or mmd).");
  if (particles.size() != normalised_log_weights.n_elem)
    Rcpp::stop("a predictive score: one weight per particle is needed.");
  if (points_per_particle < 1)
    Rcpp::stop("a predictive score: at least one simulation per particle is needed.");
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
    this->proposal->independent_simulate_many(rng, particles[k], points_per_particle, points);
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
  return on_test.loss_of(x, v, on_test.observation_rows(test));
}

bool DensityLikelihoodEstimator::gradient_available(const std::string &variable) const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  return (rule != NULL) && rule->has_gradient();
}

void DensityLikelihoodEstimator::set_data_tempering(const std::string &variable_in, bool anneal_in)
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->density_estimator.get());
  if ((rule == NULL) || !rule->is_prequential())
    Rcpp::stop("data tempering takes in the terms of a prequential scoring rule (sbi(…, forecast = …)), not those of "
               "another simulation-based likelihood.");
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

}
