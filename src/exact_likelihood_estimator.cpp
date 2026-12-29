#include "proposal_kernel.h"
#include "hooks.h"
#include "exact_likelihood_estimator.h"
#include "exact_likelihood_estimator_output.h"
#include "independent_proposal_kernel.h"
#include "distribution_factor.h"
#include "likelihood_factor.h"
#include "custom_distribution_factor.h"
#include "custom_likelihood_factor.h"

namespace ilike
{
ExactLikelihoodEstimator::ExactLikelihoodEstimator()
:LikelihoodEstimator()
{
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   EvaluateLogLikelihoodPtr llhd_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_likelihood_factors.emplace_back(new CustomLikelihoodFactor(llhd_in,
                                                                          data_in));
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   EvaluateLogDistributionPtr dist_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_distribution_factors.emplace_back(new CustomDistributionFactor(dist_in));
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   DistributionFactor* dist_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_distribution_factors.emplace_back(dist_in);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  // takes ownership
  this->numerator_distribution_factors.clear();
  for (auto i=numerator_distribution_factors_in.begin(); i!=numerator_distribution_factors_in.end(); ++i)
    this->numerator_distribution_factors.emplace_back(*i);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   LikelihoodFactor* llhd_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_likelihood_factors.emplace_back(llhd_in);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  // takes ownership
  this->numerator_likelihood_factors.clear();
  for (auto i=numerator_likelihood_factors_in.begin(); i!=numerator_likelihood_factors_in.end(); ++i)
    this->numerator_likelihood_factors.emplace_back(*i);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                                                   const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  // takes ownership
  this->numerator_distribution_factors.clear();
  for (auto i=numerator_distribution_factors_in.begin(); i!=numerator_distribution_factors_in.end(); ++i)
    this->numerator_distribution_factors.emplace_back(*i);
  // takes ownership
  this->numerator_likelihood_factors.clear();
  for (auto i=numerator_likelihood_factors_in.begin(); i!=numerator_likelihood_factors_in.end(); ++i)
    this->numerator_likelihood_factors.emplace_back(*i);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                                                   const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                                                   const std::vector<ProposalKernel*> &numerator_likelihood_proposals_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  // takes ownership
  this->numerator_distribution_factors.clear();
  for (auto i=numerator_distribution_factors_in.begin(); i!=numerator_distribution_factors_in.end(); ++i)
    this->numerator_distribution_factors.emplace_back(*i);
  // takes ownership
  this->numerator_likelihood_factors.clear();
  for (auto i=numerator_likelihood_factors_in.begin(); i!=numerator_likelihood_factors_in.end(); ++i)
    this->numerator_likelihood_factors.emplace_back(*i);
  this->numerator_likelihood_proposals = numerator_likelihood_proposals_in;
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   IndependentProposalKernel* dist_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_proposals.push_back(dist_in);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   ProposalKernel* dist_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_likelihood_proposals.push_back(dist_in);
}

ExactLikelihoodEstimator::ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   EvaluateLogDistributionPtr prior_in,
                                                   EvaluateLogLikelihoodPtr llhd_in,
                                                   bool smcfixed_flag_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->numerator_likelihood_factors.emplace_back(new CustomLikelihoodFactor(llhd_in,
                                                                          data_in));
  
  this->numerator_distribution_factors.emplace_back(new CustomDistributionFactor(prior_in));
}

ExactLikelihoodEstimator::~ExactLikelihoodEstimator()
{
  
}

//Copy constructor for the ExactLikelihoodEstimator class.
ExactLikelihoodEstimator::ExactLikelihoodEstimator(const ExactLikelihoodEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void ExactLikelihoodEstimator::operator=(const ExactLikelihoodEstimator &another)
{
  if(this == &another){ //if a==a
    return;
  }
  this->numerator_distribution_factors.clear();
  this->numerator_likelihood_factors.clear();
  
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* ExactLikelihoodEstimator::duplicate() const
{
  return( new ExactLikelihoodEstimator(*this));
}

void ExactLikelihoodEstimator::make_copy(const ExactLikelihoodEstimator &another)
{
  this->numerator_distribution_factors.resize(0);
  this->numerator_distribution_factors.reserve(another.numerator_distribution_factors.size());
  // B30: iterate over another's factors (the loop used to stop at this
  // object's own end, so it read past the end of another's vector)
  for (auto i=another.numerator_distribution_factors.begin();
       i!=another.numerator_distribution_factors.end();
       ++i)
  {
    if (*i!=NULL)
      this->numerator_distribution_factors.emplace_back((*i)->distribution_factor_duplicate());
    else
      this->numerator_distribution_factors.emplace_back(nullptr);
  }
  
  this->numerator_likelihood_factors.resize(0);
  this->numerator_likelihood_factors.reserve(another.numerator_likelihood_factors.size());
  // B30: iterate over another's factors (the loop used to stop at this
  // object's own end, so it read past the end of another's vector)
  for (auto i=another.numerator_likelihood_factors.begin();
       i!=another.numerator_likelihood_factors.end();
       ++i)
  {
    if (*i!=NULL)
      this->numerator_likelihood_factors.emplace_back((*i)->likelihood_factor_duplicate());
    else
      this->numerator_likelihood_factors.emplace_back(nullptr);
  }
  
  this->numerator_proposals = another.numerator_proposals;
  this->numerator_likelihood_proposals = another.numerator_likelihood_proposals;
  
}

// double ExactLikelihoodEstimator::estimate_log_likelihood(const List &inputs,
//                                                          const List &auxiliary_variables) const
// {
//   return this->func(inputs,this->observed_data);
// }

LikelihoodEstimatorOutput* ExactLikelihoodEstimator::initialise()
{
  return new ExactLikelihoodEstimatorOutput(this);
}

LikelihoodEstimatorOutput* ExactLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return new ExactLikelihoodEstimatorOutput(this);
}

void ExactLikelihoodEstimator::setup()
{
  
}

void ExactLikelihoodEstimator::setup(const Parameters &parameters)
{
  
}

double ExactLikelihoodEstimator::evaluate(const Parameters &parameters) const
{
  double result = 0.0;
  
  for (auto i=this->numerator_distribution_factors.begin();
       i!=this->numerator_distribution_factors.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate(parameters);
    }
  }
  
  for (auto i=this->numerator_likelihood_factors.begin();
       i!=this->numerator_likelihood_factors.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate(parameters);
    }
  }
  
  for (auto i=this->numerator_proposals.begin();
       i!=this->numerator_proposals.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate_independent_kernel(parameters);
    }
  }
  
  for (auto i=this->numerator_likelihood_proposals.begin();
       i!=this->numerator_likelihood_proposals.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate_kernel(*this->current_data,
                                              parameters);
    }
  }
  
  return result;
}

double ExactLikelihoodEstimator::subsample_evaluate(const Parameters &parameters) const
{
  double result = 0.0;
  
  for (auto i=this->numerator_distribution_factors.begin();
       i!=this->numerator_distribution_factors.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate(parameters);
    }
  }
  
  for (auto i=this->numerator_likelihood_factors.begin();
       i!=this->numerator_likelihood_factors.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      (*i)->set_data(this->subsampler->small_data.get());
      result = result + this->subsampler->ratio*(*i)->evaluate(parameters);
      (*i)->set_data(this->data);
    }
  }
  
  for (auto i=this->numerator_proposals.begin();
       i!=this->numerator_proposals.end();
       ++i)
  {
    if (result!=-arma::datum::inf)
    {
      result = result + (*i)->evaluate_independent_kernel(parameters);
    }
  }
  
  return result;
}

arma::mat ExactLikelihoodEstimator::evaluate_gradient(const std::string &variable,
                                                      const Parameters &parameters) const
{
  
  arma::mat parameter = parameters[variable];
  arma::mat result(parameter.n_rows,parameter.n_cols);
  result.fill(0.0);
  
  for (auto i=this->numerator_distribution_factors.begin();
       i!=this->numerator_distribution_factors.end();
       ++i)
  {
    result = result + (*i)->evaluate_gradient(variable,
                                              parameters);
  }
  
  for (auto i=this->numerator_likelihood_factors.begin();
       i!=this->numerator_likelihood_factors.end();
       ++i)
  {
    result = result + (*i)->evaluate_gradient(variable,
                                              parameters);
  }
  
  for (auto i=this->numerator_proposals.begin();
       i!=this->numerator_proposals.end();
       ++i)
  {
    result = result + (*i)->independent_gradient_of_log(variable,
                                                        parameters);
  }
  
  // (C375) a measurement that is a kernel (a linear or nonlinear Gaussian data
  // model): its gradient in the variable on its conditioned side (it was left
  // out before, adding zero silently)
  for (auto i=this->numerator_likelihood_proposals.begin();
       i!=this->numerator_likelihood_proposals.end();
       ++i)
  {
    if (!(*i)->has_parameter_gradient(variable))
      ilike::stop("The gradient in " + variable + " of a Gaussian data model (linear_gaussian or nonlinear_gaussian) is not "
                 "available: write its matrix, function and covariance in C++ as templates on the number type, or use "
                 "moves that do not need gradients.");
    result = result + (*i)->parameter_gradient_of_log(variable, *this->current_data, parameters);
  }
  
  return result;
}

arma::mat ExactLikelihoodEstimator::evaluate_second_gradient(const std::string &variable1,
                                                             const std::string &variable2,
                                                             const Parameters &parameters) const
{
  // (C559) the directional request (variable2 "ilike_direction:x", one
  // column): only to the factors whose second derivatives understand it;
  // the others give their block in x, times the direction (exactly)
  const bool directional = (variable2.compare(0, 16, "ilike_direction:") == 0);
  // (I4) the third-derivative request (variable2 "ilike_third:z", one
  // column): only factors that have them; the others are refused
  const bool third = (variable2.compare(0, 12, "ilike_third:") == 0);
  const std::string real2 = directional ? variable2.substr(16) : variable2;
  arma::mat result(parameters[variable1].n_elem, (directional || third) ? 1 : parameters[variable2].n_elem, arma::fill::zeros);
  auto add = [&](const Factor* factor) {
    if (third)
    {
      if (!factor->has_third_gradient())
        ilike::stop("third derivatives are not available for this factor (only for model statements whose code ilike generates).");
      result = result + factor->evaluate_second_gradient(variable1, variable2, parameters);
    }
    else if (!directional || factor->has_directional_second_gradient())
      result = result + factor->evaluate_second_gradient(variable1, variable2, parameters);
    else
      result = result + factor->evaluate_second_gradient(variable1, real2, parameters)*arma::vectorise(parameters[variable2]);
  };
  for (const auto &factor : this->numerator_distribution_factors)
    add(factor.get());
  for (const auto &factor : this->numerator_likelihood_factors)
    add(factor.get());
  if (!this->numerator_proposals.empty() || !this->numerator_likelihood_proposals.empty())
    ilike::stop("Second derivatives (a Hessian) are not available for a factor that is a proposal or a Gaussian data model.");
  return result;
}

bool ExactLikelihoodEstimator::gradient_available(const std::string &variable) const
{
  for (const auto &factor : this->numerator_distribution_factors)
    if (!factor->gradient_available(variable))
      return false;
  for (const auto &factor : this->numerator_likelihood_factors)
    if (!factor->gradient_available(variable))
      return false;
  // (MIS-3 extras) a proposal as a factor (the annealed path's q^(1 - p)):
  // when it has its gradient written
  for (const IndependentProposalKernel* proposal : this->numerator_proposals)
    if (!proposal->independent_gradient_available(variable))
      return false;
  for (const ProposalKernel* kernel : this->numerator_likelihood_proposals)
    if (!kernel->has_parameter_gradient(variable))
      return false;
  return true;
}

bool ExactLikelihoodEstimator::gives_gradient() const
{
  for (const IndependentProposalKernel* proposal : this->numerator_proposals)
    if (!proposal->gives_independent_gradient())
      return false;
  return true;
}

arma::mat ExactLikelihoodEstimator::subsample_evaluate_gradient(const std::string &variable,
                                                                const Parameters &parameters) const
{
  
  arma::mat parameter = parameters[variable];
  arma::mat result(parameter.n_rows,parameter.n_cols);
  result.fill(0);
  
  for (auto i=this->numerator_distribution_factors.begin();
       i!=this->numerator_distribution_factors.end();
       ++i)
  {
    result = result + (*i)->evaluate_gradient(variable,
                                              parameters);
  }
  
  for (auto i=this->numerator_likelihood_factors.begin();
       i!=this->numerator_likelihood_factors.end();
       ++i)
  {
    (*i)->set_data(this->subsampler->small_data.get());
    result = result + (*i)->evaluate_gradient(variable,
                                              parameters);
    (*i)->set_data(this->data);
  }
  
  for (auto i=this->numerator_proposals.begin();
       i!=this->numerator_proposals.end();
       ++i)
  {
    result = result + (*i)->subsample_independent_gradient_of_log(variable,
                                                                  parameters);
  }
  
  return result;
}

void ExactLikelihoodEstimator::specific_change_data(Data* new_data)
{
  for (auto i=this->numerator_likelihood_factors.begin();
       i!=this->numerator_likelihood_factors.end();
       ++i)
  {
    (*i)->set_data(new_data);
  }
}


double ExactLikelihoodEstimator::log_maximum(const Parameters &parameters) const
{
  if (!this->numerator_distribution_factors.empty() || !this->numerator_proposals.empty())
    return arma::datum::inf;
  double output = 0.0;
  for (const auto &factor : this->numerator_likelihood_factors)
    output = output + factor->log_maximum(parameters);
  for (const ProposalKernel* proposal : this->numerator_likelihood_proposals)
    output = output + proposal->log_density_maximum(parameters);
  return output;
}
}
