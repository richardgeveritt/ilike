#include <iterator>
#include "composite_independent_proposal_kernel.h"
#include "smc_adaptor.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "mcmc_adaptor.h"
#include "particle.h"
#include "transform.h"

namespace ilike
{
CompositeIndependentProposalKernel::CompositeIndependentProposalKernel()
:IndependentProposalKernel()
{
}

CompositeIndependentProposalKernel::~CompositeIndependentProposalKernel()
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
}

CompositeIndependentProposalKernel::CompositeIndependentProposalKernel(const std::vector<IndependentProposalKernel*> &all_kernels_in)
:IndependentProposalKernel()
{
  this->all_kernels.reserve(all_kernels_in.size());
  for (auto k : all_kernels_in)
    this->all_kernels.emplace_back(k);
}

CompositeIndependentProposalKernel::CompositeIndependentProposalKernel(const CompositeIndependentProposalKernel &another)
:IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void CompositeIndependentProposalKernel::operator=(const CompositeIndependentProposalKernel &another)
{
  if(this == &another)
    return;
  
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  this->all_kernels.clear();
  
  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* CompositeIndependentProposalKernel::duplicate() const
{
  return( new CompositeIndependentProposalKernel(*this));
}

ProposalKernel* CompositeIndependentProposalKernel::proposal_kernel_duplicate() const
{
  return( new CompositeIndependentProposalKernel(*this));
}

IndependentProposalKernel* CompositeIndependentProposalKernel::independent_proposal_kernel_duplicate() const
{
  return( new CompositeIndependentProposalKernel(*this));
}

void CompositeIndependentProposalKernel::make_copy(const CompositeIndependentProposalKernel &another)
{
  for (auto i=another.all_kernels.begin();
       i!=another.all_kernels.end();
       ++i)
  {
    if (*i!=NULL)
      this->all_kernels.emplace_back((*i)->independent_proposal_kernel_duplicate());
    else
      this->all_kernels.emplace_back();
  }
}

double CompositeIndependentProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  double output = 0.0;
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    output = output + (*i)->evaluate_independent_kernel(proposed_particle);
  }
  return output;
}

double CompositeIndependentProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // no difference since size of data set does not impact on proposal
  return this->evaluate_independent_kernel(proposed_particle);
}

Parameters CompositeIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  Particle output;
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->independent_simulate(rng,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeIndependentProposalKernel::independent_simulate(RandomNumberGenerator &rng,
                                                                    const Parameters &conditioned_on_parameters) const
{
  Particle output;
  output.parameters.merge(conditioned_on_parameters);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->independent_simulate(rng,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  Particle output;
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_independent_simulate(rng,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                              const Parameters &conditioned_on_parameters) const
{
  Particle output;
  output.parameters.merge(conditioned_on_parameters);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_independent_simulate(rng,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                              const std::string &variable) const
{
  Particle output;
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_independent_simulate(rng,variable,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeIndependentProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                                              const std::string &variable,
                                                                              const Parameters &conditioned_on_parameters) const
{
  Particle output;
  output.parameters.merge(conditioned_on_parameters);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_independent_simulate(rng,variable,output.parameters);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

arma::mat CompositeIndependentProposalKernel::independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  // the parts are independent, so their log densities add; a part gives zero
  // for a variable that is not its own
  arma::mat gradient(arma::size(proposed_particle[variable]), arma::fill::zeros);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    gradient = gradient + (*i)->independent_gradient_of_log(variable, proposed_particle);
  }
  return gradient;
}

arma::mat CompositeIndependentProposalKernel::subsample_independent_gradient_of_log(const std::string &variable,
    const Parameters &proposed_particle)
{
  return this->independent_gradient_of_log(variable, proposed_particle);
}

void CompositeIndependentProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_proposal_parameters(proposal_parameters_in);
  }
}

GradientEstimatorOutput* CompositeIndependentProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> CompositeIndependentProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> all_proposals;
  
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    std::vector<const ProposalKernel*> next_proposals = (*i)->get_proposals();
    if (all_proposals.size()==0)
    {
      all_proposals.insert(all_proposals.end(), next_proposals.begin(), next_proposals.end());
    }
  }
  
  all_proposals.push_back(this);
  
  return all_proposals;
}

void CompositeIndependentProposalKernel::set_index(Index* index_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_index(index_in);
  }
}

void CompositeIndependentProposalKernel::set_index_if_null(Index* index_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_index_if_null(index_in);
  }
}

bool CompositeIndependentProposalKernel::can_be_evaluated() const
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    if ((*i)->can_be_evaluated()==false)
      return false;
  }
  return true;
}

void CompositeIndependentProposalKernel::set_data(Data* data_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_data(data_in);
  }
}
}
