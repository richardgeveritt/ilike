#include "composite_proposal_kernel.h"
#include "hooks.h"
#include "mcmc_adaptor.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "smc_adaptor.h"
#include "transform.h"

namespace ilike
{
CompositeProposalKernel::CompositeProposalKernel()
  :ProposalKernel()
{
}

CompositeProposalKernel::~CompositeProposalKernel()
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
}

CompositeProposalKernel::CompositeProposalKernel(const std::vector<ProposalKernel*> &all_kernels_in)
:ProposalKernel()
{
  this->all_kernels.reserve(all_kernels_in.size());
  for (auto k : all_kernels_in)
    this->all_kernels.emplace_back(k);
}

CompositeProposalKernel::CompositeProposalKernel(const std::vector<ProposalKernel*> &all_kernels_in,
                                                 const std::vector<std::string> &variables_in,
                                                 const std::vector<std::vector<std::string>> &given_in)
:CompositeProposalKernel(all_kernels_in)
{
  if ((variables_in.size() != all_kernels_in.size()) || (given_in.size() != all_kernels_in.size()))
    ilike::stop("CompositeProposalKernel: one variable and one list of given variables per kernel are needed.");
  this->variables = variables_in;
  this->given = given_in;
}

Particle CompositeProposalKernel::reads_of(size_t j, const Particle &old_particle, const Parameters &new_values) const
{
  Particle reads;
  reads.parameters = old_particle.parameters; // (shared matrices: overwrite_variable copies before writing)
  for (const std::string &g : this->given[j])
  {
    const arma::mat* value = new_values.find_vector(g);
    if (value == NULL)
      ilike::stop("transition " + this->variables[j] + ": given = [" + g + "], but " + g + " has no new value.");
    reads.parameters.overwrite_variable(g, *value);
  }
  return reads;
}

void CompositeProposalKernel::check_output(size_t j, const Parameters &output) const
{
  if (output.find_vector(this->variables[j]) == NULL)
    ilike::stop("transition " + this->variables[j] + ": its draw does not contain " + this->variables[j] + ".");
  for (size_t k = 0; k < this->variables.size(); ++k)
    if ((k != j) && (output.find_vector(this->variables[k]) != NULL))
      ilike::stop("transition " + this->variables[j] + ": its draw also contains " + this->variables[k] +
                 ", which has a transition statement of its own: each state variable is drawn by one statement.");
}

CompositeProposalKernel::CompositeProposalKernel(const CompositeProposalKernel &another)
  :ProposalKernel(another)
{
  this->make_copy(another);
}

void CompositeProposalKernel::operator=(const CompositeProposalKernel &another)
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

  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* CompositeProposalKernel::duplicate() const
{
  return( new CompositeProposalKernel(*this));
}

ProposalKernel* CompositeProposalKernel::proposal_kernel_duplicate() const
{
  return( new CompositeProposalKernel(*this));
}

void CompositeProposalKernel::make_copy(const CompositeProposalKernel &another)
{
  for (auto i=another.all_kernels.begin();
       i!=another.all_kernels.end();
       ++i)
  {
    if (*i!=NULL)
      this->all_kernels.emplace_back((*i)->proposal_kernel_duplicate());
    else
      this->all_kernels.emplace_back();
  }
  this->variables = another.variables;
  this->given = another.given;
  this->outputs_checked = another.outputs_checked;
}

double CompositeProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                         const Particle &old_particle) const
{
  double output = 0.0;
  if (this->is_transition())
  {
    for (size_t j = 0; j < this->all_kernels.size(); ++j)
    {
      if (this->given[j].empty())
        output = output + this->all_kernels[j]->evaluate_kernel(proposed_particle, old_particle);
      else
        output = output + this->all_kernels[j]->evaluate_kernel(proposed_particle,
                                                                this->reads_of(j, old_particle, proposed_particle.parameters));
    }
    return output;
  }
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    output = output + (*i)->evaluate_kernel(proposed_particle,
                                            old_particle);
  }
  return output;
}

double CompositeProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                   const Particle &old_particle) const
{
  double output = 0.0;
  if (this->is_transition())
  {
    for (size_t j = 0; j < this->all_kernels.size(); ++j)
    {
      if (this->given[j].empty())
        output = output + this->all_kernels[j]->subsample_evaluate_kernel(proposed_particle, old_particle);
      else
        output = output + this->all_kernels[j]->subsample_evaluate_kernel(proposed_particle,
                                                                          this->reads_of(j, old_particle, proposed_particle.parameters));
    }
    return output;
  }
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    output = output + (*i)->subsample_evaluate_kernel(proposed_particle,
                                                      old_particle);
  }
  return output;
}

Parameters CompositeProposalKernel::simulate(RandomNumberGenerator &rng,
                                             const Particle &particle) const
{
  if (this->is_transition())
  {
    // (ST1) each statement from the previous state and the new values it is given
    Parameters drawn;
    for (size_t j = 0; j < this->all_kernels.size(); ++j)
    {
      Parameters output = this->given[j].empty() ? this->all_kernels[j]->simulate(rng, particle)
                                                 : this->all_kernels[j]->simulate(rng, this->reads_of(j, particle, drawn));
      if (!this->outputs_checked)
        this->check_output(j, output);
      drawn.deep_overwrite_with_variables_in_argument(output);
    }
    this->outputs_checked = true;
    return drawn;
  }
  Particle output(particle);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->simulate(rng,output);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                       const Particle &particle) const
{
  if (this->is_transition())
  {
    Parameters drawn;
    for (size_t j = 0; j < this->all_kernels.size(); ++j)
    {
      Parameters output = this->given[j].empty() ? this->all_kernels[j]->subsample_simulate(rng, particle)
                                                 : this->all_kernels[j]->subsample_simulate(rng, this->reads_of(j, particle, drawn));
      if (!this->outputs_checked)
        this->check_output(j, output);
      drawn.deep_overwrite_with_variables_in_argument(output);
    }
    this->outputs_checked = true;
    return drawn;
  }
  Particle output(particle);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_simulate(rng,output);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

Parameters CompositeProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                       const std::string &variable,
                                                       const Particle &particle) const
{
  Particle output(particle);
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    Parameters proposed_parameters_in_transformed_space = (*i)->subsample_simulate(rng,variable,output);
    output.parameters.deep_overwrite_with_variables_in_argument(((*i)->transform != NULL ? (*i)->transform->inverse_transform(proposed_parameters_in_transformed_space) : proposed_parameters_in_transformed_space));
  }
  return output.parameters;
}

arma::mat CompositeProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                            const Particle &proposed_particle,
                                                            const Particle &old_particle)
{
  ilike::stop("CompositeProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat CompositeProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                      const Particle &proposed_particle,
                                                                      const Particle &old_particle)
{
  ilike::stop("CompositeProposalKernel::specific_subsample_gradient_of_log - not written yet.");
}

void CompositeProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_proposal_parameters(proposal_parameters_in);
  }
}

GradientEstimatorOutput* CompositeProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> CompositeProposalKernel::get_proposals() const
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

void CompositeProposalKernel::set_index(Index* index_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_index(index_in);
  }
}

void CompositeProposalKernel::set_index_if_null(Index* index_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_index_if_null(index_in);
  }
}

bool CompositeProposalKernel::can_be_evaluated() const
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

void CompositeProposalKernel::set_data(Data* data_in)
{
  for (auto i=this->all_kernels.begin();
       i!=this->all_kernels.end();
       ++i)
  {
    (*i)->set_data(data_in);
  }
}

// (C375) a transition of several statements: the sum of each statement's
// gradient, statement j's conditioned side holding the new values of the
// variables it is given (as specific_evaluate_kernel evaluates it)
bool CompositeProposalKernel::has_parameter_gradient(const std::string &variable) const
{
  if ((ProposalKernel::transform != NULL) || !this->is_transition())
    return false;
  for (const auto &kernel : this->all_kernels)
    if ((kernel == NULL) || !kernel->has_parameter_gradient(variable))
      return false;
  return true;
}

arma::mat CompositeProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                                             const Parameters &proposed_parameters,
                                                             const Parameters &old_parameters) const
{
  const arma::mat &value = old_parameters[variable];
  arma::mat gradient(value.n_rows, value.n_cols, arma::fill::zeros);
  for (size_t j = 0; j < this->all_kernels.size(); ++j)
  {
    if (this->given[j].empty())
      gradient = gradient + this->all_kernels[j]->parameter_gradient_of_log(variable, proposed_parameters, old_parameters);
    else
      gradient = gradient + this->all_kernels[j]->parameter_gradient_of_log(variable, proposed_parameters,
                                                                            this->reads_of(j, Particle(old_parameters), proposed_parameters).parameters);
  }
  return gradient;
}

}
