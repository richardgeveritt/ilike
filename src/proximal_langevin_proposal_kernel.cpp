#include "proximal_langevin_proposal_kernel.h"
#include "hooks.h"
#include "vector_index.h"
#include "particle.h"
#include <algorithm>

namespace ilike
{

ProximalLangevinProposalKernel::ProximalLangevinProposalKernel()
:LangevinProposalKernel()
{
}

ProximalLangevinProposalKernel::~ProximalLangevinProposalKernel()
{
}

ProximalLangevinProposalKernel::ProximalLangevinProposalKernel(const std::string &variable_name_in,
                                                               const arma::mat &covariance_in,
                                                               double scale_in,
                                                               GradientEstimator* gradient_estimator_in)
:LangevinProposalKernel(variable_name_in, covariance_in, scale_in, gradient_estimator_in)
{
}

ProximalLangevinProposalKernel::ProximalLangevinProposalKernel(const ProximalLangevinProposalKernel &another)
:LangevinProposalKernel(another), prox(another.prox), covered_gradient(another.covered_gradient),
 data(another.data), covered_factors(another.covered_factors)
{
}

void ProximalLangevinProposalKernel::operator=(const ProximalLangevinProposalKernel &another)
{
  if (this == &another)
    return;
  LangevinProposalKernel::operator=(another);
  this->prox = another.prox;
  this->covered_gradient = another.covered_gradient;
  this->data = another.data;
  this->covered_factors = another.covered_factors;
}

Kernel* ProximalLangevinProposalKernel::duplicate() const
{
  return(new ProximalLangevinProposalKernel(*this));
}

ProposalKernel* ProximalLangevinProposalKernel::proposal_kernel_duplicate() const
{
  return(new ProximalLangevinProposalKernel(*this));
}

void ProximalLangevinProposalKernel::set_prox(ProxMapPtr prox_in, ProxGradientPtr covered_gradient_in, const Data* data_in,
                                              const std::vector<size_t> &covered_factors_in)
{
  this->prox = prox_in;
  this->covered_gradient = covered_gradient_in;
  this->data = data_in;
  this->covered_factors = covered_factors_in;
  // (an index set before the factors were known)
  if ((this->index != NULL) && !this->covered_factors.empty())
    this->index.reset(this->without_covered(this->index.get()));
}

Index* ProximalLangevinProposalKernel::without_covered(const Index* index_in) const
{
  std::vector<size_t> kept;
  for (auto i = index_in->begin(); i != index_in->end(); ++i)
    if (std::find(this->covered_factors.begin(), this->covered_factors.end(), *i) == this->covered_factors.end())
      kept.push_back(*i);
  return new VectorIndex(kept);
}

// the gradient is that of the factors the prox does not cover (g1)
void ProximalLangevinProposalKernel::set_index(Index* index_in)
{
  if ((index_in == NULL) || this->covered_factors.empty())
  {
    LangevinProposalKernel::set_index(index_in);
    return;
  }
  std::unique_ptr<Index> kept(this->without_covered(index_in));
  LangevinProposalKernel::set_index(kept.get());
}

void ProximalLangevinProposalKernel::set_index_if_null(Index* index_in)
{
  if (this->index == NULL)
    this->set_index(index_in);
}

arma::colvec ProximalLangevinProposalKernel::drift(const Particle &particle, const std::string &variable, const arma::colvec &x,
                                                   double scale, const arma::mat &cov, const arma::colvec &gradient) const
{
  if (this->prox == NULL)
    ilike::stop("ilike::langevin(…, prox = …): the prox map is missing.");
  if (this->get_transform() != NULL)
    ilike::stop("ilike::langevin(…, prox = …): the prox map is in the variable's own coordinates, so a transform is not available with it.");
  // (PX-Q3) the prox in the proposal's metric is coordinate by coordinate only
  // for a diagonal covariance (an adaptor may have made it otherwise)
  if (!cov.is_diagmat())
    ilike::stop("ilike::langevin(…, prox = …): the covariance must be diagonal (the prox map is then taken coordinate by coordinate); "
               "a non-diagonal cov, or an adaptor that makes it so (am), is not available with prox.");
  arma::colvec g1 = gradient;
  if (this->covered_gradient != NULL)
    g1 = g1 - arma::vectorise(this->covered_gradient(variable, particle.parameters));
  const arma::colvec y = x + scale*cov*g1/2.0;
  const arma::colvec lambda = scale*cov.diag()/2.0;
  const arma::mat &shape = particle.parameters[variable];
  const Data empty;
  const arma::mat u = this->prox(variable, arma::reshape(y, shape.n_rows, shape.n_cols), arma::reshape(lambda, shape.n_rows, shape.n_cols),
                                 particle.parameters, (this->data != NULL) ? *this->data : empty);
  if (u.n_elem != y.n_elem)
    ilike::stop("ilike::langevin(…, prox = …): the prox map returned " + std::to_string(u.n_elem) + " values for " + variable +
               ", which has " + std::to_string(y.n_elem) + ".");
  return arma::vectorise(u);
}

}
