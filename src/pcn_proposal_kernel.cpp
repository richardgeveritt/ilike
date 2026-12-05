#include "pcn_proposal_kernel.h"

namespace ilike
{

PCNProposalKernel::PCNProposalKernel()
:ProposalKernel(), rho(0.0), log_det_step_cov(0.0)
{
}

PCNProposalKernel::~PCNProposalKernel()
{
}

PCNProposalKernel::PCNProposalKernel(const std::string &variable_in, const arma::colvec &mean_in,
                                     const arma::mat &covariance_in, double rho_in)
:ProposalKernel(), variable(variable_in), mean(mean_in), rho(rho_in)
{
  if (!(rho_in >= 0.0) || !(rho_in < 1.0))
    Rcpp::stop("ilike::pcn: rho must be in [0, 1).");
  this->set_gaussian(mean_in, covariance_in);
}

void PCNProposalKernel::set_gaussian(const arma::colvec &mean_in, const arma::mat &covariance_in,
                                     const std::string &conditioning_variable_in, const arma::mat &gain_in)
{
  if ((covariance_in.n_rows != mean_in.n_elem) || (covariance_in.n_cols != mean_in.n_elem))
    Rcpp::stop("ilike::pcn: the covariance must be a square matrix with as many rows as the mean has elements.");
  if (!arma::chol(this->lower_chol, covariance_in, "lower"))
    Rcpp::stop("ilike::pcn: the covariance is not positive definite.");
  this->mean = mean_in;
  arma::mat step_cov = (1.0 - this->rho*this->rho)*covariance_in;
  this->inverse_step_cov = arma::inv_sympd(step_cov);
  this->log_det_step_cov = arma::log_det_sympd(step_cov);
  this->conditioning_variable = conditioning_variable_in;
  this->gain = gain_in;
}

arma::colvec PCNProposalKernel::mean_at(const Parameters &current) const
{
  if (this->conditioning_variable.empty() || (this->gain.n_elem == 0))
    return this->mean;
  return this->mean + this->gain*current.get_colvec(this->conditioning_variable);
}

void PCNProposalKernel::set_subspace(std::shared_ptr<SubspaceBasis> basis_in)
{
  if (!basis_in->has_gaussian_prior())
    Rcpp::stop("subspace " + basis_in->get_name() + ": pcn and prior on a block need " + basis_in->get_variable() +
               "'s prior to be a Gaussian known when compiling.");
  this->on_subspace = basis_in;
  this->variable = basis_in->get_variable();
}

// (AS8) theta (a vector, or a points variable's rows) with each row's
// inactive part drawn by pCN from the prior given the row's active part
static arma::mat subspace_step(RandomNumberGenerator &rng, const SubspaceBasis &basis, const arma::mat &current, double rho)
{
  if (!basis.is_estimated())
    Rcpp::stop("subspace " + basis.get_name() + ": a move on the subspace ran before the subspace was estimated "
               "(moves on a subspace are for the moves of an SMC algorithm).");
  if (basis.points() > 0)
  {
    arma::mat out(arma::size(current));
    for (arma::uword n = 0; n < current.n_rows; ++n)
      out.row(n) = basis.conditional_draw(rng, current.row(n).t(), rho).t();
    return out;
  }
  return arma::reshape(arma::mat(basis.conditional_draw(rng, arma::vectorise(current), rho)), current.n_rows, current.n_cols);
}

PCNProposalKernel::PCNProposalKernel(const PCNProposalKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void PCNProposalKernel::operator=(const PCNProposalKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* PCNProposalKernel::duplicate() const
{
  return new PCNProposalKernel(*this);
}

ProposalKernel* PCNProposalKernel::proposal_kernel_duplicate() const
{
  return new PCNProposalKernel(*this);
}

void PCNProposalKernel::make_copy(const PCNProposalKernel &another)
{
  this->variable = another.variable;
  this->mean = another.mean;
  this->conditioning_variable = another.conditioning_variable;
  this->gain = another.gain;
  this->rho = another.rho;
  this->lower_chol = another.lower_chol;
  this->inverse_step_cov = another.inverse_step_cov;
  this->log_det_step_cov = another.log_det_step_cov;
  this->on_subspace = another.on_subspace;
}

double PCNProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                         const Particle &old_particle) const
{
  // (AS8) on a subspace's inactive block the kernel is reversible for theta's
  // prior given the active coordinates, which it leaves alone, so
  // q(old | new) / q(new | old) = p(old) / p(new): the prior's log density at
  // the proposed point serves as log q (it cancels the prior's ratio exactly)
  if (this->on_subspace)
  {
    const arma::mat &x = proposed_particle.parameters[this->variable];
    if (this->on_subspace->points() > 0)
    {
      double total = 0.0;
      for (arma::uword n = 0; n < x.n_rows; ++n)
        total += this->on_subspace->prior_log_density(x.row(n).t());
      return total;
    }
    return this->on_subspace->prior_log_density(arma::vectorise(x));
  }
  // log q(proposed | old) = log N(proposed; m + rho (old - m), (1 - rho^2) cov)
  const Parameters &old_transformed = old_particle.get_transformed_parameters(this);
  arma::colvec x = proposed_particle.get_transformed_parameters(this).get_colvec(this->variable);
  arma::colvec u = old_transformed.get_colvec(this->variable);
  // (the other block is the same in both: the mean given it)
  arma::colvec m = this->mean_at(old_transformed);
  if ((x.n_elem != m.n_elem) || (u.n_elem != m.n_elem))
    Rcpp::stop("ilike::pcn: the variable has " + std::to_string(x.n_elem) + " element(s), the mean " +
               std::to_string(m.n_elem) + ".");
  return dmvnorm_using_precomp(x, m + this->rho*(u - m), this->inverse_step_cov, this->log_det_step_cov);
}

double PCNProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                                   const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

// the proposed value of the variable (the same draws for simulate and simulate_into)
static arma::colvec pcn_step(RandomNumberGenerator &rng, const Parameters &current, const std::string &variable,
                             const arma::colvec &mean, const arma::mat &lower_chol, double rho)
{
  arma::colvec u = current.get_colvec(variable);
  if (u.n_elem != mean.n_elem)
    Rcpp::stop("ilike::pcn: the variable has " + std::to_string(u.n_elem) + " element(s), the mean " +
               std::to_string(mean.n_elem) + ".");
  return rmvnorm_using_lower_chol(rng, mean + rho*(u - mean), lower_chol, std::sqrt(1.0 - rho*rho));
}

Parameters PCNProposalKernel::simulate(RandomNumberGenerator &rng,
                                                             const Particle &particle) const
{
  if (this->on_subspace)
  {
    Parameters output;
    output[this->variable] = subspace_step(rng, *this->on_subspace, particle.parameters[this->variable], this->rho);
    return output;
  }
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x = pcn_step(rng, current, this->variable, this->mean_at(current), this->lower_chol, this->rho);
  Parameters output;
  output.set_stacked(this->variable, x, current);
  return output;
}

// (C268) as simulate, written into the target (same draws, same values)
void PCNProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                      const Particle &particle,
                                      ProposalTarget &target) const
{
  if (this->on_subspace)
  {
    const arma::mat &current = particle.parameters[this->variable];
    target.write(this->variable, arma::vectorise(subspace_step(rng, *this->on_subspace, current, this->rho)), particle.parameters);
    return;
  }
  const Parameters &current = particle.get_transformed_parameters(this);
  target.write(this->variable, pcn_step(rng, current, this->variable, this->mean_at(current), this->lower_chol, this->rho), current);
}

Parameters PCNProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                       const Particle &particle) const
{
  return this->simulate(rng, particle);
}

Parameters PCNProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                                       const std::string &variable_in,
                                                                       const Particle &particle) const
{
  if (variable_in != this->variable)
    return Parameters();
  return this->simulate(rng, particle);
}

arma::mat PCNProposalKernel::specific_gradient_of_log(const std::string &variable_in,
                                                                            const Particle &proposed_particle,
                                                                            const Particle &old_particle)
{
  Rcpp::stop("ilike::pcn: the gradient of the proposal's log density is not available.");
}

arma::mat PCNProposalKernel::specific_subsample_gradient_of_log(const std::string &variable_in,
                                                                                      const Particle &proposed_particle,
                                                                                      const Particle &old_particle)
{
  Rcpp::stop("ilike::pcn: the gradient of the proposal's log density is not available.");
}

void PCNProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
}

GradientEstimatorOutput* PCNProposalKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> PCNProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void PCNProposalKernel::set_index(Index* index_in)
{
}

void PCNProposalKernel::set_index_if_null(Index* index_in)
{
}

bool PCNProposalKernel::can_be_evaluated() const
{
  return true;
}

void PCNProposalKernel::set_data(Data* data_in)
{
}

}
