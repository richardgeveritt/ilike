#include "pcn_proposal_kernel.h"
#include "hooks.h"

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
    ilike::stop("ilike::pcn: rho must be in [0, 1).");
  this->set_gaussian(mean_in, covariance_in);
}

void PCNProposalKernel::set_gaussian(const arma::colvec &mean_in, const arma::mat &covariance_in)
{
  if ((covariance_in.n_rows != mean_in.n_elem) || (covariance_in.n_cols != mean_in.n_elem))
    ilike::stop("ilike::pcn: the covariance must be a square matrix with as many rows as the mean has elements.");
  if (!arma::chol(this->lower_chol, covariance_in, "lower"))
    ilike::stop("ilike::pcn: the covariance is not positive definite.");
  this->mean = mean_in;
  arma::mat step_cov = (1.0 - this->rho*this->rho)*covariance_in;
  this->inverse_step_cov = arma::inv_sympd(step_cov);
  this->log_det_step_cov = arma::log_det_sympd(step_cov);
}

double PCNProposalKernel::rho_at(const Particle &particle) const
{
  if (const double* tuning = this->tuning_values(particle))
  {
    double beta = std::min(1.0, std::max(0.0, tuning[0]));
    return std::sqrt(1.0 - beta*beta);
  }
  return this->rho;
}

void PCNProposalKernel::set_subspace(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block)
{
  if (!basis_in->has_gaussian_prior())
    ilike::stop("subspace " + basis_in->get_name() + ": pcn and prior on a block need " + basis_in->get_variable() +
               "'s prior to be a Gaussian known when compiling.");
  this->on_active_block = (block == "active");
  if (this->on_active_block)
  {
    if (basis_in->points() > 0)
      ilike::stop("subspace " + basis_in->get_name() + ": pcn and prior on the active block of a points variable are not available "
                 "(a given every point is not one row's conditional); move a with another proposal.");
    basis_in->need_active_conditional();
  }
  this->on_subspace = basis_in;
  this->variable = basis_in->get_variable();
}

void PCNProposalKernel::set_laplace(std::shared_ptr<const LaplaceApproximation> laplace_in, const std::string &variable_in,
                                    arma::uword rows_in, arma::uword cols_in, double rho_in)
{
  if (!(rho_in >= 0.0) || !(rho_in < 1.0))
    ilike::stop("pcn about a Laplace approximation: rho must be in [0, 1).");
  this->laplace = laplace_in;
  this->variable = variable_in;
  this->laplace_rows = rows_in;
  this->laplace_cols = cols_in;
  this->rho = rho_in;
}

// (A) the step about the Laplace Gaussian: xhat + rho (u - xhat) + sqrt(1 - rho^2) xi
static arma::colvec laplace_step(RandomNumberGenerator &rng, const LaplaceApproximation &laplace, const arma::colvec &u, double rho)
{
  const arma::colvec &m = laplace.mode;
  return m + rho*(u - m) + std::sqrt(1.0 - rho*rho)*(laplace.draw(rng) - m);
}

// (AS8) theta (a vector, or a points variable's rows) with each row's
// inactive part drawn by pCN from the prior given the row's active part; or a
// vector's active part drawn by pCN from the prior given its inactive part
static arma::mat subspace_step(RandomNumberGenerator &rng, const SubspaceBasis &basis, bool active, const arma::mat &current, double rho)
{
  if (!basis.is_estimated())
    ilike::stop("subspace " + basis.get_name() + ": a move on the subspace ran before the subspace was estimated "
               "(moves on a subspace are for the moves of an SMC algorithm, or of MCMC with estimate = prior).");
  if (active)
    return arma::reshape(arma::mat(basis.active_conditional_draw(rng, arma::vectorise(current), rho)), current.n_rows, current.n_cols);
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
  this->rho = another.rho;
  this->lower_chol = another.lower_chol;
  this->inverse_step_cov = another.inverse_step_cov;
  this->log_det_step_cov = another.log_det_step_cov;
  this->on_subspace = another.on_subspace;
  this->on_active_block = another.on_active_block;
  this->laplace = another.laplace;
  this->laplace_rows = another.laplace_rows;
  this->laplace_cols = another.laplace_cols;
}

bool PCNProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  if ((typeid(*this) != typeid(PCNProposalKernel)) || (variable != this->variable) || (this->on_subspace != NULL) || (this->laplace != NULL))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

double PCNProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                         const Particle &old_particle) const
{
  // (AS8) on a block of a subspace the kernel is reversible for theta's prior
  // given the coordinates of the other block, which it leaves alone, so
  // q(old | new) / q(new | old) = p(old) / p(new): the prior's log density at
  // the proposed point serves as log q (it cancels the prior's ratio exactly)
  // (A) log N(x'; xhat + rho (u - xhat), (1 - rho^2) Sigma) up to a constant,
  // through the approximation's log_gaussian
  if (this->laplace != NULL)
  {
    // ((B2) a stacked name "x;u": the joint field)
    const arma::colvec x = proposed_particle.parameters.get_colvec(this->variable);
    const arma::colvec u = old_particle.parameters.get_colvec(this->variable);
    const double r = this->rho_at(old_particle);
    const arma::colvec &m = this->laplace->mode;
    // (log_gaussian takes a point and subtracts the mode itself)
    return this->laplace->log_gaussian(m + (x - m - r*(u - m))/std::sqrt(1.0 - r*r));
  }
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
  const arma::colvec &m = this->mean;
  if ((x.n_elem != m.n_elem) || (u.n_elem != m.n_elem))
    ilike::stop("ilike::pcn: the variable has " + std::to_string(x.n_elem) + " element(s), the mean " +
               std::to_string(m.n_elem) + ".");
  // (C460) a particle's own rho: the step covariance (1 - rho^2) cov scaled
  // from the kernel's own (old_particle and proposed_particle share the
  // tuning, so the same rho in both directions)
  double r = this->rho_at(old_particle);
  // (C1768) the active block's density
  const arma::uvec inactive = this->inactive_entries(old_particle, this->variable, x.n_elem);
  if (inactive.n_elem > 0)
    return active_gaussian_log_density(x, m + r*(u - m), (1.0 - r*r)*(this->lower_chol*this->lower_chol.t()), inactive);
  if (r == this->rho)
    return dmvnorm_using_precomp(x, m + r*(u - m), this->inverse_step_cov, this->log_det_step_cov);
  double factor = (1.0 - this->rho*this->rho)/(1.0 - r*r);
  return dmvnorm_using_precomp(x, m + r*(u - m), factor*this->inverse_step_cov,
                               this->log_det_step_cov - double(m.n_elem)*std::log(factor));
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
    ilike::stop("ilike::pcn: the variable has " + std::to_string(u.n_elem) + " element(s), the mean " +
               std::to_string(mean.n_elem) + ".");
  return rmvnorm_using_lower_chol(rng, mean + rho*(u - mean), lower_chol, std::sqrt(1.0 - rho*rho));
}

Parameters PCNProposalKernel::simulate(RandomNumberGenerator &rng,
                                                             const Particle &particle) const
{
  if (this->laplace != NULL)
  {
    Parameters output;
    const arma::colvec z = laplace_step(rng, *this->laplace, particle.parameters.get_colvec(this->variable), this->rho_at(particle));
    if (is_stacked_name(this->variable))
      output.set_stacked(this->variable, z, particle.parameters); // (B2)
    else
      output[this->variable] = arma::reshape(z, this->laplace_rows, this->laplace_cols);
    return output;
  }
  if (this->on_subspace)
  {
    Parameters output;
    output[this->variable] = subspace_step(rng, *this->on_subspace, this->on_active_block, particle.parameters[this->variable], this->rho_at(particle));
    return output;
  }
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x = pcn_step(rng, current, this->variable, this->mean, this->lower_chol, this->rho_at(particle));
  this->keep_inactive(particle, this->variable, x, current.get_colvec(this->variable)); // (C1768)
  Parameters output;
  output.set_stacked(this->variable, x, current);
  return output;
}

// (C268) as simulate, written into the target (same draws, same values)
void PCNProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                      const Particle &particle,
                                      ProposalTarget &target) const
{
  if (this->laplace != NULL)
  {
    target.write(this->variable, laplace_step(rng, *this->laplace, particle.parameters.get_colvec(this->variable), this->rho_at(particle)),
                 particle.parameters);
    return;
  }
  if (this->on_subspace)
  {
    const arma::mat &current = particle.parameters[this->variable];
    target.write(this->variable, arma::vectorise(subspace_step(rng, *this->on_subspace, this->on_active_block, current, this->rho_at(particle))), particle.parameters);
    return;
  }
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x = pcn_step(rng, current, this->variable, this->mean, this->lower_chol, this->rho_at(particle));
  this->keep_inactive(particle, this->variable, x, current.get_colvec(this->variable)); // (C1768)
  target.write(this->variable, x, current);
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
  ilike::stop("ilike::pcn: the gradient of the proposal's log density is not available.");
}

arma::mat PCNProposalKernel::specific_subsample_gradient_of_log(const std::string &variable_in,
                                                                                      const Particle &proposed_particle,
                                                                                      const Particle &old_particle)
{
  ilike::stop("ilike::pcn: the gradient of the proposal's log density is not available.");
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


// (UM-29) the step's Gaussian at a point (the plain kernel), on its own scale
bool PCNProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                         arma::colvec &mean_out, arma::mat &covariance_out) const
{
  if ((this->laplace != NULL) || this->on_subspace || (this->get_transform() != NULL))
    return false;
  const Parameters &current = from.get_transformed_parameters(this);
  const arma::colvec u = current.get_colvec(this->variable);
  const arma::colvec &m = this->mean;
  if (u.n_elem != m.n_elem)
    return false;
  const double r = this->rho_at(from);
  variables = {this->variable};
  mean_out = m + r*(u - m);
  covariance_out = (1.0 - r*r)*(this->lower_chol*this->lower_chol.t());
  return true;
}

}
