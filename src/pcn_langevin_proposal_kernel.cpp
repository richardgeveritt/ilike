#include "pcn_langevin_proposal_kernel.h"
#include "hooks.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "particle.h"
#include "distributions.h"

namespace ilike
{

PCNLangevinProposalKernel::PCNLangevinProposalKernel()
:LangevinProposalKernel()
{
}

PCNLangevinProposalKernel::~PCNLangevinProposalKernel()
{
}

PCNLangevinProposalKernel::PCNLangevinProposalKernel(const std::string &variable_in, const arma::colvec &mean_in,
                                                     const arma::mat &covariance_in, double delta_in,
                                                     GradientEstimator* gradient_estimator_in)
:LangevinProposalKernel(variable_in, covariance_in, gradient_estimator_in), variable(variable_in), mean(mean_in),
 covariance(covariance_in)
{
  if (!(delta_in > 0.0))
    ilike::stop("ilike::pcn_mala: delta must be positive.");
  if ((covariance_in.n_rows != mean_in.n_elem) || (covariance_in.n_cols != mean_in.n_elem))
    ilike::stop("ilike::pcn_mala: the covariance must be a square matrix with as many rows as the mean has elements.");
  if (!arma::chol(this->lower_chol, covariance_in, "lower"))
    ilike::stop("ilike::pcn_mala: the covariance is not positive definite.");
  this->inverse_covariance = arma::inv_sympd(covariance_in);
  this->delta = delta_in;
  this->a = (2.0 - delta_in)/(2.0 + delta_in);
  this->b = 2.0*delta_in/(2.0 + delta_in);
  this->c = std::sqrt(8.0*delta_in)/(2.0 + delta_in);
  this->inverse_step_covariance = this->inverse_covariance/(this->c*this->c);
  this->log_det_step_covariance = arma::log_det_sympd(covariance_in) + double(mean_in.n_elem)*std::log(this->c*this->c);
}

void PCNLangevinProposalKernel::set_reference(const arma::colvec &mean_in, const arma::mat &covariance_in) const
{
  this->mean = mean_in;
  this->covariance = covariance_in;
  if (!arma::chol(this->lower_chol, covariance_in, "lower"))
    ilike::stop("ilike::pcn_mala: the covariance is not positive definite.");
  this->inverse_covariance = arma::inv_sympd(covariance_in);
  this->inverse_step_covariance = this->inverse_covariance/(this->c*this->c);
  this->log_det_step_covariance = arma::log_det_sympd(covariance_in) + double(mean_in.n_elem)*std::log(this->c*this->c);
}

void PCNLangevinProposalKernel::set_subspace_reference(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in)
{
  if ((basis_in == NULL) || !basis_in->has_gaussian_prior())
    ilike::stop("pcn_mala on a subspace needs theta's prior to be a Gaussian known when compiling.");
  this->reference_basis = basis_in;
  this->reference_block = block_in;
  this->reference_version = 0;
}

// (C459) the block's prior given the other block, N(gain * other, cov) in the
// block's coordinates (centred at the prior mean): pCN-MALA's reference must
// not depend on the other block, so the gain must vanish (as for the papers'
// isotropic priors, where the blocks are independent a priori)
void PCNLangevinProposalKernel::refresh_reference() const
{
  if (!this->reference_basis || (this->reference_version == this->reference_basis->get_version()))
    return;
  if (!this->reference_basis->is_estimated())
    ilike::stop("pcn_mala on subspace " + this->reference_basis->get_name() + ": the move ran before the subspace was estimated.");
  arma::mat gain, cov;
  this->reference_basis->block_prior(this->reference_block, gain, cov);
  if (gain.n_elem > 0)
  {
    const double scale = std::sqrt(arma::max(cov.diag()));
    if (arma::abs(gain).max() > 1e-8*std::max(1.0, scale))
      ilike::stop("pcn_mala on subspace " + this->reference_basis->get_name() + "." + this->reference_block + ": the prior of the block depends "
                 "on the other block (theta's prior covariance does not keep the blocks independent), so pCN-MALA has no fixed "
                 "reference Gaussian; use pcn(theta, rho = r, subspace = …).");
  }
  this->set_reference(arma::colvec(cov.n_rows, arma::fill::zeros), cov);
  this->reference_version = this->reference_basis->get_version();
}

PCNLangevinProposalKernel::PCNLangevinProposalKernel(const PCNLangevinProposalKernel &another)
:LangevinProposalKernel(another)
{
  this->make_copy(another);
}

void PCNLangevinProposalKernel::operator=(const PCNLangevinProposalKernel &another)
{
  if (this == &another)
    return;
  LangevinProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* PCNLangevinProposalKernel::duplicate() const
{
  return new PCNLangevinProposalKernel(*this);
}

ProposalKernel* PCNLangevinProposalKernel::proposal_kernel_duplicate() const
{
  return new PCNLangevinProposalKernel(*this);
}

void PCNLangevinProposalKernel::make_copy(const PCNLangevinProposalKernel &another)
{
  this->variable = another.variable;
  this->reference_basis = another.reference_basis;
  this->reference_block = another.reference_block;
  this->reference_version = another.reference_version;
  this->delta = another.delta;
  this->mean = another.mean;
  this->covariance = another.covariance;
  this->inverse_covariance = another.inverse_covariance;
  this->lower_chol = another.lower_chol;
  this->a = another.a;
  this->b = another.b;
  this->c = another.c;
  this->inverse_step_covariance = another.inverse_step_covariance;
  this->log_det_step_covariance = another.log_det_step_covariance;
}

void PCNLangevinProposalKernel::coefficients(const Particle &particle, double &a_out, double &b_out, double &c_out) const
{
  if (const double* tuning = this->tuning_values(particle))
  {
    double d = tuning[0];
    a_out = (2.0 - d)/(2.0 + d);
    b_out = 2.0*d/(2.0 + d);
    c_out = std::sqrt(8.0*d)/(2.0 + d);
    return;
  }
  a_out = this->a;
  b_out = this->b;
  c_out = this->c;
}

arma::colvec PCNLangevinProposalKernel::proposal_mean(const Particle &particle) const
{
  this->refresh_reference();
  arma::colvec u = particle.get_transformed_parameters(this).get_colvec(this->variable);
  if (u.n_elem != this->mean.n_elem)
    ilike::stop("ilike::pcn_mala: the variable has " + std::to_string(u.n_elem) + " element(s), the mean " +
               std::to_string(this->mean.n_elem) + ".");
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  arma::colvec gradient = arma::vectorise(gradient_estimator_output->get_gradient_of_log(this->variable, this->index.get(), particle));
  const arma::uvec inactive = this->inactive_entries(particle, this->variable, gradient.n_elem); // (C1768)
  if (inactive.n_elem > 0)
    gradient.elem(inactive).zeros();
  // DPhi = -(grad log pi - grad log N(u; m, C)) = -grad log pi - C^-1 (u - m)
  arma::colvec dphi = -gradient - this->inverse_covariance*(u - this->mean);
  double a_p, b_p, c_p;
  this->coefficients(particle, a_p, b_p, c_p);
  return this->mean + a_p*(u - this->mean) - b_p*(this->covariance*dphi);
}

bool PCNLangevinProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  if ((typeid(*this) != typeid(PCNLangevinProposalKernel)) || (variable != this->variable))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

double PCNLangevinProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                           const Particle &old_particle) const
{
  this->refresh_reference(); // (before the arguments, whose order of evaluation is not fixed)
  double a_p, b_p, c_p;
  this->coefficients(old_particle, a_p, b_p, c_p);
  arma::colvec proposed = proposed_particle.get_transformed_parameters(this).get_colvec(this->variable);
  arma::colvec mean_q = this->proposal_mean(old_particle);
  // (C1768) the active block's density
  const arma::uvec inactive = this->inactive_entries(old_particle, this->variable, proposed.n_elem);
  if (inactive.n_elem > 0)
    return active_gaussian_log_density(proposed, mean_q, (c_p*c_p)*this->covariance, inactive);
  if (c_p == this->c)
    return dmvnorm_using_precomp(proposed, mean_q, this->inverse_step_covariance, this->log_det_step_covariance);
  // (C460) the step covariance c^2 C at the particle's own c
  double ratio = (c_p*c_p)/(this->c*this->c);
  return dmvnorm_using_precomp(proposed, mean_q, this->inverse_step_covariance/ratio,
                               this->log_det_step_covariance + double(proposed.n_elem)*std::log(ratio));
}

Parameters PCNLangevinProposalKernel::simulate(RandomNumberGenerator &rng,
                                               const Particle &particle) const
{
  this->refresh_reference();
  double a_p, b_p, c_p;
  this->coefficients(particle, a_p, b_p, c_p);
  Parameters output;
  arma::colvec step = rmvnorm_using_lower_chol(rng, this->proposal_mean(particle), this->lower_chol, c_p);
  this->keep_inactive(particle, this->variable, step, particle.get_transformed_parameters(this).get_colvec(this->variable)); // (C1768)
  output.set_stacked(this->variable, step, particle.get_transformed_parameters(this));
  return output;
}

void PCNLangevinProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                              const Particle &particle,
                                              ProposalTarget &target) const
{
  this->refresh_reference();
  double a_p, b_p, c_p;
  this->coefficients(particle, a_p, b_p, c_p);
  arma::colvec step = rmvnorm_using_lower_chol(rng, this->proposal_mean(particle), this->lower_chol, c_p);
  this->keep_inactive(particle, this->variable, step, particle.get_transformed_parameters(this).get_colvec(this->variable)); // (C1768)
  target.write(this->variable, step, particle.get_transformed_parameters(this));
}


// (UM-29) the step's Gaussian at a point (the plain kernel)
bool PCNLangevinProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                                 arma::colvec &mean_out, arma::mat &covariance_out) const
{
  if ((this->reference_basis != NULL) || (this->get_transform() != NULL))
    return false;
  this->refresh_reference();
  double a_p, b_p, c_p;
  this->coefficients(from, a_p, b_p, c_p);
  variables = {this->variable};
  mean_out = this->proposal_mean(from);
  covariance_out = (c_p*c_p)*this->covariance;
  return true;
}

}
