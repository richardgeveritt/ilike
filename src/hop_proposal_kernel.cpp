#include "hop_proposal_kernel.h"
#include "hooks.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "particle.h"
#include "proposal_target.h"
#include "distributions.h"
#include "factor_variables.h"
#include "transform.h"

namespace ilike
{

HopProposalKernel::HopProposalKernel()
:LangevinProposalKernel()
{
}

HopProposalKernel::~HopProposalKernel()
{
}

HopProposalKernel::HopProposalKernel(const std::string &variable_in, const arma::mat &covariance_in,
                                     double lambda_in, double kappa_in,
                                     GradientEstimator* gradient_estimator_in)
:LangevinProposalKernel(variable_in, covariance_in, lambda_in*lambda_in, gradient_estimator_in), variable(variable_in)
{
  if (!(lambda_in > 0.0) || !(kappa_in > 0.0))
    ilike::stop("ilike::hop: lambda and kappa must be positive.");
  if (covariance_in.n_rows != covariance_in.n_cols)
    ilike::stop("ilike::hop: cov must be a square matrix.");
  this->kappa = kappa_in;
}

double HopProposalKernel::default_target_acceptance() const
{
  // 2 Phi(-kappa/2) = erfc(kappa/(2 sqrt 2))
  return 0.4*std::erfc(this->kappa/(2.0*std::sqrt(2.0)));
}

HopProposalKernel::HopProposalKernel(const HopProposalKernel &another)
:LangevinProposalKernel(another)
{
  this->make_copy(another);
}

void HopProposalKernel::operator=(const HopProposalKernel &another)
{
  if (this == &another)
    return;
  LangevinProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* HopProposalKernel::duplicate() const
{
  return new HopProposalKernel(*this);
}

ProposalKernel* HopProposalKernel::proposal_kernel_duplicate() const
{
  return new HopProposalKernel(*this);
}

void HopProposalKernel::make_copy(const HopProposalKernel &another)
{
  this->variable = another.variable;
  this->kappa = another.kappa;
  this->hessian_metric = another.hessian_metric;
  this->metric_epsilon = another.metric_epsilon;
}

LocalMetric HopProposalKernel::metric_at(const Particle &particle, const arma::uvec* active) const
{
  if (particle.factor_variables == NULL)
    ilike::stop("ilike::hop with metric = hessian: the move's factors are not known.");
  std::vector<std::string> names(1, this->variable);
  arma::mat hessian = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), names, particle.parameters);
  if (this->transform != NULL)
  {
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), names, particle.parameters);
    if (!this->transform->hessian_to_transformed(this->variable, particle.get_transformed_parameters(this),
                                                 arma::vectorise(gradients[0]), hessian))
      ilike::stop("metric = hessian on a transformed scale is available for the transforms log, logit, lower and upper.");
  }
  if ((active != NULL) && (active->n_elem > 0))
    hessian = arma::mat(hessian.submat(*active, *active)); // (C1771)
  return LocalMetric::from_hessian(hessian, this->metric_epsilon);
}

void HopProposalKernel::geometry(const Particle &particle, arma::colvec &x, arma::mat &lower,
                                 arma::colvec &u, double &s, double &lambda, double &mu, LocalMetric &local, arma::uvec &active) const
{
  active.reset();
  auto found = this->proposal_info.find(this->variable);
  if (found == this->proposal_info.end())
    ilike::stop("ilike::hop: no covariance for " + this->variable + ".");
  const GaussianProposalInfo &info = found->second;
  lambda = std::sqrt(info.get_double_scale());
  // (a particle's own multiplier, esjd(scale) in SMC)
  if (const double* tuning = this->tuning_values(particle))
    lambda = lambda*tuning[0];
  mu = std::sqrt(lambda*this->kappa);
  x = particle.get_transformed_parameters(this).get_colvec(this->variable);
  if (info.get_covariance().n_rows != 1)
    check_proposal_size(this->variable, x.n_elem, info.get_covariance().n_rows, "cov");
  lower = (info.get_covariance().n_rows == 1) ? arma::mat(1, 1, arma::fill::value(std::sqrt(info.get_covariance()(0, 0))))
                                                : info.get_chol_lower();
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  arma::colvec g = arma::vectorise(gradient_estimator_output->get_gradient_of_log(this->variable, this->index.get(), particle));
  // (C1768) the active block alone ((C1771) with the Hessian metric too)
  {
    const arma::uvec inactive = this->inactive_entries(particle, this->variable, x.n_elem);
    if (inactive.n_elem > 0)
    {
      active = active_complement(x.n_elem, inactive);
      x = arma::colvec(x.elem(active));
      g = arma::colvec(g.elem(active));
      if (lower.n_rows != 1)
        lower = arma::chol(arma::mat(info.get_covariance().submat(active, active)), "lower");
    }
  }
  // the whitened gradient L' g (A' g with the local metric, C504)
  arma::colvec gt;
  if (this->hessian_metric)
  {
    local = this->metric_at(particle, &active);
    if (!local.valid)
      ilike::stop("ilike::hop with metric = hessian: the Hessian at the current point is not finite.");
    gt = local.root_transpose_times(g);
  }
  else
    gt = (lower.n_rows == 1) ? arma::colvec(lower(0, 0)*g) : arma::colvec(lower.t()*g);
  double norm = arma::norm(gt);
  if (!std::isfinite(norm))
    ilike::stop("ilike::hop: the gradient at the current point is not finite.");
  s = std::max(1.0, norm);
  if (norm > 0.0)
    u = gt/norm;
  else
    u.reset(); // (B = mu^2 I)
}

bool HopProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  if ((typeid(*this) != typeid(HopProposalKernel)) || (variable != this->variable)) // ((C1771) with metric = hessian too)
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

arma::colvec HopProposalKernel::draw(RandomNumberGenerator &rng, const Particle &particle) const
{
  arma::colvec x, u;
  arma::mat lower;
  double s, lambda, mu;
  LocalMetric local;
  arma::uvec active;
  this->geometry(particle, x, lower, u, s, lambda, mu, local, active);
  arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x.n_elem, 1)));
  arma::colvec w = mu*z;
  if (u.n_elem > 0)
    w = w + (lambda - mu)*arma::dot(u, z)*u;
  w = w/s;
  const arma::colvec y = local.valid ? arma::colvec(x + local.root_times(w))
                                     : arma::colvec(x + ((lower.n_rows == 1) ? arma::colvec(lower(0, 0)*w) : arma::colvec(lower*w)));
  if (active.n_elem == 0)
    return y;
  // (C1768) the active entries moved, the others as they are
  arma::colvec full = particle.get_transformed_parameters(this).get_colvec(this->variable);
  full.elem(active) = y;
  return full;
}

// log N(y; x, L B L'/s^2), with w = L^-1 (y - x): log det = 2 log det L
// - 2 d log s + 2 log lambda + 2 (d - 1) log mu, and the quadratic form
// s^2 (|w|^2/mu^2 + (1/lambda^2 - 1/mu^2) (u'w)^2)
double HopProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                   const Particle &old_particle) const
{
  arma::colvec x, u;
  arma::mat lower;
  double s, lambda, mu;
  LocalMetric local;
  arma::uvec active;
  this->geometry(old_particle, x, lower, u, s, lambda, mu, local, active);
  arma::colvec y = proposed_particle.get_transformed_parameters(this).get_colvec(this->variable);
  if (active.n_elem > 0)
    y = arma::colvec(y.elem(active)); // (C1768) over the active entries
  double d = double(x.n_elem);
  arma::colvec w;
  double log_det_lower;
  if (local.valid)
  {
    w = local.root_inverse_times(y - x);
    log_det_lower = local.log_det_root();
  }
  else
  {
    w = (lower.n_rows == 1) ? arma::colvec((y - x)/lower(0, 0)) : arma::colvec(arma::solve(arma::trimatl(lower), y - x));
    log_det_lower = (lower.n_rows == 1) ? d*std::log(lower(0, 0)) : arma::accu(arma::log(lower.diag()));
  }
  double quadratic = arma::dot(w, w)/(mu*mu);
  double log_det_b = 2.0*d*std::log(mu);
  if (u.n_elem > 0)
  {
    double along = arma::dot(u, w);
    quadratic = quadratic + (1.0/(lambda*lambda) - 1.0/(mu*mu))*along*along;
    log_det_b = 2.0*std::log(lambda) + 2.0*(d - 1.0)*std::log(mu);
  }
  double log_det = 2.0*log_det_lower - 2.0*d*std::log(s) + log_det_b;
  return -0.5*d*std::log(2.0*M_PI) - 0.5*log_det - 0.5*s*s*quadratic;
}

double HopProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                             const Particle &old_particle) const
{
  ilike::stop("ilike::hop with subsampling is not available.");
}

Parameters HopProposalKernel::simulate(RandomNumberGenerator &rng,
                                       const Particle &particle) const
{
  Parameters output;
  output.set_stacked(this->variable, this->draw(rng, particle), particle.get_transformed_parameters(this));
  return output;
}

void HopProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                      const Particle &particle,
                                      ProposalTarget &target) const
{
  target.write(this->variable, this->draw(rng, particle), particle.get_transformed_parameters(this));
}

Parameters HopProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                 const Particle &particle) const
{
  ilike::stop("ilike::hop with subsampling is not available.");
}

Parameters HopProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                 const std::string &variable,
                                                 const Particle &particle) const
{
  ilike::stop("ilike::hop with subsampling is not available.");
}


// (UM-31, UM-35) the step's Gaussian at a point: mean x, covariance
// R B R'/s^2 with B = mu^2 I + (lambda^2 - mu^2) u u', R = L or the Hessian
// metric's root V diag(m^-1/2); with a model indicator, the whole vector's,
// zero outside the active block (its mean the current value there)
bool HopProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                         arma::colvec &mean_out, arma::mat &covariance_out) const
{
  if (!this->plain_for_coupling() || (this->get_transform() != NULL))
    return false;
  arma::colvec x, u;
  arma::mat lower;
  double s, lambda, mu;
  LocalMetric local;
  arma::uvec active;
  this->geometry(from, x, lower, u, s, lambda, mu, local, active);
  const arma::uword d = x.n_elem;
  arma::mat B = (mu*mu)*arma::eye(d, d);
  if (u.n_elem > 0)
    B = B + (lambda*lambda - mu*mu)*(u*u.t());
  arma::mat R;
  if (local.valid)
    R = local.V*arma::diagmat(1.0/arma::sqrt(local.m));
  else
    R = (lower.n_rows == 1) ? arma::mat(lower(0, 0)*arma::eye(d, d)) : lower;
  arma::mat block = (R*B*R.t())/(s*s);
  block = 0.5*(block + block.t());
  variables = {this->variable};
  if (active.n_elem == 0)
  {
    mean_out = x;
    covariance_out = block;
    return true;
  }
  mean_out = from.get_transformed_parameters(this).get_colvec(this->variable);
  covariance_out = arma::zeros(mean_out.n_elem, mean_out.n_elem);
  covariance_out.submat(active, active) = block;
  return true;
}

}
