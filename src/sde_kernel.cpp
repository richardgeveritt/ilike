#include "sde_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "normal_source.h"

namespace ilike
{

SDEKernel::SDEKernel()
:ProposalKernel()
{
}

SDEKernel::~SDEKernel()
{
}

SDEKernel::SDEKernel(const std::string &variable_in, const std::string &time_difference_in, Scheme scheme_in)
:ProposalKernel(), variables(1, variable_in), time_difference(time_difference_in), scheme(scheme_in)
{
}

SDEKernel::SDEKernel(const std::vector<std::string> &variables_in, const std::vector<std::string> &observed_in,
                     const std::string &time_difference_in, Scheme scheme_in)
:ProposalKernel(), variables(variables_in), observed(observed_in), time_difference(time_difference_in), scheme(scheme_in)
{
}

SDEKernel::SDEKernel(const SDEKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void SDEKernel::operator=(const SDEKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* SDEKernel::duplicate() const
{
  return new SDEKernel(*this);
}

ProposalKernel* SDEKernel::proposal_kernel_duplicate() const
{
  return new SDEKernel(*this);
}

void SDEKernel::make_copy(const SDEKernel &another)
{
  this->variables = another.variables;
  this->observed = another.observed;
  this->exact = another.exact;
  this->observing = another.observing;
  this->data = another.data;
  this->observed_values = another.observed_values;
  this->time_difference = another.time_difference;
  this->scheme = another.scheme;
  this->has_A = another.has_A;
  this->A_value = another.A_value;
  this->A_function = another.A_function;
  this->Sigma_value = another.Sigma_value;
  this->Sigma_function = another.Sigma_function;
  this->drift = another.drift;
  this->flow = another.flow;
  this->inverse_flow = another.inverse_flow;
  this->log_jacobian = another.log_jacobian;
  this->flow_steps = another.flow_steps;
  this->proposal_parameters = another.proposal_parameters;
}

void SDEKernel::check() const
{
  if (this->scheme == Scheme::strang)
  {
    if ((this->flow == NULL) || (this->inverse_flow == NULL) || (this->log_jacobian == NULL))
      Rcpp::stop("sde with scheme = strang(): the flow of the nonlinear part, its inverse and the log of the determinant of its Jacobian "
                 "are needed (flow = cpp::f, inverse_flow = cpp::g, log_jacobian = cpp::j).");
  }
  if (!this->observed.empty() && (this->scheme == Scheme::strang))
    Rcpp::stop("sde with exact observations: scheme = strang() is not available (its step is not Gaussian in the new state, "
               "so it cannot be conditioned on the data); use lie_trotter() or euler_maruyama().");
  if ((this->flow != NULL) && (this->drift == NULL) && (this->scheme == Scheme::euler_maruyama))
    Rcpp::stop("sde with scheme = euler_maruyama(): the nonlinear part of the drift is needed as a function (nonlinear = cpp::gamma), not only its flow.");
}

double SDEKernel::step_length(const Parameters &parameters) const
{
  const arma::mat* h = parameters.find_vector(this->time_difference);
  if ((h == NULL) || (h->n_elem == 0))
    Rcpp::stop("sde: the time difference " + this->time_difference + " is not set (the sde needs time = ssm(…)).");
  return (*h)[0];
}

arma::mat SDEKernel::A_at(const Parameters &parameters, size_t d) const
{
  if (!this->has_A)
    return arma::mat(d, d, arma::fill::zeros);
  arma::mat A = (this->A_function != NULL) ? this->A_function(parameters) : this->A_value;
  if ((A.n_rows == 1) && (A.n_cols == 1) && (d > 1))
    A = A(0, 0)*arma::eye(d, d);
  if ((A.n_rows != d) || (A.n_cols != d))
    Rcpp::stop("sde: linear is " + std::to_string(A.n_rows) + " x " + std::to_string(A.n_cols) + ", the state has " + std::to_string(d) + " elements.");
  return A;
}

arma::mat SDEKernel::Sigma_at(const Parameters &parameters) const
{
  return (this->Sigma_function != NULL) ? this->Sigma_function(parameters) : this->Sigma_value;
}

arma::colvec SDEKernel::gamma_at(const arma::colvec &x, const Parameters &parameters) const
{
  if (this->drift == NULL)
    return arma::colvec(x.n_elem, arma::fill::zeros);
  arma::colvec g = this->drift(x, parameters);
  if (g.n_elem != x.n_elem)
    Rcpp::stop("sde: nonlinear returned " + std::to_string(g.n_elem) + " values for a state of " + std::to_string(x.n_elem) + ".");
  return g;
}

// Gamma_h(x): the user's flow, or RK4 with flow_steps sub-steps on gamma
// (the identity without gamma)
arma::colvec SDEKernel::flow_at(const arma::colvec &x, double h, const Parameters &parameters) const
{
  if (this->flow != NULL)
    return this->flow(x, h, parameters);
  if (this->drift == NULL)
    return x;
  const size_t m = std::max<size_t>(this->flow_steps, 1);
  const double dt = h/double(m);
  arma::colvec y = x;
  for (size_t k = 0; k < m; ++k)
  {
    arma::colvec k1 = this->gamma_at(y, parameters);
    arma::colvec k2 = this->gamma_at(y + 0.5*dt*k1, parameters);
    arma::colvec k3 = this->gamma_at(y + 0.5*dt*k2, parameters);
    arma::colvec k4 = this->gamma_at(y + dt*k3, parameters);
    y = y + (dt/6.0)*(k1 + 2.0*k2 + 2.0*k3 + k4);
  }
  return y;
}

// e^{Ah} and C(h) = int_0^h e^{As} Q e^{A's} ds, Q = Sigma Sigma': Van
// Loan's block exponential of [[-A, Q], [0, A']] h, whose blocks are
// F = e^{A'h} (bottom right) and G (top right), with C = F' G
void SDEKernel::ou_step(const arma::mat &A, const arma::mat &Sigma, double h, arma::mat &eAh, arma::mat &C) const
{
  const arma::uword d = A.n_rows;
  arma::mat Q = Sigma*Sigma.t();
  if ((Q.n_rows != d) || (Q.n_cols != d))
    Rcpp::stop("sde: diffusion gives a covariance of " + std::to_string(Q.n_rows) + " x " + std::to_string(Q.n_cols) +
               " for a state of " + std::to_string(d) + " elements.");
  arma::mat M(2*d, 2*d, arma::fill::zeros);
  M.submat(0, 0, d - 1, d - 1) = -A*h;
  M.submat(0, d, d - 1, 2*d - 1) = Q*h;
  M.submat(d, d, 2*d - 1, 2*d - 1) = A.t()*h;
  arma::mat E = arma::expmat(M);
  arma::mat F = E.submat(d, d, 2*d - 1, 2*d - 1);
  arma::mat G = E.submat(0, d, d - 1, 2*d - 1);
  eAh = F.t();
  C = F.t()*G;
  C = 0.5*(C + C.t());
}

// Euler–Maruyama, Lie–Trotter: the step's Gaussian from x; Strang: the
// inner Gaussian step from z = Gamma_{h/2}(x) (x given as z here)
void SDEKernel::moments(const Parameters &parameters, const arma::colvec &x, arma::colvec &mean, arma::mat &covariance) const
{
  const double h = this->step_length(parameters);
  const arma::mat A = this->A_at(parameters, x.n_elem);
  const arma::mat Sigma = this->Sigma_at(parameters);
  if (this->scheme == Scheme::euler_maruyama)
  {
    mean = x + h*(A*x + this->gamma_at(x, parameters));
    covariance = h*Sigma*Sigma.t();
    if ((covariance.n_rows != x.n_elem) || (covariance.n_cols != x.n_elem))
      Rcpp::stop("sde: diffusion does not have the state's number of rows.");
    return;
  }
  arma::mat eAh;
  this->ou_step(A, Sigma, h, eAh, covariance);
  if (this->scheme == Scheme::lie_trotter)
    mean = eAh*this->flow_at(x, h, parameters);
  else
    mean = eAh*x;
}

arma::colvec SDEKernel::stacked(const Parameters &parameters) const
{
  if (this->variables.size() == 1)
    return parameters.get_colvec(this->variables[0]);
  std::vector<arma::colvec> parts;
  arma::uword n = 0;
  for (const std::string &v : this->variables)
  {
    parts.push_back(parameters.get_colvec(v));
    n += parts.back().n_elem;
  }
  arma::colvec x(n);
  arma::uword at = 0;
  for (const arma::colvec &part : parts)
  {
    if (part.n_elem > 0)
      x.subvec(at, at + part.n_elem - 1) = part;
    at += part.n_elem;
  }
  return x;
}

Parameters SDEKernel::shaped(const arma::colvec &x, const Parameters &like) const
{
  Parameters output;
  arma::uword at = 0;
  for (const std::string &v : this->variables)
  {
    arma::mat shape = like[v];
    if (at + shape.n_elem > x.n_elem)
      Rcpp::stop("sde: the state's variables do not match the step's size (internal error).");
    output[v] = arma::reshape(x.subvec(at, at + shape.n_elem - 1), shape.n_rows, shape.n_cols);
    at += shape.n_elem;
  }
  return output;
}

void SDEKernel::observed_split(const Parameters &like, arma::uvec &o, arma::uvec &l) const
{
  std::vector<arma::uword> os, ls;
  arma::uword at = 0;
  for (const std::string &v : this->variables)
  {
    const arma::uword n = like[v].n_elem;
    const bool is_observed = std::find(this->observed.begin(), this->observed.end(), v) != this->observed.end();
    for (arma::uword k = 0; k < n; ++k)
      (is_observed ? os : ls).push_back(at + k);
    at += n;
  }
  o = arma::uvec(os);
  l = arma::uvec(ls);
}

// the observed variables' data at this step, stacked in the state's order
arma::colvec SDEKernel::observed_data() const
{
  if (this->observed_values == NULL)
    Rcpp::stop("sde with exact observations: the step has no data (internal error).");
  std::vector<double> values;
  for (const std::string &v : this->variables)
    if (std::find(this->observed.begin(), this->observed.end(), v) != this->observed.end())
    {
      const arma::mat* y = this->observed_values->find_vector(v);
      if (y == NULL)
        Rcpp::stop("sde with exact observations: the data have no " + v + " at this time.");
      for (arma::uword k = 0; k < y->n_elem; ++k)
        values.push_back((*y)[k]);
    }
  return arma::colvec(values);
}

void SDEKernel::conditioned(const arma::colvec &mean, const arma::mat &covariance, const arma::uvec &o, const arma::uvec &l,
                            const arma::colvec &y, arma::colvec &latent_mean, arma::mat &latent_covariance) const
{
  if (y.n_elem != o.n_elem)
    Rcpp::stop("sde with exact observations: the data have " + std::to_string(y.n_elem) + " values, the observed variables " +
               std::to_string(o.n_elem) + ".");
  if (l.n_elem == 0)
    return;
  const arma::mat S_oo = covariance.submat(o, o), S_lo = covariance.submat(l, o);
  const arma::mat gain = arma::solve(S_oo, S_lo.t(), arma::solve_opts::likely_sympd).t();
  latent_mean = mean.elem(l) + gain*(y - mean.elem(o));
  latent_covariance = covariance.submat(l, l) - gain*S_lo.t();
  latent_covariance = 0.5*(latent_covariance + latent_covariance.t());
}

bool SDEKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                 arma::colvec &mean, arma::mat &covariance) const
{
  if ((this->scheme == Scheme::strang) || (this->get_transform() != NULL) || this->conditioning())
    return false;
  variables = this->variables;
  this->moments(from.parameters, this->stacked(from.parameters), mean, covariance);
  return true;
}

void SDEKernel::conditioned_step(const Parameters &from, const Data &values, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                                 arma::colvec &mean, arma::mat &covariance, double &log_marginal) const
{
  arma::colvec m;
  arma::mat S;
  this->moments(from, this->stacked(from), m, S);
  this->observed_split(from, fixed, free);
  std::vector<double> ys;
  for (const std::string &v : this->variables)
    if (std::find(this->observed.begin(), this->observed.end(), v) != this->observed.end())
    {
      const arma::mat* value = values.find_vector(v);
      if (value == NULL)
        Rcpp::stop("sde with exact observations: the data have no " + v + ".");
      for (arma::uword k = 0; k < value->n_elem; ++k)
        ys.push_back((*value)[k]);
    }
  y = arma::colvec(ys);
  log_marginal = dmvnorm(y, arma::colvec(m.elem(fixed)), arma::mat(S.submat(fixed, fixed)));
  if (free.n_elem > 0)
    this->conditioned(m, S, fixed, free, y, mean, covariance);
  else
  {
    mean.reset();
    covariance.reset();
  }
}

bool SDEKernel::observed_step(const Particle &from, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                              arma::colvec &mean, arma::mat &covariance) const
{
  if (!this->conditioning())
    return false;
  if (this->observed_values == NULL)
    Rcpp::stop("sde with exact observations: the step has no data (internal error).");
  double log_marginal;
  this->conditioned_step(from.parameters, *this->observed_values, fixed, free, y, mean, covariance, log_marginal);
  return true;
}

Parameters SDEKernel::simulate(RandomNumberGenerator &rng,
                               const Particle &particle) const
{
  const Parameters &at = particle.parameters;
  arma::colvec x = this->stacked(at);
  arma::colvec mean;
  arma::mat covariance;
  if (this->conditioning())
  {
    // (SD3) the step conditioned on the data: y set, u from its conditional
    this->moments(at, x, mean, covariance);
    arma::uvec o, l;
    this->observed_split(at, o, l);
    const arma::colvec y = this->observed_data();
    arma::colvec x_new(mean.n_elem);
    if (l.n_elem > 0)
    {
      arma::colvec latent_mean;
      arma::mat latent_covariance;
      this->conditioned(mean, covariance, o, l, y, latent_mean, latent_covariance);
      x_new.elem(l) = source_rmvnorm_using_lower_chol(rng, latent_mean, arma::chol(latent_covariance, "lower"), 1.0);
    }
    x_new.elem(o) = y;
    return this->shaped(x_new, at);
  }
  if (this->scheme == Scheme::strang)
  {
    const double h = this->step_length(at);
    this->moments(at, this->flow(x, 0.5*h, at), mean, covariance);
    arma::colvec w = source_rmvnorm_using_lower_chol(rng, mean, arma::chol(covariance, "lower"), 1.0);
    return this->shaped(this->flow(w, 0.5*h, at), at);
  }
  this->moments(at, x, mean, covariance);
  return this->shaped(source_rmvnorm_using_lower_chol(rng, mean, arma::chol(covariance, "lower"), 1.0), at);
}

double SDEKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                           const Particle &old_particle) const
{
  const Parameters &at = old_particle.parameters;
  arma::colvec x = this->stacked(at);
  arma::colvec x_new = this->stacked(proposed_particle.parameters);
  arma::colvec mean;
  arma::mat covariance;
  if (this->conditioning())
  {
    // (SD3) the conditioned step's density: the latent part's (the observed
    // part is the data, with no density of its own)
    this->moments(at, x, mean, covariance);
    arma::uvec o, l;
    this->observed_split(at, o, l);
    const arma::colvec y = this->observed_data();
    if (arma::any(arma::abs(x_new.elem(o) - y) > 1e-10*(1.0 + arma::abs(y))))
      return -arma::datum::inf;
    if (l.n_elem == 0)
      return 0.0;
    arma::colvec latent_mean;
    arma::mat latent_covariance;
    this->conditioned(mean, covariance, o, l, y, latent_mean, latent_covariance);
    return dmvnorm(arma::colvec(x_new.elem(l)), latent_mean, latent_covariance);
  }
  if (this->scheme == Scheme::strang)
  {
    const double h = this->step_length(at);
    this->moments(at, this->flow(x, 0.5*h, at), mean, covariance);
    arma::colvec w = this->inverse_flow(x_new, 0.5*h, at);
    return dmvnorm(w, mean, covariance) - this->log_jacobian(w, 0.5*h, at);
  }
  this->moments(at, x, mean, covariance);
  return dmvnorm(x_new, mean, covariance);
}

double SDEKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                     const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

Parameters SDEKernel::subsample_simulate(RandomNumberGenerator &rng,
                                         const Particle &particle) const
{
  return this->simulate(rng, particle);
}

Parameters SDEKernel::subsample_simulate(RandomNumberGenerator &rng,
                                         const std::string &variable,
                                         const Particle &particle) const
{
  Rcpp::stop("sde: a step draws the whole state, not one variable.");
}

arma::mat SDEKernel::specific_gradient_of_log(const std::string &variable,
                                              const Particle &proposed_particle,
                                              const Particle &old_particle)
{
  Rcpp::stop("sde: the gradient of a scheme's step is not written.");
}

arma::mat SDEKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                        const Particle &proposed_particle,
                                                        const Particle &old_particle)
{
  Rcpp::stop("sde: the gradient of a scheme's step is not written.");
}

void SDEKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  this->proposal_parameters = proposal_parameters_in;
}

GradientEstimatorOutput* SDEKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> SDEKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void SDEKernel::set_index(Index* index_in)
{
}

void SDEKernel::set_index_if_null(Index* index_in)
{
}

bool SDEKernel::can_be_evaluated() const
{
  return true;
}

void SDEKernel::set_data(Data* data_in)
{
  this->data = data_in;
}

}
