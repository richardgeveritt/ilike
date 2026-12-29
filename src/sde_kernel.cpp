#include "ilike_spectral.h"
#include "hooks.h"
#include "ilike_ode.h"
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
  this->flows = another.flows;
  this->inverse_flows = another.inverse_flows;
  this->log_jacobians = another.log_jacobians;
  this->flow_steps = another.flow_steps;
  this->whole_drift = another.whole_drift;
  this->jacobian = another.jacobian;
  this->reads_state = another.reads_state;
  this->tolerance = another.tolerance;
  this->absolute_tolerance = another.absolute_tolerance;
  this->stiff = another.stiff;
  this->proposal_parameters = another.proposal_parameters;
}

void SDEKernel::check() const
{
  if (this->per_variable())
  {
    // (FN1) one flow per variable, and likewise its inverse and log-Jacobian
    const size_t n = this->variables.size();
    if (this->flows.size() != n)
      ilike::stop("sde: flow lists " + std::to_string(this->flows.size()) + " functions for a state of " + std::to_string(n) +
                 " variables (one per variable, in the state's order).");
    if ((!this->inverse_flows.empty() && (this->inverse_flows.size() != n)) || (!this->log_jacobians.empty() && (this->log_jacobians.size() != n)))
      ilike::stop("sde: inverse_flow and log_jacobian list one function per variable, as flow does (" + std::to_string(n) + ").");
    if ((this->flow != NULL) || (this->inverse_flow != NULL) || (this->log_jacobian != NULL))
      ilike::stop("sde: flow, inverse_flow and log_jacobian are all given per variable ([cpp::f, cpp::g]) or all for the whole state.");
  }
  if (this->scheme == Scheme::strang)
  {
    const bool joint = (this->flow != NULL) && (this->inverse_flow != NULL) && (this->log_jacobian != NULL);
    const bool separate = this->per_variable() && !this->inverse_flows.empty() && !this->log_jacobians.empty();
    if (!joint && !separate && !this->numerical_flow() && (this->has_nonlinear() || (this->flow != NULL) || this->per_variable()))
      ilike::stop("sde with scheme = strang(): the flow of the nonlinear part, its inverse and the log of the determinant of its Jacobian "
                 "are needed. Write the nonlinear part as expressions, nonlinear = [g1, g2, …], and they are worked out; or give them "
                 "(flow = cpp::f, inverse_flow = cpp::g, log_jacobian = cpp::j).");
  }
  if ((this->scheme == Scheme::linear_noise) && (this->jacobian == NULL) && (this->has_nonlinear() || !this->has_A))
    ilike::stop("sde with scheme = linear_noise(): the derivatives of the drift are needed, so write it as expressions: drift = [f1, f2, …], or "
               "nonlinear = [g1, g2, …] beside linear = A.");
  if (this->stiff && (this->scheme == Scheme::lie_trotter) && (this->jacobian == NULL))
    ilike::stop("sde with scheme = lie_trotter(stiff = true): the nonlinear part is integrated by a method that needs its derivatives, so write it as expressions: "
               "drift = [f1, f2, …] or nonlinear = [g1, g2, …].");
  // (OD5) with exact observations, Strang's step is inverted on the observed
  // variables alone, so no expression of theirs may read a latent one, and
  // the other way round
  if (!this->observed.empty() && (this->scheme == Scheme::strang) && this->numerical_flow())
  {
    if (this->variables.size() == this->reads_state.n_rows)
      for (size_t i = 0; i < this->variables.size(); ++i)
        for (size_t j = 0; j < this->variables.size(); ++j)
          if ((this->reads_state(i, j) != 0.0) && (this->is_observed(this->variables[i]) != this->is_observed(this->variables[j])))
            ilike::stop("sde with exact observations: with scheme = strang() the nonlinear part of " + this->variables[i] + " may not read " +
                       this->variables[j] + ", as only one of them is observed: put that term in linear = A, with nonlinear = […] for the rest" +
                       ((this->whole_drift != NULL) ? " (drift = […] counts every term it is written with)" : "") +
                       ", or use lie_trotter(), linear_noise() or euler_maruyama().");
  }
  else if (!this->observed.empty() && (this->scheme == Scheme::strang) && !this->per_variable() && (this->has_nonlinear() || (this->flow != NULL)))
    ilike::stop("sde with exact observations: scheme = strang() needs the flow given per variable (flow = [cpp::f_y, cpp::f_u], "
               "and likewise inverse_flow and log_jacobian, each a function of its own variable), so that the step can be "
               "inverted on the observed variables alone; this needs a nonlinear part that acts on each variable separately. "
               "Otherwise use lie_trotter() or euler_maruyama().");
  if ((this->flow != NULL) && (this->drift == NULL) && (this->scheme == Scheme::euler_maruyama))
    ilike::stop("sde with scheme = euler_maruyama(): the nonlinear part of the drift is needed as a function (nonlinear = cpp::gamma), not only its flow.");
}

double SDEKernel::step_length(const Parameters &parameters) const
{
  const arma::mat* h = parameters.find_vector(this->time_difference);
  if ((h == NULL) || (h->n_elem == 0))
    ilike::stop("sde: the time difference " + this->time_difference + " is not set (the sde needs time = ssm(…)).");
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
    ilike::stop("sde: linear is " + std::to_string(A.n_rows) + " x " + std::to_string(A.n_cols) + ", the state has " + std::to_string(d) + " elements.");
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
    ilike::stop("sde: nonlinear returned " + std::to_string(g.n_elem) + " values for a state of " + std::to_string(x.n_elem) + ".");
  return g;
}

// Gamma_h(x): the user's flow, or RK4 with flow_steps sub-steps on gamma
// (the identity without gamma)
arma::colvec SDEKernel::flow_at(const arma::colvec &x, double h, const Parameters &parameters) const
{
  if (this->flow != NULL)
    return this->flow(x, h, parameters);
  if (this->per_variable())
    return this->strang_flow(x, h, parameters);
  if (!this->has_nonlinear())
    return x;
  const arma::mat A = (this->whole_drift != NULL) ? this->A_at(parameters, x.n_elem) : arma::mat();
  // (OD1, C3350: the step that ode(…) uses too, ilike_ode.h)
  const size_t m = std::max<size_t>(this->flow_steps, 1);
  const double dt = h/double(m);
  std::vector<double> y(x.begin(), x.end()), work;
  auto gamma = [&](double, const double *at, double *slope) {
    const arma::colvec g = this->nonlinear_part(arma::colvec(at, x.n_elem), A, parameters);
    std::copy(g.begin(), g.end(), slope); };
  if (this->tolerance > 0.0) // (OD5)
  {
    OdeSolver solver;
    solver.tolerance = this->tolerance;
    solver.absolute_tolerance = this->absolute_tolerance;
    OdeSolution<double> solution;
    if (this->stiff) // (C3420)
    {
      solver.method = OdeSolver::implicit;
      ode_solve(gamma, y, 0.0, arma::mat(1, 1, arma::fill::value(h)), solver, solution, [&](double, const double *at, arma::mat &J) {
        J = this->jacobian(arma::colvec(at, x.n_elem), parameters);
        if ((this->whole_drift != NULL) && this->has_A)
          J -= A; });
      return arma::colvec(solution.values);
    }
    ode_solve(gamma, y, 0.0, arma::mat(1, 1, arma::fill::value(h)), solver, solution);
    return arma::colvec(solution.values); // (NaN if there is none)
  }
  for (size_t k = 0; k < m; ++k)
    ode_classical_step(gamma, double(k)*dt, dt, y, work, (double*)NULL);
  return arma::colvec(y);
}

arma::colvec SDEKernel::nonlinear_part(const arma::colvec &x, const arma::mat &A, const Parameters &parameters) const
{
  if (this->whole_drift == NULL)
    return this->gamma_at(x, parameters);
  arma::colvec f = this->whole_drift(x, parameters);
  if (this->has_A)
    f -= A*x;
  return f;
}

// (OD5) the elements of the stack that strang_flow and the others are to move
arma::uvec SDEKernel::marked(int which, const Parameters &like) const
{
  if (which != 0)
  {
    arma::uvec o, l;
    this->observed_split(like, o, l);
    return (which == 1) ? o : l;
  }
  arma::uword n = 0;
  for (const std::string &v : this->variables)
    n += like[v].n_elem;
  return arma::regspace<arma::uvec>(0, 1, n - 1);
}

arma::colvec SDEKernel::map_flow(const arma::colvec &x, double h, const Parameters &parameters, const arma::uvec &moved, arma::mat *derivative) const
{
  const size_t d = x.n_elem, m = std::max<size_t>(this->flow_steps, 1);
  const double dt = h/double(m);
  const arma::mat A = this->A_at(parameters, d);
  std::vector<double> y(x.begin(), x.end()), work, points(4*d);
  arma::colvec on(d, arma::fill::zeros);
  on.elem(moved).ones();
  auto gamma = [&](double, const double *at, double *slope) {
    const arma::colvec g = this->nonlinear_part(arma::colvec(at, d), A, parameters);
    for (size_t i = 0; i < d; ++i)
      slope[i] = (on[i] != 0.0) ? g[i] : 0.0; };
  auto D = [&](const double *at) {
    arma::mat J = this->jacobian(arma::colvec(at, d), parameters);
    if ((this->whole_drift != NULL) && this->has_A)
      J -= A;
    J.each_col() %= on;
    return J; };
  if (derivative != NULL)
    derivative->eye(d, d);
  for (size_t k = 0; k < m; ++k)
  {
    ode_classical_step(gamma, double(k)*dt, dt, y, work, (derivative != NULL) ? points.data() : (double*)NULL);
    if (derivative != NULL)
    {
      // (the step's own derivative: the same formula, applied to the stages')
      const arma::mat &Y = *derivative;
      const arma::mat K1 = D(&points[0])*Y, K2 = D(&points[d])*(Y + 0.5*dt*K1), K3 = D(&points[2*d])*(Y + 0.5*dt*K2),
                      K4 = D(&points[3*d])*(Y + dt*K3);
      *derivative = Y + (dt/6.0)*(K1 + 2.0*K2 + 2.0*K3 + K4);
    }
  }
  return arma::colvec(y);
}

// z with map_flow(z) = x, by Newton's method from the flow run backwards; NaN
// if there is none (x is not a value the flow takes)
arma::colvec SDEKernel::map_inverse(const arma::colvec &x, double h, const Parameters &parameters, const arma::uvec &moved) const
{
  arma::colvec z = this->map_flow(x, -h, parameters, moved, NULL);
  const double scale = 1.0 + arma::abs(x).max();
  double before = arma::datum::inf;
  for (int k = 0; k < 50; ++k)
  {
    arma::mat D;
    if (!z.is_finite())
      break;
    const arma::colvec r = this->map_flow(z, h, parameters, moved, &D) - x;
    const double size = arma::abs(r).max();
    // (done when rounding is all that is left)
    if ((size <= 1e-15*scale) || ((size <= 1e-11*scale) && (size >= 0.5*before)))
      return z;
    arma::colvec step;
    if (!r.is_finite() || !D.is_finite() || !arma::solve(step, D, r, arma::solve_opts::no_approx))
      break;
    z -= step;
    before = size;
  }
  return arma::colvec(x.n_elem, arma::fill::value(arma::datum::nan));
}

// (OD6) the mean and covariance of the linear noise approximation after h
void SDEKernel::linear_noise_moments(const Parameters &parameters, const arma::colvec &x, double h, const arma::mat &A, const arma::mat &Sigma,
                                     arma::colvec &mean, arma::mat &covariance) const
{
  const arma::uword d = x.n_elem;
  const arma::mat Q = Sigma*Sigma.t();
  if ((Q.n_rows != d) || (Q.n_cols != d))
    ilike::stop("sde: diffusion does not have the state's number of rows.");
  auto drift_jacobian = [&](const arma::colvec &m) {
    if (this->jacobian == NULL)
      return A;
    const arma::mat J = this->jacobian(m, parameters);
    return (this->whole_drift != NULL) ? J : arma::mat(A + J); };
  auto slopes = [&](double, const double *y, double *dy) {
    const arma::colvec m(y, d);
    const arma::mat S(y + d, d, d);
    arma::colvec f;
    arma::mat J;
    if (this->whole_drift != NULL)
      f = this->whole_drift(m, parameters);
    else
      f = A*m + this->gamma_at(m, parameters);
    if (this->jacobian != NULL)
      J = this->jacobian(m, parameters);
    if (this->whole_drift == NULL)
      J = (this->jacobian != NULL) ? arma::mat(A + J) : A;
    const arma::mat JS = J*S, dS = JS + JS.t() + Q;
    std::copy(f.begin(), f.end(), dy);
    std::copy(dS.begin(), dS.end(), dy + d); };
  std::vector<double> start(d + d*d, 0.0);
  std::copy(x.begin(), x.end(), start.begin());
  OdeSolver solver;
  solver.tolerance = this->tolerance;
  solver.absolute_tolerance = this->absolute_tolerance;
  OdeSolution<double> solution;
  if (this->stiff)
  {
    // (C3420) the derivatives of the two equations: J for m, and for S those of
    // J S + S J', I (x) J + J (x) I. That S's rate also depends on m, through
    // J(m), would need second derivatives of the drift. It is left out: m does
    // not depend on S, so Newton's method finds m, and then S, whose equation
    // is linear, in one step more
    solver.method = OdeSolver::implicit;
    ode_solve(slopes, start, 0.0, arma::mat(1, 1, arma::fill::value(h)), solver, solution, [&](double, const double *y, arma::mat &K) {
      const arma::mat J = drift_jacobian(arma::colvec(y, d)), I = arma::eye(d, d);
      K.zeros(d + d*d, d + d*d);
      K.submat(0, 0, d - 1, d - 1) = J;
      K.submat(d, d, d + d*d - 1, d + d*d - 1) = arma::kron(I, J) + arma::kron(J, I); });
  }
  else
    ode_solve(slopes, start, 0.0, arma::mat(1, 1, arma::fill::value(h)), solver, solution);
  mean = arma::colvec(solution.values.data(), d);
  covariance = arma::mat(solution.values.data() + d, d, d);
  covariance = 0.5*(covariance + covariance.t());
  if (!solution.failure.empty()) // (no solution: a step to nowhere, whose density is not a number, as an exploding flow's)
    covariance.eye();
}

std::vector<std::pair<arma::uword, arma::uword>> SDEKernel::blocks(const Parameters &like) const
{
  std::vector<std::pair<arma::uword, arma::uword>> output;
  arma::uword at = 0;
  for (const std::string &v : this->variables)
  {
    const arma::uword n = like[v].n_elem;
    output.push_back(std::make_pair(at, n));
    at += n;
  }
  return output;
}

bool SDEKernel::is_observed(const std::string &variable) const
{
  return std::find(this->observed.begin(), this->observed.end(), variable) != this->observed.end();
}

// (FN1) which = 0: every variable; 1: the observed ones; 2: the others (the
// rest of x is left as it is)
static bool chosen(int which, bool observed)
{
  return (which == 0) || ((which == 1) && observed) || ((which == 2) && !observed);
}

arma::colvec SDEKernel::strang_flow(const arma::colvec &x, double h, const Parameters &like, int which) const
{
  if (!this->per_variable() && (this->flow == NULL)) // (OD5; no nonlinear part: the identity)
    return this->has_nonlinear() ? this->map_flow(x, h, like, this->marked(which, like), NULL) : x;
  if (!this->per_variable())
    return this->flow(x, h, like);
  const auto b = this->blocks(like);
  arma::colvec y = x;
  for (size_t j = 0; j < b.size(); ++j)
    if ((b[j].second > 0) && chosen(which, this->is_observed(this->variables[j])))
    {
      arma::colvec part = this->flows[j](arma::colvec(x.subvec(b[j].first, b[j].first + b[j].second - 1)), h, like);
      if (part.n_elem != b[j].second)
        ilike::stop("sde: the flow of " + this->variables[j] + " returned " + std::to_string(part.n_elem) + " values for " +
                   std::to_string(b[j].second) + ".");
      y.subvec(b[j].first, b[j].first + b[j].second - 1) = part;
    }
  return y;
}

arma::colvec SDEKernel::strang_inverse(const arma::colvec &x, double h, const Parameters &like, int which) const
{
  if (!this->per_variable() && (this->flow == NULL))
    return this->has_nonlinear() ? this->map_inverse(x, h, like, this->marked(which, like)) : x;
  if (!this->per_variable())
    return this->inverse_flow(x, h, like);
  const auto b = this->blocks(like);
  arma::colvec y = x;
  for (size_t j = 0; j < b.size(); ++j)
    if ((b[j].second > 0) && chosen(which, this->is_observed(this->variables[j])))
    {
      arma::colvec part = this->inverse_flows[j](arma::colvec(x.subvec(b[j].first, b[j].first + b[j].second - 1)), h, like);
      if (part.n_elem != b[j].second)
        ilike::stop("sde: the inverse flow of " + this->variables[j] + " returned " + std::to_string(part.n_elem) + " values for " +
                   std::to_string(b[j].second) + ".");
      y.subvec(b[j].first, b[j].first + b[j].second - 1) = part;
    }
  return y;
}

double SDEKernel::strang_log_jacobian(const arma::colvec &w, double h, const Parameters &like, int which) const
{
  if (!this->per_variable() && (this->flow == NULL))
  {
    if (!this->has_nonlinear())
      return 0.0;
    if (!w.is_finite())
      return arma::datum::nan;
    arma::mat D;
    this->map_flow(w, h, like, this->marked(which, like), &D);
    double value, sign;
    arma::log_det(value, sign, D);
    return value;
  }
  if (!this->per_variable())
    return this->log_jacobian(w, h, like);
  const auto b = this->blocks(like);
  double total = 0.0;
  for (size_t j = 0; j < b.size(); ++j)
    if ((b[j].second > 0) && chosen(which, this->is_observed(this->variables[j])))
      total += this->log_jacobians[j](arma::colvec(w.subvec(b[j].first, b[j].first + b[j].second - 1)), h, like);
  return total;
}

// e^{Ah} and C(h) = int_0^h e^{As} Q e^{A's} ds, Q = Sigma Sigma' (Van Loan's
// block exponential, ilike_spectral.h, shared with the Whittle likelihood's
// sde_spectrum)
void SDEKernel::ou_step(const arma::mat &A, const arma::mat &Sigma, double h, arma::mat &eAh, arma::mat &C) const
{
  ilike::ou_step(A, Sigma, h, eAh, C);
}

// Euler–Maruyama, Lie–Trotter: the step's Gaussian from x; Strang: the
// inner Gaussian step from z = Gamma_{h/2}(x) (x given as z here)
void SDEKernel::moments(const Parameters &parameters, const arma::colvec &x, arma::colvec &mean, arma::mat &covariance) const
{
  const double h = this->step_length(parameters);
  const arma::mat A = this->A_at(parameters, x.n_elem);
  const arma::mat Sigma = this->Sigma_at(parameters);
  if (Sigma.is_zero())
    ilike::stop("sde: the diffusion is 0, so the state is not random and a step has no density. A state without noise is the solution of "
               "an ordinary differential equation: x <- ode(drift = [...], initial = [...], times = ...).");
  if (this->scheme == Scheme::linear_noise)
  {
    this->linear_noise_moments(parameters, x, h, A, Sigma, mean, covariance);
    return;
  }
  if (this->scheme == Scheme::euler_maruyama)
  {
    if (this->whole_drift != NULL)
      mean = x + h*this->whole_drift(x, parameters);
    else
      mean = x + h*(A*x + this->gamma_at(x, parameters));
    covariance = h*Sigma*Sigma.t();
    if ((covariance.n_rows != x.n_elem) || (covariance.n_cols != x.n_elem))
      ilike::stop("sde: diffusion does not have the state's number of rows.");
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
      ilike::stop("sde: the state's variables do not match the step's size (internal error).");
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
    ilike::stop("sde with exact observations: the step has no data (internal error).");
  std::vector<double> values;
  for (const std::string &v : this->variables)
    if (std::find(this->observed.begin(), this->observed.end(), v) != this->observed.end())
    {
      const arma::mat* y = this->observed_values->find_vector(v);
      if (y == NULL)
        ilike::stop("sde with exact observations: the data have no " + v + " at this time.");
      for (arma::uword k = 0; k < y->n_elem; ++k)
        values.push_back((*y)[k]);
    }
  return arma::colvec(values);
}

void SDEKernel::conditioned(const arma::colvec &mean, const arma::mat &covariance, const arma::uvec &o, const arma::uvec &l,
                            const arma::colvec &y, arma::colvec &latent_mean, arma::mat &latent_covariance) const
{
  if (y.n_elem != o.n_elem)
    ilike::stop("sde with exact observations: the data have " + std::to_string(y.n_elem) + " values, the observed variables " +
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

bool SDEKernel::coordinate_moments(const Particle &from, std::vector<std::string> &variables,
                                   arma::colvec &mean, arma::mat &covariance) const
{
  if (this->scheme != Scheme::strang)
    return this->gaussian_moments(from, variables, mean, covariance);
  if ((this->get_transform() != NULL) || this->conditioning())
    return false;
  variables = this->variables;
  const double h = this->step_length(from.parameters);
  this->moments(from.parameters, this->strang_flow(this->stacked(from.parameters), 0.5*h, from.parameters), mean, covariance);
  return true;
}

arma::colvec SDEKernel::to_coordinates(const arma::colvec &x, const Parameters &like) const
{
  if (this->scheme != Scheme::strang)
    return x;
  return this->strang_inverse(x, 0.5*this->step_length(like), like);
}

arma::colvec SDEKernel::to_state(const arma::colvec &w, const Parameters &like) const
{
  if (this->scheme != Scheme::strang)
    return w;
  return this->strang_flow(w, 0.5*this->step_length(like), like);
}

double SDEKernel::coordinates_log_jacobian(const arma::colvec &w, const Parameters &like, bool latent_only) const
{
  if (this->scheme != Scheme::strang)
    return 0.0;
  return this->strang_log_jacobian(w, 0.5*this->step_length(like), like, latent_only ? 2 : 0);
}

void SDEKernel::conditioned_step(const Parameters &from, const Data &values, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                                 arma::colvec &mean, arma::mat &covariance, double &log_marginal) const
{
  arma::colvec m;
  arma::mat S;
  const bool strang = (this->scheme == Scheme::strang);
  const double h = this->step_length(from);
  const arma::colvec x = this->stacked(from);
  this->moments(from, strang ? this->strang_flow(x, 0.5*h, from) : x, m, S);
  this->observed_split(from, fixed, free);
  std::vector<double> ys;
  for (const std::string &v : this->variables)
    if (std::find(this->observed.begin(), this->observed.end(), v) != this->observed.end())
    {
      const arma::mat* value = values.find_vector(v);
      if (value == NULL)
        ilike::stop("sde with exact observations: the data have no " + v + ".");
      for (arma::uword k = 0; k < value->n_elem; ++k)
        ys.push_back((*value)[k]);
    }
  y = arma::colvec(ys);
  if (strang)
  {
    // (FN1) in the coordinates w = Gamma_{h/2}^{-1}(x'), Gaussian: the
    // observed part of w is fixed by the data; the marginal density of the
    // data is that of w_o times the observed variables' Jacobian. (FN1b) The
    // fixed values returned are w_o and the free moments those of w_l: the
    // step's coordinates, in which twisting works
    arma::colvec full(m.n_elem, arma::fill::zeros);
    full.elem(fixed) = y;
    const arma::colvec w = this->strang_inverse(full, 0.5*h, from, 1);
    const arma::colvec w_o = w.elem(fixed);
    log_marginal = !w_o.is_finite() ? -arma::datum::inf :
      (dmvnorm(w_o, arma::colvec(m.elem(fixed)), arma::mat(S.submat(fixed, fixed))) - this->strang_log_jacobian(w, 0.5*h, from, 1));
    y = w_o;
    if (free.n_elem > 0)
      this->conditioned(m, S, fixed, free, w_o, mean, covariance);
    else
    {
      mean.reset();
      covariance.reset();
    }
    return;
  }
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
    ilike::stop("sde with exact observations: the step has no data (internal error).");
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
    arma::uvec o, l;
    this->observed_split(at, o, l);
    const arma::colvec y = this->observed_data();
    if (this->scheme == Scheme::strang)
    {
      // (FN1) w = Gamma_{h/2}^{-1}(x') is Gaussian; w_o from the data, w_l
      // from its conditional, u = Gamma_{h/2}(w_l) on the latent variables
      const double h = this->step_length(at);
      this->moments(at, this->strang_flow(x, 0.5*h, at), mean, covariance);
      arma::colvec w(mean.n_elem, arma::fill::zeros);
      w.elem(o) = y;
      w = this->strang_inverse(w, 0.5*h, at, 1);
      if (l.n_elem > 0)
      {
        arma::colvec latent_mean;
        arma::mat latent_covariance;
        this->conditioned(mean, covariance, o, l, arma::colvec(w.elem(o)), latent_mean, latent_covariance);
        w.elem(l) = source_rmvnorm_using_lower_chol(rng, latent_mean, arma::chol(latent_covariance, "lower"), 1.0);
      }
      arma::colvec x_new = this->strang_flow(w, 0.5*h, at, 2);
      x_new.elem(o) = y;
      return this->shaped(x_new, at);
    }
    this->moments(at, x, mean, covariance);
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
    this->moments(at, this->strang_flow(x, 0.5*h, at), mean, covariance);
    arma::colvec w = source_rmvnorm_using_lower_chol(rng, mean, arma::chol(covariance, "lower"), 1.0);
    return this->shaped(this->strang_flow(w, 0.5*h, at), at);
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
    arma::uvec o, l;
    this->observed_split(at, o, l);
    const arma::colvec y = this->observed_data();
    if (arma::any(arma::abs(x_new.elem(o) - y) > 1e-10*(1.0 + arma::abs(y))))
      return -arma::datum::inf;
    if (l.n_elem == 0)
      return 0.0;
    if (this->scheme == Scheme::strang)
    {
      // (FN1) the density of w_l given w_o, times the latent variables' Jacobian
      const double h = this->step_length(at);
      this->moments(at, this->strang_flow(x, 0.5*h, at), mean, covariance);
      const arma::colvec w = this->strang_inverse(x_new, 0.5*h, at);
      arma::colvec latent_mean;
      arma::mat latent_covariance;
      this->conditioned(mean, covariance, o, l, arma::colvec(w.elem(o)), latent_mean, latent_covariance);
      return dmvnorm(arma::colvec(w.elem(l)), latent_mean, latent_covariance) - this->strang_log_jacobian(w, 0.5*h, at, 2);
    }
    this->moments(at, x, mean, covariance);
    arma::colvec latent_mean;
    arma::mat latent_covariance;
    this->conditioned(mean, covariance, o, l, y, latent_mean, latent_covariance);
    return dmvnorm(arma::colvec(x_new.elem(l)), latent_mean, latent_covariance);
  }
  if (this->scheme == Scheme::strang)
  {
    const double h = this->step_length(at);
    this->moments(at, this->strang_flow(x, 0.5*h, at), mean, covariance);
    arma::colvec w = this->strang_inverse(x_new, 0.5*h, at);
    if (!w.is_finite()) // (a point that the flow does not reach)
      return -arma::datum::inf;
    return dmvnorm(w, mean, covariance) - this->strang_log_jacobian(w, 0.5*h, at);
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
  ilike::stop("sde: a step draws the whole state, not one variable.");
}

arma::mat SDEKernel::specific_gradient_of_log(const std::string &variable,
                                              const Particle &proposed_particle,
                                              const Particle &old_particle)
{
  ilike::stop("sde: the gradient of a scheme's step is not written.");
}

arma::mat SDEKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                        const Particle &proposed_particle,
                                                        const Particle &old_particle)
{
  ilike::stop("sde: the gradient of a scheme's step is not written.");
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
