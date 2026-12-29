#include "quadratic_policy.h"
#include "hooks.h"

namespace ilike
{

QuadraticPolicy::QuadraticPolicy(const std::vector<std::string> &variables_in,
                                 const std::string &index_name_in,
                                 size_t first_index_in,
                                 size_t steps_in,
                                 size_t dimension_in)
: variables(variables_in), index_name(index_name_in), first_index(first_index_in), d(dimension_in)
{
  this->A.assign(steps_in, arma::mat(dimension_in, dimension_in, arma::fill::zeros));
  this->b.assign(steps_in, arma::colvec(dimension_in, arma::fill::zeros));
  this->c.assign(steps_in, 0.0);
}

void QuadraticPolicy::set_step(size_t k, const arma::mat &A_in, const arma::colvec &b_in, double c_in)
{
  if (k >= this->A.size())
    ilike::stop("twisting: the policy has " + std::to_string(this->A.size()) + " steps; step " + std::to_string(k) + " does not exist.");
  if ((A_in.n_rows != this->d) || (A_in.n_cols != this->d) || (b_in.n_elem != this->d))
    ilike::stop("twisting: the coefficients of step " + std::to_string(k) + " do not have the state's dimension (" + std::to_string(this->d) + ").");
  this->A[k] = 0.5*(A_in + A_in.t()); // (only the symmetric part enters x' A x)
  this->b[k] = b_in;
  this->c[k] = c_in;
}

size_t QuadraticPolicy::step_of_index(size_t time_index) const
{
  if (time_index < this->first_index)
    ilike::stop("twisting: a time index before the filter's first (internal error).");
  return time_index - this->first_index;
}

size_t QuadraticPolicy::step_of(const Parameters &parameters) const
{
  if (this->index_name.empty())
    return this->current_step;
  const arma::mat* index = parameters.find_vector(this->index_name);
  if ((index == NULL) || (index->n_elem == 0))
    ilike::stop("twisting: the particle does not hold the time index " + this->index_name + " (internal error).");
  double value = (*index)[0];
  return this->step_of_index(size_t(std::llround(value)));
}

arma::colvec QuadraticPolicy::stack(const Parameters &parameters) const
{
  return parameters.get_colvec(this->variables);
}

Parameters QuadraticPolicy::unstack(const arma::colvec &x, const Parameters &shapes) const
{
  Parameters output;
  arma::uword start = 0;
  for (const std::string &v : this->variables)
  {
    arma::mat shape = shapes[v];
    arma::uword n = shape.n_elem;
    if (start + n > x.n_elem)
      ilike::stop("twisting: the state does not have the policy's dimension (internal error).");
    output[v] = arma::reshape(x.subvec(start, start + n - 1), shape.n_rows, shape.n_cols);
    start += n;
  }
  if (start != x.n_elem)
    ilike::stop("twisting: the state does not have the policy's dimension (internal error).");
  return output;
}

double QuadraticPolicy::log_value(size_t k, const arma::colvec &x) const
{
  if (k >= this->A.size())
    return 0.0;
  return -(arma::as_scalar(x.t()*this->A[k]*x) + arma::dot(this->b[k], x) + this->c[k]);
}

void QuadraticPolicy::check_moments(const arma::colvec &m, const arma::mat &S) const
{
  if ((m.n_elem != this->d) || (S.n_rows != this->d) || (S.n_cols != this->d))
    ilike::stop("twisting: the kernel's state has dimension " + std::to_string(m.n_elem) + ", the policy's " + std::to_string(this->d) + ".");
}

double QuadraticPolicy::log_integral(size_t k, const arma::colvec &m, const arma::mat &S) const
{
  if (k >= this->A.size())
    return 0.0;
  this->check_moments(m, S);
  arma::mat S_inv = arma::inv_sympd(S);
  arma::mat P = S_inv + 2.0*this->A[k];
  arma::mat P_chol;
  if (!arma::chol(P_chol, P))
    ilike::stop("twisting: at " + this->describe_step(k) + ", the twisted kernel's precision is not positive definite.");
  arma::colvec h = S_inv*m - this->b[k];
  arma::colvec z = arma::solve(arma::trimatl(P_chol.t()), h);
  // log|I + 2 S A| = log|S| + log|P|
  double log_det_S, sign;
  arma::log_det(log_det_S, sign, S);
  double log_det_P = 2.0*arma::sum(arma::log(P_chol.diag()));
  return -0.5*(log_det_S + log_det_P) + 0.5*arma::dot(z, z) - 0.5*arma::as_scalar(m.t()*S_inv*m) - this->c[k];
}

void QuadraticPolicy::twisted_moments(size_t k, const arma::colvec &m, const arma::mat &S,
                                      arma::colvec &mean, arma::mat &covariance) const
{
  if (k >= this->A.size())
  {
    mean = m;
    covariance = S;
    return;
  }
  this->check_moments(m, S);
  arma::mat S_inv = arma::inv_sympd(S);
  arma::mat P = S_inv + 2.0*this->A[k];
  arma::mat P_chol;
  if (!arma::chol(P_chol, P))
    ilike::stop("twisting: at " + this->describe_step(k) + ", the twisted kernel's precision is not positive definite.");
  arma::mat P_inv = arma::inv_sympd(P);
  covariance = 0.5*(P_inv + P_inv.t());
  mean = covariance*(S_inv*m - this->b[k]);
}

void QuadraticPolicy::restrict(const arma::mat &A_in, const arma::colvec &b_in, double c_in,
                              const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                              arma::mat &A_out, arma::colvec &b_out, double &c_out)
{
  const arma::mat As = 0.5*(A_in + A_in.t());
  A_out = As.submat(free, free);
  b_out = arma::colvec(b_in.elem(free)) + 2.0*As.submat(free, fixed)*y;
  c_out = c_in + arma::as_scalar(y.t()*As.submat(fixed, fixed)*y) + arma::dot(arma::colvec(b_in.elem(fixed)), y);
}

double QuadraticPolicy::log_integral_given(size_t k, const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                                           const arma::colvec &m, const arma::mat &S) const
{
  if (k >= this->A.size())
    return 0.0;
  arma::mat Ar;
  arma::colvec br;
  double cr;
  QuadraticPolicy::restrict(this->A[k], this->b[k], this->c[k], fixed, free, y, Ar, br, cr);
  double value;
  if (!QuadraticPolicy::log_gaussian_integral(m, S, Ar, br, cr, value))
    ilike::stop("twisting: at " + this->describe_step(k) + ", the twisted kernel's precision is not positive definite.");
  return value;
}

void QuadraticPolicy::twisted_moments_given(size_t k, const arma::uvec &fixed, const arma::uvec &free, const arma::colvec &y,
                                            const arma::colvec &m, const arma::mat &S,
                                            arma::colvec &mean, arma::mat &covariance) const
{
  if (k >= this->A.size())
  {
    mean = m;
    covariance = S;
    return;
  }
  arma::mat Ar;
  arma::colvec br;
  double cr;
  QuadraticPolicy::restrict(this->A[k], this->b[k], this->c[k], fixed, free, y, Ar, br, cr);
  arma::mat S_inv = arma::inv_sympd(0.5*(S + S.t()));
  arma::mat P = S_inv + 2.0*Ar;
  P = 0.5*(P + P.t());
  arma::mat P_chol;
  if (!arma::chol(P_chol, P))
    ilike::stop("twisting: at " + this->describe_step(k) + ", the twisted kernel's precision is not positive definite.");
  arma::mat P_inv = arma::inv_sympd(P);
  covariance = 0.5*(P_inv + P_inv.t());
  mean = covariance*(S_inv*m - br);
}

std::string QuadraticPolicy::describe_step(size_t k) const
{
  return "step " + std::to_string(k) + " (time index " + std::to_string(k + this->first_index) + ")";
}


bool QuadraticPolicy::log_gaussian_integral(const arma::colvec &m, const arma::mat &S,
                                            const arma::mat &A, const arma::colvec &b, double c,
                                            double &value)
{
  arma::mat S_inv;
  if (!arma::inv_sympd(S_inv, S))
    return false;
  arma::mat P = S_inv + 2.0*A;
  P = 0.5*(P + P.t());
  arma::mat P_chol;
  if (!arma::chol(P_chol, P))
    return false;
  arma::colvec h = S_inv*m - b;
  arma::colvec z = arma::solve(arma::trimatl(P_chol.t()), h);
  double log_det_S, sign;
  arma::log_det(log_det_S, sign, S);
  double log_det_P = 2.0*arma::sum(arma::log(P_chol.diag()));
  value = -0.5*(log_det_S + log_det_P) + 0.5*arma::dot(z, z) - 0.5*arma::as_scalar(m.t()*S_inv*m) - c;
  return true;
}

bool QuadraticPolicy::fit_quadratic(const arma::mat &X, const arma::colvec &v,
                                    arma::mat &A, arma::colvec &b, double &c, bool diagonal)
{
  const arma::uword n = X.n_rows, d = X.n_cols;
  if (diagonal)
  {
    // (TW-S3) A diagonal: features x_i^2, x, 1
    const arma::uword q = 2*d + 1;
    if (n < q)
      return false;
    arma::mat F(n, q);
    F.cols(0, d - 1) = X % X;
    F.cols(d, 2*d - 1) = X;
    F.col(2*d) = arma::ones<arma::colvec>(n);
    arma::colvec theta;
    if (!arma::solve(theta, F, v, arma::solve_opts::no_approx) || !theta.is_finite())
      return false;
    A = arma::diagmat(theta.subvec(0, d - 1));
    b = theta.subvec(d, 2*d - 1);
    c = theta(2*d);
    return true;
  }
  const arma::uword q = d*(d + 1)/2 + d + 1;
  if (n < q)
    return false;
  arma::mat F(n, q);
  arma::uword column = 0;
  for (arma::uword i = 0; i < d; ++i)
    for (arma::uword j = i; j < d; ++j)
      F.col(column++) = X.col(i) % X.col(j);
  for (arma::uword i = 0; i < d; ++i)
    F.col(column++) = X.col(i);
  F.col(column) = arma::ones<arma::colvec>(n);
  arma::colvec theta;
  if (!arma::solve(theta, F, v, arma::solve_opts::no_approx))
    return false;
  if (!theta.is_finite())
    return false;
  A.zeros(d, d);
  column = 0;
  for (arma::uword i = 0; i < d; ++i)
    for (arma::uword j = i; j < d; ++j)
    {
      if (i == j)
        A(i, i) = theta(column);
      else
      {
        A(i, j) = 0.5*theta(column);
        A(j, i) = 0.5*theta(column);
      }
      ++column;
    }
  b = theta.subvec(column, column + d - 1);
  c = theta(column + d);
  return true;
}

void QuadraticPolicy::add_to_step(size_t k, const arma::mat &A_in, const arma::colvec &b_in, double c_in)
{
  this->set_step(k, this->A[k] + A_in, this->b[k] + b_in, this->c[k] + c_in);
}

void QuadraticPolicy::reset()
{
  for (size_t k = 0; k < this->A.size(); ++k)
  {
    this->A[k].zeros();
    this->b[k].zeros();
    this->c[k] = 0.0;
  }
}

void QuadraticPolicy::set_state(const std::vector<std::string> &variables_in, size_t dimension_in)
{
  this->variables = variables_in;
  this->d = dimension_in;
  const size_t steps = this->A.size();
  this->A.assign(steps, arma::mat(dimension_in, dimension_in, arma::fill::zeros));
  this->b.assign(steps, arma::colvec(dimension_in, arma::fill::zeros));
  this->c.assign(steps, 0.0);
}
}
