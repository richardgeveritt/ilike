#include "categorical_transition_kernel.h"
#include "hooks.h"
#include "distributions.h"

namespace ilike
{

CategoricalTransitionKernel::CategoricalTransitionKernel()
:ProposalKernel()
{
}

CategoricalTransitionKernel::~CategoricalTransitionKernel()
{
}

CategoricalTransitionKernel::CategoricalTransitionKernel(const std::string &variable_in,
                                                         GetMatrixPtr matrix_in)
:ProposalKernel()
{
  this->variable = variable_in;
  this->matrix = matrix_in;
}

CategoricalTransitionKernel::CategoricalTransitionKernel(const CategoricalTransitionKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void CategoricalTransitionKernel::operator=(const CategoricalTransitionKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* CategoricalTransitionKernel::duplicate() const
{
  return new CategoricalTransitionKernel(*this);
}

ProposalKernel* CategoricalTransitionKernel::proposal_kernel_duplicate() const
{
  return new CategoricalTransitionKernel(*this);
}

void CategoricalTransitionKernel::make_copy(const CategoricalTransitionKernel &another)
{
  this->variable = another.variable;
  this->matrix = another.matrix;
  this->vjp = another.vjp;
  this->hvp = another.hvp;
  this->numeric = another.numeric;
}

arma::mat CategoricalTransitionKernel::transition_matrix(const Parameters &parameters, bool* valid) const
{
  arma::mat P = this->matrix(parameters);
  if ((P.n_rows != P.n_cols) || (P.n_rows == 0))
    ilike::stop("transition " + this->variable + " = categorical(matrix = P): P is " + std::to_string(P.n_rows) + " x " +
               std::to_string(P.n_cols) + "; it is square, one row and one column per value of " + this->variable + ".");
  if (valid != NULL)
    *valid = true;
  for (arma::uword i = 0; i < P.n_rows; ++i)
    for (arma::uword j = 0; j < P.n_cols; ++j)
      if (!(P(i, j) >= 0.0) || !(P(i, j) <= 1.0))
      {
        if (valid == NULL)
          ilike::stop("transition " + this->variable + " = categorical(matrix = P): P[" + std::to_string(i + 1) + ", " +
                     std::to_string(j + 1) + "] is " + std::to_string(P(i, j)) + " at these parameters; each entry is a "
                     "probability, between 0 and 1.");
        *valid = false;
        return P;
      }
  for (arma::uword i = 0; i < P.n_rows; ++i)
  {
    const double total = arma::accu(P.row(i));
    if (std::abs(total - 1.0) > 1e-8)
      ilike::stop("transition " + this->variable + " = categorical(matrix = P): row " + std::to_string(i + 1) + " of P sums to " +
                 std::to_string(total) + "; each row is the distribution of the next value, so it sums to 1.");
  }
  return P;
}

size_t CategoricalTransitionKernel::value_of(const Parameters &parameters, size_t K, const std::string &which) const
{
  const arma::mat x = parameters[this->variable];
  if (x.n_elem != 1)
    ilike::stop("transition " + this->variable + " = categorical(…): the state " + this->variable + " has " +
               std::to_string(x.n_elem) + " elements; it is one value, 1 to K.");
  const double v = x(0);
  if ((v < 1.0) || (v > double(K)) || (v != std::floor(v)))
    ilike::stop("transition " + this->variable + " = categorical(…): the " + which + " value of " + this->variable + " is " +
               std::to_string(v) + "; it is a whole number from 1 to " + std::to_string(K) + " (the size of the matrix).");
  return size_t(v);
}

double CategoricalTransitionKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                             const Parameters &old_parameters) const
{
  // the matrix may read the parameters and the time: those of the old
  // (conditioned-on) side, which hold the step's time variables
  bool valid = true;
  const arma::mat P = this->transition_matrix(old_parameters, &valid);
  if (!valid)
    return -arma::datum::inf;
  const size_t from = this->value_of(old_parameters, P.n_rows, "previous");
  const arma::mat x = proposed_parameters[this->variable];
  if (x.n_elem != 1)
    return -arma::datum::inf;
  const double v = x(0);
  if ((v < 1.0) || (v > double(P.n_cols)) || (v != std::floor(v)))
    return -arma::datum::inf;
  return std::log(P(from - 1, size_t(v) - 1));
}

double CategoricalTransitionKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                             const Particle &old_particle) const
{
  return this->specific_evaluate_kernel_from_parameters(proposed_particle.get_transformed_parameters(this),
                                                        old_particle.get_transformed_parameters(this));
}

double CategoricalTransitionKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                       const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

Parameters CategoricalTransitionKernel::simulate(RandomNumberGenerator &rng,
                                                 const Particle &particle) const
{
  const Parameters &old_parameters = particle.get_transformed_parameters(this);
  const arma::mat P = this->transition_matrix(old_parameters);
  const size_t from = this->value_of(old_parameters, P.n_rows, "previous");
  // one uniform, inverted through the row's cumulative sums
  const double u = runif(rng);
  double cumulative = 0.0;
  size_t to = P.n_cols;
  for (arma::uword j = 0; j < P.n_cols; ++j)
  {
    cumulative = cumulative + P(from - 1, j);
    if (u < cumulative)
    {
      to = j + 1;
      break;
    }
  }
  Parameters output;
  output[this->variable] = arma::mat(1, 1, arma::fill::value(double(to)));
  return output;
}

Parameters CategoricalTransitionKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                           const Particle &particle) const
{
  return this->simulate(rng, particle);
}

Parameters CategoricalTransitionKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                           const std::string &variable_in,
                                                           const Particle &particle) const
{
  if (variable_in != this->variable)
    ilike::stop("transition " + this->variable + " = categorical(…) draws " + this->variable + " only, not " + variable_in + ".");
  return this->simulate(rng, particle);
}

arma::mat CategoricalTransitionKernel::specific_gradient_of_log(const std::string &variable_in,
                                                                const Particle &proposed_particle,
                                                                const Particle &old_particle)
{
  ilike::stop("transition " + this->variable + " = categorical(…): the state takes values 1 to K, so the transition "
             "has no gradient in it.");
}

arma::mat CategoricalTransitionKernel::specific_subsample_gradient_of_log(const std::string &variable_in,
                                                                          const Particle &proposed_particle,
                                                                          const Particle &old_particle)
{
  return this->specific_gradient_of_log(variable_in, proposed_particle, old_particle);
}

bool CategoricalTransitionKernel::has_parameter_gradient(const std::string &variable_in) const
{
  return (ProposalKernel::transform == NULL) && (variable_in != this->variable) && (this->numeric || (this->vjp != NULL));
}

// d/dtheta log P(i, j) = <E_ij / P(i, j), dP/dtheta>: the vector-Jacobian
// product of P with that adjoint (zero when P is numbers)
arma::mat CategoricalTransitionKernel::parameter_gradient_of_log(const std::string &variable_in,
                                                                 const Parameters &proposed_parameters,
                                                                 const Parameters &old_parameters) const
{
  const arma::mat theta = old_parameters[variable_in];
  if (this->numeric)
    return arma::mat(theta.n_rows, theta.n_cols, arma::fill::zeros);
  const arma::mat P = this->transition_matrix(old_parameters);
  const size_t from = this->value_of(old_parameters, P.n_rows, "previous");
  const size_t to = this->value_of(proposed_parameters, P.n_cols, "new");
  arma::mat adjoint(P.n_rows, P.n_cols, arma::fill::zeros);
  adjoint(from - 1, to - 1) = 1.0/P(from - 1, to - 1);
  return this->vjp(variable_in, adjoint, old_parameters);
}

arma::mat CategoricalTransitionKernel::weighted_parameter_gradient_of_log(const std::string &variable_in, const arma::mat &weights,
                                                                          const Parameters &old_parameters) const
{
  const arma::mat theta = old_parameters[variable_in];
  if (this->numeric)
    return arma::mat(theta.n_rows, theta.n_cols, arma::fill::zeros);
  if (this->vjp == NULL)
    ilike::stop("transition " + this->variable + " = categorical(matrix = P): P has no exact gradient in " + variable_in +
               " (write it as numbers, an expression of the parameters, or a C++ template on the number type).");
  const arma::mat P = this->transition_matrix(old_parameters);
  arma::mat adjoint(P.n_rows, P.n_cols, arma::fill::zeros);
  for (arma::uword k = 0; k < P.n_elem; ++k)
    if (P(k) > 0.0)
      adjoint(k) = weights(k)/P(k);
  return this->vjp(variable_in, adjoint, old_parameters);
}

arma::mat CategoricalTransitionKernel::adjoint_gradient(const std::string &variable_in, const arma::mat &adjoint,
                                                        const Parameters &old_parameters) const
{
  const arma::mat theta = old_parameters[variable_in];
  if (this->numeric)
    return arma::mat(theta.n_rows, theta.n_cols, arma::fill::zeros);
  if (this->vjp == NULL)
    ilike::stop("transition " + this->variable + " = categorical(matrix = P): P has no exact gradient in " + variable_in + ".");
  return this->vjp(variable_in, adjoint, old_parameters);
}

std::vector<arma::colvec> CategoricalTransitionKernel::parameter_gradients_of_log(const std::string &variable_in,
                                                                                const Parameters &old_parameters) const
{
  const arma::mat theta = old_parameters[variable_in];
  const arma::mat P = this->transition_matrix(old_parameters);
  std::vector<arma::colvec> out(P.n_elem, arma::colvec(theta.n_elem, arma::fill::zeros));
  if (this->numeric)
    return out;
  if (this->vjp == NULL)
    ilike::stop("transition " + this->variable + " = categorical(matrix = P): P has no exact gradient in " + variable_in + ".");
  for (arma::uword k = 0; k < P.n_elem; ++k)
    if (P(k) > 0.0)
    {
      arma::mat adjoint(P.n_rows, P.n_cols, arma::fill::zeros);
      adjoint(k) = 1.0/P(k);
      out[k] = arma::vectorise(this->vjp(variable_in, adjoint, old_parameters));
    }
  return out;
}

arma::mat CategoricalTransitionKernel::weighted_parameter_hessian_of_log(const std::string &variable1, const std::string &variable2,
                                                                         const arma::mat &weights, const Parameters &old_parameters) const
{
  const arma::mat theta1 = old_parameters[variable1], theta2 = old_parameters[variable2];
  arma::mat H(theta1.n_elem, theta2.n_elem, arma::fill::zeros);
  if (this->numeric)
    return H;
  if ((this->vjp == NULL) || (this->hvp == NULL))
    ilike::stop("transition " + this->variable + " = categorical(matrix = P): P has no exact second derivatives (write it as "
               "numbers, an expression of the parameters, or a C++ template on the number type).");
  const arma::mat P = this->transition_matrix(old_parameters);
  arma::mat adjoint(P.n_rows, P.n_cols, arma::fill::zeros);
  for (arma::uword k = 0; k < P.n_elem; ++k)
    if (P(k) > 0.0)
      adjoint(k) = weights(k)/P(k);
  H = this->hvp(variable1, variable2, adjoint, old_parameters);
  // d^2 log P = d^2 P / P - dP dP^T / P^2: the second part from the
  // gradients of log P (dP/P), weighted
  const std::vector<arma::colvec> g1 = this->parameter_gradients_of_log(variable1, old_parameters);
  const std::vector<arma::colvec> g2 = (variable1 == variable2) ? g1 : this->parameter_gradients_of_log(variable2, old_parameters);
  for (arma::uword k = 0; k < P.n_elem; ++k)
    if ((P(k) > 0.0) && (weights(k) != 0.0))
      H = H - weights(k)*g1[k]*g2[k].t();
  return H;
}

void CategoricalTransitionKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
}

GradientEstimatorOutput* CategoricalTransitionKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> CategoricalTransitionKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void CategoricalTransitionKernel::set_index(Index* index_in)
{
}

void CategoricalTransitionKernel::set_index_if_null(Index* index_in)
{
}

bool CategoricalTransitionKernel::can_be_evaluated() const
{
  return true;
}

void CategoricalTransitionKernel::set_data(Data* data_in)
{
}

}
