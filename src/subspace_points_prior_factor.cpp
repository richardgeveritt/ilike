#include "subspace_points_prior_factor.h"

namespace ilike
{

SubspacePointsPriorFactor::SubspacePointsPriorFactor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &variable_in)
  : DistributionFactor(), basis(basis_in), variable(variable_in)
{
}

SubspacePointsPriorFactor::~SubspacePointsPriorFactor()
{
}

SubspacePointsPriorFactor::SubspacePointsPriorFactor(const SubspacePointsPriorFactor &another)
  : DistributionFactor(another), basis(another.basis), variable(another.variable)
{
}

void SubspacePointsPriorFactor::operator=(const SubspacePointsPriorFactor &another)
{
  if (this == &another)
    return;
  DistributionFactor::operator=(another);
  this->basis = another.basis;
  this->variable = another.variable;
}

Factor* SubspacePointsPriorFactor::duplicate() const
{
  return new SubspacePointsPriorFactor(*this);
}

DistributionFactor* SubspacePointsPriorFactor::distribution_factor_duplicate() const
{
  return new SubspacePointsPriorFactor(*this);
}

void SubspacePointsPriorFactor::a_prior(arma::mat &inverse_covariance, double &log_determinant) const
{
  const arma::mat &A = this->basis->block_matrix("active");
  arma::mat S = arma::symmatu(A.t()*this->basis->prior_covariance_matrix()*A);
  inverse_covariance = arma::inv_sympd(S);
  log_determinant = arma::log_det_sympd(S);
}

double SubspacePointsPriorFactor::distribution_evaluate(const Parameters &input) const
{
  if (!this->basis->is_estimated())
    return 0.0;
  const arma::mat &T = input[this->variable];
  const size_t N = T.n_rows;
  arma::colvec a = this->basis->block_matrix("active").t()*(T.row(0).t() - this->basis->get_centre());
  arma::mat inverse_covariance;
  double log_determinant;
  this->a_prior(inverse_covariance, log_determinant);
  double log_p_a = -0.5*(double(a.n_elem)*std::log(2.0*M_PI) + log_determinant + arma::as_scalar(a.t()*inverse_covariance*a));
  return -(double(N) - 1.0)*log_p_a;
}

arma::mat SubspacePointsPriorFactor::distribution_evaluate_gradient(const std::string &variable_in, const Parameters &input) const
{
  const arma::mat &T = input[this->variable];
  arma::mat gradient(arma::size(T), arma::fill::zeros);
  if ((variable_in != this->variable) || !this->basis->is_estimated())
    return gradient;
  const size_t N = T.n_rows;
  const arma::mat &A = this->basis->block_matrix("active");
  arma::colvec a = A.t()*(T.row(0).t() - this->basis->get_centre());
  arma::mat inverse_covariance;
  double log_determinant;
  this->a_prior(inverse_covariance, log_determinant);
  // d/dT_1 of -(N - 1) log p_a(A'(T_1 - c)) = (N - 1) A S^-1 a
  gradient.row(0) = ((double(N) - 1.0)*(A*(inverse_covariance*a))).t();
  return gradient;
}

}
