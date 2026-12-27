#include <iterator>
#include "loggaussian_distribution_factor.h"

namespace ilike
{
LogGaussianDistributionFactor::LogGaussianDistributionFactor()
:DistributionFactor()
{
}

LogGaussianDistributionFactor::LogGaussianDistributionFactor(const std::string &variable_name_in,
                                                             const double &mean_in,
                                                             const double &covariance_in)
:DistributionFactor()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,covariance_in);
}

LogGaussianDistributionFactor::LogGaussianDistributionFactor(const std::string &variable_name_in,
                                                             const arma::colvec &mean_in,
                                                             const arma::mat &covariance_in)
:DistributionFactor()
{
  this->proposal_info[variable_name_in] = GaussianProposalInfo(mean_in,covariance_in);
}

LogGaussianDistributionFactor::LogGaussianDistributionFactor(const std::vector<std::string> &variable_names_in,
                                                             const std::vector<arma::colvec> &means_in,
                                                             const std::vector<arma::mat> &covariances_in)
:DistributionFactor()
{
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(means_in[i],covariances_in[i]);
  }
}

LogGaussianDistributionFactor::~LogGaussianDistributionFactor()
{
}

LogGaussianDistributionFactor::LogGaussianDistributionFactor(const LogGaussianDistributionFactor &another)
:DistributionFactor(another)
{
  this->make_copy(another);
}

void LogGaussianDistributionFactor::operator=(const LogGaussianDistributionFactor &another)
{
  if(this == &another)
    return;
  
  DistributionFactor::operator=(another);
  this->make_copy(another);
}

Factor* LogGaussianDistributionFactor::duplicate() const
{
  return( new LogGaussianDistributionFactor(*this));
}

DistributionFactor* LogGaussianDistributionFactor::distribution_factor_duplicate() const
{
  return( new LogGaussianDistributionFactor(*this));
}

void LogGaussianDistributionFactor::make_copy(const LogGaussianDistributionFactor &another)
{
  this->proposal_info = another.proposal_info;
}

double LogGaussianDistributionFactor::distribution_evaluate(const Parameters &input) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = i->second.get_mean();
    double scale = i->second.get_double_scale();
    double dim = double(mean.n_rows);
    output = output + dmvlnorm_using_precomp(input.get_colvec(i->first),
                                             mean,
                                             (1.0/scale)*i->second.get_inv(),
                                             dim*log(scale)+i->second.get_logdet());
  }
  return output;
}

// log f = -sum_i log x_i - (log x - m)^T P (log x - m)/2 + constant, for x > 0:
// with r = P (log x - m), the gradient is -(1 + r_i)/x_i and the second
// derivative -P_ij/(x_i x_j) + 1{i = j} (1 + r_i)/x_i^2
static bool log_residual(const GaussianProposalInfo &info, const arma::colvec &x, arma::mat &P, arma::colvec &r)
{
  if (arma::any(x <= 0.0))
    return false; // (the density is 0)
  P = (1.0/info.get_double_scale())*info.get_inv();
  r = P*(arma::log(x) - info.get_mean());
  return true;
}

arma::mat LogGaussianDistributionFactor::distribution_evaluate_gradient(const std::string &variable,
                                                                        const Parameters &input) const
{
  const arma::mat &value = input[variable];
  auto found = this->proposal_info.find(variable);
  if (found == this->proposal_info.end())
    return arma::mat(value.n_rows, value.n_cols, arma::fill::zeros);
  const arma::colvec x = arma::vectorise(value);
  arma::mat P;
  arma::colvec r;
  if (!log_residual(found->second, x, P, r))
    return arma::mat(value.n_rows, value.n_cols, arma::fill::value(arma::datum::nan));
  return arma::reshape(arma::mat(-(1.0 + r)/x), value.n_rows, value.n_cols);
}

arma::mat LogGaussianDistributionFactor::evaluate_second_gradient(const std::string &variable1,
                                                                  const std::string &variable2,
                                                                  const Parameters &input) const
{
  auto found = this->proposal_info.find(variable1);
  if ((variable1 != variable2) || (found == this->proposal_info.end()))
    return arma::mat(input[variable1].n_elem, input[variable2].n_elem, arma::fill::zeros);
  const arma::colvec x = arma::vectorise(input[variable1]);
  arma::mat P;
  arma::colvec r;
  if (!log_residual(found->second, x, P, r))
    return arma::mat(x.n_elem, x.n_elem, arma::fill::value(arma::datum::nan));
  arma::mat h = -P/(x*x.t());
  h.diag() += (1.0 + r)/arma::square(x);
  return h;
}
}
