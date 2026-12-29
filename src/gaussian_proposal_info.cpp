#include <mutex>
#include "hooks.h"
#include "gaussian_proposal_info.h"
#include "utils.h"

namespace ilike
{
GaussianProposalInfo::GaussianProposalInfo()
: scale(1.0)
{
}

GaussianProposalInfo::GaussianProposalInfo(const double &mean_in,
                                           const double &sd_in)
: scale(1.0)
{
  this->mean = mean_in;
  arma::mat cov(1, 1, arma::fill::value(pow(sd_in,2.0)));
  this->set_covariance(cov);
}

GaussianProposalInfo::GaussianProposalInfo(const double &sd_in)
: scale(1.0)
{
  arma::mat cov(1, 1, arma::fill::value(pow(sd_in,2.0)));
  this->set_covariance(cov);
}

GaussianProposalInfo::GaussianProposalInfo(const arma::mat &covariance_in)
: scale(1.0)
{
  this->set_covariance(covariance_in);
}

GaussianProposalInfo::GaussianProposalInfo(const arma::mat &covariance_in,
                                           double scale_in)
{
  this->set_covariance(covariance_in);
  this->scale = scale_in;
}

GaussianProposalInfo::GaussianProposalInfo(const arma::colvec &mean_in)
: scale(1.0)
{
  this->mean = mean_in;
}

GaussianProposalInfo::GaussianProposalInfo(const arma::colvec &mean_in,
                                           const arma::mat &covariance_in)
: scale(1.0)
{
  this->mean = mean_in;
  this->set_covariance(covariance_in);
}

GaussianProposalInfo::GaussianProposalInfo(const arma::colvec &mean_in,
                                           const arma::mat &covariance_in,
                                           double scale_in)
{
  this->mean = mean_in;
  this->set_covariance(covariance_in);
  this->scale = scale_in;
}

GaussianProposalInfo::~GaussianProposalInfo()
{
  
}

//Copy constructor for the GaussianProposalInfo class.
GaussianProposalInfo::GaussianProposalInfo(const GaussianProposalInfo &another)
{
  this->make_copy(another);
}

GaussianProposalInfo& GaussianProposalInfo::operator=(const GaussianProposalInfo &another)
{
  if(this == &another){ //if a==a
    return *this;
  }
  
  this->make_copy(another);
  return *this;
}

GaussianProposalInfo* GaussianProposalInfo::duplicate() const
{
  return( new GaussianProposalInfo(*this));
}

void GaussianProposalInfo::make_copy(const GaussianProposalInfo &another)
{
  this->diagonal = another.diagonal;
  this->covariance = another.covariance;
  this->A = another.A;
  this->chol = another.chol;
  this->chol_lower = another.chol_lower;
  this->inv = another.inv;
  this->logdet = another.logdet;
  this->inv_chol = another.inv_chol;
  this->mean = another.mean;
  this->scale = another.scale;
  this->rest_names = another.rest_names;
  this->regression = another.regression;
  this->rest_mean = another.rest_mean;
}

void GaussianProposalInfo::set_conditional_mean(const std::vector<std::string> &rest_names_in,
                                                const arma::mat &regression_in,
                                                const arma::colvec &rest_mean_in)
{
  this->rest_names = rest_names_in;
  this->regression = regression_in;
  this->rest_mean = rest_mean_in;
}

arma::colvec GaussianProposalInfo::mean_at(const Parameters &parameters) const
{
  if (this->rest_names.empty())
    return this->mean;
  return this->mean + this->regression*(parameters.get_colvec(this->rest_names) - this->rest_mean);
}

//Move constructor for the GaussianProposalInfo class.
GaussianProposalInfo::GaussianProposalInfo(GaussianProposalInfo &&another)
: mean(), covariance(), scale(), chol(), inv(), inv_chol(), logdet()
{
  this->make_copy(std::move(another));
}

GaussianProposalInfo& GaussianProposalInfo::operator=(GaussianProposalInfo &&another)
{
  if(this == &another){ //if a==a
    return *this;
  }
  
  this->make_copy(std::move(another));
  return *this;
}

void GaussianProposalInfo::make_copy(GaussianProposalInfo &&another)
{
  this->diagonal = std::move(another.diagonal);
  this->covariance = std::move(another.covariance);
  this->A = std::move(another.A);
  this->chol = std::move(another.chol);
  this->chol_lower = std::move(another.chol_lower);
  this->inv = std::move(another.inv);
  this->logdet = std::move(another.logdet);
  this->inv_chol = std::move(another.inv_chol);
  this->mean = std::move(another.mean);
  this->scale = std::move(another.scale);
  this->rest_names = std::move(another.rest_names);
  this->regression = std::move(another.regression);
  this->rest_mean = std::move(another.rest_mean);
  
  another.covariance = arma::mat();
  another.A = arma::mat();
  another.chol = arma::mat();
  another.chol_lower = arma::mat();
  another.inv = arma::mat();
  another.logdet = 0.0;
  another.inv_chol = arma::mat();
  another.mean = arma::colvec();
  another.scale = Scale();
}

void GaussianProposalInfo::set_mean(const arma::colvec &mean_in)
{
  this->mean = mean_in;
}

void GaussianProposalInfo::set_diagonal_covariance(const arma::colvec &variances_in)
{
  if ((variances_in.n_elem == 0) || !variances_in.is_finite() || arma::any(variances_in <= 0.0))
    ilike::stop("GaussianProposalInfo::set_diagonal_covariance - the variances must be positive numbers.");
  this->covariance.reset();
  this->chol.reset();
  this->chol_lower.reset();
  this->inv.reset();
  this->inv_chol.reset();
  this->logdet = arma::accu(arma::log(variances_in));
  this->diagonal = std::make_shared<const arma::colvec>(variances_in);
}

void GaussianProposalInfo::make_dense() const
{
  if (this->diagonal == nullptr)
    return;
  static std::mutex making;
  std::lock_guard<std::mutex> lock(making);
  if (this->covariance.n_rows == this->diagonal->n_elem)
    return;
  const arma::colvec sd = arma::sqrt(*this->diagonal);
  this->chol = arma::diagmat(sd);
  this->chol_lower = this->chol;
  this->inv_chol = arma::diagmat(1.0/sd);
  this->inv = arma::diagmat(1.0/(*this->diagonal));
  this->covariance = arma::diagmat(*this->diagonal); // (last: its size says that they are made)
}

void GaussianProposalInfo::forget_diagonal()
{
  if (this->diagonal == nullptr)
    return;
  this->make_dense();
  this->diagonal.reset();
}

void GaussianProposalInfo::set_covariance(const arma::mat &covariance_in)
{
  this->diagonal.reset();
  this->covariance = covariance_in;
  if ( (this->covariance.n_rows!=0) && (this->covariance.n_cols!=0) )
  {
    this->covariance = (this->covariance + this->covariance.t())/2.0;
    if (!this->covariance.is_sympd())
    {
      ilike::stop("GaussianRandomWalkProposalKernel::setup_covariances - covariance matrix is not sympd.");
    }
    this->chol= arma::chol(this->covariance);
    this->chol_lower = this->chol.t();
    this->inv_chol = arma::inv(this->chol);
    this->inv = this->inv_chol*arma::trans(this->inv_chol);
    this->logdet = chol2logdet(this->chol);
  }
}

void GaussianProposalInfo::set_A(const arma::mat &A_in)
{
  this->A = A_in;
}

void GaussianProposalInfo::set_covariance_info()
{
  this->forget_diagonal();
  if ( (this->covariance.n_rows!=0) && (this->covariance.n_cols!=0) )
  {
    this->covariance = (this->covariance + this->covariance.t())/2.0;
    if (!this->covariance.is_sympd())
    {
      ilike::stop("GaussianRandomWalkProposalKernel::set_covariance_info - covariance matrix is not sympd.");
    }
    this->chol= arma::chol(this->covariance);
    this->chol_lower = this->chol.t();
    this->inv_chol = arma::inv(this->chol);
    this->inv = this->inv_chol*arma::trans(this->inv_chol);
    this->logdet = chol2logdet(this->chol);
  }
}

const arma::colvec& GaussianProposalInfo::get_mean() const
{
  return this->mean;
}

const arma::mat& GaussianProposalInfo::get_covariance() const
{
  this->make_dense();
  return this->covariance;
}

arma::mat GaussianProposalInfo::get_A() const
{
  return this->A;
}

double GaussianProposalInfo::get_double_scale() const
{
  return this->scale.get_constant();
}

Scale GaussianProposalInfo::get_scale() const
{
  return this->scale;
}

const arma::mat& GaussianProposalInfo::get_chol() const
{
  this->make_dense();
  return this->chol;
}

const arma::mat& GaussianProposalInfo::get_chol_lower() const
{
  this->make_dense();
  return this->chol_lower;
}

const arma::mat& GaussianProposalInfo::get_inv() const
{
  this->make_dense();
  return this->inv;
}

const arma::mat& GaussianProposalInfo::get_inv_chol() const
{
  this->make_dense();
  return this->inv_chol;
}

double GaussianProposalInfo::get_logdet() const
{
  return this->logdet;
}

arma::colvec& GaussianProposalInfo::get_mean()
{
  return this->mean;
}

arma::mat& GaussianProposalInfo::get_covariance()
{
  this->forget_diagonal();
  return this->covariance;
}

arma::mat& GaussianProposalInfo::get_A()
{
  return this->A;
}

double& GaussianProposalInfo::get_double_scale()
{
  return this->scale.get_constant();
}

Scale& GaussianProposalInfo::get_scale()
{
  return this->scale;
}

arma::mat& GaussianProposalInfo::get_chol()
{
  this->forget_diagonal();
  return this->chol;
}

arma::mat& GaussianProposalInfo::get_inv()
{
  this->forget_diagonal();
  return this->inv;
}

arma::mat& GaussianProposalInfo::get_inv_chol()
{
  this->forget_diagonal();
  return this->inv_chol;
}

double& GaussianProposalInfo::get_logdet()
{
  this->forget_diagonal();
  return this->logdet;
}
}
