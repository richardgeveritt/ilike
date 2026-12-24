#ifndef GAUSSIANPROPOSALINFO_H
#define GAUSSIANPROPOSALINFO_H

#include <memory>
#include <RcppArmadillo.h>
using namespace Rcpp;

#include "scale.h"
#include "parameters.h"

namespace ilike
{

class GaussianProposalInfo
{
  
public:
  
  GaussianProposalInfo();
  
  virtual ~GaussianProposalInfo();
  
  GaussianProposalInfo(const double &mean_in,
                       const double &sd_in);
  
  GaussianProposalInfo(const double &sd_in);
  
  GaussianProposalInfo(const arma::colvec &mean_in);
  GaussianProposalInfo(const arma::mat &covariance_in);
  GaussianProposalInfo(const arma::mat &covariance_in,
                       double scale_in);
  GaussianProposalInfo(const arma::colvec &mean_in,
                       const arma::mat &covariance_in);
  GaussianProposalInfo(const arma::colvec &mean_in,
                       const arma::mat &covariance_in,
                       double scale_in);
  
  GaussianProposalInfo(const GaussianProposalInfo &another);
  
  GaussianProposalInfo& operator=(const GaussianProposalInfo &another);
  GaussianProposalInfo* duplicate() const;
  
  GaussianProposalInfo(GaussianProposalInfo &&another);
  GaussianProposalInfo& operator=(GaussianProposalInfo &&another);
  
  void set_mean(const arma::colvec &mean_in);
  void set_covariance(const arma::mat &covariance_in);
  void set_A(const arma::mat &A_in);
  void set_covariance_info();

  // A diagonal covariance, given by its variances: only these are kept, and the
  // d x d matrices above are made when one of them is asked for (a mass matrix
  // of thousands of parameters is then not a dense matrix). get_diagonal is
  // NULL when the covariance was given as a matrix.
  void set_diagonal_covariance(const arma::colvec &variances_in);
  const arma::colvec* get_diagonal() const { return this->diagonal.get(); }
  
  const arma::colvec& get_mean() const;
  arma::mat get_A() const;
  const arma::mat& get_covariance() const;
  double get_double_scale() const;
  Scale get_scale() const;
  const arma::mat& get_chol() const;
  // Lower-triangular factor L = chol^T (covariance = L L^T), kept so that
  // simulation can use L z: with R's reference BLAS a product with a
  // transposed matrix (chol^T z) is about 3 times slower at d = 1000.
  const arma::mat& get_chol_lower() const;
  const arma::mat& get_inv() const;
  const arma::mat& get_inv_chol() const;
  double get_logdet() const;
  
  arma::colvec& get_mean();
  arma::mat& get_A();
  arma::mat& get_covariance();
  double& get_double_scale();
  Scale& get_scale();
  arma::mat& get_chol();
  arma::mat& get_inv();
  arma::mat& get_inv_chol();
  double& get_logdet();

  // A mean that depends on the other parameters (a move on part of the
  // parameters, with an adaptor that estimates the conditional mean,
  // dev/plan.md "conditional scaling of partial moves"): mean +
  // regression (r - rest_mean), r the point's values of rest_names. Without
  // rest_names, the mean.
  void set_conditional_mean(const std::vector<std::string> &rest_names_in,
                            const arma::mat &regression_in,
                            const arma::colvec &rest_mean_in);
  arma::colvec mean_at(const Parameters &parameters) const;

protected:

  std::shared_ptr<const arma::colvec> diagonal;

  // makes the matrices of a diagonal covariance, if they are not made yet
  void make_dense() const;

  // before the matrices may be changed: the covariance is no longer a diagonal one
  void forget_diagonal();
  
  void make_copy(const GaussianProposalInfo &another);
  
  void make_copy(GaussianProposalInfo &&another);
  
  arma::colvec mean;
  arma::mat A;
  mutable arma::mat covariance;
  Scale scale;
  mutable arma::mat chol;

  // chol^T, see get_chol_lower.
  mutable arma::mat chol_lower;
  mutable arma::mat inv;
  mutable arma::mat inv_chol;
  double logdet;

  std::vector<std::string> rest_names;
  arma::mat regression;
  arma::colvec rest_mean;
};
}

#endif
