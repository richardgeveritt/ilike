#ifndef GAUSSIANPROPOSALFUNCTIONSINFO_H
#define GAUSSIANPROPOSALFUNCTIONSINFO_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "scale.h"
#include "ilike_header.h"

namespace ilike
{

// (C375, dev/algorithms/conditional-smc.md E (b)) the vector-Jacobian product
// of a matrix function of the parameters, f: the gradient of
// <adjoint, f(parameters)> in `variable` (generated for a C++ function
// written as a template on the number type)
typedef arma::mat (*MatrixVJPPtr)(const std::string &variable, const arma::mat &adjoint, const Parameters &parameters);

class GaussianProposalFunctionsInfo
{
  
public:
  
  GaussianProposalFunctionsInfo();
  
  virtual ~GaussianProposalFunctionsInfo();
  
  GaussianProposalFunctionsInfo(const GaussianProposalFunctionsInfo &another);
  
  GaussianProposalFunctionsInfo& operator=(const GaussianProposalFunctionsInfo &another);
  GaussianProposalFunctionsInfo* duplicate() const;
  
  GaussianProposalFunctionsInfo(GaussianProposalFunctionsInfo &&another);
  GaussianProposalFunctionsInfo& operator=(GaussianProposalFunctionsInfo &&another);
  
  void set_mean(const GetVectorPtr &mean_in);
  void set_covariance(const GetMatrixPtr &covariance_in);
  void set_A(const GetMatrixPtr &A_in);
  // (C269, PMMH P1) the covariance is a constant (the language knows it): its
  // Cholesky factor, inverse and log-determinant are computed here, once,
  // instead of at every call (computed eagerly: no lazy first call that
  // parallel filter chunks could race on)
  void set_covariance_constant();
  // (C269, PMMH P1, owner's "declared reads") the matrix and covariance
  // functions read only these variables (the user's reads = [...]): at the
  // start of a filter run, prepare(parameters) evaluates them once on a
  // Parameters holding only those variables (so a function that reads any
  // other variable stops with a message: the declaration is checked) and
  // keeps their values with the variables' values; a later call uses the kept
  // values only if the particle's values of the declared variables are equal
  // to the kept ones, and otherwise computes as before (so a stale or missing
  // preparation costs time, never correctness). prepare is called at
  // sequential points only; the calls during the run only read.
  void set_declared_reads(const std::vector<std::string> &reads_in);
  // (C375) the reads declared (empty: not declared), whether the covariance
  // is a constant, and the vector-Jacobian products of the matrix and
  // covariance functions (NULL: not available)
  const std::vector<std::string>& get_declared_reads() const { return this->declared_reads; }
  bool is_covariance_constant() const { return this->covariance_constant; }
  void set_A_vjp(MatrixVJPPtr A_vjp_in) { this->A_vjp = A_vjp_in; }
  void set_covariance_vjp(MatrixVJPPtr covariance_vjp_in) { this->covariance_vjp = covariance_vjp_in; }
  MatrixVJPPtr get_A_vjp() const { return this->A_vjp; }
  // (C375) the matrix or covariance given as numbers (reads no parameter)
  void set_numeric(bool A_numeric_in, bool covariance_numeric_in) { this->A_numeric = A_numeric_in; this->covariance_numeric = covariance_numeric_in; }
  bool is_A_numeric() const { return this->A_numeric; }
  bool is_covariance_numeric() const { return this->covariance_numeric; }
  MatrixVJPPtr get_covariance_vjp() const { return this->covariance_vjp; }
  void prepare(const Parameters &parameters);
  
  arma::colvec get_mean(const Parameters &parameters) const;
  arma::mat get_A(const Parameters &parameters) const;
  arma::mat get_covariance(const Parameters &parameters) const;
  double get_double_scale() const;
  Scale get_scale() const;
  
  arma::mat get_chol(const Parameters &parameters) const;
  arma::mat get_inv(const Parameters &parameters) const;
  double get_logdet(const Parameters &parameters) const;
  
  double& get_double_scale();
  Scale& get_scale();
  
protected:
  
  void make_copy(const GaussianProposalFunctionsInfo &another);
  
  void make_copy(GaussianProposalFunctionsInfo &&another);
  
  GetVectorPtr mean;
  GetMatrixPtr A;
  GetMatrixPtr covariance;
  Scale scale;
  
  arma::mat chol;
  bool covariance_constant = false;
  std::vector<std::string> declared_reads;
  MatrixVJPPtr A_vjp = NULL;
  MatrixVJPPtr covariance_vjp = NULL;
  bool A_numeric = false;
  bool covariance_numeric = false;
  bool cache_valid = false;
  std::vector<arma::mat> cached_values; // (of the declared variables)
  arma::mat cached_A;
  bool cached_A_set = false;
  arma::mat cached_chol;
  arma::mat cached_inv;
  double cached_logdet = 0.0;
  bool cached_covariance_set = false;
  bool cache_matches(const Parameters &parameters) const;
  arma::mat constant_chol;
  arma::mat constant_inv;
  double constant_logdet = 0.0;
  
};
}

#endif
