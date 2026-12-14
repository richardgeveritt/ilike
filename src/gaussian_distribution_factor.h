#ifndef GAUSSIANDISTRIBUTIONFACTOR_H
#define GAUSSIANDISTRIBUTIONFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "distribution_factor.h"
#include "ilike_header.h"
#include "gaussian_proposal_info.h"

namespace ilike
{

class GaussianDistributionFactor : public DistributionFactor
{
  
public:
  
  GaussianDistributionFactor();
  
  GaussianDistributionFactor(const std::string &variable_in,
                             double mean_in,
                             double sd_in);
  
  GaussianDistributionFactor(const std::string &variable_in,
                             const arma::colvec &mean_in,
                             const arma::mat &covariance_in);
  
  GaussianDistributionFactor(const std::vector<std::string> &variable_names_in,
                             const std::vector<arma::colvec> &means_in,
                             const std::vector<arma::mat> &covariances_in);
  
  virtual ~GaussianDistributionFactor();
  
  GaussianDistributionFactor(const GaussianDistributionFactor &another);
  
  void operator=(const GaussianDistributionFactor &another);
  Factor* duplicate() const;
  DistributionFactor* distribution_factor_duplicate() const;
  
  double distribution_evaluate(const Parameters &input) const;
  bool gradient_available(const std::string &variable) const { return true; } // (C375)
  
  arma::mat distribution_evaluate_gradient(const std::string &variable,
                                           const Parameters &input) const;
  // (C506) -S^-1 on a variable's own block, zero across variables
  arma::mat evaluate_second_gradient(const std::string &variable1,
                                     const std::string &variable2,
                                     const Parameters &input) const;
  
protected:
  
  void make_copy(const GaussianDistributionFactor &another);
  
  boost::unordered_map< std::string, GaussianProposalInfo> proposal_info;
  
};
}

#endif
