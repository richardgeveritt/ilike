#ifndef DISCREPANCYABCKERNELFACTOR_H
#define DISCREPANCYABCKERNELFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "abc_kernel_factor.h"
#include "discrepancy.h"

namespace ilike
{

// (GB7) an ABC kernel on a discrepancy D between the simulated data set and
// the observed one, both as rows (their data variables' columns side by
// side, after any embedding): uniform, log K = 0 if D <= epsilon and -inf
// otherwise, or Gaussian, log K = -D^2 / (2 epsilon^2); not normalised (the
// normalising constant over data sets is not known), so an ABC posterior is
// exact but an evidence is up to a factor depending on epsilon
class DiscrepancyABCKernelFactor : public ABCKernelFactor
{
public:
  DiscrepancyABCKernelFactor(const DiscrepancySpec &spec_in, bool gaussian_in,
                             const std::vector<std::string> &data_variables_in,
                             const std::string &epsilon_variable_in, Data* data_in);
  virtual ~DiscrepancyABCKernelFactor();
  DiscrepancyABCKernelFactor(const DiscrepancyABCKernelFactor &another);
  void operator=(const DiscrepancyABCKernelFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  ABCKernelFactor* abc_kernel_factor_duplicate() const;

  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  void find_distance(const Parameters &input, double &distance, double &scale_constant) const;
  arma::rowvec log_kernel_gradient(const Parameters &simulation) const; // (GB-19 S2)
  double evaluate_kernel_given_distance(const Parameters &input, double distance, double scale_constant) const;
  double evaluate_kernel_given_distance_at(double epsilon, double distance, double scale_constant) const;
  double log_maximum(const Parameters &input) const { return 0.0; }

  // the rows of the data variables in a Parameters, joined by columns
  arma::mat rows_of(const Parameters &values) const;

protected:
  void specific_set_data();
  void make_copy(const DiscrepancyABCKernelFactor &another);
  DiscrepancySpec spec;
  bool gaussian;
  arma::mat observed; // the observed rows, embedded
};

}

#endif
