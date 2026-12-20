#ifndef DENSITYESTIMATOR_H
#define DENSITYESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "parameters.h"
#include "simulation_jacobian.h"

namespace ilike
{

class DensityEstimatorOutput;

class DensityEstimator
{
  
public:
  
  DensityEstimator();
  DensityEstimator(const std::vector<std::string> &variables_in);
  virtual ~DensityEstimator();
  
  DensityEstimator(const DensityEstimator &another);
  
  void operator=(const DensityEstimator &another);
  virtual DensityEstimator* duplicate() const=0;
  
  virtual DensityEstimatorOutput* initialise()=0;
  
  std::vector<std::string> get_variables() const;
  // (generalised-bayes.md GB-19 S2) a generator's simulator and Jacobian and
  // the summaries' Jacobian, for the gradient through the simulations
  void set_simulation_functions(GeneratorJacobianPtr generator_jacobian_in, SummaryJacobianPtr summary_jacobian_in,
                                SimulateModelPtr generator_simulate_in)
  {
    this->generator_jacobian = generator_jacobian_in;
    this->summary_jacobian = summary_jacobian_in;
    this->generator_simulate = generator_simulate_in;
  }
  void set_generator_jacobian(GeneratorJacobianPtr jacobian_in) { this->generator_jacobian = jacobian_in; }
  GeneratorJacobianPtr get_generator_jacobian() const { return this->generator_jacobian; }
  // (GB-19 S3) a generator given the data (covariates): its Jacobian reads the data
  void set_generator_jacobian_given_data(GeneratorJacobianGivenDataPtr jacobian_in) { this->generator_jacobian_given_data = jacobian_in; }
  bool has_generator_jacobian() const { return (this->generator_jacobian != NULL) || (this->generator_jacobian_given_data != NULL); }
  // d s_j / d variable for simulation j, with noise u (and the data, for a
  // generator given it)
  arma::mat simulation_jacobian_at(const std::string &variable, const Parameters &parameters, const arma::colvec &u,
                                   const Data* data = NULL) const
  {
    if (this->generator_jacobian_given_data != NULL)
    {
      if (data == NULL)
        Rcpp::stop("the generator's Jacobian reads the data (covariates), and none was given.");
      return this->generator_jacobian_given_data(variable, parameters, u, *data);
    }
    return simulation_jacobian(this->generator_jacobian, this->summary_jacobian, this->generator_simulate, variable, parameters, u);
  }

protected:

  std::vector<std::string> variables;
  GeneratorJacobianPtr generator_jacobian = NULL; // (GB3)
  SummaryJacobianPtr summary_jacobian = NULL;     // (GB-19 S2)
  SimulateModelPtr generator_simulate = NULL;     // (GB-19 S2)
  GeneratorJacobianGivenDataPtr generator_jacobian_given_data = NULL; // (GB-19 S3)
  
  void make_copy(const DensityEstimator &another);
  
};
}

#endif
