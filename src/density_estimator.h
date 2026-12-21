#ifndef DENSITYESTIMATOR_H
#define DENSITYESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>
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
  // (GB-19 S3) a generator given the data (covariates): its Jacobian and
  // simulator read the data (S3b1: and the summaries' Jacobian, for sl and ABC)
  void set_simulation_given_data(std::shared_ptr<const SimulationGivenData> given_in, SummaryJacobianPtr summary_jacobian_in)
  {
    this->given_data = given_in;
    this->summary_jacobian = summary_jacobian_in;
  }
  bool has_generator_jacobian() const
  {
    return (this->generator_jacobian != NULL) || (this->generator_vjp != NULL) || (this->given_data && this->given_data->has_jacobian());
  }
  // (GB-21) a generator's reverse-mode vector-Jacobian product
  void set_generator_vjp(GeneratorVJPPtr vjp_in) { this->generator_vjp = vjp_in; }
  bool uses_vjp() const
  {
    return (this->generator_vjp != NULL) || (this->given_data && ((this->given_data->vjp != NULL) || (this->given_data->forecast_vjp != NULL)));
  }
  // w' (d s_j / d variable) for simulation j, with noise u, as a row
  arma::rowvec simulation_vjp_at(const std::string &variable, const Parameters &parameters, const arma::colvec &u,
                                 const arma::rowvec &w) const
  {
    if (this->given_data)
      return simulation_vjp_given_data(*this->given_data, this->summary_jacobian, variable, parameters, u, w);
    return simulation_vjp(this->generator_jacobian, this->generator_vjp, this->summary_jacobian, this->generator_simulate,
                          variable, parameters, u, w);
  }
  // d s_j / d variable for simulation j, with noise u
  arma::mat simulation_jacobian_at(const std::string &variable, const Parameters &parameters, const arma::colvec &u) const
  {
    if (this->given_data)
      return simulation_jacobian_given_data(*this->given_data, this->summary_jacobian, variable, parameters, u);
    return simulation_jacobian(this->generator_jacobian, this->summary_jacobian, this->generator_simulate, variable, parameters, u);
  }

protected:

  std::vector<std::string> variables;
  GeneratorJacobianPtr generator_jacobian = NULL; // (GB3)
  SummaryJacobianPtr summary_jacobian = NULL;     // (GB-19 S2)
  SimulateModelPtr generator_simulate = NULL;     // (GB-19 S2)
  std::shared_ptr<const SimulationGivenData> given_data; // (GB-19 S3; null without covariates)
  GeneratorVJPPtr generator_vjp = NULL; // (GB-21)
  
  void make_copy(const DensityEstimator &another);
  
};
}

#endif
