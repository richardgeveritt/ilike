#include "gaussian_density_estimator_output.h"
#include "hooks.h"
#include "gaussian_density_estimator.h"
#include "sample_mean_vector_parameter_estimator.h"
#include "sample_covariance_matrix_parameter_estimator.h"
#include "distributions.h"
#include "utils.h"

namespace ilike
{
GaussianDensityEstimatorOutput::GaussianDensityEstimatorOutput()
:DensityEstimatorOutput()
{
  this->mean_estimator.reset();
  this->covariance_estimator.reset();
}

GaussianDensityEstimatorOutput::GaussianDensityEstimatorOutput(GaussianDensityEstimator* estimator_in)
:DensityEstimatorOutput()
{
  this->estimator = estimator_in;
  this->mean_estimator.reset(new SampleMeanVectorParameterEstimator());
  this->covariance_estimator.reset(new SampleCovarianceMatrixParameterEstimator());
}
GaussianDensityEstimatorOutput::~GaussianDensityEstimatorOutput()
{
}

//Copy constructor for the GaussianDensityEstimatorOutput class.
GaussianDensityEstimatorOutput::GaussianDensityEstimatorOutput(const GaussianDensityEstimatorOutput &another)
:DensityEstimatorOutput(another)
{
  this->make_copy(another);
}

void GaussianDensityEstimatorOutput::operator=(const GaussianDensityEstimatorOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  DensityEstimatorOutput::operator=(another);
  this->make_copy(another);
}

DensityEstimatorOutput* GaussianDensityEstimatorOutput::duplicate() const
{
  return( new GaussianDensityEstimatorOutput(*this));
}

void GaussianDensityEstimatorOutput::make_copy(const GaussianDensityEstimatorOutput &another)
{
  // (C2, bug found 2026-11-30) the copy's estimator was left unset, so a
  // copied output could not be evaluated (a null pointer)
  this->estimator = another.estimator;
  if (another.mean_estimator!=NULL)
    this->mean_estimator.reset(another.mean_estimator->duplicate());
  else
    this->mean_estimator.reset();
  
  if (another.covariance_estimator!=NULL)
    this->covariance_estimator.reset(another.covariance_estimator->duplicate());
  else
    this->covariance_estimator.reset();

}

void GaussianDensityEstimatorOutput::fit(const std::vector<Parameters> &points,
                                         const arma::colvec &normalised_log_weights)
{
  this->n = points.size();
  arma::mat matrix_points = vector_of_parameters_to_mat(this->estimator->get_variables(),
                                                        points);
  this->mean_estimator->fit(matrix_points, exp(normalised_log_weights));
  this->covariance_estimator->fit(matrix_points, exp(normalised_log_weights));
}

// (dev/efficiency.md, parallel sbi factors) the fitted mean and covariance
// are this output's own; only the settings are read from the estimator
bool GaussianDensityEstimatorOutput::repoint_estimator(DensityEstimator* estimator_in)
{
  GaussianDensityEstimator* estimator = dynamic_cast<GaussianDensityEstimator*>(estimator_in);
  if (estimator == NULL)
    return false;
  this->estimator = estimator;
  return true;
}

double GaussianDensityEstimatorOutput::evaluate(const Data &point) const
{
  size_t d = this->mean_estimator->estimated.n_rows;
  // The unbiased estimate of a normal density from n simulations (Ghurye and
  // Olkin; Price et al., 2018) exists only for n > d + 3. With fewer, the
  // ordinary estimate (the normal density at the estimated mean and
  // covariance) used to be returned in its place, without a message: a
  // different, biased estimator from the one asked for. Now refused.
  if ( (this->estimator->get_unbiased()==true) && !(this->n>d+3) )
    ilike::stop("sl(M, unbiased = true): the unbiased estimate needs more than d + 3 simulations, d the number of summary statistics (here d = " +
               std::to_string(d) + " and M = " + std::to_string(this->n) + "): use more simulations, or leave out unbiased = true for the ordinary estimate.");
  if ( (this->estimator->get_unbiased()==true) && (this->n>d+3) )
  {
    return(dmvnorm_estimated_params(point.get_colvec(this->estimator->get_variables()),
                                    this->mean_estimator->estimated,
                                    this->covariance_estimator->estimated,
                                    this->n));
  }
  else
  {

    return(dmvnorm(point.get_colvec(this->estimator->get_variables()),
                   this->mean_estimator->estimated,
                   this->covariance_estimator->estimated));
  }
}
}
