#include "discrepancy_abc_kernel_factor.h"

namespace ilike
{

DiscrepancyABCKernelFactor::DiscrepancyABCKernelFactor(const DiscrepancySpec &spec_in, bool gaussian_in,
                                                       const std::vector<std::string> &data_variables_in,
                                                       const std::string &epsilon_variable_in, Data* data_in)
:ABCKernelFactor(data_variables_in, epsilon_variable_in, data_in)
{
  this->spec = spec_in;
  this->gaussian = gaussian_in;
  this->observed = embed_rows(this->rows_of(*data_in), this->spec);
  if ((this->spec.kind == "mmd") && !(this->spec.bandwidth > 0.0))
  {
    this->spec.bandwidth = median_row_distance(this->observed);
    if (!(this->spec.bandwidth > 0.0))
      Rcpp::stop("mmd_abc: the bandwidth cannot be set from the observations (fewer than two, or all equal): give it (bandwidth = …).");
  }
}

DiscrepancyABCKernelFactor::~DiscrepancyABCKernelFactor()
{
}

DiscrepancyABCKernelFactor::DiscrepancyABCKernelFactor(const DiscrepancyABCKernelFactor &another)
:ABCKernelFactor(another)
{
  this->make_copy(another);
}

void DiscrepancyABCKernelFactor::operator=(const DiscrepancyABCKernelFactor &another)
{
  if (this == &another)
    return;
  ABCKernelFactor::operator=(another);
  this->make_copy(another);
}

Factor* DiscrepancyABCKernelFactor::duplicate() const
{
  return new DiscrepancyABCKernelFactor(*this);
}

LikelihoodFactor* DiscrepancyABCKernelFactor::likelihood_factor_duplicate() const
{
  return new DiscrepancyABCKernelFactor(*this);
}

ABCKernelFactor* DiscrepancyABCKernelFactor::abc_kernel_factor_duplicate() const
{
  return new DiscrepancyABCKernelFactor(*this);
}

void DiscrepancyABCKernelFactor::make_copy(const DiscrepancyABCKernelFactor &another)
{
  this->spec = another.spec;
  this->gaussian = another.gaussian;
  this->observed = another.observed;
}

arma::mat DiscrepancyABCKernelFactor::rows_of(const Parameters &values) const
{
  arma::mat rows;
  for (size_t v = 0; v < this->data_variables.size(); ++v)
  {
    const arma::mat &part = values[this->data_variables[v]];
    if (v == 0)
      rows = part;
    else
    {
      if (part.n_rows != rows.n_rows)
        Rcpp::stop("a discrepancy between data sets: the data variables are the columns of the rows, so they have the same number of rows.");
      rows = arma::join_rows(rows, part);
    }
  }
  return rows;
}

void DiscrepancyABCKernelFactor::find_distance(const Parameters &input, double &distance, double &scale_constant) const
{
  scale_constant = 0.0;
  distance = discrepancy(embed_rows(this->rows_of(input), this->spec), this->observed, this->spec);
}

double DiscrepancyABCKernelFactor::evaluate_kernel_given_distance_at(double epsilon, double distance, double scale_constant) const
{
  // (an infinite tolerance: the kernel is 1, as for the other ABC kernels)
  if (std::isinf(epsilon))
    return 0.0;
  if (this->gaussian)
    return -0.5*distance*distance/(epsilon*epsilon);
  return (distance <= epsilon) ? 0.0 : -arma::datum::inf;
}

double DiscrepancyABCKernelFactor::evaluate_kernel_given_distance(const Parameters &input, double distance, double scale_constant) const
{
  return this->evaluate_kernel_given_distance_at(input[this->epsilon_variable][0], distance, scale_constant);
}

double DiscrepancyABCKernelFactor::likelihood_evaluate(const Parameters &input) const
{
  const double epsilon = input[this->epsilon_variable][0];
  if (std::isinf(epsilon))
    return 0.0;
  double distance, scale_constant;
  this->find_distance(input, distance, scale_constant);
  return this->evaluate_kernel_given_distance_at(epsilon, distance, scale_constant);
}

arma::mat DiscrepancyABCKernelFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  Rcpp::stop("an ABC kernel on a discrepancy has no gradient.");
}

void DiscrepancyABCKernelFactor::specific_set_data()
{
  if (this->data != NULL)
    this->observed = embed_rows(this->rows_of(*this->data), this->spec);
}

}
