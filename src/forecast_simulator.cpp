#include "forecast_simulator.h"

namespace ilike
{

ForecastSimulator::ForecastSimulator(ForecastPtr forecast_in, Data* data_in, const std::string &variable_in, size_t from_in)
:CustomIndependentProposalKernel(SimulateIndependentProposalPtr(NULL))
{
  this->forecast = forecast_in;
  this->forecast_data = data_in;
  this->variable = variable_in;
  this->from = from_in;
}

ForecastSimulator::~ForecastSimulator()
{
}

ForecastSimulator::ForecastSimulator(const ForecastSimulator &another)
:CustomIndependentProposalKernel(another)
{
  this->make_copy(another);
}

void ForecastSimulator::operator=(const ForecastSimulator &another)
{
  if (this == &another)
    return;
  CustomIndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* ForecastSimulator::duplicate() const
{
  return new ForecastSimulator(*this);
}

ProposalKernel* ForecastSimulator::proposal_kernel_duplicate() const
{
  return new ForecastSimulator(*this);
}

IndependentProposalKernel* ForecastSimulator::independent_proposal_kernel_duplicate() const
{
  return new ForecastSimulator(*this);
}

void ForecastSimulator::make_copy(const ForecastSimulator &another)
{
  this->forecast = another.forecast;
  this->forecast_data = another.forecast_data;
  this->variable = another.variable;
  this->from = another.from;
}

Parameters ForecastSimulator::independent_simulate(RandomNumberGenerator &rng,
                                                   const Parameters &conditioned_on_parameters) const
{
  const Data &data = *this->forecast_data;
  const arma::uword rows = data[this->variable].n_rows;
  if ((this->from < 1) || (this->from > rows))
    Rcpp::stop("a prequential scoring rule: from = " + std::to_string(this->from) + " is not a row of " + this->variable +
               " (rows 1 to " + std::to_string(rows) + ").");
  arma::mat forecasts;
  for (arma::uword t = this->from; t <= rows; ++t)
  {
    Data drawn = this->forecast(rng, conditioned_on_parameters, data, int(t));
    arma::rowvec row = arma::vectorise(drawn[this->variable]).t();
    if (t == this->from)
      forecasts.set_size(rows - this->from + 1, row.n_elem);
    if (row.n_elem != forecasts.n_cols)
      Rcpp::stop("a prequential scoring rule: the forecast of row " + std::to_string(t) + " has " +
                 std::to_string(row.n_elem) + " elements, others " + std::to_string(forecasts.n_cols) + ".");
    forecasts.row(t - this->from) = row;
  }
  return Parameters(this->variable, forecasts);
}

void ForecastSimulator::independent_simulate_many(RandomNumberGenerator &rng,
                                                  const Parameters &conditioned_on_parameters,
                                                  size_t number_of_points,
                                                  std::vector<Parameters> &output) const
{
  for (size_t i = 0; i < number_of_points; ++i)
    output.push_back(this->independent_simulate(rng, conditioned_on_parameters));
}

Parameters ForecastSimulator::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                             const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

}
