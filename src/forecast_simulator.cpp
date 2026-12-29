#include "forecast_simulator.h"
#include "hooks.h"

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
  this->rows_variable = another.rows_variable;
}

Parameters ForecastSimulator::independent_simulate(RandomNumberGenerator &rng,
                                                   const Parameters &conditioned_on_parameters) const
{
  const Data &data = *this->forecast_data;
  // (RL1) the rows forecast, term by term: from `from` on, or those listed by rows = r
  const std::vector<arma::uword> rows = this->rows_forecast();
  const arma::uword terms = rows.size();
  arma::mat forecasts;
  // (generalised-bayes.md GB4-G) a forecast generator's rows' noise, in turn
  arma::colvec noise;
  for (arma::uword k = 0; k < terms; ++k)
  {
    const arma::uword t = rows[k];
    Data drawn = this->forecast(rng, conditioned_on_parameters, data, int(t));
    if (const arma::mat* u = static_cast<const Parameters&>(drawn).find_vector("ilike_noise"))
    {
      if (k == 0)
        noise.set_size(terms*u->n_elem);
      if (noise.n_elem != terms*u->n_elem)
        ilike::stop("a prequential forecast written as a generator: the noise of row " + std::to_string(t) + " has " +
                   std::to_string(u->n_elem) + " numbers, and each row's must have the same number.");
      if (u->n_elem > 0)
        noise.subvec(k*u->n_elem, (k + 1)*u->n_elem - 1) = arma::vectorise(*u);
    }
    arma::rowvec row = arma::vectorise(drawn[this->variable]).t();
    if (k == 0)
      forecasts.set_size(terms, row.n_elem);
    if (row.n_elem != forecasts.n_cols)
      ilike::stop("a prequential scoring rule: the forecast of row " + std::to_string(t) + " has " +
                 std::to_string(row.n_elem) + " elements, others " + std::to_string(forecasts.n_cols) + ".");
    forecasts.row(k) = row;
  }
  Parameters output(this->variable, forecasts);
  if (noise.n_elem > 0)
    output["ilike_noise"] = noise;
  return output;
}

void ForecastSimulator::simulate_row(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters, arma::uword t,
                                     arma::rowvec &row, arma::colvec &noise) const
{
  Data drawn = this->forecast(rng, conditioned_on_parameters, *this->forecast_data, int(t));
  row = arma::vectorise(drawn[this->variable]).t();
  const arma::mat* u = static_cast<const Parameters&>(drawn).find_vector("ilike_noise");
  noise = (u != NULL) ? arma::colvec(arma::vectorise(*u)) : arma::colvec();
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
