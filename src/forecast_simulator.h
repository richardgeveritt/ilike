#ifndef FORECASTSIMULATOR_H
#define FORECASTSIMULATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "custom_independent_proposal_kernel.h"
#include "scored_rows.h"

namespace ilike
{

// (GB4, dev/algorithms/generalised-bayes.md) a prequential scoring rule's
// simulator: the user's one-step-ahead forecast
//   Data forecast(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t)
// draws observation t (rows numbered from 1) given the rows before it; one
// simulation here is a forecast of every row from `from` to the last, stacked
// as rows under the data variable's name (so m simulations are m forecasts of
// each row, and the scoring rule scores row t's forecasts against row t)
typedef Data (*ForecastPtr)(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t);

class ForecastSimulator : public CustomIndependentProposalKernel
{

public:

  ForecastSimulator(ForecastPtr forecast_in, Data* data_in, const std::string &variable_in, size_t from_in);
  virtual ~ForecastSimulator();

  ForecastSimulator(const ForecastSimulator &another);
  void operator=(const ForecastSimulator &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;

  Parameters independent_simulate(RandomNumberGenerator &rng,
                                  const Parameters &conditioned_on_parameters) const;
  void independent_simulate_many(RandomNumberGenerator &rng,
                                 const Parameters &conditioned_on_parameters,
                                 size_t number_of_points,
                                 std::vector<Parameters> &output) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const Parameters &conditioned_on_parameters) const;
  void set_data(Data* data_in) { if (data_in != NULL) this->forecast_data = data_in; }
  // (generalised-bayes.md GB4-L) one forecast of row t (from 1) and its noise
  // (empty without a generator), for a row drawn when it enters the sequence
  void simulate_row(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters, arma::uword t,
                    arma::rowvec &row, arma::colvec &noise) const;
  size_t get_from() const { return this->from; }
  // (generalised-bayes.md RL1) sbi(…, rows = r): forecast only the rows
  // listed in the data variable r; term j is the j-th row listed
  void set_rows_variable(const std::string &rows_variable_in) { this->rows_variable = rows_variable_in; }
  // the rows forecast (from 1), term by term
  std::vector<arma::uword> rows_forecast() const
  { return scored_rows(*this->forecast_data, this->rows_variable, this->from, (*this->forecast_data)[this->variable].n_rows, this->variable); }

protected:

  void make_copy(const ForecastSimulator &another);

  ForecastPtr forecast;
  Data* forecast_data; // not stored here
  std::string variable;
  size_t from;         // the first row forecast, from 1
  std::string rows_variable; // (RL1) or the data variable listing the rows forecast; empty: from `from` on

};

}

#endif
