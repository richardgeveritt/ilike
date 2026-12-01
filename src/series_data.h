#ifndef SERIESDATA_H
#define SERIESDATA_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "parameters.h"

namespace ilike
{

// (C374) The data a filter's factors see at the indices `indices` of a
// state-space model whose indices run to last_index: the measurement at
// index t is row t of each data variable that has a row for every index
// (more than last_index rows), a series. A variable with fewer rows cannot
// be a measurement, so it is passed whole: for instance a number or vector
// given for the model that runs the filter (pf(inner), kf(inner),
// enkf(inner) receive all of that model's data). Taking row t of every
// variable stopped the run with an index out of bounds.
inline Data rows_of_series(const Data &all, const arma::uvec &indices, size_t last_index)
{
  Data output;
  for (auto i = all.vector_begin(); i != all.vector_end(); ++i)
  {
    const arma::mat &values = *i->second.first;
    if (values.n_rows > last_index)
      output[i->first] = arma::mat(values.rows(indices));
    else
      output[i->first] = values;
  }
  return output;
}

}

#endif
