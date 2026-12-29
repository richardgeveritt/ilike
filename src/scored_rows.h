#ifndef SCOREDROWS_H
#define SCOREDROWS_H

#include "linear_algebra.h"
#include "hooks.h"
#include <string>
#include <vector>
#include <cmath>
#include "parameters.h"

// (generalised-bayes.md RL1) the rows of the data (numbered from 1) that a
// prequential scoring rule scores, term by term: term j is row rows[j]. Either
// rows `from` to the last (sbi(…, from = k)), or the rows listed in a data
// variable (sbi(…, rows = r)), for instance every row of a trajectory made of
// several episodes but the episodes' first states. The list is a data variable
// so that a data override or a continuation extends it with the data. Shared
// by the forecasts' simulator, the scoring rule and the forecasts' gradient.

namespace ilike
{

inline std::vector<arma::uword> scored_rows(const Parameters &data, const std::string &rows_variable,
                                            size_t from, arma::uword n, const std::string &variable)
{
  std::vector<arma::uword> rows;
  if (rows_variable.empty())
  {
    if ((from < 1) || (from > n))
      ilike::stop("a prequential scoring rule: from = " + std::to_string(from) + " is not a row of " + variable + " (rows 1 to " +
                 std::to_string(n) + ").");
    rows.reserve(n - from + 1);
    for (arma::uword t = from; t <= n; ++t)
      rows.push_back(t);
    return rows;
  }
  const arma::mat &listed = data[rows_variable];
  if (listed.n_elem == 0)
    ilike::stop("a prequential scoring rule: rows = " + rows_variable + " lists no rows to score.");
  rows.reserve(listed.n_elem);
  for (arma::uword j = 0; j < listed.n_elem; ++j)
  {
    const double value = listed(j);
    if (!(value >= 1.0) || !(value <= double(n)) || (value != std::floor(value)))
      ilike::stop("a prequential scoring rule: rows = " + rows_variable + " lists rows of " + variable + ", whole numbers from 1 to " +
                 std::to_string(n) + ", but element " + std::to_string(j + 1) + " is " + std::to_string(value) + ".");
    if ((j > 0) && !(value > double(rows.back())))
      ilike::stop("a prequential scoring rule: rows = " + rows_variable + " lists the rows scored in increasing order, each once, but "
                 "element " + std::to_string(j + 1) + " (" + std::to_string(value) + ") does not follow " +
                 std::to_string(rows.back()) + ".");
    rows.push_back(arma::uword(value));
  }
  return rows;
}

}

#endif
