#ifndef RESULTS_READER_H
#define RESULTS_READER_H

#include <limits>
#include <memory>
#include <string>
#include <vector>

// Reads the output files of runs as tables: the same columns, in the same order, in every language.

namespace ilike
{

// Where a front end holds a table: it makes each column in its own memory, and the reader fills it,
// so that a table is held once. Columns are made in the table's order, after the number of rows is set.
class TableMaker
{
public:

  // A column of texts with few distinct values.
  class Texts
  {
  public:
    virtual ~Texts() {}
    // from row start on: the values with these numbers (from 0; -1: missing), one in each row, the whole
    // repeated. Every row is filled once.
    virtual void fill(size_t start, const std::vector<int> &numbers, size_t times) = 0;
  };

  virtual ~TableMaker() {}
  virtual void set_rows(size_t n) = 0;
  virtual double *reals(const std::string &name) = 0;
  virtual int *integers(const std::string &name) = 0;
  // categories: the column is one of categories (a factor), in this order
  virtual Texts &texts(const std::string &name, const std::vector<std::string> &values, bool categories) = 0;

  // what the front end has for a number that is not there
  double missing = std::numeric_limits<double>::quiet_NaN();
  int missing_integer = std::numeric_limits<int>::min();
};

struct OutputRequest
{
  std::string path; // the output.h5
  bool as_chains = false; // points of Markov chains: their iterations, without weights
  bool is_ensemble = false; // members without weights
  bool every_target = true; // (of chains: the last)
  std::vector<int> targets; // otherwise, those of these numbers that are stored
  bool wide = false; // one row for each point, and not for each of its numbers
  // the entries that a point does not have (beyond the value of an indicator) are missing
  bool mask_padding = true;
  // one column "Parameter" (theta_1, ...), last, in place of "ParameterName" and "Dimension"
  bool one_parameter_column = false;
  // the log weights of the points of an outer algorithm, whose runs the file holds one after another
  std::vector<double> external_log_weights = {0.0};
};

// What is known of the whole table.
struct OutputSummary
{
  size_t chains = 0, longest = 0; // at the last target read: the particles or chains, and their most stored points
  int burn_in = 0, thin = 1; // of MCMC
};

// The points that a run stored. Rows are in the order: target, outer point, particle or chain,
// iteration, then the numbers of a point; those of a reparameterised model's own variable are last.
OutputSummary read_output(const OutputRequest &request, TableMaker &table);

}

#endif
