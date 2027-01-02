#ifndef RESULTS_READER_H
#define RESULTS_READER_H

#include "linear_algebra.h"
#include "recipe_value.h"
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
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
  virtual int *logicals(const std::string &name) = 0; // (0, 1 or missing_integer)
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

// The points of the algorithm that estimates a factor inside the one that ran: of the runs for each
// point of the outer algorithm, with its weight, iteration and particle beside them.
struct NestedRequest
{
  std::string folder; // the results folder
  std::string prefix = "ilike";
  int factor = 1;
  bool as_chains = false; // the outer points are of Markov chains
  bool every_target = true;
  std::vector<int> targets; // of the inner algorithm
  bool wide = false;
  std::string target_parameters; // the text for an outer target that has none of its own, as chains have
};
void read_nested_output(const NestedRequest &request, TableMaker &table);

// The pairs of chains of unbiased MCMC: one entry for each pair, and the settings of the run.
struct PairsRecord
{
  std::vector<int> meeting_times; // (not_met of results_record.h: stopped at the cap)
  int burn_in = 0, length = 0, lag = 1;
  // under a budget, the pairs run in rounds, each with its own folder (round_1, ...), and not all are kept
  bool in_rounds = false;
  std::vector<int> round, place; // (place: the pair's number in its round, from 1)
  std::vector<int> kept; // (0 or 1)
};

// The record that a run left in its folder (false: there is none).
bool read_pairs_record(const std::string &folder, PairsRecord &record);

// The meeting times to weight by. Pairs stopped at the cap are refused; or, with truncate, treated as
// met there, which biases the estimate: warning is then what to tell the user. who: the function that asks.
std::vector<int> weighting_times(const std::vector<int> &meeting_times, int cap, bool truncate, const std::string &who, std::string &warning);

// The weights of the unbiased signed measure of a pair that met at a given time (Atchade and Jacob 2024,
// section 2.4): of X's state, or Y's, at time t of its chain.
double weight_of_x(double t, double meeting_time, double burn_in, double length, double lag);
double weight_of_y(double t, double meeting_time, double burn_in, double length, double lag);

// Each stored state of each chain with its weight, as rows of its numbers: of the kept pairs, numbered
// 1, 2, ..., in their order. nonzero: without the states of weight 0. times: of every pair in the record.
void read_pairs(const std::string &folder, const PairsRecord &record, const std::vector<int> &times, bool nonzero, TableMaker &table);

// The chains of MFDS on a hierarchical model: the hyperparameters at each iteration, with the groups'
// parameters drawn given them. groups: as the run stored them (null: read from the folder).
OutputSummary read_grouped_chains(const std::string &folder, const RecipeValue &groups, TableMaker &table);

// The other tables of a results folder (results_tables.cpp):
//   "filter": the means and standard deviations of a Kalman filter
//   "adaptation", "adaptation_final": what the moves' adaptors learned, at each iteration and at the end
//   "diagnostics_of_chains", "diagnostics_of_particles": of hmc and nuts
//   "skeleton_of_chains", "skeleton_of_particles": the corners of the paths of zig_zag and bps
//   "tuning": the values tried by esjd; "inner_particles": the filters' changes of their numbers
struct TableRequest
{
  std::string folder;
  std::string table;
  std::string who; // the front end's name of the function, for its errors
  bool every_target = true; // (of chains: the last)
  std::vector<int> targets;
  std::string variable; // of a skeleton ("": the first recorded)
};
// covariances: if not NULL, given those of a filter, one for each time
void read_table(const TableRequest &request, TableMaker &table, std::vector<std::pair<int, arma::mat>> *covariances = NULL);

// What a results folder says of its run: a list of what is known of "entry", "version", "seed", "chains"
// (whether it holds Markov chains; with their "burn_in" and "thin") and "own_transform" (MFDS with the user's own transformation).
RecipeValue describe_results(const std::string &folder);

// What one file of a results folder holds, as it is stored: for methods that need more than the tables.
class StoredFile
{
public:
  explicit StoredFile(const std::string &path);
  ~StoredFile();
  std::vector<std::string> names(const std::string &group) const; // of the datasets and groups in it
  // name: of a dataset, or of an attribute of the file, as "@name"
  bool has(const std::string &name) const;
  bool is_text(const std::string &name) const;
  std::vector<std::string> texts(const std::string &name) const;
  // one size, or two: the numbers in a row of the dataset, and its rows
  std::vector<size_t> sizes(const std::string &name) const;
  void numbers(const std::string &name, double *values) const; // row by row
private:
  struct Opened;
  std::unique_ptr<Opened> opened;
};

}

#endif
