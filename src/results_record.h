#ifndef RESULTS_RECORD_H
#define RESULTS_RECORD_H

#include "parameters.h"
#include "recipe_value.h"
#include <functional>
#include <string>

// What a results folder holds besides the engine's own output: what the readers of the output need
// to know of the run, and records that a method keeps for later (such as the pairs of unbiased MCMC).

namespace ilike
{

// The version of ilike, told by whoever was built with it ("": not known).
void set_ilike_version(const std::string &version);
const std::string &ilike_version();

// What is added to the output file of a run when it ends, as attributes and datasets at its top.
struct RunRecord
{
  std::string entry; // the entry point that ran
  bool has_seed = false;
  double seed = 0.0;
  bool of_chains = false; // burn_in and thin are known
  int burn_in = 0, thin = 1;
  // The recipe's "padded_variables" and "padded_indicators", and its "reparameterisation" (null: none)
  RecipeValue padded_variables, padded_indicators, reparameterisation;
  // MFDS with the user's own transformation: the file's prior is not that of the variables stored
  bool own_transform = false;
  // For a run over the data: gives them, for what a continuation compares its own data with
  std::function<Data()> data;
};

// prefix: the start of the names of the files of the run (ResultsFolder::prefix()). Does nothing
// if the run wrote no output file.
void write_run_record(const std::string &prefix, const RunRecord &record);

// The numbers that a continuation compares: for each variable its number of rows, its sum, and the
// sum of its values times their places (from 1), which changes with their order.
RecipeValue data_record(const Data &data);

// A named list of values (numbers, whole numbers, logicals, texts, matrices, lists of these) as a
// group of an HDF5 file, which is made if it is not there; an earlier group of the name is replaced.
// A matrix is stored column by column, one column in each row of the dataset.
void write_values(const std::string &path, const std::string &group, const RecipeValue &values);
// and back (null: there is no such file, or it has no such group)
RecipeValue read_values(const std::string &path, const std::string &group);

// The cost of pairs of coupled chains in steps of one chain's kernel, a coupled step counted as two.
// A pair without a meeting time (not_met) ran to the cap.
constexpr int not_met = -2147483647 - 1; // (what R has for a missing whole number)
std::vector<int> cost_of_pairs(const std::vector<int> &meeting_times, int length, int lag, int cap);

// The table of the pairs of a run without a budget, in unbiased_mcmc.h5 in the run's folder. cap 0: none.
void write_pairs(const std::string &prefix, const std::vector<int> &meeting_times, int burn_in, int length, int lag, int cap);

}

#endif
