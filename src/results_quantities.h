#ifndef RESULTS_QUANTITIES_H
#define RESULTS_QUANTITIES_H

#include "recipe_value.h"
#include "results_reader.h"
#include <string>
#include <vector>

// The quantities that the checks stored as data name (tests/testthat/checks/README.md), defined once:
// every front end compares the same numbers.

namespace ilike
{

// A table of a results folder by the name that the checks give it. What made the folder is found from it.
struct TablePlace
{
  std::string folder;
  // "output", "filter", "pairs", "adaptation", "adaptation_final", "skeleton", "diagnostics", "tuning",
  // "inner_particles"; "": the one with the run's points (of a Kalman filter: its means)
  std::string table;
  int nesting_level = 0; // 1: the points of the algorithm that estimates a factor inside the one that ran
  int factor = 1;
  // what is wanted of it
  bool every_target = true;
  std::vector<int> targets; // (otherwise)
  bool wide = false;        // of "output": a row for each point
  std::string variable;     // of a skeleton ("": the first recorded)
  bool outer_as_chains = false; // of an algorithm inside MCMC: only its runs at the chains' last stored points, labelled by chain
};

// The same table as R's loaders give. only_last: of points, those at the last target are enough. details: what is
// known of the whole table, by name: of "output", chains, longest, burn_in and thin; of "pairs", burn_in, length, lag and
// meeting_times; of "filter", covariances (a list of matrices, named by their times); of others, nothing.
void read_named_table(const TablePlace &place, TableMaker &table, bool only_last = false, RecipeValue *details = NULL);

struct TableShape
{
  std::vector<std::string> columns; // in order
  size_t rows = 0;
};
TableShape shape_of_table(const TablePlace &place);

// The one entry of a column in the row that where picks: a list of columns, each with the value (a number or
// a text) that it has there. Stops if it picks no row, or several.
RecipeValue entry_of_table(const TablePlace &place, const std::string &column, const RecipeValue &where);

struct Moments
{
  double mean = 0.0, variance = 0.0;
};

// The mean of values, and the mean of their squared distances from it, weighted (weights: empty: equally).
Moments moments_of(const std::vector<double> &values, const std::vector<double> &weights = {});

// Of an element (from 1) of a variable. Of weighted points: at the last target, by the stored weights. Of
// chains: over every stored iteration of every chain. Of pairs of coupled chains: by their signed weights. Of
// the points of an inner algorithm: at the last target of both, by their weights and those of the outer points.
Moments moments_in_table(const TablePlace &place, const std::string &variable, int element);

}

#endif
