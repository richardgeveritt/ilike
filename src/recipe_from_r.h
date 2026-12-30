#ifndef RECIPE_FROM_R_H
#define RECIPE_FROM_R_H

#include <RcppArmadillo.h>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "parameters.h"
#include "recipe_value.h"

namespace ilike
{

// R binding: an R value (a recipe made by compile(), a list of run-time
// constants, a method list) as a RecipeValue (dev/plan.md 3.14, I1).
RecipeValue recipe_from_R(SEXP x);
// the same without what recipe_from_R adds for a run (a recipe to be shown or evaluated)
RecipeValue value_from_R(SEXP x);

// and back (functions as "language::name", values of other kinds as NULL)
SEXP recipe_to_R(const RecipeValue &x);

// A table (a list of its columns) as a data frame.
Rcpp::DataFrame table_to_R(const RecipeValue &columns);

// A result whose first entry is "value" as R has it: that number, with every
// other entry as an attribute, in the same order; those named in tables are data
// frames, and those named in made are given there (what only R's side can make).
Rcpp::NumericVector result_to_R(const RecipeValue &result, const std::set<std::string> &tables = {},
                                const std::map<std::string, Rcpp::RObject> &made = {});

// The points that chains or particles start from: a list, one for each, of named lists.
std::vector<Parameters> make_initial_points(const Rcpp::List &initial_values);

}

#endif
