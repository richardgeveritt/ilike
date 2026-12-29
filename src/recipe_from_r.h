#ifndef RECIPE_FROM_R_H
#define RECIPE_FROM_R_H

#include <RcppArmadillo.h>
#include <set>
#include <string>
#include "recipe_value.h"

namespace ilike
{

// R binding: an R value (a recipe made by compile(), a list of run-time
// constants, a method list) as a RecipeValue (dev/plan.md 3.14, I1).
RecipeValue recipe_from_R(SEXP x);
// the same without what recipe_from_R adds for a run (a recipe to be shown)
RecipeValue value_from_R(SEXP x);

// and back (functions as "language::name", values of other kinds as NULL)
SEXP recipe_to_R(const RecipeValue &x);

// A table (a list of its columns) as a data frame.
Rcpp::DataFrame table_to_R(const RecipeValue &columns);

// A result whose first entry is "value" as R has it: that number, with every
// other entry as an attribute; those named in tables are data frames.
Rcpp::NumericVector result_to_R(const RecipeValue &result, const std::set<std::string> &tables = {});

}

#endif
