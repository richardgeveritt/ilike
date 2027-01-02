#ifndef RUN_PREPARATION_H
#define RUN_PREPARATION_H

#include "recipe_value.h"
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

// What is settled before a run starts.

namespace ilike
{

// The seed of a run that is given none: another at each call, below 2^53, so
// that a language whose numbers are doubles holds it, and seed + 1, exactly.
size_t default_seed();

// A number as people write it: 15 significant digits at most, without those that say nothing.
std::string number_text(double value, int most = 15); // (most: significant digits)

// Numbers that the front end keeps and does not copy into the value it gives:
// their sizes only (one: a vector; none given: a vector of that length). For
// long constants, which the preparation of a recipe passes on.
RecipeValue kept_numbers(size_t length, const std::vector<size_t> &dimensions);

struct PreparationOptions
{
  bool transform_allowed = false;        // transform = ... in the section (IENKI, MFDS)
  bool likelihood_allowed = false;       // likelihood = [...] in the section (EnKF, IENKI)
  bool imports_complete = true;          // refuse a constant of an imported file that has no value
  bool sets_constants = true;            // false: an inner recipe, prepared while compiling
  bool can_compile_again = true;         // false: refuse what needs it
  // whether two values, one of them kept_numbers(), are the same numbers
  std::function<bool(const RecipeValue &, const RecipeValue &)> same_kept_numbers;
};

// How a model's differential equations are solved: what its setter is given.
struct OdeSolverChoice
{
  std::string setter;
  int method; // 1: rk45, 2: rk4, 3: implicit
  double tolerance, absolute_tolerance, max_steps;
  int steps;
};

struct PreparedRecipe
{
  RecipeValue recipe;    // with the section's entries, as the engine reads them
  RecipeValue constants; // the file's, with the values given
  RecipeValue settings;  // the section's settings, for options_set_by_section()
  bool has_section = false;
  // Constants that were fixed when the model was compiled and are given another value:
  // each by its name, after the names of the imported files that lead to it. If there are any,
  // nothing else is filled in but "given": the model has to be compiled again with those values.
  std::vector<std::vector<std::string>> compile_again;
  RecipeValue given; // the constants given, each with its name
  // the constants that the models' C++ reads by name, for these setters (one for each model)
  std::vector<std::string> constant_setters;
  RecipeValue read_constants;
  std::vector<OdeSolverChoice> ode_solvers;
};

// What to tell the user after a run, from how often its differential equations were solved, were
// stopped after too many steps, and had a solution that is not finite ("": nothing).
std::string equations_report(double solved, double too_many_steps, double not_finite);
// The same of a Laplace approximation whose search did not converge.
std::string laplace_report(double gradient_norm, double tolerance);

// The recipe of a compiled file in the ilike language, ready for a run of one of
// its algorithm sections (sections: its name, or nothing, for the only one) with
// constants given by name. warnings: what the user should know, also when it stops.
PreparedRecipe prepare_recipe(const RecipeValue &recipe, const std::vector<std::string> &section,
                              const RecipeValue &constants_given, const PreparationOptions &options,
                              std::vector<std::string> &warnings);

// The section to run, as a place in the recipe's list "algorithms": that with the name given, or the
// only one (-1: there is none).
int chosen_section(const RecipeValue &recipe, const std::vector<std::string> &section);

// Of a recipe whose section was chosen (prepare_recipe()): a method, such as "mcmc_termination"
// (null: the section has none).
RecipeValue section_method(const RecipeValue &recipe, const std::string &name);
// Its SMC sequences ("smc_sequence") or those of ensemble inversion ("enk_sequence"), as calls of
// built-in functions: {sequences: [{builtin, arguments}, ...]}. The variable is a text; another
// argument that is one is a constant's name. Null if there are none.
RecipeValue section_sequences(const RecipeValue &recipe, const RecipeValue &constants, const std::string &name);

// Starting values (a list, one for each chain) against the declarations of the
// parameters section: kind, sizes and range. Variables not declared, or not
// given, are not checked.
void check_initial_values(const RecipeValue &initial_values, const RecipeValue &declarations,
                          const RecipeValue &constants);

}

#endif
