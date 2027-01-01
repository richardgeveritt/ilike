#ifndef MODEL_SOURCE_H
#define MODEL_SOURCE_H

// From what the lowering made of a model file to the C++ that is compiled: which
// functions ilike calls and in which role, the check of the author's functions
// against their roles, and the whole text.

#include "recipe_value.h"
#include <string>
#include <utility>
#include <vector>

namespace ilike
{

// How a function is called in a role. type: the form, for a role that allows several (a
// proposal that is or is not given the constants and the data), as the engine numbers
// them; 0 where there is one.
struct FunctionForm
{
  std::string result;
  std::string arguments;
  int type = 0;
};

// The form of a function from its signature, type name(arguments). Stops, saying what is
// wrong, if the role has no such form. (The text starts with "it" where it speaks of the
// function: the caller says which that is.)
FunctionForm function_form(const std::string &role, const std::string &signature);

// What a lowered file (ilike_language_lower()) needs besides: functions, a list of (name,
// role) for every function that the recipe and its algorithms use, in their order; and
// mentioned, the names that the author's C++ has between quotes, as in parameters["name"].
void add_functions_used(RecipeValue &lowered);

// The C++ of a model. lowered: user_code, generated_code, functions, headers, mentioned,
// outer_constants, model_constants, names_its_file, solves_odes of a lowered file.
// constants: the values of model_constants, which are written into it. Returns text;
// types, the form of each function by the name under which the model hands it over; and
// constants, the names whose values the model is told before a run.
RecipeValue model_source(const RecipeValue &lowered, const RecipeValue &constants);

// the name under which a model hands over a function used in a role
std::string handed_over_as(const std::string &function, const std::string &role);

}

#endif
