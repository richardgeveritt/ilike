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

// The same where the names that it reads are known (those of its arguments that tell the forms
// apart) and not its signature, which is not checked.
FunctionForm function_form(const std::string &role, const std::vector<std::string> &names);

// What a lowered file (ilike_language_lower()) needs besides: functions, a list of (name,
// role) for every C++ function that the recipe and its algorithms use, in their order;
// foreign, those in other languages (their placeholders, as the lowering made them); and
// mentioned, the names that the author's C++ has between quotes, as in parameters["name"].
void add_functions_used(RecipeValue &lowered);

// The C++ of a model. lowered: user_code, generated_code, functions, foreign, headers,
// mentioned, outer_constants, model_constants, names_its_file, solves_odes of a lowered file.
// constants: the values of model_constants, which are written into it. Returns text;
// types, the form of each function by the name under which the model hands it over;
// constants, the names whose values the model is told before a run; and foreign, for each
// function in another language, in the order of the numbers by which the model calls it,
// its expression, the names of its arguments, and what is to be made of its result
// (wanted: "numbers", "matrix", "named" or "variables", with their names).
//
// A function in another language has a C++ function that stands for it, with the arguments
// of its role. It calls back the program that loaded the model (ModelHost, in
// ilike_model_interface.h) with what the expression reads: a whole object (parameters), one
// of its variables (parameters$theta), or another argument. So nothing of that language is
// in the model, which is compiled once. What the program must know: an argument's kind may
// also be 'i', an int; and two models with the same text have the same calls (their
// expressions are in it, with the values of constants), as they may share one library.
RecipeValue model_source(const RecipeValue &lowered, const RecipeValue &constants);

// the name under which a model hands over a function used in a role
std::string handed_over_as(const std::string &function, const std::string &role);
// and one in another language, or the gradient by finite differences of such a one (placeholder: as the
// lowering leaves it)
std::string foreign_function_name(const RecipeValue &placeholder);

}

#endif
