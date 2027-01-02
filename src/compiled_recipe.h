#ifndef COMPILED_RECIPE_H
#define COMPILED_RECIPE_H

// A model file made ready to run: parsed, its functions checked, its C++ written and built, the
// files it imports compiled for it, and the functions put into the recipe that the runs read.
// The front end builds the C++ (R by Rcpp, others by model_compiler.h: CompiledModels below)
// and does what needs its language.

#include "model_compiler.h"
#include "recipe_value.h"
#include "run_preparation.h"
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace ilike
{

// The C++ of one file (model_source.h) and what there is to know of it
struct ModelToBuild
{
  std::string text;
  std::vector<std::string> names;  // of the files that it was made from, whose folders may have headers of the author's
  RecipeValue functions;           // the C++ functions used: (name, role) each
  RecipeValue foreign;             // the functions in other languages, in the order of their numbers
  std::string user_code;           // the author's part of the text
  std::string file;                // named in the model's messages ("": it has none)
  bool solves_equations;           // it is told a solver before a run, and
  bool reads_constants;            // the constants that it reads by name
};

struct BuiltModel
{
  std::vector<std::pair<std::string, RecipeValue>> functions; // by the names under which it hands them over
  std::string key; // by which the front end finds the model again, to tell it things before a run
};

// What compiling asks of the front end. (quiet: a trial, of which the user is told nothing)
struct CompileHost
{
  std::function<BuiltModel(const ModelToBuild &model, bool quiet)> build;
  std::function<void(const std::string &text)> message, warning;
  // Whether a file is there, and the text of a file that is imported. Left empty: read as they are.
  std::function<bool(const std::string &path)> exists;
  std::function<std::string(const std::string &path)> read_import;
  // For functions in other languages (left empty: a file that has any is refused): loads a file of
  // that language, or code from the model file (one of the two is empty); and gives the expression of
  // a call with the values of constants in place of the names in it (those of used).
  std::function<void(const std::string &language, const std::string &path, const std::string &code, bool quiet)> load_code;
  std::function<std::string(const std::string &language, const std::string &expression, const std::vector<std::string> &used, const RecipeValue &constants)> with_values;
  // Notes on the author's C++ that only the front end can make: names, each with true or false. A
  // recipe has a note if its file, or one it imports, has it.
  std::function<RecipeValue(const std::string &user_code)> notes_on_code;
  // For active_subspace(...) (left empty: refused): the subspace found from the recipe as written,
  // a list with A and B, kept with the recipe
  std::function<RecipeValue(const RecipeValue &recipe, const RecipeValue &request, const RecipeValue &constants)> find_subspace;
  // entries for the recipe's "source": what the front end needs to compile it again
  RecipeValue source;
  // for tests: factors evaluated whole and not by plates; moves on elements through proposed particles
  bool whole_factors = false, moves_in_place = true;
};

// texts and names: of the files that make up the model. constants: values given for the file's
// constants, by name (those of an imported file are a list, under the import's name).
RecipeValue compile_recipe(const std::vector<std::string> &texts, const std::vector<std::string> &names, const RecipeValue &constants, const CompileHost &host);

// The recipe compiled again, with other values of constants that are fixed when compiling: those
// that prepare_recipe() names (PreparedRecipe::compile_again, given). What was added to the recipe
// since (another data set) is kept. Null if that cannot be done: its algorithms are not those compiled.
RecipeValue compile_again(const RecipeValue &recipe, const RecipeValue &given, const std::vector<std::vector<std::string>> &changed, const CompileHost &host);

// What a file holds, without compiling it: sections (name; entry, the function that most likely
// runs it), constants (name, type, value: null without a default), variables, and languages (of the
// functions that are not in C++).
RecipeValue describe_model(const std::vector<std::string> &texts, const std::vector<std::string> &names);

// The models of a front end that has the core build them. It must outlive the runs of the recipes
// compiled with its host().
class CompiledModels
{
public:
  explicit CompiledModels(const CompilerSettings &settings_in) : settings(settings_in) {}

  CompileHost host();
  // Tells the models of a recipe what they are told before a run: the constants that their C++ reads
  // by name, how their differential equations are solved, and the names of their files (two models with
  // the same C++ are one library, which has what it was told last). The constants are not copied: prepared
  // and the models share them.
  void tell(const PreparedRecipe &prepared) const;
  // How often the differential equations of these models were solved since this was last asked, were
  // stopped after too many steps, and had a solution that is not finite.
  std::vector<double> equation_counts(const PreparedRecipe &prepared) const;

  // how functions in other languages are called (ModelHost::foreign), and what is made of those of a
  // model (ModelToBuild::foreign) for that
  decltype(ModelHost::foreign) foreign = NULL;
  std::function<std::shared_ptr<void>(const RecipeValue &functions)> foreign_context;

private:
  CompilerSettings settings;
  std::map<std::string, std::shared_ptr<LoadedModel>> models;
  std::map<std::string, std::string> files; // (theirs, by the same names)
};

}

#endif
