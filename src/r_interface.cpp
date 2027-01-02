// The functions that the package's R code calls. Each turns R's values into
// the engine's, calls the engine's function of the same name (core_functions.h)
// or one of its own headers, and turns what comes back into R's: nothing else
// is done here, so that another language needs only this file written again.

#include <RcppArmadillo.h>
#include "model_library.h"
#include "model_source.h"
#include "builtin_registry.h"
#include "compiled_recipe.h"
#include "core_functions.h"
#include "entry_points.h"
#include "file_version.h"
#include "finite_state_recursions.h"
#include "gaussian_mcmc_adaptor.h"
#include "ilike_language.h"
#include "ilike_spectral.h"
#include "pareto_smoothing.h"
#include "recipe_from_r.h"
#include "results_record.h"
#include "run_preparation.h"
#include "runs.h"
#include "smc_mcmc_move.h"
#include "transport_plan.h"
#include "utils.h"
#include <limits>
#include <map>
#include <memory>
#include <unordered_map>
#include <utility>

using ilike::recipe_from_R;
using ilike::recipe_to_R;
using ilike::RecipeValue;
using ilike::result_to_R;
using ilike::table_to_R;
using ilike::value_from_R;

// ---- before a run

// [[Rcpp::export]]
void reset_informs()
{
  ilike::reset_informs();
}

// [[Rcpp::export]]
double default_seed()
{
  return double(ilike::default_seed()); // (below 2^53: exact)
}

// An error that the core raises while a run is prepared, as a text that R's side
// raises (from_core() in R/entry_points.R): thrown through Rcpp it would have the
// class of a C++ exception, and name the function below as the one called.
template <class Function>
static SEXP or_refusal(const Function &function)
{
  try
  {
    return function();
  }
  catch (const std::exception &error)
  {
    Rcpp::CharacterVector text = Rcpp::CharacterVector::create(error.what());
    text.attr("class") = "ilike_refusal";
    return text;
  }
}

// What the user is told while something is prepared: R says it (from_core()).
static SEXP with_told(const Rcpp::RObject &value, const std::vector<ilike::Told> &told)
{
  if (!told.empty())
  {
    Rcpp::CharacterVector texts(told.size()), kinds(told.size());
    for (size_t i = 0; i < told.size(); ++i)
    {
      texts[i] = told[i].text;
      kinds[i] = told[i].warning ? "warning" : "message";
    }
    texts.attr("names") = kinds;
    Rf_setAttrib(value, Rf_install("told"), texts);
  }
  return value;
}

// R's values as the core's, and back, for a change of a few entries of a large list (a recipe). What
// the core leaves as it was comes back as the very R object that was given: nothing is copied or
// lost (functions, data of any size, attributes). Long numbers are not copied on the way in either:
// the core is given their sizes.
class KeptObjects
{
public:

  // longest: the length above which numbers are not copied. all: whether every object is
  // remembered, or (faster) only the long ones, the others being made again when they are given
  explicit KeptObjects(R_xlen_t longest = 1000, bool all = true) : longest(longest), all(all) {}

  RecipeValue take(SEXP x, const std::string &name = "")
  {
    const RecipeValue value = this->convert(x, name);
    // (holding the value, this map keeps its identity from being used again, and makes
    // the core copy what it changes)
    if (this->all || (Rf_xlength(x) > 1000))
      this->objects.emplace(value.identity(), std::make_pair(value, x));
    return value;
  }

  SEXP give(const RecipeValue &value) const
  {
    const auto found = this->objects.find(value.identity());
    if (found != this->objects.end())
      return found->second.second;
    if (!value.is_list())
      return recipe_to_R(value);
    const Rcpp::Shield<SEXP> output(Rf_allocVector(VECSXP, value.size())), names(Rf_allocVector(STRSXP, value.size()));
    bool named = false;
    for (size_t i = 0; i < value.size(); ++i)
    {
      SET_VECTOR_ELT(output, i, this->give(value[i]));
      SET_STRING_ELT(names, i, Rf_mkCharCE(value.name_of(i).c_str(), CE_UTF8));
      named = named || !value.name_of(i).empty();
    }
    if (named)
      Rf_setAttrib(output, R_NamesSymbol, names);
    return output;
  }

  // whether two values are the same numbers, read where R has them
  bool same_numbers(const RecipeValue &a, const RecipeValue &b) const
  {
    const auto x = this->objects.find(a.identity()), y = this->objects.find(b.identity());
    if ((x == this->objects.end()) || (y == this->objects.end()))
      return false;
    if (x->second.second == y->second.second)
      return true;
    const Rcpp::NumericVector u(x->second.second), v(y->second.second); // (no copy of doubles)
    return (u.size() == v.size()) && std::equal(u.begin(), u.end(), v.begin());
  }

private:

  const R_xlen_t longest;
  const bool all;
  std::unordered_map<const void *, std::pair<RecipeValue, SEXP>> objects;

  RecipeValue convert(SEXP x, const std::string &name)
  {
    if ((TYPEOF(x) == VECSXP) && !Rf_inherits(x, "data.frame"))
    {
      RecipeValue output = RecipeValue::list();
      const SEXP names = Rf_getAttrib(x, R_NamesSymbol);
      for (R_xlen_t i = 0; i < Rf_xlength(x); ++i)
      {
        const std::string key = (Rf_isNull(names) || (STRING_ELT(names, i) == NA_STRING)) ? "" : Rf_translateCharUTF8(STRING_ELT(names, i));
        output.push_back(this->take(VECTOR_ELT(x, i), key), key);
      }
      return output;
    }
    const SEXP kind = Rf_getAttrib(x, R_ClassSymbol);
    if ((TYPEOF(x) == VECSXP) || ((TYPEOF(x) != EXTPTRSXP) && !Rf_isNull(kind) && !Rf_isMatrix(x) && Rf_isObject(x)))
      return RecipeValue::other(Rf_isNull(kind) ? "list" : CHAR(STRING_ELT(kind, 0)));
    if ((TYPEOF(x) == REALSXP) || (TYPEOF(x) == INTSXP))
    {
      const SEXP sizes = Rf_getAttrib(x, R_DimSymbol);
      if ((Rf_xlength(x) > this->longest) || (!Rf_isNull(sizes) && (Rf_xlength(sizes) != 2)))
        return ilike::kept_numbers(size_t(Rf_xlength(x)), Rf_isNull(sizes) ? std::vector<size_t>() : Rcpp::as<std::vector<size_t>>(sizes));
      return value_from_R(x);
    }
    switch (TYPEOF(x))
    {
      case NILSXP: case LGLSXP: case STRSXP: return value_from_R(x);
      case EXTPTRSXP: return RecipeValue(ilike::FunctionReference{"cpp", name, R_ExternalPtrAddr(x)}); // (as value_from_R)
      case CLOSXP: case BUILTINSXP: case SPECIALSXP: return RecipeValue::other("function");
      case ENVSXP: return RecipeValue::other("environment");
      default: return RecipeValue::other(Rf_type2char(TYPEOF(x)));
    }
  }
};

static Rcpp::List ode_solvers_to_R(const std::vector<ilike::OdeSolverChoice> &solvers)
{
  Rcpp::List output(solvers.size());
  for (size_t i = 0; i < solvers.size(); ++i)
    output[i] = Rcpp::List::create(solvers[i].setter, solvers[i].method, solvers[i].tolerance, solvers[i].absolute_tolerance,
                                   solvers[i].max_steps, solvers[i].steps);
  return output;
}

// The recipe for a run of one of its sections, with its constants (run_preparation.h).
// section: its name, or NULL.
// [[Rcpp::export]]
SEXP prepare_recipe_in_core(const Rcpp::List &recipe, SEXP section, SEXP constants_given, bool transform_allowed,
                            bool likelihood_allowed, bool imports_complete, bool sets_constants, bool can_compile_again)
{
  std::vector<std::string> warnings;
  const Rcpp::RObject output = or_refusal([&]() -> SEXP {
    KeptObjects objects;
    ilike::PreparationOptions options;
    options.transform_allowed = transform_allowed;
    options.likelihood_allowed = likelihood_allowed;
    options.imports_complete = imports_complete;
    options.sets_constants = sets_constants;
    options.can_compile_again = can_compile_again;
    options.same_kept_numbers = [&](const RecipeValue &a, const RecipeValue &b) { return objects.same_numbers(a, b); };
    const ilike::PreparedRecipe prepared = ilike::prepare_recipe(
        objects.take(recipe), Rf_isNull(section) ? std::vector<std::string>() : Rcpp::as<std::vector<std::string>>(section),
        objects.take(constants_given), options, warnings);
    if (!prepared.compile_again.empty())
      return Rcpp::List::create(Rcpp::Named("compile_again") = prepared.compile_again,
                                Rcpp::Named("given") = Rcpp::RObject(objects.give(prepared.given)));
    return Rcpp::List::create(
        Rcpp::Named("recipe") = Rcpp::RObject(objects.give(prepared.recipe)), Rcpp::Named("constants") = Rcpp::RObject(objects.give(prepared.constants)),
        Rcpp::Named("settings") = Rcpp::RObject(objects.give(prepared.settings)), Rcpp::Named("has_section") = prepared.has_section,
        Rcpp::Named("constant_setters") = prepared.constant_setters,
        Rcpp::Named("read_constants") = Rcpp::RObject(prepared.read_constants.is_null() ? R_NilValue : objects.give(prepared.read_constants)),
        Rcpp::Named("ode_solvers") = ode_solvers_to_R(prepared.ode_solvers));
  });
  std::vector<ilike::Told> told;
  for (const std::string &w : warnings)
    told.push_back({true, w});
  return with_told(output, told);
}

// ---- compiling a model file (compiled_recipe.h)

// An error of an R function that the core called: it goes back to R as it is, with its class
struct ConditionFromR : public std::runtime_error
{
  ConditionFromR(const std::string &text, const Rcpp::RObject &condition_in) : std::runtime_error(text), condition(condition_in) {}
  Rcpp::RObject condition;
};

// What R does for the core while it compiles a file: functions, each of which returns list(value =),
// or list(error =) with the condition that stopped it (compile_host() in R/ilike_language.R)
class RCompileHost
{
public:
  RCompileHost(const Rcpp::List &functions_in) : functions(functions_in), objects(std::numeric_limits<R_xlen_t>::max()) {}

  KeptObjects &kept() { return this->objects; }

  template <class... Arguments>
  Rcpp::RObject call(const char *name, const Arguments &... arguments) const
  {
    const Rcpp::Function function = this->functions[name];
    const Rcpp::List outcome = function(arguments...);
    if (outcome.containsElementNamed("error"))
      throw ConditionFromR(Rcpp::as<std::string>(outcome["message"]), outcome["error"]);
    return outcome["value"];
  }

  ilike::CompileHost host()
  {
    ilike::CompileHost host;
    host.message = [this](const std::string &text) { this->call("message", text); };
    host.warning = [this](const std::string &text) { this->call("warning", text); };
    host.exists = [this](const std::string &path) { return Rcpp::as<bool>(this->call("exists", path)); };
    host.read_import = [this](const std::string &path) { return Rcpp::as<std::string>(this->call("read_import", path)); };
    host.build = [this](const ilike::ModelToBuild &model, bool quiet) {
      const Rcpp::List built(this->call("build", model.text, model.names, Rcpp::RObject(recipe_to_R(model.functions)), Rcpp::RObject(recipe_to_R(model.foreign)),
                                        model.user_code, model.file, model.solves_equations, model.reads_constants, quiet));
      ilike::BuiltModel output;
      output.key = Rcpp::as<std::string>(built["key"]);
      const Rcpp::List functions = built["functions"];
      const Rcpp::CharacterVector names = functions.names();
      for (R_xlen_t i = 0; i < functions.size(); ++i)
      {
        const std::string name = Rcpp::as<std::string>(names[i]);
        this->held.push_back(Rcpp::RObject(functions[i]));
        output.functions.emplace_back(name, this->objects.take(functions[i], name));
      }
      return output; };
    host.load_code = [this](const std::string &language, const std::string &path, const std::string &code, bool quiet) { this->call("load_code", language, path, code, quiet); };
    host.with_values = [this](const std::string &, const std::string &expression, const std::vector<std::string> &used, const RecipeValue &constants) {
      return Rcpp::as<std::string>(this->call("with_values", expression, used, Rcpp::RObject(this->objects.give(constants)))); };
    host.notes_on_code = [this](const std::string &code) { return value_from_R(this->call("notes_on_code", code)); };
    host.find_subspace = [this](const RecipeValue &recipe, const RecipeValue &request, const RecipeValue &constants) {
      const Rcpp::RObject found = this->call("find_subspace", Rcpp::RObject(this->objects.give(recipe)), Rcpp::RObject(recipe_to_R(request)), Rcpp::RObject(this->objects.give(constants)));
      this->held.push_back(found);
      return this->objects.take(found); };
    host.source = this->objects.take(this->functions["source"]);
    host.whole_factors = Rcpp::as<bool>(this->functions["whole_factors"]);
    host.moves_in_place = Rcpp::as<bool>(this->functions["moves_in_place"]);
    return host;
  }

private:
  Rcpp::List functions;
  KeptObjects objects;
  std::vector<Rcpp::RObject> held; // (so that R keeps what objects refers to)
};

template <class Function>
static SEXP compiled_or_condition(const Function &function)
{
  return or_refusal([&]() -> SEXP {
    try
    {
      return function();
    }
    catch (const ConditionFromR &error)
    {
      Rcpp::List output = Rcpp::List::create(error.condition);
      output.attr("class") = "ilike_condition";
      return output;
    } });
}

// (rng = false: R code runs inside, and may set R's seed)
// [[Rcpp::export(rng = false)]]
SEXP compile_in_core(const std::vector<std::string> &texts, const std::vector<std::string> &names, const Rcpp::List &constants, const Rcpp::List &host)
{
  return compiled_or_condition([&]() -> SEXP {
    RCompileHost r(host);
    return r.kept().give(ilike::compile_recipe(texts, names, r.kept().take(constants), r.host())); });
}

// The recipe compiled again with these constants (changed: the names of those that need it), or NULL
// [[Rcpp::export(rng = false)]]
SEXP compile_again_in_core(const Rcpp::List &recipe, const Rcpp::List &given, const std::vector<std::vector<std::string>> &changed, const Rcpp::List &host)
{
  return compiled_or_condition([&]() -> SEXP {
    RCompileHost r(host);
    return r.kept().give(ilike::compile_again(r.kept().take(recipe), r.kept().take(given), changed, r.host())); });
}

// [[Rcpp::export]]
SEXP describe_model(const std::vector<std::string> &texts, const std::vector<std::string> &names)
{
  return or_refusal([&]() -> SEXP { return recipe_to_R(ilike::describe_model(texts, names)); });
}

// The entry points and their options (entry_points.h).
// [[Rcpp::export]]
SEXP entry_points_table()
{
  return recipe_to_R(ilike::describe_entry_points());
}

// [[Rcpp::export]]
std::string likely_entry_point(const std::string &section, const std::string &file)
{
  return ilike::likely_entry_point(section, file);
}

// [[Rcpp::export]]
std::vector<std::string> setting_aliases(const std::string &option)
{
  return ilike::setting_aliases(option);
}

// [[Rcpp::export]]
SEXP options_set_by_section(const std::string &entry, const std::vector<std::string> &settings,
                            const std::vector<std::string> &given, bool ignore_unknown)
{
  return or_refusal([&]() -> SEXP {
    return Rcpp::wrap(ilike::options_set_by_section(entry, settings, given, ignore_unknown));
  });
}

// ---- a compiled model (model_library.h)

// --- a model's functions in other languages (model_source.h): each is an R function here,
// made by compile() (those of Python and Julia are loaded into R)

namespace
{

struct ForeignFunctions
{
  struct Function
  {
    SEXP function;
    std::string wanted;
    std::vector<std::string> names;
  };
  Rcpp::List kept; // (what keeps the functions from R's garbage collector)
  std::vector<Function> functions;
};

// (parameters_to_list() makes the list longer one element at a time)
SEXP list_of(const Parameters &parameters)
{
  size_t n = 0;
  for (auto it = parameters.vector_begin(); it != parameters.vector_end(); ++it) ++n;
  for (auto it = parameters.any_begin(); it != parameters.any_end(); ++it) ++n;
  Rcpp::List list(n);
  Rcpp::CharacterVector names(n);
  size_t i = 0;
  for (auto it = parameters.vector_begin(); it != parameters.vector_end(); ++it, ++i)
  {
    list[i] = Rcpp::wrap(*it->second.first);
    names[i] = it->first;
  }
  for (auto it = parameters.any_begin(); it != parameters.any_end(); ++it, ++i)
  {
    list[i] = boost::any_cast<SEXP>(*it->second.first);
    names[i] = it->first;
  }
  list.attr("names") = names;
  return list;
}

arma::mat column_of(SEXP x)
{
  const Rcpp::NumericVector values = Rcpp::as<Rcpp::NumericVector>(x);
  return arma::mat(values.begin(), values.size(), 1);
}

arma::mat matrix_of(SEXP x)
{
  if (!Rf_isObject(x) && Rf_isNumeric(x) && !Rf_isMatrix(x) && Rf_isNull(Rf_getAttrib(x, R_DimSymbol)))
    return column_of(x); // (what as.matrix() gives)
  static const Rcpp::Function as_matrix("as.matrix", R_BaseNamespace);
  const Rcpp::NumericMatrix values = (!Rf_isObject(x) && (TYPEOF(x) == REALSXP) && Rf_isMatrix(x)) ? Rcpp::NumericMatrix(x) : Rcpp::NumericMatrix(as_matrix(x));
  return arma::mat(values.begin(), values.nrow(), values.ncol());
}

// (ModelHost::foreign)
void call_r_function(void *context, int number, const ilike::ForeignArgument *arguments, int number_of_arguments, Parameters &results)
{
  const ForeignFunctions::Function &f = static_cast<const ForeignFunctions *>(context)->functions.at(number);
  Rcpp::Shield<SEXP> call(Rf_allocVector(LANGSXP, number_of_arguments + 1));
  SETCAR(call, f.function);
  SEXP cell = CDR(call);
  for (int i = 0; i < number_of_arguments; ++i, cell = CDR(cell))
  {
    const void *const value = arguments[i].value;
    switch (arguments[i].kind)
    {
      case 'p': SETCAR(cell, list_of(*static_cast<const Parameters *>(value))); break;
      case 'm': SETCAR(cell, Rcpp::wrap(*static_cast<const arma::mat *>(value))); break;
      case 'v':
      {
        const arma::colvec &v = *static_cast<const arma::colvec *>(value);
        SETCAR(cell, Rcpp::NumericVector(v.begin(), v.end()));
        break;
      }
      case 's': SETCAR(cell, Rcpp::wrap(*static_cast<const std::string *>(value))); break;
      case 'i': SETCAR(cell, Rf_ScalarInteger(*static_cast<const int *>(value))); break;
      default: SETCAR(cell, Rf_ScalarReal(*static_cast<const double *>(value)));
    }
  }
  const Rcpp::RObject x = Rcpp::Rcpp_fast_eval(call, R_GlobalEnv);
  if (f.wanted == "numbers")
    results[""] = column_of(x);
  else if (f.wanted == "matrix")
    results[""] = matrix_of(x);
  else if (f.wanted == "named")
    results = ilike::list_to_parameters(Rcpp::List(x));
  else if (!Rf_isNewList(x)) // (the data variables: one by itself, or by name)
    results[""] = column_of(x);
  else
  {
    const Rcpp::List values(x);
    for (const std::string &name : f.names)
      if (values.containsElementNamed(name.c_str()))
        results[name] = column_of(values[name]);
  }
}

// What a loaded model calls, by its address. R keeps every model loaded, so these are kept
// too; a model registered again (compile() for the same file) has the same calls.
ForeignFunctions *keep_foreign_functions(ilike::ModelRegister model, const Rcpp::List &given)
{
  static std::map<ilike::ModelRegister, std::unique_ptr<ForeignFunctions>> kept;
  std::unique_ptr<ForeignFunctions> functions(new ForeignFunctions);
  functions->kept = given;
  for (R_xlen_t i = 0; i < given.size(); ++i)
  {
    const Rcpp::List one = given[i];
    functions->functions.push_back({one["f"], Rcpp::as<std::string>(one["wanted"]), Rcpp::as<std::vector<std::string>>(one["names"])});
  }
  return (kept[model] = std::move(functions)).get();
}

}

// entry: the address of a model's ilike_model_register, from the library that R loaded (and keeps).
// The functions by name, as the pointers that a recipe holds, and the model itself, for its setters.
// [[Rcpp::export]]
Rcpp::List model_from_library(SEXP entry, Rcpp::List foreign)
{
  const ilike::ModelRegister model = *Rcpp::XPtr<ilike::ModelRegister>(entry);
  std::unique_ptr<ilike::ModelLibrary> library = (foreign.size() == 0) ? ilike::register_model(model)
                                                                     : ilike::register_model(model, call_r_function, keep_foreign_functions(model, foreign));
  Rcpp::List functions(library->functions.size());
  Rcpp::CharacterVector names(library->functions.size());
  for (size_t i = 0; i < library->functions.size(); ++i)
  {
    // (a recipe's pointer points to a place where the function's address is kept)
    functions[i] = Rcpp::XPtr<ilike::ModelFunction>(new ilike::ModelFunction(library->functions[i].second), true);
    names[i] = library->functions[i].first;
  }
  functions.attr("names") = names;
  return Rcpp::List::create(Rcpp::Named("functions") = functions, Rcpp::Named("library") = Rcpp::XPtr<ilike::ModelLibrary>(library.release(), true));
}

// [[Rcpp::export]]
void model_set_constants(SEXP library, const Rcpp::List &constants)
{
  Rcpp::XPtr<ilike::ModelLibrary>(library)->setters.constants(ilike::list_to_parameters(constants));
}

// [[Rcpp::export]]
void model_set_file(SEXP library, const std::string &file)
{
  Rcpp::XPtr<ilike::ModelLibrary>(library)->setters.file(file);
}

// [[Rcpp::export]]
void model_set_ode_solver(SEXP library, int method, double tolerance, double absolute_tolerance, double max_steps, int steps)
{
  Rcpp::XPtr<ilike::ModelLibrary>(library)->setters.ode_solver(method, tolerance, absolute_tolerance, max_steps, steps);
}

// what to tell the user of these counts, and of a Laplace approximation that did not converge (run_preparation.h)
// [[Rcpp::export(rng = false)]]
std::string equations_report(double solved, double too_many_steps, double not_finite)
{
  return ilike::equations_report(solved, too_many_steps, not_finite);
}

// [[Rcpp::export(rng = false)]]
std::string laplace_report(double gradient_norm, double tolerance)
{
  return ilike::laplace_report(gradient_norm, tolerance);
}

// the last version that changed what files mean (file_version.h), for the test that holds it against R/version.R
// [[Rcpp::export(rng = false)]]
std::string last_version_step()
{
  return ilike::last_version_step();
}

// how often its differential equations were solved, too many steps were needed, and the solution was not finite
// [[Rcpp::export]]
Rcpp::NumericVector model_ode_counts(SEXP library, bool reset)
{
  Rcpp::NumericVector counts(3);
  Rcpp::XPtr<ilike::ModelLibrary>(library)->setters.ode_counts(&counts[0], reset);
  return counts;
}

// ---- one operation to prepare a run and one to run it (runs.h)

// A prepared run, which R holds until it is run. The recipe is held too: the models' compiled
// functions in it are R's.
struct HeldRun
{
  std::unique_ptr<ilike::PreparedRun> run;
  Rcpp::List recipe;
  std::shared_ptr<Rcpp::RObject> smoothed; // (an array that a run of EnKF may make; empty for the others)
};

// options: those given in the call, by name; defaults: R's own for the others. calls: functions
// that R is asked for, or NULL: seed_chosen(seed), starting_values(seed), may_replace(folder).
// values: those of the variables at which a model is evaluated, or where a search starts. describe:
// the run is only described: what write_algorithm() needs is given back. settings_checked: as in
// RunRequest. (rng = false: R's random state is left to the functions called, which
// set it and put it back. Rcpp would write its own copy over it at the end.)
// [[Rcpp::export(rng = false)]]
SEXP prepare_run_in_core(const std::string &entry, const Rcpp::List &recipe, SEXP section, SEXP constants, const Rcpp::List &options,
                         const Rcpp::List &defaults, const Rcpp::List &calls, SEXP values, int number_of_threads,
                         bool can_compile_again, bool describe, bool settings_checked)
{
  std::vector<ilike::Told> told;
  const Rcpp::RObject output = or_refusal([&]() -> SEXP {
    // (what the core did not change is given back to write_algorithm() as R has it; otherwise
    // only long constants are, which the models' setters are given)
    KeptObjects objects(R_XLEN_T_MAX, describe);
    auto take = [&](SEXP x) { return objects.take(x); };
    ilike::RunRequest request;
    request.entry = entry;
    request.recipe = take(recipe);
    if (!Rf_isNull(section))
      request.section = Rcpp::as<std::vector<std::string>>(section);
    request.constants = take(constants);
    request.options = take(options);
    request.defaults = take(defaults);
    request.number_of_threads = size_t(number_of_threads);
    request.can_compile_again = can_compile_again;
    request.to_describe = describe;
    request.settings_checked = settings_checked;

    ilike::FrontEnd front_end;
    Rcpp::RObject start; // (the starting values, once R has been asked)
    if (!Rf_isNull(calls["seed_chosen"]))
      front_end.seed_chosen = [&](double seed) { Rcpp::Function f = calls["seed_chosen"]; f(seed); };
    if (!Rf_isNull(calls["may_replace"]))
      front_end.may_replace = [&](const std::string &folder) { Rcpp::Function f = calls["may_replace"]; return Rcpp::as<bool>(f(folder)); };
    if (!Rf_isNull(calls["starting_values"]))
      front_end.starting_values = [&](double seed) {
        Rcpp::Function f = calls["starting_values"];
        start = f(seed);
        ilike::StartingValues output;
        if (Rf_xlength(start) == 0)
          return output;
        const Rcpp::List points(start); // (held by the function below)
        output.values = value_from_R(points);
        output.points = [points]() { return ilike::make_initial_points(points); };
        return output;
      };
    if (!Rf_isNull(values))
      front_end.parameters = [given = Rcpp::List(values)]() { return ilike::list_to_parameters(given); };
    if (recipe.containsElementNamed("held_values") && (TYPEOF(recipe["held_values"]) == VECSXP))
      front_end.held_values = [held = Rcpp::List(recipe["held_values"])]() { return ilike::list_to_parameters(held); };

    if (recipe.containsElementNamed("continue_particles") && (TYPEOF(recipe["continue_particles"]) == VECSXP))
      front_end.continue_particles = [points = Rcpp::List(recipe["continue_particles"])]() { return ilike::make_initial_points(points); };

    std::shared_ptr<Rcpp::RObject> smoothed;
    if (entry == "EnKF")
    {
      smoothed = std::make_shared<Rcpp::RObject>();
      front_end.smoothed_members = [smoothed](const std::vector<size_t> &sizes, const std::vector<std::string> &names) {
        Rcpp::NumericVector members(sizes[0] * sizes[1] * sizes[2]);
        *smoothed = members;
        members.attr("dim") = Rcpp::IntegerVector::create(int(sizes[0]), int(sizes[1]), int(sizes[2]));
        members.attr("dimnames") = Rcpp::List::create(R_NilValue, R_NilValue, Rcpp::wrap(names));
        return &members[0];
      };
    }

    std::unique_ptr<ilike::PreparedRun> run = ilike::prepare_run(request, front_end, told);
    const ilike::PreparedRecipe &prepared = run->prepared;
    if (!prepared.compile_again.empty())
      return Rcpp::List::create(Rcpp::Named("compile_again") = prepared.compile_again,
                                Rcpp::Named("given") = Rcpp::RObject(objects.give(prepared.given)));
    Rcpp::List to_describe;
    if (describe)
      to_describe = Rcpp::List::create(
          Rcpp::Named("settings") = Rcpp::RObject(objects.give(prepared.settings)), Rcpp::Named("recipe") = Rcpp::RObject(objects.give(prepared.recipe)),
          Rcpp::Named("constants") = Rcpp::RObject(objects.give(prepared.constants)), Rcpp::Named("options") = Rcpp::RObject(objects.give(run->options)),
          Rcpp::Named("initial_values") = start);
    // (what R needs before and after the run)
    const std::string folder = run->folder ? run->folder->prefix() : "";
    auto whole = [&](const char *name) { return run->options.contains(name) ? run->options[name].as_int() : NA_INTEGER; };
    Rcpp::List result = Rcpp::List::create(
        Rcpp::Named("run") = R_NilValue, Rcpp::Named("results_directory") = folder, Rcpp::Named("burn_in") = whole("burn_in"),
        Rcpp::Named("thin") = whole("thin"), Rcpp::Named("check_chains") = run->options.contains("check_chains") && run->options["check_chains"].as_bool(),
        Rcpp::Named("constant_setters") = prepared.constant_setters,
        Rcpp::Named("read_constants") = Rcpp::RObject(prepared.read_constants.is_null() ? R_NilValue : objects.give(prepared.read_constants)),
        Rcpp::Named("ode_solvers") = ode_solvers_to_R(prepared.ode_solvers), Rcpp::Named("description") = to_describe);
    if (run->over_data)
      result["over_data"] = true;
    if (!run->front_end_part.is_null())
    {
      result["front_end_part"] = Rcpp::RObject(recipe_to_R(run->front_end_part));
      if (entry == "MFDS") // (the runs that follow are given the same)
        result["constants"] = Rcpp::RObject(objects.give(prepared.constants));
    }
    if (!run->sequence_to_check.is_null())
    {
      result["sequence_to_check"] = Rcpp::RObject(recipe_to_R(run->sequence_to_check));
      result["seed"] = run->seed;
    }
    result["run"] = Rcpp::XPtr<HeldRun>(new HeldRun{std::move(run), recipe, smoothed}, true);
    return result;
  });
  return with_told(output, told);
}

// Runs it. changes: what is different this time (PreparedRun::run), or NULL. last: whether it is
// not run again, so that what it held is let go when it ends. (The populations that a run's adaptors
// were given are an object of the engine that R holds for the next round, and frees.)
// [[Rcpp::export]]
SEXP run_prepared(SEXP prepared, SEXP changes = R_NilValue, bool last = true)
{
  Rcpp::XPtr<HeldRun> held(prepared);
  if (!held->run)
    ilike::stop("This run has been made already.");
  std::unique_ptr<ilike::PreparedRun> ends;
  if (last)
    ends = std::move(held->run);
  ilike::PreparedRun &run = last ? *ends : *held->run;
  const RecipeValue result = run.run(Rf_isNull(changes) ? RecipeValue() : value_from_R(changes));
  if (result.is_null())
    return R_NilValue;
  if (result.name_of(0) != "value") // (all that was found, by name)
  {
    Rcpp::List found = recipe_to_R(result);
    if (result.contains("importance_log_evidence")) // (a number with attributes)
      found["importance_log_evidence"] = result_to_R(result["importance_log_evidence"]);
    return found;
  }
  if (!result[0].is_real()) // (the meeting times of pairs of chains)
    return recipe_to_R(result[0]);
  if (held->smoothed && !held->smoothed->isNULL())
  {
    Rcpp::NumericVector value = Rcpp::wrap(result[0].reals());
    value.attr("smoothed") = *held->smoothed;
    *held->smoothed = R_NilValue;
    return value;
  }
  // (a value with nothing beside it, as evaluate_log() gives: no need of what is below, which takes
  // as long as some evaluations)
  if ((result.size() == 1) && !run.adaptation_record)
    return Rcpp::wrap(result[0].reals());
  std::map<std::string, Rcpp::RObject> made;
  if (run.adaptation_record)
    made["adaptation_record"] = Rcpp::XPtr<ilike::AdaptationRecord>(run.adaptation_record.release(), true);
  if (result.contains("restored_shifts")) // (numbers with names)
  {
    const RecipeValue &shifts = result["restored_shifts"];
    Rcpp::NumericVector numbers(shifts.size());
    for (size_t i = 0; i < shifts.size(); ++i)
      numbers[i] = shifts[i].as_double();
    numbers.attr("names") = Rcpp::wrap(shifts.names());
    made["restored_shifts"] = numbers;
  }
  return result_to_R(result, {"components", "models", "nodes"}, made);
}

// Lets go of a prepared run that is not made again (R would only do so when it next tidies its
// memory): its folder is removed if nothing was written.
// [[Rcpp::export(rng = false)]]
void release_prepared(SEXP prepared)
{
  Rcpp::XPtr<HeldRun>(prepared)->run.reset();
}

// The package's version, for what is written with the results.
// [[Rcpp::export(rng = false)]]
void tell_version_to_core(const std::string &version)
{
  ilike::set_ilike_version(version);
}

// Named values kept in an HDF5 file with the results, and read back (NULL: none).
// [[Rcpp::export(rng = false)]]
void write_values_in_core(const std::string &path, const std::string &group, const Rcpp::List &values)
{
  ilike::write_values(path, group, value_from_R(values));
}

// [[Rcpp::export(rng = false)]]
SEXP read_values_in_core(const std::string &path, const std::string &group)
{
  return recipe_to_R(ilike::read_values(path, group));
}

// The cost of pairs of chains (cost_of_pairs() in results_record.h); cap: NULL or 0 for none.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector cost_of_pairs_in_core(const std::vector<int> &meeting_times, int length, int lag, int cap)
{
  return Rcpp::wrap(ilike::cost_of_pairs(meeting_times, length, lag, cap));
}

// Which of the SMC samplers runs a section (smc_weighting() in runs.h). weighting: as given, or NULL.
// [[Rcpp::export]]
SEXP smc_weighting_in_core(const Rcpp::List &recipe, SEXP section, SEXP weighting)
{
  return or_refusal([&]() -> SEXP {
    return Rcpp::wrap(ilike::smc_weighting(value_from_R(recipe), Rf_isNull(section) ? std::vector<std::string>() : Rcpp::as<std::vector<std::string>>(section),
                                           value_from_R(weighting)));
  });
}

// ---- the language and the built-in functions

// The syntax tree of a file in the ilike language (dev/ilike-language.md,
// I3a), for inspection and tests: as an R list, or as JSON.
// [[Rcpp::export]]
SEXP ilike_language_syntax_tree(const std::string &text, const std::string &file_name, bool json)
{
  const RecipeValue tree = ilike::parse_ilike_language(text, file_name);
  return json ? Rcpp::wrap(tree.to_json()) : recipe_to_R(tree);
}

// [[Rcpp::export]]
bool is_ilike_language_text(const std::string &text)
{
  return ilike::is_ilike_language(text);
}

// [[Rcpp::export]]
SEXP ilike_language_lower(const std::vector<std::string> &texts, const std::vector<std::string> &file_names,
                          SEXP constant_values = R_NilValue)
{
  return recipe_to_R(ilike::ilike_language_lower(texts, file_names, recipe_from_R(constant_values)));
}

// [[Rcpp::export]]
std::string ilike_find_cpp_function_signature(const std::string &code, const std::string &name)
{
  return ilike::find_cpp_function_signature(code, name);
}

// The C++ of a lowered model file (model_source.h), but for what R adds to it. lowered:
// the entries of ilike_language_lower()'s result that it reads; constants: the values of
// model_constants.
// [[Rcpp::export]]
SEXP model_source(SEXP lowered, SEXP constants)
{
  return recipe_to_R(ilike::model_source(recipe_from_R(lowered), recipe_from_R(constants)));
}

// How a function is called in a role: its result, its arguments and the number of its form;
// from its signature, or from names, those that it reads
// [[Rcpp::export]]
Rcpp::List function_form(const std::string &role, const std::string &signature, Rcpp::Nullable<Rcpp::CharacterVector> names = R_NilValue)
{
  const ilike::FunctionForm form = names.isNull() ? ilike::function_form(role, signature)
                                                  : ilike::function_form(role, Rcpp::as<std::vector<std::string>>(names.get()));
  return Rcpp::List::create(Rcpp::Named("result") = form.result, Rcpp::Named("arguments") = form.arguments, Rcpp::Named("type") = double(form.type));
}

// The registry of built-ins (dev/plan.md 3.14, I2), for builtin_table().
// [[Rcpp::export]]
SEXP builtin_registry_table()
{
  return recipe_to_R(ilike::builtin_table());
}

// ---- what a recipe holds, for write_algorithm() and the tests

// [[Rcpp::export]]
std::string recipe_json(SEXP recipe)
{
  return ilike::value_from_R(recipe).to_json();
}

// A call to a built-in with its arguments bound.
// [[Rcpp::export]]
SEXP bound_builtin_call(SEXP node, const std::string &role, SEXP constants, const std::string &proposal_type, bool barker)
{
  return recipe_to_R(ilike::bound_builtin(recipe_from_R(node), role, recipe_from_R(constants), proposal_type, barker));
}

// [[Rcpp::export]]
Rcpp::NumericVector recipe_function_numbers(SEXP compiled)
{
  return Rcpp::wrap(ilike::recipe_function_numbers(recipe_from_R(compiled)));
}

// [[Rcpp::export]]
Rcpp::NumericVector smc_schedule(SEXP sequences, SEXP constants)
{
  return Rcpp::wrap(ilike::smc_schedule(recipe_from_R(sequences), recipe_from_R(constants)));
}

// [[Rcpp::export]]
Rcpp::List ssm_time_index(SEXP recipe, SEXP constants)
{
  return recipe_to_R(ilike::ssm_time_index(recipe_from_R(recipe), recipe_from_R(constants)));
}

// [[Rcpp::export]]
SEXP generated_function_value(SEXP f, bool string, bool takes_parameters)
{
  return recipe_to_R(ilike::generated_function_value(recipe_from_R(f), string, takes_parameters));
}

// [[Rcpp::export]]
Rcpp::List mfds_moments(SEXP recipe, SEXP constants)
{
  return recipe_to_R(ilike::mfds_moments(recipe_from_R(recipe), recipe_from_R(constants)));
}

// The target acceptance rate of a mirror proposal in d dimensions, unless given.
// [[Rcpp::export]]
double mirror_default_target(int d)
{
  return ilike::mirror_default_target_acceptance(size_t(d));
}

// ---- the runs (algorithm_interface.cpp). Each argument is converted here, in the
// order of the function's arguments, but for those that only some runs read.

// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  return table_to_R(ilike::do_dc_tree(model, parameters, seed));
}

// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree_given(const Rcpp::List &model_R, const Rcpp::List &parameters_R, const Rcpp::List &given_R, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters given = ilike::list_to_parameters(given_R);
  return table_to_R(ilike::do_dc_tree_given(model, parameters, given, seed));
}

// [[Rcpp::export]]
double do_particle_filter_with_policy(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                      const Rcpp::List &algorithm_parameter_list_R,
                                      size_t number_of_particles,
                                      const Rcpp::List &A_R, const Rcpp::List &b_R,
                                      const Rcpp::NumericVector &c_R,
                                      size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return ilike::do_particle_filter_with_policy(
      model, parameters, algorithm_parameters, number_of_particles,
      {size_t(A_R.size()), size_t(b_R.size()), size_t(c_R.size())},
      [&](size_t k, arma::mat &A, arma::colvec &b, double &c) {
        A = Rcpp::as<arma::mat>(A_R[k]);
        b = Rcpp::as<arma::colvec>(b_R[k]);
        c = c_R[k];
      }, seed);
}

// ---- evaluations at given values, the data, and draws (algorithm_interface.cpp). Values
// that were converted only in some calls, or late in one, are given by functions, so that
// one of the wrong type is refused where it always was. The recipe is converted by
// value_from_R: only a run checks that each line of its algorithm section was read, and
// recipe_from_R's preparation for that calls R, which a short evaluation would feel.

// The point with this number (from 0) of a list of points, each a list of named values.
static std::function<Parameters(size_t)> point_of(const Rcpp::List &points)
{
  return [&points](size_t i) { return ilike::list_to_parameters(Rcpp::as<Rcpp::List>(points[i])); };
}

static std::function<Parameters()> values_of(const Rcpp::List &values)
{
  return [&values]() { return ilike::list_to_parameters(values); };
}

// [[Rcpp::export]]
arma::mat do_evaluate_gradient_log(const Rcpp::List &model_R,
                                   const Rcpp::List &model_parameters_R,
                                   const Rcpp::List &parameters_in,
                                   const std::string &variable,
                                   const Rcpp::IntegerVector &index_in,
                                   size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  const Parameters parameters = ilike::list_to_parameters(parameters_in);
  return ilike::do_evaluate_gradient_log(model, model_parameters, parameters, variable,
                                         Rcpp::as<std::vector<int>>(index_in), seed);
}

// [[Rcpp::export]]
arma::mat do_gradients_at_stored_points(const Rcpp::List &model_R,
                                          const Rcpp::List &model_parameters_R,
                                          const Rcpp::List &points,
                                          const std::vector<std::string> &variables,
                                          size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  return ilike::do_gradients_at_stored_points(model, model_parameters, points.size(), point_of(points), variables, seed);
}

// [[Rcpp::export]]
arma::mat do_evaluate_hessian_log(const Rcpp::List &model_R,
                                  const Rcpp::List &model_parameters_R,
                                  const Rcpp::List &parameters_in,
                                  const std::vector<std::string> &variables,
                                  const Rcpp::IntegerVector &index_in,
                                  size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  const Parameters parameters = ilike::list_to_parameters(parameters_in);
  return ilike::do_evaluate_hessian_log(model, model_parameters, parameters, variables,
                                        Rcpp::as<std::vector<int>>(index_in), seed);
}

// [[Rcpp::export]]
Rcpp::List do_evaluate_gradients_at_points(const Rcpp::List &model_R,
                                           const Rcpp::List &model_parameters_R,
                                           const Rcpp::List &parameters_in,
                                           const arma::mat &points,
                                           const std::string &variable,
                                           const Rcpp::IntegerVector &index_in,
                                           size_t draws,
                                           size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  return recipe_to_R(ilike::do_evaluate_gradients_at_points(
      model, model_parameters, values_of(parameters_in), points, variable, Rcpp::as<std::vector<int>>(index_in),
      draws, seed));
}

// (each point's result is made into R's as soon as it is there: a long series has
// large ones)
// [[Rcpp::export]]
Rcpp::List do_forward_backward(const Rcpp::List &model_R,
                               const Rcpp::List &model_parameters_R,
                               const Rcpp::List &algorithm_parameter_list_R,
                               const Rcpp::List &points,
                               int factor_in,
                               bool pairwise,
                               size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  Rcpp::List results(points.size());
  ilike::do_forward_backward(
      model, model_parameters, algorithm_parameters, points.size(), point_of(points), factor_in, pairwise, seed,
      [&](size_t m, const ilike::FiniteStateSmoothing &out) {
        Rcpp::List one = Rcpp::List::create(Rcpp::Named("log_likelihood") = out.log_likelihood,
                                            Rcpp::Named("filtering") = out.filtering,
                                            Rcpp::Named("smoothing") = out.smoothing,
                                            Rcpp::Named("viterbi") = Rcpp::NumericVector(out.viterbi.begin(), out.viterbi.end()));
        if (pairwise)
          one["pairwise"] = out.pairwise;
        // several state variables: the Viterbi path in each one's values
        if (out.variables.size() > 1)
        {
          Rcpp::NumericMatrix values = Rcpp::wrap(out.viterbi_values);
          Rcpp::colnames(values) = Rcpp::wrap(out.variables);
          one["viterbi"] = values;
          one["variables"] = Rcpp::wrap(out.variables);
        }
        results[m] = one;
      });
  return results;
}

// (with attribute sign, 1 or -1, when a factor's estimate may be negative: the
// value is then the log of the absolute value)
// [[Rcpp::export]]
Rcpp::NumericVector do_evaluate_log(const Rcpp::List &model_R,
                       const Rcpp::List &model_parameters_R,
                       const Rcpp::List &algorithm_parameter_list_R,
                       const Rcpp::List &parameters_in,
                       const Rcpp::IntegerVector &index_in,
                       const std::string &results_name_in,
                       size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const Parameters parameters = ilike::list_to_parameters(parameters_in);
  double sign = 0.0;
  Rcpp::NumericVector result(1);
  result[0] = ilike::do_evaluate_log(model, model_parameters, algorithm_parameters, parameters,
                                     Rcpp::as<std::vector<int>>(index_in), results_name_in, seed, sign);
  if (sign != 0.0)
    result.attr("sign") = sign;
  return result;
}

// [[Rcpp::export]]
double do_predictive_score(const Rcpp::List &model_R,
                           const Rcpp::List &model_parameters_R,
                           const Rcpp::List &particles_in,
                           const Rcpp::NumericVector &log_weights_in,
                           int factor_in,
                           size_t points_per_particle,
                           const Rcpp::List &test_in,
                           size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  const arma::colvec log_weights = Rcpp::as<arma::colvec>(log_weights_in);
  return ilike::do_predictive_score(model, model_parameters, particles_in.size(), point_of(particles_in), log_weights,
                                    factor_in, points_per_particle, values_of(test_in), seed);
}

// [[Rcpp::export]]
Rcpp::NumericVector do_evaluate_terms(const Rcpp::List &model_R,
                                const Rcpp::List &model_parameters_R,
                                const Rcpp::List &parameters_in,
                                int factor_in,
                                size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  return Rcpp::wrap(ilike::do_evaluate_terms(model, model_parameters, values_of(parameters_in), factor_in, seed));
}

// The model's data, as a named list of matrices.
// [[Rcpp::export]]
Rcpp::List do_get_data(const Rcpp::List &model_R)
{
  const Data data = ilike::do_get_data(value_from_R(model_R));
  Rcpp::List out;
  for (const std::string &name : data.get_vector_variables())
    out[name] = Rcpp::wrap(data[name]);
  return out;
}

// [[Rcpp::export]]
Rcpp::List do_simulate_forecast(const Rcpp::List &model_R, int factor_in, const Rcpp::List &parameters_in, int t, int n, size_t seed)
{
  const RecipeValue model = value_from_R(model_R);
  Rcpp::List out(parameters_in.size());
  ilike::do_simulate_forecast(model, factor_in, parameters_in.size(), point_of(parameters_in), t, n, seed,
                              [&](size_t p, const arma::mat &draws) { out[p] = Rcpp::wrap(draws); });
  return out;
}

// [[Rcpp::export]]
arma::mat do_simulate_unnormalised(const Rcpp::List &model_R,
                                   const std::string &variable,
                                   const Rcpp::List &parameters_in,
                                   size_t draws,
                                   const std::string &method,
                                   size_t sweeps,
                                   size_t seed)
{
  return ilike::do_simulate_unnormalised(value_from_R(model_R), variable, values_of(parameters_in), draws, method,
                                         sweeps, seed);
}

// The factors a move uses, numbered from 1, from the function that its recipe entry holds
// (*_factor_index), for maximise(). A model compiled in R gives R's own vector, which is
// passed on (the engine's way to the same numbers: recipe_function_numbers).
// [[Rcpp::export]]
Rcpp::NumericVector do_recipe_factor_index(const Rcpp::List &holder)
{
  const RecipeValue value = value_from_R(holder);
  return Rcpp::wrap(value["index"].function_pointer<ilike::NumericVectorPtr>()());
}

// ---- Laplace and INLA (algorithm_interface.cpp)

// [[Rcpp::export]]
Rcpp::List do_inla_points(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R,
                          const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_R,
                          const std::vector<std::string> &variables, const std::string &transform_source,
                          const arma::mat &points_z, size_t seed, const std::vector<int> &draws_per_point,
                          const std::vector<int> &simplified_elements, bool simplified_required, int check_draws,
                          const std::string &check_method, int check_moves, double check_rho, double simplified_cutoff)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  Rcpp::List latent_draws(points_z.n_rows);
  Rcpp::List out = recipe_to_R(ilike::do_inla_points(
      model, model_parameters, values_of(algorithm_parameter_list_R), values_of(initial_R), variables,
      transform_source, points_z, seed, draws_per_point, simplified_elements, simplified_required, check_draws,
      check_method, check_moves, check_rho, simplified_cutoff,
      [&](size_t k, const arma::mat &drawn) { latent_draws[k] = Rcpp::wrap(drawn); }));
  out["latent_draws"] = latent_draws;
  return out;
}

// ---- MFDS for a hierarchical model (mfds_groups.cpp)

// The log target of the second stage, as a likelihood function of a recipe.
// [[Rcpp::export]]
SEXP do_mfds_groups_target()
{
  return Rcpp::XPtr<ilike::EvaluateLogLikelihoodPtr>(new ilike::EvaluateLogLikelihoodPtr(ilike::do_mfds_groups_target()));
}

// And its gradient (NULL when a prior's term has none).
// [[Rcpp::export]]
SEXP do_mfds_groups_target_gradient()
{
  const ilike::EvaluateGradientLogLikelihoodPtr gradient = ilike::do_mfds_groups_target_gradient();
  if (gradient == NULL)
    return R_NilValue;
  return Rcpp::XPtr<ilike::EvaluateGradientLogLikelihoodPtr>(new ilike::EvaluateGradientLogLikelihoodPtr(gradient));
}

// [[Rcpp::export]]
arma::colvec do_mfds_groups_gradient_at(const Rcpp::List &phi)
{
  return ilike::do_mfds_groups_gradient_at(ilike::list_to_parameters(phi));
}

// [[Rcpp::export]]
arma::colvec do_mfds_groups_log_target(const std::vector<std::string> &names, const arma::mat &phi)
{
  return ilike::do_mfds_groups_log_target(names, phi);
}

// [[Rcpp::export]]
Rcpp::List do_mfds_groups_start(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t n, size_t seed)
{
  return recipe_to_R(ilike::do_mfds_groups_start(recipe_from_R(model_R), recipe_from_R(parameters_R), n, seed));
}

// [[Rcpp::export]]
Rcpp::List do_mfds_groups_theta(const std::vector<std::string> &names, const arma::mat &phi, size_t seed)
{
  return recipe_to_R(ilike::do_mfds_groups_theta(names, phi, seed));
}

// ---- helpers

// (P7) load_smc_output's ParetoK column, and the tests
// [[Rcpp::export]]
double do_pareto_k_hat(const arma::colvec &log_weights)
{
  return ilike::pareto_k_hat(log_weights);
}

// (P7 stage 3) for the tests: the smoothed log weights
// [[Rcpp::export]]
arma::colvec do_pareto_smooth_log_weights(arma::colvec log_weights)
{
  ilike::pareto_smooth_log_weights(log_weights);
  return log_weights;
}

// (P7 stage 2) for the tests: the weighted fit the target role of khat(c) uses
// [[Rcpp::export]]
double do_weighted_pareto_k_hat(const arma::colvec &log_values, const arma::colvec &log_particle_weights)
{
  return ilike::weighted_pareto_k_hat(log_values, log_particle_weights);
}

// (WH stage 3, dev/algorithms/state-space.md Q13) the spectral density of a
// sampled linear SDE for R's sde_spectrum() (the same code as the Whittle
// likelihood's, ilike_spectral.h)
// [[Rcpp::export]]
arma::colvec sampled_sde_spectrum_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                      const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum(omega, A, Sigma, H, R, h);
}

// [[Rcpp::export]]
arma::cx_cube sampled_sde_spectrum_matrix_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                              const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum_matrix(omega, A, Sigma, H, R, h);
}

// ---- checks for the tests

// [[Rcpp::export]]
Rcpp::List covariance_tools_check(const arma::mat &points, const arma::colvec &weights, int block_size)
{
  return recipe_to_R(ilike::covariance_tools_check(points, weights, block_size));
}

// [[Rcpp::export]]
Rcpp::List path_tree_check(const arma::mat &nodes, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                           const arma::mat &queries)
{
  return recipe_to_R(ilike::path_tree_check(nodes, root, V, neighbours, queries));
}

// [[Rcpp::export]]
Rcpp::List sample_store_check()
{
  return recipe_to_R(ilike::sample_store_check());
}

// [[Rcpp::export]]
Rcpp::List do_plate_functions(const Rcpp::List &model_R, const Rcpp::List &model_parameters_R, int factor_in)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue model_parameters = value_from_R(model_parameters_R);
  return recipe_to_R(ilike::do_plate_functions(model, model_parameters, factor_in));
}

// [[Rcpp::export]]
double do_discrepancy(const arma::mat &x, const arma::mat &y, const std::string &kind, double p, const std::string &method,
                      const std::vector<int> &lags, double curve, double bandwidth)
{
  return ilike::do_discrepancy(x, y, kind, p, method, lags, curve, bandwidth);
}

// [[Rcpp::export]]
Rcpp::List shared_point_weights_check(const Rcpp::List &points_per_particle,
                                const arma::colvec &normalised_log_weights)
{
  arma::mat points;
  arma::colvec log_weights;
  ilike::shared_point_weights_check(
      points_per_particle.size(), [&](size_t i) { return Rcpp::as<arma::mat>(points_per_particle[i]); },
      normalised_log_weights, points, log_weights);
  return Rcpp::List::create(Rcpp::Named("points") = points, Rcpp::Named("log_weights") = log_weights);
}

// [[Rcpp::export]]
Rcpp::List copy_audit(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                const Rcpp::List &algorithm_parameter_list_R,
                const Rcpp::List &mcmc_termination_method_R,
                const Rcpp::List &mcmc_weights_method_R, size_t seed_value)
{
  const RecipeValue model = value_from_R(model_R);
  const RecipeValue parameters = value_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = value_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = value_from_R(mcmc_weights_method_R);
  return recipe_to_R(ilike::copy_audit(model, parameters, algorithm_parameters, mcmc_termination_method,
                                       mcmc_weights_method, seed_value));
}

// [[Rcpp::export]]
Rcpp::List do_path_estimate_check(const Rcpp::List &model_R, const std::string &variable, const Rcpp::List &parameters_in,
                                  const arma::mat &points, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                                  size_t reps, bool fresh, size_t seed)
{
  return recipe_to_R(ilike::do_path_estimate_check(value_from_R(model_R), variable, values_of(parameters_in), points,
                                                   root, V, neighbours, reps, fresh, seed));
}

// (not exported to users: ilike:::do_selected_variances, ilike:::ilike_transport_plan)
// [[Rcpp::export]]
arma::colvec do_selected_variances(const arma::mat &P, const arma::mat &U, const arma::mat &A)
{
  return ilike::do_selected_variances(P, U, A);
}

// [[Rcpp::export]]
arma::mat ilike_transport_plan(const arma::colvec &mu, const arma::colvec &nu, const arma::mat &D)
{
  return ilike::transport_plan(mu, nu, D);
}
