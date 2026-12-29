// The R binding's side of the recipe (dev/plan.md 3.14, I1): the R lists made
// by compile() and passed to the do_* functions are converted here, once per
// run, into RecipeValue trees, which are all the core reads.

#include "linear_algebra.h"
#include "hooks.h"
#include <climits>
#include "recipe_value.h"
#include "recipe_from_r.h"
#include "builtin_registry.h"
#include "ilike_language.h"
#include "recipe_internal.h"
#include "gaussian_mcmc_adaptor.h"
#include "ilike_header.h"


namespace ilike
{

static RecipeValue convert(SEXP x, const std::string &name)
{
  switch (TYPEOF(x))
  {
    case NILSXP:
      return RecipeValue();
    case VECSXP:
    {
      RecipeValue output = RecipeValue::list();
      SEXP names = Rf_getAttrib(x, R_NamesSymbol);
      R_xlen_t n = Rf_xlength(x);
      for (R_xlen_t i = 0; i < n; ++i)
      {
        std::string key = "";
        if (!Rf_isNull(names))
        {
          SEXP k = STRING_ELT(names, i);
          if (k != NA_STRING)
            key = CHAR(k);
        }
        output.push_back(convert(VECTOR_ELT(x, i), key), key);
      }
      return output;
    }
    case REALSXP:
    {
      if (Rf_isMatrix(x))
        return RecipeValue(Rcpp::as<arma::mat>(x));
      R_xlen_t n = Rf_xlength(x);
      std::vector<double> values(REAL(x), REAL(x) + n);
      return RecipeValue(values);
    }
    case INTSXP:
    {
      if (Rf_isMatrix(x))
        return RecipeValue(Rcpp::as<arma::mat>(x));
      if (Rf_isFactor(x))
        return RecipeValue::other("factor");
      R_xlen_t n = Rf_xlength(x);
      return RecipeValue::integers(std::vector<int>(INTEGER(x), INTEGER(x) + n));
    }
    case LGLSXP:
    {
      R_xlen_t n = Rf_xlength(x);
      return RecipeValue::logicals(std::vector<int>(LOGICAL(x), LOGICAL(x) + n));
    }
    case STRSXP:
    {
      R_xlen_t n = Rf_xlength(x);
      std::vector<std::string> values;
      values.reserve(n);
      for (R_xlen_t i = 0; i < n; ++i)
      {
        SEXP s = STRING_ELT(x, i);
        values.push_back(s == NA_STRING ? std::string("NA") : std::string(CHAR(s)));
      }
      return RecipeValue(values);
    }
    case EXTPTRSXP:
    {
      // a function compiled from the recipe: XPtr<FunctionPointer> holds the
      // address of the C++ function pointer
      FunctionReference reference;
      reference.language = "cpp";
      reference.name = name;
      reference.pointer = R_ExternalPtrAddr(x);
      return RecipeValue(reference);
    }
    case CLOSXP:
      return RecipeValue::other("R function");
    case ENVSXP:
      return RecipeValue::other("R environment");
    default:
      return RecipeValue::other("R object of type " + std::string(Rf_type2char(TYPEOF(x))));
  }
}

RecipeValue recipe_from_R(SEXP x)
{
  RecipeValue recipe = convert(x, "");
  // (a recipe prepared for a run says which entries its algorithm section
  // set: the names looked up in it are noted, for check_section_keys)
  if (recipe.is_list() && recipe.contains("ilike_section_keys"))
  {
    recipe.track_lookups();
    // (and in each method entry: {smc_sequence: ...}, {mcmc_termination: ...}, ...)
    if (recipe.contains("method") && recipe["method"].is_list())
      for (size_t i = 0; i < recipe["method"].size(); ++i)
      {
        RecipeValue entry = recipe["method"][i];
        entry.track_lookups();
      }
  }
  return recipe;
}

SEXP recipe_to_R(const RecipeValue &x)
{
  switch (x.kind())
  {
    case RecipeValue::Kind::Null:
      return R_NilValue;
    case RecipeValue::Kind::Logical:
    {
      std::vector<int> values = x.as_ints();
      Rcpp::LogicalVector output(values.size());
      for (size_t i = 0; i < values.size(); ++i)
        output[i] = values[i];
      return output;
    }
    case RecipeValue::Kind::Integer:
      return Rcpp::wrap(x.as_ints());
    case RecipeValue::Kind::Real:
      return Rcpp::wrap(x.as_doubles());
    case RecipeValue::Kind::String:
      return Rcpp::wrap(x.as_strings());
    case RecipeValue::Kind::Matrix:
      return Rcpp::wrap(x.as_matrix());
    case RecipeValue::Kind::List:
    {
      Rcpp::List output(x.size());
      std::vector<std::string> keys = x.names();
      bool named = false;
      for (size_t i = 0; i < x.size(); ++i)
      {
        output[i] = recipe_to_R(x[i]);
        if ((i < keys.size()) && !keys[i].empty())
          named = true;
      }
      if (named)
        output.attr("names") = Rcpp::wrap(keys);
      return output;
    }
    case RecipeValue::Kind::Function:
      return Rcpp::wrap(x.as_function().language + "::" + x.as_function().name);
    case RecipeValue::Kind::Other:
      return R_NilValue;
  }
  return R_NilValue;
}

}

// [[Rcpp::export]]
std::string recipe_json(SEXP recipe)
{
  return ilike::recipe_from_R(recipe).to_json();
}

// The registry of built-ins (dev/plan.md 3.14, I2), for builtin_table().
// [[Rcpp::export]]
SEXP builtin_registry_table()
{
  return ilike::recipe_to_R(ilike::builtin_table());
}

// For write_algorithm(): a call to a built-in with its arguments bound, and
// the numbers returned by a compiled function of a recipe (a factor index,
// the weights of a sweep).
// [[Rcpp::export]]
SEXP bound_builtin_call(SEXP node, const std::string &role, SEXP constants, const std::string &proposal_type, bool barker)
{
  return ilike::recipe_to_R(ilike::bound_builtin(ilike::recipe_from_R(node), role, ilike::recipe_from_R(constants),
                                                 proposal_type, barker));
}

// [[Rcpp::export]]
Rcpp::NumericVector recipe_function_numbers(SEXP compiled)
{
  return ilike::recipe_from_R(compiled).function_pointer<ilike::NumericVectorPtr>()();
}

// The values of an SMC sequence (one only), its first included, with those
// that steps = n adds.
// [[Rcpp::export]]
Rcpp::NumericVector smc_schedule(SEXP sequences, SEXP constants)
{
  const ilike::RecipeValue info = get_smc_sequencer_info(ilike::RecipeValue::list(), ilike::recipe_from_R(constants),
                                                               ilike::recipe_from_R(sequences));
  if (info[2].size() != 1)
    ilike::stop("smc_schedule: one sequence is needed.");
  return Rcpp::wrap(std::vector<double>(info[2][0]));
}

// The time index of a state-space model: its first and last values (the last
// from the data's size, where the file gives it so), the times, and the
// number of transitions between two of them.
// [[Rcpp::export]]
Rcpp::List ssm_time_index(SEXP recipe, SEXP constants)
{
  const ilike::RecipeValue model = ilike::recipe_from_R(recipe);
  const bool has_data = model.contains("data");
  const Data data = has_data ? get_data(model) : Data();
  const ilike::RecipeValue info = get_ssm_info(model, ilike::recipe_from_R(constants), has_data ? &data : NULL);
  return Rcpp::List::create(Rcpp::Named("index") = info[0].as_string(), Rcpp::Named("first") = info[1].as_double(), Rcpp::Named("last") = info[2].as_double(),
                      Rcpp::Named("time") = info[3].as_string(), Rcpp::Named("initial_time") = info[4].as_double(),
                      Rcpp::Named("time_difference") = info[5].as_string(), Rcpp::Named("time_step") = info[6].as_double(),
                      Rcpp::Named("predictions") = info[7].as_double());
}

// What a function that the lowering generated returns, for write_algorithm():
// a matrix that reads no parameters (a "..._numeric" argument of a Gaussian
// model, whose value was fixed when the file was compiled), or a string (the
// names of its data and state). takes_parameters: the matrix function's kind
// (the entry's type 2).
// [[Rcpp::export]]
SEXP generated_function_value(SEXP f, bool string, bool takes_parameters)
{
  const ilike::RecipeValue reference = ilike::recipe_from_R(f);
  if (string)
    return Rcpp::wrap(reference.function_pointer<StringPtr>()());
  if (takes_parameters)
    return Rcpp::wrap(reference.function_pointer<GetMatrixPtr>()(Parameters()));
  return Rcpp::wrap(reference.function_pointer<GetNoParamsMatrixPtr>()());
}

// The Gaussian prior that MFDS() uses and, if the lowering prepared it, the
// known noise, read as do_enkmfds() reads them: for each variable its mean and covariance, on
// the scale the ensemble moves on, and whether that is the logarithm; and the
// covariance of each data variable's noise.
// [[Rcpp::export]]
Rcpp::List mfds_moments(SEXP recipe, SEXP constants)
{
  const ilike::RecipeValue model = ilike::recipe_from_R(recipe);
  ilike::RecipeValue mfds;
  const bool has_mfds = model.contains("mfds");
  if (has_mfds)
    mfds = model["mfds"];
  Parameters point, covariances_of;
  std::vector<std::string> log_variables;
  if (has_mfds && mfds.contains("prior"))
  {
    Data moments = mfds["prior"].function_pointer<DataPtr>()();
    const std::vector<std::string> names = moments.get_vector_variables();
    for (const std::string &name : names)
    {
      if (name.find(':') != std::string::npos)
        continue;
      point[name] = moments[name];
      covariances_of[name] = moments[name + ":cov"];
      if (std::find(names.begin(), names.end(), name + ":log") != names.end())
        log_variables.push_back(name);
    }
  }
  else
    get_gaussian_prior_moments(model, ilike::recipe_from_R(constants), point, covariances_of, log_variables);
  Rcpp::List prior;
  for (const std::string &name : point.get_vector_variables())
    prior[name] = Rcpp::List::create(Rcpp::Named("mean") = Rcpp::wrap(arma::mat(point[name])), Rcpp::Named("covariance") = Rcpp::wrap(arma::mat(covariances_of[name])),
                               Rcpp::Named("log") = (std::find(log_variables.begin(), log_variables.end(), name) != log_variables.end()));
  Rcpp::List noise;
  if (has_mfds && mfds.contains("noise") && mfds.contains("data_variable"))
  {
    if (mfds.contains("log_transform"))
      point = mfds["log_transform"].function_pointer<TransformPtr>()(point);
    Data covariances = mfds["noise"].function_pointer<TransformPtr>()(point);
    std::stringstream data(mfds["data_variable"].function_pointer<StringPtr>()());
    std::string name;
    while (std::getline(data, name, ';'))
      noise[name] = Rcpp::wrap(arma::mat(covariances[name]));
  }
  return Rcpp::List::create(Rcpp::Named("prior") = prior, Rcpp::Named("noise") = noise);
}

// The target acceptance rate of a mirror proposal in d dimensions, unless given.
// [[Rcpp::export]]
double mirror_default_target(int d)
{
  return ilike::mirror_default_target_acceptance(size_t(d));
}

// The syntax tree of a file in the ilike language (dev/ilike-language.md,
// I3a), for inspection and tests: as an R list, or as JSON.
// [[Rcpp::export]]
SEXP ilike_language_syntax_tree(const std::string &text, const std::string &file_name, bool json)
{
  ilike::RecipeValue tree = ilike::parse_ilike_language(text, file_name);
  if (json)
    return Rcpp::wrap(tree.to_json());
  return ilike::recipe_to_R(tree);
}

// [[Rcpp::export]]
bool is_ilike_language_text(const std::string &text)
{
  return ilike::is_ilike_language(text);
}

// Parse and lower the files of a recipe in the ilike language (I3b): the
// recipe with placeholders for the user's functions, the algorithms, the
// constants' defaults and the C++ code to compile (R/ilike_language.R).
// [[Rcpp::export]]
SEXP ilike_language_lower(const std::vector<std::string> &texts, const std::vector<std::string> &file_names,
                          SEXP constant_values = R_NilValue)
{
  ilike::RecipeValue trees = ilike::RecipeValue::list();
  for (size_t i = 0; i < texts.size(); ++i)
    trees.push_back(ilike::parse_ilike_language(texts[i], file_names[i]));
  ilike::RecipeValue values = Rf_isNull(constant_values) ? ilike::RecipeValue() : ilike::recipe_from_R(constant_values);
  return ilike::recipe_to_R(ilike::lower_ilike_language(trees, values));
}

// [[Rcpp::export]]
std::string ilike_find_cpp_function_signature(const std::string &code, const std::string &name)
{
  return ilike::find_cpp_function_signature(code, name);
}
