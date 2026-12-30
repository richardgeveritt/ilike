// The R binding's side of the recipe (dev/plan.md 3.14, I1): the R lists made
// by compile() and passed to the do_* functions are converted here, once per
// run, into RecipeValue trees, which are all the core reads.

#include "recipe_from_r.h"
#include "recipe_internal.h"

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

RecipeValue value_from_R(SEXP x)
{
  return convert(x, "");
}

RecipeValue recipe_from_R(SEXP x)
{
  RecipeValue recipe = convert(x, "");
  // (a recipe prepared for a run says which entries its algorithm section
  // set: the names looked up in it are noted, for check_section_keys)
  if (recipe.is_list() && recipe.contains("ilike_section_keys"))
  {
    // (and the entries that the package's R code read itself, which it has
    // noted by now: R code runs before the engine is called, not during it)
    Rcpp::Environment package = Rcpp::Environment::namespace_env("ilike");
    Rcpp::Function read = package["section_entries_read_in_r"];
    recipe.set("ilike_read_by_front_end", RecipeValue(Rcpp::as<std::vector<std::string>>(read())));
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
      const std::vector<int> &values = x.ints();
      Rcpp::LogicalVector output(values.size());
      for (size_t i = 0; i < values.size(); ++i)
        output[i] = values[i];
      return output;
    }
    case RecipeValue::Kind::Integer:
      return Rcpp::wrap(x.ints());
    case RecipeValue::Kind::Real:
      return Rcpp::wrap(x.reals());
    case RecipeValue::Kind::String:
      return Rcpp::wrap(x.as_strings());
    case RecipeValue::Kind::Matrix:
      return Rcpp::wrap(x.matrix());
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

Rcpp::DataFrame table_to_R(const RecipeValue &columns)
{
  const Rcpp::List list = recipe_to_R(columns); // (held, so that R does not free it meanwhile)
  return Rcpp::DataFrame(list);
}

Rcpp::NumericVector result_to_R(const RecipeValue &result, const std::set<std::string> &tables,
                                const std::map<std::string, Rcpp::RObject> &made)
{
  Rcpp::NumericVector output = Rcpp::wrap(result["value"].reals());
  const std::vector<std::string> names = result.names();
  for (size_t i = 0; i < names.size(); ++i)
    if (names[i] != "value")
    {
      // (held before the attribute's name is made, which may make R free what nothing holds)
      const auto given = made.find(names[i]);
      const Rcpp::RObject entry = (given != made.end()) ? SEXP(given->second)
                                : tables.count(names[i]) ? SEXP(table_to_R(result[i])) : recipe_to_R(result[i]);
      output.attr(names[i]) = entry;
    }
  return output;
}

std::vector<Parameters> make_initial_points(const Rcpp::List &initial_values) {
  std::vector<Parameters> output;
  output.reserve(initial_values.size());

  for (size_t i = 0; i < initial_values.size(); ++i) {
    Parameters current_parameters;
    if (Rf_isNewList(initial_values[i])) {
      Rcpp::List list_params = initial_values[i];
      if (list_params.size() > 0) {
        Rcpp::CharacterVector names = list_params.names();

        for (size_t i = 0; i < names.size(); ++i) {
          // (a matrix first: the vector test is also true for a matrix,
          // which then lost its shape)
          if (Rf_isMatrix(list_params[Rcpp::as<std::string>(names[i])])) {
            arma::mat param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else if (isDoubleInList(recipe_from_R(list_params), Rcpp::as<std::string>(names[i]))) {
            double param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else if (isNumericVectorInList(recipe_from_R(list_params),
                                           Rcpp::as<std::string>(names[i]))) {
            Rcpp::NumericVector param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] =
                Rcpp::as<arma::colvec>(param);
          } else if (isNumericMatrixInList(recipe_from_R(list_params),
                                           Rcpp::as<std::string>(names[i]))) {
            arma::mat param = list_params[Rcpp::as<std::string>(names[i])];
            current_parameters[Rcpp::as<std::string>(names[i])] = param;
          } else {
            ilike::stop("Initial value must be a float/double, vector or matrix.");
          }
        }
      } else {
        ilike::stop("List of initial values has empty entries.");
      }

      output.push_back(current_parameters);
    } else {
      ilike::stop("List of initial values must be a list (over chains) of "
                 "lists, each of which contain the initial parameters.");
    }
  }

  return output;
}

}
