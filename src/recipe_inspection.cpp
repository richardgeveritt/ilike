// What a recipe holds, for the description of a run (write_algorithm() in R).

#include "core_functions.h"
#include "hooks.h"
#include "ilike_language.h"
#include "model_source.h"
#include "recipe_internal.h"
#include <algorithm>
#include <sstream>

// The numbers returned by a compiled function of a recipe (a factor index, the
// weights of a sweep).
std::vector<double> ilike::recipe_function_numbers(const RecipeValue &compiled)
{
  return compiled.function_pointer<NumericVectorPtr>()();
}

// The values of an SMC sequence (one only), its first included, with those
// that steps = n adds.
std::vector<double> ilike::smc_schedule(const RecipeValue &sequences, const RecipeValue &constants)
{
  const RecipeValue info = get_smc_sequencer_info(RecipeValue::list(), constants, sequences);
  if (info[2].size() != 1)
    ilike::stop("smc_schedule: one sequence is needed.");
  return info[2][0].as_doubles();
}

// The time index of a state-space model: its first and last values (the last
// from the data's size, where the file gives it so), the times, and the
// number of transitions between two of them.
RecipeValue ilike::ssm_time_index(const RecipeValue &model, const RecipeValue &constants)
{
  const bool has_data = model.contains("data");
  const Data data = has_data ? get_data(model) : Data();
  const RecipeValue info = get_ssm_info(model, constants, has_data ? &data : NULL);
  RecipeValue result = RecipeValue::list();
  result.push_back(info[0].as_string(), "index");
  result.push_back(info[1].as_double(), "first");
  result.push_back(info[2].as_double(), "last");
  result.push_back(info[3].as_string(), "time");
  result.push_back(info[4].as_double(), "initial_time");
  result.push_back(info[5].as_string(), "time_difference");
  result.push_back(info[6].as_double(), "time_step");
  result.push_back(info[7].as_double(), "predictions");
  return result;
}

// What a function that the lowering generated returns: a matrix that reads no
// parameters (a "..._numeric" argument of a Gaussian model, whose value was
// fixed when the file was compiled), or a string (the names of its data and
// state). takes_parameters: the matrix function's kind (the entry's type 2).
RecipeValue ilike::generated_function_value(const RecipeValue &compiled, bool string, bool takes_parameters)
{
  if (string)
    return compiled.function_pointer<StringPtr>()();
  if (takes_parameters)
    return compiled.function_pointer<GetMatrixPtr>()(Parameters());
  return compiled.function_pointer<GetNoParamsMatrixPtr>()();
}

// The Gaussian prior that MFDS() uses and, if the lowering prepared it, the
// known noise, read as do_enkmfds() reads them: for each variable its mean and covariance, on
// the scale the ensemble moves on, and whether that is the logarithm; and the
// covariance of each data variable's noise.
RecipeValue ilike::mfds_moments(const RecipeValue &model, const RecipeValue &constants)
{
  RecipeValue mfds;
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
    get_gaussian_prior_moments(model, constants, point, covariances_of, log_variables);
  RecipeValue prior = RecipeValue::list();
  for (const std::string &name : point.get_vector_variables())
  {
    RecipeValue one = RecipeValue::list();
    one.push_back(arma::mat(point[name]), "mean");
    one.push_back(arma::mat(covariances_of[name]), "covariance");
    one.push_back(std::find(log_variables.begin(), log_variables.end(), name) != log_variables.end(), "log");
    prior.push_back(one, name);
  }
  RecipeValue noise = RecipeValue::list();
  if (has_mfds && mfds.contains("noise") && mfds.contains("data_variable"))
  {
    if (mfds.contains("log_transform"))
      point = mfds["log_transform"].function_pointer<TransformPtr>()(point);
    Data covariances = mfds["noise"].function_pointer<TransformPtr>()(point);
    std::stringstream data(mfds["data_variable"].function_pointer<StringPtr>()());
    std::string name;
    while (std::getline(data, name, ';'))
      noise.set(name, arma::mat(covariances[name]));
  }
  RecipeValue result = RecipeValue::list();
  result.push_back(prior, "prior");
  result.push_back(noise, "noise");
  return result;
}

// Parse and lower the files of a recipe in the ilike language (I3b): the
// recipe with placeholders for the user's functions, the algorithms, the
// constants' defaults and the C++ code to compile (R/ilike_language.R).
RecipeValue ilike::ilike_language_lower(const std::vector<std::string> &texts, const std::vector<std::string> &file_names,
                                        const RecipeValue &constant_values)
{
  RecipeValue trees = RecipeValue::list();
  for (size_t i = 0; i < texts.size(); ++i)
    trees.push_back(parse_ilike_language(texts[i], file_names[i]));
  RecipeValue lowered = lower_ilike_language(trees, constant_values);
  add_functions_used(lowered);
  return lowered;
}
