// Runs the checks stored as data (tests/testthat/checks, whose README.md describes their form)
// without R: each model file is parsed, its C++ written and compiled, loaded, and run.
//
//   run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ...
//
// One line for each run: ok, FAILED, or skipped and why, with the value it returned. What this
// runner knows: entry points and evaluations whose result is a number, a vector or a matrix. Tables
// of stored results are R's to read until their reader is in the core, and are skipped.

#include "compiled_recipe.h"
#include "core_functions.h"
#include "entry_points.h"
#include "runs.h"
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace ilike;
typedef boost::property_tree::ptree Json; // (numbers are text in it)

static std::string text_of(const Json &json, const std::string &name, const std::string &otherwise = "")
{
  const auto found = json.find(name);
  return (found == json.not_found()) ? otherwise : found->second.data();
}

static bool is_number(const std::string &text, double &value)
{
  char *end = NULL;
  value = std::strtod(text.c_str(), &end);
  return !text.empty() && (*end == '\0');
}

// a number, a list (a vector), a matrix ({"rows", "columns", "by_columns"}) or named values
static RecipeValue value_of(const Json &json)
{
  double number = 0.0;
  if (json.empty())
    return is_number(json.data(), number) ? RecipeValue(number) : RecipeValue(json.data());
  if (json.find("by_columns") != json.not_found())
  {
    const std::vector<double> values = value_of(json.get_child("by_columns")).as_doubles();
    return RecipeValue(arma::mat(values.data(), json.get<size_t>("rows"), json.get<size_t>("columns")));
  }
  if (json.begin()->first.empty())
  {
    std::vector<double> values;
    for (const auto &item : json)
      if (is_number(item.second.data(), number))
        values.push_back(number);
    if (values.size() == json.size())
      return RecipeValue(values);
  }
  RecipeValue list = RecipeValue::list();
  for (const auto &item : json)
    list.push_back(value_of(item.second), item.first);
  return list;
}

static RecipeValue child(const Json &json, const std::string &name)
{
  const auto found = json.find(name);
  // (an empty object, {}, is read as an empty text)
  return ((found == json.not_found()) || (found->second.empty() && found->second.data().empty())) ? RecipeValue::list() : value_of(found->second);
}

static Parameters parameters_of(const RecipeValue &values)
{
  Parameters parameters;
  for (size_t i = 0; i < values.size(); ++i)
    parameters[values.name_of(i)] = values[i].as_matrix();
  return parameters;
}

struct Skip
{
  std::string why;
};

struct ModelFile
{
  std::string name, text;
  RecipeValue recipe;
};

// its model compiled again, if a constant that was fixed is given another value
static void compile_again(ModelFile &file, const PreparedRecipe &prepared, CompiledModels &models)
{
  file.recipe = ilike::compile_again(file.recipe, prepared.given, prepared.compile_again, models.host());
  if (file.recipe.is_null())
    ilike::stop("the recipe cannot be compiled again");
}

static RecipeValue run_entry(ModelFile &file, const Json &run, CompiledModels &models, const std::filesystem::path &results, std::vector<Told> &told)
{
  RunRequest request;
  request.entry = text_of(run, "function");
  if (run.find("algorithm") != run.not_found())
    request.section = {text_of(run, "algorithm")};
  request.constants = child(run, "constants");
  request.options = RecipeValue::list();
  double seed = 0.0;
  if (is_number(text_of(run, "seed"), seed))
    request.options.push_back(seed, "seed");
  request.options.push_back(results.filename().string(), "results_name");
  request.options.push_back(results.parent_path().string(), "results_path");
  request.number_of_threads = 2;
  FrontEnd front_end;
  const RecipeValue starts = child(run, "initial_values");
  if ((starts.size() > 0) && (request.entry == "Laplace"))
    request.options.push_back(starts, "initial_values"); // (one start, where its search begins)
  else if (starts.size() > 0)
  {
    const RecipeValue chains = starts.name_of(0).empty() ? starts : RecipeValue::list({starts});
    front_end.starting_values = [chains](double) {
      return StartingValues{chains, [chains]() {
        std::vector<Parameters> points;
        for (size_t i = 0; i < chains.size(); ++i)
          points.push_back(parameters_of(chains[i]));
        return points; }}; };
  }
  for (int attempt = 0; ; ++attempt)
  {
    request.recipe = file.recipe;
    request.can_compile_again = (attempt == 0);
    const std::unique_ptr<PreparedRun> prepared = prepare_run(request, front_end, told);
    if (!prepared->prepared.compile_again.empty())
    {
      compile_again(file, prepared->prepared, models);
      continue;
    }
    if (!prepared->front_end_part.is_null())
      throw Skip{"a part of this method is the front end's"};
    models.tell(prepared->prepared);
    return prepared->run();
  }
}

static RecipeValue evaluate(ModelFile &file, const Json &run, CompiledModels &models)
{
  const std::string function = text_of(run, "function");
  const RecipeValue given = child(run, "constants");
  std::vector<std::string> section, told;
  if (run.find("algorithm") != run.not_found())
    section = {text_of(run, "algorithm")};
  PreparedRecipe prepared = prepare_recipe(file.recipe, section, given, PreparationOptions(), told);
  if (!prepared.compile_again.empty())
  {
    compile_again(file, prepared, models);
    prepared = prepare_recipe(file.recipe, section, given, PreparationOptions(), told);
  }
  models.tell(prepared);
  const Parameters at = parameters_of(child(run, "parameters"));
  const RecipeValue numbers = child(run, "factors");
  const std::vector<int> factors = numbers.is_numeric() ? numbers.as_ints() : std::vector<int>();
  double seed = 1.0;
  is_number(text_of(run, "seed", "1"), seed);
  const RecipeValue &recipe = prepared.recipe, &constants = prepared.constants;
  if (function == "evaluate_log")
  {
    double sign = 0.0;
    return do_evaluate_log(recipe, constants, Parameters(), at, factors, "", size_t(seed), sign);
  }
  if (function == "evaluate_gradient")
    return do_evaluate_gradient_log(recipe, constants, at, text_of(run, "variable"), factors, size_t(seed));
  if (function == "evaluate_hessian")
  {
    std::vector<std::string> variables;
    for (const auto &item : run.get_child("variables"))
      variables.push_back(item.second.data());
    return do_evaluate_hessian_log(recipe, constants, at, variables, factors, size_t(seed));
  }
  if (function == "evaluate_terms")
    return do_evaluate_terms(recipe, constants, [&at]() { return at; }, factors.at(0), size_t(seed));
  throw Skip{function + " is not known to this runner"};
}

// "0.5", or "2 x 3: 0.5 ..." with all digits
static std::string digits(const arma::mat &value)
{
  std::string text;
  if (value.n_elem != 1)
    text = std::to_string(value.n_rows) + " x " + std::to_string(value.n_cols) + ":";
  for (double x : value)
  {
    char number[40];
    std::snprintf(number, sizeof(number), "%.17g", x);
    text += (text.empty() ? "" : " ") + std::string(number);
  }
  return text;
}

// the expectations that this runner can look at; how many it could not
static std::string compare(const RecipeValue &result, const Json &run, int &left)
{
  std::string wrong;
  const auto expectations = run.find("expect");
  if (expectations == run.not_found())
    return wrong;
  for (const auto &item : expectations->second)
  {
    const Json &expected = item.second;
    const std::string quantity = text_of(expected, "quantity");
    const bool evidence = quantity == "log_evidence";
    if ((!evidence && (quantity != "value")) || (expected.find("name") != expected.not_found()))
    {
      ++left;
      continue;
    }
    const arma::mat wanted = value_of(expected.get_child("value")).as_matrix();
    const arma::mat found = result.as_matrix();
    const double tolerance = expected.get<double>("tolerance");
    if ((found.n_elem != wanted.n_elem) || !(arma::abs(arma::vectorise(found) - arma::vectorise(wanted)).max() <= tolerance))
      wrong += " " + quantity + " should be " + digits(wanted) + " to " + text_of(expected, "tolerance") + ";";
  }
  return wrong;
}

int main(int argc, char **argv)
{
  if (argc < 4)
  {
    std::cerr << "usage: run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ..." << std::endl;
    return 2;
  }
  const std::filesystem::path work = std::filesystem::absolute(argv[2]), results = work / "check_results";
  CompilerSettings settings = read_compiler_settings(argv[1]);
  settings.cache = (work / "compiled_models").string();
  settings.time_limit = 600.0;
  CompiledModels models(settings);
  std::ostringstream notes;
  std::streambuf *const clog_buffer = std::clog.rdbuf(notes.rdbuf()); // (what the engine notes)
  int failures = 0, ok = 0, skipped = 0;
  for (int i = 3; i < argc; ++i)
  {
    const std::filesystem::path folder(argv[i]);
    Json check;
    boost::property_tree::read_json((folder / "check.json").string(), check);
    ModelFile file;
    std::string why;
    if (check.find("needs") != check.not_found())
      why = "needs " + text_of(check, "needs");
    else if (check.find("file") == check.not_found())
      why = "has no model";
    else
    {
      const std::filesystem::path model = folder / text_of(check, "file");
      std::ifstream in(model);
      std::ostringstream text;
      text << in.rdbuf();
      file.name = model.string();
      file.text = text.str();
      if (file.text.find("// ilike-version:") != std::string::npos)
        why = "names an older or newer version, which R converts or refuses";
      else try
      {
        file.recipe = compile_recipe({file.text}, {file.name}, RecipeValue::list(), models.host());
      }
      catch (const std::exception &error)
      {
        why = std::string("not compiled: ") + error.what();
      }
    }
    int number = 0;
    for (const auto &item : check.get_child("runs"))
    {
      const Json &run = item.second;
      const std::string name = folder.filename().string() + " " + std::to_string(++number) + " " + text_of(run, "function");
      const std::string refusal = text_of(run, "error");
      std::filesystem::remove_all(results / (folder.filename().string() + "_" + std::to_string(number)));
      std::filesystem::create_directories(results);
      std::string outcome = "ok", said;
      int left = 0;
      try
      {
        if (!why.empty() && (refusal.empty() || (why.find(refusal) == std::string::npos)))
          throw Skip{why};
        if (why.empty())
        {
          std::vector<Told> told;
          const bool entry = text_of(run, "function").compare(0, 9, "evaluate_") != 0;
          RecipeValue result = entry ? run_entry(file, run, models, results / (folder.filename().string() + "_" + std::to_string(number)), told)
                                     : evaluate(file, run, models);
          if (result.is_list() && result.contains("value"))
            result = result["value"];
          const std::string wrong = refusal.empty() ? compare(result, run, left) : " should be refused: " + refusal;
          if (!wrong.empty())
            outcome = "FAILED";
          said = (result.is_numeric() ? digits(result.as_matrix()) : std::string("(no number)")) + (wrong.empty() ? "" : " |" + wrong);
        }
        else
          said = "refused";
      }
      catch (const Skip &skip)
      {
        outcome = "skipped";
        said = skip.why;
      }
      catch (const std::exception &error)
      {
        const bool wanted = !refusal.empty() && (std::string(error.what()).find(refusal) != std::string::npos);
        outcome = wanted ? "ok" : "FAILED";
        said = wanted ? "refused" : std::string("stopped: ") + error.what();
      }
      (outcome == "ok" ? ok : (outcome == "skipped" ? skipped : failures)) += 1;
      std::cout << outcome << " | " << name << " | " << said << (left > 0 ? " | " + std::to_string(left) + " expectations not looked at" : "") << std::endl;
    }
  }
  std::clog.rdbuf(clog_buffer);
  std::cout << ok << " ok, " << failures << " failed, " << skipped << " skipped" << std::endl;
  return ((failures == 0) && (ok > 0)) ? 0 : 1;
}
