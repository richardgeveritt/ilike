// Runs the checks stored as data (tests/testthat/checks, whose README.md describes their form)
// without R: each model file is parsed, its C++ written and compiled, loaded, and run.
//
//   run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ...
//
// One line for each run: ok, FAILED, or skipped and why, with the value it returned. Skipped are
// the checks whose model has functions in another language, those of old files, which R converts,
// and the runs of which a part is written in R.

#include "compiled_recipe.h"
#include "core_functions.h"
#include "finite_state_recursions.h"
#include "held_table.h"
#include "pareto_smoothing.h"
#include "results_quantities.h"
#include "entry_points.h"
#include "runs.h"
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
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
  // (an ensemble smoother's members: one row for each, and the times and then the variables side by side)
  arma::mat smoothed;
  front_end.smoothed_members = [&smoothed](const std::vector<size_t> &sizes, const std::vector<std::string> &) {
    smoothed.set_size(sizes[0], sizes[1] * sizes[2]);
    return smoothed.memptr();
  };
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
    const RecipeValue &part = prepared->front_end_part;
    auto asks = [&](const char *name) { return part.contains(name) && !part[name].is_null() && part[name].as_bool(); };
    // (the rest of these is done by the core: a budget's rounds, the chains of the second stage of
    // MFDS and its correction, and the other searches of Laplace are written in R)
    const bool all_here = part.is_null() || ((request.entry == "unbiased_MCMC") && part["budget"].is_null()) ||
                          ((request.entry == "MFDS") && !asks("hierarchical") && !asks("correct")) ||
                          ((request.entry == "Laplace") && (part["optimisers"].as_double() == 1.0));
    if (!all_here)
      throw Skip{"a part of this method is written in R"};
    models.tell(prepared->prepared);
    RecipeValue found = prepared->run();
    if (!smoothed.is_empty())
      found.push_back(std::move(smoothed), "smoothed");
    return found;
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
  auto count = [&](const char *name) { return run.get<size_t>(name); };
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
  if (function == "evaluate_data")
  {
    const Data data = do_get_data(recipe);
    RecipeValue output = RecipeValue::list();
    for (const std::string &name : data.get_vector_variables())
      output.push_back(data[name], name);
    return output;
  }
  if (function == "evaluate_gradients_at_points")
    return do_evaluate_gradients_at_points(recipe, constants, [&at]() { return at; }, child(run, "points").as_matrix(), text_of(run, "variable"), factors, 0, size_t(seed));
  if (function == "evaluate_predictive_score")
  {
    std::vector<Parameters> points;
    for (const auto &item : run.get_child("parameters_list"))
      points.push_back(parameters_of(value_of(item.second)));
    const Data test = parameters_of(child(run, "data"));
    return do_predictive_score(recipe, constants, points.size(), [&](size_t i) { return points[i]; }, child(run, "log_weights").as_colvec(), factors.at(0), count("draws"),
                               [&]() { return test; }, size_t(seed));
  }
  if (function == "evaluate_forward_backward")
  {
    RecipeValue output = RecipeValue::list();
    do_forward_backward(recipe, constants, Parameters(), 1, [&](size_t) { return at; }, 0, false, 1, [&](size_t, const FiniteStateSmoothing &found) {
      output.push_back(found.log_likelihood, "log_likelihood");
      output.push_back(found.filtering, "filtering");
      output.push_back(found.smoothing, "smoothing");
      output.push_back(std::vector<double>(found.viterbi.begin(), found.viterbi.end()), "viterbi");
    });
    return output;
  }
  if (function == "evaluate_simulate_forecast")
  {
    // (the one factor whose forecasts are drawn a row at a time)
    int factor = 0;
    for (size_t i = 0; i < recipe["factor"].size(); ++i)
      if (recipe["factor"][i].is_list() && recipe["factor"][i].contains("forecast_simulate"))
        factor = int(i + 1);
    arma::mat output;
    do_simulate_forecast(recipe, factor, 1, [&](size_t) { return at; }, int(count("time")), int(count("draws")), size_t(seed), [&](size_t, const arma::mat &draws) { output = draws; });
    return output;
  }
  if (function == "evaluate_simulate_unnormalised")
    return do_simulate_unnormalised(recipe, text_of(run, "variable"), [&at]() { return at; }, count("draws"), "exact", 100, size_t(seed));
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

static RecipeValue help(const Json &run)
{
  const std::string function = text_of(run, "function");
  arma::colvec log_weights = value_of(run.get_child("arguments").get_child("log_weights")).as_colvec();
  if (function == "helper_pareto_k_hat")
    return pareto_k_hat(log_weights);
  if (function == "helper_pareto_smooth_log_weights")
  {
    pareto_smooth_log_weights(log_weights);
    return log_weights;
  }
  throw Skip{function + " is not known to this runner"};
}

static std::vector<std::string> texts_of(const Json &json)
{
  std::vector<std::string> output;
  for (const auto &item : json)
    output.push_back(item.second.data());
  return output;
}

// the part of a returned list that name picks: a name, or a path of them
static RecipeValue part_of(RecipeValue value, const Json &name)
{
  for (const std::string &key : name.empty() ? std::vector<std::string>{name.data()} : texts_of(name))
  {
    if (!value.is_list() || !value.contains(key))
      ilike::stop("the value has no part " + key);
    const RecipeValue part = value[key];
    value = part;
  }
  return value;
}

static TablePlace place_of(const std::string &folder, const Json &expected)
{
  return {folder, text_of(expected, "table"), expected.get<int>("nesting_level", 0), expected.get<int>("factor", 1)};
}

// What is wrong with the results, by the expectations of the run ("": nothing). found: all that was
// returned, and its value, if it is a number with details beside it.
static std::string compare(const RecipeValue &found, const RecipeValue &value, const std::string &folder, const Json &expectations)
{
  std::string wrong;
  for (const auto &item : expectations)
  {
    const Json &expected = item.second;
    const std::string quantity = text_of(expected, "quantity");
    const bool named = expected.find("name") != expected.not_found();
    if (quantity == "table")
    {
      const TableShape shape = shape_of_table(place_of(folder, expected));
      if (shape.columns != texts_of(expected.get_child("columns")))
        wrong += " the table " + text_of(expected, "table") + " has other columns;";
      if (shape.rows != expected.get<size_t>("rows", shape.rows) || (shape.rows == 0))
        wrong += " the table " + text_of(expected, "table") + " has " + std::to_string(shape.rows) + " rows;";
      const RecipeValue attributes = child(expected, "attributes"), known = describe_results(folder);
      for (size_t i = 0; i < attributes.size(); ++i)
        if (!known.contains(attributes.name_of(i)) || (known[attributes.name_of(i)].as_double() != attributes[i].as_double()))
          wrong += " " + attributes.name_of(i) + " is not " + digits(attributes[i].as_matrix()) + ";";
      continue;
    }
    RecipeValue got;
    if (quantity == "log_evidence")
      got = value;
    else if (quantity == "value")
      got = named ? part_of(found, expected.get_child("name")) : value;
    else if (quantity == "entry")
      got = entry_of_table(place_of(folder, expected), text_of(expected, "column"), child(expected, "where"));
    else if ((quantity == "mean") || (quantity == "variance"))
    {
      const int element = expected.get<int>("element");
      Moments moments;
      if (expected.find("variable") != expected.not_found())
        moments = moments_in_table(place_of(folder, expected), text_of(expected, "variable"), element);
      else // (of a returned matrix, over its rows)
      {
        const arma::colvec column = (named ? part_of(found, expected.get_child("name")) : value).as_matrix().col(size_t(element - 1));
        moments = moments_of(std::vector<double>(column.begin(), column.end()));
      }
      got = (quantity == "mean") ? moments.mean : moments.variance;
    }
    else
      throw Skip{"the quantity " + quantity + " is not known to this runner"};
    const RecipeValue wanted = value_of(expected.get_child("value"));
    if (wanted.is_string())
    {
      if (!got.is_string() || (got.as_strings() != wanted.as_strings()))
        wrong += " " + quantity + " should be " + wanted.as_string() + ";";
      continue;
    }
    const arma::mat right = wanted.as_matrix(), have = got.as_matrix();
    if ((have.n_elem != right.n_elem) || (wanted.is_matrix() && (have.n_rows != right.n_rows)) ||
        !(arma::abs(arma::vectorise(have) - arma::vectorise(right)).max() <= expected.get<double>("tolerance")))
      wrong += " " + quantity + " " + text_of(expected, "variable") + text_of(expected, "column") + " is " + digits(have) + " and should be " + digits(right) + " to " +
               text_of(expected, "tolerance") + ";";
  }
  return wrong;
}

// What a run returned and stored, to compare with another run: but for the seconds that it took.
struct Stored
{
  RecipeValue value;
  std::shared_ptr<HeldTable> table;
};

static Stored stored_by(const RecipeValue &value, const std::string &folder)
{
  Stored output{value, nullptr};
  if (!std::filesystem::is_directory(folder))
    return output;
  output.table = std::make_shared<HeldTable>();
  read_named_table({folder}, *output.table);
  output.table->real.erase("Time"); // (of pairs of chains, Time counts steps, and is a whole number)
  return output;
}

static bool same(const std::vector<double> &a, const std::vector<double> &b)
{
  return (a.size() == b.size()) && std::equal(a.begin(), a.end(), b.begin(), [](double x, double y) { return (x == y) || (std::isnan(x) && std::isnan(y)); });
}

static bool same(const Stored &a, const Stored &b)
{
  if (a.value.is_numeric() != b.value.is_numeric() || (a.value.is_numeric() && !same(a.value.as_doubles(), b.value.as_doubles())))
    return false;
  if (!a.table || !b.table)
    return !a.table && !b.table;
  if ((a.table->names != b.table->names) || (a.table->integer != b.table->integer) || (a.table->text.size() != b.table->text.size()))
    return false;
  for (const auto &column : a.table->real)
    if ((b.table->real.count(column.first) == 0) || !same(column.second, b.table->real[column.first]))
      return false;
  for (const auto &column : a.table->text)
    if ((b.table->text.count(column.first) == 0) || (column.second.rows != b.table->text[column.first].rows))
      return false;
  return true;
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
    {
      for (const auto &need : check.get_child("needs"))
        why += (why.empty() ? "needs " : ", ") + need.second.data();
    }
    else if (check.find("file") != check.not_found())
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
    std::map<std::string, Stored> by_name; // (for identical_to and differs_from)
    int number = 0;
    for (const auto &item : check.get_child("runs"))
    {
      const Json &run = item.second;
      const std::string name = folder.filename().string() + " " + std::to_string(++number) + " " + text_of(run, "function");
      const std::string refusal = text_of(run, "error");
      std::filesystem::remove_all(results / (folder.filename().string() + "_" + std::to_string(number)));
      std::filesystem::create_directories(results);
      std::string outcome = "ok", said;
      const size_t noted = notes.str().size();
      try
      {
        if (!why.empty() && (refusal.empty() || (why.find(refusal) == std::string::npos)))
          throw Skip{why};
        if (why.empty())
        {
          std::vector<Told> told;
          const std::string function = text_of(run, "function");
          const std::string stored = (results / (folder.filename().string() + "_" + std::to_string(number))).string();
          const RecipeValue found = (function.compare(0, 9, "evaluate_") == 0) ? evaluate(file, run, models)
                                    : (function.compare(0, 7, "helper_") == 0) ? help(run) : run_entry(file, run, models, stored, told);
          const RecipeValue result = (found.is_list() && found.contains("value")) ? found["value"] : found;
          std::string wrong;
          if (!refusal.empty())
            wrong = " should be refused: " + refusal;
          else
          {
            for (const Json *expectations : {static_cast<const Json *>(&check), &run})
              if (expectations->find("expect") != expectations->not_found())
                wrong += compare(found, result, stored, expectations->get_child("expect"));
            std::string said_by_it = notes.str().substr(noted);
            for (const Told &one : told)
              said_by_it += "\n" + one.text;
            for (const char *kind : {"message", "warning"})
              if (said_by_it.find(text_of(run, kind)) == std::string::npos)
                wrong += std::string(" no ") + kind + " says: " + text_of(run, kind) + ";";
            const std::string name = text_of(run, "name"), like = text_of(run, "identical_to"), unlike = text_of(run, "differs_from");
            if (!name.empty() || !like.empty() || !unlike.empty())
            {
              const Stored here = stored_by(result, stored);
              if (!like.empty() && !same(here, by_name.at(like)))
                wrong += " its results are not those of " + like + ";";
              if (!unlike.empty() && same(here, by_name.at(unlike)))
                wrong += " its results are those of " + unlike + ";";
              if (!name.empty())
                by_name[name] = here;
            }
          }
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
      std::cout << outcome << " | " << name << " | " << said << std::endl;
    }
  }
  std::clog.rdbuf(clog_buffer);
  std::cout << ok << " ok, " << failures << " failed, " << skipped << " skipped" << std::endl;
  return ((failures == 0) && (ok > 0)) ? 0 : 1;
}
