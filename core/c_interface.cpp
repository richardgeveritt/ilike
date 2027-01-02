// The C interface (ilike_c.h) over the C++ functions of the core. Nothing is worked out
// here: arguments are checked and turned into C++ values, and errors into statuses.

#include "ilike_c.h"

#include "chunk_parallel.h"
#include "compiled_recipe.h"
#include "core_functions.h"
#include "distributions.h"
#include "entry_points.h"
#include "file_version.h"
#include "finite_state_recursions.h"
#include "hooks.h"
#include "ilike_language.h"
#include "pareto_smoothing.h"
#include "recipe_value.h"
#include "results_quantities.h"
#include "results_reader.h"
#include "results_record.h"
#include "run_preparation.h"
#include "runs.h"
#include "smc_mcmc_move.h" // (AdaptationRecord)
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <deque>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

using ilike::RecipeValue;
typedef RecipeValue::Kind Kind;

namespace
{

// ---- errors

thread_local std::string last_error;

// (not a std::exception, so that nothing that recovers from an error swallows it: hooks.h)
struct Interrupted
{
};

ilike_status fail(ilike_status status, const char *message)
{
  try
  {
    last_error = message;
  }
  catch (...)
  {
    last_error.clear();
  }
  return status;
}

// action(), with what it throws made a status
template <class Action>
ilike_status caught(const Action &action)
{
  try
  {
    action();
    return ILIKE_OK;
  }
  catch (const Interrupted &)
  {
    return fail(ILIKE_INTERRUPTED, "Interrupted.");
  }
  catch (const std::exception &error)
  {
    return fail(ILIKE_ERROR, error.what());
  }
  catch (...)
  {
    return fail(ILIKE_ERROR, "An error of an unknown kind.");
  }
}

void need(const void *argument, const char *function, const char *name)
{
  if (argument == NULL)
    ilike::stop(std::string(function) + ": " + name + " is NULL.");
}

// ---- the program that calls, and the engine's hooks

const ilike_front_end no_front_end = {sizeof(ilike_front_end), NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL};
ilike_front_end front_end = no_front_end;
int32_t threads = 0;
std::chrono::steady_clock::time_point progress_shown;

void hook_stop(const std::string &text)
{
  throw ilike::Error(text);
}

void hook_warning(const std::string &text)
{
  if (front_end.warning != NULL)
    front_end.warning(front_end.context, text.c_str());
  else
    std::fprintf(stderr, "Warning: %s\n", text.c_str());
}

void hook_message(const std::string &text)
{
  if (front_end.message != NULL)
    front_end.message(front_end.context, text.c_str());
  else
    std::fprintf(stderr, "%s\n", text.c_str());
}

void hook_interrupt()
{
  if ((front_end.interrupted != NULL) && (front_end.interrupted(front_end.context) != 0))
    throw Interrupted();
}

void hook_progress_start(double total, const std::string &label)
{
  progress_shown = std::chrono::steady_clock::now();
  if (front_end.progress_start != NULL)
    front_end.progress_start(front_end.context, total, label.c_str());
}

void hook_progress_set(double position, const std::string &status)
{
  if (front_end.progress_set == NULL)
    return;
  const auto now = std::chrono::steady_clock::now();
  if (now - progress_shown < std::chrono::milliseconds(100))
    return;
  progress_shown = now;
  front_end.progress_set(front_end.context, position, status.c_str());
}

void hook_progress_done()
{
  if (front_end.progress_done != NULL)
    front_end.progress_done(front_end.context);
}

// (when the library is loaded, before any thread can call it)
[[maybe_unused]] const bool hooks_installed =
  (ilike::install_hooks({hook_stop, hook_warning, hook_message, hook_interrupt, hook_progress_start, hook_progress_set, hook_progress_done}), true);

// ---- one call at a time: the engine has notes given once, a progress bar and constants
// told to models that are one for the process

std::atomic<bool> in_use(false);

template <class Action>
ilike_status one_call(const Action &action)
{
  if (in_use.exchange(true))
    return fail(ILIKE_BUSY, "ilike is running already: one call at a time, and none from inside another.");
  struct Leave
  {
    ~Leave() { in_use = false; }
  } leave;
  last_error.clear();
  return caught([&]() {
    ilike::ilike_main_thread() = std::this_thread::get_id(); // (callbacks are made on this thread)
    action(); });
}

// ---- values: an ilike_value is a RecipeValue. Those given to keep are known by their
// addresses, so that one released twice is refused.

const RecipeValue &value_of(const ilike_value *x)
{
  return *reinterpret_cast<const RecipeValue *>(x);
}

std::mutex kept_lock;
std::unordered_set<const ilike_value *> &kept()
{
  static std::unordered_set<const ilike_value *> values;
  return values;
}

bool is_kept(const ilike_value *x)
{
  const std::lock_guard<std::mutex> guard(kept_lock);
  return kept().count(x) > 0;
}

ilike_value *give(RecipeValue value)
{
  std::unique_ptr<RecipeValue> made(new RecipeValue(std::move(value)));
  ilike_value *const given = reinterpret_cast<ilike_value *>(made.get());
  const std::lock_guard<std::mutex> guard(kept_lock);
  kept().insert(given);
  made.release();
  return given;
}

template <class Make>
ilike_value *made(const Make &make)
{
  ilike_value *output = NULL;
  caught([&]() { output = give(make()); });
  return output;
}

Kind kind_of(const ilike_value *x)
{
  return (x == NULL) ? Kind::Null : value_of(x).kind();
}

// ---- what is given to the functions

// An entry of a named list that is there and is not nothing
bool has(const RecipeValue &list, const char *name)
{
  return list.contains(name) && !list[name].is_null();
}

// (the engine takes any number, as R users may give one: a part of it is then cut off)
size_t checked_seed(double seed)
{
  if (!(seed >= 0.0) || (seed > 9007199254740992.0) || (seed != std::floor(seed)))
    ilike::stop("seed is one whole number. It must be from 0 to 2^53.");
  return size_t(seed);
}

// A named list, or nothing for one without entries
RecipeValue named_list(const ilike_value *x, const char *function, const char *name)
{
  if ((x == NULL) || (value_of(x).is_null()))
    return RecipeValue::list();
  const RecipeValue &value = value_of(x);
  bool good = value.is_list();
  for (size_t i = 0; good && (i < value.size()); ++i)
    good = !value.name_of(i).empty();
  if (!good)
    ilike::stop(std::string(function) + ": " + name + " is a list whose entries have names.");
  return value;
}

// Values of variables
Parameters parameters_of(const RecipeValue &values, const std::string &what)
{
  if (!values.is_list())
    ilike::stop(what + " is a list with a value for each variable.");
  Parameters output;
  for (size_t i = 0; i < values.size(); ++i)
  {
    const std::string &name = values.name_of(i);
    if (name.empty() || !values[i].is_numeric())
      ilike::stop(what + ": " + (name.empty() ? "an entry has no name." : name + " is not a number, or numbers."));
    output[name] = values[i].as_matrix();
  }
  return output;
}

std::string read_file(const std::string &path)
{
  std::ifstream in(path, std::ios::binary);
  std::ostringstream text;
  if (in)
    text << in.rdbuf();
  if (!in)
    ilike::stop("The file " + path + " cannot be read.");
  return text.str();
}

std::string read_model_file(const std::string &path)
{
  const std::string text = read_file(path);
  ilike::check_file_version(text, path);
  return text;
}

struct Files
{
  std::vector<std::string> names, texts;

  Files(const ilike_files *given, const char *function)
  {
    need(given, function, "files");
    if (given->number == 0)
      ilike::stop(std::string(function) + ": files has none.");
    need(given->names, function, "files->names");
    for (size_t i = 0; i < given->number; ++i)
    {
      need(given->names[i], function, "a name in files");
      this->names.push_back(given->names[i]);
      if ((given->texts == NULL) || (given->texts[i] == NULL))
        this->texts.push_back(read_model_file(this->names.back()));
      else
      {
        this->texts.push_back(given->texts[i]);
        ilike::check_file_version(this->texts.back(), this->names.back());
      }
    }
  }
};

// ---- models and runs

// A model with what it was compiled by. Its recipe holds the addresses of functions in models'
// libraries, which stay loaded as long as something holds this.
struct Model
{
  ilike::CompilerSettings settings;
  ilike::CompiledModels models;
  RecipeValue recipe;

  explicit Model(const ilike::CompilerSettings &settings_in) : settings(settings_in), models(settings_in) {}

  ilike::CompileHost host()
  {
    ilike::CompileHost output = this->models.host();
    output.read_import = [](const std::string &path) {
      const std::string text = read_model_file(path);
      if (!ilike::is_ilike_language(text))
        ilike::stop("The file " + path + " is not in the ilike language.");
      return text; };
    return output;
  }
};

// (in this order, so that the run goes before the model that it uses)
struct Run
{
  std::string entry;
  std::shared_ptr<Model> model;
  std::unique_ptr<ilike::PreparedRun> prepared;
  bool described = false, started = false;
};

// (only used inside one_call())
std::map<int64_t, std::shared_ptr<Model>> models;
std::map<int64_t, std::unique_ptr<Run>> runs;
int64_t last_number = 0; // (of both, so that one is never taken for the other)

const std::shared_ptr<Model> &model_of(ilike_model number, const char *function)
{
  const auto found = models.find(number);
  if (found == models.end())
    ilike::stop(std::string(function) + ": there is no model " + std::to_string(number) + ((runs.count(number) > 0) ? ": it is a run." : ": it was released, or never given."));
  return found->second;
}

Run &run_of(ilike_run number, const char *function)
{
  const auto found = runs.find(number);
  if (found == runs.end())
    ilike::stop(std::string(function) + ": there is no run " + std::to_string(number) + ((models.count(number) > 0) ? ": it is a model." : ": it was released, or never given."));
  return *found->second;
}

// What prepare(model, can_compile_again) gives, a struct with a PreparedRecipe (of(...)), from
// this model; or from one compiled again, if constants that are fixed when compiling are given
// other values. model: the one that was used.
template <class Prepare, class Of>
auto prepared_with(std::shared_ptr<Model> &model, const Prepare &prepare, const Of &of)
{
  for (int again = 0; ; ++again)
  {
    // (twice: the constants of an imported file may need it after those of the file)
    auto output = prepare(*model, again < 3);
    const ilike::PreparedRecipe &prepared = of(output);
    if (prepared.compile_again.empty())
      return output;
    const std::shared_ptr<Model> other = std::make_shared<Model>(model->settings);
    other->recipe = ilike::compile_again(model->recipe, prepared.given, prepared.compile_again, other->host());
    if (other->recipe.is_null())
      return prepare(*model, false);
    model = other;
  }
}

// The methods that are written in R
const std::vector<std::string> &methods_in_r()
{
  static const std::vector<std::string> names = {
    "INLA", "active_subspace", "bridge_sampling", "calibrate_rate", "continue_SMC", "coupling_bounds", "estimate_variability", "find_root", "fit_proposal",
    "leave_out", "maximise", "nested_sampling_weights", "path_sampling", "periodogram", "reweight", "signed_mean", "skeleton_average", "smc_bias_bound", "smc_draws",
    "thompson_sampling", "time_frequency", "tune_rate", "tune_unbiased_MCMC", "unbiased_estimate", "whittle_diagnostic", "zero_variance"};
  return names;
}

// What of a run is done by R, in words ("": nothing)
std::string part_in_r(const std::string &entry, const ilike::PreparedRun &run)
{
  const RecipeValue &part = run.front_end_part;
  auto asks = [&](const char *name) { return has(part, name) && part[name].as_bool(); };
  if (run.options.contains("check_chains") && run.options["check_chains"].as_bool())
    return "check_chains = true";
  if (part.is_null())
    return "";
  if (entry == "unbiased_MCMC")
    return has(part, "budget") ? "a budget" : "";
  if (entry == "MFDS")
    return asks("hierarchical") ? "a hierarchical model" : asks("correct") ? "correct = true" : "";
  if (entry == "Laplace")
    return asks("optimisers") ? "a section with optimiser moves" : "";
  return asks("unbiased") ? "unbiased = true" : "more than one round";
}

// Factors that change along a sequence but are not named in it give wrong results: R looks for them
void warn_of_sequence(const ilike::PreparedRun &run)
{
  if (run.sequence_to_check.is_null())
    return;
  const RecipeValue &factors = run.sequence_to_check["sequences"][0]["arguments"]["factors"];
  if (factors.size() < run.prepared.recipe["factor"].size())
    ilike::warning("sequence = parameter(..., factors = [...]): only the factors named are evaluated again along the sequence. If another one changes too, the results "
                   "are wrong. This is checked in the R package, and not here.");
}

void tell_user(const std::vector<ilike::Told> &told)
{
  for (const ilike::Told &one : told)
    one.warning ? ilike::warning(one.text) : ilike::message(one.text);
}

std::unique_ptr<Run> prepare(std::shared_ptr<Model> model, const std::string &entry, const char *section, const RecipeValue &constants, RecipeValue options)
{
  if (std::find(methods_in_r().begin(), methods_in_r().end(), entry) != methods_in_r().end())
    ilike::stop(entry + " can only be used from R in this version of ilike.");
  std::unique_ptr<Run> run(new Run);
  run->entry = entry;
  ilike::RunRequest request;
  request.entry = entry;
  if (section != NULL)
    request.section = {section};
  request.constants = constants;
  request.number_of_threads = (threads > 0) ? size_t(threads) : size_t(std::max(1u, std::thread::hardware_concurrency()));
  request.defaults = RecipeValue::list();
  request.defaults.push_back(front_end.progress_start != NULL, "progress");
  if (has(options, "describe"))
    request.to_describe = run->described = options["describe"].as_bool();
  options.erase("describe");

  ilike::FrontEnd asked;
  if (front_end.seed_chosen != NULL)
    asked.seed_chosen = [](double seed) { front_end.seed_chosen(front_end.context, seed); };
  if (front_end.may_replace != NULL)
    asked.may_replace = [](const std::string &folder) { return front_end.may_replace(front_end.context, folder.c_str()) != 0; };
  if (front_end.make_array != NULL)
    asked.smoothed_members = [](const std::vector<size_t> &sizes, const std::vector<std::string> &names) {
      std::vector<const char *> texts;
      for (const std::string &name : names)
        texts.push_back(name.c_str());
      double *const room = front_end.make_array(front_end.context, "smoothed_members", sizes.data(), sizes.size(), texts.data(), texts.size());
      if (room == NULL)
        ilike::stop("There is no room for the smoothed members.");
      return room; };
  // starting points, and a point to evaluate at: values of variables, which the engine asks for
  const std::vector<ilike::EntryOption> known = (entry == "SMC") ? std::vector<ilike::EntryOption>() : ilike::entry_point(entry).options;
  auto of_type = [&](const char *name, const char *type) {
    return has(options, name) && std::any_of(known.begin(), known.end(), [&](const ilike::EntryOption &o) { return (o.name == name) && (o.type == type); }); };
  if (of_type("initial_values", "points"))
  {
    const RecipeValue given = options["initial_values"];
    const bool several = given.is_list() && (given.size() > 0) && given.name_of(0).empty();
    const RecipeValue points = (several || (given.size() == 0)) ? given : RecipeValue::list({given});
    std::vector<Parameters> values;
    for (size_t i = 0; i < points.size(); ++i)
      values.push_back(parameters_of(points[i], "initial_values"));
    asked.starting_values = [points, values](double) { return ilike::StartingValues{points, [values]() { return values; }}; };
    options.erase("initial_values");
  }
  if (of_type("parameters", "values"))
  {
    const Parameters values = parameters_of(options["parameters"], "parameters");
    asked.parameters = [values]() { return values; };
    options.erase("parameters");
  }
  request.options = options;

  run->prepared = prepared_with(model, [&](Model &with, bool can_compile_again) {
    request.recipe = with.recipe;
    request.can_compile_again = can_compile_again;
    std::vector<ilike::Told> told;
    try
    {
      std::unique_ptr<ilike::PreparedRun> output = ilike::prepare_run(request, asked, told);
      if (can_compile_again)
        tell_user(told);
      return output;
    }
    catch (...)
    {
      if (can_compile_again) // (otherwise it was said the first time)
        tell_user(told);
      throw;
    } }, [](const std::unique_ptr<ilike::PreparedRun> &output) -> const ilike::PreparedRecipe & { return output->prepared; });
  run->model = model;
  checked_seed(run->prepared->seed); // (of the call, or of the section)
  const std::string in_r = part_in_r(entry, *run->prepared);
  if (!in_r.empty())
    ilike::stop(entry + ": " + in_r + " can only be used from R in this version of ilike.");
  warn_of_sequence(*run->prepared);
  return run;
}

RecipeValue start(Run &run)
{
  ilike::PreparedRun &prepared = *run.prepared;
  std::string folder = prepared.folder ? prepared.folder->prefix() : "";
  folder = folder.substr(0, folder.rfind('/'));
  if (run.described)
    ilike::stop("ilike_run_start: this run was prepared to be described only.");
  if (run.started && !folder.empty())
    ilike::stop("ilike_run_start: this run was started before, and its results are in " + folder + ".");
  run.started = true;
  const ilike::CompiledModels &models = run.model->models;
  models.tell(prepared.prepared);
  models.equation_counts(prepared.prepared); // (from 0)
  // (also of a run that is stopped)
  auto report = [&]() {
    const std::vector<double> counts = models.equation_counts(prepared.prepared);
    const std::string text = ilike::equations_report(counts[0], counts[1], counts[2]);
    if (!text.empty())
      ilike::message(text); };
  RecipeValue output;
  try
  {
    output = prepared.run();
  }
  catch (...)
  {
    report();
    throw;
  }
  report();
  if ((run.entry == "Laplace") && !output["converged"].as_bool())
    ilike::warning(ilike::laplace_report(output["gradient_norm"].as_double(), prepared.front_end_part["tolerance"].as_double()));
  if (output.is_null())
    output = RecipeValue::list();
  if (!folder.empty())
    output.push_back(folder, "results_folder");
  return output;
}

// ---- evaluations

const RecipeValue &input(const RecipeValue &inputs, const char *what, const char *name)
{
  if (!has(inputs, name))
    ilike::stop(std::string(what) + ": " + name + " is needed.");
  return inputs[name];
}

std::string text_input(const RecipeValue &inputs, const char *what, const char *name)
{
  const RecipeValue &value = input(inputs, what, name);
  if (!value.is_string() || (value.size() != 1))
    ilike::stop(std::string(what) + ": " + name + " is one text.");
  return value.as_string();
}

int count_input(const RecipeValue &inputs, const char *what, const char *name)
{
  const RecipeValue &value = input(inputs, what, name);
  const double number = (value.is_numeric() && (value.size() == 1)) ? value.as_double() : -1.0;
  if (!(number >= 0.0) || (number > 2147483647.0) || (number != std::floor(number)))
    ilike::stop(std::string(what) + ": " + name + " is one whole number.");
  return int(number);
}

const RecipeValue &numbers_input(const RecipeValue &inputs, const char *what, const char *name)
{
  const RecipeValue &value = input(inputs, what, name);
  if (!value.is_numeric())
    ilike::stop(std::string(what) + ": " + name + " is not a number, or numbers.");
  return value;
}

// Values as a list. The matrices are taken from data, and not copied.
RecipeValue taken_from(Data data)
{
  RecipeValue output = RecipeValue::list();
  for (auto it = data.vector_begin(); it != data.vector_end(); ++it)
    output.push_back((it->second.first.use_count() == 1) ? RecipeValue(std::move(*it->second.first)) : RecipeValue(*it->second.first), it->first);
  return output;
}

RecipeValue evaluate(std::shared_ptr<Model> model, const char *what, const char *section, const RecipeValue &constants_given, const RecipeValue &inputs)
{
  const std::string name = what;
  static const std::vector<std::string> known = {"log", "gradient", "hessian", "gradients_at_points", "terms", "data", "predictive_score", "forward_backward", "simulate_forecast",
                                                 "simulate_unnormalised"};
  if (std::find(known.begin(), known.end(), name) == known.end())
    ilike::stop("ilike_evaluate: what is not \"" + name + "\" but one of log, gradient, hessian, gradients_at_points, terms, data, predictive_score, forward_backward, "
                "simulate_forecast and simulate_unnormalised.");
  static const std::vector<std::string> inputs_known = {"parameters", "seed", "factors", "variable", "variables", "points", "draws", "parameters_list", "log_weights", "data", "time",
                                                        "method", "sweeps"};
  for (const std::string &given : inputs.names())
    if (std::find(inputs_known.begin(), inputs_known.end(), given) == inputs_known.end())
      ilike::stop("ilike_evaluate: no evaluation has an input called " + given + ".");

  std::vector<int> factors;
  if (has(inputs, "factors"))
    factors = numbers_input(inputs, what, "factors").as_ints();
  if (name == "log")
  {
    // (the one that is an entry point too)
    RecipeValue options = RecipeValue::list();
    options.push_back(input(inputs, what, "parameters"), "parameters");
    if (has(inputs, "seed"))
      options.push_back(inputs["seed"], "seed");
    if (!factors.empty())
      options.push_back(factors, "index");
    const std::unique_ptr<Run> run = prepare(model, "evaluate_log", section, constants_given, options);
    return start(*run);
  }

  std::vector<std::string> sections;
  if (section != NULL)
    sections = {section};
  const ilike::PreparedRecipe prepared = prepared_with(model, [&](Model &with, bool can_compile_again) {
    ilike::PreparationOptions options;
    options.can_compile_again = can_compile_again;
    std::vector<std::string> warnings;
    auto warn = [&]() { for (size_t i = 0; can_compile_again && (i < warnings.size()); ++i) ilike::warning(warnings[i]); };
    try
    {
      ilike::PreparedRecipe output = ilike::prepare_recipe(with.recipe, sections, constants_given, options, warnings);
      warn();
      return output;
    }
    catch (...)
    {
      warn();
      throw;
    } }, [](const ilike::PreparedRecipe &output) -> const ilike::PreparedRecipe & { return output; });
  ilike::reset_informs();
  model->models.tell(prepared);
  const RecipeValue &recipe = prepared.recipe, &constants = prepared.constants;
  const size_t seed = has(inputs, "seed") ? checked_seed(numbers_input(inputs, what, "seed").as_double()) : 1;
  auto one_factor = [&]() {
    if (factors.size() != 1)
      ilike::stop(name + ": factors is the number of one factor.");
    return factors[0]; };
  if (name == "data")
    return taken_from(ilike::do_get_data(recipe));
  if (name == "predictive_score")
  {
    const RecipeValue &list = input(inputs, what, "parameters_list");
    std::vector<Parameters> points;
    for (size_t i = 0; list.is_list() && (i < list.size()); ++i)
      points.push_back(parameters_of(list[i], "an entry of parameters_list"));
    const arma::colvec log_weights = numbers_input(inputs, what, "log_weights").as_colvec();
    if (points.empty() || (log_weights.n_elem != points.size()))
      ilike::stop("predictive_score: log_weights has one number for each entry of parameters_list.");
    const Data test = parameters_of(input(inputs, what, "data"), "data");
    return ilike::do_predictive_score(recipe, constants, points.size(), [&](size_t i) { return points[i]; }, log_weights, one_factor(), size_t(count_input(inputs, what, "draws")),
                                      [&]() { return test; }, seed);
  }

  const Parameters at = parameters_of(input(inputs, what, "parameters"), "parameters");
  if (name == "gradient")
    return ilike::do_evaluate_gradient_log(recipe, constants, at, text_input(inputs, what, "variable"), factors, seed);
  if (name == "hessian")
  {
    const RecipeValue &variables = input(inputs, what, "variables");
    if (!variables.is_string())
      ilike::stop("hessian: variables are texts.");
    return ilike::do_evaluate_hessian_log(recipe, constants, at, variables.as_strings(), factors, seed);
  }
  if (name == "gradients_at_points")
    return ilike::do_evaluate_gradients_at_points(recipe, constants, [&]() { return at; }, numbers_input(inputs, what, "points").as_matrix(), text_input(inputs, what, "variable"), factors,
                                                  has(inputs, "draws") ? size_t(count_input(inputs, what, "draws")) : 0, seed);
  if (name == "terms")
    return ilike::do_evaluate_terms(recipe, constants, [&]() { return at; }, one_factor(), seed);
  if (name == "forward_backward")
  {
    RecipeValue output = RecipeValue::list();
    ilike::do_forward_backward(recipe, constants, Parameters(), 1, [&](size_t) { return at; }, factors.empty() ? 0 : one_factor(), false, seed, [&](size_t, const ilike::FiniteStateSmoothing &found) {
      output.push_back(found.log_likelihood, "log_likelihood");
      output.push_back(found.filtering, "filtering");
      output.push_back(found.smoothing, "smoothing");
      output.push_back(std::vector<double>(found.viterbi.begin(), found.viterbi.end()), "viterbi");
      if (!found.variables.empty())
      {
        output.push_back(found.variables, "variables");
        output.push_back(found.viterbi_values, "viterbi_values");
      } });
    return output;
  }
  if (name == "simulate_forecast")
  {
    int factor = factors.empty() ? 0 : one_factor();
    const RecipeValue &all = recipe["factor"];
    auto forecasts = [&](size_t i) { return all[i].is_list() && all[i].contains("forecast_simulate"); };
    for (size_t i = 0; (factor == 0) && (i < all.size()); ++i)
      if (forecasts(i))
        factor = int(i + 1);
    if ((factor < 1) || (size_t(factor) > all.size()) || !forecasts(size_t(factor - 1)))
      ilike::stop("simulate_forecast: the model has no factor whose forecasts can be drawn a row at a time, or it is not the one given.");
    arma::mat output;
    ilike::do_simulate_forecast(recipe, factor, 1, [&](size_t) { return at; }, count_input(inputs, what, "time"), count_input(inputs, what, "draws"), seed,
                                [&](size_t, const arma::mat &draws) { output = draws; });
    return output;
  }
  return ilike::do_simulate_unnormalised(recipe, text_input(inputs, what, "variable"), [&]() { return at; }, size_t(count_input(inputs, what, "draws")),
                                         has(inputs, "method") ? text_input(inputs, what, "method") : "exact",
                                         has(inputs, "sweeps") ? size_t(count_input(inputs, what, "sweeps")) : 100, seed);
}

RecipeValue help(const std::string &name, const RecipeValue &inputs)
{
  auto numbers = [&](const char *which) { return arma::colvec(numbers_input(inputs, name.c_str(), which).as_colvec()); };
  if (name == "pareto_k_hat")
    return ilike::pareto_k_hat(numbers("log_weights"));
  if (name == "pareto_smooth_log_weights")
  {
    arma::colvec log_weights = numbers("log_weights");
    ilike::pareto_smooth_log_weights(log_weights);
    return log_weights;
  }
  if (name == "weighted_pareto_k_hat")
  {
    const arma::colvec values = numbers("log_values"), weights = numbers("log_particle_weights");
    if (values.n_elem != weights.n_elem)
      ilike::stop("weighted_pareto_k_hat: log_values and log_particle_weights have the same length.");
    return ilike::weighted_pareto_k_hat(values, weights);
  }
  if (name == "moments")
  {
    const ilike::Moments found = ilike::moments_of(numbers_input(inputs, name.c_str(), "values").as_doubles());
    RecipeValue output = RecipeValue::list();
    output.push_back(found.mean, "mean");
    output.push_back(found.variance, "variance");
    return output;
  }
  ilike::stop("ilike_helper: name is not \"" + name + "\" but one of pareto_k_hat, pareto_smooth_log_weights, weighted_pareto_k_hat and moments.");
}

// ---- results

std::string results_folder(const char *folder, const char *function)
{
  need(folder, function, "folder");
  std::error_code failed;
  if (!std::filesystem::is_directory(folder, failed))
    ilike::stop(std::string("There is no folder ") + folder + ".");
  return folder;
}

// options: those that the function knows, besides the ones for the place of a table
ilike::TablePlace place_of(const std::string &folder, const RecipeValue &options, const char *function, const std::vector<std::string> &others)
{
  for (const std::string &name : options.names())
    if ((name != "nesting_level") && (name != "factor") && (std::find(others.begin(), others.end(), name) == others.end()))
      ilike::stop(std::string(function) + " has no option called " + name + ".");
  ilike::TablePlace place;
  place.folder = folder;
  if (has(options, "nesting_level"))
    place.nesting_level = count_input(options, function, "nesting_level");
  if (has(options, "factor"))
    place.factor = count_input(options, function, "factor");
  return place;
}

// A table in the program's own memory
class ProgramTable : public ilike::TableMaker
{
public:
  explicit ProgramTable(const ilike_table_maker &given) : maker(given) {}

  void set_rows(size_t n) override
  {
    if (this->maker.rows(this->maker.context, n) != 0)
      ilike::stop("The program has no room for a table of " + std::to_string(n) + " rows.");
  }
  double *reals(const std::string &name) override { return made(this->maker.reals(this->maker.context, name.c_str()), name); }
  int *integers(const std::string &name) override { return made(this->maker.integers(this->maker.context, name.c_str(), 0), name); }
  int *logicals(const std::string &name) override { return made(this->maker.integers(this->maker.context, name.c_str(), 1), name); }
  Texts &texts(const std::string &name, const std::vector<std::string> &values, bool categories) override
  {
    std::vector<const char *> given;
    for (const std::string &value : values)
      given.push_back(value.c_str());
    this->columns.emplace_back(made(this->maker.codes(this->maker.context, name.c_str(), given.data(), given.size(), categories), name));
    return this->columns.back();
  }

private:
  struct Codes : public Texts
  {
    int32_t *into;
    explicit Codes(int32_t *into_in) : into(into_in) {}
    void fill(size_t start, const std::vector<int> &numbers, size_t times) override
    {
      for (int32_t *to = this->into + start; times > 0; --times)
        to = std::copy(numbers.begin(), numbers.end(), to);
    }
  };
  const ilike_table_maker &maker;
  std::deque<Codes> columns;

  template <class T>
  static T *made(T *column, const std::string &name)
  {
    if (column == NULL)
      ilike::stop("The program has no room for the column " + name + ".");
    return column;
  }
};

RecipeValue quantity(const std::string &folder, const std::string &what, const RecipeValue &options)
{
  const char *const who = "ilike_results_quantity";
  const bool moment = (what == "mean") || (what == "variance");
  if (!moment && (what != "entry") && (what != "shape"))
    ilike::stop("ilike_results_quantity: what is not \"" + what + "\" but one of mean, variance, entry and shape.");
  ilike::TablePlace place = place_of(folder, options, who, moment ? std::vector<std::string>{"table", "variable", "element"}
                                                          : (what == "entry") ? std::vector<std::string>{"table", "column", "where"} : std::vector<std::string>{"table"});
  if (has(options, "table"))
    place.table = text_input(options, who, "table");
  if (moment)
  {
    const ilike::Moments found = ilike::moments_in_table(place, text_input(options, who, "variable"), count_input(options, who, "element"));
    return (what == "mean") ? found.mean : found.variance;
  }
  if (what == "entry")
  {
    const RecipeValue &where = input(options, who, "where");
    if (!where.is_list())
      ilike::stop("ilike_results_quantity: where is a list of columns with what they hold.");
    return ilike::entry_of_table(place, text_input(options, who, "column"), where);
  }
  const ilike::TableShape shape = ilike::shape_of_table(place);
  RecipeValue output = RecipeValue::list();
  output.push_back(shape.columns, "columns");
  output.push_back(double(shape.rows), "rows");
  return output;
}

// make() is given to keep, in *out, which is NULL if the call fails
template <class Make>
ilike_status one_value(const char *function, ilike_value **out, const Make &make)
{
  return one_call([&]() {
    need(out, function, "out");
    *out = NULL;
    *out = give(make()); });
}

// the same for a model or a run, whose number is 0 if the call fails
template <class Kept, class Make>
ilike_status one_kept(const char *function, int64_t *out, Kept &kept, const Make &make)
{
  return one_call([&]() {
    need(out, function, "out");
    *out = 0;
    auto made = make();
    kept[last_number + 1] = std::move(made);
    *out = ++last_number; });
}

}

extern "C"
{

int32_t ilike_interface_major(void)
{
  return ILIKE_INTERFACE_MAJOR;
}

int32_t ilike_interface_minor(void)
{
  return ILIKE_INTERFACE_MINOR;
}

const char *ilike_version(void)
{
  return ilike::ilike_version().c_str();
}

const char *ilike_last_error(void)
{
  return last_error.c_str();
}

ilike_value *ilike_value_logicals(const int32_t *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_logicals", "x");
    std::vector<int> values(x, x + n);
    for (int &value : values)
      value = (value == ILIKE_MISSING) ? value : int(value != 0);
    return RecipeValue::logicals(std::move(values)); });
}

ilike_value *ilike_value_integers(const int32_t *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_integers", "x");
    return RecipeValue::integers(std::vector<int>(x, x + n)); });
}

ilike_value *ilike_value_reals(const double *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_reals", "x");
    return RecipeValue(std::vector<double>(x, x + n)); });
}

ilike_value *ilike_value_texts(const char *const *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_texts", "x");
    std::vector<std::string> values;
    for (size_t i = 0; i < n; ++i)
    {
      need(x[i], "ilike_value_texts", "an entry of x");
      values.push_back(x[i]);
    }
    return RecipeValue(values); });
}

ilike_value *ilike_value_matrix(const double *by_columns, size_t rows, size_t columns)
{
  return made([&]() {
    // (Armadillo's sizes are of 32 bits, and a larger one would be cut without a word)
    const size_t most = std::numeric_limits<arma::uword>::max();
    if ((rows > most) || (columns > most) || ((columns > 0) && (rows > most / columns)))
      ilike::stop("ilike_value_matrix: a matrix of " + std::to_string(rows) + " by " + std::to_string(columns) + " is too large.");
    if (rows * columns > 0)
      need(by_columns, "ilike_value_matrix", "by_columns");
    arma::mat value(arma::uword(rows), arma::uword(columns), arma::fill::none);
    std::copy(by_columns, by_columns + rows * columns, value.memptr());
    return RecipeValue(std::move(value)); });
}

ilike_value *ilike_value_list(void)
{
  return made([]() { return RecipeValue::list(); });
}

ilike_status ilike_list_add(ilike_value *list, const char *name, const ilike_value *entry)
{
  return caught([&]() {
    need(list, "ilike_list_add", "list");
    need(entry, "ilike_list_add", "entry");
    if (!is_kept(list))
      ilike::stop("ilike_list_add: list is not a value that was given to keep, or was released.");
    if (!value_of(list).is_list())
      ilike::stop("ilike_list_add: list is not a list.");
    reinterpret_cast<RecipeValue *>(list)->push_back(value_of(entry), (name == NULL) ? "" : name); });
}

int32_t ilike_value_kind(const ilike_value *x)
{
  switch (kind_of(x))
  {
    case Kind::Null: return ILIKE_NULL;
    case Kind::Logical: return ILIKE_LOGICALS;
    case Kind::Integer: return ILIKE_INTEGERS;
    case Kind::Real: return ILIKE_REALS;
    case Kind::String: return ILIKE_TEXTS;
    case Kind::Matrix: return ILIKE_MATRIX;
    case Kind::List: return ILIKE_LIST;
    default: return ILIKE_OPAQUE;
  }
}

size_t ilike_value_length(const ilike_value *x)
{
  const int32_t kind = ilike_value_kind(x);
  return ((kind == ILIKE_NULL) || (kind == ILIKE_OPAQUE)) ? 0 : value_of(x).size();
}

size_t ilike_value_rows(const ilike_value *x)
{
  return (kind_of(x) == Kind::Matrix) ? value_of(x).matrix().n_rows : 0;
}

size_t ilike_value_columns(const ilike_value *x)
{
  return (kind_of(x) == Kind::Matrix) ? value_of(x).matrix().n_cols : 0;
}

const int32_t *ilike_value_get_integers(const ilike_value *x)
{
  const Kind kind = kind_of(x);
  return ((kind == Kind::Integer) || (kind == Kind::Logical)) ? value_of(x).ints().data() : NULL;
}

const double *ilike_value_get_reals(const ilike_value *x)
{
  const Kind kind = kind_of(x);
  return (kind == Kind::Real) ? value_of(x).reals().data() : (kind == Kind::Matrix) ? value_of(x).matrix().memptr() : NULL;
}

const char *ilike_value_get_text(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::String) && (i < value_of(x).strings().size())) ? value_of(x).strings()[i].c_str() : NULL;
}

const ilike_value *ilike_list_entry(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::List) && (i < value_of(x).size())) ? reinterpret_cast<const ilike_value *>(&value_of(x)[i]) : NULL;
}

const char *ilike_list_name(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::List) && (i < value_of(x).size())) ? value_of(x).name_of(i).c_str() : NULL;
}

ilike_value *ilike_value_to_json(const ilike_value *x)
{
  return made([&]() {
    need(x, "ilike_value_to_json", "x");
    return RecipeValue(value_of(x).to_json()); });
}

ilike_status ilike_value_release(ilike_value *x)
{
  return caught([&]() {
    if (x == NULL)
      return;
    {
      const std::lock_guard<std::mutex> guard(kept_lock);
      if (kept().erase(x) == 0)
        ilike::stop("ilike_value_release: this is not a value that was given to keep, or it was released before.");
    }
    delete reinterpret_cast<RecipeValue *>(x); });
}

ilike_status ilike_set_front_end(const ilike_front_end *given)
{
  return one_call([&]() {
    ilike_front_end now = no_front_end;
    if (given != NULL)
    {
      // (that of version 1.0 ended before may_replace)
      if ((given->size < offsetof(ilike_front_end, may_replace)) || (given->size > sizeof(ilike_front_end)))
        ilike::stop("ilike_set_front_end: size is " + std::to_string(given->size) + ", and sizeof(ilike_front_end) is " + std::to_string(sizeof(ilike_front_end)) +
                    " in this library: the program was written for another version of the interface.");
      std::memcpy(&now, given, given->size);
      now.size = sizeof(ilike_front_end);
    }
    front_end = now; });
}

ilike_status ilike_set_threads(int32_t number)
{
  return one_call([&]() {
    if (number < 0)
      ilike::stop("ilike_set_threads: number is 0 or more.");
    threads = number; });
}

ilike_status ilike_describe_files(const ilike_files *files, ilike_value **out)
{
  return one_value("ilike_describe_files", out, [&]() {
    const Files given(files, "ilike_describe_files");
    return ilike::describe_model(given.texts, given.names); });
}

ilike_status ilike_compile(const ilike_files *files, const ilike_value *constants, const ilike_value *options, ilike_model *out)
{
  return one_kept("ilike_compile", out, models, [&]() {
    const char *const who = "ilike_compile";
    const Files given(files, who);
    const RecipeValue fixed = named_list(constants, who, "constants"), how = named_list(options, who, "options");
    for (const std::string &name : how.names())
      if ((name != "settings") && (name != "cache") && (name != "time_limit"))
        ilike::stop("ilike_compile has no option called " + name + ".");
    const std::string file = text_input(how, who, "settings");
    read_file(file); // (stops if it is not there)
    ilike::CompilerSettings settings = ilike::read_compiler_settings(file);
    settings.cache = text_input(how, who, "cache");
    if (has(how, "time_limit"))
      settings.time_limit = numbers_input(how, who, "time_limit").as_double();
    const std::shared_ptr<Model> model = std::make_shared<Model>(settings);
    model->recipe = ilike::compile_recipe(given.texts, given.names, fixed, model->host());
    return model; });
}

ilike_status ilike_model_release(ilike_model model)
{
  return one_call([&]() {
    model_of(model, "ilike_model_release");
    models.erase(model); });
}

ilike_status ilike_entry_points(ilike_value **out)
{
  return one_value("ilike_entry_points", out, []() {
    RecipeValue all = ilike::describe_entry_points();
    for (const std::string &name : methods_in_r())
      all.erase(name);
    return all; });
}

ilike_status ilike_methods_in_r(ilike_value **out)
{
  return one_value("ilike_methods_in_r", out, []() { return RecipeValue(methods_in_r()); });
}

ilike_status ilike_prepare(ilike_model model, const char *entry, const char *section, const ilike_value *constants, const ilike_value *options, ilike_run *out)
{
  return one_kept("ilike_prepare", out, runs, [&]() {
    const char *const who = "ilike_prepare";
    const std::shared_ptr<Model> with = model_of(model, who);
    need(entry, who, "entry");
    return prepare(with, entry, section, named_list(constants, who, "constants"), named_list(options, who, "options")); });
}

ilike_status ilike_run_describe(ilike_run run, ilike_value **out)
{
  return one_value("ilike_run_describe", out, [&]() {
    const Run &described = run_of(run, "ilike_run_describe");
    RecipeValue output = RecipeValue::list();
    output.push_back(described.entry, "entry");
    output.push_back(described.prepared->options, "options");
    output.push_back(described.prepared->prepared.constants, "constants");
    return output; });
}

ilike_status ilike_run_start(ilike_run run, ilike_value **out)
{
  return one_value("ilike_run_start", out, [&]() { return start(run_of(run, "ilike_run_start")); });
}

ilike_status ilike_run_release(ilike_run run)
{
  return one_call([&]() {
    run_of(run, "ilike_run_release");
    runs.erase(run); });
}

ilike_status ilike_evaluate(ilike_model model, const char *what, const char *section, const ilike_value *constants, const ilike_value *inputs, ilike_value **out)
{
  return one_value("ilike_evaluate", out, [&]() {
    const char *const who = "ilike_evaluate";
    const std::shared_ptr<Model> with = model_of(model, who);
    need(what, who, "what");
    return evaluate(with, what, section, named_list(constants, who, "constants"), named_list(inputs, who, "inputs")); });
}

ilike_status ilike_helper(const char *name, const ilike_value *inputs, ilike_value **out)
{
  return one_value("ilike_helper", out, [&]() {
    need(name, "ilike_helper", "name");
    return help(name, named_list(inputs, "ilike_helper", "inputs")); });
}

ilike_status ilike_results_describe(const char *folder, ilike_value **out)
{
  return one_value("ilike_results_describe", out, [&]() { return ilike::describe_results(results_folder(folder, "ilike_results_describe")); });
}

ilike_status ilike_read_table(const char *folder, const char *table, const ilike_value *options, const ilike_table_maker *maker, ilike_value **details)
{
  return one_call([&]() {
    const char *const who = "ilike_read_table";
    if (details != NULL)
      *details = NULL;
    const std::string from = results_folder(folder, who);
    need(maker, who, "maker");
    if (maker->size != sizeof(ilike_table_maker))
      ilike::stop("ilike_read_table: the size in maker is " + std::to_string(maker->size) + ", and sizeof(ilike_table_maker) is " + std::to_string(sizeof(ilike_table_maker)) +
                  " in this library: the program was written for another version of the interface.");
    if ((maker->rows == NULL) || (maker->reals == NULL) || (maker->integers == NULL) || (maker->codes == NULL))
      ilike::stop("ilike_read_table: a function of maker is NULL.");
    const RecipeValue given = named_list(options, who, "options");
    ilike::TablePlace place = place_of(from, given, who, {"targets", "wide", "as_chains", "variable"});
    if (table != NULL)
      place.table = table;
    auto yes = [&](const char *name) { return has(given, name) && numbers_input(given, who, name).as_bool(); };
    place.wide = yes("wide");
    place.outer_as_chains = yes("as_chains");
    if (has(given, "targets"))
    {
      place.every_target = false;
      place.targets = numbers_input(given, who, "targets").as_ints();
    }
    if (has(given, "variable"))
      place.variable = text_input(given, who, "variable");
    ProgramTable into(*maker);
    RecipeValue known;
    ilike::read_named_table(place, into, false, (details == NULL) ? NULL : &known);
    if (details != NULL)
      *details = give(known); });
}

ilike_status ilike_results_quantity(const char *folder, const char *what, const ilike_value *place, ilike_value **out)
{
  return one_value("ilike_results_quantity", out, [&]() {
    const char *const who = "ilike_results_quantity";
    need(what, who, "what");
    return quantity(results_folder(folder, who), what, named_list(place, who, "place")); });
}

ilike_status ilike_uniform_draws(double seed, double *into, size_t number)
{
  return one_call([&]() {
    if (number > 0)
      need(into, "ilike_uniform_draws", "into");
    ilike::RandomNumberGenerator rng;
    rng.seed(checked_seed(seed));
    for (size_t i = 0; i < number; ++i)
      into[i] = ilike::runif(rng); });
}

}
