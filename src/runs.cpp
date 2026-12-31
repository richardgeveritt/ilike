#include "runs.h"
#include "entry_points.h"
#include "hooks.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>

namespace ilike
{

// ---- the folder for the results

ResultsFolder::ResultsFolder(const std::string &name, const std::string &path,
                             const std::function<bool(const std::string &)> &may_replace)
{
  if (name.empty())
    return;
  if (!std::filesystem::is_directory(path))
    ilike::stop("Directory " + path + " does not exist.");
  const bool drive = (name.size() > 2) && std::isalpha((unsigned char)name[0]) && (name[1] == ':') && ((name[2] == '/') || (name[2] == '\\'));
  if ((name[0] == '/') || (name[0] == '~') || drive)
  {
    const size_t last = name.find_last_of("/\\");
    ilike::stop("results_name is the name of a folder made in results_path, not a path: give results_path = \"" +
                ((last == std::string::npos) ? "." : (last == 0) ? "/" : name.substr(0, last)) + "\", results_name = \"" +
                ((last == std::string::npos) ? name : name.substr(last + 1)) + "\".");
  }
  const std::string made = path + "/" + name;
  if (std::filesystem::is_directory(made))
  {
    if (!may_replace)
      ilike::stop("Results directory " + made + " already exists - cannot overwrite.");
    if (!may_replace(made))
      ilike::stop("Exiting.");
    std::filesystem::remove_all(made);
  }
  std::error_code failed; // (found when the run writes to it)
  std::filesystem::create_directory(made, failed);
  this->folder = made;
}

ResultsFolder::~ResultsFolder()
{
  std::error_code failed; // (nothing is thrown here)
  if (!this->folder.empty() && std::filesystem::is_directory(this->folder, failed) && std::filesystem::is_empty(this->folder, failed))
    std::filesystem::remove(this->folder, failed);
}

namespace
{

const RecipeValue nothing;

const RecipeValue &entry_of(const RecipeValue &x, const char *name)
{
  return x.contains(name) ? x[name] : nothing;
}

// ---- options

// Every option of an entry point: as given in the call; or as the section sets it; or the
// front end's default; or the core's.
class Options
{
public:

  Options(const RunRequest &request, const RecipeValue &settings, bool ignore_unknown)
    : who(request.entry), given(request.options), values(RecipeValue::list())
  {
    const std::vector<std::string> names = settings.names();
    const std::vector<std::string> set = names.empty() ? names : options_set_by_section(this->who, names, this->given.names(), ignore_unknown);
    for (const EntryOption &option : entry_point(this->who).options)
    {
      const RecipeValue *value = request.defaults.contains(option.name) ? &request.defaults[option.name] : &option.default_value;
      if (this->given.contains(option.name))
      {
        // (nothing given for an option that has a default asks for the default)
        if (!this->given[option.name].is_null())
          value = &this->given[option.name];
      }
      else
        for (size_t i = 0; i < set.size(); ++i)
          if (set[i] == option.name)
            value = &settings[names[i]];
      if (option.needed && value->is_null())
        this->missing.push_back(option.name);
      this->values.push_back(*value, option.name);
    }
  }

  const RecipeValue &operator[](const char *name) const
  {
    if (std::find(this->missing.begin(), this->missing.end(), name) != this->missing.end())
    {
      const std::string setting = setting_aliases(name).back();
      ilike::stop(this->who + ": " + name + " is needed: give it in the call, or " + setting + " = ... in the algorithm section.");
    }
    return this->values[name];
  }

  bool in_call(const char *name) const { return this->given.contains(name); }
  const RecipeValue &all() const { return this->values; }
  void set(const char *name, const RecipeValue &value) { this->values.set(name, value); }

  // one number (a logical is 0 or 1)
  double number(const char *name) const
  {
    const RecipeValue &value = (*this)[name];
    if (!value.is_numeric() || (value.size() != 1) || !std::isfinite(value.as_double()))
      ilike::stop(this->who + ": " + name + " is one number.");
    return value.as_double();
  }
  // a number of things, without what is after the point (infinite: as many as there are)
  size_t count(const char *name) const
  {
    const RecipeValue &given_value = (*this)[name];
    if (given_value.is_real() && (given_value.size() == 1) && (given_value.as_double() == std::numeric_limits<double>::infinity()))
      return std::numeric_limits<size_t>::max();
    const double value = this->number(name);
    if (value < 0.0)
      ilike::stop(this->who + ": " + name + " is a number, 0 or more.");
    return size_t(value);
  }
  bool flag(const char *name) const
  {
    const RecipeValue &value = (*this)[name];
    if (!value.is_numeric() || (value.size() != 1) || std::isnan(value.as_double()))
      ilike::stop(this->who + ": " + name + " is TRUE or FALSE.");
    return value.as_bool();
  }
  // whether it is exactly true: anything else is false
  bool is_true(const char *name) const
  {
    const RecipeValue &value = (*this)[name];
    return (value.kind() == RecipeValue::Kind::Logical) && (value.size() == 1) && (value.ints()[0] == 1);
  }
  std::string text(const char *name) const
  {
    const RecipeValue &value = (*this)[name];
    if (!value.is_string() || (value.size() != 1))
      ilike::stop(this->who + ": " + name + " is one text.");
    return value.as_string();
  }
  // a whole number from lowest up; the message is the caller's
  double whole(const char *name, double lowest, const std::string &message) const
  {
    const RecipeValue &value = (*this)[name];
    if (!value.is_numeric() || (value.kind() == RecipeValue::Kind::Logical) || (value.size() != 1) || !std::isfinite(value.as_double()) ||
        (value.as_double() < lowest) || (value.as_double() != std::nearbyint(value.as_double())))
      ilike::stop(message);
    return value.as_double();
  }

private:

  std::string who;
  RecipeValue given, values;
  std::vector<std::string> missing;
};

// ---- what the entry points share

struct Preparation
{
  const RunRequest &request;
  const FrontEnd &front_end;
  std::vector<Told> &told;
  PreparedRun &output;

  const std::string &who() const { return this->request.entry; }
  RecipeValue &recipe() { return this->output.prepared.recipe; }
  void message(const std::string &text) { this->told.push_back({false, text}); }
  void warning(const std::string &text) { this->told.push_back({true, text}); }

  // The recipe with its section and constants. False: it has to be compiled again first.
  bool prepare_the_recipe(PreparationOptions options = PreparationOptions())
  {
    PreparedRecipe &prepared = this->output.prepared;
    const RecipeValue &language = entry_of(this->request.recipe, "language");
    if (!language.is_string() || (language.as_string() != "ilike"))
    {
      // (made from files in the old format, which hold one algorithm without a name)
      if (!this->request.section.empty())
        ilike::stop("algorithm: only recipes in the ilike language have named algorithms.");
      prepared.recipe = this->request.recipe;
      prepared.constants = this->request.constants.is_null() ? RecipeValue::list() : this->request.constants;
      prepared.settings = RecipeValue::list();
      return true;
    }
    options.can_compile_again = this->request.can_compile_again;
    std::vector<std::string> warnings;
    auto tell = [&]() { for (const std::string &w : warnings) this->warning(w); };
    try
    {
      prepared = prepare_recipe(this->request.recipe, this->request.section, this->request.constants, options, warnings);
    }
    catch (...)
    {
      tell();
      throw;
    }
    tell();
    return prepared.compile_again.empty();
  }

  // From here on, the names looked up in the recipe are noted: the engine checks that every line of
  // the section was read (check_section_keys)
  void note_what_is_read()
  {
    RecipeValue &recipe = this->recipe();
    if (!recipe.contains("ilike_section_keys"))
      return;
    recipe.track_lookups();
    recipe.contains("ode_solver"); // (read already, by prepare_recipe)
    if (recipe.contains("method") && recipe["method"].is_list())
      for (size_t i = 0; i < recipe["method"].size(); ++i)
      {
        RecipeValue method = recipe["method"][i]; // (shares what it holds with the recipe's)
        method.track_lookups();
      }
  }

  // A method of the section (its termination, ...), as the engine takes it; null if there is none
  RecipeValue method(const std::string &name)
  {
    RecipeValue found;
    const RecipeValue &methods = entry_of(this->recipe(), "method");
    for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
    {
      if (!methods[i].contains(name))
        continue;
      const RecipeValue &method = methods[i][name];
      if ((name == "mcmc_weights") || (name == "enk_likelihood_index"))
      {
        found = RecipeValue::list();
        found.push_back(method, "func");
      }
      else if (method.contains("type") && method.contains("parameters"))
      {
        found = RecipeValue::list();
        found.push_back(method["type"], "method");
        found.push_back(method["parameters"], "values");
      }
    }
    return found;
  }

  // an improper flat prior: the evidence has no meaning on its own
  void warn_flat_evidence()
  {
    const RecipeValue &flat = entry_of(this->request.recipe, "flat_priors");
    if (!flat.is_string() || (flat.size() == 0))
      return;
    std::string names;
    for (const std::string &name : flat.strings())
      names += (names.empty() ? "" : ", ") + name;
    this->warning(this->who() + ": the flat prior of " + names + " is improper, so the evidence is defined only up to a constant factor: "
                  "do not compare it with that of a model with other priors.");
  }

  // smc_adapt = ... on the moves of a section that is run by chains: ignored, since the same
  // section may be run by SMC
  void ignore_smc_adapt()
  {
    bool ignored = false;
    for (const char *kind : {"m_proposal", "mh_proposal", "imh_proposal", "unadjusted_proposal"})
    {
      const RecipeValue moves = entry_of(this->recipe(), kind);
      if (!moves.is_list())
        continue;
      RecipeValue changed = moves;
      for (size_t i = 0; i < moves.size(); ++i)
      {
        if (!moves[i].is_list())
          continue;
        RecipeValue move = moves[i];
        if (!entry_of(move, "smc_adaptor").is_null())
          move.erase("smc_adaptor");
        if (entry_of(move, "m_elements").is_list() && !entry_of(move["m_elements"], "smc_adapt").is_null())
        {
          RecipeValue elements = move["m_elements"];
          elements.erase("smc_adapt");
          move.set("m_elements", elements);
        }
        if (move.identity() != moves[i].identity())
        {
          changed.replace(i, move);
          ignored = true;
        }
      }
      if (changed.identity() != moves.identity())
        this->recipe().set(kind, changed);
    }
    if (ignored)
      this->message(this->who() + ": smc_adapt = ... is ignored: it learns from the particles of SMC, and a few chains' starting points are not enough. "
                    "The moves keep the settings written in the file" +
                    (this->who() == "MCMC" ? ". To tune a move as its chain runs, use adapt = ..., such as adapt = scaled_am()." : "."));
  }

  // Whether some part of the recipe, an imported file's among them, has this entry, true
  static bool notes(const RecipeValue &x, const char *entry)
  {
    if (!x.is_list())
      return false;
    const RecipeValue &value = entry_of(x, entry);
    if ((value.kind() == RecipeValue::Kind::Logical) && (value.size() == 1) && (value.ints()[0] == 1))
      return true;
    for (size_t i = 0; i < x.size(); ++i)
      if (notes(x[i], entry))
        return true;
    return false;
  }

  // A new run starts: its notes are given once each. The number of threads is passed on even
  // when parallel is false: an inner particle filter may be asked to run in parallel.
  void prepare_threads(bool parallel)
  {
    reset_informs();
    this->recipe().set("number_of_threads", RecipeValue(int(this->request.number_of_threads)));
    if (!parallel)
      return;
    if (notes(this->request.recipe, "uses_r_functions"))
      ilike::stop("parallel = TRUE needs a model written in C++ (or with ilike:: built-in functions): this model has functions written in R, "
                  "Python or Julia, or R expressions, which cannot be called from parallel threads.");
    if (notes(this->request.recipe, "cpp_draws_in_r"))
      this->warning("parallel = TRUE: this model's C++ draws from R's random number generator (such as R::rnorm, or arma::randn), which is not safe "
                    "to use from several threads, and the results may differ between runs with the same seed. Draw from the generator that ilike "
                    "gives the function instead, as in rnorm(rng, 0.0, 1.0).");
  }

  // The variables to write (all of them, if store is null)
  void store_variables(const RecipeValue &store)
  {
    if (store.is_null())
      return;
    std::vector<std::string> names;
    bool good = true;
    auto take = [&](const RecipeValue &x) {
      if (!x.is_string())
        good = false;
      else
        for (const std::string &name : x.strings())
        {
          good = good && !name.empty() && (name != "NA");
          if (std::find(names.begin(), names.end(), name) == names.end())
            names.push_back(name);
        }
    };
    if (store.is_list())
      for (size_t i = 0; i < store.size(); ++i)
        take(store[i]);
    else
      take(store);
    if (!good || names.empty())
      ilike::stop("store is a vector of the names of variables to write (store = c(\"theta\", \"beta\")).");
    const RecipeValue &padded = entry_of(this->recipe(), "padded_variables"), &indicators = entry_of(this->recipe(), "padded_indicators");
    auto stored = [&](const std::string &name) { return std::find(names.begin(), names.end(), name) != names.end(); };
    for (size_t i = 0; padded.is_string() && indicators.is_string() && (i < std::min(padded.size(), indicators.size())); ++i)
    {
      const std::string variable = padded.strings()[i], indicator = indicators.strings()[i];
      if (stored(variable) && !stored(indicator))
        ilike::stop("store: " + variable + " is stored padded to the largest value of " + indicator + ", so " + indicator +
                    " must be stored too (the entries beyond its value are marked missing when loading).");
    }
    this->recipe().set("store_variables", RecipeValue(names));
  }

  void make_folder(const Options &options)
  {
    const RecipeValue &path = options["results_path"];
    this->output.folder.reset(new ResultsFolder(options.text("results_name"), path.is_null() ? "." : options.text("results_path"),
                                                this->front_end.may_replace));
  }

  double settle_seed(const RecipeValue &given)
  {
    if (!given.is_null() && (!given.is_numeric() || (given.kind() == RecipeValue::Kind::Logical) || (given.size() != 1) || !std::isfinite(given.as_double())))
      ilike::stop("seed is one whole number.");
    const double seed = given.is_null() ? double(default_seed()) : given.as_double();
    if (this->front_end.seed_chosen)
      this->front_end.seed_chosen(seed);
    return seed;
  }
};

// The proposal parameters of the user's C++ proposals: the numeric constants that its C++
// mentions (an adapted one starts at its value here; the target reads the value given, which
// adaptation does not change). Made when the run starts, and not while it is prepared: long
// constants are then not held once more while the front end tells the model of them.
Parameters proposal_parameters(const RecipeValue &constants, const RecipeValue &recipe)
{
  Parameters output;
  const RecipeValue &read = entry_of(entry_of(recipe, "cpp_constants"), "names");
  for (size_t i = 0; read.is_string() && (i < constants.size()); ++i)
    if (constants[i].is_numeric() && !constants.name_of(i).empty())
      for (const std::string &name : read.strings())
        if (name == constants.name_of(i))
        {
          const RecipeValue &value = constants[i];
          if (value.is_matrix())
            output[name] = value.matrix();
          else if (value.kind() == RecipeValue::Kind::Real) // (copied once: it may be long)
            output[name] = arma::mat(value.reals().data(), value.size(), value.size() == 0 ? 0 : 1);
          else
            output[name] = value.as_matrix();
          break;
        }
  return output;
}

RecipeValue method_with(const std::string &name, const std::string &value)
{
  RecipeValue method = RecipeValue::list();
  method.push_back(name, "method");
  method.push_back(RecipeValue::list({value}), "values");
  return method;
}

// ---- the entry points

void prepare_mcmc(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  const RecipeValue settings = p.output.prepared.settings, &estimator = entry_of(settings, "estimator");
  // estimator = unbiased(...): pairs of coupled chains
  if (estimator.is_list() && entry_of(estimator, "type").is_string() && (estimator["type"].as_string() == "unbiased"))
    ilike::stop("MCMC: this algorithm has estimator = unbiased(...), for pairs of coupled chains: run it with unbiased_MCMC().");
  // saem(...) and pgd(...) update parameters from a population of chains
  for (const std::string kind : {"saem", "pgd"})
    if (!entry_of(p.recipe(), kind.c_str()).is_null())
      ilike::stop("MCMC: this algorithm has " + kind + "(...), which maximises over its variables using a population of particles: "
                  "run it with maximise(..., initial_values = ...).");
  p.note_what_is_read();
  Options options(p.request, settings, false);

  const RecipeValue &check_chains = options["check_chains"];
  if ((check_chains.kind() != RecipeValue::Kind::Logical) || (check_chains.size() != 1) || (check_chains.ints()[0] == missing_integer))
    ilike::stop("check_chains must be TRUE or FALSE.");
  if (check_chains.as_bool() && options.text("results_name").empty())
    ilike::stop("MCMC: check_chains = TRUE reads the results back, so it needs a results_name.");
  p.ignore_smc_adapt();
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  RecipeValue &recipe = p.recipe();
  recipe.set("show_progress", options.is_true("progress"));
  recipe.set("progress_counts_iterations", true);
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  p.store_variables(options["store"]);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  RecipeValue termination = p.method("mcmc_termination");
  if (termination.is_null())
  {
    p.message("No MCMC termination method provided: using default of 10^5 iterations.");
    termination = method_with("iterations", "1e+05");
  }
  double number_of_chains = options.number("number_of_chains");
  const StartingValues start = p.front_end.starting_values ? p.front_end.starting_values(seed) : StartingValues();
  const bool started = start.values.is_list() && (start.values.size() > 0);
  if (!started)
  {
    // the chains start at independent draws from the section's proposal, or from the prior if it has none
    if (number_of_chains < 1.0)
      ilike::stop("number_of_chains must be at least 1.");
  }
  else
  {
    if (double(start.values.size()) != number_of_chains)
    {
      p.message("Initial values provided: number of chains determined by the number of initial values.");
      number_of_chains = double(start.values.size());
    }
    check_initial_values(start.values, entry_of(recipe, "declarations"), p.output.prepared.constants);
  }
  RecipeValue weights = p.method("mcmc_weights");
  if (weights.is_null())
    weights = RecipeValue::list();

  recipe.set("check_factor_index", options.flag("check_factor_index"));
  // bernoulli_factory factors (likelihoods known only as coin flips) are used by the moves of
  // chains alone; other algorithms refuse them
  recipe.set("ilike_bernoulli_factory_allowed", true);
  // surrogate factors (outside the target) are read only by the moves' screens (delayed
  // acceptance); other algorithms refuse them
  recipe.set("ilike_surrogates_allowed", true);
  // surrogates fitted(lik, variables) are refit along each chain (at iterations 2^k; only during
  // burn-in when there is one): not with parallel chains, which would share one fit
  recipe.set("ilike_fit_along_chain", true);
  // a screened move refreshes its estimated surrogates unless refresh = FALSE is given: an
  // estimate that can be 0 otherwise makes the chain target a reweighted posterior
  recipe.set("ilike_refresh_by_default", true);
  const RecipeValue &factors = entry_of(recipe, "factor");
  for (size_t i = 0; parallel && factors.is_list() && (i < factors.size()); ++i)
    if (factors[i].is_list() && !entry_of(factors[i], "fitted_surrogate").is_null())
      ilike::stop("MCMC: a surrogate fitted along the chains (fitted(...)) is not available with parallel = TRUE.");
  const double thin = options.whole("thin", 1.0, "thin must be a positive whole number.");
  const double burn_in = options.whole("burn_in", 0.0, "burn_in must be a whole number, 0 or more.");
  recipe.set("mcmc_thin", int(thin));
  recipe.set("mcmc_burn_in", int(burn_in));

  options.set("number_of_chains", number_of_chains);
  options.set("termination", termination);
  options.set("weights", weights);
  p.output.options = options.all();
  p.output.run = [recipe, constants = p.output.prepared.constants, started, points = start.points, termination,
                  weights, chains = size_t(number_of_chains), parallel, grain_size = options.count("grain_size"),
                  prefix = p.output.folder->prefix(), seed]() {
    do_mcmc(recipe, constants, proposal_parameters(constants, recipe), started, points, termination, weights, chains, parallel, grain_size, prefix, size_t(seed));
    return RecipeValue();
  };
}

void prepare_importance_sampling(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  p.warn_flat_evidence();
  p.note_what_is_read();
  const Options options(p.request, p.output.prepared.settings, false);
  RecipeValue &recipe = p.recipe();
  const RecipeValue held = entry_of(recipe, "held_values");
  const bool holds = held.is_list() && (held.size() > 0);

  // adaptive importance sampling
  const double iterations = options.whole("iterations", 1.0, "iterations is a whole number of at least 1.");
  const std::string adapt = options.text("adapt");
  if (iterations > 1.0)
  {
    if ((adapt != "means") && (adapt != "amis"))
      ilike::stop("iterations > 1 needs adapt = \"means\" (the components' means move) or \"amis\" (adaptive multiple importance sampling).");
    if (holds)
      ilike::stop("iterations > 1 is not written yet with held values.");
    recipe.set("is_iterations", iterations);
    recipe.set("is_adapt", adapt);
  }
  else if (adapt != "none")
    ilike::stop("adapt needs iterations > 1 (the number of runs).");

  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  recipe.set("show_progress", options.is_true("progress"));
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  p.store_variables(options["store"]);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  p.output.options = options.all();
  p.output.run = [recipe, constants = p.output.prepared.constants, holds, held_values = p.front_end.held_values,
                  points = options.count("number_of_importance_points"), parallel, grain_size = options.count("grain_size"),
                  prefix = p.output.folder->prefix(), seed]() {
    if (!holds)
      return do_importance_sampler(recipe, constants, proposal_parameters(constants, recipe), points, parallel, grain_size, prefix, size_t(seed));
    return do_importance_sampler_with_fixed_params(recipe, constants, proposal_parameters(constants, recipe), held_values, points, parallel, grain_size, prefix, size_t(seed));
  };
}

void prepare_evaluation(Preparation &p)
{
  reset_informs();
  // (one point is evaluated, on one thread. In an algorithm section grain_size is the
  // algorithm's, and is left to it without a message)
  if (p.request.options.contains("grain_size"))
    p.warning("evaluate_log: grain_size has no effect (one point is evaluated, on one thread).");
  if (!p.prepare_the_recipe())
    return;
  // the section's settings that evaluation has (the seed) are taken; the rest are its algorithm's
  const Options options(p.request, p.output.prepared.settings, true);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);
  if (!options["index"].is_numeric())
    ilike::stop("evaluate_log: index holds the numbers of factors, from 1.");
  p.output.options = options.all();
  p.output.run = [recipe = p.recipe(), constants = p.output.prepared.constants, parameters = p.front_end.parameters,
                  index = options["index"].as_ints(), prefix = p.output.folder->prefix(), seed]() {
    double sign = 0.0;
    RecipeValue result = RecipeValue::list();
    result.push_back(do_evaluate_log(recipe, constants, proposal_parameters(constants, recipe), parameters ? parameters() : Parameters(), index, prefix, size_t(seed), sign), "value");
    if (sign != 0.0)
      result.push_back(sign, "sign");
    return result;
  };
}

}

std::unique_ptr<PreparedRun> prepare_run(const RunRequest &request, const FrontEnd &front_end, std::vector<Told> &told)
{
  std::unique_ptr<PreparedRun> output(new PreparedRun);
  Preparation preparation = {request, front_end, told, *output};
  if (request.entry == "MCMC")
    prepare_mcmc(preparation);
  else if (request.entry == "IS")
    prepare_importance_sampling(preparation);
  else if (request.entry == "evaluate_log")
    prepare_evaluation(preparation);
  else
    ilike::stop("There is no run called " + request.entry + ".");
  return output;
}

}
