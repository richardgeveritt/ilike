#include "runs.h"
#include "entry_points.h"
#include "hooks.h"
#include "smc_mcmc_move.h" // (AdaptationRecord)
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>

namespace ilike
{

PreparedRun::PreparedRun() {}
PreparedRun::~PreparedRun() {}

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
    for (const std::string &name : this->given.names())
    {
      const std::vector<EntryOption> &known = entry_point(this->who).options;
      if (std::none_of(known.begin(), known.end(), [&](const EntryOption &o) { return o.name == name; }))
        ilike::stop(this->who + " has no option called " + name + ".");
    }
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
  // a number of steps kept in memory: at least one. (More than a run has are as good as all of
  // them; very large numbers, for which the engine cannot make room, end the program.)
  size_t steps(const char *name) const
  {
    const size_t value = this->count(name);
    if (value == 0)
      ilike::stop(this->who + ": " + name + " is at least 1.");
    return std::min(value, size_t(1000000));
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

  // The SMC sequences of the section, as calls of built-in functions: {sequences: [{builtin, arguments}, ...]}.
  // The variable is a text; another argument that is one is a constant's name. Null if there are none.
  RecipeValue sequences(const std::string &name)
  {
    // (of a recipe in the old format, whose arguments are expressions of R: R has evaluated them)
    if (!entry_of(this->recipe(), "ilike_evaluated_sequences").is_null())
      return entry_of(this->recipe()["ilike_evaluated_sequences"], name.c_str());
    RecipeValue found = RecipeValue::list();
    const RecipeValue &methods = entry_of(this->recipe(), "method"), &constants = this->output.prepared.constants;
    for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
    {
      if (!methods[i].contains(name))
        continue;
      const RecipeValue &block = methods[i][name];
      if (!block.contains("type") || !block.contains("variables") || !block.contains("parameters"))
        continue;
      RecipeValue arguments = RecipeValue::list();
      const RecipeValue &variable = block["variables"], &given = block["parameters"];
      if (!variable.is_string() || (variable.size() != 1) || !variable.as_string().empty())
        arguments.push_back(variable);
      for (size_t k = 0; k < given.size(); ++k)
      {
        const std::string &argument = given.name_of(k);
        if (!given[k].is_string() || (given[k].size() != 1))
        {
          arguments.push_back(given[k], argument);
          continue;
        }
        const std::string text = given[k].as_string();
        if (text.empty())
          continue;
        const RecipeValue &constant = entry_of(constants, text.c_str());
        if (constant.is_null() && argument.empty())
          ilike::stop(name + " ilike::" + block["type"].as_string() + ": " + text + " uses " + text + ", which is not a run-time constant (in constants).");
        arguments.push_back(constant.is_null() ? given[k] : constant, argument);
      }
      RecipeValue sequence = RecipeValue::list();
      sequence.push_back(block["type"], "builtin");
      sequence.push_back(arguments, "arguments");
      found.push_back(sequence);
    }
    if (found.size() == 0)
      return RecipeValue();
    RecipeValue output = RecipeValue::list();
    output.push_back(found, "sequences");
    return output;
  }

  // With no sequence given: anneal from the prior (power 0) to the posterior (power 1) in one step.
  // The power is a variable called power, set in every particle, so a model with a variable of that
  // name has to give it another (its variable would be held at the power, and the evidence be wrong).
  RecipeValue default_annealing()
  {
    const RecipeValue &taken = entry_of(this->recipe(), "power_is_a_variable");
    if ((taken.kind() == RecipeValue::Kind::Logical) && (taken.size() == 1) && taken.as_bool())
      ilike::stop("The algorithm section has no sequence, so the likelihood's power is called power, which is also a variable of this model. "
                  "Give the power another name in the section, for example sequence = annealing(beta, [0, 1]).");
    RecipeValue sequence = RecipeValue::list(), output = RecipeValue::list();
    sequence.push_back("annealing", "builtin");
    sequence.push_back(RecipeValue::list({"power", std::vector<double>{0.0, 1.0}}), "arguments");
    output.push_back(RecipeValue::list({sequence}), "sequences");
    return output;
  }

  // The target and the sequence of an SMC sampler, with their defaults
  void smc_target_default(RecipeValue &target)
  {
    if (!target.is_null())
      return;
    this->message("No method set for adaptive sequence of target distributions in SMC: defaulting to moving directly from one distribution to another.");
    target = RecipeValue::list();
    target.push_back("positive", "method");
  }
  RecipeValue smc_sequence()
  {
    const RecipeValue sequence = this->sequences("smc_sequence");
    if (!sequence.is_null())
      return sequence;
    this->message("No SMC sequence set. Defaulting to importance sampling with prior as proposal.");
    return this->default_annealing();
  }
  RecipeValue method_or_none(const std::string &name)
  {
    const RecipeValue found = this->method(name);
    return found.is_null() ? RecipeValue::list() : found;
  }

  // an improper flat prior: the evidence has no meaning on its own
  void warn_flat_evidence(const std::string &who)
  {
    const RecipeValue &flat = entry_of(this->request.recipe, "flat_priors");
    if (!flat.is_string() || (flat.size() == 0))
      return;
    std::string names;
    for (const std::string &name : flat.strings())
      names += (names.empty() ? "" : ", ") + name;
    this->warning(who + ": the flat prior of " + names + " is improper, so the evidence is defined only up to a constant factor: "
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

// The values of variables in a list, as the engine takes them
Parameters parameters_of(const RecipeValue &values)
{
  Parameters output;
  for (size_t i = 0; values.is_list() && (i < values.size()); ++i)
  {
    const RecipeValue &value = values[i];
    if (!value.is_numeric())
      ilike::stop("The value of " + values.name_of(i) + " is not numeric.");
    output[values.name_of(i)] = value.as_matrix();
  }
  return output;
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
  p.output.runner = [recipe, constants = p.output.prepared.constants, started, points = start.points, termination,
                  weights, chains = size_t(number_of_chains), parallel, grain_size = options.count("grain_size"),
                  prefix = p.output.folder->prefix(), seed](const RecipeValue &) {
    do_mcmc(recipe, constants, proposal_parameters(constants, recipe), started, points, termination, weights, chains, parallel, grain_size, prefix, size_t(seed));
    return RecipeValue();
  };
}

void prepare_importance_sampling(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  p.warn_flat_evidence("IS");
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
  p.output.runner = [recipe, constants = p.output.prepared.constants, holds, held_values = p.front_end.held_values,
                  points = options.count("number_of_importance_points"), parallel, grain_size = options.count("grain_size"),
                  prefix = p.output.folder->prefix(), seed](const RecipeValue &) {
    if (!holds)
      return do_importance_sampler(recipe, constants, proposal_parameters(constants, recipe), points, parallel, grain_size, prefix, size_t(seed));
    return do_importance_sampler_with_fixed_params(recipe, constants, proposal_parameters(constants, recipe), held_values, points, parallel, grain_size, prefix, size_t(seed));
  };
}

// tree = node(...) in the section: divide-and-conquer SMC
RecipeValue tree_of(const RecipeValue &recipe)
{
  const RecipeValue &methods = entry_of(recipe, "method");
  for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
    if (methods[i].contains("dc_tree"))
      return methods[i]["dc_tree"];
  return RecipeValue();
}

// An SMC sampler with MCMC moves, or a tree of them: all that the engine is given, some of which may
// be different from one run to the next
struct SmcRun
{
  RecipeValue recipe, constants, termination, weights, sequence, target, smc_termination;
  size_t particles = 0, iterations_to_store = 0, grain_size = 0;
  bool write_each = true, parallel = false, tree = false;
  std::string prefix;
  double seed = 0.0;
  std::function<std::vector<Parameters>()> continue_particles;

  void change(const RecipeValue &changes)
  {
    const RecipeValue &entries = entry_of(changes, "recipe");
    for (size_t i = 0; entries.is_list() && (i < entries.size()); ++i)
      this->recipe.set(entries.name_of(i), entries[i]);
    auto take = [&](const char *name, RecipeValue &value) { if (changes.contains(name)) value = changes[name]; };
    take("sequence", this->sequence);
    take("target", this->target);
    take("smc_termination", this->smc_termination);
    if (changes.contains("prefix"))
      this->prefix = changes["prefix"].as_string();
    if (changes.contains("add_to_seed"))
      this->seed += changes["add_to_seed"].as_double();
  }

  RecipeValue run(std::unique_ptr<AdaptationRecord> &record) const
  {
    const Parameters proposal = proposal_parameters(this->constants, this->recipe);
    if (this->tree)
      return do_dc_smc(this->recipe, this->constants, proposal, this->particles, this->termination, this->weights, this->sequence, this->target,
                       this->iterations_to_store, this->parallel, this->grain_size, this->prefix, size_t(this->seed));
    return do_smc_mcmc_move(
        this->recipe, this->constants, proposal, this->particles, this->termination, this->weights, this->sequence, this->target,
        this->smc_termination, this->iterations_to_store, this->write_each, this->parallel, this->grain_size, this->prefix, size_t(this->seed),
        [this](const std::string &kind) { return parameters_of(entry_of(this->recipe[kind], "start")); },
        [this]() { return this->continue_particles ? this->continue_particles() : std::vector<Parameters>(); }, record);
  }
};

// adapt = ... on a move of SMC: refused, since it does not leave the target unchanged
void refuse_chain_adaptation(const RecipeValue &recipe)
{
  for (const std::string kind : {"m", "mh", "imh"})
  {
    const RecipeValue &moves = entry_of(recipe, (kind + "_proposal").c_str());
    for (size_t i = 0; moves.is_list() && (i < moves.size()); ++i)
    {
      const RecipeValue &move = moves[i];
      if (move.is_list() && (move.contains(kind + "_adaptor") || move.contains(kind + "_adaptors") || move.contains("adapt_" + kind + "_proposal") ||
                             !entry_of(entry_of(move, (kind + "_elements").c_str()), "adapt").is_null()))
        ilike::stop("adapt = ... on a move of SMC is not available: each particle's chain adapts from the beginning again at every step of the sequence, "
                    "from the few states it visits there, and while it adapts it does not leave the target unchanged, so the estimate of the evidence is "
                    "wrong, however many particles there are. Use smc_adapt = ... (such as gaussian()), which sets the move from all the particles before "
                    "the step. adapt = ... is for MCMC(), which runs this section as it is.");
    }
  }
}

// whether a move is adapted to the particles
bool moves_use_particles(const RecipeValue &recipe)
{
  for (const char *kind : {"m_proposal", "mh_proposal", "imh_proposal", "unadjusted_proposal"})
  {
    const RecipeValue &moves = entry_of(recipe, kind);
    for (size_t i = 0; moves.is_list() && (i < moves.size()); ++i)
      if (!entry_of(moves[i], "smc_adaptor").is_null() || !entry_of(entry_of(moves[i], "m_elements"), "smc_adapt").is_null())
        return true;
  }
  return false;
}

void prepare_smc_with_mcmc(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  p.warn_flat_evidence("SMC_with_MCMC");
  p.note_what_is_read();
  Options options(p.request, p.output.prepared.settings, false);
  const RecipeValue &weighting = options["weighting"];
  if (!weighting.is_null() && (options.text("weighting") != "invariant"))
    ilike::stop("SMC_with_MCMC: weighting = " + options.text("weighting") + " is not SMC with MCMC moves (weighting = invariant); run it with SMC().");

  RecipeValue &recipe = p.recipe();
  SmcRun run;
  // divide-and-conquer SMC: each node an SMC with MCMC moves, run from its children's populations
  const RecipeValue tree = tree_of(recipe);
  run.tree = !tree.is_null();
  const std::string estimator = options.text("estimator");
  const bool unbiased = options.is_true("unbiased");
  const double waste_free_chains = options.number("waste_free_chains");
  const RecipeValue &rounds = options["rounds"]; // (checked by the front end, which makes them)
  const bool one_round = rounds.is_numeric() && (rounds.size() == 1) && (rounds.as_double() == 1.0);
  if (run.tree)
  {
    recipe.set("dc_tree", tree);
    const std::string start = "SMC with tree = ...: ";
    if (unbiased || (estimator != "product"))
      ilike::stop(start + "the evidence is the product of the nodes' estimates (unbiased = TRUE and other estimators are not available).");
    if (waste_free_chains > 0.0)
      ilike::stop(start + "waste-free SMC is not available with a tree yet.");
    if (options.number("initial_points") != 0.0)
      ilike::stop(start + "initial_points is not available with a tree (each node draws its own first points).");
    if (options.is_true("move_only_after_resampling"))
      ilike::stop(start + "move_only_after_resampling is not available with a tree yet.");
    if (!p.method("smc_termination").is_null())
      ilike::stop(start + "each node runs its annealing to the end; termination = ... is not available.");
    // (each node starts from its own prior or its own proposal)
    if (!entry_of(recipe, "is_proposal").is_null())
      ilike::stop(start + "a proposal belongs to a node, node(..., proposal = ...); the section's proposal (or the proposal argument) is not used with a tree.");
  }

  run.parallel = options.flag("parallel");
  p.prepare_threads(run.parallel);
  // surrogate factors (outside the target) are read only by the moves' screens (delayed acceptance);
  // the sampler evaluates them in its first generation, and the moves keep them up to date
  recipe.set("ilike_surrogates_allowed", true);
  // smc_adapt = pass(eps, A): a screen's tolerance chosen from the particles
  recipe.set("ilike_pass_allowed", true);
  recipe.set("show_progress", options.is_true("progress"));
  // the sequence variable's value at each step, in the result's "schedule" (with "cess" and "barrier"):
  // another run can reuse it as a fixed schedule
  if (options.is_true("record_schedule"))
    recipe.set("record_schedule", true);
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  p.store_variables(options["store"]);
  recipe.set("waste_free_chains", waste_free_chains);
  run.particles = options.count("number_of_particles");
  run.grain_size = options.count("grain_size");
  // waste-free chunks count chains, each of N/M states: by default about 64 particles' worth of chains,
  // as in standard SMC (64 chains would put M <= 64 long chains in one chunk, on one thread). The first
  // generation and the reweighting keep chunks of grain_size particles. (More chains than particles are
  // refused by the engine.)
  if ((waste_free_chains > 0.0) && !options.in_call("grain_size") && !p.output.prepared.settings.contains("grain_size"))
    recipe.set("waste_free_chunk_size", std::max(1.0, std::ceil(double(run.grain_size) * waste_free_chains / double(run.particles))));
  // the first generation from A points, each copied
  const double initial_points = options.whole("initial_points", 0.0, "initial_points must be 0 or a positive whole number.");
  if (initial_points > 0.0)
  {
    if (std::fmod(double(run.particles), initial_points) != 0.0)
      ilike::stop("initial_points (" + number_text(initial_points) + ") must divide number_of_particles (" + number_text(double(run.particles)) + ").");
    recipe.set("initial_points", initial_points);
  }
  // move only at the steps with resampling (as in SMC^2)
  recipe.set("move_only_after_resampling", options.is_true("move_only_after_resampling"));
  p.make_folder(options);
  run.seed = p.settle_seed(options["seed"]);

  run.termination = p.method("mcmc_termination");
  if (run.termination.is_null())
  {
    p.message("No MCMC termination method provided: using default of 1 iteration.");
    run.termination = method_with("iterations", "1");
  }
  run.target = p.method("adaptive_target");
  // one particle (simulated annealing): its effective sample size is always 1, so an adaptive target
  // cannot place the next target
  if (!run.target.is_null() && (run.particles == 1))
    ilike::stop("SMC_with_MCMC: with one particle an adaptive target (target = ...) cannot choose the next target (its effective sample size is always 1): "
                "give a fixed schedule, e.g. annealing(power, [0, 1, 1000], steps = 2000).");
  p.smc_target_default(run.target);
  run.sequence = p.smc_sequence();
  const RecipeValue &sequences = run.sequence["sequences"];
  if ((sequences.size() == 1) && (sequences[0]["builtin"].as_string() == "parameter") && sequences[0]["arguments"].contains("factors"))
    p.output.sequence_to_check = run.sequence;
  for (size_t i = 0; i < sequences.size(); ++i)
    p.output.over_data = p.output.over_data || (sequences[i]["builtin"].as_string() == "data");
  run.smc_termination = p.method_or_none("smc_termination");
  run.weights = p.method_or_none("mcmc_weights");
  recipe.set("check_factor_index", options.flag("check_factor_index"));
  recipe.set("smc_estimator", estimator);
  refuse_chain_adaptation(recipe);

  options.set("weighting", "invariant");
  options.set("unbiased", unbiased);
  options.set("termination", run.termination);
  options.set("weights", run.weights);
  options.set("sequence", run.sequence);
  options.set("target", run.target);
  options.set("smc_termination", run.smc_termination);
  p.output.options = options.all();
  p.output.seed = run.seed;
  if (unbiased || !one_round)
  {
    RecipeValue several = RecipeValue::list();
    for (const char *name : {"unbiased", "rounds", "round_growth", "record_schedule", "waste_free_chains", "number_of_particles", "sequence"})
      several.push_back(p.output.options[name], name);
    several.push_back(run.tree, "tree");
    several.push_back(moves_use_particles(recipe), "adapts");
    p.output.several_runs = several;
  }
  run.iterations_to_store = options.steps("smc_iterations_to_store");
  run.write_each = options.flag("write_to_file_at_each_iteration");
  run.prefix = p.output.folder->prefix();
  run.constants = p.output.prepared.constants;
  run.continue_particles = p.front_end.continue_particles;
  run.recipe = recipe;
  p.output.runner = [run, output = &p.output](const RecipeValue &changes) {
    if (changes.is_null())
      return run.run(output->adaptation_record);
    SmcRun changed = run;
    changed.change(changes);
    return changed.run(output->adaptation_record);
  };
}

void prepare_smc_marginal(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  p.warn_flat_evidence("SMC");
  p.note_what_is_read();
  Options options(p.request, p.output.prepared.settings, false);
  // the two weightings of the kernel sampler
  const std::string weighting = options["weighting"].is_null() ? "marginal" : options.text("weighting");
  if ((weighting != "marginal") && (weighting != "backward"))
    ilike::stop("SMC_marginal: weighting = " + weighting + " is not run by the kernel sampler (marginal or backward); run it with SMC().");
  // the work at each particle that draws nothing (the target, the kernel's gradients and densities,
  // the mixture) in parallel threads
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  RecipeValue &recipe = p.recipe();
  recipe.set("marginal_parallel", parallel);
  const RecipeValue &grain_size = options["grain_size"];
  if (!grain_size.is_numeric() || (grain_size.size() != 1) || !(grain_size.as_double() >= 1.0))
    ilike::stop("SMC_marginal: grain_size is a number of particles, at least 1.");
  recipe.set("marginal_grain_size", grain_size.as_double());
  recipe.set("show_progress", options.is_true("progress"));
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  p.store_variables(options["store"]);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  RecipeValue target = p.method("adaptive_target");
  p.smc_target_default(target);
  const RecipeValue sequence = p.smc_sequence(), smc_termination = p.method_or_none("smc_termination");
  // the rejuvenation moves beside the kernel (weighting = backward): their termination (default one
  // iteration) and weights
  RecipeValue termination = p.method("mcmc_termination");
  if (termination.is_null())
    termination = method_with("iterations", "1");
  const RecipeValue weights = p.method_or_none("mcmc_weights");

  options.set("weighting", weighting);
  options.set("termination", termination);
  options.set("weights", weights);
  options.set("sequence", sequence);
  options.set("target", target);
  options.set("smc_termination", smc_termination);
  options.set("estimator", "product");
  p.output.options = options.all();
  p.output.runner = [recipe, constants = p.output.prepared.constants, particles = options.count("number_of_particles"), sequence, target, smc_termination,
                     to_store = std::max(size_t(2), options.steps("smc_iterations_to_store")), write_each = options.flag("write_to_file_at_each_iteration"),
                     prefix = p.output.folder->prefix(), seed, weighting, termination, weights](const RecipeValue &) {
    return do_smc_marginal(recipe, constants, proposal_parameters(constants, recipe), particles, sequence, target, smc_termination, to_store,
                           write_each, prefix, size_t(seed), weighting, termination, weights);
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
  p.output.runner = [recipe = p.recipe(), constants = p.output.prepared.constants, parameters = p.front_end.parameters,
                  index = options["index"].as_ints(), prefix = p.output.folder->prefix(), seed](const RecipeValue &) {
    double sign = 0.0;
    RecipeValue result = RecipeValue::list();
    result.push_back(do_evaluate_log(recipe, constants, proposal_parameters(constants, recipe), parameters ? parameters() : Parameters(), index, prefix, size_t(seed), sign), "value");
    if (sign != 0.0)
      result.push_back(sign, "sign");
    return result;
  };
}

}

std::string smc_weighting(const RecipeValue &recipe, const std::vector<std::string> &section, const RecipeValue &weighting)
{
  const RecipeValue &language = entry_of(recipe, "language");
  const bool sections = language.is_string() && (language.as_string() == "ilike");
  if (!sections && !section.empty())
    ilike::stop("algorithm: only recipes in the ilike language have named algorithms.");
  const int number = sections ? chosen_section(recipe, section) : -1;
  const RecipeValue &chosen = (number >= 0) ? recipe["algorithms"][number] : nothing;
  std::string found;
  if (!weighting.is_null())
    found = (weighting.is_string() && (weighting.size() == 1)) ? weighting.as_string() : "";
  else if (!entry_of(entry_of(chosen, "settings"), "weighting").is_null())
    found = chosen["settings"]["weighting"].as_string();
  else
    found = (entry_of(chosen, "smc_kernel").is_null() && entry_of(recipe, "smc_kernel").is_null()) ? "invariant" : "marginal";
  // (a tree's nodes are SMC with MCMC moves)
  if ((found != "invariant") && (!tree_of(chosen).is_null() || !tree_of(recipe).is_null()))
    ilike::stop("SMC: with tree = ..., the weighting is each node's: node(..., weighting = " + found + ", kernel = k), k a move of the section of the form "
                "metropolis_hastings(...) (the others are SMC with MCMC moves).");
  if ((found != "invariant") && (found != "marginal") && (found != "backward"))
    ilike::stop("SMC: weighting is \"invariant\", \"backward\" or \"marginal\".");
  return found;
}

std::unique_ptr<PreparedRun> prepare_run(const RunRequest &request, const FrontEnd &front_end, std::vector<Told> &told)
{
  if (request.entry == "SMC")
  {
    // (one of the two samplers below, settled by the weighting)
    const std::string weighting = smc_weighting(request.recipe, request.section, entry_of(request.options, "weighting"));
    RunRequest chosen = request;
    chosen.entry = (weighting == "invariant") ? "SMC_with_MCMC" : "SMC_marginal";
    if (chosen.options.is_null())
      chosen.options = RecipeValue::list();
    chosen.options.set("weighting", weighting);
    return prepare_run(chosen, front_end, told);
  }
  std::unique_ptr<PreparedRun> output(new PreparedRun);
  Preparation preparation = {request, front_end, told, *output};
  if (request.entry == "MCMC")
    prepare_mcmc(preparation);
  else if (request.entry == "IS")
    prepare_importance_sampling(preparation);
  else if (request.entry == "SMC_with_MCMC")
    prepare_smc_with_mcmc(preparation);
  else if (request.entry == "SMC_marginal")
    prepare_smc_marginal(preparation);
  else if (request.entry == "evaluate_log")
    prepare_evaluation(preparation);
  else
    ilike::stop("There is no run called " + request.entry + ".");
  return output;
}

}
