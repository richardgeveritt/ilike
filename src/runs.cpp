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
    const std::vector<EntryOption> &known = entry_point(this->who).options;
    for (size_t i = 0; i < this->given.size(); ++i)
    {
      const std::string &name = this->given.name_of(i);
      if (std::none_of(known.begin(), known.end(), [&](const EntryOption &o) { return o.name == name; }))
        ilike::stop(this->who + " has no option called " + name + ".");
    }
    const std::vector<std::string> names = settings.names();
    const std::vector<std::string> set = names.empty() ? names : options_set_by_section(this->who, names, this->given.names(), ignore_unknown);
    for (const EntryOption &option : known)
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
          if (set[i] == option.name) // (the last, if there are several)
          {
            value = &settings[i];
            this->in_section.push_back(option.name);
          }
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
  // given a value, in the call or in the section
  bool has_been_given(const char *name) const
  {
    return !entry_of(this->given, name).is_null() ||
           (!this->in_call(name) && (std::find(this->in_section.begin(), this->in_section.end(), name) != this->in_section.end()));
  }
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
  // one number, which may be infinite (a limit that is always met)
  double number_or_infinity(const char *name) const
  {
    const RecipeValue &value = (*this)[name];
    if (value.is_numeric() && (value.size() == 1) && std::isinf(value.as_double()))
      return value.as_double();
    return this->number(name);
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
  // a number of things that are made: not infinite
  size_t finite_count(const char *name) const
  {
    this->number(name);
    return this->count(name);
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
  // true or false, and not a number
  bool logical(const char *name, const std::string &message) const
  {
    const RecipeValue &value = (*this)[name];
    if ((value.kind() != RecipeValue::Kind::Logical) || (value.size() != 1) || (value.ints()[0] == missing_integer))
      ilike::stop(message);
    return value.as_bool();
  }
  // a number in an interval, without its ends; the message is the caller's
  double between(const char *name, double lowest, double highest, const std::string &message) const
  {
    const RecipeValue &value = (*this)[name];
    if (!value.is_numeric() || (value.kind() == RecipeValue::Kind::Logical) || (value.size() != 1) ||
        !((value.as_double() > lowest) && (value.as_double() < highest)))
      ilike::stop(message);
    return value.as_double();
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
  std::vector<std::string> missing, in_section;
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
    if (this->request.to_describe)
    {
      this->output.folder.reset(new ResultsFolder());
      return;
    }
    const RecipeValue &path = options["results_path"];
    this->output.folder.reset(new ResultsFolder(options.text("results_name"), path.is_null() ? "." : options.text("results_path"),
                                                this->front_end.may_replace));
  }

  double settle_seed(const RecipeValue &given)
  {
    if (!given.is_null() && (!given.is_numeric() || (given.kind() == RecipeValue::Kind::Logical) || (given.size() != 1) || !std::isfinite(given.as_double())))
      ilike::stop("seed is one whole number.");
    const RecipeValue &new_seed = entry_of(this->request.defaults, "new_seed"); // (for comparisons)
    const double seed = !given.is_null() ? given.as_double() : !new_seed.is_null() ? new_seed.as_double() : double(default_seed());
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

  if (options.logical("check_chains", "check_chains must be TRUE or FALSE.") && options.text("results_name").empty())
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
    p.output.front_end_part = several;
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

// A filter needs a state space model. bridges = B (steps of the state between observations) is the
// particle filter's: the two Kalman filters take one step per observation interval
void check_filter(Preparation &p, const std::string &filter)
{
  if (p.method("ssm").is_null())
    ilike::stop("No ssm provided: " + filter + " failed.");
}
void refuse_bridges(Preparation &p, const std::string &filter)
{
  if (!entry_of(p.recipe(), "bridges").is_null())
    ilike::stop(p.who() + ": bridges is a setting of the particle filter (PF) only; the " + filter + " takes one step of the transition per observation "
                "interval (ssm(..., predictions_per_update = ...) sets how many predictions it makes between updates).");
}

void prepare_particle_filter(Preparation &p)
{
  if (!p.prepare_the_recipe())
    return;
  p.note_what_is_read();
  const Options options(p.request, p.output.prepared.settings, false);
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  RecipeValue &recipe = p.recipe();
  recipe.set("show_progress", options.is_true("progress"));
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  recipe.set("pf_random_numbers", options.text("random_numbers")); // (sequential quasi-Monte Carlo when "rqmc")
  recipe.set("pf_scramble", options.text("scramble"));
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);
  check_filter(p, "particle filter");

  p.output.options = options.all();
  p.output.runner = [recipe, constants = p.output.prepared.constants, particles = options.finite_count("number_of_particles"),
                     to_store = options.steps("smc_iterations_to_store"), write_each = options.flag("write_to_file_at_each_iteration"), parallel,
                     grain_size = options.count("grain_size"), prefix = p.output.folder->prefix(), seed](const RecipeValue &) {
    return do_particle_filter(recipe, constants, proposal_parameters(constants, recipe), particles, to_store, write_each, parallel, grain_size, prefix, size_t(seed));
  };
}

RecipeValue one_value(double value)
{
  RecipeValue result = RecipeValue::list();
  result.push_back(value, "value");
  return result;
}

void prepare_kalman_filter(Preparation &p)
{
  reset_informs();
  if (!p.prepare_the_recipe())
    return;
  p.note_what_is_read();
  const Options options(p.request, p.output.prepared.settings, false);
  refuse_bridges(p, "Kalman filter");
  p.make_folder(options);
  check_filter(p, "Kalman filter");

  p.output.options = options.all();
  p.output.runner = [recipe = p.recipe(), constants = p.output.prepared.constants, to_store = options.steps("kf_iterations_to_store"),
                     write_each = options.flag("write_to_file_at_each_iteration"), prefix = p.output.folder->prefix(),
                     steady_state = options.number_or_infinity("steady_state")](const RecipeValue &) {
    return one_value(do_kalman_filter(recipe, constants, proposal_parameters(constants, recipe), to_store, write_each, prefix, steady_state));
  };
}

void prepare_ensemble_kalman_filter(Preparation &p)
{
  PreparationOptions allowed;
  allowed.likelihood_allowed = true;
  if (!p.prepare_the_recipe(allowed))
    return;
  p.note_what_is_read();
  const Options options(p.request, p.output.prepared.settings, false);
  refuse_bridges(p, "ensemble Kalman filter");
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);
  RecipeValue &recipe = p.recipe();
  recipe.set("enk_estimator", options.text("estimator")); // (each observation's density)
  recipe.set("enk_random_numbers", options.text("random_numbers"));
  recipe.set("enk_scramble", options.text("scramble"));
  recipe.set("enk_smoother", options.logical("smoother", "EnKF: smoother is TRUE or FALSE."));
  recipe.set("enk_smoother_lag", options.whole("lag", 0.0, "EnKF: lag is a whole number, at least 0 (0: the smoother updates every earlier time)."));
  check_filter(p, "ensemble Kalman filter");

  p.output.options = options.all();
  p.output.runner = [recipe, constants = p.output.prepared.constants, members = options.finite_count("number_of_ensemble_members"),
                     to_store = options.steps("enkf_iterations_to_store"), write_each = options.flag("write_to_file_at_each_iteration"), parallel,
                     grain_size = options.count("grain_size"), prefix = p.output.folder->prefix(), seed,
                     smoothed = p.front_end.smoothed_members](const RecipeValue &) {
    // (with nowhere else to put them, the smoothed members are let go when the run ends)
    std::vector<double> room;
    const ArrayMaker own = [&room](const std::vector<size_t> &sizes, const std::vector<std::string> &) {
      room.resize(sizes[0] * sizes[1] * sizes[2]);
      return room.data();
    };
    return one_value(do_ensemble_kalman_filter(recipe, constants, proposal_parameters(constants, recipe), members, to_store, write_each, parallel,
                                               grain_size, prefix, size_t(seed), smoothed ? smoothed : own));
  };
}

void prepare_ensemble_inversion(Preparation &p)
{
  PreparationOptions allowed;
  allowed.transform_allowed = true;
  allowed.likelihood_allowed = true;
  if (!p.prepare_the_recipe(allowed))
    return;
  p.note_what_is_read();
  Options options(p.request, p.output.prepared.settings, false);
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  RecipeValue termination = p.method("mcmc_termination");
  if (termination.is_null())
  {
    p.message("No MCMC termination method provided: using default of 1 iteration.");
    termination = method_with("iterations", "1");
  }
  RecipeValue target = p.method("adaptive_target");
  if (target.is_null())
  {
    p.message("No method set for adaptive sequence of target distributions in EnK: defaulting to moving directly from one distribution to another.");
    target = RecipeValue::list();
    target.push_back("positive", "method");
  }
  RecipeValue sequence = p.sequences("enk_sequence");
  if (sequence.is_null())
  {
    p.message("No EnK sequence set. Defaulting to moving directly from prior to posterior.");
    sequence = p.default_annealing();
  }
  const RecipeValue enk_termination = p.method_or_none("enk_termination"), weights = p.method_or_none("mcmc_weights");
  const std::string estimator = options.text("estimator"); // (of the evidence)
  RecipeValue &recipe = p.recipe();
  recipe.set("enk_estimator", estimator);

  options.set("termination", termination);
  options.set("weights", weights);
  options.set("sequence", sequence);
  options.set("target", target);
  options.set("enk_termination", enk_termination);
  p.output.options = options.all();
  p.output.runner = [recipe, constants = p.output.prepared.constants, members = options.finite_count("number_of_ensemble_members"), termination, weights, sequence, target,
                     enk_termination, to_store = options.steps("enki_iterations_to_store"), write_each = options.flag("write_to_file_at_each_iteration"), parallel,
                     grain_size = options.count("grain_size"), prefix = p.output.folder->prefix(), seed, estimator](const RecipeValue &) {
    RecipeValue result = one_value(do_enki(recipe, constants, proposal_parameters(constants, recipe), members, termination, weights, sequence, target,
                                           enk_termination, to_store, write_each, parallel, grain_size, prefix, size_t(seed)));
    if (estimator != "product")
      result.push_back(estimator, "estimator");
    return result;
  };
}

// ---- pairs of coupled chains

// Whether two values of a variable are the same, up to rounding (a mean relative difference of 1.5e-8)
bool nearly_equal(const std::vector<double> &a, const std::vector<double> &b)
{
  if (a.size() != b.size())
    return false;
  double size = 0.0, difference = 0.0;
  for (size_t i = 0; i < a.size(); ++i)
    if (a[i] != b[i])
    {
      size += std::abs(a[i]);
      difference += std::abs(a[i] - b[i]);
    }
  const double tolerance = 1.5e-8;
  return (difference == 0.0) || ((size > tolerance) ? (difference / size <= tolerance) : (difference <= tolerance));
}

// The X chains' starting values and the Y chains' must be the same values, in any order across
// pairs. The estimator telescopes: averaged over pairs, E[H] = m_k + sum_j (m_(k + jL) - m'_(k + (j - 1)L)),
// where m_t is the average over pairs of E[h(X_t)] and m'_t that of E[h(Y_t)]. With the same starting
// values m' = m, and the sum is pi(h) exactly; with different ones it is not, and the estimate (and
// the coupling bounds) are biased.
void check_unbiased_starts(const RecipeValue &starts)
{
  std::vector<std::string> keys[2]; // (of the X chains and of the Y chains)
  for (size_t i = 0; i < starts.size(); ++i)
  {
    std::vector<std::string> parts;
    for (size_t k = 0; starts[i].is_list() && (k < starts[i].size()); ++k)
    {
      const RecipeValue &value = starts[i][k];
      std::string part = starts[i].name_of(k) + '\0';
      if (value.is_numeric())
        for (const double number : value.as_doubles())
        {
          const double x = number + 0.0; // (-0 is 0)
          part.append(reinterpret_cast<const char *>(&x), sizeof(x));
        }
      else
        part += value.to_json();
      parts.push_back(part);
    }
    std::sort(parts.begin(), parts.end());
    std::string key;
    for (const std::string &part : parts)
      key += std::to_string(part.size()) + ":" + part;
    keys[i % 2].push_back(key);
  }
  for (std::vector<std::string> &k : keys)
    std::sort(k.begin(), k.end());
  if (keys[0] != keys[1])
    ilike::stop("unbiased_MCMC: the X chains and the Y chains must start from the same values (in any order across pairs), or the "
                "estimate is biased. Give one initial value for every chain; or, to start from draws x_1, ..., x_n of your own, start "
                "the X chain of pair p at x_p and its Y chain at another pair's draw (e.g. x_(p + 1), and x_1 for the last pair).");
}

// A sequence in the section of pairs of chains, which hold its variable at the value that each pair
// starts with (no move changes it). For annealing, the power under a name of its own, and the sequence
// with that name, are returned: the chains are run by the SMC machinery, whose default sequence sets a
// variable called power to 1 in every particle (the power is not a model variable, and is not written).
struct HeldPower
{
  std::string given, name; // (the same value under the two names; empty: there is none)
};
HeldPower hold_the_sequence(Preparation &p, const RecipeValue &starts, size_t pairs)
{
  HeldPower power;
  RecipeValue annealing = p.sequences("smc_sequence");
  if (annealing.is_null())
    return power;
  const RecipeValue sequences = annealing["sequences"];
  std::string kinds;
  for (size_t i = 0; i < sequences.size(); ++i)
    kinds += (i == 0 ? "" : ", ") + sequences[i]["builtin"].as_string();
  auto variable = [&]() { return sequences[0]["arguments"][0].as_string(); };
  if (kinds == "parameter")
  {
    const std::string s = variable();
    bool good = starts.size() > 0;
    for (size_t i = 0; i < starts.size(); ++i)
    {
      const RecipeValue &value = entry_of(starts[i], s.c_str());
      good = good && value.is_numeric() && (value.size() > 0);
      if (good)
        for (const double x : value.as_doubles())
          good = good && std::isfinite(x);
    }
    if (!good)
      ilike::stop("unbiased_MCMC: the section's sequence = parameter(" + s + ", ...) is held at the value each pair starts with: give " + s +
                  " in initial_values (both chains of a pair at the same value).");
    for (size_t i = 0; (starts.size() == 2 * pairs) && (i < pairs); ++i)
      if (!nearly_equal(starts[2 * i][s].as_doubles(), starts[2 * i + 1][s].as_doubles()))
        ilike::stop("unbiased_MCMC: the two chains of pair " + std::to_string(i + 1) + " start at different values of " + s +
                    ", which they hold (no move changes it): give both the same value.");
    return power;
  }
  if ((kinds != "annealing") && (kinds != "tempering"))
    ilike::stop("unbiased_MCMC: the section's sequence is " + kinds + "; unbiased MCMC takes one annealing(power, ..., factors = [...]) sequence, whose factors it "
                "holds at the power each chain starts with (give power in initial_values).");
  power.given = variable();
  bool all = starts.size() > 0;
  for (size_t i = 0; i < starts.size(); ++i)
    all = all && !entry_of(starts[i], power.given.c_str()).is_null();
  if (!all)
    ilike::stop("unbiased_MCMC: the section anneals its factors (sequence = annealing(" + power.given + ", ...)): give the power each chain holds them at in "
                "initial_values (" + power.given + " = ...; both chains of a pair at the same power), or use path_sampling(), which estimates the evidence from "
                "pairs at random powers.");
  for (size_t i = 0; i < starts.size(); ++i)
  {
    const RecipeValue &value = starts[i][power.given];
    if (!value.is_numeric() || (value.kind() == RecipeValue::Kind::Logical) || (value.size() != 1) || !std::isfinite(value.as_double()) || (value.as_double() < 0.0))
      ilike::stop("unbiased_MCMC: " + power.given + " in initial_values is a power, a number 0 or more.");
  }
  power.name = "ilike_unbiased_power";
  RecipeValue sequence = sequences[0], arguments = sequence["arguments"], changed = sequences;
  arguments.replace(0, power.name);
  sequence.set("arguments", arguments);
  changed.replace(0, sequence);
  annealing.set("sequences", changed);
  p.recipe().set("ilike_held_annealing", annealing);
  return power;
}

void prepare_unbiased_mcmc(Preparation &p)
{
  const std::string who = "unbiased_MCMC: ";
  if (!p.prepare_the_recipe())
    return;
  p.note_what_is_read();
  // estimator = unbiased(burn_in = k, length = l, lag = L) in the section: its arguments come
  // before the section's other lines, which replace them
  const RecipeValue of_section = p.output.prepared.settings, &estimator = entry_of(of_section, "estimator");
  RecipeValue settings = RecipeValue::list();
  if (!estimator.is_null())
  {
    const RecipeValue &type = entry_of(estimator, "type");
    if (!type.is_string() || (type.size() != 1) || (type.as_string() != "unbiased"))
      ilike::stop(who + "the section's estimator is not unbiased(burn_in = k, length = l, lag = L).");
    for (const char *name : {"burn_in", "length", "lag", "cap"})
      if (!entry_of(estimator, name).is_null())
        settings.push_back(estimator[name], name);
  }
  for (size_t i = 0; i < of_section.size(); ++i)
    if (of_section.name_of(i) != "estimator")
      settings.push_back(of_section[i], of_section.name_of(i));
  Options options(p.request, settings, false);

  auto whole = [&](const char *name, int lowest) {
    const double value = options.whole(name, lowest, who + name + " is a whole number, " + std::to_string(lowest) + " or more.");
    if (value > double(std::numeric_limits<int>::max()))
      ilike::stop(who + name + " is too large.");
    options.set(name, int(value));
    return int(value);
  };
  const int pairs = whole("pairs", 1), burn_in = whole("burn_in", 0);
  if (options["length"].is_null())
    options.set("length", burn_in);
  const int length = whole("length", 0), lag = whole("lag", 1);
  if (length < burn_in)
    ilike::stop(who + "length is at least burn_in.");
  int cap = 0; // (none)
  if (!options["cap"].is_null())
  {
    cap = whole("cap", 1);
    if ((cap < length) || (cap <= lag))
      ilike::stop(who + "cap is at least length and more than lag.");
  }
  const StartingValues start = p.front_end.starting_values ? p.front_end.starting_values(0.0) : StartingValues();
  RecipeValue starts = start.values.is_list() ? start.values : RecipeValue::list();
  // a budget: each of `workers` workers runs pairs one after another until their cost reaches it
  const bool budgeted = !options["budget"].is_null();
  if (budgeted || !options["workers"].is_null())
  {
    if (!budgeted || options["workers"].is_null())
      ilike::stop(who + "budget and workers go together: each worker runs pairs until their total cost reaches the budget.");
    options.between("budget", 0.0, std::numeric_limits<double>::infinity(),
                    who + "budget is a positive number (a total cost: steps of one chain's kernel, a coupled step counting as two).");
    whole("workers", 1);
    // (a budget in the call replaces the file's pairs; pairs and a budget from the same place are refused)
    if (options.has_been_given("pairs") && (options.in_call("pairs") || !options.in_call("budget")))
      ilike::stop(who + "with a budget the number of pairs is not fixed: give pairs, or budget and workers, not both.");
    if (cap > 0)
      ilike::stop(who + "a cap cannot go with a budget (a pair that would end past its worker's budget is stopped and left out already): remove the cap.");
    if (starts.size() > 1)
      ilike::stop(who + "with a budget the number of pairs is not known in advance, so initial_values is one initial value (for every chain).");
  }

  const HeldPower power = hold_the_sequence(p, starts, size_t(pairs));
  if (!power.name.empty())
    for (size_t i = 0; i < starts.size(); ++i)
    {
      RecipeValue values = starts[i];
      const RecipeValue value = values[power.given];
      values.erase(power.given);
      values.set(power.name, value);
      starts.replace(i, values);
    }
  RecipeValue &recipe = p.recipe();
  // a meeting at time 1 possible: both chains start from the move's independent proposal, and X's
  // first proposal is Y_0. (The variables that the move draws are drawn from its proposal at the
  // start; the starting values give the others, which should be the same in every chain.)
  if (options.logical("tau_one", who + "tau_one is TRUE or FALSE."))
    recipe.set("ilike_tau_one", true);
  if (!p.method("mcmc_termination").is_null())
    ilike::stop(who + "the algorithm has a termination, which unbiased MCMC does not use (each pair runs until its chains meet, and to time length): "
                "remove it, or give the estimator's settings with estimator = unbiased(burn_in = ..., length = ..., lag = ...).");
  for (const std::string kind : {"saem", "pgd"})
    if (!entry_of(recipe, kind.c_str()).is_null())
      ilike::stop(who + "this algorithm has " + kind + "(...), which unbiased MCMC does not run.");

  p.ignore_smc_adapt();
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  recipe.set("show_progress", options.is_true("progress"));
  recipe.set("progress_counts_iterations", true);
  recipe.set("write_factor_output", options.flag("write_factor_output"));
  p.store_variables(options["store"]);
  recipe.set("check_factor_index", false);
  recipe.set("ilike_bernoulli_factory_allowed", true);
  recipe.set("ilike_surrogates_allowed", true);
  recipe.set("mcmc_thin", 1);
  recipe.set("mcmc_burn_in", 0);

  if (starts.size() > 0)
  {
    if (!budgeted && (starts.size() != 1) && (starts.size() != 2 * size_t(pairs)))
      ilike::stop(who + "initial_values has one initial value (for every chain) or one per chain (two per pair).");
    check_initial_values(starts, entry_of(recipe, "declarations"), p.output.prepared.constants);
    // (path_sampling()'s starts are independent draws from the prior, which cannot be told from chosen values)
    const RecipeValue &draws = entry_of(recipe, "ilike_starts_are_draws");
    if ((starts.size() > 1) && !((draws.kind() == RecipeValue::Kind::Logical) && (draws.size() == 1) && draws.as_bool()))
      check_unbiased_starts(starts);
  }
  const RecipeValue weights = p.method_or_none("mcmc_weights");
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  // the model's random variables that no move changes (from the file; none when not known): a pair
  // whose chains start apart in one is refused
  auto texts = [&](const char *name) {
    std::vector<std::string> found;
    const std::function<void(const RecipeValue &)> take = [&](const RecipeValue &x) {
      for (size_t i = 0; x.is_list() && (i < x.size()); ++i)
        take(x[i]);
      if (x.is_string())
        for (const std::string &text : x.strings())
          found.push_back(text);
    };
    take(entry_of(recipe, name));
    return found;
  };
  // moves whose proposal the user wrote, without changes = [...]: the check is off
  std::vector<std::string> unknown;
  for (const std::string &name : texts("unknown_changes"))
    if (std::find(unknown.begin(), unknown.end(), name) == unknown.end())
      unknown.push_back(name);
  if (!unknown.empty())
  {
    const bool several = unknown.size() > 1;
    std::string names;
    for (const std::string &name : unknown)
      names += (names.empty() ? "" : ", ") + name;
    p.message(who + "move" + (several ? "s " : " ") + names + " do" + (several ? "" : "es") + " not say which variables " + (several ? "they change" : "it changes") +
              ", so variables that no move changes are not checked (a pair whose chains start apart in one never meets). "
              "To check them, give such a move changes = [...], e.g. metropolis(cpp::f, changes = [theta]).");
  }

  options.set("initial_values", starts);
  options.set("weights", weights);
  p.output.options = options.all();
  // (what is made of the meeting times, and the rounds of a run with a budget)
  p.output.front_end_part = RecipeValue::list();
  for (const char *name : {"pairs", "burn_in", "length", "lag", "cap", "workers", "budget"})
    p.output.front_end_part.push_back(options[name], name);
  p.output.runner = [recipe, constants = p.output.prepared.constants, number_of_starts = starts.size(), points = start.points, power,
                     // (not used by the pairs, which have their own stopping rule)
                     termination = method_with("iterations", "1"), weights, pairs, length, lag, unmoved = texts("unmoved_variables"), cap, parallel,
                     grain_size = options.count("grain_size"), prefix = p.output.folder->prefix(), seed](const RecipeValue &changes) {
    const size_t pairs_now = changes.contains("pairs") ? changes["pairs"].as_size_t() : size_t(pairs);
    const auto starting_points = [&]() {
      std::vector<Parameters> output = (number_of_starts > 0) ? points() : std::vector<Parameters>();
      output.reserve(2 * pairs_now);
      while ((number_of_starts == 1) && (output.size() < 2 * pairs_now))
        output.push_back(output[0].deep_copy());
      for (Parameters &values : output)
        if (!power.name.empty())
        {
          const arma::mat value = values[power.given];
          values.erase_variable(power.given);
          values[power.name] = value;
        }
      return output;
    };
    RecipeValue result = RecipeValue::list();
    result.push_back(RecipeValue::integers(do_unbiased_mcmc(
                         recipe, constants, proposal_parameters(constants, recipe), number_of_starts > 0, starting_points, termination, weights, pairs_now, size_t(length), size_t(lag),
                         unmoved, changes.contains("cap") ? changes["cap"].as_size_t() : size_t(cap), parallel, grain_size,
                         changes.contains("prefix") ? changes["prefix"].as_string() : prefix,
                         size_t(seed + (changes.contains("add_to_seed") ? changes["add_to_seed"].as_double() : 0.0)))),
                     "value");
    return result;
  };
}

// ---- mean-field and Gaussian approximations

bool contains_text(const RecipeValue &x, const std::string &text)
{
  if (x.is_string())
    for (const std::string &s : x.strings())
      if (s.find(text) != std::string::npos)
        return true;
  for (size_t i = 0; x.is_list() && (i < x.size()); ++i)
    if (contains_text(x[i], text))
      return true;
  return false;
}

// MFDS for a hierarchical model: Gaussian data with known noise, and a prior that is not one Gaussian
// because its arguments read parameters. Its first stage is run here: every group of parameters is
// fitted with a wide working prior, and points are kept for each. The second, chains for the
// hyperparameters on a density made of those points, is the front end's.
void prepare_hierarchical_mfds(Preparation &p, Options &options, const RecipeValue &start_values, const std::function<std::vector<Parameters>()> &start_points,
                               double delta_t, double tolerance, double iterations, double members)
{
  RecipeValue &recipe = p.recipe();
  const double draws = options["draws"].as_double(), df = options["df"].as_double(), prior_weight = options["prior_weight"].as_double();
  const RecipeValue mfds = recipe["mfds"], working = options["working_prior"];
  const bool started = start_values.is_list() && (start_values.size() > 0);
  const double seed = p.settle_seed(options["seed"]);
  if (!p.request.to_describe)
  {
    if (options["noise"].as_string() == "estimated")
      ilike::stop("MFDS: noise = estimated is not available for a hierarchical model, whose groups are fitted with the known noise.");
    if (entry_of(mfds, "mean").is_null())
      ilike::stop("MFDS: a hierarchical model needs Gaussian data with a covariance that depends on no parameter, or on hyperparameters only, but " +
                  entry_of(mfds, "noise_reason").as_string() + ".");
    const RecipeValue &methods = entry_of(recipe, "method");
    for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
      if (!entry_of(methods[i], "enk_shifter").is_null() && !contains_text(entry_of(methods[i]["enk_shifter"], "type"), "adjustment"))
        ilike::stop("MFDS: the groups of a hierarchical model are moved by the adjustment update: remove the shifter, or use adjustment().");
    if (entry_of(recipe, "order_of_mcmc").size() == 0)
    {
      std::string reason = mfds["prior_reason"].as_string();
      const std::string aside = " (a prior with parameters in its arguments is not Gaussian)";
      const size_t at = reason.find(aside);
      if (at != std::string::npos)
        reason.erase(at, aside.size());
      ilike::stop("MFDS: " + reason + ", so this is a hierarchical model, whose hyperparameters are sampled by MCMC after the ensemble: give the algorithm "
                  "section a move for them, e.g. move m = metropolis(mvnorm_rw([mu, tau], [[0.5, 0], [0, 0.5]]), adapt = scaled_am()), and "
                  "termination = iterations(10000).");
    }
    bool good = working.is_list();
    for (size_t i = 0; good && (i < working.size()); ++i)
      good = working[i].is_numeric() && !working.name_of(i).empty();
    if (!good)
      ilike::stop("MFDS: working_prior is a named list, e.g. list(theta = c(0, 5)): each parameter's mean and sd (on the log scale for a positive parameter).");
  }
  const double chains = options.whole("number_of_chains", 1.0, "MFDS: number_of_chains must be a positive whole number.");
  p.make_folder(options);

  options.set("hierarchical", true);
  p.output.options = options.all();
  RecipeValue part = RecipeValue::list();
  for (const char *name : {"hierarchical", "draws", "tolerance", "parallel"})
    part.push_back(options[name], name);
  part.push_back(seed, "seed");
  p.output.front_end_part = part;
  p.output.runner = [recipe, constants = p.output.prepared.constants, members, iterations, delta_t, tolerance, draws, df, prior_weight, working, started,
                     start_points, chains, seed](const RecipeValue &) {
    RecipeValue working_values = RecipeValue::list();
    for (size_t i = 0; i < working.size(); ++i)
      working_values.push_back(working[i].as_doubles(), working.name_of(i));
    RecipeValue fit = do_mfds_groups(recipe, constants, size_t(members), size_t(iterations), delta_t, tolerance, size_t(draws), df, prior_weight, working_values, started,
                                     [&]() { return started ? start_points()[0] : Parameters(); }, size_t(seed));
    // where the chains of the second stage start, if that was not given and the prior can be simulated
    if (!started && (entry_of(fit, "improper").size() == 0))
      fit.push_back(do_mfds_groups_start(recipe, constants, size_t(chains), size_t(seed + 1.0)), "starts");
    return fit;
  };
}

void prepare_mfds(Preparation &p)
{
  reset_informs();
  PreparationOptions allowed;
  allowed.transform_allowed = true;
  if (!p.prepare_the_recipe(allowed))
    return;
  p.note_what_is_read();
  Options options(p.request, p.output.prepared.settings, false);
  const RecipeValue &name = entry_of(p.request.options, "results_name");
  if (!p.request.to_describe && (name.is_null() || (name.is_string() && (name.size() == 1) && name.as_string().empty())))
    ilike::stop("MFDS: results_name is needed (the ensembles are the output).");
  const double delta_t = options.between("delta_t", 0.0, 1.0, "MFDS: delta_t must be a number between 0 and 1.");
  const RecipeValue noise_given = options["noise"];
  const std::string noise = (noise_given.is_string() && (noise_given.size() == 1)) ? noise_given.as_string() : "";
  if ((noise != "auto") && (noise != "known") && (noise != "estimated"))
    ilike::stop("MFDS: noise must be auto, known or estimated.");
  // the stopping rule: with a tolerance, or when no number of iterations is given
  const double infinity = std::numeric_limits<double>::infinity();
  const bool tolerance_given = !options["tolerance"].is_null();
  if (tolerance_given)
    options.between("tolerance", 0.0, infinity, "MFDS: tolerance must be a positive number.");
  else
    options.set("tolerance", options["number_of_iterations"].is_null() ? 0.01 : 0.0);
  const double tolerance = options["tolerance"].as_double();
  if (options["number_of_iterations"].is_null())
    options.set("number_of_iterations", 1000.0);
  const double iterations = options.whole("number_of_iterations", 1.0, "MFDS: number_of_iterations must be a positive whole number.");
  const double members = options.whole("number_of_ensemble_members", 2.0, "MFDS: number_of_ensemble_members must be a whole number of at least 2.");
  const RecipeValue &grain_given = options["grain_size"]; // (infinite: all the members in one chunk)
  if (!grain_given.is_real() || (grain_given.size() != 1) || (grain_given.as_double() != std::numeric_limits<double>::infinity()))
    options.whole("grain_size", 1.0, "MFDS: grain_size must be a positive whole number.");
  const size_t grain_size = options.count("grain_size");
  const bool correct = options.is_true("correct"), draws_given = options.has_been_given("draws");
  RecipeValue &recipe = p.recipe();
  const bool own_transform = !entry_of(recipe, "mfds_transform").is_null();
  options.set("tolerance_given", tolerance_given);
  options.set("correct", correct);
  options.set("draws_given", draws_given);
  options.set("shifter", p.method("enk_shifter"));

  // a hierarchical model: another method
  const RecipeValue mfds = entry_of(recipe, "mfds");
  if (!mfds.is_null() && contains_text(entry_of(mfds, "prior_reason"), "depends on") && entry_of(mfds, "simulate_reason").is_null())
  {
    if (own_transform)
      ilike::stop("MFDS: transform = cpp::f is not available for a hierarchical model.");
    if (correct)
      ilike::stop("MFDS: correct = TRUE is not needed for a hierarchical model: its answer does not rest on MFDS's approximation, which only places the points.");
    options.whole("draws", 10.0, "MFDS: draws must be a whole number of at least 10.");
    if (!draws_given)
      options.set("draws", 1000.0);
    const std::string message = "MFDS: df is a positive number, and prior_weight a proportion from 0 to less than 1.";
    if (!(options["df"].is_real() && (options["df"].size() == 1) && (options["df"].as_double() == infinity)))
      options.between("df", 0.0, infinity, message);
    options.between("prior_weight", -std::numeric_limits<double>::min(), 1.0, message);
    const StartingValues start = p.front_end.starting_values ? p.front_end.starting_values(0.0) : StartingValues();
    prepare_hierarchical_mfds(p, options, start.values, start.points, delta_t, tolerance, iterations, members);
    return;
  }
  if (options["working_prior"].size() > 0)
    ilike::stop("MFDS: working_prior is for hierarchical models, and this model's prior has fixed arguments.");
  // transform = cpp::f gives the file's prior another meaning than elsewhere, so no other algorithm
  // can correct the run
  if (correct)
  {
    if (own_transform)
      ilike::stop("MFDS: correct = TRUE is not available with transform = cpp::f, with which the file's prior is that of the Gaussian before "
                  "the transformation: write the transformation as a deterministic node (u ~ norm(0, 1), theta <- exp(u)) instead.");
    const RecipeValue &language = entry_of(recipe, "language");
    if (!language.is_string() || (language.as_string() != "ilike"))
      ilike::stop("MFDS: correct = TRUE needs a recipe in the ilike language.");
    options.whole("draws", 1.0, "MFDS: draws must be a positive whole number.");
  }
  const bool parallel = options.flag("parallel");
  p.prepare_threads(parallel);
  p.make_folder(options);
  const double seed = p.settle_seed(options["seed"]);

  p.output.options = options.all();
  // (the correction, by importance sampling, and the note on the folder that the transformation was the user's)
  RecipeValue part = RecipeValue::list();
  part.push_back(own_transform, "own_transform");
  for (const char *option : {"correct", "draws", "df", "prior_weight", "parallel"})
    part.push_back(options[option], option);
  part.push_back(seed + (iterations + 2.0) * (members + 1.0), "next_seed"); // (after those of the run)
  p.output.front_end_part = part;
  p.output.runner = [recipe, constants = p.output.prepared.constants, members, iterations, delta_t, to_store = std::max(size_t(2), options.steps("iterations_to_store")),
                     prefix = p.output.folder->prefix(), seed, parallel, grain_size, noise, tolerance, tolerance_given](const RecipeValue &) {
    do_enkmfds(recipe, constants, size_t(members), size_t(iterations), delta_t, to_store, prefix, size_t(seed), parallel, grain_size, noise, tolerance, tolerance_given);
    return RecipeValue();
  };
}

// Whether every move of a section is an optimiser (a section written for MCMC is not one of them)
bool all_moves_optimise(const RecipeValue &section)
{
  const std::string kind = "_proposal";
  size_t moves = 0;
  for (size_t i = 0; i < section.size(); ++i)
  {
    const std::string &name = section.name_of(i);
    if ((name.size() < kind.size()) || (name.compare(name.size() - kind.size(), kind.size(), kind) != 0))
      continue;
    if ((name != "unadjusted_proposal") || !section[i].is_list())
      return false;
    for (size_t k = 0; k < section[i].size(); ++k, ++moves)
    {
      const RecipeValue &type = entry_of(entry_of(section[i][k], "unadjusted_proposal"), "type");
      const std::string found = type.is_string() ? type.as_string() : "";
      if ((found != "sgd") && (found != "adam") && (found != "newton") && (found != "lbfgs"))
        return false;
    }
  }
  return moves > 0;
}

void prepare_laplace(Preparation &p)
{
  const RecipeValue &given = p.request.recipe, &language = entry_of(given, "language"), &laplace = entry_of(given, "laplace");
  if (!language.is_string() || (language.as_string() != "ilike"))
    ilike::stop("Laplace: a recipe in the ilike language is needed.");
  if (!entry_of(laplace, "variables").is_string())
    ilike::stop("Laplace: the model has no parameters with distributions.");
  // (the search moved a parameter that takes whole numbers between them, or stopped at the point given)
  const RecipeValue &discrete = entry_of(laplace, "discrete");
  if (discrete.size() > 0)
  {
    const std::string name = discrete.is_list() ? discrete.name_of(0) : "";
    ilike::stop("Laplace: " + name + " is discrete (" + discrete[0].as_string() + "), so the posterior has no Gaussian approximation in it. Sum it out (integrate " + name +
                " with enumeration, for a finite number of values), give it as data, or use MCMC or SMC.");
  }
  p.warn_flat_evidence("Laplace");
  PreparationOptions allowed;
  allowed.transform_allowed = true;
  if (!p.prepare_the_recipe(allowed))
    return;
  Options options(p.request, p.output.prepared.settings, p.request.settings_checked);
  const RecipeValue transform_given = options["transform"];
  const std::string transform = (transform_given.is_string() && (transform_given.size() == 1)) ? transform_given.as_string() : "";
  if ((transform != "auto") && (transform != "none"))
    ilike::stop("Laplace: transform is \"auto\" or \"none\".");
  // the scale: as the call says; or as the section's transform = ... does (auto, none, or a list); or auto
  std::string scale = transform;
  const RecipeValue &no_transform = entry_of(p.recipe(), "algorithm_transform_none");
  if (!options.in_call("transform"))
  {
    if (!entry_of(p.recipe(), "algorithm_transform").is_null())
      scale = "section";
    else if ((no_transform.kind() == RecipeValue::Kind::Logical) && (no_transform.size() == 1) && no_transform.as_bool())
      scale = "none";
  }
  if ((scale == "none") && !entry_of(laplace, "transform").is_null())
    p.warning("Laplace: transform = none puts the Gaussian on the model's scale, where some parameters are bounded: "
              "draws outside their supports have no density (with correct = TRUE their weights are not finite).");

  // optimiser moves in the section: their optimum is the start. The front end runs them first
  const int number = chosen_section(given, p.request.section);
  const RecipeValue &sections = entry_of(given, "algorithms");
  const std::string section = ((number >= 0) && sections.is_list() && (size_t(number) < sections.size())) ? sections.name_of(size_t(number)) : "";
  const bool optimisers = !section.empty() && all_moves_optimise(sections[number]);
  const std::vector<std::string> variables = laplace["variables"].strings();
  auto check_start = [variables](const std::vector<std::string> &names) {
    std::string lacking;
    for (const std::string &name : variables)
      if (std::find(names.begin(), names.end(), name) == names.end())
        lacking += (lacking.empty() ? "" : ", ") + name;
    if (!lacking.empty())
      ilike::stop("Laplace: initial_values has no value for " + lacking + ".");
  };
  const RecipeValue start = options["initial_values"];
  if (!optimisers && !p.request.to_describe)
  {
    if (start.is_null())
      ilike::stop("Laplace: give initial_values (where the search for the mode starts), or optimiser moves in the algorithm section.");
    check_start(start.names());
  }
  const bool correct = options.is_true("correct"), parallel = options.is_true("parallel");
  p.prepare_threads(parallel);
  p.make_folder(options);
  // (seed = NULL asks for a new seed, here too, where the default is one seed)
  const bool new_seed = options.in_call("seed") && entry_of(p.request.options, "seed").is_null();
  const double seed = p.settle_seed(new_seed ? RecipeValue() : options["seed"]);
  const double tolerance = options.number_or_infinity("tolerance");

  options.set("scale", scale);
  options.set("correct", correct);
  options.set("optimisers", optimisers);
  p.output.options = options.all();
  RecipeValue part = RecipeValue::list();
  part.push_back(optimisers, "optimisers");
  part.push_back(section, "section");
  part.push_back(tolerance, "tolerance");
  part.push_back(seed, "seed");
  p.output.front_end_part = part;
  p.output.runner = [recipe = p.recipe(), constants = p.output.prepared.constants, initial_values = p.front_end.parameters, start, check_start, variables, scale, tolerance,
                     iterations = options.finite_count("max_iterations"), draws = options.finite_count("draws"), correct, parallel, grain_size = options.count("grain_size"),
                     prefix = p.output.folder->prefix(), seed, derivatives = options.text("derivatives")](const RecipeValue &changes) {
    const bool changed = changes.contains("initial_values");
    if (changed)
      check_start(changes["initial_values"].names());
    RecipeValue result = do_laplace(recipe, constants, [&]() { return proposal_parameters(constants, recipe); },
                                    [&]() {
                                      return changed ? parameters_of(changes["initial_values"]) : initial_values ? initial_values() : parameters_of(start);
                                    }, variables, scale, tolerance, iterations, draws,
                                    correct, parallel, grain_size, prefix, size_t(seed), derivatives);
    result.push_back(variables, "variables");
    result.push_back(scale, "scale"); // (for a proposal fitted to it)
    return result;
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
  else if (request.entry == "PF")
    prepare_particle_filter(preparation);
  else if (request.entry == "KF")
    prepare_kalman_filter(preparation);
  else if (request.entry == "EnKF")
    prepare_ensemble_kalman_filter(preparation);
  else if (request.entry == "IENKI")
    prepare_ensemble_inversion(preparation);
  else if (request.entry == "unbiased_MCMC")
    prepare_unbiased_mcmc(preparation);
  else if (request.entry == "MFDS")
    prepare_mfds(preparation);
  else if (request.entry == "Laplace")
    prepare_laplace(preparation);
  else if (request.entry == "evaluate_log")
    prepare_evaluation(preparation);
  else
    ilike::stop("There is no run called " + request.entry + ".");
  return output;
}

}
