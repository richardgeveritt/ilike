#include "entry_points.h"
#include "hooks.h"
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <regex>
#include <set>

namespace ilike
{

// ---- the options

static EntryOption needed(const std::string &name, const std::string &type, const std::string &help)
{
  EntryOption option;
  option.name = name;
  option.type = type;
  option.help = help;
  option.needed = true;
  return option;
}

static EntryOption with_default(const std::string &name, const std::string &type, const RecipeValue &default_value,
                                const std::string &help)
{
  EntryOption option = needed(name, type, help);
  option.default_value = default_value;
  option.needed = false;
  return option;
}

// (the help says what is done without it)
static EntryOption optional(const std::string &name, const std::string &type, const std::string &help)
{
  return with_default(name, type, RecipeValue(), help);
}

static EntryOption not_in_section(EntryOption option)
{
  option.in_section = false;
  return option;
}

// those that several entry points share

static EntryOption results_name()
{
  return not_in_section(with_default("results_name", "text", "", "The name of the folder for the results. Without it nothing is written."));
}

static EntryOption results_path()
{
  return not_in_section(optional("results_path", "text", "The folder in which the folder for the results is made. Without it, the working directory."));
}

static EntryOption constants()
{
  return not_in_section(with_default("constants", "values", RecipeValue::list(),
                                     "Values for the constants of the file; those of an imported file are a list under the import's name."));
}

static EntryOption write_factor_output(bool value)
{
  return with_default("write_factor_output", "logical", value, "Whether each point's factor outputs are written, and not only the points.");
}

static EntryOption store()
{
  return optional("store", "texts", "The names of the variables to write. Without it, every variable.");
}

static EntryOption parallel()
{
  return with_default("parallel", "logical", false, "Whether the work is shared between threads. The results are the same.");
}

static EntryOption grain_size(double value, const std::string &what)
{
  return with_default("grain_size", "whole number", value,
                      "The number of " + what + " worked on together, as one chunk with its own random numbers.");
}

static EntryOption seed()
{
  return optional("seed", "whole number", "The seed of the random numbers. Without it, a new one for each run.");
}

static EntryOption seed_of_one()
{
  return with_default("seed", "whole number", 1.0, "The seed of the random numbers.");
}

static EntryOption progress()
{
  return optional("progress", "logical", "Whether a progress bar is shown. Without it, as the front end is set.");
}

static EntryOption number_of_particles()
{
  return needed("number_of_particles", "whole number", "The number of particles.");
}

static EntryOption number_of_ensemble_members()
{
  return needed("number_of_ensemble_members", "whole number", "The number of ensemble members.");
}

static EntryOption iterations_to_store(const std::string &name)
{
  return with_default(name, "whole number", 2.0, "The number of steps kept in memory while the algorithm runs, at least 2.");
}

static EntryOption write_at_each_iteration()
{
  return with_default("write_to_file_at_each_iteration", "logical", true, "Whether the results are written at each step.");
}

static EntryOption check_factor_index()
{
  return with_default("check_factor_index", "logical", false,
                      "Whether the factors that a move leaves out are evaluated again after it, to check that it did not change them.");
}

static EntryOption proposal()
{
  return optional("proposal", "text", "A proposal that replaces the section's, written as there, or one fitted to a stored run.");
}

static EntryOption random_numbers(const std::string &what)
{
  return with_default("random_numbers", "text", "independent",
                      "Where the " + what + " random numbers come from: independent, or rqmc (randomised quasi-Monte Carlo).");
}

static EntryOption scramble()
{
  return with_default("scramble", "text", "owen", "With random_numbers = rqmc, how the points are randomised: owen or shift.");
}

static std::vector<EntryPoint> make_entry_points()
{
  std::vector<EntryPoint> all;
  auto add = [&all](const std::string &name, const std::string &title, const std::string &section, const std::string &output,
                    const std::vector<EntryOption> &options, const std::string &passes_others_to = "") {
    all.push_back({name, title, section, output, options, passes_others_to});
  };

  add("MCMC", "MCMC", "moves", "chains", {
    results_name(), results_path(), write_factor_output(true), store(),
    with_default("number_of_chains", "whole number", 1.0, "The number of chains."),
    with_default("initial_values", "points", RecipeValue::list(),
                 "Where the chains start, one named list of values for each. Without them, at draws from the proposal or the prior."),
    parallel(), constants(), seed(), grain_size(1.0, "chains"), check_factor_index(),
    with_default("thin", "whole number", 1.0, "Every how many iterations one is stored."),
    with_default("burn_in", "whole number", 0.0, "The number of iterations at the start of each chain that are not stored."),
    progress(),
    with_default("check_chains", "logical", false, "Whether the chains are compared at the end (R-hat), with a warning if they disagree.")});

  add("unbiased_MCMC", "Unbiased MCMC", "moves", "pairs", {
    results_name(), results_path(),
    with_default("pairs", "whole number", 1.0, "The number of pairs of chains."),
    with_default("burn_in", "whole number", 0.0, "The time at which the average starts."),
    optional("length", "whole number", "The time at which the average ends. Without it, burn_in."),
    with_default("lag", "whole number", 1.0, "The lag between the two chains of a pair, at least 1."),
    optional("cap", "whole number", "The time at which a pair that has not met is stopped. Without it, none is stopped."),
    optional("workers", "whole number", "With budget, the number of workers, each of which runs pairs until its budget is spent."),
    optional("budget", "number", "With workers, the cost at which each worker stops, in steps of one chain."),
    with_default("initial_values", "points", RecipeValue::list(),
                 "Where the chains start: one named list of values for all of them, or one for each (two for each pair)."),
    parallel(), grain_size(1.0, "pairs"), store(), write_factor_output(false), constants(), seed(), progress(),
    with_default("tau_one", "logical", false, "Whether a pair may meet at time 1, for a single independence move with lag 1.")});

  add("IS", "Importance sampling", "points", "particles", {
    results_name(), results_path(), write_factor_output(true), store(),
    needed("number_of_importance_points", "whole number", "The number of importance points."),
    parallel(), constants(), seed(), grain_size(256.0, "points"), progress(), proposal(),
    with_default("iterations", "whole number", 1.0, "The number of runs of adaptive importance sampling, with adapt."),
    with_default("adapt", "text", "none", "With iterations above 1, how the proposal adapts between the runs: means or amis.")});

  add("SMC_with_MCMC", "SMC sampler with MCMC moves", "sequence", "particles", {
    results_name(), results_path(), write_factor_output(true), store(), number_of_particles(), parallel(),
    iterations_to_store("smc_iterations_to_store"), write_at_each_iteration(), constants(), seed(),
    grain_size(64.0, "particles"), check_factor_index(),
    with_default("waste_free_chains", "whole number", 0.0, "Above 0, the number of chains of waste-free SMC."),
    with_default("initial_points", "whole number", 0.0, "Above 0, the number of points of which the first generation is made, each copied."),
    with_default("move_only_after_resampling", "logical", false, "Whether the particles are moved only at the steps with resampling."),
    progress(),
    with_default("unbiased", "logical", false, "With a nested sampling sequence, whether it is run again on its levels, for an unbiased evidence."),
    with_default("estimator", "text", "product", "The estimator of the evidence."),
    optional("weighting", "text", "Only invariant: each particle is weighted before its move."),
    proposal(),
    with_default("record_schedule", "logical", false, "Whether the values of the sequence are returned."),
    with_default("rounds", "whole number", 1.0, "The number of rounds, each on a schedule made from the round before."),
    with_default("round_growth", "number", 2.0, "With rounds, the factor by which the number of steps grows.")});

  add("SMC_marginal", "SMC sampler with a kernel", "sequence", "particles", {
    results_name(), results_path(), write_factor_output(true), store(), number_of_particles(), parallel(),
    iterations_to_store("smc_iterations_to_store"), write_at_each_iteration(), constants(), seed(), progress(),
    optional("weighting", "text", "How a moved particle is weighted: marginal or backward. Without it, marginal."),
    proposal(), grain_size(64.0, "particles")});

  // one of the two above, settled by the weighting: it takes the options of both
  std::vector<EntryOption> smc = all[all.size() - 2].options;
  for (EntryOption &option : smc)
    if (option.name == "weighting")
      option.help = "How a moved particle is weighted: invariant, backward or marginal. Without it, as the section says, or marginal for one with a kernel and invariant for others.";
  add("SMC", "SMC sampler", "sequence", "particles", smc);

  add("PF", "Particle filter", "states", "particles", {
    results_name(), results_path(), write_factor_output(true), number_of_particles(), parallel(),
    iterations_to_store("smc_iterations_to_store"), write_at_each_iteration(), constants(), seed(),
    grain_size(64.0, "particles"), progress(), random_numbers("particles'"), scramble()});

  add("KF", "Kalman filter", "states", "gaussians", {
    results_name(), results_path(), iterations_to_store("kf_iterations_to_store"),
    with_default("steady_state", "number", 0.0, "The change below which the covariances are taken as settled, and kept. 0: never."),
    write_at_each_iteration(), constants()});

  add("EnKF", "Ensemble Kalman filter", "states", "ensemble", {
    results_name(), results_path(), number_of_ensemble_members(), parallel(), iterations_to_store("enkf_iterations_to_store"),
    write_at_each_iteration(), constants(), seed(), grain_size(64.0, "members"),
    with_default("estimator", "text", "gaussian", "The density of each observation given the past: gaussian or unbiased_gaussian."),
    random_numbers("members'"), scramble(),
    with_default("smoother", "logical", false, "Whether the ensemble Kalman smoother is run too."),
    with_default("lag", "whole number", 0.0, "With smoother, the number of earlier times updated at each step. 0: all of them.")});

  add("IENKI", "Ensemble Kalman inversion", "ensemble", "ensemble", {
    results_name(), results_path(), number_of_ensemble_members(), parallel(), iterations_to_store("enki_iterations_to_store"),
    write_at_each_iteration(), constants(), seed(), grain_size(64.0, "members"),
    with_default("estimator", "text", "product", "The estimator of the evidence.")});

  EntryOption name_of_ensembles = results_name(); // (the ensembles are the result)
  name_of_ensembles.needed = true;
  name_of_ensembles.default_value = RecipeValue();
  name_of_ensembles.help = "The name of the folder for the results.";
  add("MFDS", "Mean-field ensemble method (MFDS)", "ensemble", "ensemble", {
    name_of_ensembles, results_path(), number_of_ensemble_members(),
    optional("number_of_iterations", "whole number", "The number of iterations, or with tolerance the most. Without it, 1000 at most."),
    with_default("delta_t", "number", 0.5, "The step, between 0 and 1."),
    iterations_to_store("iterations_to_store"), constants(), seed(), parallel(), grain_size(64.0, "members"),
    with_default("noise", "text", "auto", "Where the covariance of the data's noise comes from: auto, known or estimated."),
    with_default("correct", "logical", false, "Whether importance sampling from a proposal fitted to the last ensemble follows."),
    with_default("draws", "whole number", 10000.0, "With correct, the number of importance points."),
    with_default("df", "number", 5.0, "With correct, the degrees of freedom of the proposal."),
    with_default("prior_weight", "number", 0.1, "With correct, the proportion of the prior in the proposal."),
    optional("tolerance", "number", "Stop when the ensemble is this close to settled, in posterior standard deviations."),
    with_default("working_prior", "values", RecipeValue::list(),
                 "For a hierarchical model, the mean and standard deviation of each group's parameters while the ensemble is fitted."),
    with_default("number_of_chains", "whole number", 4.0, "For a hierarchical model, the number of chains for the hyperparameters."),
    optional("initial_values", "points", "For a hierarchical model, where those chains start.")});

  add("Laplace", "Laplace approximation", "mode", "laplace", {
    optional("initial_values", "values", "Where the search for the mode starts. Needed unless the section has optimiser moves."),
    results_name(), results_path(),
    with_default("draws", "whole number", 10000.0, "The number of draws from the approximation."),
    with_default("correct", "logical", false, "Whether the draws are weighted to the posterior."),
    with_default("transform", "text", "auto", "The scale of the Gaussian: auto, or none (the model's own)."),
    with_default("tolerance", "number", 1e-8, "The norm of the gradient at which the search stops."),
    with_default("max_iterations", "whole number", 1000.0, "The most iterations of the search."),
    constants(), seed_of_one(), parallel(), grain_size(1.0, "draws"),
    with_default("derivatives", "text", "exact", "exact, or differences for factors that have no derivatives of their own.")},
    "maximise");

  add("INLA", "INLA", "mode", "inla", {
    needed("initial_values", "values", "Where the search for the mode of the hyperparameters starts."),
    with_default("design", "text", "auto", "The points at which the hyperparameters are explored: auto, grid or ccd."),
    with_default("step", "number", 1.0, "The spacing of the grid, in standard deviations."),
    with_default("cut", "number", 4.0, "How far the grid explores: to a log density cut^2/2 below the mode's."),
    with_default("f0", "number", 1.1, "The factor of the radius of the central composite design."),
    with_default("draws", "whole number", 0.0, "The number of joint draws from the approximation."),
    with_default("transform", "text", "auto", "The scale of the hyperparameters' Gaussian: auto, or none (the model's own)."),
    constants(), seed_of_one(),
    optional("theta_derivatives", "text", "How the Hessian of the hyperparameters is found. It has to be given, as differences."),
    with_default("latent", "text", "auto", "The approximation of the latent variables' marginals: auto, simplified or gaussian."),
    optional("elements", "numbers", "The latent elements that are given the simplified correction. Without it, all."),
    with_default("check", "whole number", 0.0, "The number of draws at each point that check the inner approximation."),
    with_default("check_joint", "whole number", 0.0, "The number of draws of the hyperparameters that check the whole approximation."),
    with_default("check_method", "text", "importance", "How check is made: importance or annealed."),
    with_default("check_moves", "whole number", 5.0, "With the annealed check, the number of moves at each step."),
    optional("check_rho", "number", "With the annealed check, the correlation of the moves. Without it, it is tuned."),
    with_default("simplified_cutoff", "number", 0.0, "The correlation below which latent elements are left out of the simplified correction.")});

  add("maximise", "Mode or maximum likelihood", "optimisers", "optimum", {
    with_default("initial_values", "points", RecipeValue::list(),
                 "Where the search starts, one named list of values for each start. Without them, at draws from the prior."),
    results_name(), results_path(), constants(), seed_of_one(),
    not_in_section(optional("refine", "text", "After a global search by annealing, the section whose optimisers start at the best point."))},
    "MCMC");

  add("evaluate_log", "Log density at a point", "", "number", {
    results_name(), results_path(),
    needed("parameters", "values", "The values at which the model is evaluated."),
    with_default("index", "numbers", arma::mat(0, 0), "The factors evaluated, numbered from 1. None: all of them."),
    constants(), seed(),
    with_default("grain_size", "whole number", 100000.0, "Has no effect: one point is evaluated, on one thread.")});

  return all;
}

const std::vector<EntryPoint> &entry_points()
{
  static const std::vector<EntryPoint> all = make_entry_points();
  return all;
}

const EntryPoint &entry_point(const std::string &name)
{
  for (const EntryPoint &entry : entry_points())
    if (entry.name == name)
      return entry;
  ilike::stop("There is no entry point called " + name + ".");
}

RecipeValue describe_entry_points()
{
  RecipeValue all = RecipeValue::list();
  for (const EntryPoint &entry : entry_points())
  {
    RecipeValue options = RecipeValue::list();
    for (const EntryOption &option : entry.options)
    {
      RecipeValue one = RecipeValue::list();
      one.push_back(option.type, "type");
      one.push_back(option.needed, "needed");
      one.push_back(option.default_value, "default");
      one.push_back(option.in_section, "in_section");
      one.push_back(option.help, "help");
      options.push_back(one, option.name);
    }
    RecipeValue description = RecipeValue::list();
    description.push_back(entry.title, "title");
    description.push_back(entry.section, "section");
    description.push_back(entry.output, "output");
    description.push_back(options, "options");
    description.push_back(entry.passes_others_to, "passes_others_to");
    all.push_back(description, entry.name);
  }
  return all;
}

// ---- the settings of a section

static bool starts_with(const std::string &text, const std::string &start)
{
  return text.compare(0, start.size(), start) == 0;
}

std::vector<std::string> setting_aliases(const std::string &option)
{
  static const std::string number_of = "number_of_", stored = "iterations_to_store";
  if (starts_with(option, number_of))
    return {option, option.substr(number_of.size())};
  // (one word before it, as in smc_iterations_to_store)
  if (option.size() > stored.size() + 1)
  {
    const size_t word = option.size() - stored.size() - 1;
    if ((option.compare(word, std::string::npos, "_" + stored) == 0) &&
        std::all_of(option.begin(), option.begin() + word, [](unsigned char c) { return std::islower(c); }))
      return {option, stored};
  }
  return {option};
}

static bool sets(const std::string &setting, const EntryOption &option)
{
  if (!option.in_section)
    return false;
  if (setting == option.name)
    return true;
  // (the other names are the end of this one: most settings are seen at once not to be one of them)
  if ((setting.size() >= option.name.size()) ||
      (option.name.compare(option.name.size() - setting.size(), std::string::npos, setting) != 0))
    return false;
  const std::vector<std::string> names = setting_aliases(option.name);
  return std::find(names.begin(), names.end(), setting) != names.end();
}

std::vector<std::string> options_set_by_section(const std::string &entry, const std::vector<std::string> &settings,
                                                const std::vector<std::string> &given, bool ignore_unknown)
{
  const EntryPoint &chosen = entry_point(entry);
  std::vector<std::string> output;
  output.reserve(settings.size());
  for (const std::string &setting : settings)
  {
    const auto option = std::find_if(chosen.options.begin(), chosen.options.end(),
                                     [&](const EntryOption &o) { return sets(setting, o); });
    if (option != chosen.options.end())
    {
      const bool in_call = std::find(given.begin(), given.end(), option->name) != given.end();
      output.push_back(in_call ? "" : option->name);
      continue;
    }
    // One section may hold what several algorithms need (owner, 2026-12-26):
    // a setting that this entry point does not have, and another does, is
    // passed over. A name that none has is a typo.
    static const std::set<std::string> of_any = [] {
      std::set<std::string> names;
      for (const EntryPoint &e : entry_points())
        for (const EntryOption &o : e.options)
          if (o.in_section)
            for (const std::string &name : setting_aliases(o.name))
              names.insert(name);
      return names;
    }();
    if (!ignore_unknown && (of_any.count(setting) == 0))
    {
      std::string names;
      for (const EntryOption &o : chosen.options)
        if (o.in_section)
          names += (names.empty() ? "" : ", ") + setting_aliases(o.name).back();
      if (!chosen.passes_others_to.empty())
        names += ", ...";
      ilike::stop("The setting " + setting + " in the algorithm section is not a setting of this algorithm, or of any other " +
                  "(settings of this one: " + names + ").");
    }
    output.push_back("");
  }
  return output;
}


// ---- which entry point runs a section

std::string likely_entry_point(const std::string &section, const std::string &file)
{
  auto has = [](const std::string &text, const std::string &pattern) { return std::regex_search(text, std::regex(pattern)); };
  const std::string line = "(^|[\\n;{])\\s*";
  // whether the section has a line that sets one of these
  auto sets_one_of = [&](const std::vector<std::string> &names) {
    std::string any;
    for (const std::string &name : names)
      any += (any.empty() ? "" : "|") + name;
    return has(section, line + "(" + any + ")\\s*=");
  };
  std::vector<std::string> of_ensembles = setting_aliases("number_of_ensemble_members"), of_particles = setting_aliases("number_of_particles");
  of_ensembles.push_back("shifter");
  of_particles.insert(of_particles.end(), {"lookahead", "twisting", "transition_proposal"});
  const bool members = sets_one_of(of_ensembles);

  // climbing: optimiser moves, a level set, or powers that go beyond 1
  if (has(section, "\\bmove\\b[^=\\n]*=\\s*(sgd|adam|newton|lbfgs|saem|pgd)\\s*\\(") || has(section, "\\bsequence\\s*=\\s*level_set\\s*\\("))
    return "maximise";
  std::smatch powers;
  if (std::regex_search(section, powers, std::regex("\\bannealing\\s*\\(\\s*\\w+\\s*,\\s*\\[([^\\]]*)\\]")))
  {
    const std::string values = powers[1].str();
    for (size_t start = 0; start <= values.size();)
    {
      const size_t end = std::min(values.find(',', start), values.size());
      const std::string value = values.substr(start, end - start);
      char *rest = NULL;
      const double power = std::strtod(value.c_str(), &rest);
      if ((rest != value.c_str()) && (std::string(rest).find_first_not_of(" \t\r\n") == std::string::npos) && (power > 1.0))
        return "maximise";
      start = end + 1;
    }
  }
  if (sets_one_of({"sequence"}))
    return members ? "IENKI" : "SMC";
  if (has(section, line + "move\\b"))
    return "MCMC";
  if (has(file, "\\btime\\s*=\\s*ssm\\s*\\("))
  {
    if (members)
      return "EnKF";
    // (the Kalman filter's: every part of the model is linear_gaussian)
    const std::regex part("\\b(transition|factor)\\s+\\w+\\s*\\+?=\\s*(\\w+)");
    size_t parts = 0, linear = 0;
    for (std::sregex_iterator at(file.begin(), file.end(), part), end; at != end; ++at, ++parts)
      linear += ((*at)[2].str() == "linear_gaussian") ? 1 : 0;
    return ((parts > 0) && (linear == parts) && !sets_one_of(of_particles)) ? "KF" : "PF";
  }
  if (members)
    return "IENKI";
  if (sets_one_of({"design", "theta_derivatives", "check_joint"}))
    return "INLA";
  if (sets_one_of({"draws", "correct"}))
    return "Laplace";
  return "IS";
}

}
