#ifndef RUNS_H
#define RUNS_H

#include "core_functions.h"
#include "recipe_value.h"
#include "run_preparation.h"
#include <functional>
#include <memory>
#include <string>
#include <vector>

// One operation to prepare a run of an entry point (entry_points.h) and one to
// run it. Preparing settles every option, checks it, and does all that comes
// before the engine starts; a front end only passes on what its user gave.

namespace ilike
{

// Starting values, one point for each chain.
struct StartingValues
{
  RecipeValue values; // a list of lists: none, if it is empty
  std::function<std::vector<Parameters>()> points; // the same, for the engine
};

// What preparing a run asks of the front end. Each may be left empty.
struct FrontEnd
{
  // The seed is settled, and nothing has been drawn yet: for a front end whose own
  // random numbers the model uses.
  std::function<void(double seed)> seed_chosen;
  // The starting values given: asked for after the seed is settled.
  std::function<StartingValues(double seed)> starting_values;
  // The folder for the results exists: may it be deleted? (Left empty: the run stops.)
  std::function<bool(const std::string &folder)> may_replace;
  // Values of variables: those at which a model is evaluated (or a search starts), and those
  // held in a run
  std::function<Parameters()> parameters, held_values;
  // The points from which a continued run starts, one for each particle
  std::function<std::vector<Parameters>()> continue_particles;
  // Room for an ensemble smoother's members, in the front end's own memory (left empty: they
  // are only written to the folder)
  ArrayMaker smoothed_members;
};

// What the user is told while a run is prepared, in this order, also when it is refused.
struct Told
{
  bool warning; // (false: a message)
  std::string text;
};

struct RunRequest
{
  std::string entry;
  RecipeValue recipe; // as compiled
  std::vector<std::string> section; // its name, or nothing for the only one
  RecipeValue constants; // those given
  RecipeValue options; // those given, by name
  RecipeValue defaults; // the front end's own, for options whose default is not the core's
  size_t number_of_threads = 1;
  bool can_compile_again = true;
  // The run is only described: no folder is made for it, and what it still lacks (starting
  // values, moves for a second stage) does not stop it
  bool to_describe = false;
  // The section is another method's, which runs this one and has checked its settings: those
  // that no entry point has are left without a message
  bool settings_checked = false;
};

// The folder made for the results of a run. If nothing is in it when this is destroyed,
// it is removed: left behind, it would stop the corrected call.
class ResultsFolder
{
public:
  ResultsFolder() {}
  ResultsFolder(const std::string &name, const std::string &path, const std::function<bool(const std::string &)> &may_replace);
  ~ResultsFolder();
  ResultsFolder(const ResultsFolder &) = delete;
  ResultsFolder &operator=(const ResultsFolder &) = delete;
  // the start of the names of the files in it ("": there is no folder)
  std::string prefix() const { return this->folder.empty() ? "" : this->folder + "/ilike"; }
private:
  std::string folder;
};

struct PreparedRun
{
  PreparedRun();
  ~PreparedRun();

  // (compile_again and given of PreparedRecipe: if set, there is nothing to run yet)
  PreparedRecipe prepared;
  // every option as it will be used, by name, with "seed" null if none was given; and the
  // methods read from the section ("termination", "weights")
  RecipeValue options;
  std::unique_ptr<ResultsFolder> folder;
  // For a method of which the front end does a part, such as one that makes several runs: what
  // that part needs of the options and of the recipe (null: one run is all there is to do)
  RecipeValue front_end_part;
  // The sequence of an SMC sampler, if it is parameter(..., factors = [...]): whether these are
  // all the factors that change along it is checked by the front end (null: nothing to check)
  RecipeValue sequence_to_check;
  double seed = 0.0;
  // whether the sequence of an SMC sampler goes over the data
  bool over_data = false;
  // The populations that the last run's adaptors were given, if it recorded them ("record_adaptation"
  // in the recipe): for the front end to take, and to give back in the recipe of the next run
  std::unique_ptr<AdaptationRecord> adaptation_record;

  // Runs it. The result is a named list whose first entry is "value" (null: the entry point has
  // no value, only its folder); or, for Laplace and the first stage of MFDS for a hierarchical
  // model, a named list of all that was found. changes: a list of what is to be different this
  // time (null: nothing):
  //   SMC samplers with MCMC moves: "recipe" (entries to set), "sequence", "target",
  //     "smc_termination", "prefix" (of the results' files) and "add_to_seed";
  //   unbiased_MCMC: "pairs", "cap", "prefix" and "add_to_seed";
  //   Laplace: "initial_values".
  RecipeValue run(const RecipeValue &changes = RecipeValue()) { return this->runner(changes); }
  std::function<RecipeValue(const RecipeValue &)> runner;
};

// Which of the SMC samplers runs a section: "invariant" (SMC_with_MCMC), "backward" or "marginal"
// (SMC_marginal). weighting: as given, or null for the section's own.
std::string smc_weighting(const RecipeValue &recipe, const std::vector<std::string> &section, const RecipeValue &weighting);

// told: filled in as the run is prepared
std::unique_ptr<PreparedRun> prepare_run(const RunRequest &request, const FrontEnd &front_end, std::vector<Told> &told);

}

#endif
