// Runs the core of ilike with no R: the parser, three algorithms, the results
// written to a file and read back, and what errors, warnings and notes do when
// no front end has installed its own (hooks.h).
//
//   run_core <folder for the results>
//
// The model is five normal observations with a normal prior on their mean, whose
// evidence and posterior are known exactly. A model file cannot be used yet: the
// C++ that ilike writes for one still names Rcpp. So the model's functions are
// written out here, and the recipe that compile() would make of them is built by
// hand. Every value compared with is exact, or that of an identical run.

#include "smc_mcmc_move.h" // (AdaptationRecord)
#include "chunk_parallel.h" // (ilike_main_thread)
#include "core_functions.h"
#include "distributions.h"
#include "entry_points.h"
#include "held_table.h"
#include "ilike_hdf5_utils.h"
#include "model_library.h"
#include "model_source.h"
#include "runs.h"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace ilike;

static int failures = 0;

static void check(bool passed, const std::string &what)
{
  std::cout << (passed ? "ok:     " : "FAILED: ") << what << std::endl;
  if (!passed)
    ++failures;
}

static void check_close(double value, double exact, double tolerance, const std::string &what)
{
  char text[200];
  std::snprintf(text, sizeof(text), "%s: %.10g, exactly %.10g (tolerance %g)", what.c_str(), value, exact, tolerance);
  check(std::abs(value - exact) < tolerance, text); // (false for a NaN)
}

// the model: y[i] ~ norm(mu, 1), mu ~ norm(0, 3)
static const std::vector<double> y = {1.3, 0.2, 0.9, 1.7, 0.4};

static Data model_data()
{
  Data data;
  data["y"] = arma::mat(arma::colvec(y));
  return data;
}

static double log_prior(const Parameters &parameters)
{
  return dnorm(parameters["mu"](0), 0.0, 3.0);
}

static Parameters simulate_prior(RandomNumberGenerator &rng)
{
  Parameters parameters;
  parameters["mu"] = arma::mat(1, 1, arma::fill::zeros);
  parameters["mu"](0) = rnorm(rng, 0.0, 3.0);
  return parameters;
}

static double log_likelihood(const Parameters &parameters, const Data &data)
{
  const arma::mat &observed = data["y"];
  const double mu = parameters["mu"](0);
  double total = 0.0;
  for (size_t i = 0; i < observed.n_elem; ++i)
    total += dnorm(observed(i), mu, 1.0);
  return total;
}

// a recipe points to the place where a function's address is kept
static const DataPtr data_place = model_data;
static const EvaluateLogDistributionPtr log_prior_place = log_prior;
static const SimulateDistributionPtr simulate_prior_place = simulate_prior;
static const EvaluateLogLikelihoodPtr log_likelihood_place = log_likelihood;

// a function in another language: the C++ function that stands for it in a model, and how
// this program, as its front end, calls it
static double foreign_likelihood(const Parameters &parameters, const Data &data)
{
  const ForeignArgument arguments[] = {{"parameters$mu", 'm', &parameters["mu"]}, {"data", 'p', &data}};
  Parameters results;
  model_host().foreign(model_host().context, 0, arguments, 2, results);
  return results[""][0];
}
static void call_foreign(void *context, int function, const ForeignArgument *arguments, int number_of_arguments, Parameters &results)
{
  const double mu = static_cast<const arma::mat *>(arguments[0].value)->at(0);
  const arma::mat &y = (*static_cast<const Data *>(arguments[1].value))["y"];
  *static_cast<std::string *>(context) += std::to_string(function) + ":" + arguments[0].name + "," + arguments[1].name;
  results[""] = arma::mat(1, 1, arma::fill::value((number_of_arguments == 2) ? mu * arma::accu(y) : 0.0));
}

// the same functions as a compiled model hands them over, and a model built with other settings
static void example_model(ModelStamp *stamp, ModelTable *table)
{
  *stamp = model_stamp();
  if (table == NULL)
    return;
  model_host() = table->host;
  table->add(table->into, "log_likelihood_evaluate_log_likelihood", reinterpret_cast<ModelFunction>(&log_likelihood));
  table->add(table->into, "log_prior_evaluate_log_prior", reinterpret_cast<ModelFunction>(&log_prior));
  if (table->host.foreign != NULL)
    table->add(table->into, "ilike_foreign_1", reinterpret_cast<ModelFunction>(&foreign_likelihood));
  table->setters.constants = [](const Parameters &values) { Parameters::run_constants() = values; };
}
static void model_of_other_settings(ModelStamp *stamp, ModelTable *table)
{
  example_model(stamp, table);
  stamp->index_size *= 2;
}

static RecipeValue function_at(const std::string &name, const void *place)
{
  FunctionReference reference;
  reference.language = "cpp";
  reference.name = name;
  reference.pointer = place;
  return RecipeValue(reference);
}

static RecipeValue named(const std::string &name, const RecipeValue &value)
{
  RecipeValue list = RecipeValue::list();
  list.push_back(value, name);
  return list;
}

static RecipeValue make_recipe(bool with_move)
{
  RecipeValue prior = RecipeValue::list();
  prior.push_back(function_at("log_prior", &log_prior_place), "evaluate_log_prior");
  prior.push_back(function_at("simulate_prior", &simulate_prior_place), "simulate_prior");
  RecipeValue likelihood = named("evaluate_log_likelihood", function_at("log_likelihood", &log_likelihood_place));

  RecipeValue recipe = RecipeValue::list();
  recipe.push_back(RecipeValue::list({named("data", function_at("model_data", &data_place))}), "data");
  recipe.push_back(RecipeValue::list({prior, likelihood}), "factor");
  recipe.push_back(4, "number_of_threads");
  recipe.push_back(true, "write_factor_output");
  if (with_move)
  {
    // metropolis(norm_rw(mu, 1)): 3 is the kind of move, Metropolis
    RecipeValue proposal = RecipeValue::list();
    proposal.push_back("norm_rw", "type");
    proposal.push_back("mu", "variables");
    proposal.push_back(RecipeValue::list({1.0}), "parameters");
    recipe.push_back(3.0, "order_of_mcmc");
    recipe.push_back(RecipeValue::list({named("m_proposal", proposal)}), "m_proposal");
  }
  return recipe;
}

static RecipeValue method(const std::string &name, const RecipeValue &values)
{
  RecipeValue result = RecipeValue::list();
  result.push_back(name, "method");
  if (!values.is_null())
    result.push_back(values, "values");
  return result;
}

// Two algorithms called directly, for the values that the prepared runs below must have
static double importance_sampling()
{
  return do_importance_sampler(make_recipe(false), RecipeValue::list(), Parameters(), 20000, false, 256, "", 1)["value"];
}

static double annealed_smc()
{
  RecipeValue annealing = RecipeValue::list();
  annealing.push_back("annealing", "builtin");
  annealing.push_back(RecipeValue::list({"power", std::vector<double>{0.0, 0.1, 0.5, 1.0}}), "arguments");
  std::unique_ptr<AdaptationRecord> record;
  return do_smc_mcmc_move(make_recipe(true), RecipeValue::list(), Parameters(), 2000,
                          method("iterations", RecipeValue::list({3.0})), RecipeValue::list(),
                          named("sequences", RecipeValue::list({annealing})), method("positive", RecipeValue()),
                          RecipeValue::list(), 2, true, false, 64, "", 1,
                          [](const std::string &) { return Parameters(); },
                          []() { return std::vector<Parameters>(); }, record)["value"];
}

// The model above as compile() gives it: with a section, whose settings a run takes
static RunRequest request_for(const std::string &entry, const RecipeValue &settings, const RecipeValue &options)
{
  RecipeValue section = make_recipe(true), recipe = make_recipe(false);
  for (const char *part : {"data", "factor", "number_of_threads", "write_factor_output"})
    section.erase(part); // (its move is left)
  RecipeValue iterations = RecipeValue::list();
  iterations.push_back("iterations", "type");
  iterations.push_back(RecipeValue::list({5000.0}), "parameters");
  section.push_back(RecipeValue::list({named("mcmc_termination", iterations)}), "method");
  section.push_back(settings, "settings");
  recipe.push_back(named("a", section), "algorithms");
  recipe.push_back("ilike", "language");
  RunRequest request;
  request.entry = entry;
  request.recipe = recipe;
  request.options = options;
  request.number_of_threads = 4;
  return request;
}

// The same with a section that anneals in four steps, with 3 iterations of the move at each
static RunRequest request_for_smc(const RecipeValue &options)
{
  RunRequest request = request_for("SMC", named("particles", 2000.0), options);
  RecipeValue sequence = RecipeValue::list(), termination = RecipeValue::list();
  sequence.push_back("annealing", "type");
  sequence.push_back("power", "variables");
  sequence.push_back(RecipeValue::list({std::vector<double>{0.0, 0.1, 0.5, 1.0}}), "parameters");
  termination.push_back("iterations", "type");
  termination.push_back(RecipeValue::list({3.0}), "parameters");
  RecipeValue sections = request.recipe["algorithms"], section = sections["a"];
  section.set("method", RecipeValue::list({named("mcmc_termination", termination), named("smc_sequence", sequence)}));
  sections.set("a", section);
  request.recipe.set("algorithms", sections);
  return request;
}

static double value_of(const RunRequest &request, std::vector<Told> &said)
{
  return prepare_run(request, FrontEnd(), said)->run()["value"].as_double();
}

int main(int argc, char **argv)
{
  if (argc != 2)
  {
    std::cerr << "usage: run_core <folder for the results>" << std::endl;
    return 2;
  }
  const std::filesystem::path folder(argv[1]);
  std::ostringstream notes; // what the engine writes to std::clog
  std::streambuf *const clog_buffer = std::clog.rdbuf(notes.rdbuf());

  try
  {
    // exact values: y has covariance I + 9 (9 in every entry of the second part)
    const double n = double(y.size()), prior_variance = 9.0;
    double sum = 0.0;
    for (double value : y)
      sum += value;
    const double variance = 1.0 / (n + 1.0 / prior_variance), mean = variance * sum;
    const arma::mat covariance = arma::mat(y.size(), y.size(), arma::fill::eye) + prior_variance;
    // (its determinant and inverse are LAPACK's)
    const double evidence = dmvnorm(arma::colvec(y), arma::colvec(y.size(), arma::fill::zeros), covariance);
    check_close(evidence, -7.3230351034, 1e-9, "log evidence, by LAPACK");

    // the parser, and the C++ it writes
    const std::string text = "data { y = [1.3, 0.2, 0.9, 1.7, 0.4] }\n"
                             "model {\n  mu ~ norm(0, 3)\n  for (i in 1:5) y[i] ~ norm(mu, 1)\n}\n"
                             "algorithm a { importance_points = 100 }\n";
    const RecipeValue lowered = ilike_language_lower({text}, {"model.ilike"}, RecipeValue());
    check(lowered["generated_code"].as_string().find("ilike_model_log_likelihood_y") != std::string::npos,
          "a model file is parsed and its C++ written");

    // the whole of it, as it is compiled, with the functions checked and handed over by name
    const RecipeValue source = model_source(lowered, RecipeValue::list());
    check((source["text"].as_string().find("extern \"C\" void ilike_model_register(") != std::string::npos) &&
              (source["text"].as_string().find("Rcpp") == std::string::npos) && (source["types"].size() > 1),
          "the C++ of a model is written whole, with " + std::to_string(source["types"].size()) + " functions handed over and nothing of R");

    const RecipeValue calls = model_source(ilike_language_lower({"model { mu ~ norm(0, 1)\n factor l = py::f(mu, data) }\ndata { y = 1 }\n"}, {"calls.ilike"}, RecipeValue()), RecipeValue::list());
    check((calls["foreign"].size() == 1) && (calls["foreign"][0]["language"].as_string() == "py") && (calls["foreign"][0]["wanted"].as_string() == "numbers") &&
              (calls["foreign"][0]["arguments"].as_strings() == std::vector<std::string>({"parameters$mu", "data"})) && (calls["text"].as_string().find("Rcpp") == std::string::npos),
          "and that of a model with a function in Python, which has nothing of R or Python in it");

    // an error with no front end: the engine's own exception, with its message
    std::string message;
    try
    {
      model_source(ilike_language_lower({"model { prior p = density(log = cpp::f) }\ncpp {\ndouble f(const Data &data) { return 0.0; }\n}"}, {"wrong.ilike"}, RecipeValue()),
                   RecipeValue::list());
    }
    catch (const Error &error)
    {
      message = error.what();
    }
    check(message == "cpp::f (used as evaluate_log_prior): using variables from data not possible in a prior.", "a function that does not fit its use is refused: " + message);
    message.clear();
    try
    {
      ilike_language_lower({"model { mu ~ norm(0, }"}, {"wrong.ilike"}, RecipeValue());
    }
    catch (const Error &error)
    {
      message = error.what();
    }
    check(message.find("wrong.ilike") != std::string::npos, "a mistake in a model file is an ilike::Error: " + message);

    // the settings of an algorithm section, matched with the options that the
    // core knows for each entry point
    check(options_set_by_section("IS", {"importance_points", "seed", "particles"}, {"seed"}, false) ==
              std::vector<std::string>({"number_of_importance_points", "", ""}),
          "a section's settings: one is taken, one was given in the call, one is another algorithm's");
    message.clear();
    try
    {
      options_set_by_section("IS", {"particls"}, {}, false);
    }
    catch (const Error &error)
    {
      message = error.what();
    }
    check(message.find("The setting particls in the algorithm section is not a setting of this algorithm, or of any other") == 0,
          "a misspelt setting is refused: " + message);
    const RecipeValue described = describe_entry_points();
    check((described["MCMC"]["options"]["thin"]["default"].as_double() == 1.0) &&
              described["IS"]["options"]["number_of_importance_points"]["needed"].as_bool(),
          "the entry points are described, with " + std::to_string(described.size()) + " of them");
    check((described["KF"]["title"].as_string() == "Kalman filter") && (described["KF"]["section"].as_string() == "states") &&
              (described["KF"]["output"].as_string() == "gaussians"),
          "each has a title, the kind of section it runs and the kind of output it gives");
    check((likely_entry_point("\n  importance_points = 100\n", text) == "IS") && (likely_entry_point(" move m = metropolis(norm_rw(mu, 1)) ", text) == "MCMC") &&
              (likely_entry_point("sequence = annealing(p, [0, 1, 50])", text) == "maximise"),
          "the entry point that most likely runs a section is found from its text");

    // a compiled model hands over its functions, unless it was built with other settings
    {
      const std::unique_ptr<ModelLibrary> library = register_model(example_model);
      Parameters at;
      at["mu"] = arma::mat(1, 1, arma::fill::value(0.5));
      check((library->functions.size() == 2) && (library->functions[1].first == "log_prior_evaluate_log_prior") &&
                (reinterpret_cast<EvaluateLogDistributionPtr>(library->functions[1].second)(at) == log_prior(at)) && (library->setters.file == NULL),
            "a model hands over its functions by name");
      std::string called;
      const std::unique_ptr<ModelLibrary> calls_back = register_model(example_model, call_foreign, &called);
      Data two;
      two["y"] = arma::mat(2, 1, arma::fill::value(3.0));
      check((reinterpret_cast<EvaluateLogLikelihoodPtr>(calls_back->functions.at(2).second)(at, two) == 3.0) && (called == "0:parameters$mu,data"),
            "a function in another language is called back by the model");
      message.clear();
      try
      {
        register_model(model_of_other_settings);
      }
      catch (const Error &error)
      {
        message = error.what();
      }
      check(message.find("The compiled model does not fit this ilike: it differs in the size of Armadillo's whole numbers (8, and ilike's is 4)") == 0,
            "a model built with other settings is refused: " + message);
    }

    // a parsed model file made ready for a run of its section: the section's lines
    // among the recipe's, its settings apart, and the constants with the values given
    const RecipeValue parsed = ilike_language_lower(
        {"constants { real s = 3 }\ndata { y = 1 }\nmodel {\n  mu ~ norm(0, 2)\n  y ~ norm(mu, 1)\n}\n"
         "algorithm a {\n  move = metropolis(norm_rw(mu, s))\n  particles = 100\n}\n"}, {"model.ilike"}, RecipeValue());
    RecipeValue compiled = parsed["recipe"];
    for (const char *entry : {"algorithms", "constants", "declared_constants", "constant_types"})
      compiled.set(entry, parsed[entry]);
    std::vector<std::string> told;
    const PreparedRecipe prepared = prepare_recipe(compiled, {}, named("s", 0.5), PreparationOptions(), told);
    check(prepared.recipe.contains("m_proposal") && !prepared.recipe.contains("algorithms") && told.empty() &&
              (prepared.constants["s"].as_double() == 0.5) && (prepared.settings["particles"].as_double() == 100.0) &&
              compiled.contains("algorithms"),
          "a section and its constants are prepared for a run");
    message.clear();
    try
    {
      prepare_recipe(compiled, {"b"}, named("s", "a text"), PreparationOptions(), told);
    }
    catch (const Error &error)
    {
      message = error.what();
    }
    check(message.find("The recipe has no algorithm called b (algorithms: a).") == 0, "a section that is not there is refused: " + message);

    // the seed of a run given none
    const size_t seed = default_seed();
    check((seed < (size_t(1) << 53)) && (seed != default_seed()), "the default seed is below 2^53, and another at each call");

    // Tolerances: about five standard errors, of the kind given for the same
    // model in tests/testthat/checks/importance_sampling
    const double is_value = importance_sampling();
    check_close(is_value, evidence, 0.07, "importance sampling, log evidence");
    // the same algorithm by the operations of a front end: prepared with options from the call
    // and the section, and run. And chains, which write their results
    std::vector<Told> said;
    check(prepare_run(request_for("IS", named("importance_points", 20000.0), named("seed", 1.0)), FrontEnd(), said)->run()["value"].as_double() == is_value,
          "importance sampling, prepared from a section, gives the same value");
    RecipeValue on_threads = named("seed", 1.0);
    on_threads.push_back(true, "parallel");
    check(value_of(request_for("IS", named("importance_points", 20000.0), on_threads), said) == is_value, "the same on 4 threads, exactly");
    // SMC, whose sampler the core finds from the section
    const double smc_value = annealed_smc();
    check_close(smc_value, evidence, 0.2, "annealed SMC, log evidence");
    {
      const auto run = prepare_run(request_for_smc(named("seed", 1.0)), FrontEnd(), said);
      check((run->run()["value"].as_double() == smc_value) && (said.size() == 1) && !said[0].warning, "SMC, prepared from a section, gives the same value, with one note: " + (said.empty() ? "" : said[0].text));
      check(run->run()["value"].as_double() == smc_value, "a prepared run can be run again");
      check(value_of(request_for_smc(on_threads), said) == smc_value, "the same on 4 threads, exactly");
      said.clear();
    }
    // pairs of coupled chains: a termination is refused (each pair runs until its chains meet), and a run
    // is repeated for other pairs, as the rounds of a budget do
    {
      RunRequest request = request_for("unbiased_MCMC", named("pairs", 3.0), named("seed", 1.0));
      message.clear();
      try
      {
        prepare_run(request, FrontEnd(), said);
      }
      catch (const Error &error)
      {
        message = error.what();
      }
      check(message.find("unbiased_MCMC: the algorithm has a termination") == 0, "pairs of chains refuse a termination");
      RecipeValue sections = request.recipe["algorithms"], section = sections["a"];
      section.erase("method");
      sections.set("a", section);
      request.recipe.set("algorithms", sections);
      const auto run = prepare_run(request, FrontEnd(), said);
      const std::vector<int> times = run->run()["value"].as_ints(), fewer = run->run(named("pairs", 2))["value"].as_ints();
      request.options.set("pairs", 2.0);
      check((times.size() == 3) && (fewer == prepare_run(request, FrontEnd(), said)->run()["value"].as_ints()),
            "three pairs of chains meet, and the same run for two is that prepared for two");
      said.clear();
    }
    RecipeValue in_folder = named("seed", 1.0);
    in_folder.push_back("prepared", "results_name");
    in_folder.push_back(folder.string(), "results_path");
    std::filesystem::create_directories(folder);
    std::filesystem::remove_all(folder / "prepared");
    {
      const auto run = prepare_run(request_for("MCMC", named("chains", 4.0), in_folder), FrontEnd(), said);
      check((run->options["number_of_chains"].as_double() == 4.0) && std::filesystem::is_directory(folder / "prepared"), "chains are prepared, and their folder made");
      check(run->run().is_null() && !std::filesystem::is_empty(folder / "prepared") && said.empty(), "they are run, and write their results");
      // and these are read back as tables: one row for each number, and one for each point
      OutputRequest output;
      output.path = (folder / "prepared" / "ilike_smc" / "output.h5").string();
      output.as_chains = true;
      HeldTable longer, wide;
      const OutputSummary found = read_output(output, longer);
      output.wide = true;
      read_output(output, wide);
      check((found.chains == 4) && (longer.rows == 4 * found.longest) && (longer.integer["Chain"].back() == 4) && (longer.text["ParameterName"].rows.front() == "mu") &&
                (wide.names == std::vector<std::string>({"ExternalIndex", "Time", "Iteration", "Chain", "mu_1"})) && (wide.real["mu_1"] == longer.real["Value"]),
            "and the results are read back as tables of " + std::to_string(longer.rows) + " rows");
    }
    // a run that is only described: every setting as it would be used, and no folder
    {
      RunRequest request = request_for("MCMC", named("chains", 4.0), named("seed", 1.0));
      request.options.set("results_name", "described");
      request.options.set("results_path", folder.string());
      request.to_describe = true;
      const auto run = prepare_run(request, FrontEnd(), said);
      check((run->options["number_of_chains"].as_double() == 4.0) && (run->options["thin"].as_double() == 1.0) &&
                (run->options["termination"]["values"][0].as_double() == 5000.0) && !std::filesystem::exists(folder / "described"),
            "a run is described, with the settings of the section and the defaults, and no folder is made");
    }
    message.clear();
    try
    {
      prepare_run(request_for("MCMC", named("chains", 4.0), in_folder), FrontEnd(), said);
    }
    catch (const Error &error)
    {
      message = error.what();
    }
    check(message.find("already exists - cannot overwrite.") != std::string::npos, "a folder with results is not overwritten");

    // the four chains of 5000 iterations, read back
    HighFive::File file((folder / "prepared" / "ilike_smc" / "output.h5").string(), HighFive::File::ReadOnly);
    std::vector<std::vector<double>> points;
    file.getDataSet("/iteration/2/vector_points").read(points);
    double first = 0.0, second = 0.0;
    for (const std::vector<double> &point : points)
    {
      first += point.at(0) / double(points.size());
      second += point.at(0) * point.at(0) / double(points.size());
    }
    check(points.size() == 20000, "four chains of 5000 iterations, written as HDF5 and read back");
    check_close(first, mean, 0.035, "chains, posterior mean");
    check_close(second - first * first, variance, 0.025, "chains, posterior variance");

    // warnings and notes: standard error with no front end, then a front end's
    warning("a warning");
    ilike::message("a note");
    check(notes.str().find("Warning: a warning\na note\n") != std::string::npos,
          "with no front end, warnings and notes go to standard error");
    static std::string given;
    static int interrupt_checks = 0;
    Hooks hooks = {[](const std::string &text) { throw std::runtime_error("front end: " + text); },
                   [](const std::string &text) { given += "W " + text; },
                   [](const std::string &text) { given += "M " + text; },
                   []() { ++interrupt_checks; },
                   [](double, const std::string &) {}, [](double, const std::string &) {}, []() {}};
    install_hooks(hooks);
    warning("one;");
    ilike::message("two;");
    check(given == "W one;M two;", "a front end's functions for warnings and notes are called");
    message.clear();
    try
    {
      ilike::stop("three");
    }
    catch (const std::runtime_error &error)
    {
      message = error.what();
    }
    check(message == "front end: three", "a front end's function for errors is called");
    ilike_main_thread() = std::this_thread::get_id();
    value_of(request_for("IS", named("importance_points", 20000.0), on_threads), said);
    check(interrupt_checks > 0, "a run asks the front end whether to stop");
  }
  catch (const std::exception &error)
  {
    check(false, std::string("stopped by an error: ") + error.what());
  }
  std::clog.rdbuf(clog_buffer);
  std::cout << (failures == 0 ? "All passed." : std::to_string(failures) + " failed.") << std::endl;
  return failures == 0 ? 0 : 1;
}
