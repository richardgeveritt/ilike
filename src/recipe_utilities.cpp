#include "chunk_parallel.h"
#include "hooks.h"
#include <thread>
#include "recipe_internal.h"
#include "rqmc_points.h"
#include "core_functions.h"

// Start-of-run notes (dev/plan.md 3.11): each printed once per run, as a
// message (suppressMessages() hides them) — inner algorithms repeated them
// for every outer point. reset_informs() starts a new run (the R wrappers
// call it).
static std::set<std::string>& informed_notes()
{
  static std::set<std::string> notes;
  return notes;
}

// (FS1) while above zero, notes are neither printed nor recorded: set by
// QuietNotes while a filter is built only as a model (forward(inner)), whose
// particle-filter notes would not apply
int& quiet_notes()
{
  static int depth = 0;
  return depth;
}

void inform_once(const std::string &note)
{
  if (quiet_notes() > 0)
    return;
  // (dev/algorithms/smc.md DC-c) the front end's message only from the main thread,
  // outside parallel regions (the note is dropped elsewhere)
  if ((std::this_thread::get_id() != ilike_main_thread()) || (ilike_parallel_depth() > 0))
    return;
  if (informed_notes().insert(note).second)
    ilike::message(note);
}

void ilike::inform_from_run(const std::string &note)
{
  inform_once(note);
}

void ilike::reset_informs()
{
  informed_notes().clear();
}
// Case insensitive string comparison
// From
// https://stackoverflow.com/questions/11635/case-insensitive-string-comparison-in-c

bool ichar_equals(char a, char b) {
  return std::tolower(static_cast<unsigned char>(a)) ==
         std::tolower(static_cast<unsigned char>(b));
}

bool iequals(const std::string &a, const std::string &b) {
  return std::equal(a.begin(), a.end(), b.begin(), b.end(), ichar_equals);
}

std::vector<std::string> split(const std::string &str, const char delimiter) {
  std::vector<std::string> tokens;
  std::stringstream ss(str);
  std::string token;
  while (std::getline(ss, token, delimiter)) {
    tokens.push_back(token);
  }
  return tokens;
}

bool isDoubleInList(const RecipeValue &list, const std::string &name) {
  RecipeValue var = list[name];
  return (var).is_real() && (var).size() == 1;
}

bool isNumericVectorInList(const RecipeValue &list, const std::string &name) {
  RecipeValue var = list[name];
  return (var).is_vector() && (var).is_numeric();
}

bool isNumericMatrixInList(const RecipeValue &list, const std::string &name) {
  RecipeValue var = list[name];
  return (var).is_matrix() && (var).is_numeric();
}

// (GB2b, dev/algorithms/generalised-bayes.md) recipe$data_override, a named
// list of numbers set from R (tune_rate's train/test split, bootstrap
// resamples): each variable replaces (or adds) the data variable of its name.
// A vector is a column (one observation per row); a matrix keeps its shape.
// Sizes compiled into model statements (loop bounds from constants) are not
// changed by it.
void apply_data_override(const RecipeValue &model, Data &data) {
  if (!model.contains("data_override"))
    return;
  const RecipeValue &override = model["data_override"];
  if (!override.is_list())
    ilike::stop("data_override is a named list of numbers.");
  std::vector<std::string> names = override.names();
  for (size_t k = 0; k < override.size(); ++k) {
    if ((k >= names.size()) || names[k].empty())
      ilike::stop("data_override: every element is named after a data variable.");
    if (!override[k].is_numeric())
      ilike::stop("data_override: " + names[k] + " is not numeric.");
    arma::mat value = override[k].as_matrix();
    // (S2-a) a size the model fixed when compiling cannot change
    if (model.contains("fixed_sizes") && (data.find_vector(names[k]) != NULL)) {
      const std::vector<std::string> fixed = model["fixed_sizes"].as_strings();
      if (std::find(fixed.begin(), fixed.end(), names[k]) != fixed.end()) {
        const arma::mat &now = data[names[k]];
        if ((now.n_rows != value.n_rows) || (now.n_cols != value.n_cols))
          ilike::stop("the data " + names[k] + " have " + std::to_string(now.n_rows) + " x " + std::to_string(now.n_cols) +
               " elements, and the model fixes that size when compiling (length, nrow or ncol of " + names[k] +
               " is used where it must be known then: a parameter's size, an expression, or a loop that also reads a parameter "
               "by its index), so the new data must have the same size.");
      }
    }
    // (state-space.md RS, left item) read to their end by a loop over a number: another size would be read only in part
    if (model.contains("loop_sizes") && (data.find_vector(names[k]) != NULL)) {
      const std::vector<std::string> fixed = model["loop_sizes"].as_strings();
      if (std::find(fixed.begin(), fixed.end(), names[k]) != fixed.end()) {
        const arma::mat &now = data[names[k]];
        if ((now.n_rows != value.n_rows) || (now.n_cols != value.n_cols))
          ilike::stop("the data " + names[k] + " have " + std::to_string(now.n_rows) + " x " + std::to_string(now.n_cols) +
               " elements, and the model reads them to the end in a loop whose range is a number or a constant "
               "(e.g. for (i in 1:" + std::to_string(now.n_elem) + ")), fixed when compiling, so the new data must have the same size; "
               "to let the size change, write the loop over the data's size (for (i in 1:length(" + names[k] + "))).");
      }
    }
    data[names[k]] = value;
  }
}

Data get_data(const RecipeValue &model) {
  if (model.contains("data")) {
    RecipeValue data_list = model["data"];
    RecipeValue data_list0 = data_list[0];
    RecipeValue data_value = data_list0["data"];

    Data output = (data_value).function_pointer<DataPtr>()();
    // (C4960) what the function gives and a statement gives a distribution to
    // is data only if the file says so
    if (data_list0.contains("parameters"))
      for (const std::string &name : data_list0["parameters"].as_strings())
        if (output.find_vector(name) != NULL)
          ilike::stop("the function that gives the data returns " + name + ", but the data section does not name " + name + ", so its distribution "
               "in the model was read as a prior and " + name + " as a parameter. Name it in the data section, on a line of its own, with its type: real " +
               name + ", int " + name + ", vector " + name + " or matrix " + name + ". (If " + name + " is a parameter, the function should not return it.)");
    apply_data_override(model, output);
    return output;

  } else {
    Data output;
    apply_data_override(model, output);
    return output;
  }
}

// The arguments of the built-in simulation-based likelihoods and filters,
// bound by the registry (builtins.cpp; dev/plan.md 3.14, I2c) and returned
// in the order the factor-building code reads them.

RecipeValue get_abc_euclidean_uniform_parameter_info(const RecipeValue &model_parameters,
                                              const RecipeValue &current_sbi,
                                              const std::string &sbi_name) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  std::string scale_variable = a.has("scale_variable") ? a.variable("scale_variable") : std::string("");
  arma::colvec scale = a.has("scale") ? a.vector("scale") : arma::colvec();
  return RecipeValue::list({int(a.integer("number_of_points")), a.variable("tolerance_variable"),
                            a.real("tolerance"), a.logical("store_output"), scale_variable, scale,
                            a.logical("parallel"), int(a.integer("grain_size"))});
}

RecipeValue get_abc_lp_uniform_parameter_info(const RecipeValue &model_parameters,
                                       const RecipeValue &current_sbi,
                                       const std::string &sbi_name) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  std::string scale_variable = a.has("scale_variable") ? a.variable("scale_variable") : std::string("");
  arma::colvec scale = a.has("scale") ? a.vector("scale") : arma::colvec();
  return RecipeValue::list({int(a.integer("number_of_points")), a.variable("tolerance_variable"),
                            a.real("tolerance"), a.real("p"), a.logical("store_output"),
                            scale_variable, scale, a.logical("parallel"),
                            int(a.integer("grain_size"))});
}

// (NS-E, dev/algorithms/smc.md V4) the estimator names shared by SMC and
// EnKI, as EnsembleKalmanInversion's estimator types
size_t enk_estimator_type_from_name(const std::string &name, const std::string &who) {
  if (name == "product") return 0;
  if (name == "gaussian") return 1;
  if (name == "unbiased_gaussian") return 2;
  if (name == "path") return 3;
  if (name == "corrected_path") return 4;
  ilike::stop(who + ": estimator = " + name + " is not known (product, gaussian, unbiased_gaussian, path or corrected_path).");
}

RecipeValue get_abc_enki_parameter_info(const RecipeValue &model_parameters,
                                 const RecipeValue &current_sbi,
                                 const std::string &sbi_name) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  std::string scale_variable = a.has("scale_variable") ? a.variable("scale_variable") : std::string("");
  arma::colvec scale = a.has("scale") ? a.vector("scale") : arma::colvec();
  // (NS-E) estimator = name, or the integer estimator_type (kept)
  int estimator_type;
  if (a.has("estimator") && a.has("estimator_type"))
    ilike::stop("ienki_abc: give estimator = name or estimator_type = integer, not both.");
  else if (a.has("estimator"))
    estimator_type = int(enk_estimator_type_from_name(a.string("estimator"), "ienki_abc"));
  else if (a.has("estimator_type"))
    estimator_type = int(a.integer("estimator_type"));
  else
    ilike::stop("ienki_abc: the estimator is needed (estimator = product, gaussian, unbiased_gaussian, path or corrected_path).");
  return RecipeValue::list({int(a.integer("number_of_points")), estimator_type,
                            a.variable("tolerance_variable"), a.real("epsilon"), a.string("shifter"),
                            size_t(a.integer("number_of_targets")), a.real("significance_level"),
                            int(a.integer("lag")), scale_variable, scale, a.logical("on_summary"),
                            a.logical("parallel"), int(a.integer("grain_size"))});
}

RecipeValue get_sl_parameter_info(const RecipeValue &model_parameters,
                           const RecipeValue &current_sbi,
                           const std::string &sbi_name) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  return RecipeValue::list({int(a.integer("number_of_points")), a.logical("unbiased"),
                            a.logical("store_output"), a.logical("parallel"),
                            int(a.integer("grain_size"))});
}

// (GB7) wasserstein_abc, mmd_abc: {points, tolerance variable, tolerance,
// gaussian kernel, store_output, parallel, grain_size} and the discrepancy
RecipeValue get_discrepancy_abc_info(const RecipeValue &model_parameters, const RecipeValue &current_sbi,
                                     const std::string &sbi_name, DiscrepancySpec &spec) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  spec = DiscrepancySpec();
  if (sbi_name == "wasserstein_abc") {
    spec.kind = "wasserstein";
    spec.p = a.real("p");
    spec.method = a.string("method");
    if ((spec.method != "exact") && (spec.method != "sort") && (spec.method != "hilbert") && (spec.method != "swapping"))
      ilike::stop("wasserstein_abc(method = …): exact, sort, hilbert or swapping.");
    if (a.has("curve"))
      spec.curve = a.real("curve");
  } else {
    spec.kind = "mmd";
    if (a.has("bandwidth")) {
      spec.bandwidth = a.real("bandwidth");
      if (!(spec.bandwidth > 0.0))
        ilike::stop("mmd_abc: the bandwidth is positive.");
    }
  }
  if (a.has("lags")) {
    arma::colvec lags = a.vector("lags");
    for (double l : lags) {
      if (!(l >= 0.0) || (l != std::floor(l)))
        ilike::stop(sbi_name + "(lags = …): the lags are whole numbers, 0 or more.");
      spec.lags.push_back(unsigned(l));
    }
  }
  std::string kernel = a.string("kernel");
  if ((kernel != "uniform") && (kernel != "gaussian"))
    ilike::stop(sbi_name + "(kernel = …): uniform or gaussian.");
  return RecipeValue::list({int(a.integer("number_of_points")), a.variable("tolerance_variable"), a.real("tolerance"),
                            kernel == "gaussian", a.logical("store_output"), a.logical("parallel"),
                            int(a.integer("grain_size"))});
}

// (GB1) energy_score, kernel_score, mmd: {points, kind (0 energy, 1 kernel,
// 2 mmd), beta, bandwidth (-1: the median heuristic), V-statistic, rate,
// store_output, parallel, grain_size}
RecipeValue get_scoring_rule_parameter_info(const RecipeValue &model_parameters,
                                            const RecipeValue &current_sbi,
                                            const std::string &sbi_name) {
  BuiltinArguments a = bind_builtin(current_sbi, BuiltinRole::SBILikelihood, model_parameters);
  int kind = (sbi_name == "energy_score") ? 0 : ((sbi_name == "kernel_score") ? 1 : 2);
  double beta = (kind == 0) ? a.real("beta") : 1.0;
  if (!(beta > 0.0))
    ilike::stop("energy_score: beta is in (0, 2] (beta = 1 by default).");
  double bandwidth = -1.0;
  if ((kind != 0) && a.has("bandwidth")) {
    bandwidth = a.real("bandwidth");
    if (!(bandwidth > 0.0))
      ilike::stop(sbi_name + ": the bandwidth is positive.");
  }
  bool v_statistic = false;
  if (kind == 2) {
    std::string statistic = a.string("statistic");
    if ((statistic != "u") && (statistic != "v"))
      ilike::stop("mmd: statistic is u (unbiased) or v.");
    v_statistic = (statistic == "v");
  }
  return RecipeValue::list({int(a.integer("number_of_points")), kind, beta, bandwidth, v_statistic,
                            a.real("rate"), a.logical("store_output"), a.logical("parallel"),
                            int(a.integer("grain_size"))});
}

// an algorithmic likelihood's call, with the inner model's file (kept by
// the parser as model_file) as its first argument
static BuiltinArguments bind_algorithmic_likelihood(const RecipeValue &current_likelihood,
                                                    const RecipeValue &model_parameters) {
  RecipeValue node = RecipeValue::list();
  node.push_back(current_likelihood["type"], "type");
  if (current_likelihood.contains("model_file"))
    node.push_back(current_likelihood["model_file"], "variables");
  if (current_likelihood.contains("parameters"))
    node.push_back(current_likelihood["parameters"], "parameters");
  return bind_builtin(node, BuiltinRole::AlgorithmicLikelihood, model_parameters);
}

RecipeValue get_kf_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood,
                 const std::string &likelihood_name) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  return RecipeValue::list({int(a.integer("iterations_to_store")), a.real("steady_state")});
}

// (FS1, dev/algorithms/state-space.md FS) forward(inner, states = K): K, or 0
size_t get_forward_states(const RecipeValue &model_parameters, const RecipeValue &current_likelihood) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  return size_t(a.integer("states"));
}

// (dev/algorithms/kalman.md QM-12) enkf(…, latent_random_numbers = …): the
// latent integral's draws, rqmc (the default; Owen scrambling) or independent
static double latent_random_numbers(const std::string &name)
{
  if (name == "rqmc")
    return double(RQMCPoints::owen);
  if (name == "independent")
    return 0.0;
  ilike::stop("enkf(…, latent_random_numbers = …) is rqmc (the default: quasi-random draws) or independent, not '" + name + "'.");
}

RecipeValue get_enkf_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood,
                   const std::string &likelihood_name) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  // (C267) increase = exchange(below, multiply, max): below < 0 for no
  // exchange, max 0 for no limit
  double below = a.given("exchange_below") ? a.real("exchange_below") : -1.0;
  double multiply = a.real("exchange_multiply");
  size_t maximum = a.given("exchange_max") ? size_t(a.integer("exchange_max")) : size_t(0);
  return RecipeValue::list({size_t(a.integer("ensemble_members")), a.string("shifter"),
                            int(a.integer("iterations_to_store")), a.logical("parallel"),
                            size_t(a.integer("grain_size")), below, multiply, maximum,
                            a.logical("correlated"), size_t(a.integer("refresh")),
                            a.given("crank_nicolson_sd") ? a.real("crank_nicolson_sd") : 0.0,
                            a.string("estimator"), a.string("random_numbers"), a.string("rqmc_scramble"),
                            size_t(a.integer("latent_draws")), size_t(a.integer("sweeps")),
                            latent_random_numbers(a.string("latent_random_numbers"))});
}

// (dev/algorithms/kalman.md QM-5) an ensemble Kalman filter's estimator
// (enkf(…, estimator = …), EnKF()'s estimator): true for unbiased_gaussian
bool enkf_unbiased_density(const std::string &name)
{
  if (name == "gaussian")
    return false;
  if (name == "unbiased_gaussian")
    return true;
  ilike::stop("The ensemble Kalman filter's estimator is gaussian (the default) or unbiased_gaussian, not '" + name + "'.");
}

// (dev/algorithms/kalman.md QM-4) an ensemble Kalman filter's random
// numbers (enkf(…, random_numbers = …), EnKF()'s random_numbers): 0 for
// independent ones, else the scrambling of the quasi-random points
int enkf_random_numbers(const std::string &name, const std::string &scramble, const std::string &who)
{
  if (name == "independent")
    return 0;
  if (name != "rqmc")
    ilike::stop(who + "'s random_numbers is independent (the default) or rqmc, not '" + name + "'.");
  if (scramble == "owen")
    return RQMCPoints::owen;
  if (scramble == "shift")
    return RQMCPoints::shift;
  ilike::stop("rqmc(scramble = …) is owen (the default) or shift, not '" + scramble + "'.");
}

// integrate u with smc(particles = N, …) (dev/plan.md 3.21, (c1))
RecipeValue get_integrate_smc_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  const std::string anneal = a.string("anneal");
  if ((anneal != "outside") && (anneal != "inside"))
    ilike::stop("integrate … with smc(…, anneal = …): anneal is inside or outside.");
  return RecipeValue::list({size_t(a.integer("particles")), a.logical("parallel"), size_t(a.integer("grain_size")),
                            a.logical("keep"), RecipeValue(anneal)});
}

// integrate u with is(points = N) (dev/plan.md 3.21, step (b))
// (I1, C553) integrate x with laplace(…): tolerance, max_iterations
RecipeValue get_laplace_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  const std::string sparse = a.string("sparse");
  if ((sparse != "auto") && (sparse != "true") && (sparse != "false"))
    ilike::stop("integrate … with laplace(…, sparse = …): sparse is auto, true or false.");
  const std::string hessian = a.string("hessian");
  if ((hessian != "exact") && (hessian != "differences"))
    ilike::stop("integrate … with laplace(…, hessian = …): hessian is exact or differences.");
  return RecipeValue::list({a.real("tolerance"), double(a.integer("max_iterations")), RecipeValue(sparse), RecipeValue(hessian),
                            double(current_likelihood.contains("rank_one_factor") ? current_likelihood["rank_one_factor"].as_double() : -1.0),
                            RecipeValue(current_likelihood.contains("constraint") ? current_likelihood["constraint"].as_string() : std::string("none"))});
}

RecipeValue get_is_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  const std::string anneal = a.string("anneal");
  if ((anneal != "outside") && (anneal != "inside"))
    ilike::stop("integrate … with is(…, anneal = …): anneal is inside or outside.");
  // (P7 stage 3) smoothing = pareto | none
  const std::string smoothing = a.string("smoothing");
  if ((smoothing != "pareto") && (smoothing != "none"))
    ilike::stop("integrate … with is(…, smoothing = …): smoothing is pareto or none.");
  // (R2c) as = P: the points are P's rows ("" without)
  return RecipeValue::list({size_t(a.integer("points")), a.logical("parallel"), size_t(a.integer("grain_size")),
                            a.logical("keep"), RecipeValue(anneal), RecipeValue(a.string("as")),
                            RecipeValue(smoothing),
                            // (dev/algorithms/abc.md QM-A1) 0 (independent) or RQMCPoints' scramble
                            double(enkf_random_numbers(a.string("random_numbers"), a.string("rqmc_scramble"), "integrate … with is(…)"))});
}

std::vector<std::string> inner_state_names(const RecipeValue &model)
{
  std::vector<std::string> names;
  if (!model.contains("transition_model"))
    return names;
  const RecipeValue &transitions = model["transition_model"];
  for (size_t i = 0; i < transitions.size(); ++i)
    if (transitions[i].is_list() && transitions[i].contains("transition_variable"))
      for (const std::string &v : split_path_names(transitions[i]["transition_variable"].as_string()))
        if (std::find(names.begin(), names.end(), v) == names.end())
          names.push_back(v);
  return names;
}

std::vector<std::string> split_path_names(const std::string &joined)
{
  std::vector<std::string> names;
  std::string current;
  for (char ch : joined + ",")
  {
    if (ch == ',')
    {
      if (!current.empty())
        names.push_back(current);
      current.clear();
    }
    else
      current += ch;
  }
  return names;
}

RecipeValue get_pf_info(const RecipeValue &model_parameters, const RecipeValue &current_likelihood,
                 const std::string &likelihood_name) {
  BuiltinArguments a = bind_algorithmic_likelihood(current_likelihood, model_parameters);
  // iterations_to_store defaults to 1: keep the final generation (its points
  // and weights) for each outer point (owner, 2026-11-15); grain_size to 64,
  // as PF() (dev/plan.md 2.6b, G5)
  // (dev/plan.md 3.21 (c2''), F2) increase = exchange(below, multiply, max):
  // below < 0 for no exchange, max 0 for no limit
  double below = a.given("exchange_below") ? a.real("exchange_below") : -1.0;
  double multiply = a.real("exchange_multiply");
  size_t maximum = a.given("exchange_max") ? size_t(a.integer("exchange_max")) : size_t(0);
  return RecipeValue::list({size_t(a.integer("particles")), int(a.integer("iterations_to_store")),
                            a.logical("parallel"), size_t(a.integer("grain_size")),
                            below, multiply, maximum, a.logical("correlated"),
                            a.given("crank_nicolson_sd") ? a.real("crank_nicolson_sd") : 0.0,
                            a.string("random_numbers"), a.string("rqmc_scramble")});
}

std::vector<size_t> get_enk_likelihood_indices(const RecipeValue &model,
                                               const RecipeValue &model_parameters) {
  std::vector<size_t> enk_likelihood_indices;
  if (model.contains("method")) {
    RecipeValue method_info = model["method"];

    for (size_t i = 0; i < method_info.size(); ++i) {
      RecipeValue current_method = method_info[i];
      if (current_method.contains("enk_likelihood_index")) {
        std::vector<double> indices;

        RecipeValue index_info_value = current_method["enk_likelihood_index"];
        indices = numbers_from((index_info_value).function_pointer<NumericVectorPtr>());

        enk_likelihood_indices.reserve(indices.size());
        for (size_t j = 0; j < indices.size(); ++j) {
          enk_likelihood_indices.push_back(indices[j]-1);
        }

        return enk_likelihood_indices;
      }
    }
  } else {
    return enk_likelihood_indices;
  }

  return enk_likelihood_indices;
}

RecipeValue get_ssm_info(const RecipeValue &model, const RecipeValue &model_parameters, const Data *data) {
  if (!model.contains("method"))
    ilike::stop("Method not found in model.");
  RecipeValue method_info = model["method"];
  for (size_t i = 0; i < method_info.size(); ++i) {
    RecipeValue current_method = method_info[i];
    if (current_method.contains("ssm")) {
      BuiltinArguments a = bind_builtin(current_method["ssm"], BuiltinRole::SSM, model_parameters);
      long last_index = a.integer("last_index");
      // (state-space.md RS) a last index written as a data size plus a whole
      // number (length(y) - 1): the data's, when the filter is built (a data
      // override included); the number in the recipe is the size when compiled
      if ((data != nullptr) && current_method.contains("last_index_size")) {
        const RecipeValue &size = current_method["last_index_size"];
        const std::string name = size["name"].as_string();
        const std::string f = size["function"].as_string();
        const arma::mat *value = data->find_vector(name);
        if (value == NULL)
          ilike::stop("ssm(…): the last index is the size of " + name + ", which is not in the data.");
        const double n = (f == "nrow") ? double(value->n_rows) : ((f == "ncol") ? double(value->n_cols) : double(value->n_elem));
        last_index = long(n + size["offset"].as_double());
        if (last_index < a.integer("first_index"))
          ilike::stop("ssm(…): the last index, " + f + "(" + name + ") " + ((size["offset"].as_double() < 0) ? "- " : "+ ") +
               std::to_string(long(std::fabs(size["offset"].as_double()))) + " = " + std::to_string(last_index) +
               ", is before the first index.");
      }
      return RecipeValue::list({a.variable("index"), size_t(a.integer("first_index")),
                                size_t(last_index), a.variable("time"),
                                a.real("initial_time"), a.variable("time_difference"),
                                a.real("time_step"), size_t(a.integer("predictions_per_update"))});
    }
  }
  ilike::stop("SSM not found in model.");
}

bool is_linear_gaussian_data_model(const RecipeValue &current_factor) {
  return current_factor.contains("linear_gaussian_data_covariance") ||
         current_factor.contains("linear_gaussian_data_model");
}

bool is_linear_gaussian_transition_model(const RecipeValue &current_factor) {
  return current_factor.contains(
             "linear_gaussian_transition_covariance") ||
         current_factor.contains("linear_gaussian_transition_model");
}

// The one-line built-in: (first variable, [second variable,] matrix, covariance).
RecipeValue get_one_line_linear_gaussian(const RecipeValue &current_factor,
                                  const std::string &block_name,
                                  size_t number_of_variables,
                                  const RecipeValue &model_parameters) {
  if (!(current_factor[block_name]).is_list())
    ilike::stop(block_name + ": invalid specification.");
  BuiltinRole role = (number_of_variables == 2) ? BuiltinRole::LinearGaussianDataModel
                                                : BuiltinRole::LinearGaussianTransitionModel;
  BuiltinArguments a = bind_builtin(current_factor[block_name], role, model_parameters);
  std::string first_variable = a.variable("variable");
  std::string second_variable =
      (number_of_variables == 2) ? a.string("state_variables") : first_variable;
  return RecipeValue::list({first_variable, second_variable, a.matrix("matrix"),
                            a.matrix("covariance")});
}

LinearGaussianSpec get_linear_gaussian_data_model(const RecipeValue &current_factor,
                                                  const RecipeValue &model_parameters) {
  LinearGaussianSpec spec;
  if (current_factor.contains("linear_gaussian_data_model")) {
    RecipeValue info = get_one_line_linear_gaussian(
        current_factor, "linear_gaussian_data_model", 2, model_parameters);
    spec.variable = (info[0]).as_string();
    spec.state_variable_string = (info[1]).as_string();
    spec.matrix = (info[2]).as_matrix();
    spec.covariance = (info[3]).as_matrix();
  } else {
    if (!current_factor.contains("linear_gaussian_data_matrix"))
      ilike::stop("linear_gaussian_data must contain both matrix and covariance.");
    if (!current_factor.contains("type"))
      ilike::stop("linear_gaussian_data must contain a type.");
    if (!current_factor.contains("linear_gaussian_data_variable"))
      ilike::stop("linear_gaussian_data must contain linear_gaussian_data_variable.");
    if (!current_factor.contains(
            "linear_gaussian_data_state_variable"))
      ilike::stop("linear_gaussian_data must contain "
           "linear_gaussian_data_state_variable.");
    RecipeValue matrix_value = current_factor["linear_gaussian_data_matrix"];
    RecipeValue covariance_value = current_factor["linear_gaussian_data_covariance"];
    spec.variable = (current_factor["linear_gaussian_data_variable"]).function_pointer<StringPtr>()();
    spec.state_variable_string =
        (current_factor["linear_gaussian_data_state_variable"]).function_pointer<StringPtr>()();
    size_t type = current_factor["type"];
    if (type == 1) {
      spec.matrix = (matrix_value).function_pointer<GetNoParamsMatrixPtr>()();
      spec.covariance = (covariance_value).function_pointer<GetNoParamsMatrixPtr>()();
    } else if (type == 2) {
      spec.is_function = true;
      spec.matrix_function = (matrix_value).function_pointer<GetMatrixPtr>();
      spec.covariance_function = (covariance_value).function_pointer<GetMatrixPtr>();
    } else {
      ilike::stop("linear_gaussian_data specificiation is invalid.");
    }
  }
  spec.state_variables = split(spec.state_variable_string, ';');
  return spec;
}

LinearGaussianSpec
get_linear_gaussian_transition_model(const RecipeValue &current_factor,
                                     const RecipeValue &model_parameters,
                                     bool variable_required) {
  LinearGaussianSpec spec;
  if (current_factor.contains("linear_gaussian_transition_model")) {
    RecipeValue info = get_one_line_linear_gaussian(
        current_factor, "linear_gaussian_transition_model", 1,
        model_parameters);
    spec.variable = (info[0]).as_string();
    spec.matrix = (info[2]).as_matrix();
    spec.covariance = (info[3]).as_matrix();
  } else {
    if (!current_factor.contains("linear_gaussian_transition_matrix"))
      ilike::stop("linear_gaussian must contain both matrix and covariance.");
    if (!current_factor.contains("type"))
      ilike::stop("linear_gaussian must contain a type.");
    if (current_factor.contains(
            "linear_gaussian_transition_variable"))
      spec.variable =
          (current_factor["linear_gaussian_transition_variable"]).function_pointer<StringPtr>()();
    else if (variable_required)
      ilike::stop("linear_gaussian must contain linear_gaussian_transition_variable.");
    RecipeValue matrix_value = current_factor["linear_gaussian_transition_matrix"];
    RecipeValue covariance_value =
        current_factor["linear_gaussian_transition_covariance"];
    size_t type = current_factor["type"];
    if (type == 1) {
      spec.matrix = (matrix_value).function_pointer<GetNoParamsMatrixPtr>()();
      spec.covariance = (covariance_value).function_pointer<GetNoParamsMatrixPtr>()();
    } else if (type == 2) {
      spec.is_function = true;
      spec.matrix_function = (matrix_value).function_pointer<GetMatrixPtr>();
      spec.covariance_function = (covariance_value).function_pointer<GetMatrixPtr>();
    } else {
      ilike::stop("linear_gaussian specificiation is invalid.");
    }
  }
  spec.state_variable_string = spec.variable;
  spec.state_variables = std::vector<std::string>(1, spec.variable);
  return spec;
}


// A line of an algorithm section becomes an entry of the recipe, or an entry
// of its list of methods (sequence, termination, target, ...). Each algorithm
// reads the entries it knows while it is built, and passed over the rest
// without a word (bridges in KF, a proposal with a tree). The recipe notes the
// names looked up in it (RecipeValue::track_lookups), and the R functions
// note what they read themselves. So, once the algorithm is built and before
// it runs, an entry the section set that nobody looked up is one this
// algorithm does not use.
void check_section_keys(const RecipeValue &model, const std::string &who)
{
  if (!model.is_list() || !model.contains("ilike_section_keys"))
    return;
  // what the compiler notes for itself in a section: not lines of the user's
  static const std::set<std::string> notes = {"unmoved_variables", "unknown_changes", "moved_on_scale", "method",
                                              "prior_supports", "likelihood_supports"};
  // the words a user writes
  static const std::map<std::string, std::string> words = {
    {"smc_sequence", "sequence"}, {"enk_sequence", "sequence"}, {"mcmc_termination", "termination"}, {"smc_termination", "termination"},
    {"adaptive_target", "target"}, {"adaptive_resampling", "resampling"}, {"enk_shifter", "shifter"}, {"mcmc_weights", "weights"},
    {"is_proposal", "proposal"}, {"order_of_mcmc", "move"}, {"m_proposal", "move"}, {"mh_proposal", "move"}, {"imh_proposal", "move"},
    {"unadjusted_proposal", "move"}, {"smc_kernel", "kernel"}, {"ode_solver", "solver"}, {"dc_tree", "tree"},
    {"enk_likelihood_index", "likelihood"}};
  auto word = [&](const std::string &key) { auto found = words.find(key); return (found == words.end()) ? key : found->second; };
  // (what the front end's own code read: it puts the names in the recipe that it gives the engine)
  std::vector<std::string> in_r;
  if (model.contains("ilike_read_by_front_end"))
    in_r = model["ilike_read_by_front_end"].as_strings();
  auto read_in_r = [&](const std::string &key) { return std::find(in_r.begin(), in_r.end(), key) != in_r.end(); };
  std::set<std::string> unread;
  if (!model["ilike_section_keys"].is_null())
    for (const std::string &key : model["ilike_section_keys"].as_strings())
    {
      if (notes.count(key) || (key.rfind("ilike_", 0) == 0) || model.was_looked_up(key) || read_in_r(key))
        continue;
      // (an entry with nothing in it, such as the order of no moves, is not a line)
      if (!model.contains(key) || model[key].is_null() || (model[key].is_vector() && (model[key].size() == 0)))
        continue;
      unread.insert(key);
    }
  if (model.contains("ilike_section_methods") && !model["ilike_section_methods"].is_null() && model.contains("method") &&
      model["method"].is_list())
  {
    const std::vector<std::string> set = model["ilike_section_methods"].as_strings();
    std::set<std::string> read;
    const RecipeValue &methods = model["method"];
    for (size_t i = 0; i < methods.size(); ++i)
      for (const std::string &key : set)
        if (methods[i].is_list() && methods[i].was_looked_up(key))
          read.insert(key);
    // (a sequence line is kept twice, for SMC and for ensemble Kalman inversion: one reader is enough)
    // (a chain holds an annealing at one power: the compiler writes that as an entry of its own, which MCMC reads)
    const bool sequence_read = read.count("smc_sequence") || read.count("enk_sequence") || read_in_r("smc_sequence") || read_in_r("enk_sequence") ||
                               model.was_looked_up("ilike_held_annealing");
    for (const std::string &key : set)
    {
      if (read.count(key) || read_in_r(key) || notes.count(key))
        continue;
      if (((key == "smc_sequence") || (key == "enk_sequence")) && (sequence_read || unread.count("smc_sequence")))
        continue;
      unread.insert(key);
    }
  }
  // One section may hold the lines that several algorithms need, and be run
  // by each of them (owner, 2026-12-26): an algorithm passes over a line that
  // is another's, such as the moves and the sequence of SMC when importance
  // sampling runs the section. So a line is refused only when it is not one
  // of the entries below, each of which some algorithm reads: that is, an
  // entry that nothing is known to read. A new line of the language needs
  // its entry added here, with the algorithm that reads it.
  // (A line that an algorithm ought to use and cannot, such as bridges in the
  // Kalman filter, has a refusal of its own where that algorithm starts.)
  static const std::set<std::string> read_by_some_algorithm = {
    // chains and the moves of SMC
    "order_of_mcmc", "m_proposal", "mh_proposal", "imh_proposal", "unadjusted_proposal", "mcmc_termination", "mcmc_weights",
    "transformations", "subspaces", "subspace_points", "saem", "pgd", "ode_solver",
    // importance sampling and SMC
    "is_proposal", "smc_sequence", "smc_termination", "smc_kernel", "adaptive_target", "adaptive_resampling", "resampling_scheme",
    "smoothing", "smoothing_above", "annealing_from", "annealing_objective", "level_set_objective", "scheme", "tsmc", "dc_tree",
    // filters and ensemble Kalman methods
    "bridges", "lookahead", "transition_proposal", "twisting", "enk_sequence", "enk_shifter", "enk_likelihood_index"};
  std::set<std::string> said;
  for (const std::string &key : unread)
  {
    if (read_by_some_algorithm.count(key))
      continue;
    const std::string line = word(key);
    if (!said.insert(line).second)
      continue;
    setting_not_read(who + ": the entry \"" + line + "\" of the algorithm section is not read by this algorithm, or by any other "
                     "(it would have no effect). Remove it.");
  }
}
