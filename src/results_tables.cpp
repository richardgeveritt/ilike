#include "results_reader.h"
#include "results_datasets.h"
#include <cmath>
#include <filesystem>
#include <numeric>
#include <set>

// The smaller tables of a results folder: what its moves, adaptors and filters recorded.

namespace ilike
{

namespace
{

// a dataset of rows and columns, as the file holds it (row by row)
struct Rows
{
  size_t rows = 0, columns = 0;
  std::vector<double> values;
  double operator()(size_t row, size_t column) const { return this->values[row * this->columns + column]; }
};

Rows rows_of(const HighFive::Group &group, const std::string &name)
{
  const HighFive::DataSet dataset = group.getDataSet(name);
  const std::vector<size_t> shape = dataset.getDimensions();
  Rows output;
  output.rows = shape.at(0);
  output.columns = (shape.size() > 1) ? shape[1] : 1;
  output.values = numbers_of(dataset);
  return output;
}

bool has_names(const HighFive::Group &group, const std::string &name) { return group.hasAttribute(name) || group.exist(name); }

class TableReader
{
public:

  TableReader(const TableRequest &request_in, TableMaker &table_in) : request(request_in), table(table_in) {}

  void read(std::vector<std::pair<int, arma::mat>> *covariances)
  {
    const std::string &name = this->request.table;
    if (name == "filter")
      this->read_filter(covariances);
    else if ((name == "adaptation") || (name == "adaptation_final"))
      this->read_adaptation(name == "adaptation_final");
    else if ((name == "diagnostics_of_chains") || (name == "diagnostics_of_particles"))
      this->read_diagnostics(name == "diagnostics_of_chains");
    else if ((name == "skeleton_of_chains") || (name == "skeleton_of_particles"))
      this->read_skeleton(name == "skeleton_of_chains");
    else if (name == "tuning")
      this->read_tuning();
    else if (name == "inner_particles")
      this->read_inner_particles();
    else
      ilike::stop("There is no table of results called " + name + ".");
  }

private:

  const TableRequest &request;
  TableMaker &table;
  std::unique_ptr<HighFive::File> file;

  [[noreturn]] void refuse(const std::string &why) const { ilike::stop(this->request.who + ": " + why); }

  // the top of the output file; otherwise: what is said if there is none
  HighFive::Group open(const std::string &kind, const std::string &otherwise)
  {
    const std::string path = this->request.folder + "/ilike_" + kind + "/output.h5";
    if (!std::filesystem::exists(path))
      ilike::stop(otherwise.empty() ? "HDF5 output file not found: " + path : otherwise);
    this->file.reset(new HighFive::File(path, HighFive::File::ReadOnly));
    return this->file->getGroup("/");
  }

  static HighFive::Group iteration(const HighFive::Group &top, int target) { return top.getGroup("iteration/" + std::to_string(target)); }

  // the one target asked for, or the last
  int one_target(const std::vector<int> &stored) const
  {
    const int target = this->request.every_target ? stored.back() : this->request.targets.at(0);
    if (std::find(stored.begin(), stored.end(), target) == stored.end())
      this->refuse("there is no iteration " + std::to_string(target) + ".");
    return target;
  }

  // ---- a Kalman filter

  void read_filter(std::vector<std::pair<int, arma::mat>> *covariances)
  {
    const HighFive::Group top = this->open("kf", this->request.who + ": there is no Kalman filter output in " + this->request.folder + ".");
    const std::vector<std::string> names = names_in(top, "variable_names");
    const std::vector<size_t> sizes = attribute_of<size_t>(top, "variable_sizes");
    const std::vector<double> evidence = numbers_of(top, "log_likelihood");
    const std::vector<int> stored = stored_targets(top);
    std::vector<int> name, dimension;
    for (size_t v = 0; v < names.size(); ++v)
      for (size_t j = 1; j <= sizes.at(v); ++j)
      {
        name.push_back(int(v));
        dimension.push_back(int(j));
      }
    const size_t d = name.size();
    std::vector<std::string> parameters;
    for (int target : stored)
      parameters.push_back(texts_of(iteration(top, target).getDataSet("schedule_parameters")).at(0));
    Layout layout;
    layout.rows = d * stored.size();
    layout.add("Target", ColumnKind::Integer);
    layout.add("TargetParameters", ColumnKind::Text, parameters);
    layout.add("NormalisingConstant", ColumnKind::Real);
    layout.add("ParameterName", ColumnKind::Text, names);
    layout.add("Dimension", ColumnKind::Integer);
    for (const char *column : {"Mean", "SD", "PredictedMean", "PredictedSD"})
      layout.add(column, ColumnKind::Real);
    const Block block = make_columns(this->table, {&layout})[0];
    block.texts("ParameterName").fill(0, name, stored.size());
    for (size_t t = 0; t < stored.size(); ++t)
    {
      const HighFive::Group group = iteration(top, stored[t]);
      const size_t start = t * d;
      block.texts("TargetParameters").fill(start, {int(t)}, d);
      const std::vector<double> mean = numbers_of(group, "posterior_means"), predicted = numbers_of(group, "predicted_means");
      const Rows covariance = rows_of(group, "posterior_covariances"), predicted_covariance = rows_of(group, "predicted_covariances");
      for (size_t i = 0; i < d; ++i)
      {
        block.integers("Target")[start + i] = stored[t];
        block.reals("NormalisingConstant")[start + i] = (t < evidence.size()) ? evidence[t] : this->table.missing;
        block.integers("Dimension")[start + i] = dimension[i];
        block.reals("Mean")[start + i] = mean.at(i);
        block.reals("SD")[start + i] = std::sqrt(covariance(i, i));
        block.reals("PredictedMean")[start + i] = predicted.at(i);
        block.reals("PredictedSD")[start + i] = std::sqrt(predicted_covariance(i, i));
      }
      if (covariances != NULL)
      {
        arma::mat values(covariance.rows, covariance.columns);
        for (size_t i = 0; i < covariance.rows; ++i)
          for (size_t j = 0; j < covariance.columns; ++j)
            values(i, j) = covariance(i, j);
        covariances->emplace_back(stored[t], std::move(values));
      }
    }
  }

  // ---- the adaptors

  void read_adaptation(bool final)
  {
    const HighFive::Group top = this->open("smc", "");
    if (!has_names(top, "adaptation_trace_names"))
      this->refuse("the output holds no adaptation (no adaptive MCMC move was used).");
    const std::vector<int> stored = stored_targets(top);
    const int target = this->one_target(stored);
    const HighFive::Group group = iteration(top, target);
    if (!group.exist("adaptation_trace"))
      this->refuse("iteration " + std::to_string(target) + " holds no adaptation.");
    const std::vector<std::string> names = names_in(top, final ? "adaptation_final_names" : "adaptation_trace_names");
    const Rows values = rows_of(group, final ? "adaptation_final" : "adaptation_trace");
    std::vector<size_t> lengths = stored_lengths(top, target, stored);
    const size_t trace = final ? group.getDataSet("adaptation_trace").getDimensions().at(0) : values.rows;
    if (std::accumulate(lengths.begin(), lengths.end(), size_t(0)) != trace)
      this->refuse("the adaptation trace does not match the stored points.");
    if (values.columns != names.size())
      this->refuse("the adaptation does not match the names of its parameters.");
    if (final)
      lengths.assign(values.rows, 1); // (one row for each chain)

    Layout layout;
    layout.rows = values.rows * names.size();
    layout.add("Chain", ColumnKind::Integer);
    if (!final)
      layout.add("Iteration", ColumnKind::Integer);
    layout.add("Parameter", ColumnKind::Text, names);
    layout.add("Value", ColumnKind::Real);
    const Block block = make_columns(this->table, {&layout})[0];
    int *chain = block.integers("Chain"), *place = final ? NULL : block.integers("Iteration");
    double *value = block.reals("Value");
    size_t row = 0;
    for (size_t k = 0; k < names.size(); ++k)
    {
      block.texts("Parameter").fill(k * values.rows, {int(k)}, values.rows);
      size_t i = 0;
      for (size_t c = 0; c < lengths.size(); ++c)
        for (size_t j = 0; j < lengths[c]; ++j, ++i, ++row)
        {
          chain[row] = int(c + 1);
          if (place != NULL)
            place[row] = int(j + 1);
          value[row] = values(i, k);
        }
    }
  }

  // ---- hmc and nuts

  void read_diagnostics(bool of_chains)
  {
    const HighFive::Group top = this->open("smc", "");
    if (!has_names(top, "diagnostics_names"))
      this->refuse("the output holds no diagnostics (no hmc or nuts move was used).");
    const std::vector<std::string> names = names_in(top, "diagnostics_names");
    const std::vector<int> stored = stored_targets(top);
    std::vector<int> targets;
    if (of_chains)
      targets = {this->one_target(stored)};
    else if (!this->request.every_target)
      targets = this->request.targets;
    else
      for (int target : stored)
        if (iteration(top, target).exist("diagnostics"))
          targets.push_back(target);
    if (targets.empty())
      this->refuse("no iteration holds diagnostics.");

    const std::string first = of_chains ? "Chain" : "Particle";
    auto divergent = [](const std::string &name) { return (name == "divergent") || ((name.size() > 10) && (name.compare(name.size() - 10, 10, ".divergent") == 0)); };
    std::vector<Layout> layouts(targets.size());
    std::vector<const Layout *> parts;
    for (size_t t = 0; t < targets.size(); ++t)
    {
      if (std::find(stored.begin(), stored.end(), targets[t]) == stored.end())
        this->refuse("there is no iteration " + std::to_string(targets[t]) + ".");
      const HighFive::Group group = iteration(top, targets[t]);
      if (!group.exist("diagnostics"))
        this->refuse("iteration " + std::to_string(targets[t]) + " holds no diagnostics.");
      layouts[t].rows = group.getDataSet("diagnostics").getDimensions().at(0);
      if (!of_chains)
        layouts[t].add("Target", ColumnKind::Integer);
      layouts[t].add(first, ColumnKind::Integer);
      layouts[t].add("Iteration", ColumnKind::Integer);
      for (const std::string &name : names)
        layouts[t].add(name, divergent(name) ? ColumnKind::Logical : ColumnKind::Real);
      parts.push_back(&layouts[t]);
    }
    const std::vector<Block> blocks = make_columns(this->table, parts);
    for (size_t t = 0; t < targets.size(); ++t)
    {
      const Rows values = rows_of(iteration(top, targets[t]), "diagnostics");
      const std::vector<size_t> lengths = stored_lengths(top, targets[t], stored);
      if ((std::accumulate(lengths.begin(), lengths.end(), size_t(0)) != values.rows) || (values.columns != names.size()))
        this->refuse("the diagnostics do not match the stored points.");
      int *which = blocks[t].integers(first), *place = blocks[t].integers("Iteration");
      size_t row = 0;
      for (size_t c = 0; c < lengths.size(); ++c)
        for (size_t j = 0; j < lengths[c]; ++j, ++row)
        {
          which[row] = int(c + 1);
          place[row] = int(j + 1);
        }
      if (!of_chains)
        std::fill_n(blocks[t].integers("Target"), values.rows, targets[t]);
      for (size_t k = 0; k < names.size(); ++k)
        for (size_t i = 0; i < values.rows; ++i)
          if (divergent(names[k]))
            blocks[t].integers(names[k])[i] = std::isnan(values(i, k)) ? this->table.missing_integer : int(values(i, k) != 0.0);
          else
            blocks[t].reals(names[k])[i] = values(i, k);
    }
  }

  // ---- zig_zag and bps

  void read_skeleton(bool of_chains)
  {
    const HighFive::Group top = this->open("smc", "");
    if (!has_names(top, "skeleton_variables"))
      this->refuse("the output holds no skeleton (give a zig_zag or bps move skeleton = true).");
    const std::vector<std::string> variables = names_in(top, "skeleton_variables");
    const std::string variable = this->request.variable.empty() ? variables.at(0) : this->request.variable;
    if (std::find(variables.begin(), variables.end(), variable) == variables.end())
    {
      std::string recorded;
      for (const std::string &name : variables)
        recorded += (recorded.empty() ? "" : ", ") + name;
      this->refuse("no skeleton of " + variable + " (recorded: " + recorded + ").");
    }
    const std::string name = "skeleton_" + variable;
    const std::vector<int> stored = stored_targets(top);
    std::vector<int> targets;
    if (of_chains)
      targets = {stored.back()};
    else if (!this->request.every_target)
      targets = this->request.targets;
    else
      for (int target : stored)
        if (iteration(top, target).exist(name))
          targets.push_back(target);

    struct Part
    {
      Rows values;
      std::vector<size_t> corners; // the rows that are corners of the path
      std::vector<size_t> scales; // for each of them, the row with the limits that give its scale (empty: no transform)
      std::vector<double> weights;
      Layout layout;
    };
    const double scale = 3.0; // (the kinds: start, event, end, and a row of limits before the start of a run)
    std::vector<Part> parts(targets.size());
    bool weighted = false;
    for (size_t t = 0; t < targets.size(); ++t)
    {
      Part &part = parts[t];
      if (std::find(stored.begin(), stored.end(), targets[t]) == stored.end())
        this->refuse("there is no iteration " + std::to_string(targets[t]) + ".");
      const HighFive::Group group = iteration(top, targets[t]);
      if (!group.exist(name))
        this->refuse((of_chains ? "the last iteration" : "iteration " + std::to_string(targets[t])) + " holds no skeleton of " + variable + ".");
      part.values = rows_of(group, name);
      size_t last_scale = part.values.rows, particles = 0;
      bool scaled = false;
      for (size_t i = 0; i < part.values.rows; ++i)
        scaled = scaled || (part.values(i, 3) == scale);
      for (size_t i = 0; i < part.values.rows; ++i)
      {
        particles = std::max(particles, size_t(part.values(i, 0)));
        if (part.values(i, 3) == scale)
        {
          last_scale = i;
          continue;
        }
        part.corners.push_back(i);
        if (scaled)
          part.scales.push_back(last_scale);
      }
      // the weights that the particles had while they moved (all equal after a resampling)
      if (!of_chains && group.exist("previous_normalised_log_weights"))
      {
        part.weights = numbers_of(group, "previous_normalised_log_weights");
        if (part.weights.size() < particles)
          part.weights.clear();
        for (double weight : part.weights)
          weighted = weighted || (weight != part.weights[0]);
      }
    }
    if (parts.empty())
      this->refuse("no iteration holds a skeleton of " + variable + ".");

    const std::string first = of_chains ? "Chain" : "Particle";
    std::vector<const Layout *> layouts;
    for (Part &part : parts)
    {
      const size_t d = (part.values.columns - 4) / 2;
      part.layout.rows = part.corners.size();
      if (!of_chains)
        part.layout.add("Target", ColumnKind::Integer);
      part.layout.add(first, ColumnKind::Integer);
      part.layout.add("Iteration", ColumnKind::Integer);
      part.layout.add("Time", ColumnKind::Real);
      part.layout.add("Kind", ColumnKind::Text, {"start", "event", "end", "scale"});
      for (const char *what : {"x", "v"})
        for (size_t k = 1; k <= d; ++k)
          part.layout.add(what + std::to_string(k), ColumnKind::Real);
      for (size_t k = 1; !part.scales.empty() && (k <= d); ++k)
      {
        part.layout.add("lower" + std::to_string(k), ColumnKind::Real);
        part.layout.add("upper" + std::to_string(k), ColumnKind::Real);
      }
      if (weighted && !part.weights.empty())
        part.layout.add("LogWeight", ColumnKind::Real);
      layouts.push_back(&part.layout);
    }
    const std::vector<Block> blocks = make_columns(this->table, layouts);
    for (size_t t = 0; t < parts.size(); ++t)
    {
      const Part &part = parts[t];
      const Block &block = blocks[t];
      const size_t n = part.corners.size(), d = (part.values.columns - 4) / 2;
      if (!of_chains)
        std::fill_n(block.integers("Target"), n, targets[t]);
      std::vector<int> kinds(n);
      for (size_t i = 0; i < n; ++i)
      {
        const size_t row = part.corners[i];
        block.integers(first)[i] = int(part.values(row, 0));
        block.integers("Iteration")[i] = int(part.values(row, 1));
        block.reals("Time")[i] = part.values(row, 2);
        kinds[i] = int(part.values(row, 3));
      }
      block.texts("Kind").fill(0, kinds, 1);
      auto fill = [&](const std::string &column, size_t from, const std::vector<size_t> &rows) {
        double *at = block.reals(column);
        for (size_t i = 0; i < n; ++i)
          at[i] = (rows[i] < part.values.rows) ? part.values(rows[i], from) : this->table.missing;
      };
      for (size_t k = 0; k < d; ++k)
      {
        fill("x" + std::to_string(k + 1), 4 + k, part.corners);
        fill("v" + std::to_string(k + 1), 4 + d + k, part.corners);
        if (!part.scales.empty())
        {
          fill("lower" + std::to_string(k + 1), 4 + k, part.scales);
          fill("upper" + std::to_string(k + 1), 4 + d + k, part.scales);
        }
      }
      if (weighted && !part.weights.empty())
        for (size_t i = 0; i < n; ++i)
          block.reals("LogWeight")[i] = part.weights[size_t(block.integers(first)[i] - 1)];
    }
  }

  // ---- records with one group for each tuner or factor

  // the groups' numbers, in order
  static std::vector<int> groups_of(const HighFive::Group &group)
  {
    std::vector<int> numbers;
    for (const std::string &name : group.listObjectNames())
      numbers.push_back(std::stoi(name));
    std::sort(numbers.begin(), numbers.end());
    return numbers;
  }

  // the order of a group's rows: by step
  static std::vector<size_t> by_step(const std::vector<double> &step)
  {
    std::vector<size_t> order(step.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return step[a] < step[b]; });
    return order;
  }

  void write_in_order(double *column, const std::vector<double> &values, const std::vector<size_t> &order) const
  {
    for (size_t i = 0; i < order.size(); ++i)
      column[i] = values.at(order[i]);
  }

  void read_tuning()
  {
    const std::string none = this->request.who + ": no tuning values in " + this->request.folder + " (the run used no esjd adaptation).";
    const HighFive::Group top = this->open("smc", none);
    if (!top.exist("tuning"))
      ilike::stop(none);
    const HighFive::Group tuning = top.getGroup("tuning");
    const std::vector<int> tuners = groups_of(tuning);
    std::vector<std::vector<std::string>> statistics;
    std::vector<std::vector<double>> steps;
    std::vector<Layout> layouts(tuners.size());
    std::vector<std::string> all;
    for (int tuner : tuners)
    {
      const HighFive::Group group = tuning.getGroup(std::to_string(tuner));
      statistics.push_back(names_in(group, "statistics"));
      steps.push_back(numbers_of(group, "step"));
      for (const std::string &name : statistics.back())
        if (std::find(all.begin(), all.end(), name) == all.end())
          all.push_back(name);
    }
    std::vector<const Layout *> parts;
    for (size_t k = 0; k < tuners.size(); ++k)
    {
      layouts[k].rows = steps[k].size();
      layouts[k].add("step", ColumnKind::Real);
      layouts[k].add("tuner", ColumnKind::Integer);
      layouts[k].add("variable", ColumnKind::Text, {names_in(tuning.getGroup(std::to_string(tuners[k])), "variable").at(0)});
      for (const std::string &name : all)
        layouts[k].add(name, ColumnKind::Real);
      parts.push_back(&layouts[k]);
    }
    const std::vector<Block> blocks = make_columns(this->table, parts);
    for (size_t k = 0; k < tuners.size(); ++k)
    {
      const HighFive::Group group = tuning.getGroup(std::to_string(tuners[k]));
      const std::vector<size_t> order = by_step(steps[k]);
      this->write_in_order(blocks[k].reals("step"), steps[k], order);
      std::fill_n(blocks[k].integers("tuner"), order.size(), tuners[k]);
      blocks[k].texts("variable").fill(0, {0}, order.size());
      for (const std::string &name : all)
        if (std::find(statistics[k].begin(), statistics[k].end(), name) != statistics[k].end())
          this->write_in_order(blocks[k].reals(name), numbers_of(group, name), order);
        else
          std::fill_n(blocks[k].reals(name), order.size(), this->table.missing);
    }
  }

  void read_inner_particles()
  {
    const std::string none = this->request.who + ": no record in " + this->request.folder + " (no filter with increase = exchange(...)).";
    const HighFive::Group top = this->open("smc", none);
    if (!top.exist("inner_particles"))
      ilike::stop(none);
    const HighFive::Group record = top.getGroup("inner_particles");
    const std::vector<int> factors = groups_of(record);
    std::vector<std::vector<double>> steps;
    std::vector<Layout> layouts(factors.size());
    std::vector<const Layout *> parts;
    for (size_t k = 0; k < factors.size(); ++k)
    {
      steps.push_back(numbers_of(record.getGroup(std::to_string(factors[k])), "step"));
      layouts[k].rows = steps[k].size();
      layouts[k].add("step", ColumnKind::Real);
      layouts[k].add("factor", ColumnKind::Integer);
      for (const char *name : {"acceptance_rate", "particles_before", "particles_after"})
        layouts[k].add(name, ColumnKind::Real);
      parts.push_back(&layouts[k]);
    }
    const std::vector<Block> blocks = make_columns(this->table, parts);
    for (size_t k = 0; k < factors.size(); ++k)
    {
      const HighFive::Group group = record.getGroup(std::to_string(factors[k]));
      const std::vector<size_t> order = by_step(steps[k]);
      this->write_in_order(blocks[k].reals("step"), steps[k], order);
      std::fill_n(blocks[k].integers("factor"), order.size(), factors[k]);
      for (const char *name : {"acceptance_rate", "particles_before", "particles_after"})
        this->write_in_order(blocks[k].reals(name), numbers_of(group, name), order);
    }
  }
};

}

void read_table(const TableRequest &request, TableMaker &table, std::vector<std::pair<int, arma::mat>> *covariances)
{
  TableReader(request, table).read(covariances);
}

RecipeValue describe_results(const std::string &folder)
{
  RecipeValue output = RecipeValue::list();
  for (const char *kind : {"smc", "enk", "kf"})
  {
    const std::string path = folder + "/ilike_" + kind + "/output.h5";
    if (!std::filesystem::exists(path))
      continue;
    const HighFive::File file(path, HighFive::File::ReadOnly);
    const HighFive::Group top = file.getGroup("/");
    for (const char *name : {"entry", "version"})
      if (top.hasAttribute(std::string("ilike_") + name) && !output.contains(name))
        output.set(name, attribute_of<std::string>(top, std::string("ilike_") + name).at(0));
    if (top.hasAttribute("ilike_seed") && !output.contains("seed"))
      output.set("seed", attribute_of<double>(top, "ilike_seed").at(0));
    // (MCMC has recorded its burn-in for longer than its name)
    if (top.hasAttribute("mcmc_burn_in"))
    {
      output.set("chains", true);
      output.set("burn_in", attribute_of<int>(top, "mcmc_burn_in").at(0));
      output.set("thin", top.hasAttribute("mcmc_thin") ? attribute_of<int>(top, "mcmc_thin").at(0) : 1);
    }
    if (top.hasAttribute("mfds_own_transform"))
      output.set("own_transform", true);
  }
  for (const char *name : {"chains", "own_transform"})
    if (!output.contains(name))
      output.set(name, false);
  return output;
}

struct StoredFile::Opened
{
  HighFive::File file;
  explicit Opened(const std::string &path) : file(path, HighFive::File::ReadOnly) {}
};

StoredFile::StoredFile(const std::string &path)
{
  if (!std::filesystem::exists(path))
    ilike::stop("HDF5 output file not found: " + path);
  this->opened.reset(new Opened(path));
}

StoredFile::~StoredFile() {}

std::vector<std::string> StoredFile::names(const std::string &group) const
{
  return this->has(group) ? this->opened->file.getGroup(group).listObjectNames() : std::vector<std::string>();
}

bool StoredFile::has(const std::string &name) const
{
  if (name[0] == '@')
    return this->opened->file.hasAttribute(name.substr(1));
  // (asked step by step: HDF5 refuses a path whose first part is not there)
  for (size_t slash = name.find('/', 1); slash != std::string::npos; slash = name.find('/', slash + 1))
    if (!this->opened->file.exist(name.substr(0, slash)))
      return false;
  return (name == "/") || this->opened->file.exist(name);
}

bool StoredFile::is_text(const std::string &name) const
{
  const HighFive::DataType type = (name[0] == '@') ? this->opened->file.getAttribute(name.substr(1)).getDataType() : this->opened->file.getDataSet(name).getDataType();
  return type.getClass() == HighFive::DataTypeClass::String;
}

std::vector<std::string> StoredFile::texts(const std::string &name) const
{
  return (name[0] == '@') ? attribute_of<std::string>(this->opened->file.getGroup("/"), name.substr(1)) : texts_of(this->opened->file.getDataSet(name));
}

std::vector<size_t> StoredFile::sizes(const std::string &name) const
{
  std::vector<size_t> shape = (name[0] == '@') ? this->opened->file.getAttribute(name.substr(1)).getSpace().getDimensions() : this->opened->file.getDataSet(name).getDimensions();
  if (shape.empty())
    return {1};
  if (shape.size() > 2)
    ilike::stop("The dataset " + name + " has more than two dimensions.");
  std::reverse(shape.begin(), shape.end());
  return shape;
}

void StoredFile::numbers(const std::string &name, double *values) const
{
  if (name[0] == '@')
  {
    const std::vector<double> found = attribute_of<double>(this->opened->file.getGroup("/"), name.substr(1));
    std::copy(found.begin(), found.end(), values);
    return;
  }
  const HighFive::DataSet dataset = this->opened->file.getDataSet(name);
  if (dataset.getElementCount() > 0)
    dataset.read_raw(values);
}

}
