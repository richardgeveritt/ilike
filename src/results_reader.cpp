#include "results_reader.h"
#include "ilike_hdf5_utils.h"
#include "pareto_smoothing.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

namespace ilike
{

namespace
{

// ---- reading datasets

std::vector<double> numbers_of(const HighFive::DataSet &dataset)
{
  std::vector<double> values(dataset.getElementCount());
  if (!values.empty())
    dataset.read_raw(values.data());
  return values;
}

std::vector<double> numbers_of(const HighFive::Group &group, const std::string &name) { return numbers_of(group.getDataSet(name)); }

std::vector<std::string> texts_of(const HighFive::DataSet &dataset)
{
  std::vector<std::string> values;
  if (dataset.getElementCount() == 0)
    return values;
  if (dataset.getDimensions().empty()) // (one text)
  {
    values.resize(1);
    dataset.read(values[0]);
  }
  else
    dataset.read(values);
  return values;
}

// a list of names: an attribute, or a dataset if it is too long for one (h5_set_str_attr)
std::vector<std::string> names_in(const HighFive::Group &group, const std::string &name)
{
  if (!group.hasAttribute(name))
    return texts_of(group.getDataSet(name));
  std::vector<std::string> values;
  group.getAttribute(name).read(values);
  return values;
}

template <class T>
std::vector<T> attribute_of(const HighFive::Group &group, const std::string &name)
{
  std::vector<T> values;
  const HighFive::Attribute attribute = group.getAttribute(name);
  if (attribute.getSpace().getDimensions().empty())
  {
    values.resize(1);
    attribute.read(values[0]);
  }
  else
    attribute.read(values);
  return values;
}

std::vector<std::string> split_at_commas(const std::string &text)
{
  std::vector<std::string> parts;
  size_t start = 0;
  while (start <= text.size())
  {
    const size_t comma = std::min(text.find(',', start), text.size());
    if ((comma > start) || (comma < text.size()))
      parts.push_back(text.substr(start, comma - start));
    start = comma + 1;
  }
  return parts;
}

// Takes its log sum from log weights, which then sum to 1; what is not a number has weight 0.
// (The largest is left out of the sum, which is then exact for a single large weight.)
void normalise(double *log_weights, size_t n)
{
  size_t largest = n;
  for (size_t i = 0; i < n; ++i)
    if (!std::isnan(log_weights[i]) && ((largest == n) || (log_weights[i] > log_weights[largest])))
      largest = i;
  double total = -std::numeric_limits<double>::infinity();
  if (largest < n)
  {
    long double sum = 0.0;
    for (size_t i = 0; i < n; ++i)
      if (i != largest)
        sum += std::exp(log_weights[i] - log_weights[largest]);
    const double found = std::log1p(double(sum)) + log_weights[largest];
    if (!std::isnan(found))
      total = found;
  }
  for (size_t i = 0; i < n; ++i)
  {
    log_weights[i] -= total;
    if (std::isnan(log_weights[i]))
      log_weights[i] = -std::numeric_limits<double>::infinity();
  }
}

// ---- the table

struct Column
{
  enum class Kind { Real, Integer, Text };
  std::string name;
  Kind kind;
  size_t targets = 0; // how many have it
  double *reals = NULL;
  int *integers = NULL;
  TableMaker::Texts *texts = NULL;
};

// One target: its points, and how they are shared among outer points, particles and iterations.
struct Target
{
  int number;
  HighFive::Group group;
  size_t points = 0, first_point = 0;
  std::vector<size_t> runs; // the outer points whose runs are here, from 0
  size_t chains = 0, length = 0; // the particles of a run, and the stored points of each
  std::vector<size_t> lengths; // of chains that differ in them (otherwise empty)
  size_t row = 0; // in the datasets with one row for each target written; from 1, or 0: none
};

class OutputReader
{
public:

  OutputReader(const OutputRequest &request_in, TableMaker &table_in)
    : request(request_in), table(table_in), file(request_in.path, HighFive::File::ReadOnly), top(file.getGroup("/"))
  {
  }

  OutputSummary read()
  {
    this->read_top();
    this->choose_targets();
    for (Target &target : this->targets)
      this->share_points(target);
    this->plan_columns();
    for (Target &target : this->targets)
    {
      this->fill_values(target);
      this->fill_index(target);
    }
    this->add_reparameterised();
    if (this->request.mask_padding)
      this->mask_padding();
    return this->summary;
  }

private:

  const OutputRequest &request;
  TableMaker &table;
  HighFive::File file;
  HighFive::Group top;
  OutputSummary summary;

  std::vector<std::string> variables;
  std::vector<size_t> sizes, offsets; // of the variables in a point
  size_t width = 0; // the numbers of a point
  std::vector<double> evidence, times;
  bool nested = false; // the file holds the runs of the points of an outer algorithm
  std::vector<double> nested_first, nested_last; // (empty: all runs have the same targets)
  std::vector<Target> targets;
  size_t points = 0;
  std::vector<std::string> subspaces;
  std::vector<std::string> schedule_values; // the distinct texts of "TargetParameters"
  std::vector<Column> columns;
  std::map<std::string, size_t> place;
  double *values = NULL; // (long: the column "Value")
  std::vector<double *> value_columns; // (wide)

  // theta = A a + B i of a reparameterised model, if its a and i are stored
  bool reparameterised = false;
  size_t at_a = 0, at_i = 0;
  arma::mat A, B;
  std::string theta;
  std::vector<double *> theta_columns;

  [[noreturn]] void refuse(const std::string &why) const { ilike::stop("load_smc_output: " + why); }
  size_t outer_points() const { return this->request.external_log_weights.size(); }
  size_t repeats() const { return this->request.wide ? 1 : this->width; }

  size_t find_variable(const std::string &name) const
  {
    return size_t(std::find(this->variables.begin(), this->variables.end(), name) - this->variables.begin());
  }

  void read_top()
  {
    if (!this->top.hasAttribute("variable_names") && !this->top.exist("variable_names"))
      this->refuse(this->request.path + " holds no points: this estimate keeps only its values, or its simulations.");
    this->variables = names_in(this->top, "variable_names");
    this->sizes = attribute_of<size_t>(this->top, "variable_sizes");
    if (this->variables.size() != this->sizes.size())
      ilike::stop("Variable names and sizes are of different lengths.");
    for (size_t size : this->sizes)
    {
      this->offsets.push_back(this->width);
      this->width += size;
    }
    this->evidence = numbers_of(this->top, "log_likelihood");
    this->times = numbers_of(this->top, "time");
    this->nested = this->top.hasAttribute("nested_external_points");
    if (this->nested && this->top.exist("nested_first_iteration"))
    {
      this->nested_first = numbers_of(this->top, "nested_first_iteration");
      this->nested_last = numbers_of(this->top, "nested_last_iteration");
    }
    if (this->nested && ((this->evidence.size() != this->outer_points()) || (this->times.size() != this->outer_points())))
      this->refuse("the nested output holds " + std::to_string(this->evidence.size()) + " outer points, but " + std::to_string(this->outer_points()) +
                   " external weights were given.");
    if (this->top.hasAttribute("mcmc_burn_in"))
      this->summary.burn_in = attribute_of<int>(this->top, "mcmc_burn_in").at(0);
    if (this->top.hasAttribute("mcmc_thin"))
      this->summary.thin = attribute_of<int>(this->top, "mcmc_thin").at(0);
    if (this->top.hasAttribute("reparameterised_names"))
    {
      const std::vector<std::string> names = attribute_of<std::string>(this->top, "reparameterised_names");
      const std::vector<int> d = attribute_of<int>(this->top, "reparameterised_dimensions");
      const size_t a = this->find_variable(names.at(1)), i = this->find_variable(names.at(2));
      if ((a < this->variables.size()) && (i < this->variables.size()) && (this->sizes[a] == size_t(d.at(1))) && (this->sizes[i] == size_t(d.at(2))))
      {
        this->reparameterised = true;
        this->theta = names.at(0);
        this->at_a = this->offsets[a];
        this->at_i = this->offsets[i];
        this->A.set_size(d[0], d[1]);
        this->B.set_size(d[0], d[2]);
        this->top.getDataSet("reparameterised_A").read_raw(this->A.memptr());
        this->top.getDataSet("reparameterised_B").read_raw(this->B.memptr());
      }
    }
  }

  void choose_targets()
  {
    const HighFive::Group iterations = this->top.getGroup("iteration");
    std::vector<int> stored;
    for (const std::string &name : iterations.listObjectNames())
      stored.push_back(std::stoi(name));
    std::sort(stored.begin(), stored.end());
    std::vector<int> chosen;
    if (this->request.every_target)
      chosen = stored;
    else
    {
      for (int target : stored)
        if (std::find(this->request.targets.begin(), this->request.targets.end(), target) != this->request.targets.end())
          chosen.push_back(target);
      if (chosen.empty())
        this->refuse("none of the requested targets is in the output.");
    }
    if (chosen.empty())
      this->refuse("the output holds no targets.");
    if (this->request.as_chains)
      chosen = {chosen.back()};
    // (the datasets with one row for each target hold all those written, or, if only the last ones
    // kept in memory were written, those: the rows are then of the last numbers)
    auto row_in = [&](size_t rows, int target) {
      const long row = long(rows) - long(stored.back() - target);
      return (row < 1) ? size_t(0) : size_t(row);
    };
    for (int number : chosen)
    {
      Target target{number, iterations.getGroup(std::to_string(number))};
      target.row = this->nested ? 0 : row_in(this->evidence.size(), number);
      this->targets.push_back(std::move(target));
    }
    if (!this->nested)
    {
      const HighFive::DataSet lengths = this->top.getDataSet("output_lengths");
      const std::vector<size_t> shape = lengths.getDimensions();
      for (Target &target : this->targets)
      {
        const size_t row = row_in(shape.at(0), target.number);
        if (row == 0)
          this->refuse("the output does not say how many points target " + std::to_string(target.number) + " has for each particle.");
        std::vector<double> of_row(shape.at(1));
        if (!of_row.empty())
          lengths.select({row - 1, 0}, {1, of_row.size()}).read_raw(of_row.data());
        for (double length : of_row)
          target.lengths.push_back(size_t(length));
      }
    }
  }

  void share_points(Target &target)
  {
    const std::vector<size_t> shape = target.group.getDataSet("vector_points").getDimensions();
    target.points = shape.at(0);
    if (((shape.size() > 1) ? shape[1] : 1) != this->width)
      this->refuse("the points of target " + std::to_string(target.number) + " do not have the size of the variables.");
    target.first_point = this->points;
    this->points += target.points;
    for (size_t i = 0; i < this->outer_points(); ++i)
      if (this->nested_first.empty() || ((this->nested_first.at(i) <= target.number) && (this->nested_last.at(i) >= target.number)))
        target.runs.push_back(i);
    if (this->nested && this->nested_first.empty() && target.group.exist("ess") &&
        (target.group.getDataSet("ess").getElementCount() != this->outer_points()))
      this->refuse("the inner runs in " + this->request.path.substr(0, this->request.path.find_last_of("/\\")) +
                   " have different numbers of targets, and this output, written by an ilike before 0.0.271.10, does not record which outer point each "
                   "belongs to. Run the algorithm again to load its inner output.");
    const size_t runs = target.runs.size();
    if ((runs == 0) || (target.points % runs != 0))
      this->refuse("target " + std::to_string(target.number) + " of the nested output holds " + std::to_string(target.points) + " points, which " +
                   std::to_string(runs) + " runs cannot share equally.");
    if (this->nested)
      for (double length : numbers_of(target.group, "output_lengths"))
        target.lengths.push_back(size_t(length));
    target.length = target.lengths.empty() ? 0 : *std::max_element(target.lengths.begin(), target.lengths.end());
    this->summary.chains = target.lengths.size();
    this->summary.longest = target.length;
    // (chains that stopped at different times: each has its own length)
    const bool differ = this->request.as_chains && !this->nested && (this->outer_points() == 1) && (target.lengths.size() > 1) &&
                        (std::adjacent_find(target.lengths.begin(), target.lengths.end(), std::not_equal_to<>()) != target.lengths.end()) &&
                        (std::accumulate(target.lengths.begin(), target.lengths.end(), size_t(0)) == target.points);
    if (differ)
    {
      target.chains = target.lengths.size();
      return;
    }
    target.lengths.clear();
    if ((target.length == 0) || ((target.points / runs) % target.length != 0))
      this->refuse("target " + std::to_string(target.number) + " holds " + std::to_string(target.points / runs) + " points, which are not a whole number of particles with " +
                   std::to_string(target.length) + " stored points each.");
    target.chains = target.points / runs / target.length;
  }

  // ---- columns

  void plan(std::vector<Column> &of_target, const std::string &name, Column::Kind kind) { of_target.push_back({name, kind}); }

  void plan_columns()
  {
    const Column::Kind real = Column::Kind::Real, integer = Column::Kind::Integer, text = Column::Kind::Text;
    for (const Target &target : this->targets)
      for (const std::string &name : this->subspaces_of(target))
        if (std::find(this->subspaces.begin(), this->subspaces.end(), name) == this->subspaces.end())
          this->subspaces.push_back(name);
    const bool weighted = !this->request.is_ensemble || this->nested;
    for (const Target &target : this->targets)
    {
      std::vector<Column> c;
      const bool signs = target.group.exist("signs");
      plan(c, "ExternalIndex", integer);
      if (this->request.as_chains)
      {
        plan(c, "Time", real);
        plan(c, "Iteration", integer);
        plan(c, "Chain", integer);
        if (signs)
          plan(c, "Sign", real);
      }
      else
      {
        plan(c, "Target", integer);
        if (signs)
          plan(c, "Sign", real);
        for (const char *name : {"Time", "NormalisingConstant", "ISESS"})
          plan(c, name, real);
        if (weighted)
          plan(c, "ParetoK", real);
        if (this->has_schedule(target))
          plan(c, "TargetParameters", text);
        for (const std::string &name : this->subspaces)
        {
          plan(c, "SubspaceK_" + name, real);
          plan(c, "SubspaceESS_" + name, real);
        }
        plan(c, "Iteration", integer);
        plan(c, "Particle", integer);
        if (weighted)
        {
          plan(c, "AncestorIndex", integer);
          plan(c, "LogWeight", real);
          if (this->has_filtering_weights(target))
            plan(c, "FilteringLogWeight", real);
        }
      }
      for (const Column &column : c)
      {
        const auto found = this->place.emplace(column.name, this->columns.size());
        if (found.second)
          this->columns.push_back(column);
        this->columns[found.first->second].targets += 1;
      }
    }

    const size_t d = this->A.n_rows;
    const size_t rows = this->request.wide ? this->points : this->points * (this->width + (this->reparameterised ? d : 0));
    this->table.set_rows(rows);
    for (Column &column : this->columns)
    {
      const bool everywhere = (column.targets == this->targets.size());
      if (column.kind == real)
      {
        column.reals = this->table.reals(column.name);
        if (!everywhere)
          std::fill(column.reals, column.reals + rows, this->table.missing);
      }
      else if (column.kind == integer)
      {
        column.integers = this->table.integers(column.name);
        if (!everywhere)
          std::fill(column.integers, column.integers + rows, this->table.missing_integer);
      }
      else
        column.texts = &this->table.texts(column.name, this->texts_of_schedules(), false);
    }

    std::vector<std::string> elements; // theta_1, ...
    for (size_t v = 0; v < this->variables.size(); ++v)
      for (size_t j = 1; j <= this->sizes[v]; ++j)
        elements.push_back(this->variables[v] + "_" + std::to_string(j));
    if (this->request.wide)
      for (const std::string &name : elements)
        this->value_columns.push_back(this->table.reals(name));
    else
      this->make_long_columns(elements);
    // the covariances beside the means of a Kalman filter's runs
    if (this->nested && std::any_of(this->targets.begin(), this->targets.end(), [](const Target &t) { return t.group.exist("posterior_covariances"); }))
    {
      std::vector<double *> covariances;
      for (const std::string &row : elements)
      {
        if (this->request.wide)
          for (const std::string &other : elements)
            covariances.push_back(this->table.reals("Covariance_" + row + "_" + other));
        else
          covariances.push_back(this->table.reals("Covariance_" + row));
      }
      const size_t many = covariances.size();
      for (const Target &target : this->targets)
      {
        const std::vector<double> found = target.group.exist("posterior_covariances") ? numbers_of(target.group, "posterior_covariances") : std::vector<double>();
        const size_t n = target.points * this->repeats(), start = target.first_point * this->repeats();
        if (!found.empty() && (found.size() != n * many))
          this->refuse("the covariances of target " + std::to_string(target.number) + " do not match its points.");
        for (size_t c = 0; c < many; ++c)
          for (size_t i = 0; i < n; ++i)
            covariances[c][start + i] = found.empty() ? this->table.missing : found[i * many + c];
      }
    }
    if (this->request.wide && this->reparameterised)
      for (size_t j = 1; j <= d; ++j)
        this->theta_columns.push_back(this->table.reals(this->theta + "_" + std::to_string(j)));
  }

  void make_long_columns(std::vector<std::string> elements)
  {
    const size_t d = this->reparameterised ? this->A.n_rows : 0;
    const size_t added = this->points * this->width;
    std::vector<int> all(this->width), all_added(d);
    std::iota(all.begin(), all.end(), 0);
    std::iota(all_added.begin(), all_added.end(), int(this->width));
    if (this->request.one_parameter_column)
    {
      this->values = this->table.reals("Value");
      for (size_t j = 1; j <= d; ++j)
        elements.push_back(this->theta + "_" + std::to_string(j));
      TableMaker::Texts &names = this->table.texts("Parameter", elements, true);
      names.fill(0, all, this->points);
      if (d > 0)
        names.fill(added, all_added, this->points);
      return;
    }
    std::vector<std::string> names = this->variables;
    std::vector<int> name, dimension;
    for (size_t v = 0; v < this->variables.size(); ++v)
      for (size_t j = 1; j <= this->sizes[v]; ++j)
      {
        name.push_back(int(v));
        dimension.push_back(int(j));
      }
    if (d > 0)
      names.push_back(this->theta);
    TableMaker::Texts &name_column = this->table.texts("ParameterName", names, false);
    int *dimensions = this->table.integers("Dimension");
    this->values = this->table.reals("Value");
    name_column.fill(0, name, this->points);
    for (size_t i = 0; i < this->points; ++i)
      std::copy(dimension.begin(), dimension.end(), dimensions + i * this->width);
    if (d > 0)
    {
      name_column.fill(added, {int(this->variables.size())}, this->points * d);
      for (size_t i = 0; i < this->points; ++i)
        std::iota(dimensions + added + i * d, dimensions + added + (i + 1) * d, 1);
    }
  }

  // ---- what a target has

  static bool has_schedule(const Target &target)
  {
    return target.group.exist("schedule_parameters") && (target.group.getDataSet("schedule_parameters").getElementCount() > 0);
  }

  static std::vector<std::string> subspaces_of(const Target &target)
  {
    return target.group.exist("subspace_names") ? split_at_commas(texts_of(target.group.getDataSet("subspace_names")).at(0)) : std::vector<std::string>();
  }

  // (a filter with a look-ahead: its filtering weights, beside the weights of the run)
  bool has_filtering_weights(const Target &target) const
  {
    if (!target.group.exist("filtering_log_weights"))
      return false;
    const size_t weights = this->request.is_ensemble ? target.points / target.length : target.group.getDataSet("unnormalised_log_weights").getElementCount();
    return target.group.getDataSet("filtering_log_weights").getElementCount() == weights;
  }

  // the text of each run at each target, as its number in schedule_values
  std::vector<std::vector<int>> schedules;

  const std::vector<std::string> &texts_of_schedules()
  {
    std::map<std::string, int> numbers;
    auto number = [&](const std::string &text) {
      const auto found = numbers.emplace(text, int(this->schedule_values.size()));
      if (found.second)
        this->schedule_values.push_back(text);
      return found.first->second;
    };
    for (const Target &target : this->targets)
    {
      std::vector<int> of_runs(target.runs.size(), -1);
      if (this->has_schedule(target))
      {
        std::fill(of_runs.begin(), of_runs.end(), number(texts_of(target.group.getDataSet("schedule_parameters")).at(0)));
        // (the runs whose own target differs from that of the first)
        if (target.group.exist("other_schedule_runs"))
        {
          const std::vector<double> others = numbers_of(target.group, "other_schedule_runs");
          const std::vector<std::string> texts = texts_of(target.group.getDataSet("other_schedule_parameters"));
          for (size_t i = others.size(); i-- > 0;) // (the first of a run counts)
          {
            const auto run = std::find(target.runs.begin(), target.runs.end(), size_t(others[i]));
            if (run != target.runs.end())
              of_runs[size_t(run - target.runs.begin())] = number(texts.at(i));
          }
        }
      }
      this->schedules.push_back(of_runs);
    }
    return this->schedule_values;
  }

  // ---- filling

  Column *column(const std::string &name)
  {
    const auto found = this->place.find(name);
    return (found == this->place.end()) ? NULL : &this->columns[found->second];
  }

  // value(i) for each of the target's points i, in all the rows of the point
  template <class T, class Value>
  void set(T *column, const Target &target, Value value)
  {
    const size_t each = this->repeats(), d = (this->reparameterised && !this->request.wide) ? this->A.n_rows : 0;
    T *at = column + target.first_point * each, *added = column + this->points * this->width + target.first_point * d;
    for (size_t i = 0; i < target.points; ++i)
    {
      const T one = T(value(i));
      for (size_t j = 0; j < each; ++j)
        *at++ = one;
      for (size_t j = 0; j < d; ++j)
        *added++ = one;
    }
  }

  template <class Value>
  void set_reals(const char *name, const Target &target, Value value) { this->set(this->column(name)->reals, target, value); }
  template <class Value>
  void set_integers(const char *name, const Target &target, Value value) { this->set(this->column(name)->integers, target, value); }

  void fill_values(const Target &target)
  {
    const HighFive::DataSet dataset = target.group.getDataSet("vector_points");
    if (target.points == 0)
      return;
    if (!this->request.wide)
    {
      dataset.read_raw(this->values + target.first_point * this->width); // (the file's own order)
      return;
    }
    const size_t block = std::max<size_t>(1, 65536 / std::max<size_t>(this->width, 1));
    std::vector<double> held(std::min(block, target.points) * this->width);
    for (size_t start = 0; start < target.points; start += block)
    {
      const size_t n = std::min(block, target.points - start);
      dataset.select({start, 0}, {n, this->width}).read_raw(held.data());
      for (size_t j = 0; j < this->width; ++j)
      {
        double *at = this->value_columns[j] + target.first_point + start;
        for (size_t i = 0; i < n; ++i)
          at[i] = held[i * this->width + j];
      }
    }
  }

  void fill_index(const Target &target)
  {
    const size_t per_run = target.points / target.runs.size();
    auto run_of = [&](size_t i) { return i / per_run; };
    // the particle or chain of each point in its run, and its place in the chain
    std::vector<size_t> chain_starts; // (of chains that differ in length)
    for (size_t length : target.lengths)
      chain_starts.push_back((chain_starts.empty() ? 0 : chain_starts.back()) + length);
    auto chain_of = [&](size_t i) {
      return chain_starts.empty() ? (i % per_run) / target.length : size_t(std::upper_bound(chain_starts.begin(), chain_starts.end(), i) - chain_starts.begin());
    };
    auto place_of = [&](size_t i) {
      if (chain_starts.empty())
        return i % target.length;
      const size_t chain = chain_of(i);
      return i - ((chain == 0) ? 0 : chain_starts[chain - 1]);
    };
    auto of_outer = [&](const std::vector<double> &values, size_t i) {
      if (this->nested)
        return values[target.runs[run_of(i)]];
      return (target.row == 0) ? 0.0 : values[target.row - 1];
    };
    auto check = [&](const std::vector<double> &found, const char *what) {
      if (found.size() != target.points)
        ilike::stop(std::string(this->request.as_chains ? "load_mcmc_output" : "load_smc_output") + ": the output holds " + std::to_string(found.size()) + " " + what + " for " +
                    std::to_string(target.points) + " points.");
    };

    this->set_integers("ExternalIndex", target, [&](size_t i) { return target.runs[run_of(i)] + 1; });
    this->set_reals("Time", target, [&](size_t i) { return of_outer(this->times, i); });
    this->set_integers("Iteration", target, [&](size_t i) { return place_of(i) + 1; });
    this->set_integers(this->request.as_chains ? "Chain" : "Particle", target, [&](size_t i) { return chain_of(i) + 1; });
    if (target.group.exist("signs"))
    {
      const std::vector<double> signs = numbers_of(target.group, "signs");
      check(signs, "signs");
      this->set_reals("Sign", target, [&](size_t i) { return signs[i]; });
    }
    if (this->request.as_chains)
      return;

    this->set_integers("Target", target, [&](size_t) { return target.number; });
    this->set_reals("NormalisingConstant", target, [&](size_t i) { return of_outer(this->evidence, i); });
    const std::vector<double> ess = target.group.exist("ess") ? numbers_of(target.group, "ess") : std::vector<double>{this->table.missing};
    if ((ess.size() != 1) && (ess.size() != target.runs.size()))
      this->refuse("target " + std::to_string(target.number) + " has " + std::to_string(ess.size()) + " effective sample sizes for " + std::to_string(target.runs.size()) + " runs.");
    this->set_reals("ISESS", target, [&](size_t i) { return (ess.size() == 1) ? ess[0] : ess[run_of(i)]; });

    const std::vector<int> &texts = this->schedules.empty() ? std::vector<int>() : this->schedules[size_t(&target - this->targets.data())];
    if (!texts.empty())
    {
      TableMaker::Texts &column = *this->column("TargetParameters")->texts;
      const size_t each = this->repeats(), d = (this->reparameterised && !this->request.wide) ? this->A.n_rows : 0;
      for (size_t r = 0; r < texts.size(); ++r)
      {
        column.fill((target.first_point + r * per_run) * each, {texts[r]}, per_run * each);
        if (d > 0)
          column.fill(this->points * this->width + (target.first_point + r * per_run) * d, {texts[r]}, per_run * d);
      }
    }

    const std::vector<std::string> named = this->subspaces_of(target);
    const std::vector<double> k = named.empty() ? std::vector<double>() : numbers_of(target.group, "subspace_dimensions");
    const std::vector<double> median = named.empty() ? std::vector<double>() : numbers_of(target.group, "subspace_median_ess");
    for (const std::string &name : this->subspaces)
    {
      const size_t j = size_t(std::find(named.begin(), named.end(), name) - named.begin());
      const bool here = (j < named.size());
      this->set(this->column("SubspaceK_" + name)->reals, target, [&](size_t) { return here ? k.at(j) : this->table.missing; });
      this->set(this->column("SubspaceESS_" + name)->reals, target, [&](size_t) { return here ? median.at(j) : this->table.missing; });
    }
    if (!this->request.is_ensemble || this->nested)
      this->fill_weights(target, per_run);
  }

  void fill_weights(const Target &target, size_t per_run)
  {
    const size_t runs = target.runs.size();
    auto run_of = [&](size_t i) { return i / per_run; };
    // (an ensemble's members count equally)
    const std::vector<double> raw = this->request.is_ensemble ? std::vector<double>(target.points / target.length, 0.0) : numbers_of(target.group, "unnormalised_log_weights");
    if (raw.size() * target.length != target.points)
      this->refuse("target " + std::to_string(target.number) + " has " + std::to_string(raw.size()) + " weights but " + std::to_string(target.chains * runs) + " particles.");
    // normalised in each run, then multiplied by the weight of its outer point
    auto in_runs = [&](std::vector<double> log_weights) {
      const size_t n = log_weights.size() / runs;
      for (size_t r = 0; r < runs; ++r)
      {
        normalise(log_weights.data() + r * n, n);
        for (size_t i = r * n; i < (r + 1) * n; ++i)
          log_weights[i] += this->request.external_log_weights[target.runs[r]];
      }
      return log_weights;
    };
    std::vector<double> of_states = target.group.exist("state_log_weights") ? numbers_of(target.group, "state_log_weights") : std::vector<double>();
    if (!of_states.empty() && (of_states.size() == target.points))
    {
      // (files of 0.0.151.x: every state of the moves, with its own weight)
      of_states = in_runs(std::move(of_states));
      this->set_reals("LogWeight", target, [&](size_t i) { return of_states[i]; });
    }
    else
    {
      // (a particle with several stored states, in files before 0.0.151.0, shares its weight equally among them)
      const std::vector<double> weights = in_runs(raw);
      const double shared = (target.length > 1) ? std::log(double(target.length)) : 0.0;
      this->set_reals("LogWeight", target, [&](size_t i) { return weights[i / target.length] - shared; });
    }
    if (this->has_filtering_weights(target))
    {
      const std::vector<double> weights = in_runs(numbers_of(target.group, "filtering_log_weights"));
      this->set_reals("FilteringLogWeight", target, [&](size_t i) { return weights[i / target.length]; });
    }

    // the shape of a generalised Pareto distribution fitted to the largest weights: of the weights as
    // they were before they were smoothed, if they were
    std::vector<double> pareto_k(runs, this->table.missing);
    const size_t n = raw.size() / runs;
    if (!this->request.is_ensemble)
      for (size_t r = 0; r < runs; ++r)
        pareto_k[r] = pareto_k_hat(arma::colvec(raw.data() + r * n, n));
    if (target.group.exist("pareto_k_raw"))
    {
      const std::vector<double> before = numbers_of(target.group, "pareto_k_raw");
      for (size_t r = 0; (r < runs) && (before.size() == runs); ++r)
        if (!std::isnan(before[r]))
          pareto_k[r] = before[r];
    }
    this->set_reals("ParetoK", target, [&](size_t i) { return pareto_k[run_of(i)]; });

    // the ancestor of each particle in its run, from 1 (its own number where none is stored)
    std::vector<double> ancestors = target.group.exist("ancestor_index") ? numbers_of(target.group, "ancestor_index") : std::vector<double>();
    std::vector<size_t> place_of_run(runs, runs); // (among the runs that have ancestors: a run's first target has none)
    size_t with_ancestors = 0;
    for (size_t r = 0; r < runs; ++r)
      if (!this->nested_first.empty() && (this->nested_first[target.runs[r]] < target.number))
        place_of_run[r] = with_ancestors++;
    const bool by_run = (with_ancestors > 0) && (ancestors.size() == target.chains * with_ancestors);
    const bool all_runs = (ancestors.size() == target.chains * runs);
    this->set_integers("AncestorIndex", target, [&](size_t i) -> int {
      const size_t r = run_of(i), chain = (i % per_run) / target.length;
      if (ancestors.empty())
        return int(chain + 1);
      if (by_run)
        return (place_of_run[r] == runs) ? int(chain + 1) : int(ancestors[place_of_run[r] * target.chains + chain]) + 1;
      if (all_runs)
        return int(ancestors[r * target.chains + chain]) + 1;
      return (chain < ancestors.size()) ? int(ancestors[chain]) + 1 : this->table.missing_integer;
    });
  }

  // theta = A a + B i at every point
  void add_reparameterised()
  {
    if (!this->reparameterised)
      return;
    const size_t d = this->A.n_rows, k = this->A.n_cols, m = this->B.n_cols, block = 4096;
    for (size_t start = 0; start < this->points; start += block)
    {
      const size_t n = std::min(block, this->points - start);
      arma::mat a(k, n), i(m, n);
      for (size_t p = 0; p < n; ++p)
      {
        for (size_t j = 0; j < k; ++j)
          a(j, p) = this->at(start + p, this->at_a + j);
        for (size_t j = 0; j < m; ++j)
          i(j, p) = this->at(start + p, this->at_i + j);
      }
      const arma::mat found = this->A * a + this->B * i;
      if (!this->request.wide)
        std::copy(found.begin(), found.end(), this->values + this->points * this->width + start * d);
      else
        for (size_t j = 0; j < d; ++j)
          for (size_t p = 0; p < n; ++p)
            this->theta_columns[j][start + p] = found(j, p);
    }
  }

  double &at(size_t point, size_t element)
  {
    return this->request.wide ? this->value_columns[element][point] : this->values[point * this->width + element];
  }

  void mask_padding()
  {
    if (!this->top.hasAttribute("padded_variables") && !this->top.exist("padded_variables"))
      return;
    const std::vector<std::string> padded = names_in(this->top, "padded_variables"), indicators = names_in(this->top, "padded_indicators");
    for (size_t v = 0; v < padded.size(); ++v)
    {
      const size_t variable = this->find_variable(padded[v]), indicator = this->find_variable(indicators.at(v));
      if ((variable == this->variables.size()) || (indicator == this->variables.size()) || (this->sizes[indicator] == 0))
        continue;
      for (size_t i = 0; i < this->points; ++i)
      {
        const double last = this->at(i, this->offsets[indicator]);
        for (size_t j = 0; j < this->sizes[variable]; ++j)
          if (double(j + 1) > last)
            this->at(i, this->offsets[variable] + j) = this->table.missing;
      }
    }
  }
};

}

OutputSummary read_output(const OutputRequest &request, TableMaker &table)
{
  return OutputReader(request, table).read();
}

}
