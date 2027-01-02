#include "results_reader.h"
#include "held_table.h"
#include "pareto_smoothing.h"
#include "results_datasets.h"
#include "results_record.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <map>
#include <numeric>
#include <optional>

namespace ilike
{

namespace
{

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

// One target: its points, and how they are shared among outer points, particles and iterations.
struct Target
{
  int number;
  std::optional<HighFive::Group> opened;
  size_t points = 0, first_point = 0;
  std::vector<size_t> runs; // the outer points whose runs are here, from 0
  size_t chains = 0, length = 0; // the particles of a run, and the stored points of each
  std::vector<size_t> lengths; // of chains that differ in them (otherwise empty)
  size_t row = 0; // in the datasets with one row for each target written; from 1, or 0: none
  const HighFive::Group &group() const { return *this->opened; }
};

// The points of an outer algorithm, for the runs inside it that one file holds (in the same order).
struct OuterPoints
{
  double target = 0.0;
  std::string parameters; // of the target
  std::vector<int> iteration, particle; // (empty: not known)
  // theta = A a + B i, where the outer algorithm moves a and the inner one draws i
  bool reparameterised = false;
  std::string theta, inner;
  arma::mat A, B, a; // (a: one column for each point)
  std::vector<std::string> names_of_a; // its elements
};

class OutputReader
{
public:

  // outer: NULL, or the points whose runs the file holds
  OutputReader(const OutputRequest &request_in, const TableMaker &table_in, const OuterPoints *outer_in = NULL)
    : request(request_in), table(table_in), outer(outer_in)
  {
    this->open();
    this->read_top();
    this->choose_targets();
    for (Target &target : this->targets)
      this->share_points(target);
    this->plan_columns();
  }

  Layout layout;
  OutputSummary summary;

  // The numbers of a point, in the order of the wide table's columns: variable and place in it (from 1)
  std::vector<std::pair<std::string, int>> numbers_of_a_point() const
  {
    std::vector<std::pair<std::string, int>> output;
    for (size_t v = 0; v < this->variables.size(); ++v)
      for (size_t j = 1; j <= this->sizes[v]; ++j)
        output.emplace_back(this->variables[v], int(j));
    for (size_t j = 1; this->reparameterised && (j <= this->A.n_rows); ++j)
      output.emplace_back(this->theta, int(j));
    return output;
  }
  size_t stored_numbers() const { return this->width; } // (the others are made from these)

  // Closes the file until the table is filled (there may be more files than a process can have open)
  void close()
  {
    for (Target &target : this->targets)
      target.opened.reset();
    this->opened_top.reset();
    this->file.reset();
  }

  void fill(const Block &block_in)
  {
    this->open();
    this->block = &block_in;
    this->find_columns();
    for (Target &target : this->targets)
    {
      this->fill_values(target);
      this->fill_index(target);
    }
    this->fill_covariances();
    this->fill_outer();
    this->add_reparameterised();
    if (this->request.mask_padding)
      this->mask_padding();
    this->close();
  }

private:

  const OutputRequest &request;
  const TableMaker &table; // (for what is missing)
  const OuterPoints *outer;
  const Block *block = NULL;
  std::unique_ptr<HighFive::File> file;
  std::optional<HighFive::Group> opened_top;
  const HighFive::Group &top() const { return *this->opened_top; }

  void open()
  {
    if (this->file)
      return;
    this->file.reset(new HighFive::File(this->request.path, HighFive::File::ReadOnly));
    this->opened_top = this->file->getGroup("/");
    for (Target &target : this->targets)
      target.opened = this->top().getGroup("iteration/" + std::to_string(target.number));
  }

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
  std::map<std::string, size_t> targets_with; // how many have each column of the index
  double *values = NULL; // (long: the column "Value")
  std::vector<double *> value_columns; // (wide)

  // theta = A a + B i of a reparameterised model, if its a and i are stored (or a by the outer algorithm)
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
    if (!this->top().hasAttribute("variable_names") && !this->top().exist("variable_names"))
      this->refuse(this->request.path + " holds no points: this estimate keeps only its values, or its simulations.");
    this->variables = names_in(this->top(), "variable_names");
    this->sizes = attribute_of<size_t>(this->top(), "variable_sizes");
    if (this->variables.size() != this->sizes.size())
      ilike::stop("Variable names and sizes are of different lengths.");
    for (size_t size : this->sizes)
    {
      this->offsets.push_back(this->width);
      this->width += size;
    }
    this->evidence = numbers_of(this->top(), "log_likelihood");
    this->times = numbers_of(this->top(), "time");
    this->nested = this->top().hasAttribute("nested_external_points");
    if (this->nested && this->top().exist("nested_first_iteration"))
    {
      this->nested_first = numbers_of(this->top(), "nested_first_iteration");
      this->nested_last = numbers_of(this->top(), "nested_last_iteration");
    }
    if (this->nested && ((this->evidence.size() != this->outer_points()) || (this->times.size() != this->outer_points())))
      this->refuse("the nested output holds " + std::to_string(this->evidence.size()) + " outer points, but " + std::to_string(this->outer_points()) +
                   " external weights were given.");
    if (this->top().hasAttribute("mcmc_burn_in"))
      this->summary.burn_in = attribute_of<int>(this->top(), "mcmc_burn_in").at(0);
    if (this->top().hasAttribute("mcmc_thin"))
      this->summary.thin = attribute_of<int>(this->top(), "mcmc_thin").at(0);
    if (this->outer != NULL)
    {
      const size_t i = this->find_variable(this->outer->inner);
      if (this->outer->reparameterised && (i < this->variables.size()) && (this->sizes[i] == this->outer->B.n_cols))
      {
        this->reparameterised = true;
        this->theta = this->outer->theta;
        this->at_i = this->offsets[i];
        this->A = this->outer->A;
        this->B = this->outer->B;
      }
    }
    else if (this->top().hasAttribute("reparameterised_names"))
    {
      const std::vector<std::string> names = attribute_of<std::string>(this->top(), "reparameterised_names");
      const std::vector<int> d = attribute_of<int>(this->top(), "reparameterised_dimensions");
      const size_t a = this->find_variable(names.at(1)), i = this->find_variable(names.at(2));
      if ((a < this->variables.size()) && (i < this->variables.size()) && (this->sizes[a] == size_t(d.at(1))) && (this->sizes[i] == size_t(d.at(2))))
      {
        this->reparameterised = true;
        this->theta = names.at(0);
        this->at_a = this->offsets[a];
        this->at_i = this->offsets[i];
        this->A.set_size(d[0], d[1]);
        this->B.set_size(d[0], d[2]);
        this->top().getDataSet("reparameterised_A").read_raw(this->A.memptr());
        this->top().getDataSet("reparameterised_B").read_raw(this->B.memptr());
      }
    }
  }

  void choose_targets()
  {
    const std::vector<int> stored = stored_targets(this->top());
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
    for (int number : chosen)
    {
      Target target{number, this->top().getGroup("iteration/" + std::to_string(number))};
      target.row = this->nested ? 0 : row_of_target(this->evidence.size(), number, stored);
      this->targets.push_back(std::move(target));
    }
    for (Target &target : this->targets)
      if (!this->nested)
      {
        target.lengths = stored_lengths(this->top(), target.number, stored);
        if (target.lengths.empty())
          this->refuse("the output does not say how many points target " + std::to_string(target.number) + " has for each particle.");
      }
  }

  void share_points(Target &target)
  {
    const std::vector<size_t> shape = target.group().getDataSet("vector_points").getDimensions();
    target.points = shape.at(0);
    if (((shape.size() > 1) ? shape[1] : 1) != this->width)
      this->refuse("the points of target " + std::to_string(target.number) + " do not have the size of the variables.");
    target.first_point = this->points;
    this->points += target.points;
    for (size_t i = 0; i < this->outer_points(); ++i)
      if (this->nested_first.empty() || ((this->nested_first.at(i) <= target.number) && (this->nested_last.at(i) >= target.number)))
        target.runs.push_back(i);
    if (this->nested && this->nested_first.empty() && target.group().exist("ess") &&
        (target.group().getDataSet("ess").getElementCount() != this->outer_points()))
      this->refuse("the inner runs in " + this->request.path.substr(0, this->request.path.find_last_of("/\\")) +
                   " have different numbers of targets, and this output, written by an ilike before 0.0.271.10, does not record which outer point each "
                   "belongs to. Run the algorithm again to load its inner output.");
    const size_t runs = target.runs.size();
    if ((runs == 0) || (target.points % runs != 0))
      this->refuse("target " + std::to_string(target.number) + " of the nested output holds " + std::to_string(target.points) + " points, which " +
                   std::to_string(runs) + " runs cannot share equally.");
    if (this->nested)
      for (double length : numbers_of(target.group(), "output_lengths"))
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

  void plan_columns()
  {
    const ColumnKind real = ColumnKind::Real, integer = ColumnKind::Integer, text = ColumnKind::Text;
    for (const Target &target : this->targets)
      for (const std::string &name : this->subspaces_of(target))
        if (std::find(this->subspaces.begin(), this->subspaces.end(), name) == this->subspaces.end())
          this->subspaces.push_back(name);
    const bool weighted = !this->request.is_ensemble || this->nested;
    for (const Target &target : this->targets)
    {
      auto plan = [&](const std::string &name, ColumnKind kind) {
        this->layout.add(name, kind);
        this->targets_with[name] += 1;
      };
      const bool signs = target.group().exist("signs");
      plan("ExternalIndex", integer);
      if (this->request.as_chains)
      {
        plan("Time", real);
        plan("Iteration", integer);
        plan("Chain", integer);
        if (signs)
          plan("Sign", real);
      }
      else
      {
        plan("Target", integer);
        if (signs)
          plan("Sign", real);
        for (const char *name : {"Time", "NormalisingConstant", "ISESS"})
          plan(name, real);
        if (weighted)
          plan("ParetoK", real);
        if (this->has_schedule(target))
          plan("TargetParameters", text);
        for (const std::string &name : this->subspaces)
        {
          plan("SubspaceK_" + name, real);
          plan("SubspaceESS_" + name, real);
        }
        plan("Iteration", integer);
        plan("Particle", integer);
        if (weighted)
        {
          plan("AncestorIndex", integer);
          plan("LogWeight", real);
          if (this->has_filtering_weights(target))
            plan("FilteringLogWeight", real);
        }
      }
    }
    if (this->targets_with.count("TargetParameters") > 0)
      for (Layout::Item &item : this->layout.items)
        if (item.name == "TargetParameters")
          item.values = this->texts_of_schedules();

    const size_t d = this->A.n_rows;
    this->layout.rows = this->request.wide ? this->points : this->points * (this->width + (this->reparameterised ? d : 0));
    for (size_t v = 0; v < this->variables.size(); ++v)
      for (size_t j = 1; j <= this->sizes[v]; ++j)
        this->elements.push_back(this->variables[v] + "_" + std::to_string(j));
    if (this->request.wide)
      for (const std::string &name : this->elements)
        this->layout.add(name, real);
    else if (this->request.one_parameter_column)
    {
      std::vector<std::string> all = this->elements;
      for (size_t j = 1; this->reparameterised && (j <= d); ++j)
        all.push_back(this->theta + "_" + std::to_string(j));
      this->layout.add("Value", real);
      this->layout.add("Parameter", ColumnKind::Category, all);
    }
    else
    {
      std::vector<std::string> names = this->variables;
      if (this->reparameterised)
        names.push_back(this->theta);
      this->layout.add("ParameterName", text, names);
      this->layout.add("Dimension", integer);
      this->layout.add("Value", real);
    }
    // the covariances beside the means of a Kalman filter's runs
    if (this->nested && std::any_of(this->targets.begin(), this->targets.end(), [](const Target &t) { return t.group().exist("posterior_covariances"); }))
      for (const std::string &row : this->elements)
      {
        if (this->request.wide)
          for (const std::string &other : this->elements)
            this->covariance_names.push_back("Covariance_" + row + "_" + other);
        else
          this->covariance_names.push_back("Covariance_" + row);
      }
    for (const std::string &name : this->covariance_names)
      this->layout.add(name, real);
    if (this->outer != NULL)
    {
      this->layout.add("ExternalTarget", real);
      this->layout.add("ExternalTargetParameters", text, {this->outer->parameters});
      if (!this->outer->iteration.empty())
      {
        this->layout.add("ExternalIteration", integer);
        this->layout.add("ExternalParticle", integer);
      }
    }
    if (this->request.wide && this->reparameterised)
      for (size_t j = 1; j <= d; ++j)
        this->layout.add(this->theta + "_" + std::to_string(j), real);
  }

  std::vector<std::string> elements; // theta_1, ...
  std::vector<std::string> covariance_names;

  // The columns as they were made, and those that do not depend on a target.
  void find_columns()
  {
    for (const Layout::Item &item : this->layout.items)
    {
      const auto with = this->targets_with.find(item.name);
      if ((with == this->targets_with.end()) || (with->second == this->targets.size()))
        continue;
      if (item.kind == ColumnKind::Real)
        std::fill_n(this->block->reals(item.name), this->layout.rows, this->table.missing);
      else if (item.kind == ColumnKind::Integer)
        std::fill_n(this->block->integers(item.name), this->layout.rows, this->table.missing_integer);
    }
    const size_t d = this->reparameterised ? this->A.n_rows : 0;
    if (this->request.wide)
    {
      for (const std::string &name : this->elements)
        this->value_columns.push_back(this->block->reals(name));
      for (size_t j = 1; j <= d; ++j)
        this->theta_columns.push_back(this->block->reals(this->theta + "_" + std::to_string(j)));
      return;
    }
    this->values = this->block->reals("Value");
    const size_t added = this->points * this->width;
    if (this->request.one_parameter_column)
    {
      std::vector<int> all(this->width), all_added(d);
      std::iota(all.begin(), all.end(), 0);
      std::iota(all_added.begin(), all_added.end(), int(this->width));
      this->block->texts("Parameter").fill(0, all, this->points);
      if (d > 0)
        this->block->texts("Parameter").fill(added, all_added, this->points);
      return;
    }
    std::vector<int> name, dimension;
    for (size_t v = 0; v < this->variables.size(); ++v)
      for (size_t j = 1; j <= this->sizes[v]; ++j)
      {
        name.push_back(int(v));
        dimension.push_back(int(j));
      }
    int *dimensions = this->block->integers("Dimension");
    this->block->texts("ParameterName").fill(0, name, this->points);
    for (size_t i = 0; i < this->points; ++i)
      std::copy(dimension.begin(), dimension.end(), dimensions + i * this->width);
    if (d > 0)
    {
      this->block->texts("ParameterName").fill(added, {int(this->variables.size())}, this->points * d);
      for (size_t i = 0; i < this->points; ++i)
        std::iota(dimensions + added + i * d, dimensions + added + (i + 1) * d, 1);
    }
  }

  void fill_covariances()
  {
    const size_t many = this->covariance_names.size(), each = this->repeats();
    if (many == 0)
      return;
    const size_t rows = this->layout.rows;
    std::vector<double *> columns;
    for (const std::string &name : this->covariance_names)
    {
      columns.push_back(this->block->reals(name));
      std::fill(columns.back() + this->points * each, columns.back() + rows, this->table.missing); // (the rows added for theta)
    }
    for (const Target &target : this->targets)
    {
      const std::vector<double> found = target.group().exist("posterior_covariances") ? numbers_of(target.group(), "posterior_covariances") : std::vector<double>();
      const size_t n = target.points * each, start = target.first_point * each;
      if (!found.empty() && (found.size() != n * many))
        this->refuse("the covariances of target " + std::to_string(target.number) + " do not match its points.");
      for (size_t c = 0; c < many; ++c)
        for (size_t i = 0; i < n; ++i)
          columns[c][start + i] = found.empty() ? this->table.missing : found[i * many + c];
    }
  }

  // what each row has of its outer point
  void fill_outer()
  {
    if ((this->outer == NULL) || (this->layout.rows == 0))
      return;
    const size_t rows = this->layout.rows;
    std::fill_n(this->block->reals("ExternalTarget"), rows, this->outer->target);
    this->block->texts("ExternalTargetParameters").fill(0, {0}, rows);
    if (this->outer->iteration.empty())
      return;
    const int *index = this->block->integers("ExternalIndex");
    int *iteration = this->block->integers("ExternalIteration"), *particle = this->block->integers("ExternalParticle");
    for (size_t i = 0; i < rows; ++i)
    {
      iteration[i] = this->outer->iteration.at(size_t(index[i] - 1));
      particle[i] = this->outer->particle.at(size_t(index[i] - 1));
    }
  }

  // ---- what a target has

  static bool has_schedule(const Target &target)
  {
    return target.group().exist("schedule_parameters") && (target.group().getDataSet("schedule_parameters").getElementCount() > 0);
  }

  static std::vector<std::string> subspaces_of(const Target &target)
  {
    return target.group().exist("subspace_names") ? split_at_commas(texts_of(target.group().getDataSet("subspace_names")).at(0)) : std::vector<std::string>();
  }

  // (a filter with a look-ahead: its filtering weights, beside the weights of the run)
  bool has_filtering_weights(const Target &target) const
  {
    if (!target.group().exist("filtering_log_weights"))
      return false;
    const size_t weights = this->request.is_ensemble ? target.points / target.length : target.group().getDataSet("unnormalised_log_weights").getElementCount();
    return target.group().getDataSet("filtering_log_weights").getElementCount() == weights;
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
        std::fill(of_runs.begin(), of_runs.end(), number(texts_of(target.group().getDataSet("schedule_parameters")).at(0)));
        // (the runs whose own target differs from that of the first)
        if (target.group().exist("other_schedule_runs"))
        {
          const std::vector<double> others = numbers_of(target.group(), "other_schedule_runs");
          const std::vector<std::string> texts = texts_of(target.group().getDataSet("other_schedule_parameters"));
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
  void set_reals(const char *name, const Target &target, Value value) { this->set(this->block->reals(name), target, value); }
  template <class Value>
  void set_integers(const char *name, const Target &target, Value value) { this->set(this->block->integers(name), target, value); }

  void fill_values(const Target &target)
  {
    const HighFive::DataSet dataset = target.group().getDataSet("vector_points");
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
    if (target.group().exist("signs"))
    {
      const std::vector<double> signs = numbers_of(target.group(), "signs");
      check(signs, "signs");
      this->set_reals("Sign", target, [&](size_t i) { return signs[i]; });
    }
    if (this->request.as_chains)
      return;

    this->set_integers("Target", target, [&](size_t) { return target.number; });
    this->set_reals("NormalisingConstant", target, [&](size_t i) { return of_outer(this->evidence, i); });
    const std::vector<double> ess = target.group().exist("ess") ? numbers_of(target.group(), "ess") : std::vector<double>{this->table.missing};
    if ((ess.size() != 1) && (ess.size() != target.runs.size()))
      this->refuse("target " + std::to_string(target.number) + " has " + std::to_string(ess.size()) + " effective sample sizes for " + std::to_string(target.runs.size()) + " runs.");
    this->set_reals("ISESS", target, [&](size_t i) { return (ess.size() == 1) ? ess[0] : ess[run_of(i)]; });

    const std::vector<int> &texts = this->schedules.empty() ? std::vector<int>() : this->schedules[size_t(&target - this->targets.data())];
    if (!texts.empty())
    {
      const Block::Place &column = this->block->texts("TargetParameters");
      const size_t each = this->repeats(), d = (this->reparameterised && !this->request.wide) ? this->A.n_rows : 0;
      for (size_t r = 0; r < texts.size(); ++r)
      {
        column.fill((target.first_point + r * per_run) * each, {texts[r]}, per_run * each);
        if (d > 0)
          column.fill(this->points * this->width + (target.first_point + r * per_run) * d, {texts[r]}, per_run * d);
      }
    }

    const std::vector<std::string> named = this->subspaces_of(target);
    const std::vector<double> k = named.empty() ? std::vector<double>() : numbers_of(target.group(), "subspace_dimensions");
    const std::vector<double> median = named.empty() ? std::vector<double>() : numbers_of(target.group(), "subspace_median_ess");
    for (const std::string &name : this->subspaces)
    {
      const size_t j = size_t(std::find(named.begin(), named.end(), name) - named.begin());
      const bool here = (j < named.size());
      this->set(this->block->reals("SubspaceK_" + name), target, [&](size_t) { return here ? k.at(j) : this->table.missing; });
      this->set(this->block->reals("SubspaceESS_" + name), target, [&](size_t) { return here ? median.at(j) : this->table.missing; });
    }
    if (!this->request.is_ensemble || this->nested)
      this->fill_weights(target, per_run);
  }

  void fill_weights(const Target &target, size_t per_run)
  {
    const size_t runs = target.runs.size();
    auto run_of = [&](size_t i) { return i / per_run; };
    // (an ensemble's members count equally)
    const std::vector<double> raw = this->request.is_ensemble ? std::vector<double>(target.points / target.length, 0.0) : numbers_of(target.group(), "unnormalised_log_weights");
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
    std::vector<double> of_states = target.group().exist("state_log_weights") ? numbers_of(target.group(), "state_log_weights") : std::vector<double>();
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
      const std::vector<double> weights = in_runs(numbers_of(target.group(), "filtering_log_weights"));
      this->set_reals("FilteringLogWeight", target, [&](size_t i) { return weights[i / target.length]; });
    }

    // the shape of a generalised Pareto distribution fitted to the largest weights: of the weights as
    // they were before they were smoothed, if they were
    std::vector<double> pareto_k(runs, this->table.missing);
    const size_t n = raw.size() / runs;
    if (!this->request.is_ensemble)
      for (size_t r = 0; r < runs; ++r)
        pareto_k[r] = pareto_k_hat(arma::colvec(raw.data() + r * n, n));
    if (target.group().exist("pareto_k_raw"))
    {
      const std::vector<double> before = numbers_of(target.group(), "pareto_k_raw");
      for (size_t r = 0; (r < runs) && (before.size() == runs); ++r)
        if (!std::isnan(before[r]))
          pareto_k[r] = before[r];
    }
    this->set_reals("ParetoK", target, [&](size_t i) { return pareto_k[run_of(i)]; });

    // the ancestor of each particle in its run, from 1 (its own number where none is stored)
    std::vector<double> ancestors = target.group().exist("ancestor_index") ? numbers_of(target.group(), "ancestor_index") : std::vector<double>();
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
    const size_t d = this->A.n_rows, k = this->A.n_cols, m = this->B.n_cols, many = 4096;
    const int *index = this->block->integers("ExternalIndex");
    for (size_t start = 0; start < this->points; start += many)
    {
      const size_t n = std::min(many, this->points - start);
      arma::mat a(k, n), i(m, n);
      for (size_t p = 0; p < n; ++p)
      {
        for (size_t j = 0; j < k; ++j)
          a(j, p) = (this->outer == NULL) ? this->at(start + p, this->at_a + j) : this->outer->a(j, size_t(index[(start + p) * this->repeats()] - 1));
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
    if (!this->top().hasAttribute("padded_variables") && !this->top().exist("padded_variables"))
      return;
    const std::vector<std::string> padded = names_in(this->top(), "padded_variables"), indicators = names_in(this->top(), "padded_indicators");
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

namespace
{

// A file's points, one row each, and where each of their numbers belongs: to be written in another order.
struct HeldPoints
{
  HeldTable table;
  OutputSummary summary;
  std::vector<std::pair<std::string, int>> numbers;
  size_t stored = 0; // the first of numbers are stored; the rest are of a reparameterised model's own variable
  std::vector<std::string> index; // the columns that are not numbers of the point
  std::vector<const std::vector<double> *> values; // the column of each number
};

std::unique_ptr<HeldPoints> held_chains(const std::string &path, double missing)
{
  if (!std::filesystem::exists(path))
    ilike::stop("HDF5 output file not found: " + path);
  std::unique_ptr<HeldPoints> held(new HeldPoints);
  held->table.missing = missing;
  OutputRequest request;
  request.path = path;
  request.as_chains = true;
  request.wide = true;
  OutputReader reader(request, held->table);
  const std::vector<Block> blocks = make_columns(held->table, {&reader.layout});
  reader.fill(blocks[0]);
  held->summary = reader.summary;
  held->numbers = reader.numbers_of_a_point();
  held->stored = reader.stored_numbers();
  const size_t others = held->table.names.size() - held->numbers.size();
  held->index.assign(held->table.names.begin(), held->table.names.begin() + long(others));
  for (size_t j = 0; j < held->numbers.size(); ++j)
    held->values.push_back(&held->table.real.at(held->table.names[others + j]));
  return held;
}

// the distinct names of the numbers, and the number of each one's name
std::vector<std::string> distinct_names(const std::vector<std::pair<std::string, int>> &numbers, std::vector<int> &which)
{
  std::vector<std::string> names;
  for (const auto &number : numbers)
  {
    const auto found = std::find(names.begin(), names.end(), number.first);
    which.push_back(int(found - names.begin()));
    if (found == names.end())
      names.push_back(number.first);
  }
  return names;
}

double correction(double t, double burn_in, double length, double lag)
{
  return (std::floor((t - burn_in) / lag) - std::ceil(std::max(lag, t - length) / lag) + 1.0) / (length - burn_in + 1.0);
}

}

double weight_of_x(double t, double meeting_time, double burn_in, double length, double lag)
{
  double weight = ((t >= burn_in) && (t <= length)) ? 1.0 / (length - burn_in + 1.0) : 0.0;
  if ((t >= burn_in + lag) && (t <= meeting_time - 1.0))
    weight += correction(t, burn_in, length, lag);
  return weight;
}

double weight_of_y(double t, double meeting_time, double burn_in, double length, double lag)
{
  return ((t >= burn_in) && (t + lag <= meeting_time - 1.0)) ? -correction(t + lag, burn_in, length, lag) : 0.0;
}

std::vector<int> weighting_times(const std::vector<int> &meeting_times, int cap, bool truncate, const std::string &who, std::string &warning)
{
  std::vector<int> times = meeting_times;
  std::string names;
  size_t many = 0;
  for (size_t i = 0; i < times.size(); ++i)
    if (times[i] == not_met)
    {
      names += (many++ == 0 ? "" : ", ") + std::to_string(i + 1);
      times[i] = cap;
    }
  if (many == 0)
    return times;
  const std::string start = who + ": pair" + (many > 1 ? "s " : " ") + names + " did not meet by the cap";
  if (!truncate)
    ilike::stop(start + ", so there is no unbiased estimate. Rerun with a larger cap, or give capped = \"truncate\" for the truncated estimate (each such pair "
                        "treated as met at the cap), which is biased.");
  warning = start + "; they are treated as met at the cap (" + std::to_string(cap) + "), so the estimate is biased.";
  return times;
}

bool read_pairs_record(const std::string &folder, PairsRecord &record)
{
  const RecipeValue found = read_values(folder + "/unbiased_mcmc.h5", "unbiased_mcmc");
  if (found.is_null())
    return false;
  const RecipeValue &pairs = found["pairs"];
  record.meeting_times = pairs["MeetingTime"].as_ints();
  record.burn_in = found["burn_in"].as_int();
  record.length = found["length"].as_int();
  record.lag = found["lag"].as_int();
  record.in_rounds = found.contains("budget");
  if (record.in_rounds)
  {
    record.round = pairs["Round"].as_ints();
    record.place = pairs["RoundPair"].as_ints();
    record.kept = pairs["Kept"].as_ints();
  }
  return true;
}

void read_pairs(const std::string &folder, const PairsRecord &record, const std::vector<int> &times, bool nonzero, TableMaker &table)
{
  // the files, and for each the final number and meeting time of the pairs in it (number 0: not kept)
  struct File
  {
    std::unique_ptr<HeldPoints> held;
    std::vector<int> number, time;
  };
  std::vector<File> files;
  auto add = [&](const std::string &in) {
    files.emplace_back();
    files.back().held = held_chains(in + "/ilike_smc/output.h5", table.missing);
    files.back().number.assign((files.back().held->summary.chains + 1) / 2, 0);
    files.back().time = files.back().number;
  };
  if (!record.in_rounds)
  {
    add(folder);
    for (size_t p = 0; p < files[0].number.size(); ++p)
    {
      files[0].number[p] = int(p + 1);
      files[0].time[p] = times.at(p);
    }
  }
  else
  {
    std::map<int, size_t> file_of_round;
    for (size_t p = 0; p < record.round.size(); ++p)
      if (record.kept.at(p) == 1)
        file_of_round[record.round[p]] = 0;
    for (auto &round : file_of_round)
    {
      round.second = files.size();
      add(folder + "/round_" + std::to_string(round.first));
    }
    int number = 0;
    for (size_t p = 0; p < record.round.size(); ++p)
      if (record.kept[p] == 1)
      {
        File &file = files[file_of_round[record.round[p]]];
        file.number.at(size_t(record.place.at(p) - 1)) = ++number;
        file.time.at(size_t(record.place[p] - 1)) = times.at(p);
      }
  }

  // runs of consecutive points of one chain, each written as the numbers from one to another
  struct Piece
  {
    size_t file;
    int pair;
    bool of_x;
    size_t first, last; // points
    size_t from, to; // numbers of a point
  };
  std::vector<Piece> pieces;
  std::vector<std::vector<double>> weights(files.size());
  size_t rows = 0;
  for (size_t f = 0; f < files.size(); ++f)
  {
    const HeldPoints &held = *files[f].held;
    const std::vector<int> &chain = held.table.integer.at("Chain"), &iteration = held.table.integer.at("Iteration");
    weights[f].resize(held.table.rows);
    for (size_t i = 0; i < held.table.rows; ++i)
    {
      const double tau = files[f].time[size_t((chain[i] - 1) / 2)], t = iteration[i] - 1;
      weights[f][i] = (chain[i] % 2 == 1) ? weight_of_x(t, tau, record.burn_in, record.length, record.lag) : weight_of_y(t, tau, record.burn_in, record.length, record.lag);
    }
    const size_t all = held.numbers.size();
    for (const auto &part : {std::make_pair(size_t(0), held.stored), std::make_pair(held.stored, all)})
      for (size_t i = 0; (part.first < part.second) && (i < held.table.rows);)
      {
        size_t end = i + 1;
        while ((end < held.table.rows) && (chain[end] == chain[i]))
          ++end;
        const int pair = files[f].number[size_t((chain[i] - 1) / 2)];
        if (pair > 0)
        {
          pieces.push_back({f, pair, chain[i] % 2 == 1, i, end, part.first, part.second});
          for (size_t j = i; j < end; ++j)
            if (!nonzero || (weights[f][j] != 0.0))
              rows += part.second - part.first;
        }
        i = end;
      }
  }
  if (record.in_rounds)
    std::stable_sort(pieces.begin(), pieces.end(), [](const Piece &a, const Piece &b) { return a.pair < b.pair; });

  Layout layout;
  layout.rows = rows;
  std::vector<int> which;
  const std::vector<std::pair<std::string, int>> &numbers = files.at(0).held->numbers; // (the same model in every file)
  const std::vector<std::string> names = distinct_names(numbers, which);
  layout.add("Pair", ColumnKind::Integer);
  layout.add("Chain", ColumnKind::Text, {"X", "Y"});
  layout.add("Time", ColumnKind::Integer);
  layout.add("Weight", ColumnKind::Real);
  layout.add("ParameterName", ColumnKind::Text, names);
  layout.add("Dimension", ColumnKind::Integer);
  layout.add("Value", ColumnKind::Real);
  const Block block = make_columns(table, {&layout})[0];
  int *pair = block.integers("Pair"), *time = block.integers("Time"), *dimension = block.integers("Dimension");
  double *weight = block.reals("Weight"), *value = block.reals("Value");
  size_t row = 0;
  for (const Piece &piece : pieces)
  {
    const HeldPoints &held = *files[piece.file].held;
    const std::vector<int> &iteration = held.table.integer.at("Iteration");
    const size_t start = row, each = piece.to - piece.from;
    for (size_t i = piece.first; i < piece.last; ++i)
    {
      if (nonzero && (weights[piece.file][i] == 0.0))
        continue;
      for (size_t j = piece.from; j < piece.to; ++j, ++row)
      {
        pair[row] = piece.pair;
        time[row] = iteration[i] - 1;
        weight[row] = weights[piece.file][i];
        dimension[row] = numbers[j].second;
        value[row] = (*held.values[j])[i];
      }
    }
    block.texts("Chain").fill(start, {piece.of_x ? 0 : 1}, row - start);
    block.texts("ParameterName").fill(start, std::vector<int>(which.begin() + long(piece.from), which.begin() + long(piece.to)), (row - start) / each);
  }
}

OutputSummary read_grouped_chains(const std::string &folder, const RecipeValue &given, TableMaker &table)
{
  const RecipeValue groups = given.is_null() ? read_values(folder + "/groups.h5", "groups") : given;
  if (groups.is_null())
    ilike::stop("There is no output of MFDS on a hierarchical model in " + folder + ".");
  const std::unique_ptr<HeldPoints> held = held_chains(folder + "/hyperparameters/ilike_smc/output.h5", table.missing);
  const std::vector<int> chain = groups["chain"].as_ints(), iteration = groups["iteration"].as_ints(), dimensions = groups["labels"]["Dimension"].as_ints();
  const std::vector<std::string> labels = groups["labels"]["ParameterName"].as_strings();
  const arma::mat values = groups["theta"].as_matrix(); // (one row for each point, one column for each label)
  const std::vector<int> &chains = held->table.integer.at("Chain"), &iterations = held->table.integer.at("Iteration");
  const size_t points = held->table.rows, own = held->numbers.size(), each = own + labels.size();
  std::map<std::pair<int, int>, size_t> stored;
  for (size_t i = 0; i < chain.size(); ++i)
    stored.emplace(std::make_pair(chain[i], iteration.at(i)), i);
  if ((stored.size() != points) || (values.n_rows != chain.size()) || (values.n_cols != labels.size()) || (dimensions.size() != labels.size()))
    ilike::stop("The groups' parameters in " + folder + " are not those of its chains.");

  std::vector<std::pair<std::string, int>> numbers = held->numbers;
  for (size_t k = 0; k < labels.size(); ++k)
    numbers.emplace_back(labels[k], dimensions[k]);
  std::vector<int> which;
  const std::vector<std::string> names = distinct_names(numbers, which);
  Layout layout;
  layout.rows = points * each;
  for (const std::string &name : held->index)
    layout.add(name, (held->table.real.count(name) > 0) ? ColumnKind::Real : ColumnKind::Integer);
  layout.add("ParameterName", ColumnKind::Text, names);
  layout.add("Dimension", ColumnKind::Integer);
  layout.add("Value", ColumnKind::Real);
  const Block block = make_columns(table, {&layout})[0];
  for (const std::string &name : held->index)
    for (size_t i = 0; i < points; ++i)
      if (held->table.real.count(name) > 0)
        std::fill_n(block.reals(name) + i * each, each, held->table.real[name][i]);
      else
        std::fill_n(block.integers(name) + i * each, each, held->table.integer[name][i]);
  block.texts("ParameterName").fill(0, which, points);
  int *dimension = block.integers("Dimension");
  double *value = block.reals("Value");
  for (size_t i = 0; i < points; ++i)
  {
    const auto found = stored.find(std::make_pair(chains[i], iterations[i]));
    if (found == stored.end())
      ilike::stop("The groups' parameters in " + folder + " are not those of its chains.");
    for (size_t j = 0; j < each; ++j)
    {
      dimension[i * each + j] = numbers[j].second;
      value[i * each + j] = (j < own) ? (*held->values[j])[i] : values(found->second, j - own);
    }
  }
  return held->summary;
}

std::vector<Block> make_columns(TableMaker &table, const std::vector<const Layout *> &parts)
{
  Layout all;
  std::map<std::string, size_t> place;
  std::vector<Block> blocks(parts.size());
  for (size_t p = 0; p < parts.size(); ++p)
  {
    all.rows += parts[p]->rows;
    for (const Layout::Item &item : parts[p]->items)
    {
      const auto found = place.emplace(item.name, all.items.size());
      if (found.second)
        all.items.push_back({item.name, item.kind, {}});
      std::vector<std::string> &values = all.items[found.first->second].values;
      std::vector<int> &numbers = blocks[p].places[item.name].numbers;
      for (const std::string &value : item.values)
      {
        const auto at = std::find(values.begin(), values.end(), value);
        numbers.push_back(int(at - values.begin()));
        if (at == values.end())
          values.push_back(value);
      }
    }
  }
  table.set_rows(all.rows);
  for (const Layout::Item &item : all.items)
  {
    Block::Place column;
    if (item.kind == ColumnKind::Real)
      column.reals = table.reals(item.name);
    else if (item.kind == ColumnKind::Integer)
      column.integers = table.integers(item.name);
    else if (item.kind == ColumnKind::Logical)
      column.integers = table.logicals(item.name);
    else
      column.texts = &table.texts(item.name, item.values, item.kind == ColumnKind::Category);
    size_t start = 0;
    for (size_t p = 0; p < parts.size(); ++p)
    {
      const size_t rows = parts[p]->rows;
      const auto found = blocks[p].places.find(item.name);
      if (found != blocks[p].places.end())
      {
        found->second.reals = (column.reals == NULL) ? NULL : column.reals + start;
        found->second.integers = (column.integers == NULL) ? NULL : column.integers + start;
        found->second.texts = column.texts;
        found->second.start = start;
      }
      else if (column.reals != NULL)
        std::fill_n(column.reals + start, rows, table.missing);
      else if (column.integers != NULL)
        std::fill_n(column.integers + start, rows, table.missing_integer);
      else
        column.texts->fill(start, {-1}, rows);
      start += rows;
    }
  }
  return blocks;
}

OutputSummary read_output(const OutputRequest &request, TableMaker &table)
{
  OutputReader reader(request, table);
  const std::vector<Block> blocks = make_columns(table, {&reader.layout});
  reader.fill(blocks[0]);
  return reader.summary;
}

void read_nested_output(const NestedRequest &request, TableMaker &table)
{
  const std::filesystem::path directory = request.folder + "/" + request.prefix + "_smc";
  // the iterationK folders hold what the factors wrote
  std::vector<int> numbers;
  for (const auto &entry : std::filesystem::directory_iterator(directory))
  {
    const std::string name = entry.path().filename().string();
    if (entry.is_directory() && (name.compare(0, 9, "iteration") == 0) && (name.size() > 9) && (name.find_first_not_of("0123456789", 9) == std::string::npos))
      numbers.push_back(std::stoi(name.substr(9)));
  }
  if (numbers.empty())
    ilike::stop("No factor outputs in " + directory.string() + ": was the algorithm run with write_factor_output = FALSE?");
  std::sort(numbers.begin(), numbers.end());
  if (request.as_chains) // (the chains are at the last)
    numbers = {numbers.back()};

  OutputRequest of_outer;
  of_outer.path = (directory / "output.h5").string();
  if (!std::filesystem::exists(of_outer.path))
    ilike::stop("HDF5 output file not found: " + of_outer.path);
  of_outer.as_chains = request.as_chains;
  of_outer.wide = true;
  OuterPoints shared; // (the reparameterisation: the same at every target)
  std::vector<int> stored;
  {
    const HighFive::File file(of_outer.path, HighFive::File::ReadOnly);
    const HighFive::Group top = file.getGroup("/");
    stored = stored_targets(top);
    if (top.hasAttribute("reparameterised_names"))
    {
      const std::vector<std::string> names = attribute_of<std::string>(top, "reparameterised_names");
      const std::vector<int> d = attribute_of<int>(top, "reparameterised_dimensions");
      shared.reparameterised = true;
      shared.theta = names.at(0);
      shared.inner = names.at(2);
      shared.a.set_size(d.at(1), 0);
      shared.A.set_size(d[0], d[1]);
      shared.B.set_size(d[0], d.at(2));
      top.getDataSet("reparameterised_A").read_raw(shared.A.memptr());
      top.getDataSet("reparameterised_B").read_raw(shared.B.memptr());
      for (size_t j = 1; j <= shared.A.n_cols; ++j)
        shared.names_of_a.push_back(names.at(1) + "_" + std::to_string(j));
    }
  }

  struct Part
  {
    OuterPoints outer;
    OutputRequest request;
    std::unique_ptr<OutputReader> reader;
  };
  std::vector<std::unique_ptr<Part>> parts;
  for (int number : numbers)
  {
    std::unique_ptr<Part> part(new Part);
    // a particle filter or SMC, an ensemble Kalman filter, or a Kalman filter (one point, its mean);
    // none when nothing was stored
    std::string kind;
    for (const char *one : {"_smc", "_enk", "_kf"})
      if (kind.empty() && std::filesystem::is_directory(directory / ("iteration" + std::to_string(number)) / ("factor" + std::to_string(request.factor) + one)))
        kind = one;
    if (kind.empty())
      continue;
    part->request.path = (directory / ("iteration" + std::to_string(number)) / ("factor" + std::to_string(request.factor) + kind) / "output.h5").string();
    if (kind != "_smc")
    {
      // (a filter's file that does not hold the runs of the outer points)
      if (!std::filesystem::exists(part->request.path))
        continue;
      const HighFive::File file(part->request.path, HighFive::File::ReadOnly);
      if (!file.getGroup("/").hasAttribute("nested_external_points") || !file.exist("log_likelihood"))
        continue;
    }
    else if (!std::filesystem::exists(part->request.path))
      ilike::stop("HDF5 output file not found: " + part->request.path);

    // the outer points in the order in which their runs were written, and their weights
    OuterPoints &outer = part->outer;
    outer = shared;
    outer.target = number;
    outer.parameters = request.target_parameters;
    HeldTable points;
    if (request.as_chains || (std::find(stored.begin(), stored.end(), number) != stored.end()))
    {
      of_outer.every_target = request.as_chains;
      of_outer.targets = {number};
      of_outer.mask_padding = !request.as_chains;
      read_output(of_outer, points);
    }
    part->request.external_log_weights = (points.real.count("LogWeight") > 0) ? points.real["LogWeight"] : std::vector<double>(points.rows, 0.0);
    if ((points.text.count("TargetParameters") > 0) && (points.rows > 0))
      outer.parameters = points.text["TargetParameters"].rows[0];
    if (!request.as_chains)
    {
      outer.iteration = points.integer["Iteration"];
      outer.particle = points.integer["Particle"];
    }
    if (outer.reparameterised)
    {
      outer.a.set_size(outer.names_of_a.size(), points.rows);
      for (size_t j = 0; outer.reparameterised && (j < outer.names_of_a.size()); ++j)
      {
        const auto column = points.real.find(outer.names_of_a[j]);
        outer.reparameterised = (column != points.real.end());
        for (size_t i = 0; outer.reparameterised && (i < points.rows); ++i)
          outer.a(j, i) = column->second[i];
      }
    }
    part->request.is_ensemble = (kind != "_smc");
    part->request.every_target = request.every_target;
    part->request.targets = request.targets;
    part->request.wide = request.wide;
    part->reader.reset(new OutputReader(part->request, table, &part->outer));
    part->reader->close();
    parts.push_back(std::move(part));
  }
  if (parts.empty())
    ilike::stop("No nested output for factor " + std::to_string(request.factor) + " in " + directory.string() + ".");
  std::vector<const Layout *> layouts;
  for (const auto &part : parts)
    layouts.push_back(&part->reader->layout);
  const std::vector<Block> blocks = make_columns(table, layouts);
  for (size_t p = 0; p < parts.size(); ++p)
  {
    parts[p]->reader->fill(blocks[p]);
    parts[p].reset();
  }
}

}
