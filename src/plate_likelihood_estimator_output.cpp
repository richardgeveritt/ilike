#include <unordered_set>
#include "hooks.h"
#include <algorithm>
#include "plate_likelihood_estimator_output.h"
#include "plate_likelihood_estimator.h"

namespace ilike
{

// (out-of-class definition: the constant is used by reference)
const int64_t PlateLikelihoodEstimatorOutput::ABSENT;

static bool tree_fits(const std::vector<double> &tree, size_t leaves, size_t n);

namespace
{
// a variable's matrix in parameters, or NULL
const arma::mat* find_matrix(const Parameters &parameters, const std::string &variable)
{
  return parameters.find_vector(variable);
}
}

PlateLikelihoodEstimatorOutput::PlateLikelihoodEstimatorOutput()
  :ExactLikelihoodEstimatorOutput()
{
  this->plate = NULL;
  this->terms_valid = false;
  this->terms_version = 0;
  this->partial = false;
  this->leaves = 1;
  this->undo_log_likelihood = 0.0;
  this->undo_smcfixed_part = 0.0;
  this->undo_pending = false;
}

PlateLikelihoodEstimatorOutput::PlateLikelihoodEstimatorOutput(PlateLikelihoodEstimator* estimator_in)
  :ExactLikelihoodEstimatorOutput(estimator_in)
{
  this->plate = estimator_in;
  this->terms_valid = false;
  this->terms_version = 0;
  this->partial = false;
  this->leaves = 1;
  this->undo_log_likelihood = 0.0;
  this->undo_smcfixed_part = 0.0;
  this->undo_pending = false;
}

PlateLikelihoodEstimatorOutput::~PlateLikelihoodEstimatorOutput()
{
}

PlateLikelihoodEstimatorOutput::PlateLikelihoodEstimatorOutput(const PlateLikelihoodEstimatorOutput &another)
  :ExactLikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void PlateLikelihoodEstimatorOutput::operator=(const PlateLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  ExactLikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* PlateLikelihoodEstimatorOutput::duplicate() const
{
  return new PlateLikelihoodEstimatorOutput(*this);
}

void PlateLikelihoodEstimatorOutput::make_copy(const PlateLikelihoodEstimatorOutput &another)
{
  this->kernel_values[0] = another.kernel_values[0];
  this->kernel_values[1] = another.kernel_values[1];
  this->plate = another.plate;
  this->tree = another.tree;
  this->leaves = another.leaves;
  this->undo = another.undo;
  this->undo_log_likelihood = another.undo_log_likelihood;
  this->undo_smcfixed_part = another.undo_smcfixed_part;
  this->undo_pending = another.undo_pending;
  this->terms_valid = another.terms_valid;
  this->terms_version = another.terms_version;
  this->partial = another.partial;
  this->pending = another.pending;
  this->active = another.active;
  // (marks are all clear between evaluations)
  this->marked.assign(another.marked.size(), 0);
  this->item_term = another.item_term;
  this->item_statistics = another.item_statistics;
  this->group_count = another.group_count;
  this->group_sums = another.group_sums;
  this->changes_since_sum = another.changes_since_sum;
  this->outside = another.outside;
  this->occupied = another.occupied;
  this->pending_items = another.pending_items;
  // (sized when first used, by carry_over_from: not copied, step 1b)
  this->item_marked.clear();
  this->undo_items = another.undo_items;
  this->undo_item_statistics = another.undo_item_statistics;
  this->undo_groups = another.undo_groups;
  this->undo_group_sums = another.undo_group_sums;
  this->undo_outside = another.undo_outside;
  this->undo_occupied = another.undo_occupied;
  this->undo_changes = another.undo_changes;
  this->item_present = another.item_present;
  this->entered_count = another.entered_count;
}

// --- (C391) grouped plates ----------------------------------------------------

void PlateLikelihoodEstimatorOutput::move_item(uint32_t i, int64_t from, int64_t to, const double* old_statistics,
                                               const double* statistics, bool record)
{
  const size_t S = this->plate->number_of_statistics;
  if ((from == to) && ((from < 0) || std::equal(statistics, statistics + S, old_statistics)))
    return;
  // the group's count and sums before this change, once per group (grouped_apply
  // marks a group after its first item moves)
  auto keep = [&](int64_t t) {
    if (record && !this->marked[size_t(t)])
    {
      this->undo_groups.push_back(std::make_pair(uint32_t(t), this->group_count[size_t(t)]));
      const double* sums = &this->group_sums[size_t(t)*S];
      this->undo_group_sums.insert(this->undo_group_sums.end(), sums, sums + S);
    }
  };
  ++this->changes_since_sum;
  if (from == to)
  {
    // the same group, the item's statistics changed
    keep(from);
    double* sums = &this->group_sums[size_t(from)*S];
    if (this->group_count[size_t(from)] == 1)
      std::copy(statistics, statistics + S, sums);
    else
      for (size_t k = 0; k < S; ++k)
        sums[k] = (sums[k] - old_statistics[k]) + statistics[k];
    return;
  }
  if (from == -1)
    --this->outside;
  else if (from >= 0)
  {
    keep(from);
    double* sums = &this->group_sums[size_t(from)*S];
    if (--this->group_count[size_t(from)] == 0)
    {
      std::fill(sums, sums + S, 0.0);
      --this->occupied;
    }
    else
      for (size_t k = 0; k < S; ++k)
        sums[k] -= old_statistics[k];
  }
  if (to == -1)
    ++this->outside;
  else if (to >= 0)
  {
    keep(to);
    double* sums = &this->group_sums[size_t(to)*S];
    if (this->group_count[size_t(to)]++ == 0)
    {
      std::copy(statistics, statistics + S, sums);
      ++this->occupied;
    }
    else
      for (size_t k = 0; k < S; ++k)
        sums[k] += statistics[k];
  }
  *this->item_term.set(i) = to;
}

// the groups' counts and sums afresh from the items, in item order (as a full
// evaluation sums them)
void PlateLikelihoodEstimatorOutput::resum()
{
  const size_t S = this->plate->number_of_statistics, n_items = this->item_term.size();
  std::fill(this->group_count.begin(), this->group_count.end(), 0);
  std::fill(this->group_sums.begin(), this->group_sums.end(), 0.0);
  for (size_t i = 0; i < n_items; ++i)
  {
    const int64_t t = *this->item_term.get(i);
    if (t < 0)
      continue;
    ++this->group_count[size_t(t)];
    double* sums = &this->group_sums[size_t(t)*S];
    const double* statistics = this->item_statistics.get(i);
    for (size_t k = 0; k < S; ++k)
      sums[k] += statistics[k];
  }
  this->changes_since_sum = 0;
}

void PlateLikelihoodEstimatorOutput::resum_if_due()
{
  if (this->changes_since_sum > this->item_term.size())
    this->resum();
}

void PlateLikelihoodEstimatorOutput::clear_grouped_undo()
{
  this->undo_items.clear();
  this->undo_item_statistics.clear();
  this->undo_groups.clear();
  this->undo_group_sums.clear();
}

double PlateLikelihoodEstimatorOutput::group_value(const Parameters &parameters, uint32_t t)
{
  // (T1 stage d) the term in the number of groups with a member: (J, K)
  if (int64_t(t) == this->plate->count_term)
  {
    const double counts[2] = {double(this->occupied), double(this->plate->label_terms.size())};
    return this->plate->group(parameters, t, counts);
  }
  return this->plate->group(parameters, t, &this->group_sums[size_t(t)*this->plate->number_of_statistics]);
}

double PlateLikelihoodEstimatorOutput::grouped_value() const
{
  if (this->outside > 0)
    return -arma::datum::inf;
  if (this->plate->count_alone)
    return this->labellings_term();
  return this->plate->count_labellings ? this->tree_sum() + this->labellings_term() : this->tree_sum();
}

// (T1 stage b) log K!/(K − J)!: the labellings of the partition the
// allocations give, K labelled groups of which J have a member
double PlateLikelihoodEstimatorOutput::labellings_term() const
{
  const double K = double(this->plate->label_terms.size()), J = double(this->occupied);
  return std::lgamma(K + 1.0) - std::lgamma(K - J + 1.0);
}

// (T1 stage b) the items of the points whose presence changes with the
// count, their presence set; empty if the output is at the parameters' count
std::vector<uint32_t> PlateLikelihoodEstimatorOutput::entering_changes(const Parameters &parameters)
{
  std::vector<uint32_t> changed;
  PlateLikelihoodEstimator* p = this->plate;
  const size_t count = p->entering_count(parameters);
  if (count == this->entered_count)
    return changed;
  const std::vector<uint64_t> keys = p->entering_keys(parameters);
  const size_t low = std::min(count, this->entered_count), high = std::min(std::max(count, this->entered_count), keys.size());
  const char present = (count > this->entered_count) ? 1 : 0;
  for (size_t k = low; k < high; ++k)
  {
    auto found = p->item_element_readers[p->entering_v].find(keys[k]);
    if (found == p->item_element_readers[p->entering_v].end())
      continue;
    for (uint32_t i : found->second)
    {
      *this->item_present.set(i) = present;
      changed.push_back(i);
    }
  }
  this->entered_count = count;
  std::sort(changed.begin(), changed.end());
  return changed;
}

void PlateLikelihoodEstimatorOutput::entering_update(const Parameters &parameters)
{
  std::vector<uint32_t> changed = this->entering_changes(parameters);
  if (changed.empty())
    return;
  this->grouped_apply(parameters, changed, std::vector<uint32_t>(), false);
  this->set_value(this->grouped_value());
}

double PlateLikelihoodEstimatorOutput::grouped_full(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  const size_t n = p->number_of_terms(), n_items = p->number_of_items(), S = p->number_of_statistics;
  this->item_term.assign(n_items, 1, -1);
  this->item_statistics.assign(n_items, S, 0.0);
  this->group_count.assign(n, 0);
  this->group_sums.assign(n*S, 0.0);
  this->changes_since_sum = 0;
  this->outside = 0;
  this->occupied = 0;
  // (T1 stage b) points entering: an item is present if it reads no listed
  // element or one at a position below the count
  if (p->entering)
  {
    this->item_present.assign(n_items, 1, 1);
    this->entered_count = p->entering_count(parameters);
    const std::vector<uint64_t> keys = p->entering_keys(parameters);
    for (size_t k = this->entered_count; k < keys.size(); ++k)
    {
      auto found = p->item_element_readers[p->entering_v].find(keys[k]);
      if (found != p->item_element_readers[p->entering_v].end())
        for (uint32_t i : found->second)
          *this->item_present.set(i) = 0;
    }
  }
  for (size_t i = 0; i < n_items; ++i)
  {
    double label;
    p->item(parameters, i, label, this->item_statistics.set(i));
    int64_t t = (p->entering && !*this->item_present.get(i)) ? ABSENT : p->term_of_label(label);
    *this->item_term.set(i) = t;
    if (t == -1)
      ++this->outside;
    else if (t >= 0)
    {
      if (this->group_count[size_t(t)]++ == 0)
        ++this->occupied;
      double* sums = &this->group_sums[size_t(t)*S];
      const double* statistics = this->item_statistics.get(i);
      for (size_t k = 0; k < S; ++k)
        sums[k] += statistics[k];
    }
  }
  this->size_tree(n);
  for (size_t t = 0; t < n; ++t)
    this->tree[this->leaves + t] = this->group_value(parameters, uint32_t(t));
  this->build_tree();
  return this->grouped_value();
}

void PlateLikelihoodEstimatorOutput::grouped_apply(const Parameters &parameters, const std::vector<uint32_t> &changed_items,
                                                   const std::vector<uint32_t> &changed_terms, bool record)
{
  PlateLikelihoodEstimator* p = this->plate;
  const size_t n = p->number_of_terms(), S = p->number_of_statistics;
  if (this->marked.size() != n)
    this->marked.assign(n, 0);
  // (C413) the output's scratch, reused: no allocation once sized
  std::vector<uint32_t> &dirty = this->scratch_dirty;
  dirty.clear();
  auto mark = [&](int64_t t) {
    if ((t >= 0) && !this->marked[size_t(t)])
    {
      this->marked[size_t(t)] = 1;
      dirty.push_back(uint32_t(t));
    }
  };
  std::vector<double> &statistics = this->scratch_statistics, &old = this->scratch_old;
  statistics.resize(S);
  old.resize(S);
  const size_t occupied_before = this->occupied;
  if (record)
  {
    this->undo_outside = this->outside;
    this->undo_occupied = this->occupied;
    this->undo_changes = this->changes_since_sum;
  }
  for (uint32_t i : changed_items)
  {
    double label;
    p->item(parameters, i, label, statistics.data());
    const int64_t from = *this->item_term.get(i);
    const int64_t to = (p->entering && !*this->item_present.get(i)) ? ABSENT : p->term_of_label(label);
    double* kept = this->item_statistics.set(i);
    if (record)
    {
      this->undo_items.push_back(std::make_pair(i, from));
      this->undo_item_statistics.insert(this->undo_item_statistics.end(), kept, kept + S);
    }
    std::copy(kept, kept + S, old.begin());
    std::copy(statistics.begin(), statistics.end(), kept);
    this->move_item(i, from, to, old.data(), statistics.data(), record);
    mark(from);
    mark(to);
  }
  for (uint32_t t : changed_terms)
    mark(t);
  // (T1 stage d) a group emptied or filled: the term in their number
  if ((this->occupied != occupied_before) && (p->count_term >= 0))
    mark(p->count_term);
  for (uint32_t t : dirty)
  {
    this->marked[t] = 0;
    if (record)
      this->undo.push_back(std::make_pair(t, this->tree[this->leaves + t]));
    this->tree[this->leaves + t] = this->group_value(parameters, t);
  }
  if (4*dirty.size() > n)
    this->build_tree();
  else
    for (uint32_t t : dirty)
      this->update_tree(t);
  // (no change to undo: the sums may be made exact again)
  if (!record)
    this->resum_if_due();
}

void PlateLikelihoodEstimatorOutput::grouped_undo()
{
  const size_t S = this->plate->number_of_statistics;
  // (B1) everything as it was, exactly: the items' groups and statistics, the
  // groups' counts and sums, the counts and the terms' values
  for (size_t k = this->undo_items.size(); k-- > 0;)
  {
    const uint32_t i = this->undo_items[k].first;
    if (*this->item_term.get(i) != this->undo_items[k].second)
      *this->item_term.set(i) = this->undo_items[k].second;
    std::copy(this->undo_item_statistics.begin() + k*S, this->undo_item_statistics.begin() + (k + 1)*S,
              this->item_statistics.set(i));
  }
  for (size_t k = this->undo_groups.size(); k-- > 0;)
  {
    const uint32_t t = this->undo_groups[k].first;
    this->group_count[t] = this->undo_groups[k].second;
    std::copy(this->undo_group_sums.begin() + k*S, this->undo_group_sums.begin() + (k + 1)*S,
              this->group_sums.begin() + size_t(t)*S);
  }
  this->outside = this->undo_outside;
  this->occupied = this->undo_occupied;
  this->changes_since_sum = this->undo_changes;
  for (auto i = this->undo.rbegin(); i != this->undo.rend(); ++i)
    this->tree[this->leaves + i->first] = i->second;
  for (const auto &changed : this->undo)
    this->update_tree(changed.first);
  this->clear_grouped_undo();
}

// check_factor_index: every item's group and every group's value as computed afresh
void PlateLikelihoodEstimatorOutput::grouped_check(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  PlateLikelihoodEstimatorOutput fresh(*this);
  fresh.grouped_full(parameters);
  for (size_t i = 0; i < this->item_term.size(); ++i)
    if (*fresh.item_term.get(i) != *this->item_term.get(i))
      ilike::stop("check_factor_index: item " + std::to_string(i + 1) + " of the factor " + p->name +
                 " changed its group although none of the parameters it was listed as reading changed (its list of dependencies is wrong).");
  // (B1) the groups' sums, kept as items move, agree with a full evaluation's
  // to rounding: a wrong list of dependencies changes a value by far more
  for (size_t t = 0; t < p->number_of_terms(); ++t)
  {
    double a = fresh.tree[fresh.leaves + t], b = this->tree[this->leaves + t];
    if ((a != b) && !(std::isnan(a) && std::isnan(b)) && !(std::abs(a - b) <= 1e-9*(1.0 + std::abs(a))))
      ilike::stop("check_factor_index: group " + std::to_string(t + 1) + " of the factor " + p->name +
                 " changed although none of the parameters it was listed as reading changed (its list of dependencies is wrong).");
  }
}

double PlateLikelihoodEstimatorOutput::grouped_evaluate(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  this->undo.clear();
  this->clear_grouped_undo();
  this->undo_pending = false;
  double value;
  if (this->partial && this->terms_valid && (this->terms_version == p->structure_version) &&
      tree_fits(this->tree, this->leaves, p->number_of_terms()))
  {
    if (p->entering)
    {
      std::vector<uint32_t> changed = this->entering_changes(parameters);
      if (!changed.empty())
      {
        for (uint32_t i : this->pending_items)
          changed.push_back(i);
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        this->pending_items = changed;
      }
    }
    this->grouped_apply(parameters, this->pending_items, this->pending, false);
    if (p->check)
      this->grouped_check(parameters);
    value = this->grouped_value();
  }
  else
    value = this->grouped_full(parameters);
  this->terms_valid = true;
  this->terms_version = p->structure_version;
  this->partial = false;
  this->pending.clear();
  this->pending_items.clear();
  return value;
}

void PlateLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->plate->smcfixed_flag)
    this->log_likelihood_smcfixed_part = this->plate_evaluate(parameters);
  else if (this->plate->has_kernel_summary())
    this->plate->kernel_summary(parameters, this->kernel_values); // (c5: no random numbers)
}

int PlateLikelihoodEstimatorOutput::adaptive_summary_size() const
{
  if (this->plate->smcfixed_flag)
    return ExactLikelihoodEstimatorOutput::adaptive_summary_size();
  if (this->plate->has_kernel_summary())
    return 2;
  return this->plate->restores_by_evaluating() ? 0 : -1; // (W5 route F: from the point)
}

void PlateLikelihoodEstimatorOutput::adaptive_summary(double *values) const
{
  if (this->plate->smcfixed_flag)
  {
    ExactLikelihoodEstimatorOutput::adaptive_summary(values);
    return;
  }
  if (!this->plate->has_kernel_summary())
    return;
  values[0] = this->kernel_values[0];
  values[1] = this->kernel_values[1];
}

double PlateLikelihoodEstimatorOutput::smcadaptive_from_summary(const double *values, const Parameters &parameters) const
{
  if (this->plate->smcfixed_flag)
    return ExactLikelihoodEstimatorOutput::smcadaptive_from_summary(values, parameters);
  return this->plate->kernel_from_summary(values, parameters);
}

// (dev/efficiency.md W5, F2) the state of an output whose last evaluation
// gave this summary: when smcfixed, the value (ExactLikelihoodEstimatorOutput);
// with an ABC kernel's summary, a new output (no terms kept) holding the two
// numbers, its value the kernel at the tolerance in parameters (the
// expression the weights use). No random numbers.
void PlateLikelihoodEstimatorOutput::restore_from_summary(const double *values, const Parameters &parameters)
{
  if (this->plate->smcfixed_flag)
  {
    ExactLikelihoodEstimatorOutput::restore_from_summary(values, parameters);
    return;
  }
  if (!this->plate->has_kernel_summary())
    ilike::stop("PlateLikelihoodEstimatorOutput::restore_from_summary: this factor has no summary.");
  this->reinitialise(parameters);
  this->kernel_values[0] = values[0];
  this->kernel_values[1] = values[1];
  this->log_likelihood = this->plate->kernel_from_summary(values, parameters);
}

void PlateLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (this->plate->smcfixed_flag)
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  else
    this->log_likelihood = this->plate_evaluate(parameters);
}

void PlateLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for factors written as model statements.");
}

void PlateLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for factors written as model statements.");
}

// (C537; C545, mcmc-kernels.md F1) control variates under data tempering:
// refused, their full gradient at the centre would change with the terms in
// (minibatches alone are available)
static void refuse_tempered_subsample(const std::string &name)
{
  ilike::stop("control variates (adapt = control_variate(…)) are not available under data tempering (the factor " + name +
             "): the full gradient at the centre would change as data points enter; use subsample = m without them.");
}

static void refuse_tempered_gradient(const PlateLikelihoodEstimator* p, const std::string &name)
{
  ilike::stop("Gradients are not available for the factor " + name +
             " under data tempering (its terms have no generated gradient of chosen terms), so gradient-based proposals cannot be used with it in this SMC sampler.");
}

// (C537, smc.md DT-G) under data tempering the target has the first k terms
// whole and term k at power r (tempering_point, as tempered_value), so its
// gradient is the same weighted sum of the terms' gradients, from the
// generated gradient of chosen terms (C532): rows 0..k-1, plus r times row k
// (GB9) the plate's learning rate applied to gradients from its generated functions
static void scale_gradients(std::vector<arma::mat> &gradients, double scale)
{
  if (scale != 1.0)
    for (arma::mat &g : gradients)
      g *= scale;
}

std::vector<arma::mat> PlateLikelihoodEstimatorOutput::tempered_gradients(const std::vector<std::string> &variables,
                                                                          const Parameters &x) const
{
  const PlateLikelihoodEstimator* p = this->plate;
  // (DC-a) a restriction to chosen terms (no partial term) may also use the
  // generated gradient of chosen terms of a prior's plate (C541)
  PlateRowsGradientsPtr rows_gradients = p->rows_gradients_function;
  if ((rows_gradients == NULL) && p->subset_given)
    rows_gradients = p->term_gradients_function;
  if (rows_gradients == NULL)
    refuse_tempered_gradient(p, p->name);
  const size_t n = p->terms.n_rows;
  size_t k;
  double r;
  p->tempering_point(x, k, r);
  std::vector<arma::mat> gradients;
  if (k >= n)
  {
    // (all the data: as without tempering)
    if ((p->gradients_function == NULL) && (p->gradient_function == NULL))
      refuse_tempered_gradient(p, p->name);
    if (p->gradients_function != NULL)
      p->gradients_function(variables, gradients, x, p->plate_data());
    else
      for (const std::string &variable : variables)
        gradients.push_back(p->gradient_function(variable, x, p->plate_data()));
    scale_gradients(gradients, p->scale);
    return gradients;
  }
  if (k > 0)
    rows_gradients(variables, gradients, x, p->plate_data(), p->terms, arma::regspace<arma::uvec>(0, k - 1));
  else
    for (const std::string &variable : variables)
      gradients.push_back(arma::zeros(arma::size(x[variable])));
  if (r > 0.0)
  {
    std::vector<arma::mat> partial;
    rows_gradients(variables, partial, x, p->plate_data(), p->terms, arma::uvec({arma::uword(k)}));
    for (size_t i = 0; i < variables.size(); ++i)
      gradients[i] = gradients[i] + r*partial[i];
  }
  scale_gradients(gradients, p->scale);
  return gradients;
}

arma::mat PlateLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable,
                                                              const Parameters &x)
{
  if (this->plate->tempered)
    return this->tempered_gradients(std::vector<std::string>(1, variable), x)[0];
  if (this->plate->gradient_function == NULL)
    ilike::stop("Gradients are not available for the factor " + this->plate->name +
               " (written as model statements), so gradient-based proposals cannot be used with it.");
  return this->plate->scale*this->plate->gradient_function(variable, x, this->plate->plate_data());
}

// m of n terms, drawn uniformly without replacement, in their order (the
// same sum whatever the set's iteration order)
static arma::uvec draw_terms(size_t n, size_t m, RandomNumberGenerator &rng)
{
  std::unordered_set<arma::uword> chosen;
  chosen.reserve(2*m);
  for (size_t j = n - m; j < n; ++j)
  {
    arma::uword t = arma::uword(std::floor(runif(rng)*double(j + 1)));
    if (t > j)
      t = j;
    if (!chosen.insert(t).second)
      chosen.insert(j);
  }
  arma::uvec rows(m);
  size_t k = 0;
  for (arma::uword t : chosen)
    rows(k++) = t;
  rows = arma::sort(rows);
  return rows;
}

// (C532, mcmc-kernels.md Q4 T2) the minibatch estimate: m of the n terms
// drawn uniformly without replacement (Floyd's algorithm: m draws, whatever
// n), their gradients summed and scaled by n/m, an unbiased estimate of the
// factor's gradient; the exact gradient when m >= n or the plate cannot
// differentiate chosen terms (a grouped plate)
std::vector<arma::mat> PlateLikelihoodEstimatorOutput::get_subsampled_gradients_of_log(const std::vector<std::string> &variables,
                                                                                       const Parameters &x,
                                                                                       size_t m,
                                                                                       RandomNumberGenerator &rng)
{
  size_t n = this->plate->terms.n_rows;
  // (C545, mcmc-kernels.md F1) under data tempering: m of the k whole terms,
  // scaled by k/m, plus r times term k's exact gradient (an unbiased estimate
  // of the tempered gradient; the exact one when m >= k)
  double partial = 0.0;
  if (this->plate->tempered && (this->plate->rows_gradients_function != NULL))
  {
    size_t k;
    double r;
    this->plate->tempering_point(x, k, r);
    if ((k >= n) || (m >= k))
      return this->get_gradients_of_log(variables, x);
    n = k;
    partial = r;
  }
  if ((m >= n) || (this->plate->rows_gradients_function == NULL))
    return this->get_gradients_of_log(variables, x);
  const arma::uvec rows = draw_terms(n, m, rng);
  std::vector<arma::mat> gradients;
  this->plate->rows_gradients_function(variables, gradients, x, this->plate->plate_data(), this->plate->terms, rows);
  for (arma::mat &g : gradients)
    g = g*(this->plate->scale*double(n)/double(m));
  if (partial > 0.0)
  {
    std::vector<arma::mat> last;
    this->plate->rows_gradients_function(variables, last, x, this->plate->plate_data(), this->plate->terms, arma::uvec({arma::uword(n)}));
    for (size_t i = 0; i < gradients.size(); ++i)
      gradients[i] = gradients[i] + (this->plate->scale*partial)*last[i];
  }
  return gradients;
}

// (C541, pdmp.md W1-11 (c)) the factor graph of the plate's terms over the
// elements of one variable, from the structure's lists of readers
bool PlateLikelihoodEstimatorOutput::local_terms(const std::string &variable, arma::uword n_rows, arma::uword n_elements,
                                                 std::vector<std::vector<arma::uword>> &elements)
{
  PlateLikelihoodEstimator* p = this->plate;
  if ((p->term_gradients_function == NULL) || p->grouped || p->tempered)
    return false;
  if (!p->structure_built)
    p->build_structure();
  elements.assign(p->terms.n_rows, std::vector<arma::uword>());
  auto found = std::find(p->variables.begin(), p->variables.end(), variable);
  if (found == p->variables.end())
    return true; // (no term reads it)
  const size_t k = size_t(found - p->variables.begin());
  if (k < p->whole_readers.size())
    for (uint32_t t : p->whole_readers[k])
      for (arma::uword i = 0; i < n_elements; ++i)
        elements[t].push_back(i);
  if (k < p->element_readers.size())
    for (const auto &entry : p->element_readers[k])
    {
      const arma::uword row = arma::uword(entry.first >> 32), column = arma::uword(entry.first & 0xffffffffULL);
      const arma::uword position = row + column*n_rows;
      if (position >= n_elements)
        continue;
      for (uint32_t t : entry.second)
        elements[t].push_back(position);
    }
  for (std::vector<arma::uword> &list : elements)
  {
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
  }
  return true;
}

arma::mat PlateLikelihoodEstimatorOutput::term_gradient(const std::string &variable, const Parameters &x, size_t t) const
{
  const PlateLikelihoodEstimator* p = this->plate;
  std::vector<std::string> variables(1, variable);
  std::vector<arma::mat> gradients;
  p->term_gradients_function(variables, gradients, x, p->plate_data(), p->terms, arma::uvec({arma::uword(t)}));
  return p->scale*gradients[0];
}

bool PlateLikelihoodEstimatorOutput::subsamples(size_t m) const
{
  return (this->plate->rows_gradients_function != NULL) && (m < this->plate->terms.n_rows) && !this->plate->tempered;
}

// (C533, Q4 T3; Baker, Fearnhead, Fox & Nemeth 2019, their (4)) the same
// minibatch at x and at the centre: full_at_centre + (n/m) sum over it of
// [grad_i(x) - grad_i(centre)], unbiased for any centre, with a variance that
// grows with the distance from the centre rather than with n
std::vector<arma::mat> PlateLikelihoodEstimatorOutput::get_control_variate_gradients_of_log(const std::vector<std::string> &variables,
                                                                                            const Parameters &x,
                                                                                            size_t m,
                                                                                            RandomNumberGenerator &rng,
                                                                                            const Parameters &centre,
                                                                                            const std::vector<const arma::mat*> &full_at_centre)
{
  if (this->plate->tempered && (m < this->plate->terms.n_rows))
    refuse_tempered_subsample(this->plate->name);
  if (!this->subsamples(m))
    return this->get_gradients_of_log(variables, x);
  const size_t n = this->plate->terms.n_rows;
  const arma::uvec rows = draw_terms(n, m, rng);
  std::vector<arma::mat> at_x, at_centre;
  this->plate->rows_gradients_function(variables, at_x, x, this->plate->plate_data(), this->plate->terms, rows);
  this->plate->rows_gradients_function(variables, at_centre, centre, this->plate->plate_data(), this->plate->terms, rows);
  for (size_t i = 0; i < at_x.size(); ++i)
    at_x[i] = *full_at_centre[i] + (at_x[i] - at_centre[i])*(this->plate->scale*double(n)/double(m));
  return at_x;
}

// (C503) the second derivatives generated from its terms
arma::mat PlateLikelihoodEstimatorOutput::get_second_gradient_of_log(const std::string &variable1,
                                                                    const std::string &variable2,
                                                                    const Parameters &x)
{
  if (this->plate->tempered)
    ilike::stop("Second derivatives are not available for the factor " + this->plate->name + " under data tempering.");
  if (this->plate->hessian_function == NULL)
    ilike::stop("Second derivatives are not available for the factor " + this->plate->name +
               " (written as model statements): they are generated for statements on numbers and elements, not for those through "
               "vectors or matrices (%*%, mvnorm and the other vector distributions, row or matrix nodes), tnorm or vonmises.");
  return this->plate->scale*this->plate->hessian_function(variable1, variable2, x, this->plate->plate_data());
}

// several variables in one pass over the terms (C204)
std::vector<arma::mat> PlateLikelihoodEstimatorOutput::get_gradients_of_log(const std::vector<std::string> &variables,
                                                                            const Parameters &x)
{
  if (this->plate->tempered)
    return this->tempered_gradients(variables, x);
  if (this->plate->gradients_function == NULL)
    return LikelihoodEstimatorOutput::get_gradients_of_log(variables, x);
  std::vector<arma::mat> gradients;
  this->plate->gradients_function(variables, gradients, x, this->plate->plate_data());
  scale_gradients(gradients, this->plate->scale);
  return gradients;
}

bool PlateLikelihoodEstimatorOutput::evaluate_with_gradients(const Parameters &parameters,
                                                             const std::vector<std::string> &variables,
                                                             double &value,
                                                             std::vector<arma::mat> &gradients)
{
  // (check_factor_index checks the terms, which this does not keep)
  if ((this->plate->value_gradients_function == NULL) || this->plate->check || this->plate->tempered)
    return false;
  gradients.clear();
  value = this->plate->scale*this->plate->value_gradients_function(variables, gradients, parameters, this->plate->plate_data());
  scale_gradients(gradients, this->plate->scale);
  this->undo.clear();
  this->undo_pending = false;
  this->terms_valid = false;
  this->partial = false;
  this->pending.clear();
  this->set_value(value);
  return true;
}

arma::mat PlateLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                                        const Parameters &x)
{
  return this->get_gradient_of_log(variable, x);
}

void PlateLikelihoodEstimatorOutput::size_tree(size_t n)
{
  size_t m = 1;
  while (m < n)
    m = 2*m;
  this->leaves = m;
  this->tree.assign(2*m, 0.0);
}

void PlateLikelihoodEstimatorOutput::build_tree()
{
  for (size_t i = this->leaves - 1; i >= 1; --i)
    this->tree[i] = this->tree[2*i] + this->tree[2*i + 1];
}

void PlateLikelihoodEstimatorOutput::update_tree(uint32_t t)
{
  for (size_t i = (this->leaves + t)/2; i >= 1; i = i/2)
    this->tree[i] = this->tree[2*i] + this->tree[2*i + 1];
}

double PlateLikelihoodEstimatorOutput::tree_sum() const
{
  // (with one leaf, node 1 is that leaf)
  return this->tree[1];
}

// the tree holds n terms
static bool tree_fits(const std::vector<double> &tree, size_t leaves, size_t n)
{
  size_t m = 1;
  while (m < n)
    m = 2*m;
  return (leaves == m) && (tree.size() == 2*m);
}

void PlateLikelihoodEstimatorOutput::set_value(double value)
{
  if (this->plate->smcfixed_flag)
    this->log_likelihood_smcfixed_part = value;
  this->log_likelihood = value;
}

double PlateLikelihoodEstimatorOutput::prefix_sum(size_t k) const
{
  // the sum of leaves 0, ..., k - 1, from the nodes covering them
  double sum = 0.0;
  size_t lo = this->leaves, hi = this->leaves + k;
  while (lo < hi)
  {
    if (lo & 1)
      sum += this->tree[lo++];
    if (hi & 1)
      sum += this->tree[--hi];
    lo >>= 1;
    hi >>= 1;
  }
  return sum;
}

double PlateLikelihoodEstimatorOutput::tempered_value(const Parameters &parameters) const
{
  size_t k;
  double r;
  this->plate->tempering_point(parameters, k, r);
  if (k >= this->plate->number_of_terms())
    return this->tree_sum(); // (all the data: as without tempering)
  double value = this->prefix_sum(k);
  if (r > 0.0)
    value += r * this->tree[this->leaves + k];
  return value;
}

double PlateLikelihoodEstimatorOutput::tempered_evaluate(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  size_t n = p->number_of_terms();
  size_t k;
  double r;
  p->tempering_point(parameters, k, r);
  size_t needed = std::min(n, k + ((r > 0.0) ? size_t(1) : size_t(0)));
  this->undo.clear();
  this->undo_pending = false;
  bool keep = this->terms_valid && (this->terms_version == p->structure_version) &&
              tree_fits(this->tree, this->leaves, n);
  if (keep)
  {
    // the terms that changed with the parameters (among those evaluated),
    // then the terms the target now includes for the first time (a new step
    // of the sequence: its cost is that of the data added)
    std::vector<uint32_t> changed;
    if (this->partial)
      for (uint32_t t : this->pending)
        if (t < this->active)
          changed.push_back(t);
    for (size_t t = this->active; t < needed; ++t)
      changed.push_back(uint32_t(t));
    p->fill_terms(parameters, changed.data(), 0, changed.size(), this->tree.data() + this->leaves);
    if (needed > this->active)
      this->active = needed;
    if (4*changed.size() > n)
      this->build_tree();
    else
      for (uint32_t t : changed)
        this->update_tree(t);
    if (p->check)
    {
      for (size_t t = 0; t < this->active; ++t)
      {
        double fresh = p->term(parameters, t);
        double kept = this->tree[this->leaves + t];
        if ((fresh != kept) && !(std::isnan(fresh) && std::isnan(kept)) &&
            !(std::abs(fresh - kept) <= 1e-12*(1.0 + std::abs(fresh))))
          ilike::stop("check_factor_index: term " + std::to_string(t + 1) + " of the factor " + p->name +
                     " changed although none of the parameters it was listed as reading changed (its list of dependencies is wrong).");
      }
    }
  }
  else
  {
    this->size_tree(n);
    p->fill_terms(parameters, NULL, 0, needed, this->tree.data() + this->leaves);
    this->active = needed;
    this->build_tree();
  }
  this->terms_valid = true;
  this->terms_version = p->structure_version;
  this->partial = false;
  this->pending.clear();
  return this->tempered_value(parameters);
}

double PlateLikelihoodEstimatorOutput::plate_evaluate(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  if (p->tempered)
    return this->tempered_evaluate(parameters);
  if (p->grouped)
    return this->grouped_evaluate(parameters);
  size_t n = p->number_of_terms();
  this->undo.clear();
  this->undo_pending = false;
  bool use_pending = this->partial && this->terms_valid &&
                     (this->terms_version == p->structure_version) &&
                     tree_fits(this->tree, this->leaves, n);
  if (use_pending)
  {
    p->fill_terms(parameters, this->pending.data(), 0, this->pending.size(), this->tree.data() + this->leaves);
    if (4*this->pending.size() > n)
      this->build_tree();
    else
      for (uint32_t t : this->pending)
        this->update_tree(t);
    if (p->check)
    {
      // check_factor_index: every term must equal its value computed afresh
      for (size_t t = 0; t < n; ++t)
      {
        double fresh = p->term(parameters, t);
        double kept = this->tree[this->leaves + t];
        if ((fresh != kept) && !(std::isnan(fresh) && std::isnan(kept)) &&
            !(std::abs(fresh - kept) <= 1e-12*(1.0 + std::abs(fresh))))
          ilike::stop("check_factor_index: term " + std::to_string(t + 1) + " of the factor " + p->name +
                     " changed although none of the parameters it was listed as reading changed (its list of dependencies is wrong).");
      }
    }
  }
  else
  {
    this->size_tree(n);
    p->fill_terms(parameters, NULL, 0, n, this->tree.data() + this->leaves);
    this->build_tree();
  }
  this->terms_valid = true;
  this->terms_version = p->structure_version;
  this->partial = false;
  this->pending.clear();
  return this->tree_sum();
}

bool PlateLikelihoodEstimatorOutput::change_in_place(const Parameters &parameters,
                                                     const std::string &variable,
                                                     size_t row,
                                                     size_t column)
{
  PlateLikelihoodEstimator* p = this->plate;
  size_t n = p->number_of_terms();
  if (!this->terms_valid || this->partial || (this->terms_version != p->structure_version) ||
      !tree_fits(this->tree, this->leaves, n))
    return false;
  this->undo.clear();
  this->undo_log_likelihood = this->log_likelihood;
  this->undo_smcfixed_part = this->log_likelihood_smcfixed_part;
  this->undo_pending = true;
  size_t v = p->variables.size();
  for (size_t k = 0; k < p->variables.size(); ++k)
    if (p->variables[k] == variable)
      v = k;
  if (v == p->variables.size())
    return true; // no term reads the variable: nothing changes
  uint64_t linear_key = 0; // (used for elements outside the first column)
  if (column > 0)
  {
    const arma::mat* value = find_matrix(parameters, variable);
    if (value == NULL)
      ilike::stop("The factor " + p->name + ": internal error, " + variable + " changed but has no value.");
    linear_key = PlateLikelihoodEstimator::one_index_key(row, column, value->n_rows);
  }

  if (p->grouped)
  {
    // (C391) the items and the groups reading the element
    this->clear_grouped_undo();
    // (C413) the output's scratch, reused: no allocation once sized
    std::vector<uint32_t> &changed_items = this->scratch_items, &changed_terms = this->scratch_terms;
    changed_items.clear();
    changed_terms.clear();
    const uint64_t key = (uint64_t(row) << 32) | uint64_t(column);
    auto found_item = p->item_element_readers[v].find(key);
    if (found_item != p->item_element_readers[v].end())
      changed_items.assign(found_item->second.begin(), found_item->second.end());
    // (outside the first column: also those that read the element with one index)
    if (column > 0)
    {
      auto one_index = p->item_element_readers[v].find(linear_key);
      if (one_index != p->item_element_readers[v].end())
        changed_items.insert(changed_items.end(), one_index->second.begin(), one_index->second.end());
    }
    changed_items.insert(changed_items.end(), p->item_whole_readers[v].begin(), p->item_whole_readers[v].end());
    auto found_term = p->element_readers[v].find(key);
    if (found_term != p->element_readers[v].end())
      changed_terms.assign(found_term->second.begin(), found_term->second.end());
    if (column > 0)
    {
      auto one_index = p->element_readers[v].find(linear_key);
      if (one_index != p->element_readers[v].end())
      {
        changed_terms.insert(changed_terms.end(), one_index->second.begin(), one_index->second.end());
        std::sort(changed_terms.begin(), changed_terms.end());
        changed_terms.erase(std::unique(changed_terms.begin(), changed_terms.end()), changed_terms.end());
      }
    }
    changed_terms.insert(changed_terms.end(), p->whole_readers[v].begin(), p->whole_readers[v].end());
    if ((column > 0) || (!p->item_whole_readers[v].empty() && (found_item != p->item_element_readers[v].end())))
    {
      // (an item listed twice is recomputed once)
      std::sort(changed_items.begin(), changed_items.end());
      changed_items.erase(std::unique(changed_items.begin(), changed_items.end()), changed_items.end());
    }
    this->grouped_apply(parameters, changed_items, changed_terms, true);
    if (p->check)
      this->grouped_check(parameters);
    this->set_value(this->grouped_value());
    return true;
  }

  if (this->marked.size() != n)
    this->marked.assign(n, 0);
  // (under data tempering, only the terms evaluated so far)
  const size_t limit = p->tempered ? this->active : n;
  std::vector<uint32_t> &recomputed = this->scratch_terms; // (reused: no allocation once sized)
  recomputed.clear();
  auto recompute = [&](const std::vector<uint32_t> &readers) {
    for (uint32_t t : readers)
      if ((t < limit) && !this->marked[t])
      {
        this->marked[t] = 1;
        this->undo.push_back(std::make_pair(t, this->tree[this->leaves + t]));
        recomputed.push_back(t);
      }
  };
  const auto &elements = p->element_readers[v];
  auto found = elements.find((uint64_t(row) << 32) | uint64_t(column));
  if (found != elements.end())
    recompute(found->second);
  if (column > 0) // (those that read the element with one index)
  {
    auto one_index = elements.find(linear_key);
    if (one_index != elements.end())
      recompute(one_index->second);
  }
  recompute(p->whole_readers[v]);
  p->fill_terms(parameters, recomputed.data(), 0, recomputed.size(), this->tree.data() + this->leaves);
  // (C905) the partial sums: along each changed term's path, or, when more
  // than a quarter of the terms changed, rebuilt whole (as plate_evaluate
  // does; the nodes are the same function of the leaves either way)
  const bool rebuild = (4*this->undo.size() > n);
  for (const auto &changed : this->undo)
  {
    this->marked[changed.first] = 0;
    if (!rebuild)
      this->update_tree(changed.first);
  }
  if (rebuild)
    this->build_tree();
  if (p->check)
  {
    for (size_t t = 0; t < limit; ++t)
    {
      double fresh = p->term(parameters, t);
      double kept = this->tree[this->leaves + t];
      if ((fresh != kept) && !(std::isnan(fresh) && std::isnan(kept)) &&
          !(std::abs(fresh - kept) <= 1e-12*(1.0 + std::abs(fresh))))
        ilike::stop("check_factor_index: term " + std::to_string(t + 1) + " of the factor " + p->name +
                   " changed although none of the parameters it was listed as reading changed (its list of dependencies is wrong).");
    }
  }
  this->set_value(p->tempered ? this->tempered_value(parameters) : this->tree_sum());
  return true;
}

void PlateLikelihoodEstimatorOutput::undo_in_place()
{
  if (!this->undo_pending)
    return;
  if (this->plate->grouped)
  {
    this->grouped_undo();
    this->log_likelihood = this->undo_log_likelihood;
    this->log_likelihood_smcfixed_part = this->undo_smcfixed_part;
    this->undo.clear();
    this->undo_pending = false;
    return;
  }
  for (auto i = this->undo.rbegin(); i != this->undo.rend(); ++i)
    this->tree[this->leaves + i->first] = i->second;
  // (C905) as in change_in_place: rebuilt when more than a quarter changed
  if (4*this->undo.size() > this->plate->number_of_terms())
    this->build_tree();
  else
    for (const auto &changed : this->undo)
      this->update_tree(changed.first);
  this->log_likelihood = this->undo_log_likelihood;
  this->log_likelihood_smcfixed_part = this->undo_smcfixed_part;
  this->undo.clear();
  this->undo_pending = false;
}

void PlateLikelihoodEstimatorOutput::prepare_in_place(const Parameters &parameters)
{
  PlateLikelihoodEstimator* p = this->plate;
  if (!p->tempered && this->terms_valid && !this->partial && (this->terms_version == p->structure_version) &&
      tree_fits(this->tree, this->leaves, p->number_of_terms()))
  {
    // (T1 stage b) a new count: the points entered or left, by the partial update
    if (p->grouped && p->entering)
      this->entering_update(parameters);
    return;
  }
  // (the terms at the current parameters, whose value is already known: the
  // tree is made valid, the value kept)
  this->plate_evaluate(parameters);
}

void PlateLikelihoodEstimatorOutput::commit_in_place()
{
  this->clear_grouped_undo();
  if (this->plate->grouped)
    this->resum_if_due();
  this->undo.clear();
  this->undo_pending = false;
}

void PlateLikelihoodEstimatorOutput::carry_over_from(const LikelihoodEstimatorOutput &previous,
                                                     const Parameters &previous_parameters,
                                                     const Parameters &new_parameters,
                                                     const std::vector<std::string>* changed)
{
  this->partial = false;
  this->pending.clear();
  this->pending_items.clear();
  this->terms_valid = false;
  const PlateLikelihoodEstimatorOutput* source = dynamic_cast<const PlateLikelihoodEstimatorOutput*>(&previous);
  PlateLikelihoodEstimator* p = this->plate;
  size_t n = p->number_of_terms();
  // terms are carried from an evaluated output of the same plate and
  // structure, between two distinct parameter sets (the comparison below
  // could not see a change made in place to one object)
  if ((source == NULL) || (source == this) || (&previous_parameters == &new_parameters) ||
      (source->plate != p) || !source->terms_valid || source->partial ||
      (source->terms_version != p->structure_version) || !tree_fits(source->tree, source->leaves, n))
    return;

  if (this->marked.size() != n)
    this->marked.assign(n, 0);
  auto mark = [this](const std::vector<uint32_t> &readers) {
    for (uint32_t t : readers)
      if (!this->marked[t])
      {
        this->marked[t] = 1;
        this->pending.push_back(t);
      }
  };
  // (C391) a grouped plate's items
  const size_t n_items = p->grouped ? p->number_of_items() : 0;
  if (this->item_marked.size() != n_items)
    this->item_marked.assign(n_items, 0);
  auto mark_items = [this](const std::vector<uint32_t> &readers) {
    for (uint32_t i : readers)
      if (!this->item_marked[i])
      {
        this->item_marked[i] = 1;
        this->pending_items.push_back(i);
      }
  };
  // compare the values of variable v before and after, and mark the terms
  // reading its changed elements; true: give up (evaluate every term)
  auto examine = [&](size_t v) -> bool {
    const std::string &variable = p->variables[v];
    const arma::mat* before = find_matrix(previous_parameters, variable);
    const arma::mat* after = find_matrix(new_parameters, variable);
    if ((before == NULL) || (after == NULL) ||
        (before->n_rows != after->n_rows) || (before->n_cols != after->n_cols))
      return true;
    if ((before == after) || (before->memptr() == after->memptr()))
      return false;
    bool differs = false;
    const auto &elements = p->element_readers[v];
    for (arma::uword k = 0; k < after->n_elem; ++k)
    {
      double a = (*before)(k), b = (*after)(k);
      if ((a == b) || (std::isnan(a) && std::isnan(b)))
        continue;
      differs = true;
      if (!elements.empty() || p->grouped)
      {
        uint64_t key = (uint64_t(k % after->n_rows) << 32) | uint64_t(k / after->n_rows);
        auto found = elements.find(key);
        if (found != elements.end())
          mark(found->second);
        if (p->grouped)
        {
          auto found_item = p->item_element_readers[v].find(key);
          if (found_item != p->item_element_readers[v].end())
            mark_items(found_item->second);
        }
        // (outside the first column: those that read it with one index)
        if (k >= after->n_rows)
        {
          key = uint64_t(k) << 32;
          found = elements.find(key);
          if (found != elements.end())
            mark(found->second);
          if (p->grouped)
          {
            auto found_item = p->item_element_readers[v].find(key);
            if (found_item != p->item_element_readers[v].end())
              mark_items(found_item->second);
          }
        }
      }
    }
    if (differs)
    {
      mark(p->whole_readers[v]);
      if (p->grouped)
        mark_items(p->item_whole_readers[v]);
    }
    // most terms change: evaluate them all. (C411) For a grouped plate only
    // most items: its terms are the groups, recomputed from the kept sums
    // whatever their number (O(K)), while a full evaluation reads every item
    // (O(n)); a change of what only the groups read (a Dirichlet's
    // concentrations, a prior's hyperparameters) changes every term and no item
    return p->grouped ? (2*this->pending_items.size() > n_items) : (2*this->pending.size() > n);
  };
  bool all = false;
  if (changed != NULL)
  {
    // only the variables the move changed (C205): the others are the same
    // matrices, so their terms cannot have changed
    for (const std::string &name : *changed)
    {
      auto found = p->read_index.find(name);
      if ((found != p->read_index.end()) && examine(found->second))
      {
        all = true;
        break;
      }
    }
  }
  else
  {
    for (size_t v : p->variables_read)
      if (examine(v))
      {
        all = true;
        break;
      }
  }
  for (uint32_t t : this->pending)
    this->marked[t] = 0;
  for (uint32_t i : this->pending_items)
    this->item_marked[i] = 0;
  if (all)
  {
    this->pending.clear();
    this->pending_items.clear();
    return;
  }
  if (p->grouped)
  {
    this->item_term = source->item_term;
    this->item_statistics = source->item_statistics;
    this->group_count = source->group_count;
    this->group_sums = source->group_sums;
    this->changes_since_sum = source->changes_since_sum;
    this->outside = source->outside;
    this->occupied = source->occupied;
    this->item_present = source->item_present;
    this->entered_count = source->entered_count;
  }
  this->tree = source->tree;
  this->leaves = source->leaves;
  this->active = source->active;
  this->terms_version = source->terms_version;
  this->terms_valid = true;
  this->partial = true;
}

bool PlateLikelihoodEstimatorOutput::reinitialise(const Parameters &parameters)
{
  if (!ExactLikelihoodEstimatorOutput::reinitialise(parameters))
    return false;
  // the state of a new output: no terms (the tree keeps its memory)
  this->terms_valid = false;
  this->partial = false;
  this->pending.clear();
  return true;
}

bool PlateLikelihoodEstimatorOutput::assign_from(const LikelihoodEstimatorOutput &another)
{
  const PlateLikelihoodEstimatorOutput* source = dynamic_cast<const PlateLikelihoodEstimatorOutput*>(&another);
  if (source == NULL)
    return false;
  LikelihoodEstimatorOutput::make_copy(*source);
  ExactLikelihoodEstimatorOutput::make_copy(*source);
  this->make_copy(*source);
  return true;
}

bool PlateLikelihoodEstimatorOutput::repoint_estimator(LikelihoodEstimator* estimator_in)
{
  PlateLikelihoodEstimator* p = dynamic_cast<PlateLikelihoodEstimator*>(estimator_in);
  if (p == NULL)
    return false;
  this->estimator = p;
  this->plate = p;
  return true;
}

}
