#include <unordered_set>
#include "hooks.h"
#include "plate_likelihood_estimator.h"
#include <algorithm>
#include "plate_likelihood_estimator_output.h"

namespace ilike
{

// (out-of-class definition: the constant is used by reference)
const uint64_t PlateLikelihoodEstimator::NO_ELEMENT;

PlateLikelihoodEstimator::PlateLikelihoodEstimator()
  :ExactLikelihoodEstimator()
{
  this->structure = NULL;
  this->term_function = NULL;
  this->check = false;
  this->current_plate_data = NULL;
  this->structure_built = false;
  this->structure_version = 0;
}

PlateLikelihoodEstimator::PlateLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                                   size_t* seed_in,
                                                   Data* data_in,
                                                   PlateStructurePtr structure_in,
                                                   PlateTermPtr term_in,
                                                   const std::vector<std::string> &variables_in,
                                                   const std::string &name_in,
                                                   bool check_in,
                                                   bool smcfixed_flag_in)
  :ExactLikelihoodEstimator(rng_in, seed_in, data_in,
                            std::vector<DistributionFactor*>(),
                            std::vector<LikelihoodFactor*>(),
                            smcfixed_flag_in)
{
  this->structure = structure_in;
  this->term_function = term_in;
  this->variables = variables_in;
  this->name = name_in;
  this->check = check_in;
  this->current_plate_data = data_in;
  this->structure_built = false;
  this->structure_version = 0;
}

PlateLikelihoodEstimator::~PlateLikelihoodEstimator()
{
}

PlateLikelihoodEstimator::PlateLikelihoodEstimator(const PlateLikelihoodEstimator &another)
  :ExactLikelihoodEstimator(another)
{
  this->make_copy(another);
}

void PlateLikelihoodEstimator::operator=(const PlateLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  ExactLikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* PlateLikelihoodEstimator::duplicate() const
{
  return new PlateLikelihoodEstimator(*this);
}

void PlateLikelihoodEstimator::make_copy(const PlateLikelihoodEstimator &another)
{
  this->structure = another.structure;
  this->term_function = another.term_function;
  this->scale = another.scale;
  this->gradient_function = another.gradient_function;
  this->hessian_function = another.hessian_function;
  this->gradients_function = another.gradients_function;
  this->value_gradients_function = another.value_gradients_function;
  this->variables = another.variables;
  this->name = another.name;
  this->check = another.check;
  this->tempered = another.tempered;
  this->tempering_variable = another.tempering_variable;
  this->tempering_anneal = another.tempering_anneal;
  this->tempering_random = another.tempering_random;
  this->tempering_seed = another.tempering_seed;
  this->subset_given = another.subset_given;
  this->term_subset = another.term_subset;
  this->reads_unpermuted = another.reads_unpermuted;
  this->terms_unpermuted = another.terms_unpermuted;
  this->current_plate_data = another.current_plate_data;
  this->structure_built = another.structure_built;
  this->structure_version = another.structure_version;
  this->terms = another.terms;
  this->whole_readers = another.whole_readers;
  this->element_readers = another.element_readers;
  this->variables_read = another.variables_read;
  this->read_index = another.read_index;
  this->grouped = another.grouped;
  this->item_function = another.item_function;
  this->group_function = another.group_function;
  this->items = another.items;
  this->number_of_statistics = another.number_of_statistics;
  this->item_whole_readers = another.item_whole_readers;
  this->item_element_readers = another.item_element_readers;
  this->label_term = another.label_term;
  this->entering = another.entering;
  this->entering_element_variable = another.entering_element_variable;
  this->entering_order_variable = another.entering_order_variable;
  this->entering_count_variable = another.entering_count_variable;
  this->entering_v = another.entering_v;
  this->item_element = another.item_element;
  this->count_labellings = another.count_labellings;
  this->count_alone = another.count_alone;
  this->label_terms = another.label_terms;
  this->count_term = another.count_term;
  // (C960) these were not copied, so a duplicated plate (a parallel group's
  // copy of the factors) lost its minibatch and per-term gradients, its
  // maximum (a particle filter's early stopping) and an ABC kernel's summary
  this->rows_gradients_function = another.rows_gradients_function;
  this->term_gradients_function = another.term_gradients_function;
  this->terms_function = another.terms_function;
  this->maximum_function = another.maximum_function;
  this->summary_function = another.summary_function;
  this->from_summary_function = another.from_summary_function;
}

std::vector<std::string> PlateLikelihoodEstimator::functions_set() const
{
  std::vector<std::string> names;
  auto add = [&](bool set, const char *name) { if (set) names.push_back(name); };
  add(this->structure != NULL, "structure");
  add(this->term_function != NULL, "term");
  add(this->terms_function != NULL, "terms");
  add(this->gradient_function != NULL, "gradient");
  add(this->hessian_function != NULL, "hessian");
  add(this->gradients_function != NULL, "gradients");
  add(this->value_gradients_function != NULL, "value_gradients");
  add(this->rows_gradients_function != NULL, "rows_gradients");
  add(this->term_gradients_function != NULL, "term_gradients");
  add(this->item_function != NULL, "item");
  add(this->group_function != NULL, "group");
  add(this->maximum_function != NULL, "maximum");
  add(this->summary_function != NULL, "summary");
  add(this->from_summary_function != NULL, "from_summary");
  return names;
}

void PlateLikelihoodEstimator::set_entering(const std::string &element_variable_in, const std::string &order_variable_in,
                                            const std::string &count_variable_in)
{
  if (!this->grouped)
    ilike::stop("The factor " + this->name + ": points enter only a closed form over groups.");
  this->entering = true;
  this->entering_element_variable = element_variable_in;
  this->entering_order_variable = order_variable_in;
  this->entering_count_variable = count_variable_in;
  if (this->structure_built)
    this->build_item_elements();
}

// each item's element of the entering variable (an item reading two of its
// elements, or all of it, cannot enter with one point)
void PlateLikelihoodEstimator::build_item_elements()
{
  const size_t n_items = this->items.n_rows;
  this->item_element.assign(n_items, NO_ELEMENT);
  size_t v = this->variables.size();
  for (size_t k = 0; k < this->variables.size(); ++k)
    if (this->variables[k] == this->entering_element_variable)
      v = k;
  if (v == this->variables.size())
    return; // (no item reads it: every item is always present)
  this->entering_v = v;
  if (!this->item_whole_readers[v].empty())
    ilike::stop("The factor " + this->name + ": an item reads all of " + this->entering_element_variable +
               ", so its points cannot enter one at a time.");
  for (const auto &element : this->item_element_readers[v])
    for (uint32_t i : element.second)
    {
      if ((this->item_element[i] != NO_ELEMENT) && (this->item_element[i] != element.first))
        ilike::stop("The factor " + this->name + ": an item reads two elements of " + this->entering_element_variable +
                   ", so its points cannot enter one at a time.");
      this->item_element[i] = element.first;
    }
}

size_t PlateLikelihoodEstimator::entering_count(const Parameters &parameters) const
{
  const arma::mat* count = parameters.find_vector(this->entering_count_variable);
  if ((count == NULL) || (count->n_elem != 1) || ((*count)(0) < 0.0))
    ilike::stop("The factor " + this->name + ": the number of points entered, " + this->entering_count_variable + ", has no value.");
  return size_t((*count)(0));
}

std::vector<uint64_t> PlateLikelihoodEstimator::entering_keys(const Parameters &parameters) const
{
  const arma::mat* order = parameters.find_vector(this->entering_order_variable);
  const arma::mat* element = parameters.find_vector(this->entering_element_variable);
  if ((order == NULL) || (element == NULL))
    ilike::stop("The factor " + this->name + ": the order of the points entering, " + this->entering_order_variable + ", has no value.");
  std::vector<uint64_t> keys(order->n_elem);
  const size_t rows = std::max(element->n_rows, arma::uword(1));
  for (size_t p = 0; p < order->n_elem; ++p)
  {
    const size_t position = size_t((*order)(p)) - 1;
    keys[p] = (uint64_t(position % rows) << 32) | uint64_t(position / rows);
  }
  return keys;
}

void PlateLikelihoodEstimator::set_grouped(PlateItemPtr item_in, PlateGroupPtr group_in)
{
  if (this->tempered)
    ilike::stop("The factor " + this->name + " is a closed form over groups, which data tempering cannot take in point by point.");
  this->grouped = true;
  this->item_function = item_in;
  this->group_function = group_in;
  if (this->structure_built)
    this->build_structure();
}

void PlateLikelihoodEstimator::item(const Parameters &parameters, size_t i, double &label, double *statistics) const
{
  this->item_function(parameters, this->plate_data(), this->items, i, &label, statistics);
}

double PlateLikelihoodEstimator::group(const Parameters &parameters, size_t t, const double *statistics) const
{
  return this->scale*this->group_function(parameters, this->plate_data(), this->terms, t, statistics);
}

int64_t PlateLikelihoodEstimator::term_of_label(double label) const
{
  if (std::isnan(label))
    return -1;
  auto found = this->label_term.find(label);
  return (found == this->label_term.end()) ? int64_t(-1) : int64_t(found->second);
}

LikelihoodEstimatorOutput* PlateLikelihoodEstimator::initialise()
{
  if (!this->structure_built)
    this->build_structure();
  return new PlateLikelihoodEstimatorOutput(this);
}

LikelihoodEstimatorOutput* PlateLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return this->initialise();
}

void PlateLikelihoodEstimator::specific_change_data(Data* new_data)
{
  this->current_plate_data = new_data;
  this->build_structure();
}

const Data &PlateLikelihoodEstimator::plate_data() const
{
  static const Data no_data;
  return (this->current_plate_data != NULL) ? *this->current_plate_data : no_data;
}

bool PlateLikelihoodEstimator::term_gradients_at(const std::string &variable, const Parameters &parameters,
                                                 std::vector<arma::mat> &gradients) const
{
  PlateRowsGradientsPtr f = (this->term_gradients_function != NULL) ? this->term_gradients_function : this->rows_gradients_function;
  if (f == NULL)
    return false;
  const std::vector<std::string> variables(1, variable);
  gradients.clear();
  gradients.reserve(this->terms.n_rows);
  std::vector<arma::mat> one;
  for (arma::uword t = 0; t < this->terms.n_rows; ++t)
  {
    one.clear();
    f(variables, one, parameters, this->plate_data(), this->terms, arma::uvec({t}));
    gradients.push_back(one[0]);
  }
  return true;
}

double PlateLikelihoodEstimator::term(const Parameters &parameters, size_t t) const
{
  return this->scale*this->term_function(parameters, this->plate_data(), this->terms, t);
}

void PlateLikelihoodEstimator::fill_terms(const Parameters &parameters, const uint32_t* which, size_t first, size_t n, double* values) const
{
  if (this->terms_function == NULL)
  {
    for (size_t k = 0; k < n; ++k)
    {
      const size_t t = (which != NULL) ? which[k] : (first + k);
      values[t] = this->term(parameters, t);
    }
    return;
  }
  if (n == 0)
    return;
  this->terms_function(parameters, this->plate_data(), this->terms, which, first, n, values);
  if (this->scale != 1.0)
    for (size_t k = 0; k < n; ++k)
      values[(which != NULL) ? which[k] : (first + k)] *= this->scale;
}

void PlateLikelihoodEstimator::set_data_tempering(const std::string &variable_in, bool anneal_in, bool random_order_in, size_t seed_in)
{
  if (this->grouped)
    ilike::stop("The factor " + this->name + " is a closed form over groups, which data tempering cannot take in point by point.");
  this->tempered = true;
  this->tempering_variable = variable_in;
  this->tempering_anneal = anneal_in;
  this->tempering_random = random_order_in;
  this->tempering_seed = seed_in;
  if (this->structure_built)
    this->build_structure();
}

// (DC-a) the factor restricted to chosen terms: they are put first when the
// structure is built, and the target is always the first of them whole
void PlateLikelihoodEstimator::set_term_subset(const std::vector<size_t> &terms_in)
{
  if (this->grouped)
    ilike::stop("The factor " + this->name + " is a closed form over groups, which cannot be divided between the nodes of a tree.");
  if (this->tempered && !this->subset_given)
    ilike::stop("The factor " + this->name + ": data tempering and a tree of targets cannot be combined.");
  this->tempered = true;
  this->subset_given = true;
  this->tempering_random = false;
  this->term_subset = terms_in;
  std::sort(this->term_subset.begin(), this->term_subset.end());
  this->term_subset.erase(std::unique(this->term_subset.begin(), this->term_subset.end()), this->term_subset.end());
  if (this->structure_built)
    this->build_structure();
}

const arma::mat &PlateLikelihoodEstimator::unpermuted_reads()
{
  if (!this->structure_built)
    this->build_structure();
  return this->reads_unpermuted;
}

size_t PlateLikelihoodEstimator::number_of_unpermuted_terms()
{
  if (!this->structure_built)
    this->build_structure();
  return this->terms_unpermuted;
}

void PlateLikelihoodEstimator::tempering_point(const Parameters &parameters, size_t &k, double &r) const
{
  size_t n = this->number_of_terms();
  if (this->subset_given)
  {
    k = std::min(this->term_subset.size(), n);
    r = 0.0;
    return;
  }
  double phi = parameters[this->tempering_variable](0);
  if (!(phi > 0.0))
    phi = 0.0;
  if (phi > 1.0)
    phi = 1.0;
  double x = double(n) * phi;
  r = 0.0;
  if (this->tempering_anneal)
  {
    k = size_t(std::floor(x));
    if (k >= n)
      k = n;
    else
      r = x - double(k);
  }
  else
  {
    k = size_t(std::ceil(x));
    if (k > n)
      k = n;
  }
}

// a permutation of 0, ..., n - 1 from a seed (Fisher-Yates with splitmix64,
// so that the order is the same on every platform)
std::vector<size_t> tempering_permutation(size_t n, size_t seed)
{
  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i)
    order[i] = i;
  uint64_t state = uint64_t(seed) + 0x9E3779B97F4A7C15ULL;
  auto next = [&state]() {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  };
  for (size_t i = n; i > 1; --i)
  {
    size_t j = size_t(next() % uint64_t(i));
    std::swap(order[i - 1], order[j]);
  }
  return order;
}

void PlateLikelihoodEstimator::build_structure()
{
  Data structure_data = this->structure(this->plate_data());
  this->terms = structure_data["terms"];
  arma::mat reads = structure_data["reads"];
  size_t n_terms = this->terms.n_rows;
  this->reads_unpermuted = reads;
  this->terms_unpermuted = n_terms;
  const bool subset_order = this->subset_given && (n_terms > 1);
  if ((this->tempered && this->tempering_random && (n_terms > 1)) || subset_order)
  {
    // (data tempering) term j of the plate is term order[j] of the
    // statements: the terms' rows, and the term numbers in the reads, follow
    // ((DC-a) a restriction: the chosen terms first, in their order)
    std::vector<size_t> order;
    if (subset_order)
    {
      std::vector<bool> chosen(n_terms, false);
      for (size_t t : this->term_subset)
      {
        if (t >= n_terms)
          ilike::stop("The factor " + this->name + ": internal error in the terms of a node.");
        chosen[t] = true;
        order.push_back(t);
      }
      for (size_t t = 0; t < n_terms; ++t)
        if (!chosen[t])
          order.push_back(t);
    }
    else
      order = tempering_permutation(n_terms, this->tempering_seed);
    std::vector<size_t> position(n_terms);
    arma::mat permuted(this->terms.n_rows, this->terms.n_cols);
    for (size_t j = 0; j < n_terms; ++j)
    {
      permuted.row(j) = this->terms.row(order[j]);
      position[order[j]] = j;
    }
    this->terms = permuted;
    for (arma::uword r = 0; r < reads.n_rows; ++r)
      if ((reads(r, 0) >= 0) && (size_t(reads(r, 0)) < n_terms))
        reads(r, 0) = double(position[size_t(reads(r, 0))]);
    // (the reads grouped by term, as below expects)
    arma::uvec by_term = arma::stable_sort_index(reads.col(0));
    reads = reads.rows(by_term);
  }
  size_t n_variables = this->variables.size();
  if (n_terms > size_t(UINT32_MAX))
    ilike::stop("The factor " + this->name + " has too many terms.");

  std::vector<bool> read(n_variables, false);
  // the readers of each variable as a whole and of each of its elements,
  // from rows (reader, variable, row, column) grouped by reader
  auto readers_from = [&](const arma::mat &list, size_t n_readers,
                          std::vector<std::vector<uint32_t>> &whole,
                          std::vector<std::unordered_map<uint64_t, std::vector<uint32_t>>> &elements) {
    whole.assign(n_variables, std::vector<uint32_t>());
    elements.assign(n_variables, std::unordered_map<uint64_t, std::vector<uint32_t>>());
    for (arma::uword r = 0; r < list.n_rows; ++r)
    {
      double t = list(r, 0), v = list(r, 1), row = list(r, 2), col = list(r, 3);
      if ((t < 0) || (size_t(t) >= n_readers) || (v < 0) || (size_t(v) >= n_variables))
        ilike::stop("The factor " + this->name + ": internal error in its list of dependencies.");
      size_t variable = size_t(v);
      uint32_t number = uint32_t(t);
      read[variable] = true;
      std::vector<uint32_t> &readers = ((row < 0) || (col < 0)) ? whole[variable]
                                       : elements[variable][(uint64_t(row) << 32) | uint64_t(col)];
      if (readers.empty() || readers.back() != number)
        readers.push_back(number);
    }
  };
  readers_from(reads, n_terms, this->whole_readers, this->element_readers);
  this->label_term.clear();
  if (this->grouped)
  {
    // (C391) the items and what they read; the term of each label (column 1)
    this->items = structure_data["items"];
    arma::mat item_reads = structure_data["item_reads"];
    this->number_of_statistics = size_t(arma::mat(structure_data["statistics"])(0));
    if (this->items.n_rows > size_t(UINT32_MAX))
      ilike::stop("The factor " + this->name + " has too many items.");
    readers_from(item_reads, this->items.n_rows, this->item_whole_readers, this->item_element_readers);
    for (size_t t = 0; t < n_terms; ++t)
    {
      double label = this->terms(t, 1);
      if (std::isnan(label))
        continue;
      if (!this->label_term.insert(std::make_pair(label, uint32_t(t))).second)
        ilike::stop("The factor " + this->name + ": two groups have the label " + std::to_string(label) + ".");
    }
    this->label_terms.clear();
    for (const auto &entry : this->label_term)
      this->label_terms.push_back(entry.second);
    std::sort(this->label_terms.begin(), this->label_terms.end());
    this->count_term = -1;
    if (const arma::mat* found = static_cast<const Parameters&>(structure_data).find_vector("count_term"))
    {
      const double row = (*found)(0);
      if ((row < 0.0) || (row >= double(n_terms)) || !std::isnan(this->terms(size_t(row), 1)))
        ilike::stop("The factor " + this->name + ": its term in the number of groups is not a term without a label.");
      this->count_term = int64_t(row);
    }
  }
  this->variables_read.clear();
  this->read_index.clear();
  for (size_t v = 0; v < n_variables; ++v)
    if (read[v])
    {
      this->variables_read.push_back(v);
      this->read_index[this->variables[v]] = v;
    }
  this->structure_built = true;
  this->structure_version = this->structure_version + 1;
  if (this->entering)
    this->build_item_elements();
}


// (dev/plan.md 3.22 U5b, C312) from the records of what each term reads
int PlateLikelihoodEstimator::terms_read_one_element(const std::string &variable) const
{
  if (!this->structure_built)
    return -1;
  auto found = this->read_index.find(variable);
  if (found == this->read_index.end())
    return 1;
  if (this->grouped)
    return 0; // (C391: a group's value depends on all its members)
  const size_t v = found->second;
  if ((v < this->whole_readers.size()) && !this->whole_readers[v].empty())
    return 0;
  if (v >= this->element_readers.size())
    return 1;
  std::unordered_set<uint32_t> seen;
  for (const auto &element : this->element_readers[v])
    for (uint32_t term : element.second)
      if (!seen.insert(term).second)
        return 0;
  return 1;
}

}
