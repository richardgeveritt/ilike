#ifndef PLATELIKELIHOODESTIMATOR_H
#define PLATELIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>
#include "exact_likelihood_estimator.h"

namespace ilike
{

// A factor made of many terms, each reading a few elements of the parameters
// (dev/plan.md 3.6 Layer 1, I4b). Written by the ilike language for model
// statements: the structure function lists the terms (one row each: the
// statement, then its loop indices) and what each term reads (rows: term,
// variable, row, column, with row = column = -1 for the whole variable,
// 0-based, variables numbered in `variables`); the term function gives one
// term's log density. The factor's value is the sum of its terms, in order.
// Each output keeps its terms' values, so that a move recomputes only the
// terms whose inputs changed (PlateLikelihoodEstimatorOutput).
typedef Data (*PlateStructurePtr)(const Data &data);
// (dev/plan.md 3.21 (c5)) a factor that is one ABC kernel: a point's two
// summary numbers, and the kernel at the current tolerance from them
typedef void (*AbcSummaryPtr)(const Parameters &parameters, const Data &data, double *values);
typedef double (*AbcFromSummaryPtr)(const double *values, const Parameters &parameters, const Data &data);
typedef double (*PlateTermPtr)(const Parameters &parameters,
                               const Data &data,
                               const arma::mat &terms,
                               size_t term);
// (C2740) the log densities of n terms (which[0], ..., which[n - 1], or first,
// first + 1, ... if which is NULL), term t's put in values[t]: generated for
// terms that read a series (a node reading its own earlier elements), whose
// elements are then computed once for the n terms and not once for each
typedef void (*PlateTermsPtr)(const Parameters &parameters,
                              const Data &data,
                              const arma::mat &terms,
                              const uint32_t* which,
                              size_t first,
                              size_t n,
                              double* values);
// the factor's gradient with respect to one variable (generated from its
// terms, dev/plan.md I4e)
typedef arma::mat (*PlateGradientPtr)(const std::string &variable,
                                      const Parameters &parameters,
                                      const Data &data);

// (C503) the factor's second derivatives with respect to two variables
// (generated from its terms)
typedef arma::mat (*PlateHessianPtr)(const std::string &variable1,
                                     const std::string &variable2,
                                     const Parameters &parameters,
                                     const Data &data);

// the gradients of several variables in one pass over the terms (C204)
typedef void (*PlateGradientsPtr)(const std::vector<std::string> &variables,
                                  std::vector<arma::mat> &gradients,
                                  const Parameters &parameters,
                                  const Data &data);

// the factor's value and the gradients of several variables in one pass (C222)
typedef double (*PlateValueGradientsPtr)(const std::vector<std::string> &variables,
                                         std::vector<arma::mat> &gradients,
                                         const Parameters &parameters,
                                         const Data &data);
// (C532) the gradients of chosen terms (rows of the terms table), summed
typedef void (*PlateRowsGradientsPtr)(const std::vector<std::string> &variables,
                                      std::vector<arma::mat> &gradients,
                                      const Parameters &parameters,
                                      const Data &data,
                                      const arma::mat &terms,
                                      const arma::uvec &rows);

// (C391, dev/algorithms/conditional-smc.md T1 (a2)) a grouped plate: each
// item (a datum, an allocation) gives a group label and a fixed number of
// additive statistics (label NaN: outside every group, the factor is then
// -Inf); each term is a group, whose value is computed from the sum of its
// members' statistics (empty: all zeros), or a term no item reaches (label NaN)
typedef void (*PlateItemPtr)(const Parameters &parameters,
                             const Data &data,
                             const arma::mat &items,
                             size_t item,
                             double *label,
                             double *statistics);
typedef double (*PlateGroupPtr)(const Parameters &parameters,
                                const Data &data,
                                const arma::mat &terms,
                                size_t term,
                                const double *statistics);

class PlateLikelihoodEstimatorOutput;

// a permutation of 0, ..., n - 1 from a seed, the same on every platform: data
// tempering's random order (plates; scoring rules, GB11)
std::vector<size_t> tempering_permutation(size_t n, size_t seed);

class PlateLikelihoodEstimator : public ExactLikelihoodEstimator
{
public:

  PlateLikelihoodEstimator();
  PlateLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           PlateStructurePtr structure_in,
                           PlateTermPtr term_in,
                           const std::vector<std::string> &variables_in,
                           const std::string &name_in,
                           bool check_in,
                           bool smcfixed_flag_in);
  virtual ~PlateLikelihoodEstimator();

  PlateLikelihoodEstimator(const PlateLikelihoodEstimator &another);
  void operator=(const PlateLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);

  size_t number_of_terms() const { return this->terms.n_rows; }
  // (GB2c, dev/algorithms/generalised-bayes.md) every term's value at
  // parameters, in order (for the R functions that need each observation's
  // loss: calibrate_rate(method = "information"))
  std::vector<double> term_values(const Parameters &parameters) const
  {
    std::vector<double> values(this->terms.n_rows);
    this->fill_terms(parameters, NULL, 0, values.size(), values.data());
    return values;
  }

  // data tempering (dev/plan.md 3.20, S2): the terms are put in tempering
  // order (a random order fixed by the seed, or the order given) when the
  // structure is built; at a value phi of the sequence variable, with n terms
  // and n phi = k + r, the target has the first k terms and term k + 1 to the
  // power r (anneal), or the first ceil(n phi) terms
  void set_data_tempering(const std::string &variable_in, bool anneal_in, bool random_order_in, size_t seed_in);
  bool is_tempered() const { return this->tempered; }
  // (dev/algorithms/smc.md DC-a) the factor restricted to chosen terms (their
  // numbers in the plate's own order, 0-based): the data-tempering path at a
  // fixed point, the chosen terms put first and only they evaluated
  void set_term_subset(const std::vector<size_t> &terms_in);
  bool has_term_subset() const { return this->subset_given; }
  // what each term reads, in the plate's own term numbering (rows: term,
  // variable, row, column; -1 for the whole variable), and the variables'
  // names; the structure is built if it was not
  const arma::mat &unpermuted_reads();
  size_t number_of_unpermuted_terms();
  const std::vector<std::string> &get_variables() const { return this->variables; }
  void tempering_point(const Parameters &parameters, size_t &k, double &r) const;
  void set_gradient(PlateGradientPtr gradient_in) { this->gradient_function = gradient_in; }
  void set_hessian(PlateHessianPtr hessian_in) { this->hessian_function = hessian_in; } // (C503)
  bool gradient_available(const std::string &variable) const { return this->gradient_function != NULL; } // (C375)
  // (dev/plan.md 3.21 (c4)) the factor's largest value (generated from its
  // terms' maxima), for early rejection; without it, not known (+Inf). (It
  // used to be ExactLikelihoodEstimator's, which with no factors of its own
  // gave 0, as if known.)
  void set_maximum(EvaluateLogLikelihoodPtr maximum_in) { this->maximum_function = maximum_in; }
  // (dev/plan.md 3.21 (c5)) an ABC kernel's summaries: with them the factor
  // supports flat generations even when it changes along the SMC sequence
  // (an outer tolerance), its points weighted from two numbers each
  void set_kernel_summary(AbcSummaryPtr summary_in, AbcFromSummaryPtr from_summary_in)
  {
    this->summary_function = summary_in;
    this->from_summary_function = from_summary_in;
  }
  bool has_kernel_summary() const { return (this->summary_function != NULL) && !this->tempered; }
  void kernel_summary(const Parameters &parameters, double *values) const { this->summary_function(parameters, *this->data, values); }
  double kernel_from_summary(const double *values, const Parameters &parameters) const
  {
    return this->scale*this->from_summary_function(values, parameters, *this->data);
  }
  bool supports_flat_generations() const { return this->smcfixed_flag || this->has_kernel_summary(); }
  // (dev/efficiency.md W5, F2) an output is put back from the kernel's two
  // numbers (its value at the restore's tolerance computed from them), so the
  // SMC's moves keep flat generations along a tolerance sequence too
  bool supports_restore_from_summary() const { return this->smcfixed_flag || this->has_kernel_summary(); }
  // (dev/efficiency.md W5, route F) otherwise kept through the points, except
  // under data tempering, whose per-term values are the particle's state (a
  // new step evaluates only the data added; owner: "Keep them rich")
  bool restores_by_evaluating() const { return !this->smcfixed_flag && !this->tempered && !this->has_kernel_summary(); }
  int terms_read_one_element(const std::string &variable) const; // (U5b)
  double log_maximum(const Parameters &parameters) const
  {
    if (this->maximum_function == NULL)
      return arma::datum::inf;
    return this->scale*this->maximum_function(parameters, *this->data);
  }
  void set_gradients(PlateGradientsPtr gradients_in) { this->gradients_function = gradients_in; }
  // (GB9) the learning rate w > 0 of rate y = w
  void set_scale(double scale_in) { this->scale = scale_in; }
  double get_scale() const { return this->scale; }
  // (C391) a grouped plate (the structure then also lists the items, what
  // they read and the number of statistics)
  void set_grouped(PlateItemPtr item_in, PlateGroupPtr group_in);
  bool is_grouped() const { return this->grouped; }
  size_t number_of_items() const { return this->items.n_rows; }
  void set_value_gradients(PlateValueGradientsPtr value_gradients_in) { this->value_gradients_function = value_gradients_in; }
  void set_rows_gradients(PlateRowsGradientsPtr rows_gradients_in) { this->rows_gradients_function = rows_gradients_in; } // (C532)
  // (C541, pdmp.md W1-11 (c)) the gradient of chosen terms for local BPS, the
  // prior's plate's too (unlike rows_gradients, which minibatches use and
  // which a prior, always exact, does not have)
  void set_terms(PlateTermsPtr terms_in) { this->terms_function = terms_in; } // (C2740)
  void set_term_gradients(PlateRowsGradientsPtr term_gradients_in) { this->term_gradients_function = term_gradients_in; }
  // (GB10, dev/algorithms/generalised-bayes.md GB-10) the gradients of each
  // term t (in variable's shape, without the scale), for pro's log score;
  // false if the plate has no generated gradients of chosen terms
  bool term_gradients_at(const std::string &variable, const Parameters &parameters, std::vector<arma::mat> &gradients) const;
  // (C960) the names of the generated functions it holds (for a test that
  // a copy holds the same ones)
  std::vector<std::string> functions_set() const;
  // (T1 stage b, dev/algorithms/conditional-smc.md) points entering a grouped
  // plate, for split–merge's conditional SMC: the parameter order_variable
  // lists elements of element_variable (1-based, as a vector's positions),
  // and the items reading an element at a position >= the value of
  // count_variable are absent (in no group, not outside); the items reading
  // no listed element are always present. (Set on the sampler's own copies of
  // the factors only.)
  void set_entering(const std::string &element_variable_in, const std::string &order_variable_in, const std::string &count_variable_in);
  bool is_entering() const { return this->entering; }
  // (T1 stage b) the factor's value plus log K!/(K − J)!, K the number of
  // labelled groups and J those with a member: the number of labellings of a
  // partition, so that a target on labelled allocations becomes the
  // partition's (the split–merge sampler's targets)
  // alone: that number alone, without the factor's value (a target in which
  // the factor is raised to a power, and the number of labellings is not)
  void set_count_labellings(bool count_in, bool alone_in = false)
  {
    this->count_labellings = count_in;
    this->count_alone = alone_in;
  }

protected:
  AbcSummaryPtr summary_function = NULL;
  AbcFromSummaryPtr from_summary_function = NULL;
  EvaluateLogLikelihoodPtr maximum_function = NULL;

  friend PlateLikelihoodEstimatorOutput;

  void specific_change_data(Data* new_data);

  // (re)reads the structure from the data; increments structure_version
  void build_structure();
  const Data &plate_data() const;
  double term(const Parameters &parameters, size_t t) const;
  // (C2740) the terms which[0..n-1] (or, if NULL, first..first+n-1), each t's in values[t]
  void fill_terms(const Parameters &parameters, const uint32_t* which, size_t first, size_t n, double* values) const;

  PlateStructurePtr structure;
  PlateTermPtr term_function;
  PlateTermsPtr terms_function = NULL; // (C2740; only for terms reading a series)
  PlateGradientPtr gradient_function = NULL;
  PlateHessianPtr hessian_function = NULL; // (C503)
  PlateGradientsPtr gradients_function = NULL;
  PlateValueGradientsPtr value_gradients_function = NULL;
  PlateRowsGradientsPtr rows_gradients_function = NULL; // (C532)
  PlateRowsGradientsPtr term_gradients_function = NULL; // (C541)
  std::vector<std::string> variables;
  std::string name;
  // check_factor_index: after a partial evaluation, recompute every term and
  // stop if one not recomputed changed (a wrong dependency list)
  bool check;

  // data tempering (set_data_tempering)
  bool tempered = false;
  std::string tempering_variable;
  bool tempering_anneal = true;
  bool tempering_random = true;
  size_t tempering_seed = 0;
  // (DC-a) a restriction to chosen terms (set_term_subset)
  bool subset_given = false;
  std::vector<size_t> term_subset;
  arma::mat reads_unpermuted;
  size_t terms_unpermuted = 0;

  Data* current_plate_data;
  bool structure_built;
  // outputs carry term values only within one version of the structure
  size_t structure_version;
  arma::mat terms;
  // the terms reading each variable as a whole, and each element of it
  // (key: row << 32 | column). A read with one index, B[k], is kept as (row
  // k - 1, column 0) whatever the variable's shape, which the structure does
  // not know: for an element outside the first column it is under a key of
  // its own, one_index_key, so the readers of such an element are those of
  // both keys
  std::vector<std::vector<uint32_t>> whole_readers;
  static uint64_t one_index_key(uint64_t row, uint64_t column, uint64_t n_rows) { return (row + column*n_rows) << 32; }
  std::vector<std::unordered_map<uint64_t, std::vector<uint32_t>>> element_readers;
  // the variables some term reads, and their numbers by name (C205)
  std::vector<size_t> variables_read;
  std::unordered_map<std::string, size_t> read_index;

  // (C391) a grouped plate: the items, what each reads, the number of
  // statistics, and the term of each label
  bool grouped = false;
  PlateItemPtr item_function = NULL;
  PlateGroupPtr group_function = NULL;
  arma::mat items;
  size_t number_of_statistics = 0;
  std::vector<std::vector<uint32_t>> item_whole_readers;
  std::vector<std::unordered_map<uint64_t, std::vector<uint32_t>>> item_element_readers;
  std::unordered_map<double, uint32_t> label_term;
  // an item's label and statistics (label NaN when outside), and a group's value
  void item(const Parameters &parameters, size_t i, double &label, double *statistics) const;
  double group(const Parameters &parameters, size_t t, const double *statistics) const;
  // the term of a label, or -1
  int64_t term_of_label(double label) const;
  // (T1 stage b) points entering (set_entering): the element each item reads
  // (row << 32 | column; NO_ELEMENT for none), built with the structure
  bool entering = false;
  std::string entering_element_variable, entering_order_variable, entering_count_variable;
  size_t entering_v = 0; // (the element variable's number among variables)
  std::vector<uint64_t> item_element;
  static const uint64_t NO_ELEMENT = ~uint64_t(0);
  void build_item_elements();
  // the count, and each listed element's key in order
  size_t entering_count(const Parameters &parameters) const;
  std::vector<uint64_t> entering_keys(const Parameters &parameters) const;
  bool count_labellings = false;
  bool count_alone = false;
  // (GB9, dev/algorithms/generalised-bayes.md GB-9) a learning rate on a
  // likelihood written with ~ (rate y = w): every value, gradient and second
  // derivative of the generated functions is multiplied by it; 1 otherwise
  double scale = 1.0;
  std::vector<uint32_t> label_terms; // (the labelled groups)
  // (T1 stage d) the term in the number of groups with a member: a term with
  // no label whose value the group function gives from (J, K), K the number
  // of labelled groups; -1 for none
  int64_t count_term = -1;

  void make_copy(const PlateLikelihoodEstimator &another);
};

}

#endif
