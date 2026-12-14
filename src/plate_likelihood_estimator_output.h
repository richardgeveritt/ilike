#ifndef PLATELIKELIHOODESTIMATOROUTPUT_H
#define PLATELIKELIHOODESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <cstdint>
#include <memory>
#include <vector>
#include "exact_likelihood_estimator_output.h"

namespace ilike
{

class PlateLikelihoodEstimator;

// (dev/efficiency.md, step 1b) an array of items, each of `width` elements,
// held in chunks of 256 items that copies share: copying the array copies
// one pointer per chunk, and writing to an item clones its chunk first when
// another copy holds it. A grouped plate's per-item state is held so, since
// a sampler copying particles (split–merge's conditional SMC, resampling)
// would otherwise copy it whole at each step while changing one item.
// Chunks are shared read-only between threads (a write clones a shared one;
// reference counts are atomic).
template<class T>
class SharedItems
{
public:
  // n items of width elements each, all set to value (unshared chunks of the
  // right size are reused)
  void assign(size_t n, size_t width_in, const T &value)
  {
    const size_t number = (n + MASK) >> SHIFT;
    if ((width_in != this->width) || (number != this->chunks.size()))
      this->chunks.assign(number, std::shared_ptr<std::vector<T>>());
    this->width = width_in;
    this->items = n;
    for (auto &chunk : this->chunks)
    {
      if (chunk && (chunk.use_count() == 1))
        std::fill(chunk->begin(), chunk->end(), value);
      else
        chunk = std::make_shared<std::vector<T>>((MASK + 1)*this->width, value);
    }
  }
  size_t size() const { return this->items; }
  // item i's elements, to read
  const T* get(size_t i) const { return this->chunks[i >> SHIFT]->data() + (i & MASK)*this->width; }
  // item i's elements, to write (its chunk this copy's alone)
  T* set(size_t i)
  {
    std::shared_ptr<std::vector<T>> &chunk = this->chunks[i >> SHIFT];
    if (chunk.use_count() > 1)
      chunk = std::make_shared<std::vector<T>>(*chunk);
    return chunk->data() + (i & MASK)*this->width;
  }
private:
  static const size_t SHIFT = 8, MASK = 255;
  std::vector<std::shared_ptr<std::vector<T>>> chunks;
  size_t items = 0, width = 1;
};

// The output of a plate factor (dev/plan.md 3.6 Layer 1, I4b): the value of
// each term at this particle's parameters. When a move makes the output of a
// proposed particle, carry_over_from copies the current particle's terms and
// marks the terms that read an element whose value differs between the two
// parameter sets; the next evaluation recomputes only those. Every other way
// of reaching a state (reinitialise, restoring from a summary or a compact
// record) leaves no valid terms, so the next evaluation recomputes them all.
// The factor's value is always the sum of all the terms in order, so a
// partial evaluation gives exactly the value of a full one.
class PlateLikelihoodEstimatorOutput : public ExactLikelihoodEstimatorOutput
{
public:

  PlateLikelihoodEstimatorOutput();
  PlateLikelihoodEstimatorOutput(PlateLikelihoodEstimator* estimator_in);
  virtual ~PlateLikelihoodEstimatorOutput();

  PlateLikelihoodEstimatorOutput(const PlateLikelihoodEstimatorOutput &another);
  void operator=(const PlateLikelihoodEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;

  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  // (dev/plan.md 3.21 (c5)) an ABC kernel factor that changes along the
  // sequence: its two summary numbers, kept when the smcfixed part is evaluated
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values, const Parameters &parameters) const;
  void restore_from_summary(const double *values, const Parameters &parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);

  // (C503) the generated second derivatives
  arma::mat get_second_gradient_of_log(const std::string &variable1,
                                       const std::string &variable2,
                                       const Parameters &x);
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  // (C532) (n/m) times the gradient of m terms drawn uniformly without replacement
  arma::mat get_subsampled_gradient_of_log(const std::string &variable,
                                           const Parameters &x,
                                           size_t m,
                                           RandomNumberGenerator &rng);
  // (C533) with a control variate at centre
  bool subsamples(size_t m) const;
  // (C541, pdmp.md W1-11 (c)) local BPS's factors: for each term, the
  // elements of variable it reads (positions in the variable, column-major,
  // n_rows its rows; every element for a term reading it whole); false if the
  // plate has no gradient of chosen terms (or is grouped or tempered)
  bool local_terms(const std::string &variable, arma::uword n_rows, arma::uword n_elements,
                   std::vector<std::vector<arma::uword>> &elements);
  // term t's gradient with respect to variable at x
  arma::mat term_gradient(const std::string &variable, const Parameters &x, size_t t) const;
  arma::mat get_control_variate_gradient_of_log(const std::string &variable,
                                                const Parameters &x,
                                                size_t m,
                                                RandomNumberGenerator &rng,
                                                const Parameters &centre,
                                                const arma::mat &full_at_centre);
  std::vector<arma::mat> get_gradients_of_log(const std::vector<std::string> &variables,
                                              const Parameters &x);
  // (C222) the value by one pass over the terms with the gradients: the
  // terms themselves are not kept, so the output is left with no valid terms
  // (the next evaluation, or a scan's prepare_in_place, recomputes them)
  bool evaluate_with_gradients(const Parameters &parameters,
                               const std::vector<std::string> &variables,
                               double &value,
                               std::vector<arma::mat> &gradients);

  bool carries_over() const { return true; }
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);

  // In-place moves on one element (I4c-2): after parameters[variable](row,
  // column) was changed in place, recompute the terms reading that element,
  // keeping their old values; false if this output has no valid terms (the
  // caller then evaluates a new output instead). undo_in_place restores the
  // terms and the value; commit_in_place keeps the change.
  bool change_in_place(const Parameters &parameters,
                       const std::string &variable,
                       size_t row,
                       size_t column);
  void undo_in_place();
  void commit_in_place();
  void prepare_in_place(const Parameters &parameters);

protected:
  double kernel_values[2] = {0.0, 0.0};

  bool reinitialise(const Parameters &parameters);
  bool assign_from(const LikelihoodEstimatorOutput &another);
  bool repoint_estimator(LikelihoodEstimator* estimator_in);

  double plate_evaluate(const Parameters &parameters);

  // data tempering (dev/plan.md 3.20, S2): only the terms the target
  // includes are evaluated; the first `active` terms are valid (the others are
  // not, and are never read). The value is the sum of the first k terms plus
  // r times term k + 1.
  size_t active = 0;
  double tempered_evaluate(const Parameters &parameters);
  double tempered_value(const Parameters &parameters) const;
  // (C537, smc.md DT-G) the gradients of the tempered log-likelihood
  std::vector<arma::mat> tempered_gradients(const std::vector<std::string> &variables, const Parameters &x) const;
  double prefix_sum(size_t k) const;

  // Stored in ModelAndAlgorithm.
  PlateLikelihoodEstimator* plate;

  // The terms' values as the leaves of a summation tree: leaves - 1 inner
  // nodes, then the leaves (term t at tree[leaves + t], zeros after the last
  // term); node i is the sum of nodes 2i and 2i + 1, and node 1 is the
  // factor's value. Updating k terms costs O(k log n), and a full evaluation
  // builds the same tree, so both give exactly the same value. The terms
  // are those at this output's parameters (except those listed in pending,
  // when partial), for the plate's structure_version.
  std::vector<double> tree;
  size_t leaves;
  void size_tree(size_t n);
  void build_tree();
  void update_tree(uint32_t t);
  double tree_sum() const;
  void set_value(double value);
  // in-place changes not yet committed: (term, old value), and the old value
  std::vector<std::pair<uint32_t, double>> undo;
  double undo_log_likelihood;
  double undo_smcfixed_part;
  bool undo_pending;
  bool terms_valid;
  size_t terms_version;
  bool partial;
  std::vector<uint32_t> pending;
  std::vector<char> marked;

  // (C391) a grouped plate: each item's term (its group; -1 outside every
  // group) and statistics, and the number of items outside (the value is
  // then -Inf). (step 1b: shared between copies, SharedItems)
  SharedItems<int64_t> item_term;
  SharedItems<double> item_statistics;
  // (step 1b, B1) each term's number of members and the sums of their
  // statistics, kept as items move: an item leaving subtracts its statistics,
  // one joining adds them (a group emptied has sums exactly 0, a group with
  // one member exactly its statistics). A full evaluation sums them in item
  // order; in place they agree with it to rounding, and resum() makes them
  // exact again once the changes committed since the last summation exceed
  // the number of items (amortised O(1) per change, the rounding bounded).
  // resum() needs no parameters: it leaves the groups' values, each computed
  // from sums with at most that many changes' rounding, until they change.
  std::vector<uint32_t> group_count;
  std::vector<double> group_sums;
  size_t changes_since_sum = 0;
  void resum();
  void resum_if_due();
  size_t outside = 0;
  // (T1 stage d) the number of groups with a member, J, kept as items move
  size_t occupied = 0;
  std::vector<uint32_t> pending_items;
  std::vector<char> item_marked;
  // (C413) scratch for change_in_place and grouped_apply, reused so that a
  // gibbs try allocates nothing (not copied: contents meaningless between calls)
  std::vector<uint32_t> scratch_items, scratch_terms, scratch_dirty;
  std::vector<double> scratch_statistics, scratch_old;
  // in-place changes not yet committed: (item, its old term), its old
  // statistics; (B1) each group changed, its old count and sums; the old
  // counts of items outside, of groups occupied, of changes
  std::vector<std::pair<uint32_t, int64_t>> undo_items;
  std::vector<double> undo_item_statistics;
  std::vector<std::pair<uint32_t, uint32_t>> undo_groups;
  std::vector<double> undo_group_sums;
  size_t undo_outside = 0, undo_occupied = 0, undo_changes = 0;
  void clear_grouped_undo();
  // (T1 stage b) points entering: an absent item's term is ABSENT; each
  // item's presence, and the count the output was evaluated at
  static const int64_t ABSENT = -2;
  SharedItems<char> item_present;
  size_t entered_count = 0;
  // the items of the points entering or leaving since the output's count,
  // their presence set (none if the count is the same)
  std::vector<uint32_t> entering_changes(const Parameters &parameters);
  // (prepare_in_place) the count brought to the parameters' own
  void entering_update(const Parameters &parameters);
  double labellings_term() const;
  double grouped_evaluate(const Parameters &parameters);
  double grouped_full(const Parameters &parameters);
  void grouped_apply(const Parameters &parameters, const std::vector<uint32_t> &changed_items,
                     const std::vector<uint32_t> &changed_terms, bool record);
  void grouped_undo();
  void grouped_check(const Parameters &parameters);
  double group_value(const Parameters &parameters, uint32_t t);
  double grouped_value() const;
  // item i from term from to term to, its statistics old before and
  // statistics after (record: the groups' old state kept for undo, once each)
  void move_item(uint32_t i, int64_t from, int64_t to, const double* old_statistics,
                 const double* statistics, bool record);

  void make_copy(const PlateLikelihoodEstimatorOutput &another);
};

}

#endif
