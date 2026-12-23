#ifndef MULTIFIDELITYLIKELIHOODESTIMATOR_H
#define MULTIFIDELITYLIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "likelihood_estimator.h"

namespace ilike
{
class MultifidelityLikelihoodEstimatorOutput;

// (DA4, dev/algorithms/abc.md MF; Prescott & Baker, arXiv:1811.09550) an
// unbiased, possibly signed, estimate of the high-fidelity factor's
// likelihood from a cheap low-fidelity one:
//   w~ = scale * (the low factor's value),
//   with probability eta(w~) the high factor's value w is drawn too,
//   w_mf = w~ + 1{U < eta}/eta (w - w~),
// with eta = eta1 where w~ > 0 and eta2 where w~ = 0 (the paper's early
// accept / early reject). E[w_mf | theta] = E[w | theta] for any eta in
// (0, 1]. eta1 = 1 is early rejection only (never negative); otherwise the
// estimate may be negative (signed: may_be_negative). The low and high
// estimates are drawn independently (their own seeds).
class MultifidelityLikelihoodEstimator : public LikelihoodEstimator
{
public:
  MultifidelityLikelihoodEstimator();
  MultifidelityLikelihoodEstimator(RandomNumberGenerator* rng_in,
                                   size_t* seed_in,
                                   Data* data_in,
                                   LikelihoodEstimator* low_in,
                                   LikelihoodEstimator* high_in,
                                   double eta1_in,
                                   double eta2_in,
                                   double scale_in);
  virtual ~MultifidelityLikelihoodEstimator();
  MultifidelityLikelihoodEstimator(const MultifidelityLikelihoodEstimator &another);
  void operator=(const MultifidelityLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;
  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);
  bool may_be_negative() const { return this->optimal || (this->eta1 < 1.0); }
  bool is_estimate() const { return true; }
  bool gives_gradient() const { return false; } // (C2990)
  // (common_seeds = true) the high level's run starts from the low one's seed
  void set_common_seeds(bool common) { this->common_seeds = common; }
  void redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in);
  double get_eta1() const { return this->eta1; }
  double get_eta2() const { return this->eta2; }
  // (DA4, abc.md Q-ABC5) continuation = optimal(pilot = M, cost = [c_low,
  // c_high], floor = [f1, f2], adapt = FALSE): the first M evaluations at
  // eta = (1, 1), then the paper's optimum (Prescott & Baker, Lemmas 3.2,
  // 3.3) from the rates seen, each weighted by 1/eta, fixed after that (the
  // paper's burn-in, exact after it); adapt = TRUE updates it after every
  // evaluation (their Algorithm 3: not guaranteed consistent; warned)
  void set_optimal(size_t pilot_in, double cost_low_in, double cost_high_in, double floor1_in, double floor2_in, bool adapt_in,
                   bool adapt_steps_in = false);
  // (adapt = steps) in SMC: the optimum from every evaluation so far, again
  // before each step's moves (fixed within a step: exact, as smc_adapt)
  bool adapts_between_steps() const { return this->optimal && this->adapt_steps; }
  void update_between_steps();
  // the eta in use now, and an evaluation's outcome
  void current_etas(double &eta1_now, double &eta2_now) const;
  void record(bool low_positive, bool continued, bool high_positive, double eta_used);
  // the optimum of phi(eta1, eta2) = (tp - fp + fp/eta1 + fn/eta2)(c~ + eta1 cp + eta2 cn) over the
  // interior and boundary solutions, each kept within [floor, 1]
  static void optimal_etas(double tp, double fp, double fn, double c_low, double c_positive, double c_negative,
                           double floor1, double floor2, double &eta1_out, double &eta2_out);
protected:
  friend MultifidelityLikelihoodEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const MultifidelityLikelihoodEstimator &another);
  std::unique_ptr<LikelihoodEstimator> low;
  std::unique_ptr<LikelihoodEstimator> high;
  double eta1 = 1.0;
  double eta2 = 1.0;
  double scale = 1.0;
  // (optimal) its settings, and the rates seen so far (shared by copies)
  struct Rates
  {
    size_t n = 0;
    double tp = 0.0, fp = 0.0, fn = 0.0;
    bool chosen = false;
    bool warned = false;
    double eta1 = 1.0, eta2 = 1.0;
  };
  bool optimal = false;
  size_t pilot = 0;
  double cost_low = 1.0, cost_high = 1.0, floor1 = 0.01, floor2 = 0.01;
  bool adapt = false;
  bool adapt_steps = false;
  bool common_seeds = false;
  std::shared_ptr<Rates> rates;
};
}

#endif
