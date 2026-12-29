#ifndef MULTIPLETRYSTEP_H
#define MULTIPLETRYSTEP_H

#include "linear_algebra.h"
#include "hooks.h"

#include "ratio_step.h"

namespace ilike
{

class ProposalKernel;

// move m = multiple_try(q, tries = n) (dev/algorithms/mcmc-kernels.md E1, C516;
// Liu, Liang & Wong 2000, multiple-try Metropolis), a state step of the
// ratio-estimating move (RatioEstimatingMCMC, C311). With q symmetric and the
// weights w(x, y) = pi(y) (Liu et al.'s lambda(x, y) = 1 / q(x, y), symmetric
// because q is):
//   y_1, ..., y_n ~ q(x, .) (y_1 the move's own draw); y = y_J with P(J = j)
//   proportional to pi(y_j); x*_1, ..., x*_(n-1) ~ q(y, .), x*_n = x;
//   accept y with probability min(1, sum_j pi(y_j) / sum_j pi(x*_j)).
// In the involution view (2012.14881, its section 5.1) the auxiliary
// variables are the other tries and the reference points, and the involution
// swaps them; the ratio is exact, so the move leaves pi invariant. pi is the
// move's target (its factors), as for every move.
class MultipleTryStep : public RatioStep
{
public:

  explicit MultipleTryStep(size_t tries_in) : tries(tries_in) {}
  // (C542, mcmc-kernels.md L2) q not symmetric: the importance weights
  // w(x, y) = pi(y) / q(x, y) (Liu et al.'s w = pi(y) q(y, x) lambda(x, y) with
  // the symmetric lambda = 1 / (q(x, y) q(y, x))), the reverse tries' w(y, x*) =
  // pi(x*) / q(y, x*); the ratio sum_j w(x, y_j) / sum_j w(y, x*_j) is then the
  // whole acceptance ratio, under a Metropolis-Hastings move. (lambda = 1, the
  // design's first choice, favours short jumps: on the test model it was exact
  // but its expected squared jump 0.50 against MALA's 0.79; these weights give 1.01)
  MultipleTryStep(size_t tries_in, bool asymmetric_in) : tries(tries_in), asymmetric(asymmetric_in) {}
  bool includes_proposal_density() const override { return this->asymmetric; }
  // (C545, mcmc-kernels.md F2) parallel = true: each try and each reference
  // point on its own random-number stream (seeded from the chain's), drawn and
  // evaluated in parallel; the same chain whatever the number of threads
  void set_parallel(bool parallel_in, size_t threads_in) { this->parallel = parallel_in; this->threads = std::max<size_t>(threads_in, 1); }
  // (C519, E2) the locally adaptive form: tries drawn until
  // sum pi(tries) / pi(start) >= threshold (at least 2, at most max_tries);
  // see draw_adaptive
  MultipleTryStep(double threshold_in, size_t max_tries_in) : tries(max_tries_in), threshold(threshold_in), adaptive(true) {}
  virtual ~MultipleTryStep() {}
  RatioStep* duplicate() const override { return new MultipleTryStep(*this); }

  bool changes_state() const override { return true; }
  double draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const override
  {
    ilike::stop("multiple_try: the step makes the new state (draw_state).");
  }
  double draw_state(RandomNumberGenerator &rng,
                    const Index* index,
                    const Particle &current,
                    Particle &proposed) const override;
  // the move's proposal q (not owned; set by the move, and again on its copies)
  void use_proposal(const ProposalKernel* proposal_in) override { this->proposal = proposal_in; }
  // (C5290) parallel = true: factors that several threads may evaluate at once
  void factor_needs(std::vector<FactorNeed> &needs) const override;

protected:

  // (C519; dev/algorithms/mcmc-kernels.md E2, 2012.14881 section 5.2 with its
  // ratio derived in full) the stopping-time form
  double draw_adaptive(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const;
  // where the rule stops a sequence of log targets started at log_pi_start
  // (1-based; 0 if it does not stop within them)
  size_t stop_index(const std::vector<double> &log_targets, double log_pi_start) const;

  size_t tries;
  double threshold = 0.0;
  bool adaptive = false;
  bool asymmetric = false; // (C542)
  bool parallel = false;   // (C545)
  size_t threads = 1;
  const ProposalKernel* proposal = NULL;
};

}

#endif
