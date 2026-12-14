#ifndef SPSAADAPTOR_H
#define SPSAADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include "mcmc_adaptor.h"
#include "stochastic_approximation.h"

namespace ilike
{

// (SA (c), dev/algorithms/optimisation.md) adapt = spsa(settings = [step,
// steps], c, rate, decay, repeats): tunes a proposal's settings tau, on the
// log scale, to maximise the expected squared jump per unit of cost,
//   log J, J = alpha |y - x|^2_D / cost
// (Rao-Blackwellised over the accept step; D the inverse of the chain's
// running variances of the moved variable; cost the leapfrog steps for hmc,
// 1 otherwise), by simultaneous perturbation (Spall 1992) with the chain's
// own iterations as the measurements: repeats iterations at log tau + c_k
// Delta, then repeats at log tau - c_k Delta (the same Delta), then
//   log tau <- log tau + a_k [log J+ - log J-]/(2 c_k) Delta
// (J+- the blocks' mean jumps; the step is dimensionless, d log J / d log
// tau, and each element's change is capped at 0.5). measurements = 1: one
// block at log tau + c_k Delta, and [log J+ - Lbar]/c_k Delta (Spall 1997;
// Lbar the running mean of log J over the blocks, a control variate, E[Delta] = 0).
// a_k = rate (k + 1 + offset)^-decay, c_k = c (k + 1)^-c_decay (the shared
// Gain and SimultaneousPerturbation). No evaluations beyond the moves; O(d)
// memory. The kernel reads the values through ProposalKernel::own_tuning
// (the route of the SMC esjd adaptor's per-particle values, C211): for
// norm_rw, mvnorm_rw and langevin the step's multiplier (scale); for hmc the
// step size and the number of leapfrog steps (step, steps); for nuts the
// step size. The Delta are drawn from the adaptor's own generator (each
// chain's copy starts from the same seed: Delta is independent of the
// chain's state, so this does not bias the adaptation).
class SPSAAdaptor : public MCMCAdaptor
{
public:
  SPSAAdaptor();
  SPSAAdaptor(const std::string &variable_in, const std::vector<std::string> &settings_in,
              double c_in, double c_decay_in, double rate_in, double decay_in, double offset_in,
              size_t repeats_in, size_t measurements_in);
  virtual ~SPSAAdaptor();
  SPSAAdaptor(const SPSAAdaptor &another);
  void operator=(const SPSAAdaptor &another);
  MCMCAdaptor* duplicate() const;

  void set_proposal(ProposalKernel* proposal_in);
  void prepare_for_move();
  void adapt(const AdaptationStep &step);
  void append_state(std::vector<std::string> *names,
                    std::vector<double> *values,
                    bool final,
                    const std::string &prefix) const;
  bool watched(const std::string &name, std::vector<double> &values) const;
  std::vector<std::string> watchable() const;
  std::string state_label() const { return "spsa"; }
  void on_stop();

protected:
  void make_copy(const SPSAAdaptor &another);
  // the kernel's values at log tau + sign c_k Delta (sign 0: at log tau)
  void write_values(double sign);

  std::string variable;
  std::vector<std::string> settings;
  SimultaneousPerturbation perturbation;
  Gain gain;
  size_t repeats = 10;
  bool hamiltonian = false;
  std::vector<size_t> slots;  // the kernel's tuning slot of each setting
  std::vector<double> values; // what the kernel reads (all its slots)
  arma::colvec theta;         // log tau
  arma::colvec delta;
  int phase = 0;              // 0: at +c Delta; 1: at -c Delta
  size_t in_phase = 0;
  double sum_plus = 0.0, sum_minus = 0.0;
  size_t k = 0;               // pairs (or blocks) completed
  double mean_jump = 0.0; // (measurements = 1) the running mean of log J over the blocks
  size_t jumps = 0;
  arma::colvec mean_x, sum_squares_x; // the chain's running variances (Welford)
  size_t n_x = 0;
  RandomNumberGenerator generator;
  bool started = false;
};

}

#endif
