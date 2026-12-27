#ifndef CONTROLVARIATEADAPTOR_H
#define CONTROLVARIATEADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <map>
#include <string>
#include "mcmc_adaptor.h"
#include "parameters.h"

namespace ilike
{

class SubsamplingKernel;
class Particle;

// (C533, dev/algorithms/mcmc-kernels.md Q4 T3) adapt = control_variate(until = iterations(n))
// on unadjusted(langevin(…, subsample = m)) or unadjusted(adaptive_langevin(…, subsample = m)):
// the centre of the control variates (Baker, Fearnhead, Fox & Nemeth 2019),
// learnt from the chain's warm-up. Over the second half of the n iterations it
// averages the moved variables; at the last, the centre is that mean with the
// other parameters as they are then, and each subsampling factor's full
// gradient is computed there, once. The kernel (each chain's copy) then uses
// the centred estimate: full(centre) + (n_terms/m) sum over a minibatch of
// [grad_i(x) - grad_i(centre)]. Before, the plain minibatch estimate. The
// centre stays fixed after the warm-up (the paper's; CV-Q2).
class ControlVariateAdaptor : public MCMCAdaptor
{
public:
  ControlVariateAdaptor();
  virtual ~ControlVariateAdaptor();
  ControlVariateAdaptor(const ControlVariateAdaptor &another);
  MCMCAdaptor* duplicate() const;
  void adapt(const AdaptationStep &step);
  void append_state(std::vector<std::string> *names, std::vector<double> *values, bool final, const std::string &prefix) const {}
  bool needs_acceptance() const { return false; }
  std::string state_label() const { return "control_variate"; }
  // (V, dev/algorithms/optimisation.md) centre = start: the centre is the
  // chain's starting point (set at the first step from the state before it),
  // for a chain started where an optimiser ended (maximise()'s average)
  void set_centre_at_start(bool at_start_in) { this->at_start = at_start_in; }
  // (centre = start: the first iteration is made before there is a centre)
  bool warming_up() const { return this->at_start ? this->first_iteration : MCMCAdaptor::warming_up(); }
protected:
  // the centre (copied) and each subsampling factor's full gradient there
  void set_centre(SubsamplingKernel* kernel, const Particle &particle, const Parameters &centre, size_t m);
  bool at_start = false;
  bool centred = false;
  bool first_iteration = true;
  size_t seen = 0;
  size_t counted = 0;
  std::map<std::string, arma::colvec> sums;
};

}

#endif
