#ifndef ELLIPTICALPOINTPROPOSALKERNEL_H
#define ELLIPTICALPOINTPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "slice_point_proposal_kernel.h"

namespace ilike
{

// The settings of an elliptical slice sampling move, move m = elliptical(f,
// mean = m, cov = S) (dev/algorithms/mcmc-kernels.md P1, C507; Murray, Adams
// & MacKay 2010), and the means of building its candidate points: the point
// at angle a on the ellipse through the current f, f(a) = m + (f - m) cos a +
// nu sin a, with nu ~ N(0, S) drawn once per update (draw_ellipse). SliceMCMC
// runs the update: a slice of L(f) = pi(f) / N(f; m, S), pi the move's target
// (its factors), shrinking a bracket of angles towards 0. Since N(f; m, S)
// L(f) = pi(f), the update leaves pi invariant whatever the reference
// Gaussian; it moves well when the Gaussian is f's prior (or close to it).
class EllipticalPointProposalKernel : public SlicePointProposalKernel
{

public:

  EllipticalPointProposalKernel();
  virtual ~EllipticalPointProposalKernel();

  EllipticalPointProposalKernel(const std::string &variable_in, const arma::colvec &mean_in, const arma::mat &covariance_in);

  EllipticalPointProposalKernel(const EllipticalPointProposalKernel &another);
  void operator=(const EllipticalPointProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  // a new ellipse through the current point f: nu ~ N(0, S)
  void draw_ellipse(RandomNumberGenerator &rng, const arma::colvec &f) const;
  // the candidate's angle (read by simulate)
  // (the ellipse and the angle are each thread's own: SMC moves its particles'
  // chains in several threads with one kernel)
  void set_angle(double angle_in) const;
  // log N(f; m, S) up to a constant
  double log_reference(const arma::colvec &f) const;

protected:

  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;

  void make_copy(const EllipticalPointProposalKernel &another);

  arma::colvec mean;
  arma::mat chol_lower; // L, S = L L'

};
}

#endif
