#ifndef GAUSSIANSMCADAPTOR_H
#define GAUSSIANSMCADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <string>
#include <memory>

#include "smc_adaptor.h"
#include "gaussian_proposal_info.h"
#include "principal_components_info.h"

namespace ilike
{

// Adaptation of a Gaussian proposal from the SMC particles (dev/plan.md 3.2,
// B2): before each move, the proposal's covariance is set to the weighted
// sample covariance of the particles (for a principal-components proposal,
// its directions and variances to that covariance's eigenvectors and
// eigenvalues); for a mirror proposal its centre to their weighted mean; and,
// if a constant c is given, the scale to c^2/d (d the variable's dimension;
// c^2 for proposals that move one component or direction at a time). The
// weights are those of the particles for the current target, before
// resampling. If the covariance is not positive definite (e.g. too few
// distinct particles), the proposal keeps its previous covariance.
class GaussianSMCAdaptor : public SMCAdaptor
{

public:

  GaussianSMCAdaptor();

  // constant_in < 0: the scale is not changed. step_scale_in > 0 (hmc and
  // nuts only, C497): the step is set to step_scale d^(-1/4) instead, the
  // optimal scaling of HMC's step with the dimension (Beskos et al. 2013)
  GaussianSMCAdaptor(const std::string &variable_in,
                     double constant_in,
                     double step_scale_in = -1.0);

  virtual ~GaussianSMCAdaptor();

  GaussianSMCAdaptor(const GaussianSMCAdaptor &another);
  void operator=(const GaussianSMCAdaptor &another);
  SMCAdaptor* duplicate() const;

  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);

  // (a covariance that cannot be estimated is left as it was, so without
  // this one run's could be the last of the run before)
  bool starts_afresh() const { return true; }
  void start_run();

protected:

  void make_copy(const GaussianSMCAdaptor &another);

  // the weighted moments of the points (one row per point) into the kernel
  // points: all the parameters, the moved variable's d columns first
  void adapt_from(const arma::mat &points,
                  const arma::colvec &normalised_weights,
                  size_t d);

  std::string variable;
  double constant;
  double step_scale = -1.0;

  // the kernel's settings before the first run (NULL until start_run)
  struct StartingSettings
  {
    GaussianProposalInfo info;
    PrincipalComponentsInfo components;
    arma::colvec component_scales;
  };
  std::unique_ptr<StartingSettings> starting_settings;

};

}

#endif
