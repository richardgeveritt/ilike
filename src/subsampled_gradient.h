#ifndef SUBSAMPLEDGRADIENT_H
#define SUBSAMPLEDGRADIENT_H

#include <RcppArmadillo.h>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "parameters.h"
#include "distributions.h"
#include "factor_variables.h"
#include "transform.h"

namespace ilike
{

class Index;

// (C533, C535; dev/algorithms/mcmc-kernels.md Q4 T2-T3, pdmp.md W1-9) the
// control variates of minibatch gradients (Baker, Fearnhead, Fox & Nemeth
// 2019; Bierkens, Fearnhead & Roberts 2019): the centre (all the parameters)
// and, per variable, each subsampling factor's full gradient there
struct ControlVariate
{
  Parameters centre;
  std::map<std::string, std::map<size_t, arma::mat>> full;
  // (C536, pdmp.md W1-10) what a centred user bound receives: the centre's
  // parameters and, as ilike_gradient:v, the full gradient of log pi there
  Parameters for_bounds;
};

// The gradient a kernel uses at a point, shared by the Langevin kernels and
// the PDMP moves: with subsample = 0 not used (the kernel's own exact
// gradient); else each likelihood plate's from a fresh minibatch of
// `subsample` terms, centred at the control variate's centre once there is one
// (the other factors exact)
struct SubsampledGradient
{
  size_t subsample = 0;
  std::shared_ptr<const ControlVariate> control_variate;

  bool active() const { return this->subsample > 0; }

  arma::colvec at(RandomNumberGenerator &rng, const FactorVariables* factor_variables, const Index* index,
                  const std::string &variable, const Parameters &x) const
  {
    if (factor_variables == NULL)
      Rcpp::stop("subsample = m needs the model's factors.");
    if (this->control_variate != NULL)
    {
      auto found = this->control_variate->full.find(variable);
      if (found != this->control_variate->full.end())
        return arma::vectorise(factor_variables->direct_get_control_variate_gradient_of_log(index, variable, this->subsample, rng, x,
                                                                                            this->control_variate->centre, found->second));
    }
    return arma::vectorise(factor_variables->direct_get_subsampled_gradient_of_log(index, variable, this->subsample, rng, x));
  }
  // (TE, C546) on a transformed scale: the estimate on the model's scale (at
  // model, the point transformed is the image of), then to the transformed
  // scale with gradient_to_transformed, D g + grad log|dx/dz|: a linear map
  // plus an exact term, so the estimate stays unbiased. The built-in
  // transforms only (a transform written by the user has no such map)
  arma::colvec at_transformed(RandomNumberGenerator &rng, const FactorVariables* factor_variables, const Index* index,
                              const std::string &variable, const Transform* transform, const Parameters &model,
                              const Parameters &transformed, const std::string &label) const
  {
    arma::mat estimate = this->at(rng, factor_variables, index, variable, model);
    if (!transform->gradient_to_transformed(variable, transformed, estimate))
      Rcpp::stop(label + ": subsample = m with a transform written by the user is not available (the built-in transforms are).");
    return arma::vectorise(estimate);
  }
};

// (C535) what the control_variate adaptor needs of a kernel that subsamples
// (Langevin's, the PDMP moves'): its variables, the index of its factors, the
// minibatch size, and where to put the control variate
class SubsamplingKernel
{
public:
  virtual ~SubsamplingKernel() {}
  virtual std::vector<std::string> moved_variables() const=0;
  virtual const Index* gradient_index() const=0;
  virtual size_t get_subsample() const=0;
  virtual void set_control_variate(std::shared_ptr<const ControlVariate> control_variate_in)=0;
};

}

#endif
