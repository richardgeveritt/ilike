#ifndef ZEROTHORDER_H
#define ZEROTHORDER_H

#include "factor_needs.h"
#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <functional>
#include "stochastic_approximation.h"
#include "parameters.h"

namespace ilike
{

class Particle;
class Index;
class Transform;

// (Z2, Z3, dev/algorithms/optimisation.md) the pieces of zeroth-order
// gradients shared by the kernels that use them (langevin's family and the
// optimisers, barker, hmc), beside the estimator itself
// (perturbation_gradient, stochastic_approximation.h).

// (Z2) the factors of index split into those without an exact gradient of
// variable (estimated) and those with one (exact); both left NULL when none
// has one (all differenced). Refused when every factor has one. transform:
// the kernel's (variable named on its scale), or NULL.
void split_zeroth_order_factors(const Particle &particle, const Index* index, const Transform* transform,
                                const std::string &variable, std::unique_ptr<Index> &estimated, std::unique_ptr<Index> &exact);

// (Z1, Z2) the zeroth-order estimate of the gradient of the log of the
// factors of index at z, for any kernel: objective(point, factors) the log
// of those factors at a point; exact(factors) the exact gradient of those
// factors at z. With perturbation.estimated_only, only the factors without an
// exact gradient are differenced and the exact gradient of the others is
// added (to each direction's estimate as well: it adds no variance).
// Common random numbers per perturbation.common.
// (TE) objective and exact are of the factors alone, on the transform's scale
// z (no log|dx/dz|). jacobian_at (a sampler's, with a transform): the point
// z on the transformed scale, where the exact gradient of log|dx/dz| is added
// (a sampler's target on z has it; an optimiser's objective does not).
arma::colvec zeroth_order_gradient(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation,
                                   const Particle &particle, const Index* index, const Transform* transform,
                                   const std::string &variable, const arma::colvec &z, double c,
                                   const std::function<double(const arma::colvec&, const Index*)> &objective,
                                   const std::function<arma::colvec(const Index*)> &exact,
                                   arma::mat* per_direction = NULL, PerturbationPoints* points = NULL, const arma::mat* given = NULL,
                                   const Parameters* jacobian_at = NULL);

// (TE) the gradient of log|dx/dz| with respect to variable on the
// transform's scale, at point (on that scale): the image of a zero gradient
// under gradient_to_transformed. The built-in transforms only (kernel names
// the move in the refusal); particle gives the model-scale sizes.
arma::colvec transform_jacobian_gradient(const Particle &particle, const Transform* transform, const std::string &variable,
                                         const Parameters &point, const std::string &kernel);

// (Z2, TE) the exact gradient of the log of the factors of index at the
// particle, with respect to variable on the transform's scale (NULL: the
// model's), without the gradient of log|dx/dz|; transformed: the particle's
// parameters on that scale
arma::colvec exact_gradient_on_scale(const Particle &particle, const Index* index, const Transform* transform,
                                     const std::string &variable, const Parameters &transformed);

// (Z3) under an accept step the factors must be exact (a deterministic
// gradient-like field for fixed directions): refuses an estimated value
// (C2990) what a gradient kernel needs of the factors in `index`: their
// gradients, or, for a zeroth-order gradient under an accept step
// (exact_values), values that are not random
void gradient_kernel_needs(std::vector<FactorNeed> &needs, const Index* index, const std::string &who, bool zeroth_order, bool exact_values);

// (Z3) the directions of one iteration of an accept/reject move: drawn when
// the move proposes, used again for the gradient at the proposed point (the
// reverse proposal's density, or every leapfrog step). Kept per thread (the
// moves of parallel SMC share their kernels) and per kernel and variable.
// point and gradient: the estimate where the directions were drawn.
struct ZerothOrderDirections
{
  arma::mat directions;
  arma::colvec point;
  arma::colvec gradient;
};
ZerothOrderDirections& zeroth_order_directions(const void* kernel, const std::string &variable);
// whether directions were drawn on this thread for the kernel and variable
bool has_zeroth_order_directions(const void* kernel, const std::string &variable);

}

#endif
