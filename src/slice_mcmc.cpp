#include "slice_mcmc.h"
#include "hooks.h"
#include "slice_point_proposal_kernel.h"
#include "elliptical_point_proposal_kernel.h"
#include "distributions.h"
#include "index.h"
#include "factor_variables.h"
#include "factors.h"
#include "transform.h"

namespace ilike
{

SliceMCMC::SliceMCMC()
:MetropolisHastingsMCMC()
{
}

SliceMCMC::SliceMCMC(size_t number_of_iterations_in, SlicePointProposalKernel* proposal_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in)
{
}

SliceMCMC::SliceMCMC(MCMCTermination* termination_in, SlicePointProposalKernel* proposal_in)
:MetropolisHastingsMCMC(termination_in, proposal_in)
{
}

SliceMCMC::~SliceMCMC()
{
}

SliceMCMC::SliceMCMC(const SliceMCMC &another)
:MetropolisHastingsMCMC(another)
{
}

void SliceMCMC::operator=(const SliceMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
}

Kernel* SliceMCMC::duplicate() const
{
  return new SliceMCMC(*this);
}

MCMC* SliceMCMC::mcmc_duplicate() const
{
  return new SliceMCMC(*this);
}

MetropolisHastingsMCMC* SliceMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new SliceMCMC(*this);
}

// (the slice is a level of the exact target: an estimated one would not leave
// the target invariant. (C2990) Asked of the move's own factors: one that it
// does not read may be an estimate, which the move carries along unchanged)
void SliceMCMC::factor_needs(std::vector<FactorNeed> &needs) const
{
  MetropolisHastingsMCMC::factor_needs(needs);
  const SlicePointProposalKernel* point = static_cast<const SlicePointProposalKernel*>(this->proposal.get());
  FactorNeed need;
  need.kind = FactorNeed::Kind::exact_value;
  need.who = std::string((dynamic_cast<const EllipticalPointProposalKernel*>(point) != NULL) ? "elliptical(" : "slice(") +
             stacked_display_name(point->get_variable()) + ")";
  need.because = "slice sampling needs the exact target";
  need.advice = "Use a metropolis or metropolis_hastings move, or, if the move's variable is not read by that factor, "
                "name the factors it needs (factors = [...]).";
  needs.push_back(need);
}

Particle SliceMCMC::move(RandomNumberGenerator &rng,
                         const Particle &particle) const
{
  const SlicePointProposalKernel* point = static_cast<const SlicePointProposalKernel*>(this->proposal.get());
  const Index* new_outputs_index = this->get_new_outputs_index(this->index.get());
  const double lower = point->get_lower(), upper = point->get_upper(), width = point->get_width();
  const size_t max_steps = point->get_max_steps();
  const bool whole_interval = !(width > 0.0);

  double log_target = particle.get_cached_likelihoods(this->index.get());
  if (!(log_target > -arma::datum::inf))
    return particle; // (no slice: the current point has density 0; (C570) NaN counts as 0, where no point could be on the slice)
  Particle current = particle;
  // (C3760) with a transform the whole move is on the kernel's scale z: the
  // current value, the points of the interval, and the target, whose density
  // in z is pi(x) |dx/dz|
  const Transform* transform = point->get_transform();
  arma::colvec x = (transform == NULL) ? arma::colvec(arma::vectorise(arma::mat(current.parameters[point->get_variable()])))
                                       : current.get_transformed_parameters(point).get_colvec(point->get_variable());
  if (transform != NULL)
    log_target = log_target - transform->log_abs_jacobian_determinant(current.parameters);
  bool moved = false;

  // (C507) elliptical slice sampling (Murray, Adams & MacKay 2010, Fig. 2):
  // a slice of L(f) = pi(f) / N(f; m, S) on the ellipse f(a) = m + (f - m)
  // cos a + nu sin a, nu ~ N(0, S); the bracket of angles [a - 2 pi, a]
  // around 0 (the current point) shrinks towards 0 until a point is on the
  // slice. N L = pi, so the update leaves the move's target invariant.
  const EllipticalPointProposalKernel* ellipse = dynamic_cast<const EllipticalPointProposalKernel*>(point);
  if (ellipse != NULL)
  {
    ellipse->draw_ellipse(rng, x);
    const double log_y = log_target - ellipse->log_reference(x) + std::log(runif(rng));
    double a = 2.0*M_PI*runif(rng);
    double a_min = a - 2.0*M_PI, a_max = a;
    Particle candidate;
    // (the bracket shrinks towards 0, which is on the slice; the cap guards
    // against a target that is not exact)
    for (size_t s = 0; s < 1000; ++s)
    {
      ellipse->set_angle(a);
      candidate = point->move(rng, current, new_outputs_index);
      const double log_target_1 = candidate.evaluate_likelihoods(this->index.get());
      arma::colvec f1 = arma::vectorise(arma::mat(candidate.parameters[point->get_variable()]));
      if (log_target_1 - ellipse->log_reference(f1) > log_y)
      {
        current = std::move(candidate);
        moved = true;
        break;
      }
      if (a < 0.0)
        a_min = a;
      else
        a_max = a;
      a = a_min + (a_max - a_min)*runif(rng);
    }
    if (!moved)
      return particle;
    current.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(current);
    return current;
  }

  // the log target at x with element k set to v (-Inf outside [lower, upper]),
  // and the particle there
  auto evaluate = [&](arma::uword k, double v, Particle &candidate) -> double
  {
    if ((v < lower) || (v > upper))
      return -arma::datum::inf;
    point->set_point(k, v);
    candidate = point->move(rng, current, new_outputs_index);
    const double value = candidate.evaluate_likelihoods(this->index.get());
    if ((transform == NULL) || (value == -arma::datum::inf))
      return value;
    return value - transform->log_abs_jacobian_determinant(candidate.parameters);
  };

  Particle candidate;
  for (arma::uword k = 0; k < x.n_elem; ++k)
  {
    double log_y = log_target + std::log(runif(rng));
    double x0 = x[k];
    double L, R;
    if (whole_interval)
    {
      L = lower;
      R = upper;
    }
    else
    {
      // stepping out (Neal 2003, fig. 3), within [lower, upper]
      L = x0 - width*runif(rng);
      R = L + width;
      size_t J = size_t(std::floor(double(max_steps)*runif(rng)));
      size_t K = (max_steps - 1) - std::min(J, max_steps - 1);
      while ((J > 0) && (L > lower) && (evaluate(k, L, candidate) > log_y))
      {
        L = L - width;
        --J;
      }
      while ((K > 0) && (R < upper) && (evaluate(k, R, candidate) > log_y))
      {
        R = R + width;
        --K;
      }
      L = std::max(L, lower);
      R = std::min(R, upper);
    }
    // shrinkage (fig. 5): x0 is on the slice, so the interval cannot shrink
    // to nothing; the cap guards against a target that is not exact
    for (size_t s = 0; s < 1000; ++s)
    {
      double x1 = L + runif(rng)*(R - L);
      double log_target_1 = evaluate(k, x1, candidate);
      if (log_target_1 > log_y)
      {
        current = std::move(candidate);
        log_target = log_target_1;
        x[k] = x1;
        moved = true;
        break;
      }
      if (x1 < x0)
        L = x1;
      else
        R = x1;
    }
  }
  if (!moved)
    return particle;
  current.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(current);
  return current;
}

void SliceMCMC::move_in_place(RandomNumberGenerator &rng,
                              Particle &particle) const
{
  particle = this->move(rng, particle);
}

void SliceMCMC::move_in_place(RandomNumberGenerator &rng,
                              Particle &particle,
                              Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void SliceMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                       Particle &particle,
                                       Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle SliceMCMC::subsample_move(RandomNumberGenerator &rng,
                                   const Particle &particle) const
{
  ilike::stop("slice with subsampling is not available.");
}

}
