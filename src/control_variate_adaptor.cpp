#include "control_variate_adaptor.h"
#include "hooks.h"
#include "subsampled_gradient.h"
#include "proposal_kernel.h"
#include "factor_variables.h"
#include "particle.h"
#include "move_state.h"

namespace ilike
{

ControlVariateAdaptor::ControlVariateAdaptor()
:MCMCAdaptor()
{
}

ControlVariateAdaptor::~ControlVariateAdaptor()
{
}

ControlVariateAdaptor::ControlVariateAdaptor(const ControlVariateAdaptor &another)
:MCMCAdaptor(another), at_start(another.at_start), centred(another.centred), first_iteration(another.first_iteration), seen(another.seen), counted(another.counted), sums(another.sums)
{
}

MCMCAdaptor* ControlVariateAdaptor::duplicate() const
{
  return new ControlVariateAdaptor(*this);
}

void ControlVariateAdaptor::adapt(const AdaptationStep &step)
{
  // (C535) any kernel that subsamples: Langevin's, or a PDMP move's
  SubsamplingKernel* kernel = dynamic_cast<SubsamplingKernel*>(this->proposal);
  if (kernel == NULL)
    ilike::stop("ilike::control_variate goes with a kernel that subsamples (langevin, adaptive_langevin, zig_zag or bps with subsample = m).");
  const size_t m = kernel->get_subsample();
  if (m == 0)
    ilike::stop("ilike::control_variate goes with subsample = m (control variates centre a minibatch estimate of the gradient).");
  if (step.current->factor_variables == NULL)
    ilike::stop("ilike::control_variate needs the model's factors.");
  // (V) centre = start: at the first step, the state before it (the chain's
  // start); no warm-up
  if (this->at_start)
  {
    if (this->has_until())
      ilike::stop("ilike::control_variate(centre = start) centres at the chain's starting point, with no warm-up: until does not apply.");
    this->first_iteration = !this->centred;
    if (this->centred)
      return;
    const Particle &start = (step.previous != NULL) ? *step.previous : *step.current;
    this->set_centre(kernel, start, start.parameters, m);
    this->centred = true;
    return;
  }
  const size_t warm_up = this->warm_up_length();
  if (warm_up == 0)
    ilike::stop("ilike::control_variate needs until = iterations(n): the centre is learnt over the first n iterations (or centre = start: the chain's starting point).");
  this->seen = this->seen + 1;
  const std::vector<std::string> variables = kernel->moved_variables();
  // the moved variables over the second half of the warm-up
  if (2*this->seen > warm_up)
  {
    for (const std::string &v : variables)
    {
      arma::colvec x = step.current->parameters.get_colvec(v);
      auto found = this->sums.find(v);
      if (found == this->sums.end())
        this->sums[v] = x;
      else
        found->second = found->second + x;
    }
    this->counted = this->counted + 1;
  }
  if (this->seen != warm_up)
    return;
  // the centre: their mean, the other parameters as now
  Parameters centre = step.current->parameters.deep_copy();
  for (const std::string &v : variables)
  {
    Parameters block;
    block.set_stacked(v, arma::colvec(this->sums[v]/double(std::max<size_t>(this->counted, 1))), centre);
    centre.deep_overwrite_with_variables_in_argument(block);
  }
  this->set_centre(kernel, *step.current, centre, m);
}

void ControlVariateAdaptor::set_centre(SubsamplingKernel* kernel, const Particle &particle, const Parameters &centre, size_t m)
{
  // (copied, so that no later move changes it), and each subsampling
  // factor's gradient there
  std::vector<std::string> variables; // (one by one: a move on several together has them joined)
  for (const std::string &moved : kernel->moved_variables())
    for (const std::string &v : split_stacked_name(moved))
      variables.push_back(v);
  std::shared_ptr<ControlVariate> control = std::make_shared<ControlVariate>();
  control->centre = centre.deep_copy();
  const Particle* step_current = &particle;
  for (const std::string &v : variables)
    control->full[v] = step_current->factor_variables->subsampled_gradients_at(kernel->gradient_index(), v, m, control->centre);
  // (C536) the full gradient at the centre, for user bounds that take it: the
  // centred estimate at x = centre, where each minibatch term cancels, so it
  // is exact whatever the draw (a generator of its own, the chain's untouched)
  control->for_bounds = control->centre.deep_copy();
  RandomNumberGenerator local;
  local.seed(1);
  const std::vector<arma::mat> at_centre = step_current->factor_variables->direct_get_control_variate_gradients_of_log(
    kernel->gradient_index(), variables, m, local, control->centre, control->centre, control->full);
  for (size_t k = 0; k < variables.size(); ++k)
    control->for_bounds[gradient_state_prefix() + variables[k]] = at_centre[k];
  kernel->set_control_variate(control);
}

}
