#include "coupled_draws.h"
#include <math.h>
#include "proposal_kernel.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "composite_proposal_kernel.h"
#include "transform.h"
#include "mcmc_adaptor.h"
#include "smc_adaptor.h"
#include "direct_gradient_estimator_output.h"
#include "factor_variables.h"
#include "factors.h"
#include "ensemble_factor_variables.h"
#include "ensemble_factors.h"
#include "subspace_basis.h"

namespace ilike
{

void repoint_proposal_parameters(ProposalKernel* kernel, const Parameters* from, Parameters* to)
{
  if ((kernel != NULL) && (from != NULL) && (kernel->get_proposal_parameters() == from))
    kernel->set_proposal_parameters(to);
}
int ProposalKernel::instance_counter = 0;

ProposalKernel::ProposalKernel()
:Kernel()
{
  this->instance_index = this->instance_counter++;
  this->mcmc_adaptor.reset();
  this->smc_adaptor.reset();
  this->transform.reset();
}

ProposalKernel::~ProposalKernel()
{
  this->mcmc_adaptor.reset();
  
  this->smc_adaptor.reset();
  
  this->transform.reset();
}

ProposalKernel::ProposalKernel(const Parameters &proposal_parameters_in)
:Kernel()
{
  this->instance_index = this->instance_counter++;
}

ProposalKernel::ProposalKernel(const ProposalKernel &another)
:Kernel(another)
{
  this->make_copy(another);
}

void ProposalKernel::operator=(const ProposalKernel &another)
{
  if(this == &another)
    return;
  
  this->mcmc_adaptor.reset();
  
  this->smc_adaptor.reset();
  
  this->transform.reset();
  
  Kernel::operator=(another);
  this->make_copy(another);
}

void ProposalKernel::make_copy(const ProposalKernel &another)
{
  if (another.mcmc_adaptor!=NULL)
  {
    // the copy's adaptor adapts the copy, not the kernel copied from
    this->mcmc_adaptor.reset(another.mcmc_adaptor->duplicate());
    this->mcmc_adaptor->set_proposal(this);
  }
  else
    this->mcmc_adaptor.reset();
  
  if (another.smc_adaptor!=NULL)
  {
    // the copy's adaptor adapts the copy, not the kernel copied from
    this->smc_adaptor.reset(another.smc_adaptor->duplicate());
    this->smc_adaptor->set_proposal(this);
  }
  else
    this->smc_adaptor.reset();
  
  if (another.transform!=NULL)
    this->transform.reset(another.transform->duplicate());
  else
    this->transform.reset();
  this->fresh_inactive = another.fresh_inactive;
  this->fresh_rho = another.fresh_rho;
  this->fresh_tuning_index = another.fresh_tuning_index;

  this->instance_index = another.instance_index;
  this->instance_counter = another.instance_counter;
}

Particle ProposalKernel::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  return this->move(rng, particle, NULL);
}

Particle ProposalKernel::move(RandomNumberGenerator &rng,
                              const Particle &particle,
                              const Index* new_outputs_index) const
{
  if (this->fresh_inactive)
    return this->proposed_from(particle, this->with_fresh_inactive(rng, particle, this->simulate(rng, particle)), new_outputs_index, true);
  return this->proposed_from(particle, this->simulate(rng,particle), new_outputs_index);
}

void ProposalKernel::set_fresh_inactive(std::shared_ptr<SubspaceBasis> basis_in, double rho_in)
{
  if ((basis_in == NULL) || (basis_in->points() == 0) || !basis_in->has_gaussian_prior())
    Rcpp::stop("fresh = s.inactive: for a move of the active block of the points of integrate theta with is(…, as = T), theta with a Gaussian prior.");
  this->fresh_inactive = basis_in;
  this->fresh_rho = rho_in;
}

// (AS12) the proposal's move of a, on the model's scale, then each row of T
// drawn from the prior given its (new, common) active part: Matheron's rule,
// as prior(T, subspace = s.inactive) draws (rho = 0)
Parameters ProposalKernel::with_fresh_inactive(RandomNumberGenerator &rng, const Particle &particle, const Parameters &simulated) const
{
  Parameters changed = (this->transform == NULL) ? simulated : this->on_model_scale(particle, simulated);
  const std::string &T_name = this->fresh_inactive->get_variable();
  const arma::mat* T = changed.find_vector(T_name);
  if (T == NULL)
    Rcpp::stop("fresh = s.inactive: the proposal did not move " + T_name + ".");
  if (!this->fresh_inactive->is_estimated())
    Rcpp::stop("fresh = s.inactive: a move on the subspace ran before the subspace was estimated.");
  arma::mat fresh(arma::size(*T));
  for (arma::uword n = 0; n < T->n_rows; ++n)
    fresh.row(n) = this->fresh_inactive->conditional_draw(rng, T->row(n).t(), 0.0).t();
  // (C458) correlated pseudo-marginal: each point is c + G a + r, its residual
  // r ~ N(0, S - G A'S) whatever a is (G = S A (A'S A)^-1); the new residual
  // is a pCN step from the current point's, rho r + sqrt(1 - rho^2) e, e a
  // fresh residual (the draw above less its mean, the same random numbers as
  // with rho = 0). The step is reversible for N(0, S - G A'S), so the
  // proposal's ratio over the points is prod_n p(i_n | a) / p(i'_n | a'), as
  // for fresh draws: the kernel's density below is unchanged
  double rho = this->fresh_rho;
  // (C460) the particle's own beta = sqrt(1 - rho^2), tuned by esjd: fixed
  // during the move, and the same pointer in both directions of the ratio
  if (this->fresh_tuning_index >= 0)
    if (const double* tuning = this->tuning_values(particle))
    {
      double beta = std::min(1.0, std::max(0.0, tuning[this->fresh_tuning_index]));
      rho = std::sqrt(1.0 - beta*beta);
    }
  if (rho > 0.0)
  {
    const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(T_name);
    if ((current == NULL) || (current->n_rows != T->n_rows) || (current->n_cols != T->n_cols))
      Rcpp::stop("fresh_rho: the current particle has no " + T_name + " of the proposal's shape.");
    const double root = std::sqrt(1.0 - rho*rho);
    for (arma::uword n = 0; n < T->n_rows; ++n)
    {
      arma::colvec mean_new = this->fresh_inactive->conditional_mean(T->row(n).t());
      arma::colvec x_old = current->row(n).t();
      arma::colvec residual_old = x_old - this->fresh_inactive->conditional_mean(x_old);
      fresh.row(n) = (mean_new + rho*residual_old + root*(fresh.row(n).t() - mean_new)).t();
    }
  }
  changed.erase_variable(T_name);
  changed.overwrite_variable(T_name, fresh);
  return changed;
}

std::string ProposalKernel::fresh_variable() const
{
  return (this->fresh_inactive != NULL) ? this->fresh_inactive->get_variable() : std::string();
}

// log q of the fresh draw: prod_n p(i'_n | a') = prod_n p(T'_n) / p_a(a')^N
// (the full conditional: a' differs from a, so the p_a terms do not cancel
// between the two directions as they do for prior(T, subspace = s.inactive))
double ProposalKernel::fresh_inactive_log_density(const Parameters &proposed) const
{
  const arma::mat &T = proposed[this->fresh_inactive->get_variable()];
  double total = 0.0;
  for (arma::uword n = 0; n < T.n_rows; ++n)
    total += this->fresh_inactive->prior_log_density(T.row(n).t());
  return total - double(T.n_rows)*this->fresh_inactive->active_prior_log_density(T.row(0).t());
}

Particle ProposalKernel::move_to(const Particle &particle, const Parameters &point) const
{
  Rcpp::stop("This proposal cannot continue a conditional run's reference path.");
}

// simulated parameters on the proposal's scale, on the model's scale. (R2a)
// A transform whose inverse needs the whole point (a subspace's two blocks):
// the particle's point on the proposal's scale (a copy: it is cached), with
// the simulated variables written over it
Parameters ProposalKernel::on_model_scale(const Particle &particle, const Parameters &simulated) const
{
  if (!this->transform->needs_whole_point())
    return this->transform->inverse_transform(simulated);
  Parameters whole = particle.get_transformed_parameters(this).deep_copy();
  whole.deep_overwrite_with_variables_in_argument(simulated);
  Parameters on_model = this->transform->inverse_transform(whole);
  // only the variables the move changed (theta for a block's coordinates)
  Parameters changed;
  for (auto v = simulated.vector_begin(); v != simulated.vector_end(); ++v)
  {
    std::string model_variable = v->first;
    this->transform->model_variable_of(v->first, model_variable);
    if (const arma::mat* value = on_model.find_vector(model_variable))
      changed.overwrite_variable(model_variable, *value);
  }
  return changed;
}

// the proposed particle for parameters simulated by the kernel (on its own,
// possibly transformed, space): the steps of move() after the simulation
Particle ProposalKernel::proposed_from(const Particle &particle,
                                       const Parameters &simulated,
                                       const Index* new_outputs_index,
                                       bool on_model) const
{
  Particle proposed_particle;
  proposed_particle.parameters = particle.parameters;
  
  if ((this->transform==NULL) || on_model)
  {
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(simulated);
  }
  else
  {
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(this->on_model_scale(particle, simulated));
  }
  
  // Outputs are created here, with memory managed by Particle hereafter.
  if (particle.factor_variables!=NULL)
  {
    if (new_outputs_index!=NULL)
    {
      proposed_particle.simulate_factor_variables(particle.factor_variables.get(),
                                                  new_outputs_index);
    }
    else
    {
      const Factors* old_factors = particle.factor_variables->get_factors();
      if (old_factors!=NULL)
        proposed_particle.simulate_factor_variables(old_factors);
    }
  }
  
  if (particle.ensemble_factor_variables!=NULL)
  {
    const EnsembleFactors* old_ensemble_factors = particle.ensemble_factor_variables->get_ensemble_factors();
    if (old_ensemble_factors!=NULL)
      proposed_particle.simulate_ensemble_factor_variables(old_ensemble_factors);
  }
  
  proposed_particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
  
  proposed_particle.accepted_outputs = particle.accepted_outputs;
  
  proposed_particle.previous_self = &particle;
  // (a particle's own tuning, C211: the proposed particle keeps it)
  proposed_particle.tuning = particle.tuning;
  // (C520) and the state its moves keep with it (a shared pointer, NULL for most moves)
  proposed_particle.move_state = particle.move_state;
  
  return proposed_particle; // what we need is for previous target eval to be set to eval for this target (when evaluated there)!!!!! we don't want it to know its grad, until evaluated there
}

void ProposalKernel::move_into(RandomNumberGenerator &rng,
                               const Particle &particle,
                               const Index* new_outputs_index,
                               Particle &scratch) const
{
  // the steps of move(), in place: the parameters are the current ones with
  // the proposed variables overwritten, written into scratch's own matrices
  // (ProposalTarget; simulate reads only the current particle, so the result
  // and the random numbers are those of move())
  ProposalTarget target(scratch.parameters, particle.parameters);
  if (this->fresh_inactive)
  {
    target.write_all(this->with_fresh_inactive(rng, particle, this->simulate(rng, particle)));
  }
  else if (this->transform==NULL)
  {
    this->simulate_into(rng, particle, target);
  }
  else
  {
    Parameters proposed_parameters_in_transformed_space = this->simulate(rng,particle);
    target.write_all(this->on_model_scale(particle, proposed_parameters_in_transformed_space));
  }
  target.finish();
  this->finish_into(particle, new_outputs_index, scratch);
}

// move_into for parameters simulated by the kernel (on its own space)
void ProposalKernel::into_from(const Particle &particle,
                               const Parameters &simulated,
                               const Index* new_outputs_index,
                               Particle &scratch) const
{
  ProposalTarget target(scratch.parameters, particle.parameters);
  if (this->transform==NULL)
    target.write_all(simulated);
  else
    target.write_all(this->on_model_scale(particle, simulated));
  target.finish();
  this->finish_into(particle, new_outputs_index, scratch);
}

// the steps of move_into after the parameters are written
void ProposalKernel::finish_into(const Particle &particle,
                                 const Index* new_outputs_index,
                                 Particle &scratch) const
{
  bool recycled = false;
  if ((particle.factor_variables!=NULL) && (scratch.factor_variables!=NULL))
  {
    if (new_outputs_index!=NULL)
      recycled = scratch.factor_variables->recycle_with_new_outputs(particle.factor_variables.get(),
                                                                    scratch.parameters,
                                                                    new_outputs_index);
    else if (particle.factor_variables->get_factors()!=NULL)
      recycled = scratch.factor_variables->recycle_all_outputs(particle.factor_variables->get_factors(),
                                                               scratch.parameters);
    if (recycled)
      scratch.factor_variables->set_particle(&scratch);
  }
  if (!recycled)
  {
    if (scratch.factor_variables!=NULL)
    {
      scratch.factor_variables.reset();
      scratch.factor_variables.reset();
    }
    if (particle.factor_variables!=NULL)
    {
      if (new_outputs_index!=NULL)
      {
        scratch.simulate_factor_variables(particle.factor_variables.get(),
                                          new_outputs_index);
      }
      else
      {
        const Factors* old_factors = particle.factor_variables->get_factors();
        if (old_factors!=NULL)
          scratch.simulate_factor_variables(old_factors);
      }
    }
  }

  if (scratch.ensemble_factor_variables!=NULL)
  {
    scratch.ensemble_factor_variables.reset();
    scratch.ensemble_factor_variables.reset();
  }
  if (particle.ensemble_factor_variables!=NULL)
  {
    const EnsembleFactors* old_ensemble_factors = particle.ensemble_factor_variables->get_ensemble_factors();
    if (old_ensemble_factors!=NULL)
      scratch.simulate_ensemble_factor_variables(old_ensemble_factors);
  }

  // as a new Particle: empty proposal store, targets not yet evaluated
  scratch.current_proposal_store.clear();
  scratch.previous_target_evaluated = 0.0;
  scratch.target_evaluated = 0.0;
  scratch.subsample_previous_target_evaluated = 0.0;
  scratch.subsample_target_evaluated = 0.0;
  scratch.previous_ensemble_target_evaluated = 0.0;
  scratch.subsample_previous_ensemble_target_evaluated = 0.0;
  scratch.ensemble_target_evaluated = 0.0;
  scratch.subsample_ensemble_target_evaluated = 0.0;
  scratch.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
  scratch.accepted_outputs = particle.accepted_outputs;
  scratch.previous_self = &particle;
  scratch.tuning = particle.tuning;
  scratch.move_state = particle.move_state;
}

Particle ProposalKernel::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  Particle proposed_particle;
  proposed_particle.parameters = particle.parameters;
  
  if (this->transform==NULL)
  {
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(this->subsample_simulate(rng,particle));
  }
  else
  {
    Parameters proposed_parameters_in_transformed_space = this->subsample_simulate(rng,particle);
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(this->on_model_scale(particle, proposed_parameters_in_transformed_space));
  }
  
  // Outputs are created here, with memory managed by Particle hereafter.
  if (particle.factor_variables!=NULL)
  {
    const Factors* old_factors = particle.factor_variables->get_factors();
    if (old_factors!=NULL)
      proposed_particle.subsample_simulate_factor_variables(old_factors);
  }
  
  if (particle.ensemble_factor_variables!=NULL)
  {
    const EnsembleFactors* old_ensemble_factors = particle.ensemble_factor_variables->get_ensemble_factors();
    if (old_ensemble_factors!=NULL)
      proposed_particle.subsample_simulate_ensemble_factor_variables(old_ensemble_factors);
  }
  
  proposed_particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
  
  proposed_particle.accepted_outputs = particle.accepted_outputs;
  
  proposed_particle.previous_self = &particle;
  
  return proposed_particle; // what we need is for previous target eval to be set to eval for this target (when evaluated there)!!!!! we don't want it to know its grad, until evaluated there
}

Particle ProposalKernel::subsample_move(RandomNumberGenerator &rng,
                                        const std::string &variable,
                                        const Particle &particle) const
{
  Particle proposed_particle;
  proposed_particle.parameters = particle.parameters;
  
  if (this->transform==NULL)
  {
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(this->subsample_simulate(rng,variable,particle));
  }
  else
  {
    Parameters proposed_parameters_in_transformed_space = this->subsample_simulate(rng,variable,particle);
    proposed_particle.parameters.deep_overwrite_with_variables_in_argument(this->transform->inverse_transform(proposed_parameters_in_transformed_space));
  }
  
  // Outputs are created here, with memory managed by Particle hereafter.
  if (particle.factor_variables!=NULL)
  {
    const Factors* old_factors = particle.factor_variables->get_factors();
    if (old_factors!=NULL)
      proposed_particle.subsample_simulate_factor_variables(old_factors);
  }
  
  if (particle.ensemble_factor_variables!=NULL)
  {
    const EnsembleFactors* old_ensemble_factors = particle.ensemble_factor_variables->get_ensemble_factors();
    if (old_ensemble_factors!=NULL)
      proposed_particle.subsample_simulate_ensemble_factor_variables(old_ensemble_factors);
  }
  
  proposed_particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
  
  proposed_particle.accepted_outputs = particle.accepted_outputs;

  return proposed_particle; // what we need is for previous target eval to be set to eval for this target (when evaluated there)!!!!! we don't want it to know its grad, until evaluated there
}

void ProposalKernel::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  if (this->smc_adaptor!=NULL)
    this->smc_adaptor->ensemble_adapt(current_state);
}

void ProposalKernel::smc_adapt(SMCOutput* current_state)
{
  if (this->smc_adaptor!=NULL)
    this->smc_adaptor->smc_adapt(current_state);
}

void ProposalKernel::set_smc_adaptor(SMCAdaptor* adaptor_in)
{
  this->smc_adaptor.reset(adaptor_in);
  if (this->smc_adaptor!=NULL)
    this->smc_adaptor->set_proposal(this);
}

void ProposalKernel::set_mcmc_adaptor(MCMCAdaptor* adaptor_in)
{
  this->mcmc_adaptor.reset(adaptor_in);
  if (this->mcmc_adaptor!=NULL)
    this->mcmc_adaptor->set_proposal(this);
}

void ProposalKernel::mcmc_adapt(const AdaptationStep &step)
{
  if (this->mcmc_adaptor!=NULL)
    this->mcmc_adaptor->adapt_unless_stopped(step);
}

bool ProposalKernel::adaptor_needs_acceptance() const
{
  return (this->mcmc_adaptor != NULL) && this->mcmc_adaptor->needs_acceptance();
}

bool ProposalKernel::mcmc_warming_up() const
{
  return (this->mcmc_adaptor!=NULL) && this->mcmc_adaptor->has_until() && !this->mcmc_adaptor->has_stopped();
}

void ProposalKernel::prepare_mcmc_adaptation()
{
  if (this->mcmc_adaptor!=NULL)
    this->mcmc_adaptor->prepare_for_move();
}

void ProposalKernel::append_adaptation_state(std::vector<std::string> *names,
                                             std::vector<double> *values,
                                             bool final,
                                             const std::string &prefix) const
{
  if (this->mcmc_adaptor!=NULL)
  {
    this->mcmc_adaptor->append_state(names, values, final, prefix);
    // with until =: the adaptation step at which it stopped (0: it did not)
    if (final && this->mcmc_adaptor->has_until())
    {
      if (names!=NULL)
        names->push_back(prefix + this->mcmc_adaptor->state_label() + ".adaptation_stopped_at");
      if (values!=NULL)
        values->push_back(double(this->mcmc_adaptor->stopped_at()));
    }
  }
}

Parameters* ProposalKernel::get_proposal_parameters() const
{
  return NULL;
}

bool ProposalKernel::proposal_uses_gaussian_mean() const
{
  return false;
}

GaussianProposalInfo* ProposalKernel::get_gaussian_proposal_info(const std::string &variable)
{
  return NULL;
}

arma::colvec* ProposalKernel::get_component_scales(const std::string &variable)
{
  return NULL;
}

PrincipalComponentsInfo* ProposalKernel::get_principal_components(const std::string &variable)
{
  return NULL;
}

void ProposalKernel::mcmc_adapt(const Particle &current_particle,
                                size_t iteration_counter)
{
  if (this->mcmc_adaptor!=NULL)
    this->mcmc_adaptor->mcmc_adapt(current_particle,
                                   iteration_counter);
}

double ProposalKernel::evaluate_kernel(const Particle &proposed_particle,
                                       const Particle &old_particle) const
{
  // (AS12) the fresh inactive parts' density with the move's
  if (this->fresh_inactive)
  {
    double value = this->specific_evaluate_kernel(proposed_particle, old_particle) + this->fresh_inactive_log_density(proposed_particle.parameters);
    if (this->transform != NULL)
      value += this->transform->log_abs_jacobian_determinant(proposed_particle.parameters);
    return value;
  }
  if (this->transform==NULL)
  {
    return this->specific_evaluate_kernel(proposed_particle, old_particle);
  }
  else
  {
    
    // need to include absolute value of Jacobian determinant
    return this->specific_evaluate_kernel(proposed_particle, old_particle) + this->transform->log_abs_jacobian_determinant(proposed_particle.parameters);
  }
}

void ProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                   const Particle &particle,
                                   ProposalTarget &target) const
{
  target.write_all(this->simulate(rng, particle));
}

double ProposalKernel::evaluate_kernel(const Parameters &proposed_parameters,
                                       const Parameters &old_parameters) const
{
  if (this->transform==NULL)
    return this->specific_evaluate_kernel_from_parameters(proposed_parameters, old_parameters);
  else
    return this->evaluate_kernel(Particle(proposed_parameters), Particle(old_parameters));
}

double ProposalKernel::specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                                const Parameters &old_parameters) const
{
  return this->specific_evaluate_kernel(Particle(proposed_parameters), Particle(old_parameters));
}

double ProposalKernel::subsample_evaluate_kernel(const Particle &proposed_particle,
                                                 const Particle &old_particle) const
{
  if (this->fresh_inactive)
    Rcpp::stop("fresh = s.inactive: not available with subsampling.");
  if (this->transform==NULL)
  {
    return this->specific_subsample_evaluate_kernel(proposed_particle,
                                                    old_particle);
  }
  else
  {
    
    // need to include absolute value of Jacobian determinant
    return this->specific_subsample_evaluate_kernel(proposed_particle,
                                                    old_particle) + this->transform->log_abs_jacobian_determinant(proposed_particle.parameters);
  }
}

void ProposalKernel::set_transform(Transform* transform_in)
{
  this->transform.reset(transform_in);
}

Transform* ProposalKernel::get_transform() const
{
  return this->transform.get();
}

int ProposalKernel::get_instance_index() const
{
  return instance_index;
}

arma::mat ProposalKernel::parameter_gradient_of_log(const std::string &variable,
                                                    const Parameters &proposed_parameters,
                                                    const Parameters &old_parameters) const
{
  Rcpp::stop("The gradient of this kernel's log density in " + variable + " is not available.");
}

arma::mat ProposalKernel::gradient_of_log(const std::string &variable,
                                          const Particle &proposed_particle,
                                          const Particle &old_particle)
{
  arma::mat result = this->specific_gradient_of_log(variable,
                                                    proposed_particle,
                                                    old_particle);
  if (this->transform!=NULL)
    result = result * this->transform->jacobian(proposed_particle.parameters);
  
  return result;
}

arma::mat ProposalKernel::subsample_gradient_of_log(const std::string &variable,
                                                    const Particle &proposed_particle,
                                                    const Particle &old_particle)
{
  arma::mat result = this->specific_subsample_gradient_of_log(variable,
                                                              proposed_particle,
                                                              old_particle);
  if (this->transform!=NULL)
    result = result * this->transform->jacobian(proposed_particle.parameters);
  
  return result;
}

}

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-2) coupled proposals

CouplingKind ProposalKernel::resolved_coupling(const Coupling &coupling) const
{
  const CouplingKind natural = this->natural_coupling();
  if (natural == CouplingKind::none)
    return CouplingKind::none;
  switch (coupling.kind)
  {
    case CouplingKind::automatic:
      return natural;
    case CouplingKind::reflection:
      return (natural == CouplingKind::reflection) ? CouplingKind::reflection : CouplingKind::none;
    case CouplingKind::maximal:
      // (an independent proposal's maximal coupling is the common draw)
      if (natural == CouplingKind::common_draw)
        return CouplingKind::common_draw;
      // (a kernel whose own coupling is common, such as hmc, proposes by more
      // than a draw from a density: not maximal)
      return (((natural == CouplingKind::reflection) || (natural == CouplingKind::maximal)) && this->can_be_evaluated())
             ? CouplingKind::maximal : CouplingKind::none;
    case CouplingKind::common:
      return CouplingKind::common;
    case CouplingKind::w2:
      // (UM-26) common random numbers, the kernel's own choice by W2
      return this->couples_by_choice() ? CouplingKind::common : CouplingKind::none;
    case CouplingKind::common_draw:
      return (natural == CouplingKind::common_draw) ? CouplingKind::common_draw : CouplingKind::none;
    default:
      return CouplingKind::none;
  }
}

bool ProposalKernel::can_couple(const Coupling &coupling, std::string &why) const
{
  // (UM-8.3) common random numbers go through the kernel's own move_into, so a
  // transform or fresh inactive coordinates need nothing more
  // (UM-19) a transform: the proposals are coupled on the kernel's own scale
  const bool common = (this->resolved_coupling(coupling) == CouplingKind::common);
  if ((this->fresh_inactive != NULL) && !common)
  {
    why = "its proposal draws fresh coordinates of a subspace, which unbiased MCMC cannot couple yet";
    return false;
  }
  if (this->mcmc_adaptor != NULL)
  {
    why = "its proposal adapts as the chain runs; the kernel of a coupled pair must stay the same (adapt it in a separate run, then give the tuned values)";
    return false;
  }
  const CouplingKind natural = this->natural_coupling();
  if (natural == CouplingKind::none)
  {
    why = "unbiased MCMC cannot couple its proposal yet (it couples random walks, Langevin and Barker proposals, uniform and "
          "mirror proposals, independent proposals, proposals written with a density, and hmc)";
    return false;
  }
  if (this->resolved_coupling(coupling) == CouplingKind::none)
  {
    if (coupling.kind == CouplingKind::reflection)
      why = "coupling = reflection needs a Gaussian proposal with a covariance that does not depend on the point (a random walk "
            "or Langevin proposal); use coupling = maximal";
    else if (coupling.kind == CouplingKind::maximal)
      why = "coupling = maximal needs a proposal drawn from a density it gives (hmc and nuts are coupled by common random numbers, coupling = common)";
    else if (coupling.kind == CouplingKind::w2)
      why = "coupling = w2 couples the point that hmc(…, sampling = multinomial) chooses from its trajectory; other proposals have no such choice";
    else
      why = "coupling = " + coupling_name(coupling.kind) + " is not available for its proposal";
    return false;
  }
  if ((this->resolved_coupling(coupling) == CouplingKind::maximal) && !this->can_be_evaluated())
  {
    why = "its coupling needs the proposal's density, which this proposal does not give";
    return false;
  }
  return true;
}

// (UM-19) the coupled draws of a kernel with a transform
Parameters ProposalKernel::coupled_model_point(const Particle &particle, const Parameters &simulated) const
{
  Parameters point = particle.parameters;
  point.deep_overwrite_with_variables_in_argument((this->transform == NULL) ? simulated : this->on_model_scale(particle, simulated));
  return point;
}

double ProposalKernel::proposal_scale_log_density(const Parameters &proposed, const Parameters &old) const
{
  return this->specific_evaluate_kernel(Particle(proposed), Particle(old));
}

// the stacked vector of variables, as matrices shaped like those of like
static Parameters unstack_like(const arma::colvec &stacked, const std::vector<std::string> &variables, const Parameters &like)
{
  Parameters result;
  arma::uword position = 0;
  for (const std::string &v : variables)
  {
    const arma::mat shape = like[v];
    arma::mat value(shape.n_rows, shape.n_cols);
    for (arma::uword i = 0; i < value.n_elem; ++i)
      value(i) = stacked(position + i);
    position = position + value.n_elem;
    result[v] = value;
  }
  if (position != stacked.n_elem)
    Rcpp::stop("coupled proposals: the Gaussian moments do not match the proposed variables.");
  return result;
}

// the reflection-maximal coupling of N(m_x, S) and N(m_y, S) (Jacob, O'Leary &
// Atchade 2020, section 4.1; Atchade & Jacob 2024, Algorithm 5). False when
// the kernel does not give the moments at both points, or the covariances
// differ: then the caller uses the maximal coupling.
static bool reflection_draw(const ProposalKernel &kernel, RandomNumberGenerator &rng,
                            const Particle &x, const Particle &y,
                            Parameters &x_star, Parameters &y_star, bool &same)
{
  std::vector<std::string> variables_x, variables_y;
  arma::colvec mean_x, mean_y;
  arma::mat covariance_x, covariance_y;
  // (UM-19) on the kernel's own scale (the transformed one, with a transform)
  if (!kernel.proposal_scale_gaussian_moments(x, variables_x, mean_x, covariance_x) ||
      !kernel.proposal_scale_gaussian_moments(y, variables_y, mean_y, covariance_y))
    return false;
  const bool transformed = (kernel.get_transform() != NULL);
  const Parameters &like_x = transformed ? x.get_transformed_parameters(&kernel) : x.parameters;
  const Parameters &like_y = transformed ? y.get_transformed_parameters(&kernel) : y.parameters;
  if ((variables_x != variables_y) || (mean_x.n_elem != mean_y.n_elem) || (covariance_x.n_rows != covariance_y.n_rows) ||
      !arma::approx_equal(covariance_x, covariance_y, "reldiff", 1e-12))
    return false;
  arma::mat L;
  if (!arma::chol(L, covariance_x, "lower"))
    return false;
  const arma::uword d = mean_x.n_elem;
  arma::colvec z(d);
  for (arma::uword i = 0; i < d; ++i)
    z(i) = rnorm(rng);
  x_star = unstack_like(mean_x + L*z, variables_x, like_x);
  const arma::colvec delta = arma::solve(arma::trimatl(L), mean_x - mean_y);
  const double length = arma::norm(delta);
  if (length == 0.0)
  {
    same = true;
    return true;
  }
  // accept the shift with probability min(1, s(z + delta)/s(z)), s the
  // standard normal density; otherwise reflect z in the hyperplane orthogonal
  // to delta
  const double log_w = log(runif(rng));
  if (log_w - 0.5*arma::dot(z, z) <= -0.5*arma::dot(z + delta, z + delta))
  {
    same = true;
    return true;
  }
  const arma::colvec e = delta/length;
  const arma::colvec reflected = z - 2.0*arma::dot(e, z)*e;
  y_star = unstack_like(mean_y + L*reflected, variables_y, like_y);
  same = false;
  return true;
}

// the eta-coupling of q(x, .) and q(y, .) (Gerber & Lee; Atchade & Jacob 2024,
// Algorithm 3): maximal when eta = 1. From the kernel's draws and density.
static void maximal_draw(const ProposalKernel &kernel, RandomNumberGenerator &rng,
                         const Particle &x, const Particle &y, double eta,
                         Parameters &x_star, Parameters &y_star, bool &same)
{
  const double log_eta = log(eta);
  // (UM-19) with a transform the draws are on the kernel's scale: each chain's
  // point is the draw mapped to the model's scale from that chain, and the
  // densities compared are the kernel's on its own scale (no Jacobian), those
  // of the two laws being coupled. Without one, as before.
  const bool transformed = (kernel.get_transform() != NULL);
  auto log_q = [&](const Parameters &star, const Particle &from) {
    if (transformed)
      return kernel.proposal_scale_log_density(kernel.coupled_model_point(from, star), from.parameters);
    Parameters at = from.parameters;
    at.deep_overwrite_with_variables_in_argument(star);
    return kernel.evaluate_kernel(at, from.parameters);
  };
  x_star = kernel.simulate(rng, x);
  {
    const double log_q_x = log_q(x_star, x);
    const double log_q_y = log_q(x_star, y);
    if (log(runif(rng)) <= std::min(log_eta, log_q_y - log_q_x))
    {
      same = true;
      return;
    }
  }
  same = false;
  for (size_t attempts = 1; ; ++attempts)
  {
    y_star = kernel.simulate(rng, y);
    const double log_q_x = log_q(y_star, x);
    const double log_q_y = log_q(y_star, y);
    if (log(runif(rng)) > log_eta + log_q_x - log_q_y)
      return;
    if ((attempts % 100000) == 0)
      Rcpp::checkUserInterrupt();
  }
}

void ProposalKernel::coupled_proposals(RandomNumberGenerator &rng,
                                       const Particle &x,
                                       const Particle &y,
                                       const Coupling &coupling,
                                       CoupledProposals &proposals) const
{
  proposals = CoupledProposals();
  switch (this->resolved_coupling(coupling))
  {
    case CouplingKind::common_draw:
      proposals.x_star = this->simulate(rng, x);
      proposals.same = true;
      break;
    case CouplingKind::common:
      // (UM-8.3) both chains' proposals from one fresh stream, seeded from the
      // chain's generator, through the kernel's own move_into (HMC's
      // trajectory and energies, a transform): a stream of its own for each
      // step, so a chain never reuses random numbers it used before
      proposals.common = true;
      proposals.seed = size_t(rng());
      if (this->couples_by_choice())
      {
        proposals.choice = std::make_shared<CoupledCategoricalDraws>();
        proposals.choice->generator.seed(size_t(rng()));
        proposals.choice->transport = (coupling.kind == CouplingKind::w2);
      }
      break;
    case CouplingKind::reflection:
      if (!reflection_draw(*this, rng, x, y, proposals.x_star, proposals.y_star, proposals.same))
        maximal_draw(*this, rng, x, y, 1.0, proposals.x_star, proposals.y_star, proposals.same);
      break;
    case CouplingKind::maximal:
      maximal_draw(*this, rng, x, y, coupling.eta, proposals.x_star, proposals.y_star, proposals.same);
      break;
    default:
      Rcpp::stop("unbiased MCMC: a proposal that cannot be coupled was asked for coupled proposals.");
  }
}

void ProposalKernel::build_coupled(const CoupledProposals &proposals,
                                   bool second,
                                   const Particle &from,
                                   const Index* new_outputs_index,
                                   Particle &scratch) const
{
  if (proposals.common)
  {
    RandomNumberGenerator stream;
    stream.seed(proposals.seed);
    if (proposals.choice != NULL)
    {
      // (UM-25) X's choice recorded, Y's coupled with it
      proposals.choice->following = second;
      struct Clear { ~Clear() { coupled_proposal_choice() = NULL; } } clear;
      coupled_proposal_choice() = proposals.choice.get();
      this->move_into(stream, from, new_outputs_index, scratch);
      return;
    }
    this->move_into(stream, from, new_outputs_index, scratch);
    return;
  }
  this->into_from(from, (second && !proposals.same) ? proposals.y_star : proposals.x_star, new_outputs_index, scratch);
}

}

namespace ilike
{

CoupledCategoricalDraws*& coupled_proposal_choice()
{
  thread_local CoupledCategoricalDraws* choice = NULL;
  return choice;
}

}
