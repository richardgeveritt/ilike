#include <algorithm>
#include "hooks.h"
#include "gaussian_noise_proposal_kernel.h" // (TW-S3: stack_gaussian_blocks, sorted_keys)
#include "move_state.h"
#include "factor_variables.h"
#include <iterator>
#include "langevin_proposal_kernel.h"
#include "proximal_langevin_proposal_kernel.h" // (C1768, typeid)
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "distributions.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "zeroth_order.h"
#include "transform.h"

namespace ilike
{

LangevinProposalKernel::LangevinProposalKernel()
:ProposalKernel()
{
  this->index.reset();
  this->gradient_estimator.reset();
}

LangevinProposalKernel::~LangevinProposalKernel()
{
  this->gradient_estimator.reset();
  
  this->index.reset();
}

LangevinProposalKernel::LangevinProposalKernel(const std::vector<std::string> &variable_names_in,
                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel()
{
  
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
  this->index.reset();
  
  for (auto i=variable_names_in.begin();
       i!=variable_names_in.end();
       ++i)
  {
    this->proposal_info[*i] = GaussianProposalInfo();
  }
}

LangevinProposalKernel::LangevinProposalKernel(const std::string &variable_name_in,
                                               const arma::mat &covariance_in,
                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel()
{
  
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
  this->index.reset();
  
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in);
}

LangevinProposalKernel::LangevinProposalKernel(const std::string &variable_name_in,
                                               const arma::mat &covariance_in,
                                               double scale_in,
                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel()
{
  
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
  this->index.reset();
  
  this->proposal_info[variable_name_in] = GaussianProposalInfo(covariance_in,
                                                               scale_in);
}

LangevinProposalKernel::LangevinProposalKernel(const std::string &variable_name_in,
                                               const double &sd_in,
                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel()
{
  
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
  this->index.reset();
  
  this->proposal_info[variable_name_in] = GaussianProposalInfo(sd_in);
}

LangevinProposalKernel::LangevinProposalKernel(const std::vector<std::string> &variable_names_in,
                                               const std::vector<arma::mat> &covariances_in,
                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel()
{
  
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
  this->index.reset();
  
  for (size_t i=0;
       i<variable_names_in.size();
       ++i)
  {
    this->proposal_info[variable_names_in[i]] = GaussianProposalInfo(covariances_in[i]);
  }
}

LangevinProposalKernel::LangevinProposalKernel(const LangevinProposalKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void LangevinProposalKernel::operator=(const LangevinProposalKernel &another)
{
  if(this == &another)
    return;
  
  this->gradient_estimator.reset();
  
  this->index.reset();
  
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* LangevinProposalKernel::duplicate() const
{
  return( new LangevinProposalKernel(*this));
}

ProposalKernel* LangevinProposalKernel::proposal_kernel_duplicate() const
{
  return( new LangevinProposalKernel(*this));
}

void LangevinProposalKernel::make_copy(const LangevinProposalKernel &another)
{
  this->proposal_info = another.proposal_info;
  if (another.gradient_estimator!=NULL)
    this->gradient_estimator.reset(another.gradient_estimator->duplicate());
  else
    this->gradient_estimator.reset();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
  this->subsampled = another.subsampled;
  this->spsa = another.spsa;
  this->record_gradient = another.record_gradient;
  this->hierarchical = another.hierarchical;
  this->hierarchical_metric = another.hierarchical_metric;
  this->expanded_mean = another.expanded_mean;
}

// (C590) the metric laid out for the block at base
HierarchicalMetric LangevinProposalKernel::hierarchical_layout(const Parameters &base) const
{
  HierarchicalMetric metric = this->hierarchical_metric;
  const std::string &variable = this->proposal_info.begin()->first;
  metric.setup(variable, split_stacked_name(variable), base);
  return metric;
}

arma::colvec LangevinProposalKernel::inverse_masses(const std::string &variable, const Parameters &base, const arma::colvec &x) const
{
  HierarchicalMetric metric = this->hierarchical_metric;
  metric.setup(variable, split_stacked_name(variable), base);
  arma::colvec c(x.n_elem, arma::fill::ones);
  for (size_t b = 0; b < metric.blocks.size(); ++b)
    c.elem(metric.positions[b]) = arma::exp(-metric.log_masses(b, x));
  return c;
}

arma::colvec LangevinProposalKernel::hierarchical_draw(RandomNumberGenerator &rng, const std::string &variable, const Parameters &base,
                                                       const arma::colvec &x, double scale, const arma::colvec &gradient,
                                                       const arma::uvec &inactive) const
{
  arma::colvec y;
  if (this->expanded_mean)
  {
    // (C591) G^-1 = diag(x), Gamma = 1, mirrored at 0
    if (arma::any(x <= 0.0))
      ilike::stop("langevin(..., metric = expanded_mean): " + variable + " must be positive.");
    const arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x.n_elem, 1)));
    y = arma::abs(x + (0.5*scale)*(x % gradient + 1.0) + arma::sqrt(scale*x) % z);
  }
  else
  {
    const arma::colvec c = this->inverse_masses(variable, base, x);
    const arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x.n_elem, 1)));
    y = x + (0.5*scale)*(c % gradient) + std::sqrt(scale)*(arma::sqrt(c) % z);
  }
  if (inactive.n_elem > 0)
    y.elem(inactive) = x.elem(inactive); // (C1771)
  return y;
}

double LangevinProposalKernel::hierarchical_log_density(const std::string &variable, const Parameters &base, const arma::colvec &x,
                                                        double scale, const arma::colvec &gradient, const arma::colvec &proposed,
                                                        const arma::uvec &inactive) const
{
  // (C1771) the entries counted: all, or the active ones
  arma::uvec counted = (inactive.n_elem > 0) ? active_complement(x.n_elem, inactive) : arma::regspace<arma::uvec>(0, x.n_elem - 1);
  if (this->expanded_mean)
  {
    // (C591) the reflected normal's density: N(y; m, s x) + N(-y; m, s x)
    if (arma::any(x <= 0.0) || arma::any(proposed < 0.0))
      return -arma::datum::inf;
    const arma::colvec m = x + (0.5*scale)*(x % gradient + 1.0), v = scale*x;
    double total = 0.0;
    for (arma::uword i : counted)
    {
      const double e1 = -0.5*std::pow(proposed(i) - m(i), 2)/v(i), e2 = -0.5*std::pow(proposed(i) + m(i), 2)/v(i);
      const double top = std::max(e1, e2);
      total += -0.5*std::log(2.0*M_PI*v(i)) + top + std::log(std::exp(e1 - top) + std::exp(e2 - top));
    }
    return total;
  }
  const arma::colvec c = arma::colvec(this->inverse_masses(variable, base, x).elem(counted));
  const arma::colvec r = arma::colvec(proposed.elem(counted)) - (arma::colvec(x.elem(counted)) + (0.5*scale)*(c % arma::colvec(gradient.elem(counted))));
  return arma::accu(-0.5*arma::log(2.0*M_PI*scale*c) - 0.5*arma::square(r)/(scale*c));
}

// (C590) the score at the chain's state for score_fit: the exact gradient
// there (also under subsample = m, so that the fit is not inflated by the
// minibatch's noise; one exact gradient per adapting iteration)
arma::colvec LangevinProposalKernel::metric_score(const Particle &current, const Parameters &base, const arma::colvec &x) const
{
  GradientEstimatorOutput* output = current.get_gradient_estimator_output(this);
  return arma::vectorise(output->get_gradient_of_log(this->proposal_info.begin()->first, this->index.get(), current));
}

std::vector<std::string> LangevinProposalKernel::moved_variables() const
{
  std::vector<std::string> names;
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
    names.push_back(i->first);
  return names;
}

arma::colvec LangevinProposalKernel::gradient_for(RandomNumberGenerator &rng, const Particle &particle, const std::string &variable) const
{
  if (this->spsa.active())
  {
    // (O2) langevin and the thermostat keep no count of iterations: c fixed
    if (this->spsa.adjusted)
    {
      // (Z3) under an accept step: this iteration's directions, drawn here
      // (the proposal is drawn from this particle) and used again for the
      // gradient at the proposed point in the reverse proposal's density
      const arma::colvec z = particle.get_transformed_parameters(this).get_colvec(variable);
      ZerothOrderDirections &kept = zeroth_order_directions(this, variable);
      kept.directions = draw_perturbation_directions(rng, this->spsa, z.n_elem);
      kept.gradient = this->spsa_gradient(rng, particle, variable, this->spsa.c, NULL, NULL, &kept.directions);
      kept.point = z;
      return kept.gradient;
    }
    return this->spsa_gradient(rng, particle, variable, this->spsa.c);
  }
  if (this->subsampled.active())
  {
    // (C533, C535) a minibatch estimate, centred once the adaptor set a control variate
    if (this->get_transform() != NULL) // (TE) mapped to the transformed scale
      return this->subsampled.at_transformed(rng, particle.factor_variables.get(), this->index.get(), variable, this->get_transform(),
                                             particle.parameters, particle.get_transformed_parameters(this), "ilike::langevin");
    return this->subsampled.at(rng, particle.factor_variables.get(), this->index.get(), variable, particle.parameters);
  }
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  return arma::vectorise(gradient_estimator_output->get_gradient_of_log(variable, this->index.get(), particle));
}

arma::colvec LangevinProposalKernel::density_gradient(const Particle &particle, const std::string &variable) const
{
  if (this->spsa.active() && this->spsa.adjusted)
  {
    if (!has_zeroth_order_directions(this, variable))
      ilike::stop("ilike::langevin: the density of a proposal with a zeroth-order gradient needs the directions its move drew "
                 "(it is available in metropolis_hastings moves only).");
    const ZerothOrderDirections &kept = zeroth_order_directions(this, variable);
    const arma::colvec z = particle.get_transformed_parameters(this).get_colvec(variable);
    if ((kept.point.n_elem == z.n_elem) && arma::all(kept.point == z))
      return kept.gradient;
    thread_local RandomNumberGenerator unused; // (the directions are given: none is drawn)
    return this->spsa_gradient(unused, particle, variable, this->spsa.c, NULL, NULL, &kept.directions);
  }
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  return arma::vectorise(gradient_estimator_output->get_gradient_of_log(variable, this->index.get(), particle));
}

double LangevinProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                        const Particle &old_particle) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = old_particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    // (a particle's own multiplier of the step, esjd in SMC, C211)
    if (const double* tuning = this->tuning_values(old_particle))
      scale = scale*tuning[0]*tuning[0];
    if (this->position_metric()) // (C590, C591)
    {
      output = output + this->hierarchical_log_density(i->first, old_particle.get_transformed_parameters(this), mean, scale,
                                                       this->density_gradient(old_particle, i->first),
                                                       proposed_particle.get_transformed_parameters(this).get_colvec(i->first),
                                                       this->inactive_entries(old_particle, i->first, mean.n_elem)); // (C1771)
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    output = output + this->step_log_density(old_particle, i->first, proposed_particle.get_transformed_parameters(this).get_colvec(i->first),
                                             mean, scale, i->second);
  }
  return output;
}

double LangevinProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                  const Particle &old_particle) const
{
  double output = 0.0;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = old_particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    // (a particle's own multiplier of the step, esjd in SMC, C211)
    if (const double* tuning = this->tuning_values(old_particle))
      scale = scale*tuning[0]*tuning[0];
    if (this->position_metric()) // (C590, C591)
    {
      output = output + this->hierarchical_log_density(i->first, old_particle.get_transformed_parameters(this), mean, scale,
                                                       this->density_gradient(old_particle, i->first),
                                                       proposed_particle.get_transformed_parameters(this).get_colvec(i->first),
                                                       this->inactive_entries(old_particle, i->first, mean.n_elem)); // (C1771)
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    output = output + this->step_log_density(old_particle, i->first, proposed_particle.get_transformed_parameters(this).get_colvec(i->first),
                                             mean, scale, i->second);
  }
  return output;
}

// simulate, written into the target (same random numbers and values)
void LangevinProposalKernel::simulate_into(RandomNumberGenerator &rng,
                                           const Particle &particle,
                                           ProposalTarget &target) const
{
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    // (a particle's own multiplier of the step, esjd in SMC, C211)
    if (const double* tuning = this->tuning_values(particle))
      scale = scale*tuning[0]*tuning[0];
    if (this->position_metric()) // (C590, C591)
    {
      target.write(i->first, this->hierarchical_draw(rng, i->first, particle.get_transformed_parameters(this), mean, scale,
                                                     this->gradient_for(rng, particle, i->first),
                                                     this->inactive_entries(particle, i->first, mean.n_elem)), // (C1771)
                   particle.get_transformed_parameters(this));
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    arma::colvec step = rmvnorm_using_lower_chol(rng,
                                                 this->drift(particle, i->first, mean, scale, i->second.get_covariance(),
                                                             this->active_gradient(particle, i->first, this->gradient_for(rng, particle, i->first))),
                                                 i->second.get_chol_lower(), sqrt(scale));
    this->keep_inactive(particle, i->first, step, mean); // (C1766)
    target.write(i->first, step, particle.get_transformed_parameters(this));
  }
}

Parameters LangevinProposalKernel::simulate(RandomNumberGenerator &rng,
                                            const Particle &particle) const
{
  
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    // (a particle's own multiplier of the step, esjd in SMC, C211)
    if (const double* tuning = this->tuning_values(particle))
      scale = scale*tuning[0]*tuning[0];
    if (this->position_metric()) // (C590, C591)
    {
      output.set_stacked(i->first, this->hierarchical_draw(rng, i->first, particle.get_transformed_parameters(this), mean, scale,
                                                           this->gradient_for(rng, particle, i->first),
                                                           this->inactive_entries(particle, i->first, mean.n_elem)), // (C1771)
                         particle.get_transformed_parameters(this));
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    arma::colvec step = rmvnorm_using_lower_chol(rng,
                                                 this->drift(particle, i->first, mean, scale, i->second.get_covariance(),
                                                             this->active_gradient(particle, i->first, this->gradient_for(rng, particle, i->first))),
                                                 i->second.get_chol_lower(), sqrt(scale));
    this->keep_inactive(particle, i->first, step, mean); // (C1766)
    output.set_stacked(i->first, step, particle.get_transformed_parameters(this));
  }
  return output;
}

// (C534) as ProposalKernel::move, recording the points and gradients used
Particle LangevinProposalKernel::move(RandomNumberGenerator &rng,
                                      const Particle &particle,
                                      const Index* new_outputs_index) const
{
  if (!this->record_gradient)
    return ProposalKernel::move(rng, particle, new_outputs_index);
  Parameters output;
  std::vector<std::pair<std::string, std::pair<arma::colvec, arma::colvec>>> used;
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
  {
    arma::colvec mean = particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    if (const double* tuning = this->tuning_values(particle))
      scale = scale*tuning[0]*tuning[0];
    const arma::colvec g = this->active_gradient(particle, i->first, this->gradient_for(rng, particle, i->first)); // (C1766)
    used.push_back(std::make_pair(i->first, std::make_pair(mean, g)));
    if (this->position_metric()) // (C590, C591)
    {
      output.set_stacked(i->first, this->hierarchical_draw(rng, i->first, particle.get_transformed_parameters(this), mean, scale, g,
                                                           this->inactive_entries(particle, i->first, mean.n_elem)), // (C1771)
                         particle.get_transformed_parameters(this));
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    arma::colvec step = rmvnorm_using_lower_chol(rng, this->drift(particle, i->first, mean, scale, i->second.get_covariance(), g),
                                                 i->second.get_chol_lower(), sqrt(scale));
    this->keep_inactive(particle, i->first, step, mean); // (C1766)
    output.set_stacked(i->first, step, particle.get_transformed_parameters(this));
  }
  Particle next = this->proposed_from(particle, output, new_outputs_index);
  for (const auto &u : used)
    this->keep_gradient(next, particle, u.first, u.second.first, u.second.second);
  return next;
}

void LangevinProposalKernel::diagnostic_names(std::vector<std::string> &names) const
{
  if (this->record_gradient)
    names = {"gradient_norm"};
}

void LangevinProposalKernel::fill_diagnostics(const Particle &moved, double* row) const
{
  row[0] = arma::datum::nan;
  if (moved.move_state == NULL)
    return;
  double sum = 0.0;
  const std::vector<std::string> names = moved.move_state->get_vector_variables();
  for (auto i=this->proposal_info.begin(); i!=this->proposal_info.end(); ++i)
  {
    const std::string key = gradient_state_prefix() + i->first, transformed = transformed_gradient_state_prefix() + i->first;
    arma::colvec g;
    if (std::find(names.begin(), names.end(), key) != names.end())
    {
      const arma::colvec value = arma::vectorise((*moved.move_state)[key]);
      g = value.tail((value.n_elem - 1)/2);
    }
    else if (std::find(names.begin(), names.end(), transformed) != names.end())
    {
      // (C597) (count, d_x, x, z, g)
      const arma::colvec value = arma::vectorise((*moved.move_state)[transformed]);
      g = value.tail((value.n_elem - 2 - arma::uword(value(1)))/2);
    }
    else
      return;
    sum = sum + arma::dot(g, g);
  }
  row[0] = std::sqrt(sum);
}

void LangevinProposalKernel::keep_gradient(Particle &moved, const Particle &from, const std::string &variable,
                                           const arma::colvec &point, const arma::colvec &gradient) const
{
  const Transform* transform = this->get_transform();
  if (transform != NULL)
  {
    // (C597) the control variates are made on the move's scale z (where
    // the chain samples and the tails vanish); f is a function of x, so the
    // model-scale point is kept too
    std::string model_variable = variable;
    transform->model_variable_of(variable, model_variable);
    const arma::colvec x = from.parameters.get_colvec(model_variable);
    const std::string key = transformed_gradient_state_prefix() + variable;
    const arma::uword size = 2 + x.n_elem + 2*point.n_elem;
    arma::colvec kept;
    double count = 0.0;
    if ((from.move_state != NULL) && find_move_state(from, key, size, kept))
      count = kept(0);
    arma::colvec value(size);
    value(0) = count + 1.0;
    value(1) = double(x.n_elem);
    value.subvec(2, 1 + x.n_elem) = x;
    value.subvec(2 + x.n_elem, 1 + x.n_elem + point.n_elem) = point;
    value.subvec(2 + x.n_elem + point.n_elem, size - 1) = gradient;
    keep_move_state(moved, key, value);
    return;
  }
  const std::string key = gradient_state_prefix() + variable;
  arma::colvec kept;
  double count = 0.0;
  if ((from.move_state != NULL) && find_move_state(from, key, 1 + 2*point.n_elem, kept))
    count = kept(0);
  arma::colvec value(1 + 2*point.n_elem);
  value(0) = count + 1.0;
  value.subvec(1, point.n_elem) = point;
  value.subvec(1 + point.n_elem, 2*point.n_elem) = gradient;
  keep_move_state(moved, key, value);
}

Parameters LangevinProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                      const Particle &particle) const
{
  
  ilike::stop("LangevinProposalKernel::subsample_simulate - not written yet.");
  
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  
  Parameters output;
  for (auto i=this->proposal_info.begin();
       i!=this->proposal_info.end();
       ++i)
  {
    arma::colvec mean = particle.get_transformed_parameters(this).get_colvec(i->first);
    double scale = i->second.get_double_scale();
    // (a particle's own multiplier of the step, esjd in SMC, C211)
    if (const double* tuning = this->tuning_values(particle))
      scale = scale*tuning[0]*tuning[0];
    if (this->position_metric()) // (C590, C591)
    {
      output.set_stacked(i->first, this->hierarchical_draw(rng, i->first, particle.get_transformed_parameters(this), mean, scale,
                                                           this->gradient_for(rng, particle, i->first)), particle.get_transformed_parameters(this));
      continue;
    }
    check_proposal_size(i->first, mean.n_elem, i->second.get_covariance().n_rows, "covariance");
    output.set_stacked(i->first, rmvnorm_using_lower_chol(rng,
                                          mean + scale*i->second.get_covariance()*arma::vectorise(gradient_estimator_output->subsample_get_gradient_of_log(i->first,this->index.get(),particle))/2.0,
                                          i->second.get_chol_lower(), sqrt(scale)), particle.get_transformed_parameters(this));
  }
  return output;
}

Parameters LangevinProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                      const std::string &variable,
                                                      const Particle &particle) const
{
  
  ilike::stop("LangevinProposalKernel::subsample_simulate - not written yet.");
  
  GradientEstimatorOutput* gradient_estimator_output = particle.get_gradient_estimator_output(this);
  
  auto found = this->proposal_info.find(variable);
  
  Parameters output;
  arma::colvec mean = particle.get_transformed_parameters(this).get_colvec(found->first);
  check_proposal_size(found->first, mean.n_elem, found->second.get_covariance().n_rows, "covariance");
  double scale = found->second.get_double_scale();
  // (a particle's own multiplier of the step, esjd in SMC, C211)
  if (const double* tuning = this->tuning_values(particle))
    scale = scale*tuning[0]*tuning[0];
  output.set_stacked(found->first, rmvnorm_using_lower_chol(rng,
                                            mean + scale*found->second.get_covariance()*arma::vectorise(gradient_estimator_output->subsample_get_gradient_of_log(found->first,this->index.get(),particle))/2.0,
                                            found->second.get_chol_lower(), sqrt(scale)), particle.get_transformed_parameters(this));
  return output;
}

arma::mat LangevinProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                           const Particle &proposed_particle,
                                                           const Particle &old_particle)
{
  ilike::stop("LangevinProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat LangevinProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                     const Particle &proposed_particle,
                                                                     const Particle &old_particle)
{
  ilike::stop("LangevinProposalKernel::specific_gradient_of_log - not written yet.");
}

void LangevinProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  
}

GradientEstimatorOutput* LangevinProposalKernel::simulate_gradient_estimator_output() const
{
  GradientEstimatorOutput* current_output = gradient_estimator->initialise();
  current_output->simulate_auxiliary_variables();
  return current_output;
}

std::vector<const ProposalKernel*> LangevinProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

// The kernel keeps its own private copy of the index: the pointer passed in is
// owned (and deleted) by the calling MCMC object, so storing it directly would
// lead to it being deleted twice.
void LangevinProposalKernel::factor_needs(std::vector<FactorNeed> &needs) const
{
  std::vector<std::string> names;
  for (const auto &info : this->proposal_info)
    names.push_back(info.first);
  std::sort(names.begin(), names.end());
  std::string listed;
  for (const std::string &name : names)
    listed += (listed.empty() ? "" : ", ") + stacked_display_name(name);
  gradient_kernel_needs(needs, this->index.get(), this->kernel_name() + "(" + listed + ")", this->spsa.active(), this->spsa.adjusted);
}

void LangevinProposalKernel::set_index(Index* index_in)
{
  this->index.reset();
  if (index_in!=NULL)
    this->index.reset(index_in->duplicate());
  else
    this->index.reset();
}

void LangevinProposalKernel::set_index_if_null(Index* index_in)
{
  if ( (this->index==NULL) && (index_in!=NULL) )
    this->index.reset(index_in->duplicate());
}

bool LangevinProposalKernel::can_be_evaluated() const
{
  return true;
}

void LangevinProposalKernel::set_data(Data* data_in)
{
  
}

GaussianProposalInfo* LangevinProposalKernel::get_gaussian_proposal_info(const std::string &variable)
{
  auto found = this->proposal_info.find(variable);
  if (found==this->proposal_info.end())
    return NULL;
  return &found->second;
}

bool LangevinProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  // ((C1768) proximal Langevin too: it changes only the drift, and its prox,
  // even one that couples coordinates, sees inactive entries fixed and the
  // same in both directions of the ratio)
  if (((typeid(*this) != typeid(LangevinProposalKernel)) && (typeid(*this) != typeid(ProximalLangevinProposalKernel))) ||
      (this->proposal_info.find(variable) == this->proposal_info.end()))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

arma::colvec LangevinProposalKernel::active_gradient(const Particle &particle, const std::string &variable, arma::colvec gradient) const
{
  if (this->position_metric())
    return gradient;
  const arma::uvec inactive = this->inactive_entries(particle, variable, gradient.n_elem);
  if (inactive.n_elem > 0)
    gradient.elem(inactive).zeros();
  return gradient;
}

// (C1766) the step from old_particle drawn in full from N(drift, scale M),
// with the gradient zero at the inactive entries, and those entries then put
// back: the active entries' law is the marginal N(drift_a, scale M_aa), and
// drift_a = x_a + scale M_aa g_a / 2 uses only the active block of the mass,
// so this is the Langevin step on the active entries alone. Its density is
// over them (the inactive entries are equal in both directions)
double LangevinProposalKernel::step_log_density(const Particle &old_particle, const std::string &variable, const arma::colvec &proposed,
                                                const arma::colvec &mean, double scale, const GaussianProposalInfo &info) const
{
  const arma::colvec centre = this->drift(old_particle, variable, mean, scale, info.get_covariance(),
                                          this->active_gradient(old_particle, variable, this->density_gradient(old_particle, variable)));
  const arma::uvec inactive = this->position_metric() ? arma::uvec() : this->inactive_entries(old_particle, variable, mean.n_elem);
  if (inactive.n_elem == 0)
    // (the precision of the step actually taken: with the particle's own
    // multiplier, as the mean and the log determinant; it used the base
    // scale, so with esjd the density was wrong and the move not exact)
    return dmvnorm_using_precomp(proposed, centre, (1.0/scale)*info.get_inv(), double(mean.n_rows)*log(scale)+info.get_logdet());
  return active_gaussian_log_density(proposed, centre, scale*info.get_covariance(), inactive); // (C1768: shared)
}

// (O2) the log of the kernel's factors at the point z of variable (on the
// kernel's scale): a new particle there (proposed_from), so a random factor
// (a particle filter, ABC, …) is estimated anew. No log|dx/dz|.
double LangevinProposalKernel::spsa_objective_at(const Particle &particle, const Parameters &current,
                                                 const std::string &variable, const arma::colvec &point, const Index* index) const
{
  Parameters moved;
  moved.set_stacked(variable, point, current);
  Particle at = this->proposed_from(particle, moved, NULL);
  const double value = at.evaluate_likelihoods((index != NULL) ? index : this->index.get());
  if (!std::isfinite(value))
    ilike::stop("spsa/zeroth_order: the objective is not finite at a perturbed point (a smaller c or mu, or a transform, keeps the points in the support).");
  return value;
}

// (O2, Spall 1992, 1997; Z1, Liu et al. 2020) the zeroth-order estimate of
// the gradient of the log of the kernel's factors at the particle, on the
// step's scale z (perturbation_gradient, stochastic_approximation.h): with
// Rademacher directions Delta (1/Delta_i = Delta_i), SPSA's
//   two measurements: g_i = [f(z + c Delta) - f(z - c Delta)]/(2 c Delta_i)
//   one measurement:  g_i = f(z + c Delta)/(c Delta_i)
// (unbiased up to O(c^2): E[f(z)/Delta_i] = 0), averaged over spsa.repeats
// perturbations; also Gaussian, sphere or coordinate directions and the
// forward difference. With spsa.common the points of an estimate use the
// same random numbers (CommonRandomNumbers).
arma::colvec LangevinProposalKernel::spsa_gradient(RandomNumberGenerator &rng, const Particle &particle,
                                                   const std::string &variable, double c, arma::mat* per_direction,
                                                   PerturbationPoints* points, const arma::mat* given) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  const arma::colvec z = current.get_colvec(variable);
  // (Z2) factors = estimated: zeroth_order_gradient differences only the
  // factors without an exact gradient, and adds the others' exact gradient
  auto objective = [&](const arma::colvec &point, const Index* factors) {
    return this->spsa_objective_at(particle, current, variable, point, factors); };
  auto exact = [&](const Index* factors) { return this->exact_part_gradient(particle, variable, factors); };
  // (TE) a sampler's target on z has log|dx/dz| (an optimiser's objective does not)
  const Parameters* jacobian_at = ((this->get_transform() != NULL) && this->zeroth_order_jacobian()) ? &current : NULL;
  return zeroth_order_gradient(rng, this->spsa, particle, this->index.get(), this->get_transform(), variable, z, c,
                               objective, exact, per_direction, points, given, jacobian_at);
}

void LangevinProposalKernel::split_zeroth_order_factors(const Particle &particle, const std::string &variable,
                                                        std::unique_ptr<Index> &estimated, std::unique_ptr<Index> &exact) const
{
  ilike::split_zeroth_order_factors(particle, this->index.get(), this->get_transform(), variable, estimated, exact);
}

arma::colvec LangevinProposalKernel::exact_part_gradient(const Particle &particle, const std::string &variable, const Index* index) const
{
  // (TE) shared with barker (zeroth_order.cpp)
  const Transform* transform = this->get_transform();
  if (transform == NULL)
    return exact_gradient_on_scale(particle, index, NULL, variable, particle.parameters);
  return exact_gradient_on_scale(particle, index, transform, variable, particle.get_transformed_parameters(this));
}


bool LangevinProposalKernel::gaussian_whitening(const Parameters &example,
                                                std::vector<std::string> &variables,
                                                std::vector<arma::mat> &whitening,
                                                double &log_constant) const
{
  variables.clear();
  whitening.clear();
  log_constant = 0.0;
  if ((typeid(*this) != typeid(LangevinProposalKernel)) || (this->get_transform() != NULL) || this->has_fresh_inactive() ||
      this->has_active_indicator() || this->position_metric() || this->spsa.active() || this->subsampled.active() ||
      this->proposal_info.empty())
    return false;
  for (auto i = this->proposal_info.begin(); i != this->proposal_info.end(); ++i)
  {
    if (i->first.find(';') != std::string::npos)
      return false;
    const GaussianProposalInfo &info = i->second;
    const arma::uword d = example.get_colvec(i->first).n_elem;
    const arma::mat &inv_chol = info.get_inv_chol();
    const double scale = info.get_double_scale();
    if ((d == 0) || (inv_chol.n_rows != d) || (info.get_covariance().n_rows != d))
      return false; // (a size mismatch: the per-pair evaluation reports it)
    variables.push_back(i->first);
    whitening.push_back(inv_chol.t()/std::sqrt(scale));
    log_constant = log_constant - (double(d)/2.0)*std::log(2.0*M_PI) - 0.5*(double(d)*std::log(scale) + info.get_logdet());
  }
  return true;
}

arma::colvec LangevinProposalKernel::step_centre(const Particle &old_particle, const std::string &variable, double &tuning_squared) const
{
  const GaussianProposalInfo &info = this->proposal_info.at(variable);
  double scale = info.get_double_scale();
  tuning_squared = 1.0;
  if (const double* tuning = this->tuning_values(old_particle))
  {
    tuning_squared = tuning[0]*tuning[0];
    scale = scale*tuning_squared;
  }
  // as step_log_density
  const arma::colvec x = old_particle.get_transformed_parameters(this).get_colvec(variable);
  return this->drift(old_particle, variable, x, scale, info.get_covariance(),
                     this->active_gradient(old_particle, variable, this->density_gradient(old_particle, variable)));
}

bool LangevinProposalKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                              arma::colvec &mean, arma::mat &covariance) const
{
  if ((this->get_transform() != NULL) || this->position_metric() || this->spsa.active() || this->subsampled.active())
    return false;
  const Parameters &at = from.get_transformed_parameters(this);
  std::vector<arma::colvec> means;
  std::vector<arma::mat> covariances;
  variables = sorted_keys(this->proposal_info);
  for (const std::string &v : variables)
  {
    if (v.find(';') != std::string::npos)
      return false; // (a stacked block: not written)
    const GaussianProposalInfo &info = this->proposal_info.at(v);
    double scale = info.get_double_scale();
    if (const double* tuning = this->tuning_values(from))
      scale = scale*tuning[0]*tuning[0];
    arma::colvec x = at.get_colvec(v);
    if (info.get_covariance().n_rows != x.n_elem)
      return false;
    means.push_back(this->drift(from, v, x, scale, info.get_covariance(), this->active_gradient(from, v, this->density_gradient(from, v))));
    covariances.push_back(scale*info.get_covariance());
  }
  stack_gaussian_blocks(means, covariances, mean, covariance);
  return true;
}
}
