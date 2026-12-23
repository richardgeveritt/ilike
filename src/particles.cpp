#include "particles.h"
#include "nan_weights.h"
#include "sequential_smc_worker.h"
#include "smc.h"
#include "utils.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "factor_variables.h"

namespace ilike
{
Particles::Particles()
{
  this->resampled_flag = false;
}

Particles::Particles(size_t number_of_particles_in)
{
  this->reserve(number_of_particles_in);
}

Particles::Particles(const std::vector< MoveOutput* > &particles_in)
{
  // takes ownership of the moved points
  this->particles.reserve(particles_in.size());
  for (auto i = particles_in.begin(); i != particles_in.end(); ++i)
    this->particles.emplace_back(*i);
  this->resampling_variables = arma::colvec(this->particles.size());
  this->ancestor_variables = std::vector<size_t>(this->particles.size());
  this->unnormalised_log_weights = arma::colvec(this->particles.size());
  this->normalised_log_weights = arma::colvec(this->particles.size());
  this->previous_normalised_log_weights = arma::colvec(this->particles.size());
  this->incremental_log_weights = arma::colvec(this->particles.size());
  this->log_normalising_constant_ratio = 0.0;
  this->resampled_flag = false;
}

Particles::Particles(std::vector<Parameters> &initial_values_in,
                     const arma::colvec &log_probabilities_of_initial_values_in,
                     Factors* factors_in,
                     const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                     const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                     const Parameters &conditioned_on_parameters)
{
  this->setup(initial_values_in,
              log_probabilities_of_initial_values_in,
              factors_in,
              proposals_to_transform_for_in,
              proposals_to_find_gradient_for_in,
              conditioned_on_parameters);
}

Particles::Particles(std::vector<Parameters> &initial_values_in,
                     const arma::colvec &log_probabilities_of_initial_values_in,
                     Factors* factors_in,
                     const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                     const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                     const Parameters &conditioned_on_parameters,
                     const Parameters &sequencer_parameters)
{
  this->setup(initial_values_in,
              log_probabilities_of_initial_values_in,
              factors_in,
              proposals_to_transform_for_in,
              proposals_to_find_gradient_for_in,
              conditioned_on_parameters,
              sequencer_parameters);
}

void Particles::setup(std::vector<Parameters> &initial_values_in,
                      const arma::colvec &log_probabilities_of_initial_values_in,
                      Factors* factors_in,
                      const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                      const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                      const Parameters &conditioned_on_parameters)
{
  if (initial_values_in.size()!=log_probabilities_of_initial_values_in.n_rows)
  {
    Rcpp::stop("Particles(initial_values,probs) constructor: values and probabilities need to be of the same length.");
  }
  
  if (factors_in==NULL)
  {
    Rcpp::stop("Particles(initial_values,probs) constructor: factors need to be non-null.");
  }
  
  size_t number_of_particles_in = initial_values_in.size();
  this->particles.reserve(number_of_particles_in);
  this->resampling_variables = arma::colvec(number_of_particles_in);
  this->ancestor_variables = std::vector<size_t>(number_of_particles_in);
  this->unnormalised_log_weights = arma::colvec(number_of_particles_in);
  this->normalised_log_weights = arma::colvec(number_of_particles_in);
  this->previous_normalised_log_weights = arma::colvec(number_of_particles_in);
  this->incremental_log_weights = arma::colvec(number_of_particles_in);
  this->log_normalising_constant_ratio = 0.0;
  this->resampled_flag = false;
  this->chains = 0;
  
  size_t counter = 0;
  for (std::vector<Parameters>::iterator i=initial_values_in.begin();
       i!=initial_values_in.end();
       ++i, ++counter)
  {
    i->merge_with_fixed(conditioned_on_parameters);
    this->push_back(std::move(*i),factors_in,proposals_to_transform_for_in,proposals_to_find_gradient_for_in);
    
    this->particles.back()->back().previous_target_evaluated = log_probabilities_of_initial_values_in[counter];
  }
}

void Particles::setup(std::vector<Parameters> &initial_values_in,
                      const arma::colvec &log_probabilities_of_initial_values_in,
                      Factors* factors_in,
                      const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                      const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                      const Parameters &conditioned_on_parameters,
                      const Parameters &sequencer_parameters)
{
  if (initial_values_in.size()!=log_probabilities_of_initial_values_in.n_rows)
  {
    Rcpp::stop("Particles(initial_values,probs) constructor: values and probabilities need to be of the same length.");
  }
  
  if (factors_in==NULL)
  {
    Rcpp::stop("Particles(initial_values,probs) constructor: factors need to be non-null.");
  }
  
  size_t number_of_particles_in = initial_values_in.size();
  this->particles.reserve(number_of_particles_in);
  this->resampling_variables = arma::colvec(number_of_particles_in);
  this->ancestor_variables = std::vector<size_t>(number_of_particles_in);
  this->unnormalised_log_weights = arma::colvec(number_of_particles_in);
  this->normalised_log_weights = arma::colvec(number_of_particles_in);
  this->previous_normalised_log_weights = arma::colvec(number_of_particles_in);
  this->incremental_log_weights = arma::colvec(number_of_particles_in);
  this->log_normalising_constant_ratio = 0.0;
  this->resampled_flag = false;
  this->chains = 0;
  
  size_t counter = 0;
  for (std::vector<Parameters>::iterator i=initial_values_in.begin();
       i!=initial_values_in.end();
       ++i, ++counter)
  {
    i->merge_with_fixed(conditioned_on_parameters);
    i->merge_with_fixed(sequencer_parameters);
    this->push_back(std::move(*i),factors_in,proposals_to_transform_for_in,proposals_to_find_gradient_for_in);
    this->particles.back()->back().previous_target_evaluated = log_probabilities_of_initial_values_in[counter];
  }
}

Particles::Particles(const Particles &another)
{
  this->make_copy(another);
}

Particles::Particles(Particles &&another)
{
  this->make_copy(std::move(another));
}

Particles::~Particles()
{
  this->clear_flat();
}

void Particles::clear_flat()
{
  this->flat_factor_variables.clear();
  this->flat_record_writer.reset();
  this->flat_points = SampleStore();
  this->flat_final_points = SampleStore();
  this->flat_output_lengths.clear();
  this->flat_records_from_summaries = false;
  this->flat_incremental_log_weights.reset();
  this->flat_signs.reset();
  this->flat_size = 0;
  this->flat = false;
  this->forget_adaptive_summaries();
  this->flat_summary_evaluator.reset();
}

void Particles::forget_adaptive_summaries()
{
  this->adaptive_summaries.reset();
  this->adaptive_previous_targets.reset();
  this->adaptive_summary_index = NULL;
  this->adaptive_summary_state = 0;
  this->adaptive_summary_evaluator = NULL;
  this->adaptive_summaries_used = false;
}

bool Particles::repoint_rich_to(const ParticleHome &home)
{
  for (auto i = this->particles.begin(); i != this->particles.end(); ++i)
    if ((*i != NULL) && !(*i)->repoint_home(home))
      return false;
  this->forget_adaptive_summaries();
  return true;
}

bool Particles::repoint_flat_to(const Factors* factors,
                                const Index* index)
{
  if (this->particles.size() > 0)
    return false;
  // the summaries are over the new owner's index (an equal object)
  if ((index != NULL) && (this->adaptive_summary_state == 1))
    this->adaptive_summary_index = index;
  bool ok = true;
  if (this->flat_record_writer!=NULL)
    ok = ok && this->flat_record_writer->repoint_to(factors);
  if (this->flat_summary_evaluator!=NULL)
    ok = ok && this->flat_summary_evaluator->repoint_to(factors);
  for (auto i=this->flat_factor_variables.begin(); i!=this->flat_factor_variables.end(); ++i)
  {
    if (*i!=NULL)
      ok = ok && (*i)->repoint_to(factors);
  }
  return ok;
}

bool Particles::prepare_adaptive_summaries(const Index* index)
{
  if (this->adaptive_summary_state != 0)
  {
    if (this->adaptive_summary_index == index)
      return this->adaptive_summary_state == 1;
    if (this->flat)
      return false; // a flat generation's summaries are for the index it was simulated for
  }
  this->adaptive_summary_index = index;
  this->adaptive_summary_state = -1;
  size_t N = this->particles.size();
  if (this->flat || (N == 0) || (index == NULL))
    return false;
  const FactorVariables* first = this->particles[0]->back().factor_variables.get();
  if (first == NULL)
    return false;
  int n = first->adaptive_summary_size(index);
  // (dev/efficiency.md W5, route F) a factor kept through the points: a rich
  // generation is weighted from its particles, as before
  if ((n < 0) || first->summaries_need_points(index))
    return false;
  this->adaptive_summaries.set_size(size_t(n), N);
  this->adaptive_previous_targets.set_size(N);
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &particle = this->particles[i]->back();
    if ((particle.factor_variables == NULL) || (particle.factor_variables->adaptive_summary_size(index) != n))
    {
      this->adaptive_summaries.reset();
      this->adaptive_previous_targets.reset();
      return false;
    }
    if (n > 0)
      particle.factor_variables->adaptive_summary(index, this->adaptive_summaries.colptr(i));
    this->adaptive_previous_targets[i] = particle.previous_target_evaluated;
  }
  this->adaptive_summary_evaluator = first;
  this->adaptive_summary_state = 1;
  return true;
}

bool Particles::make_flat(const std::vector<std::string> &variables,
                          std::vector<std::unique_ptr<MoveOutput>> &freed)
{
  const size_t N = this->particles.size();
  if (this->flat || (N == 0) || variables.empty())
    return false;
  // the layout: these variables only (a particle also holds the variables its
  // algorithm was given and its schedule's, the same for every particle)
  Parameters layout;
  std::vector<const arma::mat*> first(variables.size(), NULL);
  for (size_t i = 0; i < N; ++i)
  {
    if ((this->particles[i] == NULL) || (this->particles[i]->length() != 1))
      return false;
    const Parameters &point = this->particles[i]->back().parameters;
    for (size_t v = 0; v < variables.size(); ++v)
    {
      const arma::mat* value = point.find_vector(variables[v]);
      if (value == NULL)
        return false;
      if (i == 0)
      {
        first[v] = value;
        layout[variables[v]] = *value;
      }
      else if ((value->n_rows != first[v]->n_rows) || (value->n_cols != first[v]->n_cols))
        return false;
    }
  }
  SampleStore points;
  points.prepare(layout, N);
  for (size_t i = 0; i < N; ++i)
    points.set_point(i, this->particles[i]->back().parameters);
  this->forget_adaptive_summaries(); // (their evaluator is one of the particles')
  this->flat_points = std::move(points);
  this->flat = true;
  this->flat_size = N;
  freed.clear();
  freed.swap(this->particles);
  return true;
}

MoveOutput* Particles::take_spare()
{
  if (this->spare.empty())
    return NULL;
  MoveOutput* output = this->spare.back().release();
  this->spare.pop_back();
  return output;
}

Particles& Particles::operator=(const Particles &another)
{
  if(this == &another)
    return *this;
  
  this->particles.clear();
  
  this->make_copy(another);
  
  return *this;
}

Particles& Particles::operator=(Particles &&another)
{
  if(this == &another)
    return *this;
  
  this->particles.clear();
  this->spare.clear();
  
  this->make_copy(std::move(another));
  
  return *this;
}

void Particles::reserve(size_t number_of_particles_in)
{
  this->particles.reserve(number_of_particles_in);
  this->resampling_variables = arma::colvec(number_of_particles_in);
  this->ancestor_variables = std::vector<size_t>(number_of_particles_in);
  this->unnormalised_log_weights = arma::colvec(number_of_particles_in);
  this->normalised_log_weights = arma::colvec(number_of_particles_in);
  this->previous_normalised_log_weights = arma::colvec(number_of_particles_in);
  this->incremental_log_weights = arma::colvec(number_of_particles_in);
  this->log_normalising_constant_ratio = 0.0;
}

void Particles::push_back(Parameters &&parameters_in,
                          Factors* factors_in,
                          const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                          const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in)
{
  
  MoveOutput* single_particle = new SinglePointMoveOutput(std::move(parameters_in),
                                                          factors_in,
                                                          proposals_to_transform_for_in,
                                                          proposals_to_find_gradient_for_in);
  this->particles.emplace_back(single_particle);
}

void Particles::push_back(Particle &&particle_in)
{
  MoveOutput* single_particle = new SinglePointMoveOutput(std::move(particle_in));
  this->particles.emplace_back(single_particle);
}

void Particles::push_back(const Parameters &parameters_in,
                          Factors* factors_in,
                          const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                          const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in)
{
  MoveOutput* single_particle = new SinglePointMoveOutput(parameters_in,
                                                          factors_in,
                                                          proposals_to_transform_for_in,
                                                          proposals_to_find_gradient_for_in);
  this->particles.emplace_back(single_particle);
}

void Particles::push_back(const Particle &particle_in)
{
  MoveOutput* single_particle = new SinglePointMoveOutput(particle_in);
  this->particles.emplace_back(single_particle);
}

void Particles::push_back(MoveOutput* move_output_in)
{
  this->particles.emplace_back(move_output_in);
}

Particle* Particles::add_particle()
{
  MoveOutput* single_particle = new SinglePointMoveOutput();
  this->particles.emplace_back(single_particle);
  return &this->particles.back()->back();
}

void Particles::simulate_resampling_variables(RandomNumberGenerator &rng)
{
  for (arma::colvec::iterator i = this->resampling_variables.begin();
       i!=this->resampling_variables.end();
       ++i)
  {
    (*i) = runif(rng);
  }
}

void Particles::make_copy(const Particles &another)
{
  this->particles.resize(0);
  this->particles.reserve(another.particles.size());
  for (auto i=another.particles.begin();
       i!=another.particles.end();
       ++i)
  {
    if (*i!=NULL)
      this->particles.emplace_back((*i)->duplicate());
    else
      this->particles.emplace_back(nullptr);
  }
  
  this->resampling_variables = another.resampling_variables;
  this->ancestor_variables = another.ancestor_variables;
  this->unnormalised_log_weights = another.unnormalised_log_weights;
  this->normalised_log_weights = another.normalised_log_weights;
  this->previous_normalised_log_weights = another.previous_normalised_log_weights;
  this->incremental_log_weights = another.incremental_log_weights;
  this->lookahead_log_values = another.lookahead_log_values;
  this->log_normalising_constant_ratio = another.log_normalising_constant_ratio;
  this->resampled_flag = another.resampled_flag;
  this->chains = another.chains;
  this->factors_handed_over = another.factors_handed_over;
  this->schedule_parameters = another.schedule_parameters;
  this->ess = another.ess;
  this->cess = another.cess;
  this->raw_pareto_k = another.raw_pareto_k;
  this->resampling_decision = another.resampling_decision;
  this->adaptation_log_weights = another.adaptation_log_weights;
  this->subspace_names = another.subspace_names;
  this->subspace_dimensions = another.subspace_dimensions;
  this->subspace_median_ess = another.subspace_median_ess;
  this->final_states_only = another.final_states_only;
  this->clear_flat();
  this->flat = another.flat;
  this->flat_size = another.flat_size;
  this->flat_points = another.flat_points;
  this->flat_final_points = another.flat_final_points;
  this->flat_output_lengths = another.flat_output_lengths;
  this->flat_records_from_summaries = another.flat_records_from_summaries;
  this->flat_incremental_log_weights = another.flat_incremental_log_weights;
  this->flat_signs = another.flat_signs;
  this->flat_factor_variables.reserve(another.flat_factor_variables.size());
  for (auto i=another.flat_factor_variables.begin(); i!=another.flat_factor_variables.end(); ++i)
  {
    std::unique_ptr<FactorVariables> copy((*i)->duplicate());
    copy->set_particle(NULL);
    this->flat_factor_variables.push_back(std::move(copy));
  }
  if (another.flat_record_writer!=NULL)
  {
    this->flat_record_writer.reset(another.flat_record_writer->duplicate());
    this->flat_record_writer->set_particle(NULL);
  }
  if (another.flat)
  {
    // a flat generation's summaries are its data (no particles to extract
    // them from again)
    this->adaptive_summaries = another.adaptive_summaries;
    this->adaptive_previous_targets = another.adaptive_previous_targets;
    this->adaptive_summary_index = another.adaptive_summary_index;
    this->adaptive_summary_state = another.adaptive_summary_state;
    this->adaptive_summaries_used = another.adaptive_summaries_used;
    this->last_trial_schedule = another.last_trial_schedule.deep_copy();
    if (another.flat_summary_evaluator!=NULL)
    {
      this->flat_summary_evaluator.reset(another.flat_summary_evaluator->duplicate());
      this->flat_summary_evaluator->set_particle(NULL);
    }
    this->adaptive_summary_evaluator = this->flat_summary_evaluator.get();
  }
}

void Particles::make_copy(Particles &&another)
{
  this->spare = std::move(another.spare);
  another.spare.clear();
  this->particles.resize(0);
  this->particles.reserve(another.particles.size());
  this->particles = std::move(another.particles);
  
  this->resampling_variables = std::move(another.resampling_variables);
  this->ancestor_variables = std::move(another.ancestor_variables);
  this->unnormalised_log_weights = std::move(another.unnormalised_log_weights);
  this->normalised_log_weights = std::move(another.normalised_log_weights);
  this->previous_normalised_log_weights = std::move(another.previous_normalised_log_weights);
  this->incremental_log_weights = std::move(another.incremental_log_weights);
  this->lookahead_log_values = std::move(another.lookahead_log_values);
  this->log_normalising_constant_ratio = std::move(another.log_normalising_constant_ratio);
  this->resampled_flag = std::move(another.resampled_flag);
  this->chains = another.chains;
  this->factors_handed_over = another.factors_handed_over;
  this->schedule_parameters = std::move(another.schedule_parameters);
  this->ess = std::move(another.ess);
  this->cess = std::move(another.cess);
  this->raw_pareto_k = another.raw_pareto_k;
  this->resampling_decision = another.resampling_decision;
  this->adaptation_log_weights = another.adaptation_log_weights;
  this->subspace_names = std::move(another.subspace_names);
  this->subspace_dimensions = std::move(another.subspace_dimensions);
  this->subspace_median_ess = std::move(another.subspace_median_ess);
  this->final_states_only = another.final_states_only;
  
  another.particles.clear();
  another.resampling_variables = arma::colvec();
  another.ancestor_variables = std::vector<size_t>();
  another.unnormalised_log_weights = arma::colvec();
  another.normalised_log_weights = arma::colvec();
  another.previous_normalised_log_weights = arma::colvec();
  another.incremental_log_weights = arma::colvec();
  another.log_normalising_constant_ratio = 0.0;
  another.resampled_flag = false;
  another.chains = 0;
  another.factors_handed_over = false;
  another.schedule_parameters = Parameters();
  another.ess = 0.0;
  another.cess = arma::datum::nan;
  this->clear_flat();
  this->flat = another.flat;
  this->flat_size = another.flat_size;
  this->flat_points = std::move(another.flat_points);
  this->flat_final_points = std::move(another.flat_final_points);
  this->flat_output_lengths = std::move(another.flat_output_lengths);
  this->flat_records_from_summaries = another.flat_records_from_summaries;
  this->flat_incremental_log_weights = std::move(another.flat_incremental_log_weights);
  this->flat_signs = std::move(another.flat_signs);
  this->flat_factor_variables = std::move(another.flat_factor_variables);
  this->flat_record_writer = std::move(another.flat_record_writer);
  another.flat_factor_variables.clear();
  if (another.flat)
  {
    this->adaptive_summaries = std::move(another.adaptive_summaries);
    this->adaptive_previous_targets = std::move(another.adaptive_previous_targets);
    this->adaptive_summary_index = another.adaptive_summary_index;
    this->adaptive_summary_state = another.adaptive_summary_state;
    this->adaptive_summaries_used = another.adaptive_summaries_used;
    this->last_trial_schedule = std::move(another.last_trial_schedule);
    this->flat_summary_evaluator = std::move(another.flat_summary_evaluator);
    this->adaptive_summary_evaluator = this->flat_summary_evaluator.get();
  }
  another.clear_flat();
}

static void stop_if_flat(bool flat)
{
  if (flat)
    Rcpp::stop("Particles: this generation is stored flat (as numbers); its particles cannot be accessed one by one.");
}

MoveOutput* Particles::operator[](const size_t &i)
{
  stop_if_flat(this->flat);
  return(this->particles[i].get());
}

MoveOutput* Particles::operator[](const size_t &i) const
{
  stop_if_flat(this->flat);
  return(this->particles[i].get());
}

MoveOutput* Particles::back()
{
  stop_if_flat(this->flat);
  return this->particles.back().get();
}

MoveOutput* Particles::back() const
{
  stop_if_flat(this->flat);
  return this->particles.back().get();
}

size_t Particles::size() const
{
  if (this->flat)
    return this->flat_size;
  return(this->particles.size());
}

void Particles::resample(ResamplingScheme scheme)
{
  // (stratified: the original routine, so its runs are unchanged to the bit)
  if (scheme == ResamplingScheme::stratified)
  {
    this->ancestor_variables = stratified_resample(this->normalised_log_weights,
                                                   this->resampling_variables);
    return;
  }
  // (C366) the other schemes from the same uniforms
  arma::colvec W = arma::exp(this->normalised_log_weights - log_sum_exp(this->normalised_log_weights));
  W = W/arma::accu(W);
  this->ancestor_variables = resample_ancestors(scheme, W, this->resampling_variables, W.n_elem);
}

void Particles::keep_only_final_states()
{
  if (!this->final_states_only)
    return;
  this->final_states_only = false;
  // (a flat generation's chains store only their final states)
  for (auto &p : this->particles)
    if (p != NULL)
      p->keep_only_final_state();
}

arma::rowvec Particles::get_output_lengths() const
{
  arma::rowvec output_lengths(this->size());
  if (this->flat)
  {
    if (this->flat_output_lengths.size() == this->size())
    {
      for (size_t i=0; i<this->flat_output_lengths.size(); ++i)
        output_lengths[i] = this->flat_output_lengths[i];
    }
    else
    {
      // one point per particle
      output_lengths.fill(1.0);
    }
    return output_lengths;
  }
  
  for (size_t i=0; i<this->particles.size(); ++i)
  {
    output_lengths[i] = this->particles[i]->length();
  }
  
  return output_lengths;
}

void Particles::initialise_weights()
{
  this->log_normalising_constant_ratio = 0.0;
  this->previous_normalised_log_weights = arma::colvec(this->size());
  this->previous_normalised_log_weights.fill(-log(double(this->size())));
}

void Particles::update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights)
{
  
  if ( (latest_unnormalised_log_incremental_weights.size()>0) && (this->normalised_log_weights.size()>0) && (latest_unnormalised_log_incremental_weights.size()==this->normalised_log_weights.size()) )
    this->unnormalised_log_weights = this->previous_normalised_log_weights + latest_unnormalised_log_incremental_weights;
  else
    Rcpp::stop("SMCOutput::update_unnormalised_log_weights: weights have the wrong length.");

  this->incremental_log_weights = std::move(latest_unnormalised_log_incremental_weights);
  // (C570) a NaN target is zero density: weight -inf, counted for a warning
  replace_nan_weights(this->unnormalised_log_weights, this->incremental_log_weights, this->previous_normalised_log_weights);

  // Set each particle to know what its probability was last time it was evaluated at the most recent target.
  
  //this->most_recent_log_ratio_estimator =

}

double Particles::calculate_log_normalising_constant()
{
  this->log_normalising_constant_ratio = log_sum_exp(this->unnormalised_log_weights);
  if (this->log_normalising_constant_ratio==-arma::datum::inf)
    this->ess = 0.0;
  else
    this->ess = exp(2.0*this->log_normalising_constant_ratio - log_sum_exp(2.0*this->unnormalised_log_weights));
  return this->log_normalising_constant_ratio;
}

// (dev/algorithms/smc.md OA1) the conditional ESS (Zhou, Johansen & Aston) of
// this generation's reweighting, as the cess(…) criterion computes it, here
// with the previous weights' own sum (they are normalised, so log g0 is about
// 0): log N + 2 log g1 - log g0 - log g2, gi = sum W g^i. All incremental
// weights zero: 0. Called only where it is wanted (an SMC with MCMC moves,
// once per generation), not with every normalising constant.
void Particles::calculate_cess()
{
  this->cess = arma::datum::nan;
  const arma::uword n = this->incremental_log_weights.n_elem;
  if ((n > 0) && (this->previous_normalised_log_weights.n_elem == n))
  {
    const double log_g0 = log_sum_exp(this->previous_normalised_log_weights);
    const double log_g1 = log_sum_exp(this->previous_normalised_log_weights + this->incremental_log_weights);
    if (log_g1 == -arma::datum::inf)
      this->cess = 0.0;
    else
    {
      const double log_g2 = log_sum_exp(this->previous_normalised_log_weights + 2.0*this->incremental_log_weights);
      this->cess = exp(log(double(n)) + 2.0*log_g1 - log_g0 - log_g2);
    }
  }
}

void Particles::normalise_weights()
{
  this->normalised_log_weights = this->unnormalised_log_weights - this->log_normalising_constant_ratio;
}

arma::mat Particles::get_most_recent_matrix_particles(const std::vector<std::string> &variables) const
{
  if (this->flat)
    return this->flat_points.matrix_of(variables);
  if (this->particles.size()==0)
    return arma::mat(0,0);
  
  arma::rowvec first_vector = this->particles.front()->back().get_rowvec(variables);
  
  arma::mat output(this->particles.size(),first_vector.n_rows);
  output.row(0) = first_vector;
  for (size_t i=1; i<this->particles.size(); ++i)
  {
    output.row(i) = this->particles[i]->back().get_rowvec(variables);
  }
  return output;
}

void Particles::close_ofstreams()
{
  if (this->flat_record_writer!=NULL)
    this->flat_record_writer->close_ofstreams();
  for (size_t i=0; i<this->flat_factor_variables.size(); ++i)
    this->flat_factor_variables[i]->close_ofstreams();
  for (size_t i=0; i<this->particles.size(); ++i)
  {
    this->particles[i]->close_ofstreams();
  }
}

void Particles::set_previous_target_evaluated_to_target_evaluated()
{
  for (auto i = this->particles.begin();
       i != this->particles.end();
       ++i)
  {
    (*i)->back().previous_target_evaluated = (*i)->back().target_evaluated;
  }
}

void Particles::subsample_set_previous_target_evaluated_to_target_evaluated()
{
  for (auto i = this->particles.begin();
       i != this->particles.end();
       ++i)
  {
    (*i)->back().subsample_previous_target_evaluated = (*i)->back().subsample_target_evaluated;
  }
}

std::ostream& operator<<(std::ostream& os, const Particles &p)
{

  return os;
}
}
