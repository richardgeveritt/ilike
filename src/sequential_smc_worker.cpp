#include "sequential_smc_worker.h"
#include "particle_simulator.h"
#include "smc.h"
#include "likelihood_estimator_output.h"
#include "utils.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "index.h"
#include "vector_index.h"
#include "factors.h"
#include "factor_variables.h"
#include "chunk_parallel.h"

namespace ilike
{
//Default constructor.
SequentialSMCWorker::SequentialSMCWorker()
:SMCWorker()
{
}

SequentialSMCWorker::SequentialSMCWorker(SMC* the_smc_in)
:SMCWorker(the_smc_in)
{
  this->log_unnormalised_incremental_weights = std::vector<double>(this->get_number_of_particles());
}

//Copy constructor for the SequentialSMCWorker class.
SequentialSMCWorker::SequentialSMCWorker(const SequentialSMCWorker &another)
:SMCWorker(another)
{
  this->make_copy(another);
}

//Destructor for the SequentialSMCWorker class.
SequentialSMCWorker::~SequentialSMCWorker()
{
}

void SequentialSMCWorker::operator=(const SequentialSMCWorker &another)
{
  if(this == &another){ //if a==a
    return;
  }

  SMCWorker::operator=(another);
  this->make_copy(another);
}

SMCWorker* SequentialSMCWorker::duplicate() const
{
  return( new SequentialSMCWorker(*this));
}

void SequentialSMCWorker::make_copy(const SequentialSMCWorker &another)
{
  this->log_unnormalised_incremental_weights = another.log_unnormalised_incremental_weights;
}

arma::colvec SequentialSMCWorker::get_unnormalised_log_incremental_weights() const
{
  return this->log_unnormalised_incremental_weights;
}

void SequentialSMCWorker::set_unnormalised_log_incremental_weights(const arma::colvec &weights)
{
  this->log_unnormalised_incremental_weights = weights;
}

void SequentialSMCWorker::specific_simulate(Particles* next_particles)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  // (MIS-1) a proposal drawing by position (a mixture's labels): its labels
  // for this generation first; asked once per generation
  const bool by_position = this->the_smc->particle_simulator->draws_by_position();
  if (by_position)
    this->the_smc->particle_simulator->prepare_positions(this->get_seed(), this->get_number_of_particles());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    // (DA3) a stream per point
    if (this->the_smc->has_per_point_streams())
      local_rng.seed(this->get_seed() + i);
    if (by_position)
      next_particles->push_back(this->the_smc->particle_simulator->simulate_at(i, local_rng,
                                                                               this->the_smc->factors.get(),
                                                                               &this->the_smc->proposals_to_transform_for,
                                                                               &this->the_smc->proposals_to_find_gradient_for,
                                                                               this->the_smc->sequencer.schedule_parameters));
    else
    next_particles->push_back(this->the_smc->particle_simulator->simulate(local_rng,
                                                                          this->the_smc->factors.get(),
                                                                          &this->the_smc->proposals_to_transform_for,
                                                                          &this->the_smc->proposals_to_find_gradient_for,
                                                                          this->the_smc->sequencer.schedule_parameters));
    
    if (this->the_smc->proposal_is_evaluated==true)
    {
      next_particles->back()->back().previous_target_evaluated = this->the_smc->particle_simulator->evaluate(next_particles->back()->back());
    }
    
  }

}

void SequentialSMCWorker::specific_simulate(Particles* next_particles,
                                            const Parameters &conditioned_on_parameters)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  // (MIS-1) as above
  const bool by_position = this->the_smc->particle_simulator->draws_by_position();
  if (by_position)
    this->the_smc->particle_simulator->prepare_positions(this->get_seed(), this->get_number_of_particles());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    // (DA3) a stream per point
    if (this->the_smc->has_per_point_streams())
      local_rng.seed(this->get_seed() + i);
    if (by_position)
      next_particles->push_back(this->the_smc->particle_simulator->simulate_at(i, local_rng,
                                                                               this->the_smc->factors.get(),
                                                                               &this->the_smc->proposals_to_transform_for,
                                                                               &this->the_smc->proposals_to_find_gradient_for,
                                                                               conditioned_on_parameters,
                                                                               this->the_smc->sequencer.schedule_parameters));
    else
    next_particles->push_back(this->the_smc->particle_simulator->simulate(local_rng,
                                                                          this->the_smc->factors.get(),
                                                                          &this->the_smc->proposals_to_transform_for,
                                                                          &this->the_smc->proposals_to_find_gradient_for,
                                                                          conditioned_on_parameters,
                                                                          this->the_smc->sequencer.schedule_parameters));
    
    if (this->the_smc->proposal_is_evaluated==true)
    {
      next_particles->back()->back().previous_target_evaluated = this->the_smc->particle_simulator->evaluate(next_particles->back()->back());
    }
    
  }

}

void SequentialSMCWorker::subsample_specific_simulate(Particles* next_particles)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    next_particles->push_back(this->the_smc->particle_simulator->subsample_simulate(local_rng,
                                                                                    this->the_smc->factors.get(),
                                                                                    &this->the_smc->proposals_to_transform_for,
                                                                                    &this->the_smc->proposals_to_find_gradient_for,
                                                                                    this->the_smc->sequencer.schedule_parameters));
    
    if (this->the_smc->proposal_is_evaluated==true)
    {
      next_particles->back()->back().previous_target_evaluated = this->the_smc->particle_simulator->subsample_evaluate(next_particles->back()->back());
    }
    
  }

}

void SequentialSMCWorker::subsample_specific_simulate(Particles* next_particles,
                                                      const Parameters &conditioned_on_parameters)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    next_particles->push_back(this->the_smc->particle_simulator->subsample_simulate(local_rng,
                                                                                    this->the_smc->factors.get(),
                                                                                    &this->the_smc->proposals_to_transform_for,
                                                                                    &this->the_smc->proposals_to_find_gradient_for,
                                                                                    conditioned_on_parameters,
                                                                                    this->the_smc->sequencer.schedule_parameters));
    
    if (this->the_smc->proposal_is_evaluated==true)
    {
      next_particles->back()->back().previous_target_evaluated = this->the_smc->particle_simulator->subsample_evaluate(next_particles->back()->back());
    }
    
  }

}

void SequentialSMCWorker::weight(const Index* index,
                                 Particles &current_particles)
{

  // Set up likelihood estimators with all particles.
  //for (std::vector< std::vector<LikelihoodEstimatorOutput*> >::const_iterator l = this->likelihood_estimator_outputs.begin();
  //     l!=this->likelihood_estimator_outputs.end();
  //     ++l)
  //{
  //  // Set up each estimator.
  //  // Not done yet.
  //}
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_likelihoods(index) - current_particles[i]->back().previous_target_evaluated;
  }

}

void SequentialSMCWorker::pf_initial_weight(Particles &current_particles)
{
  VectorIndex index(0);
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_likelihoods(&index) - current_particles[i]->back().previous_target_evaluated;
  }
}

void SequentialSMCWorker::subsample_weight(const Index* index,
                                           Particles &current_particles)
{

  // Set up likelihood estimators with all particles.
  //for (std::vector< std::vector<LikelihoodEstimatorOutput*> >::const_iterator l = this->likelihood_estimator_outputs.begin();
  //     l!=this->likelihood_estimator_outputs.end();
  //     ++l)
  //{
  //  // Set up each estimator.
  //  // Not done yet.
  //}
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_likelihoods(index) - current_particles[i]->back().subsample_previous_target_evaluated;
  }

}

void SequentialSMCWorker::subsample_pf_initial_weight(Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    VectorIndex index(0);
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_likelihoods(&index) - current_particles[i]->back().previous_target_evaluated;
  }
}

void SequentialSMCWorker::smcfixed_weight(const Index* index,
                                          Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    current_particles[i]->back().evaluate_smcfixed_part_of_likelihoods(index);
  }
}

void SequentialSMCWorker::smcadaptive_given_smcfixed_weight(const Index* index,
                                                            Particles &current_particles)
{
  size_t n = this->get_number_of_particles();
  auto weigh = [&](size_t i)
  {
    double a = current_particles[i]->back().evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
    double b = current_particles[i]->back().previous_target_evaluated;
    
    if (a==-arma::datum::inf)
    {
      this->log_unnormalised_incremental_weights[i] = -arma::datum::inf;
    }
    else
    {
      this->log_unnormalised_incremental_weights[i] = a - b;
    }
  };
  // (C2020) with parallel = TRUE, chunks of grain_size particles in parallel
  // threads, when the factors' SMC-adaptive parts draw nothing and change
  // nothing shared (reweights_in_parallel): each particle's weight is then
  // the sequential one, whatever the threads
  const SMC* smc = this->the_smc;
  if (smc->parallel && (n > 1) && (smc->factors != NULL) && smc->factors->reweights_in_parallel())
  {
    const size_t B = ((smc->chunk_size == 0) || (smc->chunk_size > n)) ? n : smc->chunk_size;
    const size_t K = (n + B - 1)/B;
    run_chunk_groups(0, K, true, smc->number_of_threads,
                     [&](size_t group, size_t first_chunk, size_t end_chunk)
                     {
                       for (size_t i = first_chunk*B; i < std::min(n, end_chunk*B); ++i)
                         weigh(i);
                     });
    return;
  }
  for (size_t i = 0; i < n; ++i)
    weigh(i);
}

void SequentialSMCWorker::smcadaptive_given_smcfixed_evaluate_target(const Index* index,
                                                                     Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
    
  }
}

void SequentialSMCWorker::marginal_weight(const Index* index,
                                          Particles &current_particles,
                                          Particles &previous_particles,
                                          ProposalKernel* proposal_kernel)
{
  arma::colvec terms(this->get_number_of_particles());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    // If proposal is Gaussian, might be able to use the fast Gauss transform in low-dim
    for (size_t j = 0; j < this->get_number_of_particles(); ++j)
    {
      terms[j] = current_particles.previous_normalised_log_weights[j] + proposal_kernel->evaluate_kernel(current_particles[i]->back(),
                                                                                                         previous_particles[previous_particles.ancestor_variables[j]]->back());
    }
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_likelihoods(index) - log_sum_exp(terms);
    
  }
}

void SequentialSMCWorker::generic_weight(const Index* index,
                                         Particles &current_particles,
                                         Particles &previous_particles,
                                         ProposalKernel* proposal_kernel,
                                         ProposalKernel* L_kernel)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_likelihoods(index)
    + L_kernel->evaluate_kernel(previous_particles[previous_particles.ancestor_variables[i]]->back(),
                                current_particles[i]->back())
    - previous_particles[previous_particles.ancestor_variables[i]]->back().target_evaluated
    - proposal_kernel->evaluate_kernel(current_particles[i]->back(),
                                       previous_particles[previous_particles.ancestor_variables[i]]->back());
    
  }
}

void SequentialSMCWorker::pf_weight(const Index* index,
                                    Particles &current_particles,
                                    Particles &previous_particles,
                                    ProposalKernel* proposal_kernel)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().evaluate_likelihoods(index);
    if (proposal_kernel!=NULL)
      this->log_unnormalised_incremental_weights[i] = this->log_unnormalised_incremental_weights[i] - proposal_kernel->evaluate_kernel(current_particles[i]->back(),
                                                                                                                                       previous_particles[previous_particles.ancestor_variables[i]]->back());
    
  }
}

void SequentialSMCWorker::specific_move(Particles* next_particles,
                                        const Particles* current_particles)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  
  const bool skip_reference = this->the_smc->skips_reference_move();
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    // (dev/engine.md SS-Q2, item 4) a conditional run's particle 0 is
    // replaced by the reference point after the moves: copied, not moved
    if (skip_reference && (i == 0))
    {
      const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[0]]->back();
      next_particles->push_back(new SinglePointMoveOutput(Particle(ancestor)));
      next_particles->back()->back().previous_self = &ancestor;
      continue;
    }
    // (L1) a particle's own tuning (esjd in a run given conditioned
    // parameters), and the score of its jump; the same random numbers
    ParticleTuning* tuning = this->the_smc->tuning_of(i);
    if (tuning != NULL)
    {
      const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[i]]->back();
      Particle start = ancestor;
      start.tuning = tuning;
      next_particles->push_back(this->the_smc->move(local_rng, start));
      this->the_smc->score_tuning(i, ancestor.parameters, next_particles->back()->back().parameters);
      next_particles->back()->back().tuning = NULL;
      next_particles->back()->back().previous_self = &ancestor;
      continue;
    }
    MoveOutput* spare = next_particles->take_spare();
    if (spare!=NULL)
      next_particles->push_back(this->the_smc->move_reusing(local_rng,
                                                            (*current_particles)[current_particles->ancestor_variables[i]]->back(),
                                                            spare));
    else
      next_particles->push_back(this->the_smc->move(local_rng,
                                                    (*current_particles)[current_particles->ancestor_variables[i]]->back()));
    next_particles->back()->back().previous_self = &(*current_particles)[current_particles->ancestor_variables[i]]->back();
    
  }
  
}

void SequentialSMCWorker::subsample_specific_move(Particles* next_particles,
                                                  const Particles* current_particles)
{
  RandomNumberGenerator local_rng(*this->get_rng());
  local_rng.seed(this->get_seed());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    next_particles->push_back(this->the_smc->subsample_move(local_rng,
                                                            (*current_particles)[current_particles->ancestor_variables[i]]->back()));
    next_particles->back()->back().previous_self = &(*current_particles)[current_particles->ancestor_variables[i]]->back();
  }
  
}

void SequentialSMCWorker::subsample_smcfixed_weight(const Index* index,
                                                    Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    current_particles[i]->back().subsample_evaluate_smcfixed_part_of_likelihoods(index);
  }
}

void SequentialSMCWorker::subsample_smcadaptive_given_smcfixed_weight(const Index* index,
                                                                      Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(index) - current_particles[i]->back().subsample_previous_target_evaluated;
    
  }
}

void SequentialSMCWorker::subsample_smcadaptive_given_smcfixed_evaluate_target(const Index* index,
                                                                               Particles &current_particles)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
    
  }
}

void SequentialSMCWorker::subsample_marginal_weight(const Index* index,
                                                    Particles &current_particles,
                                                    Particles &previous_particles,
                                                    ProposalKernel* proposal_kernel)
{
  arma::colvec terms(this->get_number_of_particles());
  
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    // If proposal is Gaussian, might be able to use the fast Gauss transform in low-dim
    for (size_t j = 0; j < this->get_number_of_particles(); ++j)
    {
      terms[j] = current_particles.previous_normalised_log_weights[j] + proposal_kernel->evaluate_kernel(current_particles[i]->back(),
                                                                                                         previous_particles[previous_particles.ancestor_variables[j]]->back());
    }
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_likelihoods(index) - log_sum_exp(terms);
    
  }
}

void SequentialSMCWorker::subsample_generic_weight(const Index* index,
                                                   Particles &current_particles,
                                                   Particles &previous_particles,
                                                   ProposalKernel* proposal_kernel,
                                                   ProposalKernel* L_kernel)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_likelihoods(index)
    + L_kernel->subsample_evaluate_kernel(previous_particles[previous_particles.ancestor_variables[i]]->back(),
                                          current_particles[i]->back())
    - previous_particles[previous_particles.ancestor_variables[i]]->back().subsample_target_evaluated
    - proposal_kernel->subsample_evaluate_kernel(current_particles[i]->back(),
                                                 previous_particles[previous_particles.ancestor_variables[i]]->back());
    
  }
}

void SequentialSMCWorker::subsample_pf_weight(const Index* index,
                                              Particles &current_particles,
                                              Particles &previous_particles,
                                              ProposalKernel* proposal_kernel)
{
  for (size_t i = 0; i < this->get_number_of_particles(); ++i)
  {
    
    this->log_unnormalised_incremental_weights[i] = current_particles[i]->back().subsample_evaluate_likelihoods(index);
    if (proposal_kernel!=NULL)
      this->log_unnormalised_incremental_weights[i] = this->log_unnormalised_incremental_weights[i] - proposal_kernel->subsample_evaluate_kernel(current_particles[i]->back(),
                                                                                                                                                 previous_particles[previous_particles.ancestor_variables[i]]->back());
    
  }
}

// Set up likelihood estimators with all particles.
//for (std::vector< std::vector<LikelihoodEstimatorOutput*> >::const_iterator l = this->likelihood_estimator_outputs.begin();
//     l!=this->likelihood_estimator_outputs.end();
//     ++l)
//{
//  // Set up each estimator.
//  // Not done yet.
//}

}
