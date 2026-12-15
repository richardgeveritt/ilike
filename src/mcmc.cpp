#include "mcmc.h"
#include "chunk_parallel.h"
#include "mcmc_termination.h"
#include "iterations_mcmc_termination.h"
#include "move_output.h"
#include "standard_mcmc_output.h"
#include "mcmc_adaptor.h"
#include "stochastic_scan_mcmc.h"
#include "deterministic_scan_mcmc.h"
#include "index.h"
#include "vector_index.h"
#include "factor_variables.h"
#include <algorithm>

namespace ilike
{
MCMC::MCMC()
:Kernel()
{
  this->termination.reset();
  this->cut_index.reset();
  this->index_with_cut.reset();
  this->check_factor_index = false;
}

MCMC::MCMC(size_t number_of_iterations_in)
:Kernel()
{
  this->termination.reset(new IterationsMCMCTermination(number_of_iterations_in));
  this->cut_index.reset();
  this->index_with_cut.reset();
  this->check_factor_index = false;
}

MCMC::MCMC(MCMCTermination* termination_in)
:Kernel()
{
  this->termination.reset(termination_in);
  this->cut_index.reset();
  this->index_with_cut.reset();
  this->check_factor_index = false;
}

MCMC::~MCMC()
{
  this->termination.reset();
  this->cut_index.reset();
  this->index_with_cut.reset();
  
}

MCMC::MCMC(const MCMC &another)
:Kernel(another)
{
  this->make_copy(another);
}

void MCMC::operator=(const MCMC &another)
{
  if(this == &another)
    return;
  
  this->termination.reset();

  this->cut_index.reset();
  this->index_with_cut.reset();
  Kernel::operator=(another);
  this->make_copy(another);
}

void MCMC::make_copy(const MCMC &another)
{
  this->thin = another.thin;
  this->burn_in = another.burn_in;
  this->store_iterations = another.store_iterations;
  if (another.termination!=NULL)
    this->termination.reset(another.termination->duplicate());
  else
    this->termination.reset();
  
  if (another.cut_index!=NULL)
    this->cut_index.reset(another.cut_index->duplicate());
  else
    this->cut_index.reset();
  if (another.index_with_cut!=NULL)
    this->index_with_cut.reset(another.index_with_cut->duplicate());
  else
    this->index_with_cut.reset();
  this->check_factor_index = another.check_factor_index;
  this->move_label = another.move_label;
  this->acceptance = another.acceptance;
  this->factory = another.factory;
}

void MCMC::set_acceptance(const AcceptanceTest &test)
{
  std::string why;
  if (!test.is_metropolis() && !this->takes_acceptance_rule(test, why))
    Rcpp::stop("accept = " + test.name() + ": " + why + ".");
  this->acceptance = test;
}

void MCMC::set_bernoulli_factory(const std::shared_ptr<const BernoulliFactory> &factory_in)
{
  std::string why;
  if (this->acceptance.is_metropolis())
    Rcpp::stop("a bernoulli_factory factor is used by a move with Metropolis's acceptance rule, which no coin flips can "
               "simulate: give the move accept = barker or accept = portkey(beta = …), or leave the factor out of it (factors = […]).");
  if (!this->takes_acceptance_rule(AcceptanceTest(AcceptanceRule::portkey, 1.0), why))
    Rcpp::stop("a bernoulli_factory factor is used by a move whose accept step cannot flip its coins (" + why +
               "); it can be used by metropolis, metropolis_hastings and independent_mh moves.");
  this->factory = factory_in;
}

bool MCMC::reads_cached_factors() const
{
  return true;
}

void MCMC::set_check_factor_index(bool check, const std::string &label)
{
  this->check_factor_index = check;
  this->move_label = label;
}

void MCMC::check_carried_over_factors(const Particle &accepted_particle,
                                      const Index* move_index) const
{
  if ( (!this->check_factor_index) || (accepted_particle.factor_variables==NULL) )
    return;
  std::vector<size_t> changed = accepted_particle.factor_variables->find_changed_exact_factors(this->get_new_outputs_index(move_index));
  if (changed.size()>0)
  {
    std::string factors;
    for (size_t i=0; i<changed.size(); ++i)
      factors = factors + (i>0 ? ", " : "") + std::to_string(changed[i]+1);
    Rcpp::stop("check_factor_index: in " + this->move_label + ", factor(s) " + factors +
               " changed value when the move changed the parameters, so they do not cancel in its acceptance ratio. Add them to the factor index, or to the cut factor index to deliberately leave them out.");
  }
}

void MCMC::set_cut_index(const Index* cut_index_in)
{
  Rcpp::stop("MCMC::set_cut_index - cut factors are only available for Metropolis, Metropolis-Hastings and unadjusted moves.");
}

void MCMC::store_cut_index(const Index* cut_index_in)
{
  this->cut_index.reset();
  this->cut_index.reset((cut_index_in!=NULL) ? cut_index_in->duplicate() : NULL);
}

void MCMC::update_index_with_cut(const Index* move_index)
{
  if (this->index_with_cut!=NULL)
  {
    this->index_with_cut.reset();
    this->index_with_cut.reset();
  }
  if ( (this->cut_index==NULL) || (move_index==NULL) )
    return;
  std::vector<size_t> both(move_index->begin(), move_index->end());
  for (auto i=this->cut_index->begin(); i!=this->cut_index->end(); ++i)
  {
    if (std::find(both.begin(), both.end(), *i)==both.end())
      both.push_back(*i);
  }
  this->index_with_cut.reset(new VectorIndex(both));
}

const Index* MCMC::get_new_outputs_index(const Index* move_index) const
{
  if (this->index_with_cut!=NULL)
    return this->index_with_cut.get();
  else
    return move_index;
}

void MCMC::refresh_cut_factors(Particle &accepted_particle) const
{
  if (this->cut_index!=NULL)
    accepted_particle.evaluate_likelihoods(this->cut_index.get());
}

MoveOutput* MCMC::run(RandomNumberGenerator &rng,
                      const Particle &particle) const
{
  return this->run(rng, Particle(particle));
}

MoveOutput* MCMC::run(RandomNumberGenerator &rng,
                      Particle &&start) const
{
  StandardMCMCOutput* mcmc_output = this->initialise_mcmc_output();//new StandardMCMCOutput();
  // proposals are built here, reusing its objects (Stage 3 (a))
  Particle scratch;
  return this->run_chain(rng, std::move(start), mcmc_output, scratch);
}

MoveOutput* MCMC::run_reusing(RandomNumberGenerator &rng,
                              const Particle &particle,
                              MoveOutput* spare) const
{
  return this->run_reusing(rng, Particle(particle), spare);
}

MoveOutput* MCMC::run_reusing(RandomNumberGenerator &rng,
                              Particle &&start,
                              MoveOutput* spare) const
{
  StandardMCMCOutput* mcmc_output = dynamic_cast<StandardMCMCOutput*>(spare);
  Particle scratch;
  if ((mcmc_output == NULL) || this->adapts() || !mcmc_output->reset_for_new_chain(this, scratch))
  {
    delete spare;
    return this->run(rng, std::move(start));
  }
  return this->run_chain(rng, std::move(start), mcmc_output, scratch);
}

MoveOutput* MCMC::run_chain(RandomNumberGenerator &rng,
                            Particle &&current_particle,
                            StandardMCMCOutput* mcmc_output,
                            Particle &scratch) const
{
  mcmc_output->set_thin(this->thin);
  mcmc_output->set_burn_in(this->burn_in);
  bool adapting = this->adapts();
  if (adapting)
    mcmc_output->start_recording_adaptation();
  // per-iteration diagnostics (nuts; C212): one virtual call per chain for
  // other moves
  std::vector<std::string> diagnostics;
  this->diagnostic_names(diagnostics);
  std::vector<double> row(diagnostics.size(), 0.0);
  if (!diagnostics.empty())
    mcmc_output->start_recording_diagnostics(diagnostics);
  while (!mcmc_output->terminate(current_particle))
  {
    // In place: a rejected proposal no longer copies the current state.
    if (!diagnostics.empty())
    {
      MCMC* chain_mcmc = mcmc_output->get_mcmc();
      chain_mcmc->diagnostic_move_in_place(rng, current_particle, scratch, adapting, row.data());
      mcmc_output->note_diagnostics(row.data(), !chain_mcmc->warming_up());
    }
    else if (adapting)
      mcmc_output->get_mcmc()->adaptive_move_in_place(rng, current_particle, scratch);
    else
      mcmc_output->get_mcmc()->move_in_place(rng, current_particle, scratch);
    mcmc_output->increment_counter();
    if ((*mcmc_output->get_iteration_counter_pointer() % 1024) == 0)
      check_interrupt(); // in long chains (dev/plan.md 3.11)
    current_particle.tell_factors_to_forget_they_were_already_written_to_file();
    // Store the iteration compactly (its values and factor records), not a
    // copy of the particle; the state itself is handed over at the end.
    // (Not in an SMC's moves, which use only the final state: c5.)
    if (this->store_iterations || adapting || !diagnostics.empty())
      mcmc_output->record(current_particle);
  }
  if (adapting)
    mcmc_output->finish_adaptation();
  mcmc_output->set_current(std::move(current_particle));
  mcmc_output->reset_counter();
  return mcmc_output;
}

size_t MCMC::known_number_of_iterations() const
{
  if (this->termination==NULL)
    return 0;
  return this->termination->get_known_number_of_iterations();
}

void MCMC::set_thin(size_t thin_in)
{
  if (thin_in < 1)
    Rcpp::stop("MCMC: thin must be at least 1.");
  this->thin = thin_in;
}

void MCMC::move_in_place(RandomNumberGenerator &rng,
                         Particle &particle,
                         Particle &scratch) const
{
  this->move_in_place(rng, particle);
}

void MCMC::append_adaptation_state(std::vector<std::string> *names,
                                   std::vector<double> *values,
                                   bool final,
                                   const std::string &prefix) const
{
}

void MCMC::diagnostic_move_in_place(RandomNumberGenerator &rng,
                                    Particle &particle,
                                    Particle &scratch,
                                    bool adapting,
                                    double* row)
{
  Rcpp::stop("MCMC::diagnostic_move_in_place: this move records no diagnostics.");
}

void MCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                  Particle &particle,
                                  Particle &scratch)
{
  this->move_in_place(rng, particle, scratch);
  this->mcmc_adapt(particle, 0);
}

void MCMC::move_in_place(RandomNumberGenerator &rng,
                         Particle &particle) const
{
  particle = this->move(rng, particle);
}

MoveOutput* MCMC::subsample_run(RandomNumberGenerator &rng,
                                const Particle &particle) const

{
  StandardMCMCOutput* mcmc_output = this->initialise_mcmc_output();
  
  Particle current_particle = particle;
  Particle* old_pointer = &current_particle;
  while (!mcmc_output->terminate(current_particle))
  {
    current_particle = this->subsample_move(rng,
                                            current_particle);
    mcmc_output->increment_counter();
    if ((*mcmc_output->get_iteration_counter_pointer() % 1024) == 0)
      check_interrupt(); // in long chains (dev/plan.md 3.11)
    if (&current_particle==old_pointer)
    {
      current_particle.tell_factors_to_forget_they_were_already_written_to_file();
    }
    mcmc_output->push_back(current_particle);
    mcmc_output->mcmc_adapt();
  }
  mcmc_output->reset_counter();
  return mcmc_output;
}

void MCMC::mcmc_adapt(const Particle &current_particle,
                      size_t iteration_counter)
{
  this->specific_mcmc_adapt(current_particle,
                            iteration_counter);
  
}

MCMCTermination* MCMC::get_duplicated_termination() const
{
  return this->termination->duplicate();
}

// (A2) give each move of a cycle the cycle's moves (MCMC::link_kernel)
void link_cycle(const std::vector<std::unique_ptr<MCMC>> &moves)
{
  std::vector<const MCMC*> cycle;
  cycle.reserve(moves.size());
  for (const auto &m : moves)
    cycle.push_back(m.get());
  for (const auto &m : moves)
    if (m != NULL)
      m->link_kernel(cycle);
}

}
