#include "mcmc.h"
#include "smc_adaptor.h"
#include "proposal_kernel.h"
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
#include "accept_step.h"
#include "vector_factor_variables.h"
#include "annealed_likelihood_estimator_output.h"
#include "annealed_likelihood_estimator.h"
#include "fitted_surrogate_estimator.h"
#include "proposal_kernel.h"
#include "factors.h"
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
  this->store_final_only = another.store_final_only;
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
  this->tau_one = another.tau_one; // (UM-38)
  this->acceptance = another.acceptance;
  this->factory = another.factory;
  this->screens = another.screens;
  this->stages = another.stages;
  this->surrogate_index = another.surrogate_index;
  this->gradient_index = another.gradient_index;
  this->screen_pass = another.screen_pass;
  this->fit_along_chain = another.fit_along_chain;
  this->refresh_mode = another.refresh_mode;
  this->refresh_estimated_by_default = another.refresh_estimated_by_default;
  this->coupling = another.coupling;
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

void MCMC::set_acceptance_screens(const std::vector<std::vector<size_t>> &screens_in)
{
  std::string why;
  if (!this->takes_acceptance_stages(why))
    Rcpp::stop("screen = […]: " + why + "; screens are an option of metropolis, metropolis_hastings, independent_mh and exchange moves.");
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    Rcpp::stop("screen = […]: not available with bernoulli_factory factors or accept = portkey(…) in the same move.");
  this->screens = std::make_shared<const std::vector<std::vector<size_t>>>(screens_in);
  this->update_index_with_cut(this->index_for_stages());
}

void MCMC::set_gradient_factors(const std::vector<size_t> &factors)
{
  if (this->screens == NULL)
    Rcpp::stop("gradient = […] goes with screen = […].");
  if (factors.empty())
    this->gradient_index.reset();
  else
    this->gradient_index = std::make_shared<VectorIndex>(factors);
  this->apply_gradient_index();
}

void MCMC::set_screen_pass(const std::string &variable, size_t passing, bool reuse)
{
  if (this->screens == NULL)
    Rcpp::stop("smc_adapt = pass(" + variable + ", …) goes with screen = […].");
  ScreenPass setting;
  setting.variable = variable;
  setting.passing = passing;
  setting.reuse = reuse;
  this->screen_pass = std::make_shared<const ScreenPass>(setting);
}

const Index* MCMC::first_stage_factors() const
{
  return (this->stages != NULL) ? this->stages->new_factors(0) : NULL;
}

void MCMC::set_surrogate_index(const std::vector<size_t> &factors)
{
  if (factors.empty())
    this->surrogate_index.reset();
  else
    this->surrogate_index = std::make_shared<const VectorIndex>(factors);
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
  // (DA1) the stages: the screens, then the move's own index
  if ((this->screens!=NULL) && (move_index!=NULL))
    this->stages = std::make_shared<const AcceptanceStages>(*this->screens,
                                                            std::vector<size_t>(move_index->begin(), move_index->end()));
  if ( ((this->cut_index==NULL) && (this->stages==NULL)) || (move_index==NULL) )
    return;
  std::vector<size_t> both(move_index->begin(), move_index->end());
  if (this->cut_index!=NULL)
  {
    for (auto i=this->cut_index->begin(); i!=this->cut_index->end(); ++i)
    {
      if (std::find(both.begin(), both.end(), *i)==both.end())
        both.push_back(*i);
    }
  }
  // (DA1) the screens' factors outside the move's index: new outputs too
  // (fresh draws at the proposal, for an estimated surrogate)
  if (this->stages!=NULL)
  {
    for (size_t f : this->stages->screen_only_factors())
      if (std::find(both.begin(), both.end(), f)==both.end())
        both.push_back(f);
  }
  this->index_with_cut.reset(new VectorIndex(both));
}

void MCMC::factor_needs(std::vector<FactorNeed> &needs) const
{
  for (const ProposalKernel* proposal : this->get_proposals())
    if (proposal != NULL)
      proposal->factor_needs(needs);
}

const Index* MCMC::get_new_outputs_index(const Index* move_index) const
{
  if (this->index_with_cut!=NULL)
    return this->index_with_cut.get();
  else
    return move_index;
}

void MCMC::subsample_refresh_cut_factors(Particle &accepted_particle) const
{
  if (this->cut_index!=NULL)
    accepted_particle.subsample_evaluate_likelihoods(this->cut_index.get());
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
  // (C3190, AL-1) a spare that is not a chain (a plain particle: an SMC's
  // third generation is given its first, and a new run's second generation a
  // dropped run's that had no chains yet): its particle, with its factor
  // variables, is the chain's scratch, in which the proposals are made, as
  // after reset_for_new_chain; only the chain object is new
  if ((spare != NULL) && (mcmc_output == NULL) && !this->adapts())
  {
    scratch = std::move(spare->back());
    delete spare;
    return this->run_chain(rng, std::move(start), this->initialise_mcmc_output(), scratch);
  }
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
  // ((DA2) the surrogates of the moves' screens are evaluated by the sampler
  // in its first generation, not here: evaluating an estimate's output a
  // second time, as a filter's, does not give its value again)
  // (DA5b) surrogates fitted along the chain: each one's factor position,
  // estimator, and its records (the states' features and lik's values)
  struct FittedAlong
  {
    size_t position = 0;
    FittedSurrogateEstimator* estimator = NULL;
    std::vector<arma::colvec> rows;
    std::vector<double> values;
  };
  std::vector<FittedAlong> fitted;
  if (this->fit_along_chain && (this->surrogate_index != NULL))
  {
    const VectorFactorVariables* variables = dynamic_cast<const VectorFactorVariables*>(current_particle.factor_variables.get());
    for (auto f = this->surrogate_index->begin(); (variables != NULL) && (f != this->surrogate_index->end()); ++f)
    {
      const LikelihoodEstimatorOutput* output = variables->get_output(*f);
      LikelihoodEstimator* estimator = (output != NULL) ? output->get_likelihood_estimator() : NULL;
      if (const AnnealedLikelihoodEstimator* annealed = dynamic_cast<const AnnealedLikelihoodEstimator*>(estimator))
        estimator = annealed->get_annealed_estimator();
      if (FittedSurrogateEstimator* one = dynamic_cast<FittedSurrogateEstimator*>(estimator))
      {
        FittedAlong along;
        along.position = *f;
        along.estimator = one;
        fitted.push_back(along);
      }
    }
  }
  const size_t chain_burn_in = this->burn_in;
  auto fit_along = [&fitted, chain_burn_in](size_t iteration, Particle &particle)
  {
    const VectorFactorVariables* variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
    if (variables == NULL)
      return;
    const bool power_of_two = (iteration > 0) && ((iteration & (iteration - 1)) == 0);
    for (FittedAlong &along : fitted)
    {
      if ((chain_burn_in > 0) && (iteration > chain_burn_in))
        continue; // (frozen after burn-in: the stored chain's kernel is fixed)
      const LikelihoodEstimatorOutput* output = variables->get_output(along.estimator->get_target_factor());
      if (const AnnealedLikelihoodEstimatorOutput* annealed = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(output))
        output = annealed->get_annealed_output();
      if ((output != NULL) && std::isfinite(output->log_likelihood))
      {
        along.rows.push_back(along.estimator->features(particle.parameters));
        along.values.push_back(output->log_likelihood);
      }
      if (!power_of_two || along.rows.empty())
        continue;
      arma::mat feature_rows(along.rows.size(), along.rows[0].n_elem);
      for (size_t r = 0; r < along.rows.size(); ++r)
        feature_rows.row(r) = along.rows[r].t();
      if (along.estimator->refit(feature_rows, arma::colvec(along.values)) && (particle.factor_variables != NULL))
      {
        VectorIndex one(std::vector<size_t>(1, along.position));
        particle.factor_variables->evaluate_likelihoods(&one);
      }
    }
  };
  // (DA6, Q-DA6) the surrogates refreshed before each proposal: all of the
  // screens' with refresh = TRUE; by default in MCMC(), the estimated ones
  // (not those paired by common seeds); with refresh = FALSE, none (warned
  // if one is estimated, in MCMC())
  std::vector<size_t> refreshed;
  if ((this->stages != NULL) && (this->refresh_mode != 2 || this->refresh_estimated_by_default))
  {
    VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(current_particle.factor_variables.get());
    bool estimated_left = false;
    for (size_t f : this->stages->screen_only_factors())
    {
      const LikelihoodEstimator* estimator = (variables != NULL) && (variables->get_output(f) != NULL)
                                             ? variables->get_output(f)->get_likelihood_estimator() : NULL;
      const bool estimated = (estimator != NULL) && estimator->is_estimate();
      const bool paired = (estimator != NULL) && (estimator->seed_partner >= 0);
      if (this->refresh_mode == 1)
      {
        if (variables == NULL)
          Rcpp::stop("refresh = TRUE: not available with this model's factors.");
        if (paired)
          Rcpp::stop("refresh = TRUE: factor " + std::to_string(f + 1) + " shares its random numbers with another "
                     "(sbi(…, seeds = …)), so it cannot be drawn again on its own.");
        refreshed.push_back(f);
      }
      else if ((this->refresh_mode == 0) && this->refresh_estimated_by_default && estimated && !paired && (variables != NULL))
        refreshed.push_back(f);
      else if ((this->refresh_mode == 2) && this->refresh_estimated_by_default && estimated)
        estimated_left = true;
    }
    if (estimated_left)
      Rcpp::warning("screen = […] with refresh = FALSE: a surrogate that is an estimate can be 0 at the current point, and the "
                    "chain then never reaches such states, so it can target a reweighted posterior; leave refresh at its "
                    "default (TRUE for estimated surrogates) unless the surrogate is never 0.");
  }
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
    // (DA6) refresh = TRUE: the screens' surrogates drawn again at the
    // current point before the proposal
    if (!refreshed.empty())
    {
      VectorFactorVariables* variables = dynamic_cast<VectorFactorVariables*>(current_particle.factor_variables.get());
      for (size_t f : refreshed)
      {
        variables->replace_with_new_output(f, current_particle.parameters);
        VectorIndex one(std::vector<size_t>(1, f));
        variables->evaluate_likelihoods(&one);
      }
    }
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
    if (!fitted.empty())
      fit_along(*mcmc_output->get_iteration_counter_pointer(), current_particle);
    current_particle.tell_factors_to_forget_they_were_already_written_to_file();
    // Store the iteration compactly (its values and factor records), not a
    // copy of the particle; the state itself is handed over at the end.
    // (Not in an SMC's moves, which use only the final state: c5.)
    if ((this->store_iterations && !this->store_final_only) || adapting || !diagnostics.empty())
    {
      // (C1763) an unadjusted move leaves its factors' new outputs
      // unevaluated; a recorded state's must be evaluated, as the SMC's
      // in-place chains do (C538), or an inner algorithm's record (an
      // inner SMC that never ran) cannot be written
      mcmc_output->get_mcmc()->evaluate_unadjusted_factors(current_particle);
      mcmc_output->record(current_particle);
    }
  }
  // (WP) an SMC's chain whose output is its final state: that state alone
  if (this->store_iterations && this->store_final_only && !adapting && diagnostics.empty())
  {
    mcmc_output->get_mcmc()->evaluate_unadjusted_factors(current_particle); // (C1763)
    mcmc_output->record_final(current_particle);
  }
  if (adapting)
    mcmc_output->finish_adaptation();
  // (C2840) the chain's last dropped particle (a rejected proposal, or the
  // predecessor of an accepted one) is not used again: its inner runs leave
  // their objects for the next chain's first proposal, and the rest is freed
  // now
  if (scratch.factor_variables != NULL)
  {
    scratch.give_objects_for_reuse();
    scratch.factor_variables.reset();
  }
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

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-1, UM-2)

void MCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                 Particle &x,
                                 Particle &y,
                                 Particle &scratch_x,
                                 Particle &scratch_y) const
{
  std::string why;
  this->can_couple(why);
  Rcpp::stop("unbiased MCMC: a move cannot be coupled: " + why + ".");
}

// the same values of every variable that is not fixed
static bool parameters_equal(const Particle &x, const Particle &y)
{
  const std::vector<std::string> variables = x.parameters.get_nonfixed_vector_variables();
  for (const std::string &v : variables)
  {
    const arma::mat* found = y.parameters.find_vector(v);
    if (found == NULL)
      return false;
    const arma::mat &a = x.parameters[v];
    const arma::mat &b = *found;
    if ((a.n_rows != b.n_rows) || (a.n_cols != b.n_cols))
      return false;
    for (arma::uword i = 0; i < a.n_elem; ++i)
      if (a(i) != b(i))
        return false;
  }

  return true;
}

// (UM-8.4) EstimateStreams, declared in mcmc.h (shared with conditional_is's
// coupled step, UM-16)
EstimateStreams::EstimateStreams(const Particle &particle)
{
  if ((particle.factor_variables != NULL) && (particle.factor_variables->get_factors() != NULL) &&
      particle.factor_variables->get_factors()->any_estimate())
    particle.factor_variables->get_factors()->estimate_sources(this->generators, this->seeds, this->number_of_factors);
}

void EstimateStreams::fresh(RandomNumberGenerator &rng)
{
  if (this->empty())
    return;
  this->generator_seed = size_t(rng());
  this->counter = size_t(rng());
  this->repeat();
}

void EstimateStreams::repeat()
{
  for (RandomNumberGenerator* generator : this->generators)
    generator->seed(this->generator_seed);
  for (size_t* seed : this->seeds)
    *seed = this->counter;
}

void MCMC::coupled_step(RandomNumberGenerator &rng,
                        Particle &x,
                        Particle &y,
                        Particle &scratch_x,
                        Particle &scratch_y,
                        const ProposalKernel* proposal,
                        const Index* new_outputs_index,
                        const std::function<bool(RandomNumberGenerator&, AcceptUniforms&, const Particle&, Particle&)> &decide,
                        const std::function<void(Particle&)> &accept,
                        const Index* target_index) const
{
  CoupledProposals proposals;
  proposal->coupled_proposals(rng, x, y, this->coupling, proposals, target_index);
  // (UM-27.2) accept = maximal: each chain's uniform mapped by its ratio
  double ratio_x = 1.0, ratio_y = 1.0;
  if (this->coupling.maximal_accept)
    proposal->maximal_accept_ratios(x, y, proposals, ratio_x, ratio_y);
  // the decisions' own random numbers: one fresh stream for both chains
  const size_t decision_seed = size_t(rng());
  EstimateStreams estimates(x);
  estimates.fresh(rng);
  std::vector<double> shared;
  proposal->build_coupled(proposals, false, x, new_outputs_index, scratch_x);
  RandomNumberGenerator stream_x;
  stream_x.seed(decision_seed);
  AcceptUniforms uniforms_x(rng, &shared);
  if (this->coupling.maximal_accept)
    uniforms_x.set_maximal_accept(proposals.same, ratio_x);
  const bool accepted_x = decide(stream_x, uniforms_x, x, scratch_x);
  estimates.repeat();
  proposal->build_coupled(proposals, true, y, new_outputs_index, scratch_y);
  RandomNumberGenerator stream_y;
  stream_y.seed(decision_seed);
  AcceptUniforms uniforms_y(rng, &shared);
  if (this->coupling.maximal_accept)
    uniforms_y.set_maximal_accept(proposals.same, ratio_y);
  const bool accepted_y = decide(stream_y, uniforms_y, y, scratch_y);
  estimates.fresh(rng);
  // both chains accepted the same proposal: with the same random numbers their
  // estimates are equal; if not, an estimator draws from a source the coupling
  // cannot reach, and the chains could never meet
  if (proposals.same && accepted_x && accepted_y && !estimates.empty() && parameters_equal(scratch_x, scratch_y))
  {
    std::vector<size_t> all(estimates.number_of_factors);
    for (size_t k = 0; k < all.size(); ++k)
      all[k] = k;
    VectorIndex every(all);
    const Index* index = (new_outputs_index != NULL) ? new_outputs_index : &every;
    if (!(scratch_x.get_cached_likelihoods(index) == scratch_y.get_cached_likelihoods(index)))
      Rcpp::stop("unbiased MCMC: the two chains accepted the same proposal with different likelihood estimates, so an estimate "
                 "could not be given the same random numbers in both chains (it draws them from a source the coupling cannot "
                 "reach); its chains could never meet.");
  }
  if (accepted_x)
  {
    accept(scratch_x);
    x.swap(scratch_x);
  }
  if (accepted_y)
  {
    accept(scratch_y);
    y.swap(scratch_y);
  }
}

// whether two chains' states are equal (they have met): the same values of
// every variable that is not fixed and, when a factor's value is an estimate,
// the same factor values (UM-8.4)
static bool chains_have_met(const Particle &x, const Particle &y)
{
  if (!parameters_equal(x, y))
    return false;
  if ((x.factor_variables != NULL) && (x.factor_variables->get_factors() != NULL) &&
      x.factor_variables->get_factors()->any_estimate())
  {
    std::vector<RandomNumberGenerator*> generators;
    std::vector<size_t*> seeds;
    size_t number_of_factors = 0;
    x.factor_variables->get_factors()->estimate_sources(generators, seeds, number_of_factors);
    std::vector<size_t> all(number_of_factors);
    for (size_t k = 0; k < number_of_factors; ++k)
      all[k] = k;
    VectorIndex index(all);
    const double value_x = x.get_cached_likelihoods(&index);
    const double value_y = y.get_cached_likelihoods(&index);
    // (equal parameters with different estimates: not met, e.g. two chains
    // started at the same point, each with its own estimate)
    if (!(value_x == value_y))
      return false;
  }
  return true;
}

size_t MCMC::run_coupled_pair(RandomNumberGenerator &rng,
                              Particle &&x,
                              Particle &&y,
                              size_t length,
                              size_t lag,
                              size_t cap,
                              bool &met,
                              MoveOutput** x_output,
                              MoveOutput** y_output) const
{
  if (lag < 1)
    Rcpp::stop("unbiased MCMC: the lag is at least 1.");
  if ((cap > 0) && ((cap < length) || (cap <= lag)))
    Rcpp::stop("unbiased MCMC: the cap is at least the length and more than the lag.");
  met = true;
  // A cap also bounds the Bernoulli factory's loops of the pair's decisions
  // (65536 loops for each step of the cap): a decision between two points
  // whose coins are nearly always tails takes about 1/p loops, which may never
  // end, and the cap is tested only between steps. The budget is this pair's
  // alone and is put back when the pair ends, however it ends.
  struct FactoryBudgetOfPair
  {
    FactoryLoopBudget before;
    explicit FactoryBudgetOfPair(size_t cap_in) : before(factory_loop_budget())
    {
      FactoryLoopBudget fresh;
      fresh.limit = cap_in*65536;
      factory_loop_budget() = fresh;
    }
    ~FactoryBudgetOfPair() { factory_loop_budget() = this->before; }
  } factory_budget_of_pair(cap);
  if (!x.parameters.get_nonfixed_any_variables().empty())
    Rcpp::stop("unbiased MCMC: the model has variables that are not numbers (matrices), whose equality the pair cannot check yet.");
  std::unique_ptr<StandardMCMCOutput> x_chain(this->initialise_mcmc_output());
  std::unique_ptr<StandardMCMCOutput> y_chain(this->initialise_mcmc_output());
  for (StandardMCMCOutput* chain : {x_chain.get(), y_chain.get()})
  {
    chain->set_thin(1);
    chain->set_burn_in(0);
  }
  // the move of both chains (one copy: a coupled move does not adapt)
  MCMC* move = x_chain->get_mcmc();
  // (UM-8.6) refusals that need the chain's state, before any move
  move->check_coupled_start(x);
  Particle scratch_x, scratch_y;
  // (UM-38) tau = 1 possible: X_0 and Y_0 drawn from the move's proposal, and
  // X's first step (lag 1) proposes Y_0
  Parameters drawn_y;
  const bool tau_one = this->tau_one;
  if (tau_one)
  {
    if (lag != 1)
      Rcpp::stop("unbiased MCMC: with the first proposal from the other chain (tau = 1 possible), the lag is 1.");
    if (!move->tau_one_starts(rng, x, y, scratch_x, scratch_y, drawn_y))
      Rcpp::stop("unbiased MCMC: the first proposal from the other chain (tau = 1 possible) needs one move, independent_mh "
                 "(a metropolis_hastings move with an independent proposal) or pimh, whose proposal the chains start from.");
  }
  x_chain->record(x);
  y_chain->record(y);
  size_t t = 0;
  // X alone for lag steps
  while (t < lag)
  {
    if (tau_one && (t == 0))
      move->tau_one_first_step(rng, x, y, drawn_y, scratch_x);
    else
      move->move_in_place(rng, x, scratch_x);
    t = t + 1;
    x.tell_factors_to_forget_they_were_already_written_to_file();
    x_chain->record(x);
    if ((t % 1024) == 0)
      check_interrupt();
  }
  // coupled steps of (X_t, Y_{t - lag}) until X_t = Y_{t - lag}
  // (a pair whose budget of factory loops is used up goes on to the cap, its
  // decisions rejections, and is not met, even if its chains are equal: two
  // chains from one starting value that never moved)
  // (a pair that has not met after this many steps: say so, once a run)
  const size_t slow = std::max(size_t(100000), 100*length);
  while (factory_loop_budget().exhausted || !(chains_have_met(x, y) && move->kept_states_equal(x, y)))
  {
    // (UM-12) the cap: the pair stops unmet (X has run to cap >= length)
    if ((cap > 0) && (t >= cap))
    {
      met = false;
      break;
    }
    move->coupled_move_in_place(rng, x, y, scratch_x, scratch_y);
    t = t + 1;
    x.tell_factors_to_forget_they_were_already_written_to_file();
    y.tell_factors_to_forget_they_were_already_written_to_file();
    x_chain->record(x);
    y_chain->record(y);
    if (t == slow)
      inform_from_run("unbiased_MCMC: the two chains of a pair have not met after " + std::to_string(t) + " steps, and the run has no end until they do. "
                      "Try a few pairs with cap = ... to see the meeting times, starting values nearer the posterior, or moves whose chains meet sooner.");
    if ((t % 1024) == 0)
      check_interrupt();
  }
  const size_t tau = t;
  // after meeting Y is X shifted by the lag (not simulated): X alone until
  // time length
  while (t < length)
  {
    move->move_in_place(rng, x, scratch_x);
    t = t + 1;
    x.tell_factors_to_forget_they_were_already_written_to_file();
    x_chain->record(x);
    if ((t % 1024) == 0)
      check_interrupt();
  }
  x_chain->set_current(std::move(x));
  y_chain->set_current(std::move(y));
  *x_output = x_chain.release();
  *y_output = y_chain.release();
  return tau;
}


bool MCMC::starts_afresh() const
{
  for (const ProposalKernel* kernel : this->get_proposals())
    if ((kernel != NULL) && (kernel->get_smc_adaptor() != NULL) && !kernel->get_smc_adaptor()->starts_afresh())
      return false;
  return true;
}

void MCMC::start_run()
{
  for (const ProposalKernel* kernel : this->get_proposals())
    if ((kernel != NULL) && (kernel->get_smc_adaptor() != NULL))
      kernel->get_smc_adaptor()->start_run();
}
}
