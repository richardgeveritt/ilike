#ifndef SMCPATH_H
#define SMCPATH_H

#include "resampling_scheme.h"
#include "linear_algebra.h"

#include <memory>
#include <string>
#include <vector>
#include "annealed_path.h"
#include "sampler_pool.h"

namespace ilike
{

class SMCMCMCMove;
struct CoupledCategoricalDraws;
class Particle;
class Factors;
class Index;
class MCMC;
class IndependentProposalKernel;
struct ParticleTuning;

// the inner model of a distribution written as a block, for draws by MCMC: its
// factors, their index and its kernel (owned)
struct FieldSampler
{
  FieldSampler(Factors* factors_in, Index* index_in, MCMC* mcmc_in);
  ~FieldSampler();
  std::unique_ptr<Factors> factors;
  std::unique_ptr<Index> index;
  std::unique_ptr<MCMC> mcmc;
};
FieldSampler* duplicate_sampler(const FieldSampler &sampler);

// The general engine for annealed paths (dev/plan.md 3.22 U4, "The engines"):
// the package's own SMC with MCMC moves, run on the inner model of an
// unnormalised distribution written as a block (its base measure and its
// terms). The normaliser's parameters follow the SMC's last schedule
// variable t from 0 to 1 (Sequencer::set_path), so the path is
//   vartheta(t) = start + t (end - start)
// at the schedule's points, with the SMC's moves, resampling, waste-free
// chains and so on. A run starts from the given states, which are draws
// from the distribution at start (set_initial_particles), and its evidence
// estimate is an estimate of log Z(end)/Z(start): unbiased for the ratio
// (in the sense of the exponential) with a fixed schedule and fixed kernels.
// single() uses an SMC with one particle (annealed importance sampling).
//
// It also draws from the distribution at given parameters by MCMC
// (simulate = sweeps(m)): m iterations of the inner model's kernel.
class SMCPath : public AnnealedPath
{
public:
  SMCPath();
  // smc_in: the path engine (owned; NULL if the path is not needed);
  // draw_factors_in, draw_index_in, draw_mcmc_in: the inner model's factors,
  // their index and its MCMC kernel, for draws (owned; NULL if not needed)
  SMCPath(SMCMCMCMove* smc_in,
          Factors* draw_factors_in,
          Index* draw_index_in,
          MCMC* draw_mcmc_in,
          const std::vector<std::string> &variables_in,
          const std::vector<std::string> &normaliser_in);
  ~SMCPath();
  SMCPath(const SMCPath &another);
  AnnealedPath* duplicate() const;

  double single(RandomNumberGenerator &rng, Parameters &state,
                const Parameters &start, const Parameters &end) const;
  // (threshold is the inner SMC's own resampling setting, not this argument)
  double population(RandomNumberGenerator &rng, std::vector<Parameters> &states,
                    const Parameters &start, const Parameters &end,
                    double threshold = 1.0) const;

  // (stage A) one particle started from the whole state (its variables other
  // than names, which the path moves from start to end) and returned at the
  // end of the path (names at end): AIS MCMC's path
  // tuning: the caller's particle's (esjd in SMC), carried by the path's
  // particle during its moves (A2)
  // (C4) estimated: factors that are estimates (not reading names): the
  // path's first point takes chain's estimates, and end_particle is given
  // the path's last point with its own
  // (C373) jump_templates: for annealed reversible jump, the particle of the
  // smaller model whose estimates the mapped-back factor draws again along
  // the path (the reverse jump's auxiliary streams)
  double single_state(RandomNumberGenerator &rng, Parameters &state,
                      const std::vector<std::string> &names,
                      const Parameters &start, const Parameters &end,
                      const ParticleTuning* tuning = NULL,
                      const Particle* chain = NULL, const std::vector<size_t> &estimated = std::vector<size_t>(),
                      Particle* end_particle = NULL,
                      const std::vector<size_t> &redrawn = std::vector<size_t>(),
                      const Particle* jump_templates = NULL) const;

  // (dev/algorithms/conditional-smc.md CS2b-4) conditional_smc(u, …) with u
  // in the model: the engine (an annealing sequence on the move's factors)
  // run conditionally, from a first generation of the state with u set to
  // each of starts (starts[0] the current u, the others drawn from u's
  // statements), its reference made backwards from the current u; returns
  // the new u, the last generation's point drawn by its weights
  // (C2) estimated: the factors reading the variable that are estimates;
  // chain: the chain's particle, whose estimates start the reference; chosen:
  // given the chosen particle, with its estimates (of this sampler's factors)
  // (unbiased MCMC, UM-17) coupled: during a coupled step, the run's
  // resampling and final draws recorded (X) or coupled (Y)
  arma::mat conditional_state(RandomNumberGenerator &rng, const Parameters &state, const std::string &variable,
                              const std::vector<arma::mat> &starts, const ParticleTuning* tuning = NULL,
                              const Particle* chain = NULL, const std::vector<size_t> &estimated = std::vector<size_t>(),
                              Particle* chosen = NULL, CoupledCategoricalDraws* coupled = NULL) const;

  // (A2) the path's moves are these moves of the caller's cycle (an annealed
  // move's kernel), not its own
  void link_kernel(const std::vector<const MCMC*> &moves);

  // the field variables of state after `sweeps` iterations of the kernel at
  // the parameters `at`, from their values in state
  void draw(RandomNumberGenerator &rng, Parameters &state, const Parameters &at, size_t sweeps) const;

  // a draw of the field variables from the base measure, given the
  // parameters it may read
  Parameters draw_base(RandomNumberGenerator &rng, const Parameters &given) const;

  // (normalise) built with an annealing sequence instead of a path: an SMC
  // from the base measure to the distribution at `at`, the potential raised
  // to a power from 0 to 1; its evidence estimate is log Z(at) relative to
  // the base measure
  double log_evidence(RandomNumberGenerator &rng, const Parameters &at) const;

  void set_base(IndependentProposalKernel* base_in);
  // the data the inner estimators were made with (kept alive here)
  void keep_data(std::shared_ptr<void> kept_in) { this->kept.push_back(kept_in); }

  bool has_path() const { return bool(this->smc); }
  // (C366) the runs' resampling scheme (the original and any copies made)
  void set_resampling_scheme(ResamplingScheme scheme);
  bool can_draw() const { return bool(this->field); }
  // (L11) the path is a geometric bridge (BridgeLikelihoodEstimator factors)
  // (C3410) the variables of the sequence that the move is inside, which its
  // factors read: given to the run from the state (where they are fixed)
  void set_held_variables(const std::vector<std::string> &names_in) { this->held_variables = names_in; }
  void set_geometric(bool geometric_in) { this->geometric = geometric_in; }

protected:
  double run_from(RandomNumberGenerator &rng, std::vector<Parameters> &points,
                  const std::vector<std::string> &names,
                  const Parameters &start, const Parameters &end,
                  const ParticleTuning* tuning = NULL,
                  const Particle* chain = NULL, const std::vector<size_t> &estimated = std::vector<size_t>(),
                  Particle* end_particle = NULL,
                  const std::vector<size_t> &redrawn = std::vector<size_t>(),
                  const Particle* jump_templates = NULL) const;

  // (A2) the path's SMC, with a copy for each thread that runs it at once
  SamplerPool<SMCMCMCMove> smc;
  // (C5340) what draw() runs, with a copy for each thread too: a draw sets up
  // its factors at the parameters and evaluates them
  SamplerPool<FieldSampler> field;
  std::unique_ptr<IndependentProposalKernel> base;
  std::vector<std::string> variables;
  std::vector<std::string> normaliser;
  std::vector<std::shared_ptr<void>> kept;
  std::vector<std::string> held_variables;
  bool geometric = false;
};

// A pointer that copies its object (T::duplicate) when it is copied, so that
// objects copied for threads each have their own engine.
template<class T>
class ClonePtr
{
public:
  ClonePtr() {}
  explicit ClonePtr(T* p) : pointer(p) {}
  ClonePtr(const ClonePtr &another) : pointer(another.pointer ? static_cast<T*>(another.pointer->duplicate()) : NULL) {}
  ClonePtr& operator=(const ClonePtr &another)
  {
    if (this != &another)
      this->pointer.reset(another.pointer ? static_cast<T*>(another.pointer->duplicate()) : NULL);
    return *this;
  }
  T* operator->() const { return this->pointer.get(); }
  T* get() const { return this->pointer.get(); }
  explicit operator bool() const { return this->pointer != NULL; }
  void reset(T* p) { this->pointer.reset(p); }
private:
  std::unique_ptr<T> pointer;
};

}

#endif
