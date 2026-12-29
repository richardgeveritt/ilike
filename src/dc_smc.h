#ifndef DCSMC_H
#define DCSMC_H

#include "linear_algebra.h"

#include <deque>
#include <memory>
#include <string>
#include <vector>
#include "recipe_value.h"
#include "dc_node_target.h"
#include "element_distribution_factor.h"
#include "ilike_header.h"

namespace ilike
{

class SMCMCMCMove;
class SMC;
class SMCOutput;

// (dev/algorithms/smc.md Q2, DC-a) divide-and-conquer SMC (Lindsten et al.,
// arXiv:1406.4993; Kuntz, Crucinio & Johansen, arXiv:2110.15782) on a tree of
// nodes, each owning some elements of the parameters. A node's target is the
// model's terms in its subtree (a term is the node's that is the lowest
// common ancestor of the owners of what it reads) with an artificial prior
// on its own elements (none at the root). Each node is an SMC with MCMC
// moves, run from its first target: its children's populations, each
// resampled (multinomially) and joined, with its own elements drawn from a
// distribution; the path anneals its own terms in and the children's
// artificial priors out (DCNodeTarget). The evidence is the product of the
// children's and the node's own.
class DCSMC
{
public:

  DCSMC(RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
        const RecipeValue &model_in, const RecipeValue &parameters_in,
        const Parameters &algorithm_parameters_in, size_t number_of_particles_in,
        const RecipeValue &mcmc_termination_in, const RecipeValue &mcmc_weights_in,
        const RecipeValue &smc_sequencer_method_in, const RecipeValue &adaptive_target_in);
  ~DCSMC();

  // (DC-c) sibling nodes at the same time (the root with parallel particles);
  // threads 0: as many as the machine has
  void set_parallel(bool parallel_in, size_t number_of_threads_in, size_t grain_size_in)
  {
    this->parallel = parallel_in;
    this->number_of_threads = number_of_threads_in;
    this->grain_size = (grain_size_in > 0) ? grain_size_in : 1;
  }
  // the draws of the prior, the tree, its terms and the fits (given: the
  // outer parameters, inside a factor; NULL otherwise); the tree and terms
  // only the first time, the draws and fits each time
  void prepare(const Parameters *given = NULL);
  // (DC-d) inside a factor: the number of draws of the prior for the fits,
  // and the tree's log evidence given the parameters, from the run's seed
  void set_fit_draws(size_t draws) { this->fit_draws = (draws > 1) ? draws : 2; }
  double log_evidence(size_t run_seed, const Parameters &given);
  // runs every node but the root, children first
  void run_below_root();
  // the root's SMC (from its children's populations), owned by the caller;
  // results_name and the generations to store as for SMC with MCMC moves
  SMC *build_root(const std::string &results_name, size_t smc_iterations_to_store);
  // the evidence a sampler's run starts from (the root's: its children's)
  static void set_starting_log_evidence(SMC *smc, double value);
  // the log evidence the root's run starts from: the sum of its children's,
  // and (DC-e) its mixture stage's (the root's run gives the rest); known
  // after build_root
  double root_starting_log_evidence() const { return this->root_start; }
  // a table of the nodes (a list of its columns): parent, elements, log
  // evidence (the root's given)
  RecipeValue nodes_table(double root_log_evidence) const;
  size_t number_of_nodes() const { return this->nodes.size(); }

private:

  struct Owned
  {
    std::string variable;
    long row = -1;    // -1 with column -1: every element of the variable
    long column = -1;
  };
  struct Node
  {
    long parent = -1;
    std::vector<size_t> children;
    std::vector<Owned> owned;      // as written
    std::vector<Owned> elements;   // every element, resolved
    size_t depth = 0;
    std::string label;
    // the fitted artificial prior (non-root) or draw distribution (root) of
    // its own elements
    ElementDistributionFactor own_distribution;
    // (1b) its settings: an artificial prior and a proposal of its own
    // elements (each element the family given; or a proposal written as
    // code, reading other variables), the section's moves it runs (by
    // position), its number of particles and its annealing schedule
    std::string name;
    bool prior_given = false;
    ElementDistributionFactor::Family prior_family = ElementDistributionFactor::Family::normal;
    double prior_a = 0.0, prior_b = 1.0;
    enum class Proposal { none, element, generated } proposal = Proposal::none;
    ElementDistributionFactor::Family proposal_family = ElementDistributionFactor::Family::normal;
    double proposal_a = 0.0, proposal_b = 1.0;
    EvaluateLogDistributionPtr proposal_log = NULL;
    SimulateIndependentProposalPtr proposal_simulate = NULL;
    bool moves_given = false;
    std::vector<size_t> moves;
    // (DC-d, part 1) the node's weighting, and its kernel (the position of a
    // section move metropolis_hastings(K); -1: none)
    std::string weighting = "invariant";
    long kernel = -1;
    size_t particles = 0; // (0: the run's)
  // (DC-e) mixture resampling at the merge: k·N tuples weighed at the
  // schedule's first point after 0, N of them kept (1: none)
  size_t mixture = 1;
    std::vector<double> schedule; // (empty: the section's)
    size_t n_terms = 0; // (the model's terms at the node)
    // after its run
    bool done = false;
    std::vector<Parameters> points;
    arma::colvec log_weights; // (normalised)
    double log_evidence = 0.0;
  };

  void read_tree();
  // (DC-b) the plates' reads, and tree = automatic built from them
  struct PlateInfo
  {
    bool plate = false;
    bool prior = false;
    arma::mat reads;
    size_t n_terms = 0;
    std::vector<std::string> variables;
  };
  std::vector<PlateInfo> plates;
  void collect_plates();
  void build_automatic();
  void reseed_nodes();
  void fit_distributions_from(const std::vector<Parameters> &draws);
  bool structure_built = false;
  size_t fit_draws = 1000;
  const Parameters *given_parameters = NULL;
  void assign_terms();
  void fit_distributions();
  RecipeValue node_model(size_t k, bool with_moves = true) const;
  DCNodeTarget node_target(size_t k) const;
  // its artificial prior (below the root) and its draw distribution
  std::shared_ptr<DistributionFactor> artificial_prior(size_t k) const;
  std::shared_ptr<DistributionFactor> draw_distribution(size_t k) const;
  ElementDistributionFactor elements_with(size_t k, ElementDistributionFactor::Family family, double a, double b) const;
  size_t particles_of(size_t k) const;
  void read_settings(const RecipeValue &entry, Node &node);
  std::vector<Parameters> merged_points(size_t k, RandomNumberGenerator &rng, size_t count = 0) const;
  // (DC-e) a node's sampler: the whole run, or the two stages of a mixture
  // merge (the first: k·N particles from 0 to the schedule's first point
  // after 0, no moves; the rest: N particles from there to 1)
  enum class Stage { whole, first, rest };
  // whether the node's merge is in two stages (mixture > 1 and a point
  // between 0 and 1 in its schedule), and its schedule
  bool mixture_split(size_t k) const;
  const std::vector<double> &schedule_of(size_t k) const;
  SMC *make_sampler(size_t k, const std::string &results_name, size_t smc_iterations_to_store, bool parallel_in,
                    Stage stage = Stage::whole);
  // (DC-e) the first stage's run from the merged points: its N particles
  // resampled from k·N, and its log evidence (from children)
  std::vector<Parameters> run_mixture_stage(size_t k, SMC *first, double children, double &log_evidence);
  void run_sampler(size_t k, SMC *smc, SMC *first = NULL);
  double root_start = 0.0;
  bool in_subtree(size_t node, size_t ancestor) const;
  size_t lowest_common_ancestor(size_t a, size_t b) const;
  std::string element_name(const std::string &variable, size_t row, size_t column) const;

  RandomNumberGenerator *rng;
  size_t *seed;
  size_t base_seed;
  Data *data;
  RecipeValue model;
  RecipeValue parameters;
  Parameters algorithm_parameters;
  size_t number_of_particles;
  RecipeValue mcmc_termination;
  RecipeValue mcmc_weights;
  RecipeValue adaptive_target;
  std::vector<double> schedule;
  bool parallel = false;
  size_t number_of_threads = 0;
  size_t grain_size = 1;

  std::vector<Node> nodes;
  size_t root = 0;
  std::vector<size_t> order; // children before parents
  // a draw of the prior: every variable at its full shape
  Parameters template_point;
  // each element's owner (variable -> matrix of node numbers, -1 none)
  std::map<std::string, arma::Mat<long long>> owner;
  // per model factor: for plates, each term's node (empty for a factor that
  // is not a plate: the root's)
  std::vector<std::vector<size_t>> term_node;
  std::vector<bool> factor_is_plate;
  // each node's random numbers (a stream of its own)
  std::deque<RandomNumberGenerator> node_rngs;
  std::deque<size_t> node_seeds;
  // the data made while building each node's factors (kept alive with it)
  std::deque<std::deque<Data>> node_data_a, node_data_b;
};

}

#endif
