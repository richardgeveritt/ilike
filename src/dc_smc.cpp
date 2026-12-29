#include <sstream>
#include "hooks.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include "dc_smc.h"
#include "recipe_internal.h"
#include "smc_mcmc_move.h"
#include "smc_generic.h"
#include "smc_output.h"
#include "particles.h"
#include "plate_likelihood_estimator.h"
#include "independent_proposal_kernel.h"
#include "cancellation_plan.h"
#include "vector_index.h"
#include "distributions.h"
#include "custom_distribution_factor.h"
#include "chunk_parallel.h"
#include <thread>

namespace ilike
{

// (the name of each node's annealing variable, 0 to 1)
static const char* dc_power_variable = "ilike_dc_power";

static size_t dc_mix(size_t z)
{
  z = z + size_t(0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30))*size_t(0xBF58476D1CE4E5B9ULL);
  z = (z ^ (z >> 27))*size_t(0x94D049BB133111EBULL);
  return z ^ (z >> 31);
}

DCSMC::DCSMC(RandomNumberGenerator *rng_in, size_t *seed_in, Data *data_in,
             const RecipeValue &model_in, const RecipeValue &parameters_in,
             const Parameters &algorithm_parameters_in, size_t number_of_particles_in,
             const RecipeValue &mcmc_termination_in, const RecipeValue &mcmc_weights_in,
             const RecipeValue &smc_sequencer_method_in, const RecipeValue &adaptive_target_in)
{
  this->rng = rng_in;
  this->seed = seed_in;
  this->base_seed = *seed_in;
  this->data = data_in;
  this->model = model_in;
  this->parameters = parameters_in;
  this->algorithm_parameters = algorithm_parameters_in;
  this->number_of_particles = number_of_particles_in;
  this->mcmc_termination = mcmc_termination_in;
  this->mcmc_weights = mcmc_weights_in;
  this->adaptive_target = adaptive_target_in;
  if (this->number_of_particles < 1)
    ilike::stop("SMC with tree = …: at least one particle is needed.");

  // each node's path: the section's annealing schedule (from 0 to 1), or
  // [0, 1] with an adaptive target
  this->schedule = std::vector<double>{0.0, 1.0};
  const bool adaptive = this->adaptive_target.contains("method") &&
                        (this->adaptive_target["method"].as_string() != "positive");
  if ((smc_sequencer_method_in.length() > 0) && !adaptive)
  {
    RecipeValue info = get_smc_sequencer_info(this->model, this->parameters, smc_sequencer_method_in);
    std::vector<std::string> types = info[0];
    std::vector<std::vector<double>> schedules = info[2];
    if ((types.size() != 1) || !iequals(types[0], "annealing") || (schedules.size() != 1))
      ilike::stop("SMC with tree = …: the section's sequence is the annealing of each node, sequence = annealing(power, [0, …, 1]).");
    if ((info.length() >= 5) && !std::vector<double>(info[4]).empty())
      ilike::stop("SMC with tree = …: sequence = annealing(…, factors = [...]) is not available: each node anneals its own terms in.");
    this->schedule = schedules[0];
    if ((this->schedule.size() < 2) || (this->schedule.front() != 0.0) || (this->schedule.back() != 1.0))
      ilike::stop("SMC with tree = …: each node's annealing schedule goes from 0 to 1.");
    for (size_t i = 1; i < this->schedule.size(); ++i)
      if (!(this->schedule[i] > this->schedule[i - 1]))
        ilike::stop("SMC with tree = …: the annealing schedule must increase.");
  }
  else if ((smc_sequencer_method_in.length() > 0) && adaptive)
  {
    RecipeValue info = get_smc_sequencer_info(this->model, this->parameters, smc_sequencer_method_in);
    std::vector<std::string> types = info[0];
    if ((types.size() != 1) || !iequals(types[0], "annealing"))
      ilike::stop("SMC with tree = …: the section's sequence is the annealing of each node, sequence = annealing(power, …).");
  }

  if (this->mcmc_weights.contains("func"))
    ilike::stop("SMC with tree = …: weights for a random sweep of the moves are not available with a tree (each node runs some of the moves).");
  // refusals: what the nodes cannot take yet
  for (const char* key : {"tsmc", "jump_paths", "subspaces", "transformations", "conditional_own", "level_set_objective",
                          "annealing_objective", "twisting", "saem", "pgd"})
    if (this->model.contains(key) && !this->model[key].is_null())
      ilike::stop(std::string("SMC with tree = …: the section's ") + key + " is not available with a tree yet.");

}

DCSMC::~DCSMC()
{
}

std::string DCSMC::element_name(const std::string &variable, size_t row, size_t column) const
{
  auto found = this->template_point.find_vector(variable);
  if ((found == NULL) || (found->n_elem == 1))
    return variable;
  if (found->n_cols == 1)
    return variable + "[" + std::to_string(row + 1) + "]";
  if (found->n_rows == 1)
    return variable + "[" + std::to_string(column + 1) + "]";
  return variable + "[" + std::to_string(row + 1) + ", " + std::to_string(column + 1) + "]";
}

// the tree as written by the language: entries in order, each a node
// (owning variables or elements) or one leaf per element of a variable
// (nodes(v)), with the number of its parent's entry (-1 for the root)
void DCSMC::read_tree()
{
  if (!this->model.contains("dc_tree") || (this->model["dc_tree"].size() == 0))
    ilike::stop("SMC with tree = …: the section has no tree.");
  const RecipeValue &entries = this->model["dc_tree"];
  std::vector<long> node_of_entry(entries.size(), -1);
  for (size_t e = 0; e < entries.size(); ++e)
  {
    const RecipeValue &entry = entries[e];
    const long parent_entry = long(entry["parent"].as_double());
    long parent = -1;
    if (parent_entry >= 0)
    {
      if ((size_t(parent_entry) >= e) || (node_of_entry[size_t(parent_entry)] < 0))
        ilike::stop("SMC with tree = …: internal error in the tree.");
      parent = node_of_entry[size_t(parent_entry)];
    }
    else if (e != 0)
      ilike::stop("SMC with tree = …: the tree has one root.");
    std::vector<std::string> variables = entry["variables"];
    std::vector<double> rows = entry["rows"];
    std::vector<double> columns = entry["columns"];
    const std::string kind = entry["kind"].as_string();
    if (kind == "each")
    {
      if ((variables.size() != 1) || (parent < 0))
        ilike::stop("SMC with tree = …: nodes(v) is one leaf per element of one variable, inside node(…).");
      const arma::mat* value = this->template_point.find_vector(variables[0]);
      if (value == NULL)
        ilike::stop("SMC with tree = …: nodes(" + variables[0] + "): " + variables[0] + " is not drawn by the model's prior.");
      for (arma::uword c = 0; c < value->n_cols; ++c)
        for (arma::uword r = 0; r < value->n_rows; ++r)
        {
          Node leaf;
          leaf.parent = parent;
          Owned o;
          o.variable = variables[0];
          o.row = long(r);
          o.column = long(c);
          leaf.owned.push_back(o);
          this->read_settings(entry, leaf);
          this->nodes.push_back(leaf);
        }
      continue;
    }
    Node node;
    node.parent = parent;
    if ((rows.size() != variables.size()) || (columns.size() != variables.size()))
      ilike::stop("SMC with tree = …: internal error in the tree.");
    for (size_t v = 0; v < variables.size(); ++v)
    {
      Owned o;
      o.variable = variables[v];
      o.row = long(rows[v]);
      o.column = long(columns[v]);
      node.owned.push_back(o);
    }
    this->read_settings(entry, node);
    node_of_entry[e] = long(this->nodes.size());
    this->nodes.push_back(node);
  }
  this->root = 0;
  for (size_t k = 0; k < this->nodes.size(); ++k)
    if (this->nodes[k].parent >= 0)
      this->nodes[size_t(this->nodes[k].parent)].children.push_back(k);
  if (this->nodes[this->root].prior_given)
    ilike::stop("SMC with tree = …: the root has no artificial prior (its target is the model's); prior = … is for the nodes below it.");
}

// (1b) a node's settings, as the language wrote them
void DCSMC::read_settings(const RecipeValue &entry, Node &node)
{
  if (entry.contains("name"))
    node.name = entry["name"].as_string();
  auto family_of = [&](const RecipeValue &distribution, ElementDistributionFactor::Family &family, double &a, double &b,
                       const std::string &what) {
    family = ElementDistributionFactor::family_of(distribution["family"].as_string(), "SMC with tree = …, " + what);
    std::vector<double> numbers = distribution["arguments"];
    if (numbers.size() != 2)
      ilike::stop("SMC with tree = …: " + what + " takes two numbers.");
    a = numbers[0];
    b = numbers[1];
    if (((family != ElementDistributionFactor::Family::uniform) && !(b > 0.0)) ||
        ((family == ElementDistributionFactor::Family::gamma) && !(a > 0.0)) ||
        ((family == ElementDistributionFactor::Family::uniform) && !(b > a)))
      ilike::stop("SMC with tree = …: " + what + " = " + distribution["family"].as_string() + "(" + std::to_string(a) + ", " +
                 std::to_string(b) + ") is not a distribution.");
  };
  if (entry.contains("prior"))
  {
    node.prior_given = true;
    family_of(entry["prior"], node.prior_family, node.prior_a, node.prior_b, "prior");
  }
  if (entry.contains("proposal"))
  {
    const RecipeValue &proposal = entry["proposal"];
    if (proposal["family"].as_string() == "generated")
    {
      node.proposal = Node::Proposal::generated;
      node.proposal_log = proposal["evaluate_log"].function_pointer<EvaluateLogDistributionPtr>();
      node.proposal_simulate = proposal["simulate"].function_pointer<SimulateIndependentProposalPtr>();
    }
    else
    {
      node.proposal = Node::Proposal::element;
      family_of(proposal, node.proposal_family, node.proposal_a, node.proposal_b, "proposal");
    }
  }
  if (entry.contains("moves"))
  {
    node.moves_given = true;
    for (double position : static_cast<std::vector<double>>(entry["moves"]))
      node.moves.push_back(size_t(position));
  }
  if (entry.contains("weighting"))
    node.weighting = entry["weighting"].as_string();
  if (entry.contains("kernel"))
    node.kernel = long(entry["kernel"].as_double());
  if (entry.contains("particles"))
    node.particles = size_t(entry["particles"].as_double());
  if (entry.contains("mixture"))
  {
    const double k = entry["mixture"].as_double();
    if (!(k >= 1.0) || (k != std::floor(k)))
      ilike::stop("SMC with tree = …: a node's mixture = k is a whole number, at least 1.");
    node.mixture = size_t(k);
  }
  if (entry.contains("schedule"))
  {
    node.schedule = static_cast<std::vector<double>>(entry["schedule"]);
    if ((node.schedule.size() < 2) || (node.schedule.front() != 0.0) || (node.schedule.back() != 1.0))
      ilike::stop("SMC with tree = …: a node's schedule goes from 0 to 1.");
    for (size_t i = 1; i < node.schedule.size(); ++i)
      if (!(node.schedule[i] > node.schedule[i - 1]))
        ilike::stop("SMC with tree = …: a node's schedule must increase.");
  }
}

ElementDistributionFactor DCSMC::elements_with(size_t k, ElementDistributionFactor::Family family, double a, double b) const
{
  std::vector<ElementDistributionFactor::Element> elements;
  for (const Owned &o : this->nodes[k].elements)
  {
    ElementDistributionFactor::Element e;
    e.variable = o.variable;
    e.row = size_t(o.row);
    e.column = size_t(o.column);
    e.family = family;
    e.a = a;
    e.b = b;
    elements.push_back(e);
  }
  return ElementDistributionFactor(elements);
}

std::shared_ptr<DistributionFactor> DCSMC::artificial_prior(size_t k) const
{
  const Node &node = this->nodes[k];
  if (node.prior_given)
    return std::make_shared<ElementDistributionFactor>(this->elements_with(k, node.prior_family, node.prior_a, node.prior_b));
  return std::make_shared<ElementDistributionFactor>(node.own_distribution);
}

// its own elements' draw distribution: the proposal given, or (below the
// root) its artificial prior, or (at the root) the fitted one
std::shared_ptr<DistributionFactor> DCSMC::draw_distribution(size_t k) const
{
  const Node &node = this->nodes[k];
  if (node.proposal == Node::Proposal::generated)
    return std::make_shared<CustomDistributionFactor>(node.proposal_log);
  if (node.proposal == Node::Proposal::element)
    return std::make_shared<ElementDistributionFactor>(this->elements_with(k, node.proposal_family, node.proposal_a, node.proposal_b));
  if (k != this->root)
    return this->artificial_prior(k);
  return std::make_shared<ElementDistributionFactor>(node.own_distribution);
}

size_t DCSMC::particles_of(size_t k) const
{
  return (this->nodes[k].particles > 0) ? this->nodes[k].particles : this->number_of_particles;
}

void DCSMC::prepare(const Parameters *given)
{
  this->given_parameters = given;
  // draws of the prior: the template (every variable at its full shape) and
  // the fits, from a stream of their own
  RandomNumberGenerator fit_rng(*this->rng);
  fit_rng.seed(dc_mix(this->base_seed ^ size_t(0xD1B54A32D192ED03ULL)));
  std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(this->model, this->parameters));
  refuse_intrinsic_prior_draws(this->model, prior.get(), "SMC with tree = ...", false);
  std::vector<Parameters> draws;
  draws.reserve(this->fit_draws);
  // (DC-d) inside a factor, u's prior given the outer parameters
  for (size_t m = 0; m < this->fit_draws; ++m)
    draws.push_back((given != NULL) ? prior->independent_simulate(fit_rng, *given) : prior->independent_simulate(fit_rng));
  if (this->structure_built)
  {
    this->reseed_nodes();
    this->fit_distributions_from(draws);
    return;
  }
  this->template_point = draws[0].deep_copy();
  for (auto v = this->template_point.vector_begin(); v != this->template_point.vector_end(); ++v)
    v->second.first->fill(arma::datum::nan);

  this->collect_plates();
  if (this->model.contains("dc_tree") && (this->model["dc_tree"].size() == 1) && this->model["dc_tree"][0].contains("kind") &&
      (this->model["dc_tree"][0]["kind"].as_string() == "automatic"))
    this->build_automatic();
  else
    this->read_tree();

  // each element's owner: every element of every variable the prior draws,
  // exactly once
  for (auto v = this->template_point.vector_begin(); v != this->template_point.vector_end(); ++v)
    this->owner[v->first] = arma::Mat<long long>(v->second.first->n_rows, v->second.first->n_cols, arma::fill::value(-1));
  for (size_t k = 0; k < this->nodes.size(); ++k)
  {
    Node &node = this->nodes[k];
    for (const Owned &o : node.owned)
    {
      auto found = this->owner.find(o.variable);
      if (found == this->owner.end())
        ilike::stop("SMC with tree = …: " + o.variable + " is not a variable the model's prior draws.");
      arma::Mat<long long> &owners = found->second;
      auto claim = [&](size_t r, size_t c) {
        if (owners(r, c) >= 0)
          ilike::stop("SMC with tree = …: " + this->element_name(o.variable, r, c) + " is in two nodes of the tree; each element is in one.");
        owners(r, c) = (long long)k;
        Owned e;
        e.variable = o.variable;
        e.row = long(r);
        e.column = long(c);
        node.elements.push_back(e);
      };
      if (o.row < 0)
      {
        for (arma::uword c = 0; c < owners.n_cols; ++c)
          for (arma::uword r = 0; r < owners.n_rows; ++r)
            claim(r, c);
      }
      else
      {
        if ((size_t(o.row) >= owners.n_rows) || (size_t(o.column) >= owners.n_cols))
          ilike::stop("SMC with tree = …: " + o.variable + "[" + std::to_string(o.row + 1) + "] is outside the variable " + o.variable + ".");
        claim(size_t(o.row), size_t(o.column));
      }
    }
  }
  for (const auto &entry : this->owner)
    for (arma::uword c = 0; c < entry.second.n_cols; ++c)
      for (arma::uword r = 0; r < entry.second.n_rows; ++r)
        if (entry.second(r, c) < 0)
          ilike::stop("SMC with tree = …: " + this->element_name(entry.first, r, c) + " is in no node of the tree; each element of the model's "
                     "variables is in one.");

  // depths, labels and the order of the runs (children before parents)
  for (size_t k = 0; k < this->nodes.size(); ++k)
  {
    size_t depth = 0;
    for (long p = this->nodes[k].parent; p >= 0; p = this->nodes[size_t(p)].parent)
      ++depth;
    this->nodes[k].depth = depth;
    std::string label;
    for (const Owned &o : this->nodes[k].owned)
    {
      if (!label.empty())
        label += ", ";
      label += (o.row < 0) ? o.variable : this->element_name(o.variable, size_t(o.row), size_t(o.column));
    }
    this->nodes[k].label = label.empty() ? std::string("(none)") : label;
  }
  std::function<void(size_t)> visit = [&](size_t k) {
    for (size_t c : this->nodes[k].children)
      visit(c);
    this->order.push_back(k);
  };
  visit(this->root);

  // each node's random numbers: a stream seeded from the run's seed and the
  // node's number, so that the order the nodes run in does not matter
  this->reseed_nodes();

  this->assign_terms();
  this->structure_built = true;
  this->fit_distributions_from(draws);
}

// each node's random numbers: a stream seeded from the run's seed and the
// node's number, so that the order the nodes run in does not matter
void DCSMC::reseed_nodes()
{
  if (this->node_rngs.size() != this->nodes.size())
  {
    this->node_rngs.clear();
    this->node_seeds.clear();
    for (size_t k = 0; k < this->nodes.size(); ++k)
    {
      this->node_seeds.push_back(0);
      this->node_rngs.push_back(*this->rng);
    }
  }
  for (size_t k = 0; k < this->nodes.size(); ++k)
  {
    this->node_seeds[k] = dc_mix(this->base_seed + k + 1);
    this->node_rngs[k].seed(this->node_seeds[k]);
  }
}

// the fitted distributions of each node's elements
void DCSMC::fit_distributions_from(const std::vector<Parameters> &draws)
{
  for (size_t k = 0; k < this->nodes.size(); ++k)
  {
    std::vector<ElementDistributionFactor::Element> fitted;
    for (const Owned &e : this->nodes[k].elements)
    {
      std::vector<double> values(draws.size());
      for (size_t m = 0; m < draws.size(); ++m)
        values[m] = static_cast<const Parameters&>(draws[m])[e.variable](size_t(e.row), size_t(e.column));
      fitted.push_back(ElementDistributionFactor::fit(e.variable, size_t(e.row), size_t(e.column), values, "SMC with tree = …"));
    }
    this->nodes[k].own_distribution = ElementDistributionFactor(fitted);
  }
}

bool DCSMC::in_subtree(size_t node, size_t ancestor) const
{
  for (long p = long(node); p >= 0; p = this->nodes[size_t(p)].parent)
    if (size_t(p) == ancestor)
      return true;
  return false;
}

size_t DCSMC::lowest_common_ancestor(size_t a, size_t b) const
{
  while (this->nodes[a].depth > this->nodes[b].depth)
    a = size_t(this->nodes[a].parent);
  while (this->nodes[b].depth > this->nodes[a].depth)
    b = size_t(this->nodes[b].parent);
  while (a != b)
  {
    a = size_t(this->nodes[a].parent);
    b = size_t(this->nodes[b].parent);
  }
  return a;
}

// each term of each plate goes to the lowest common ancestor of the owners
// of the elements it reads (the root, for a term reading no variable the
// prior draws); a factor that is not a plate is the root's
// (DC-b) what each of the model's plates reads, term by term (and whether it
// is a prior's, whose terms read their targets first); a factor that is not
// a plate is left out (its terms are the root's)
void DCSMC::collect_plates()
{
  if (!this->model.contains("factor"))
    ilike::stop("SMC with tree = …: the model has no factors.");
  const RecipeValue &factors = this->model["factor"];
  const size_t n_factors = factors.size();
  VectorIndex *without_cancelled = NULL, *without_priors = NULL, *full = NULL;
  CancellationPlan plan;
  std::vector<std::string> no_types, no_variables;
  std::vector<std::vector<double>> no_schedules;
  std::deque<Data> data_a, data_b;
  RandomNumberGenerator probe_rng(*this->rng);
  size_t probe_seed = 0;
  std::vector<LikelihoodEstimator *> estimators = get_likelihood_estimators(
      &probe_rng, &probe_seed, this->data, this->model, this->parameters, this->algorithm_parameters, KernelDeclaration(),
      no_types, no_variables, no_schedules, NULL, without_cancelled, without_priors, full,
      plan, std::vector<int>(), data_a, data_b);
  struct Cleanup
  {
    std::vector<LikelihoodEstimator *> &estimators;
    VectorIndex *&a, *&b, *&c;
    ~Cleanup()
    {
      for (LikelihoodEstimator *e : estimators)
        delete e;
      delete a;
      delete b;
      delete c;
    }
  } cleanup{estimators, without_cancelled, without_priors, full};
  if (estimators.size() != n_factors)
    ilike::stop("SMC with tree = …: this model's factors cannot be divided between the nodes of a tree yet.");
  this->plates.assign(n_factors, PlateInfo());
  for (size_t f = 0; f < n_factors; ++f)
  {
    PlateLikelihoodEstimator *plate = dynamic_cast<PlateLikelihoodEstimator *>(estimators[f]);
    if (plate == NULL)
      continue;
    if (plate->is_grouped())
      ilike::stop("SMC with tree = …: a closed form over groups cannot be divided between the nodes of a tree.");
    PlateInfo &info = this->plates[f];
    info.plate = true;
    info.prior = factors[f].is_list() && factors[f].contains("evaluate_log_prior");
    info.reads = plate->unpermuted_reads();
    info.n_terms = plate->number_of_unpermuted_terms();
    info.variables = plate->get_variables();
  }
}

// each term of each plate goes to the lowest common ancestor of the owners
// of the elements it reads (the root, for a term reading no variable the
// prior draws); a factor that is not a plate is the root's
void DCSMC::assign_terms()
{
  const size_t n_factors = this->plates.size();
  this->term_node.assign(n_factors, std::vector<size_t>());
  this->factor_is_plate.assign(n_factors, false);
  for (size_t k = 0; k < this->nodes.size(); ++k)
    this->nodes[k].n_terms = 0;
  for (size_t f = 0; f < n_factors; ++f)
  {
    const PlateInfo &info = this->plates[f];
    if (!info.plate)
      continue;
    this->factor_is_plate[f] = true;
    const arma::mat &reads = info.reads;
    const size_t n_terms = info.n_terms;
    const std::vector<std::string> &variables = info.variables;
    std::vector<long> node(n_terms, -1);
    std::vector<bool> outside(n_terms, false);
    auto join = [&](size_t t, size_t k) {
      node[t] = (node[t] < 0) ? long(k) : long(this->lowest_common_ancestor(size_t(node[t]), k));
    };
    for (arma::uword i = 0; i < reads.n_rows; ++i)
    {
      const double t_value = reads(i, 0), v_value = reads(i, 1);
      if ((t_value < 0) || (size_t(t_value) >= n_terms) || (v_value < 0) || (size_t(v_value) >= variables.size()))
        continue;
      const size_t t = size_t(t_value);
      // (a variable the prior does not draw: an outer parameter the run is
      // given (inside a factor), the same at every node)
      auto found = this->owner.find(variables[size_t(v_value)]);
      if (found == this->owner.end())
        continue;
      const arma::Mat<long long> &owners = found->second;
      const double row = reads(i, 2), column = reads(i, 3);
      if ((row < 0) || (column < 0))
      {
        for (arma::uword e = 0; e < owners.n_elem; ++e)
          join(t, size_t(owners(e)));
      }
      else if ((size_t(row) < owners.n_rows) && (size_t(column) < owners.n_cols))
        join(t, size_t(owners(size_t(row), size_t(column))));
      else
        outside[t] = true;
    }
    this->term_node[f].assign(n_terms, this->root);
    for (size_t t = 0; t < n_terms; ++t)
    {
      if (!outside[t] && (node[t] >= 0))
        this->term_node[f][t] = size_t(node[t]);
      this->nodes[this->term_node[f][t]].n_terms += 1;
    }
  }
}

// (DC-b) tree = automatic: from the set S of all elements, the node holds
// those with no parent in S (by the priors' terms: a prior term's first read
// is its target, the others its parents), and each component of the rest
// (connected by the terms of every plate) is a child, built the same way
void DCSMC::build_automatic()
{
  // the elements, numbered
  std::vector<Owned> elements;
  std::map<std::string, arma::Mat<long long>> number;
  for (auto v = this->template_point.vector_begin(); v != this->template_point.vector_end(); ++v)
  {
    arma::Mat<long long> numbers(v->second.first->n_rows, v->second.first->n_cols);
    for (arma::uword c = 0; c < numbers.n_cols; ++c)
      for (arma::uword r = 0; r < numbers.n_rows; ++r)
      {
        numbers(r, c) = (long long)elements.size();
        Owned o;
        o.variable = v->first;
        o.row = long(r);
        o.column = long(c);
        elements.push_back(o);
      }
    number[v->first] = numbers;
  }
  const size_t E = elements.size();
  // each term's elements, in order of its reads, and whether it is a prior's
  std::vector<std::vector<size_t>> term_elements;
  std::vector<std::vector<size_t>> parents(E);
  for (const PlateInfo &info : this->plates)
  {
    if (!info.plate)
      continue;
    std::vector<std::vector<size_t>> reads_of(info.n_terms);
    std::vector<size_t> first_count(info.n_terms, 0); // (how many elements the term's first read covers)
    std::vector<bool> first_seen(info.n_terms, false);
    for (arma::uword i = 0; i < info.reads.n_rows; ++i)
    {
      const double t_value = info.reads(i, 0), v_value = info.reads(i, 1);
      if ((t_value < 0) || (size_t(t_value) >= info.n_terms) || (v_value < 0) || (size_t(v_value) >= info.variables.size()))
        continue;
      const size_t t = size_t(t_value);
      auto found = number.find(info.variables[size_t(v_value)]);
      std::vector<size_t> these;
      if (found != number.end())
      {
        const double row = info.reads(i, 2), column = info.reads(i, 3);
        if ((row < 0) || (column < 0))
          for (arma::uword e = 0; e < found->second.n_elem; ++e)
            these.push_back(size_t(found->second(e)));
        else if ((size_t(row) < found->second.n_rows) && (size_t(column) < found->second.n_cols))
          these.push_back(size_t(found->second(size_t(row), size_t(column))));
      }
      if (!first_seen[t])
      {
        first_seen[t] = true;
        first_count[t] = these.size();
      }
      reads_of[t].insert(reads_of[t].end(), these.begin(), these.end());
    }
    for (size_t t = 0; t < info.n_terms; ++t)
    {
      if (info.prior && (first_count[t] > 0))
        for (size_t a = 0; a < first_count[t]; ++a)
          for (size_t b = first_count[t]; b < reads_of[t].size(); ++b)
            if (reads_of[t][b] != reads_of[t][a])
              parents[reads_of[t][a]].push_back(reads_of[t][b]);
      term_elements.push_back(reads_of[t]);
    }
  }
  // the recursion, on sets of element numbers
  this->nodes.clear();
  // the parts of a set no term links (each term's elements in the set joined)
  auto components = [&](const std::vector<size_t> &set) {
    std::vector<bool> in_set(E, false);
    for (size_t e : set)
      in_set[e] = true;
    std::vector<size_t> component(E);
    for (size_t e : set)
      component[e] = e;
    std::function<size_t(size_t)> find = [&](size_t e) {
      while (component[e] != e)
      {
        component[e] = component[component[e]];
        e = component[e];
      }
      return e;
    };
    for (const std::vector<size_t> &term : term_elements)
    {
      long first = -1;
      for (size_t e : term)
        if (in_set[e])
        {
          if (first < 0)
            first = long(e);
          else
            component[find(e)] = find(size_t(first));
        }
    }
    std::map<size_t, std::vector<size_t>> groups;
    for (size_t e : set)
      groups[find(e)].push_back(e);
    std::vector<std::vector<size_t>> ordered;
    for (auto &g : groups)
      ordered.push_back(g.second);
    std::sort(ordered.begin(), ordered.end(), [](const std::vector<size_t> &a, const std::vector<size_t> &b) { return a[0] < b[0]; });
    return ordered;
  };
  std::function<void(const std::vector<size_t> &, long)> build = [&](const std::vector<size_t> &S, long parent) {
    // (DC-d) a set in parts no term links (e.g. random effects independent
    // given the outer parameters): a node holding nothing, a child per part
    {
      std::vector<std::vector<size_t>> parts = components(S);
      if (parts.size() > 1)
      {
        Node node;
        node.parent = parent;
        const long k = long(this->nodes.size());
        this->nodes.push_back(node);
        for (const std::vector<size_t> &part : parts)
          build(part, k);
        return;
      }
    }
    std::vector<bool> in(E, false);
    for (size_t e : S)
      in[e] = true;
    std::vector<size_t> top, rest;
    for (size_t e : S)
    {
      bool has_parent = false;
      for (size_t p : parents[e])
        if (in[p])
          has_parent = true;
      (has_parent ? rest : top).push_back(e);
    }
    if (top.empty())
    {
      std::string names;
      for (size_t i = 0; (i < S.size()) && (i < 5); ++i)
        names += (i ? ", " : "") + this->element_name(elements[S[i]].variable, size_t(elements[S[i]].row), size_t(elements[S[i]].column));
      ilike::stop("SMC with tree = automatic: the priors of " + names + (S.size() > 5 ? ", …" : "") +
                 " read each other in a cycle, so no tree can be built from them; write the tree.");
    }
    Node node;
    node.parent = parent;
    for (size_t e : top)
      node.owned.push_back(elements[e]);
    const long k = long(this->nodes.size());
    this->nodes.push_back(node);
    if (rest.empty())
      return;
    // the components of the rest, joined by the terms reading two of them
    std::vector<std::vector<size_t>> ordered = components(rest);
    for (const std::vector<size_t> &g : ordered)
      build(g, k);
  };
  std::vector<size_t> all(E);
  for (size_t e = 0; e < E; ++e)
    all[e] = e;
  build(all, -1);
  this->root = 0;
  for (size_t k = 0; k < this->nodes.size(); ++k)
    if (this->nodes[k].parent >= 0)
      this->nodes[size_t(this->nodes[k].parent)].children.push_back(k);
}

DCNodeTarget DCSMC::node_target(size_t k) const
{
  DCNodeTarget target;
  target.power_variable = dc_power_variable;
  target.root = (k == this->root);
  const size_t n_factors = this->term_node.size();
  target.whole_terms.assign(n_factors, std::vector<size_t>());
  target.new_terms.assign(n_factors, std::vector<size_t>());
  for (size_t f = 0; f < n_factors; ++f)
    for (size_t t = 0; t < this->term_node[f].size(); ++t)
    {
      const size_t u = this->term_node[f][t];
      if (u == k)
        target.new_terms[f].push_back(t);
      else if (this->in_subtree(u, k))
        target.whole_terms[f].push_back(t);
    }
  const bool owns = !this->nodes[k].elements.empty();
  // a node below the root that draws its elements from its artificial prior
  // keeps that whole. One that draws them from its proposal has the proposal
  // annealed out as its own terms come in (as the root's draw distribution
  // always is), and (C2870) its artificial prior annealed in with them: kept
  // whole it would be in the first target too, which the particles are taken
  // to be drawn from, and so in no weight
  if (owns && (k != this->root))
  {
    if (this->nodes[k].proposal == Node::Proposal::none)
      target.whole.push_back(this->artificial_prior(k));
    else
      target.annealed_in.push_back(this->artificial_prior(k));
  }
  if (owns && ((k == this->root) || (this->nodes[k].proposal != Node::Proposal::none)))
    target.annealed_out.push_back(this->draw_distribution(k));
  for (size_t c : this->nodes[k].children)
    if (!this->nodes[c].elements.empty())
      target.annealed_out.push_back(this->artificial_prior(c));
  return target;
}

// the section's model with the moves the node can run: those on elements in
// its subtree (an element scan keeps those elements), with no factor index
// (each move evaluates all of the node's factors)
RecipeValue DCSMC::node_model(size_t k, bool with_moves) const
{
  if (!with_moves)
  {
    // (DC-e) the mixture stage: the node's target only (it reweights)
    RecipeValue whole = this->node_model(k, true), result = RecipeValue::list();
    for (const std::string &key : whole.names())
    {
      if ((key == "m_proposal") || (key == "mh_proposal") || (key == "unadjusted_proposal") || (key == "imh_proposal") ||
          (key == "smc_kernel"))
        continue;
      if (key == "order_of_mcmc")
        result.push_back(RecipeValue(std::vector<double>()), key);
      else
        result.push_back(whole[key], key);
    }
    return result;
  }
  auto in_subtree_element = [&](const std::string &variable, long row, long column) -> bool {
    auto found = this->owner.find(variable);
    if (found == this->owner.end())
      return false;
    if (row < 0)
    {
      for (arma::uword e = 0; e < found->second.n_elem; ++e)
        if (!this->in_subtree(size_t(found->second(e)), k))
          return false;
      return true;
    }
    if ((size_t(row) >= found->second.n_rows) || (size_t(column) >= found->second.n_cols))
      return false;
    return this->in_subtree(size_t(found->second(size_t(row), size_t(column))), k);
  };
  auto variables_of = [](const RecipeValue &entry, std::vector<std::string> &variables) -> bool {
    for (const std::string &name : entry.names())
      if (entry[name].is_list() && entry[name].contains("variables"))
      {
        // (one kernel on several variables has them joined, "a;b")
        for (const std::string &joined : static_cast<std::vector<std::string>>(entry[name]["variables"]))
        {
          std::istringstream parts(joined);
          for (std::string part; std::getline(parts, part, ';');)
            variables.push_back(part);
        }
        return true;
      }
    return false;
  };
  // the moves kept, by kind (the codes of order_of_mcmc: 1 mh_proposal,
  // 2 imh_proposal, 3 m_proposal, 4 unadjusted_proposal)
  static const char* kinds[] = {"", "mh_proposal", "imh_proposal", "m_proposal", "unadjusted_proposal"};
  // (1b) each move's position among the section's moves (by kind and number)
  std::map<std::pair<std::string, size_t>, size_t> position_of;
  if (this->model.contains("order_of_mcmc"))
  {
    std::map<std::string, size_t> counts;
    std::vector<double> order = this->model["order_of_mcmc"];
    for (size_t g = 0; g < order.size(); ++g)
    {
      const int c = int(order[g]);
      if ((c < 1) || (c > 4))
        ilike::stop("SMC with tree = …: internal error in the order of the moves.");
      position_of[std::make_pair(std::string(kinds[c]), counts[kinds[c]]++)] = g;
    }
  }
  const Node &node = this->nodes[k];
  const std::string node_name = node.name.empty() ? ("the node holding " + node.label) : ("node " + node.name);
  std::map<std::string, std::vector<bool>> kept_entries;
  std::map<std::string, RecipeValue> kept_lists;
  RecipeValue result = RecipeValue::list();
  RecipeValue kernel_entry;
  bool has_kernel = false;
  for (const std::string &key : this->model.names())
  {
    const RecipeValue &value = this->model[key];
    const bool moves = (key == "m_proposal") || (key == "mh_proposal") || (key == "unadjusted_proposal") || (key == "imh_proposal");
    if (!moves || !value.is_list())
      continue;
    RecipeValue kept = RecipeValue::list();
    for (size_t j = 0; j < value.size(); ++j)
    {
      const RecipeValue &entry = value[j];
      if (!entry.is_list())
      {
        kept_entries[key].push_back(false);
        continue;
      }
      // (1b) moves = [m1, m2]: only those, each on variables in the subtree;
      // (DC-d, part 1) the node's kernel, put last below; beside a kernel,
      // only the moves listed (rejuvenation)
      auto position = position_of.find(std::make_pair(key, j));
      const bool is_kernel = (node.kernel >= 0) && (position != position_of.end()) && (long(position->second) == node.kernel);
      bool listed = is_kernel || (node.kernel < 0);
      if (node.moves_given && !is_kernel)
        listed = (position != position_of.end()) && (std::find(node.moves.begin(), node.moves.end(), position->second) != node.moves.end());
      if (!listed)
      {
        kept_entries[key].push_back(false);
        continue;
      }
      RecipeValue copy = RecipeValue::list();
      bool keep = true;
      for (const std::string &name : entry.names())
      {
        if (name.find("cut_factor_index") != std::string::npos)
          ilike::stop("SMC with tree = …: a move with cut_factors = […] is not available with a tree.");
        if (name.find("factor_index") != std::string::npos)
          continue;
        if (name == "m_elements")
        {
          const RecipeValue &elements = entry[name];
          const std::string variable = elements["variable"].as_string();
          std::vector<double> rows = elements["rows"], columns = elements["columns"];
          std::vector<size_t> chosen;
          for (size_t i = 0; i < rows.size(); ++i)
            if (in_subtree_element(variable, long(rows[i]), long(columns[i])))
              chosen.push_back(i);
          if (chosen.empty())
          {
            keep = false;
            break;
          }
          RecipeValue filtered = RecipeValue::list();
          for (const std::string &field : elements.names())
          {
            const RecipeValue &column = elements[field];
            if (column.is_numeric() && (column.size() == rows.size()) && (field != "variable"))
            {
              std::vector<double> all = column, some;
              for (size_t i : chosen)
                some.push_back(all[i]);
              filtered.push_back(RecipeValue(some), field);
            }
            else
              filtered.push_back(column, field);
          }
          copy.push_back(filtered, name);
          continue;
        }
        copy.push_back(entry[name], name);
      }
      if (!keep)
      {
        if (node.moves_given)
          ilike::stop("SMC with tree = …: a move listed in " + node_name + "'s moves = […] changes no element of its subtree.");
        kept_entries[key].push_back(false);
        continue;
      }
      if (!entry.contains("m_elements"))
      {
        std::vector<std::string> variables;
        if (variables_of(entry, variables))
        {
          for (const std::string &variable : variables)
            if (!in_subtree_element(variable, -1, -1))
              keep = false;
        }
        else
          keep = (k == this->root);
        if (!keep && node.moves_given && !is_kernel)
          ilike::stop("SMC with tree = …: a move listed in " + node_name + "'s moves = […] changes variables outside its subtree.");
      }
      if (is_kernel)
      {
        if (!keep || entry.contains("m_elements"))
          ilike::stop("SMC with tree = …: " + node_name + "'s kernel must change variables of its subtree only, as one proposal "
                     "(not a scan of elements).");
        // (as get_smc_marginal: the mixture over the ancestors is a density of
        // the kernel's draw only when the kernel moves all the node holds)
        std::vector<std::string> moved;
        if ((node.weighting == "marginal") && variables_of(entry, moved))
          for (size_t d = 0; d < this->nodes.size(); ++d)
            if (this->in_subtree(d, k))
              for (const Owned &e : this->nodes[d].elements)
                if (std::find(moved.begin(), moved.end(), e.variable) == moved.end())
                  ilike::stop("SMC with tree = …: weighting = marginal needs a kernel that moves every variable of the node's subtree, and " +
                             node_name + "'s does not move " + e.variable + ". Use one kernel on all of them, or weighting = backward or "
                             "invariant.");
        kernel_entry = copy;
        has_kernel = true;
        kept_entries[key].push_back(false);
        continue;
      }
      kept_entries[key].push_back(keep);
      if (keep)
        kept.push_back(copy);
    }
    kept_lists[key] = kept;
  }
  for (const std::string &key : this->model.names())
  {
    const RecipeValue &value = this->model[key];
    auto found = kept_lists.find(key);
    if (found != kept_lists.end())
    {
      RecipeValue list = found->second;
      if (has_kernel && (key == "mh_proposal"))
        list.push_back(kernel_entry); // (the kernel last: the kernel sampler's K)
      if (list.size() > 0)
        result.push_back(list, key);
      continue;
    }
    if (key == "order_of_mcmc")
    {
      std::vector<double> order = value, kept_order;
      std::map<std::string, size_t> position;
      for (double code : order)
      {
        const int c = int(code);
        if ((c < 1) || (c > 4))
          ilike::stop("SMC with tree = …: internal error in the order of the moves.");
        const std::string kind = kinds[c];
        const size_t j = position[kind]++;
        auto entries = kept_entries.find(kind);
        if ((entries != kept_entries.end()) && (j < entries->second.size()) && entries->second[j])
          kept_order.push_back(code);
      }
      if (has_kernel)
        kept_order.push_back(1.0);
      // (none left: the node only reweights)
      result.push_back(RecipeValue(kept_order), key);
      continue;
    }
    if ((key == "kernel_only_moves") || (key == "smc_kernel"))
      ilike::stop("SMC with tree = …: the section's kernel = … is not available with a tree; give a node its own, "
                 "node(…, weighting = backward, kernel = k).");
    result.push_back(value, key);
  }
  if (has_kernel)
    result.push_back(RecipeValue(true), "smc_kernel");
  if ((node.weighting != "invariant") && !has_kernel)
    ilike::stop("SMC with tree = …: " + node_name + " has weighting = " + node.weighting + " but its kernel was not found.");
  return result;
}

// the node's first generation: each child's population resampled
// (multinomially: independent draws, so no permutation is needed) and
// joined, and the node's own elements drawn
std::vector<Parameters> DCSMC::merged_points(size_t k, RandomNumberGenerator &node_rng, size_t count) const
{
  const Node &node = this->nodes[k];
  const size_t N = (count > 0) ? count : this->particles_of(k);
  std::vector<Parameters> points(N);
  for (size_t i = 0; i < N; ++i)
    points[i] = this->template_point.deep_copy();
  for (size_t c : node.children)
  {
    const Node &child = this->nodes[c];
    if (!child.done || (child.points.size() == 0))
      ilike::stop("SMC with tree = …: internal error: a child was not run.");
    // the elements of the child's subtree
    std::vector<const Owned*> elements;
    std::function<void(size_t)> collect = [&](size_t d) {
      for (const Owned &e : this->nodes[d].elements)
        elements.push_back(&e);
      for (size_t g : this->nodes[d].children)
        collect(g);
    };
    collect(c);
    arma::colvec cumulative = arma::cumsum(arma::exp(child.log_weights - child.log_weights.max()));
    const double total = cumulative(cumulative.n_elem - 1);
    for (size_t i = 0; i < N; ++i)
    {
      const double u = runif(node_rng)*total;
      size_t j = size_t(std::upper_bound(cumulative.begin(), cumulative.end(), u) - cumulative.begin());
      if (j >= child.points.size())
        j = child.points.size() - 1;
      const Parameters &from = child.points[j];
      for (const Owned* e : elements)
        points[i][e->variable](size_t(e->row), size_t(e->column)) = from[e->variable](size_t(e->row), size_t(e->column));
    }
  }
  // its own elements, from its draw distribution
  if (node.proposal == Node::Proposal::generated)
  {
    for (size_t i = 0; i < N; ++i)
    {
      Parameters with = points[i];
      if (this->given_parameters != NULL)
        for (auto v = this->given_parameters->vector_begin(); v != this->given_parameters->vector_end(); ++v)
          if (with.find_vector(v->first) == NULL)
            with[v->first] = *v->second.first;
      Parameters drawn = node.proposal_simulate(node_rng, with);
      for (const Owned &e : node.elements)
      {
        const arma::mat* value = drawn.find_vector(e.variable);
        if ((value == NULL) || (size_t(e.row) >= value->n_rows) || (size_t(e.column) >= value->n_cols))
          ilike::stop("SMC with tree = …: a node's proposal did not draw " + this->element_name(e.variable, size_t(e.row), size_t(e.column)) + ".");
        points[i][e.variable](size_t(e.row), size_t(e.column)) = (*value)(size_t(e.row), size_t(e.column));
      }
    }
  }
  else
  {
    ElementDistributionFactor draws = node.own_distribution;
    if (node.proposal == Node::Proposal::element)
      draws = this->elements_with(k, node.proposal_family, node.proposal_a, node.proposal_b);
    else if ((k != this->root) && node.prior_given)
      draws = this->elements_with(k, node.prior_family, node.prior_a, node.prior_b);
    for (size_t i = 0; i < N; ++i)
      draws.simulate_into(node_rng, points[i]);
  }
  return points;
}

// a node's sampler, before its first generation is known (built on the
// main thread: the builder uses shared state)
bool DCSMC::mixture_split(size_t k) const
{
  return (this->nodes[k].mixture > 1) && (this->schedule_of(k).size() > 2);
}

const std::vector<double> &DCSMC::schedule_of(size_t k) const
{
  return this->nodes[k].schedule.empty() ? this->schedule : this->nodes[k].schedule;
}

SMC *DCSMC::make_sampler(size_t k, const std::string &results_name, size_t smc_iterations_to_store, bool parallel_in,
                         Stage stage)
{
  DCNodeTarget target = this->node_target(k);
  RecipeValue node_model = this->node_model(k, stage != Stage::first);
  // (DC-e) with mixture = k: the first stage on k·N particles from 0 to the
  // schedule's first point after 0, the rest on N from there; with no point
  // between 0 and 1, one stage on k·N particles
  const std::vector<double> &whole_schedule = this->schedule_of(k);
  std::vector<double> schedule = whole_schedule;
  size_t particles = this->particles_of(k);
  if (stage == Stage::first)
  {
    schedule = std::vector<double>{whole_schedule[0], whole_schedule[1]};
    particles *= this->nodes[k].mixture;
  }
  else if (stage == Stage::rest)
    schedule = std::vector<double>(whole_schedule.begin() + 1, whole_schedule.end());
  else
    particles *= this->nodes[k].mixture;
  this->node_data_a.emplace_back();
  this->node_data_b.emplace_back();
  const std::string weighting = (stage == Stage::first) ? std::string("invariant") : this->nodes[k].weighting;
  set_building_dc_node(&target);
  SMC *smc = NULL;
  try
  {
    if ((weighting == "backward") || (weighting == "marginal"))
    {
      // (DC-d, part 1) the kernel sampler (move, reweight, resample), its
      // annealing written as a section's sequence
      RecipeValue arguments = RecipeValue::list();
      arguments.push_back(RecipeValue(std::string(dc_power_variable)), "");
      arguments.push_back(RecipeValue(schedule), "");
      RecipeValue annealing = RecipeValue::list();
      annealing.push_back(RecipeValue(std::string("annealing")), "builtin");
      annealing.push_back(arguments, "arguments");
      RecipeValue sequences = RecipeValue::list();
      sequences.push_back(annealing, "");
      RecipeValue sequence = RecipeValue::list();
      sequence.push_back(sequences, "sequences");
      if (parallel_in)
        ilike::stop("SMC with tree = …: the root's particles in parallel are for weighting = invariant; " +
                   std::string("the node holding ") + this->nodes[k].label + " has weighting = " + weighting + ".");
      smc = get_smc_marginal(&this->node_rngs[k], this->data, node_model, this->parameters, this->algorithm_parameters,
                             particles, sequence, this->adaptive_target, RecipeValue::list(), smc_iterations_to_store,
                             results_name, &this->node_seeds[k], this->node_data_a.back(), this->node_data_b.back(),
                             weighting, this->mcmc_termination, this->mcmc_weights);
    }
    else
    {
      RecipeValue sequence = RecipeValue::list();
      sequence.push_back(RecipeValue(std::string("annealing")), "ilike_path_type");
      sequence.push_back(RecipeValue(std::string(dc_power_variable)), "ilike_path_variable");
      sequence.push_back(RecipeValue(schedule), "ilike_path_schedule");
      sequence.push_back(RecipeValue(std::vector<double>()), "ilike_path_factors");
      sequence.push_back(RecipeValue(true), "ilike_path_given_start");
      NestedSequence nested; // (no messages about the proposal)
      smc = get_smc_mcmc_move(&this->node_rngs[k], this->data, node_model, this->parameters, this->algorithm_parameters,
                              particles, this->mcmc_termination, this->mcmc_weights, sequence,
                              this->adaptive_target, RecipeValue::list(), smc_iterations_to_store, !results_name.empty(),
                              parallel_in, this->grain_size, results_name, &this->node_seeds[k], this->node_data_a.back(),
                              this->node_data_b.back(), &nested);
    }
  }
  catch (...)
  {
    set_building_dc_node(NULL);
    throw;
  }
  if (take_building_dc_node() != NULL)
  {
    delete smc;
    ilike::stop("SMC with tree = …: internal error: a node's target was not used.");
  }
  if (parallel_in && (this->number_of_threads > 0))
    smc->set_number_of_threads(this->number_of_threads);
  return smc;
}

// the evidence a sampler's run starts from (the root's: its children's)
void DCSMC::set_starting_log_evidence(SMC *smc, double value)
{
  if (SMCMCMCMove *move = dynamic_cast<SMCMCMCMove *>(smc))
    move->set_starting_log_evidence(value);
  else if (SMCGeneric *generic = dynamic_cast<SMCGeneric *>(smc))
    generic->set_starting_log_evidence(value);
  else
    ilike::stop("SMC with tree = …: internal error in a node's sampler.");
}

// (DC-e) a mixture merge's first stage: k·N merged tuples reweighed to the
// schedule's first point after 0 (the node's own target there), and N of them
// drawn multinomially by those weights, from the node's stream
std::vector<Parameters> DCSMC::run_mixture_stage(size_t k, SMC *first, double children, double &log_evidence)
{
  const size_t N = this->particles_of(k);
  set_starting_log_evidence(first, children);
  first->set_initial_particles(this->merged_points(k, this->node_rngs[k], N*this->nodes[k].mixture), true);
  std::unique_ptr<SMCOutput> output((this->given_parameters != NULL) ? first->run(*this->given_parameters) : first->run());
  log_evidence = output->log_likelihood;
  SMCMCMCMove *move = dynamic_cast<SMCMCMCMove *>(first);
  if (move == NULL)
    ilike::stop("SMC with tree = …: internal error in a node's mixture stage.");
  Particles &last = output->back();
  const size_t n = last.size();
  arma::colvec log_weights = (last.normalised_log_weights.n_elem == n) ? arma::colvec(last.normalised_log_weights)
                                                                         : arma::colvec(n, arma::fill::zeros);
  arma::colvec cumulative = arma::cumsum(arma::exp(log_weights - log_weights.max()));
  const double total = cumulative(cumulative.n_elem - 1);
  std::vector<Parameters> points;
  points.reserve(N);
  for (size_t i = 0; i < N; ++i)
  {
    const double u = runif(this->node_rngs[k])*total;
    size_t j = size_t(std::upper_bound(cumulative.begin(), cumulative.end(), u) - cumulative.begin());
    if (j >= n)
      j = n - 1;
    points.push_back(move->point_of(last, j));
  }
  return points;
}

// a node's run from its children's populations (which it then frees): its
// population and evidence. It touches only its own sampler, stream and
// population, and reads its children's, so nodes of which none is an
// ancestor of another may run at the same time.
void DCSMC::run_sampler(size_t k, SMC *smc, SMC *first)
{
  // (the run's evidence starts from the children's, so its own is the
  // subtree's: for the marginal sampler, whose estimate after a move is made
  // afresh, the only consistent way)
  double children = 0.0;
  for (size_t c : this->nodes[k].children)
    children += this->nodes[c].log_evidence;
  if (first != NULL)
  {
    // (DC-e) from the mixture stage's N, at the schedule's first point after 0
    double start = 0.0;
    std::vector<Parameters> points = this->run_mixture_stage(k, first, children, start);
    set_starting_log_evidence(smc, start);
    smc->set_initial_particles(points, true);
  }
  else
  {
    set_starting_log_evidence(smc, children);
    smc->set_initial_particles(this->merged_points(k, this->node_rngs[k], this->particles_of(k)*this->nodes[k].mixture), true);
  }
  std::unique_ptr<SMCOutput> output((this->given_parameters != NULL) ? smc->run(*this->given_parameters) : smc->run());
  SMCMCMCMove *move = dynamic_cast<SMCMCMCMove *>(smc);
  Node &node = this->nodes[k];
  double log_evidence = output->log_likelihood;
  Particles &last = output->back();
  const size_t n = last.size();
  node.points.clear();
  node.points.reserve(n);
  for (size_t i = 0; i < n; ++i)
    node.points.push_back((move != NULL) ? move->point_of(last, i) : last[i]->back().parameters);
  if (last.normalised_log_weights.n_elem == n)
    node.log_weights = last.normalised_log_weights;
  else
    node.log_weights = arma::colvec(n, arma::fill::value(-std::log(double(n))));
  node.log_evidence = log_evidence;
  node.done = true;
  // the children's populations are no longer needed
  for (size_t c : node.children)
  {
    std::vector<Parameters>().swap(this->nodes[c].points);
    this->nodes[c].log_weights.reset();
  }
}

void DCSMC::run_below_root()
{
  if (!this->parallel)
  {
    // one node at a time, children first, each sampler built when it runs
    for (size_t k : this->order)
    {
      if (k == this->root)
        continue;
      ilike::check_user_interrupt();
      const bool split = this->mixture_split(k);
      std::unique_ptr<SMC> first(split ? this->make_sampler(k, "", 2, false, Stage::first) : NULL);
      std::unique_ptr<SMC> smc(this->make_sampler(k, "", 2, false, split ? Stage::rest : Stage::whole));
      this->run_sampler(k, smc.get(), first.get());
    }
    return;
  }
  // (DC-c) every sampler built first, here; then the nodes in waves by
  // height, those of a wave at the same time (one per chunk)
  std::vector<std::unique_ptr<SMC>> samplers(this->nodes.size()), firsts(this->nodes.size());
  for (size_t k : this->order)
    if (k != this->root)
    {
      const bool split = this->mixture_split(k);
      if (split)
        firsts[k].reset(this->make_sampler(k, "", 2, false, Stage::first));
      samplers[k].reset(this->make_sampler(k, "", 2, false, split ? Stage::rest : Stage::whole));
    }
  std::vector<size_t> height(this->nodes.size(), 0);
  size_t tallest = 0;
  for (size_t k : this->order)
  {
    for (size_t c : this->nodes[k].children)
      height[k] = std::max(height[k], height[c] + 1);
    if (k != this->root)
      tallest = std::max(tallest, height[k]);
  }
  for (size_t h = 0; h <= tallest; ++h)
  {
    std::vector<size_t> wave;
    for (size_t k : this->order)
      if ((k != this->root) && (height[k] == h))
        wave.push_back(k);
    if (wave.empty())
      continue;
    const size_t groups = (this->number_of_threads > 0) ? this->number_of_threads : size_t(std::max(1u, std::thread::hardware_concurrency()));
    run_chunk_groups(0, wave.size(), true, std::min(groups, wave.size()),
                     [&](size_t, size_t a, size_t b) {
                       for (size_t i = a; i < b; ++i)
                       {
                         const size_t k = wave[i];
                         this->run_sampler(k, samplers[k].get(), firsts[k].get());
                         samplers[k].reset();
                         firsts[k].reset();
                       }
                     });
  }
}

// (DC-d) the tree's log evidence given the parameters (inside a factor),
// from the run's seed
double DCSMC::log_evidence(size_t run_seed, const Parameters &given)
{
  this->base_seed = run_seed;
  this->prepare(&given);
  this->run_below_root();
  std::unique_ptr<SMC> root(this->build_root("", 2));
  this->set_starting_log_evidence(root.get(), this->root_starting_log_evidence());
  std::unique_ptr<SMCOutput> output(root->run(given));
  this->given_parameters = NULL;
  return output->log_likelihood;
}

// the root's sampler with its first generation set; (DC-e) after its mixture
// stage, if it has one. root_starting_log_evidence() is then the evidence its
// run starts from.
SMC *DCSMC::build_root(const std::string &results_name, size_t smc_iterations_to_store)
{
  const size_t k = this->root;
  const bool parallel_root = this->parallel && (this->nodes[k].weighting == "invariant");
  double children = 0.0;
  for (size_t c : this->nodes[k].children)
    children += this->nodes[c].log_evidence;
  const bool split = this->mixture_split(k);
  std::unique_ptr<SMC> guard(this->make_sampler(k, results_name, smc_iterations_to_store, parallel_root,
                                                split ? Stage::rest : Stage::whole));
  if (split)
  {
    std::unique_ptr<SMC> first(this->make_sampler(k, "", 2, this->parallel, Stage::first));
    guard->set_initial_particles(this->run_mixture_stage(k, first.get(), children, this->root_start), true);
  }
  else
  {
    this->root_start = children;
    guard->set_initial_particles(this->merged_points(k, this->node_rngs[k], this->particles_of(k)*this->nodes[k].mixture), true);
  }
  return guard.release();
}

Rcpp::DataFrame DCSMC::nodes_table(double root_log_evidence) const
{
  const size_t K = this->nodes.size();
  Rcpp::IntegerVector node(K), parent(K);
  Rcpp::CharacterVector elements(K);
  Rcpp::NumericVector log_evidence(K);
  Rcpp::IntegerVector terms(K);
  for (size_t k = 0; k < K; ++k)
  {
    terms[k] = int(this->nodes[k].n_terms);
    node[k] = int(k + 1);
    parent[k] = (this->nodes[k].parent < 0) ? NA_INTEGER : int(this->nodes[k].parent + 1);
    elements[k] = this->nodes[k].label;
    log_evidence[k] = (k == this->root) ? root_log_evidence : this->nodes[k].log_evidence;
  }
  return Rcpp::DataFrame::create(Rcpp::Named("node") = node, Rcpp::Named("parent") = parent,
                                 Rcpp::Named("elements") = elements, Rcpp::Named("terms") = terms,
                                 Rcpp::Named("log_evidence") = log_evidence,
                                 Rcpp::Named("stringsAsFactors") = false);
}

}
