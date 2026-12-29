#include "factor_needs.h"
#include "hooks.h"
#include "laplace_approximation.h"
#include "bernoulli_factory.h"
#include "given_prior_proposal_kernel.h"
#include "pcn_langevin_proposal_kernel.h"
#include "subspace_basis.h"
#include "subspace_transform_component.h"
#include "pcn_proposal_kernel.h"
#include "transform.h"
#include <algorithm>
#include "recipe_internal.h"
#include "slice_mcmc.h"
#include "conditional_importance_mcmc.h"
#include "conditional_smc_mcmc.h"
#include "split_merge_mcmc.h"
#include "smc_generic.h"
#include "restricted_gibbs_proposal_kernel.h"
#include "plate_likelihood_estimator.h"
#include "likelihood_estimator.h"
#include "vector_factors.h"
#include "vector_index.h"
#include "sample_path_mcmc.h"
#include "composite_mcmc_adaptor.h"
#include "optimiser_proposal_kernel.h"
#include "averaged_path_step.h"
#include "ratio_estimating_mcmc.h"
#include "ratio_estimating_mh_mcmc.h"
#include "involution_proposal_kernel.h"
#include "involution_step.h"
#include "symmetric_scan_mcmc.h"
#include "exchange_ratio_step.h"
#include "annealed_latent_step.h"
#include "smc_path.h"
#include "averaged_latent_step.h"
#include "slice_point_proposal_kernel.h"
#include "choice_proposal_kernel.h"
#include "esjd_adaptor.h"
#include "hmc_proposal_kernel.h"
#include "multiple_try_step.h"
#include "delayed_rejection_mcmc.h"
#include "discrete_bouncy_mcmc.h"
#include "pdmp_mcmc.h"
#include "langevin_proposal_kernel.h"
#include "proximal_langevin_proposal_kernel.h"
#include "discrete_gradient_proposal_kernel.h"
#include "mixture_proposal_kernel.h"

// (MIS-4) a mixture's groups, 0-based (empty: none)
static std::vector<size_t> mixture_groups(const RecipeValue &node) {
  std::vector<size_t> groups;
  if (node.contains("groups"))
    for (double g : node["groups"].as_doubles())
      groups.push_back(size_t(g));
  return groups;
}

// (MP, dev/algorithms/kalman.md) the proposal of fit_proposal(): a t (df
// degrees of freedom; 0: a Gaussian) with the mean and covariance of draws
// from another run, or with a given mode and covariance (Laplace's), on the
// scale of the model's automatic transform, mixed with the model's prior
// (weight prior_weight), which bounds the weights of the points and covers
// what the other run missed. The draws are read as rows, their columns the
// variables' elements in order.
static IndependentProposalKernel *make_fitted_proposal(const RecipeValue &node, const RecipeValue &model, const RecipeValue &model_parameters)
{
  const std::vector<std::string> variables = node["variables"].as_strings();
  const double df = node["df"].as_double(), prior_weight = node["prior_weight"].as_double();
  std::unique_ptr<Transform> transform;
  if ((node["scale"].as_string() == "auto") && model.contains("laplace") && model["laplace"].contains("transform"))
    transform.reset(transform_from_recipe(model["laplace"]["transform"]));

  // the variables' shapes, from a draw of the prior; (C2600) with a flat prior,
  // which has none, the numbers of values in the run the proposal is fitted to
  // (vectors: a matrix read as x[i, j] stops there)
  Parameters first, second, shapes;
  arma::uword d = 0;
  const bool sized = node.contains("sizes");
  if (sized)
  {
    const std::vector<double> sizes = node["sizes"].as_doubles();
    for (size_t k = 0; k < variables.size(); ++k)
    {
      shapes[variables[k]] = arma::mat(arma::uword(sizes[k]), 1, arma::fill::zeros);
      d = d + arma::uword(sizes[k]);
    }
  }
  else
  {
    std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, model_parameters));
    RandomNumberGenerator rng;
    rng.seed(1);
    first = prior->independent_simulate(rng).deep_copy();
    second = prior->independent_simulate(rng);
  }
  for (const std::string &variable : sized ? std::vector<std::string>() : variables)
  {
    if (first.find_vector(variable) == NULL)
      ilike::stop("proposal: the fitted proposal has the parameter " + variable + ", which the model's prior does not draw.");
    shapes[variable] = first[variable];
    d = d + first[variable].n_elem;
    // (an intrinsic prior's draws are zeros)
    if ((prior_weight > 0.0) && arma::approx_equal(first[variable], second[variable], "absdiff", 0.0))
      ilike::stop("proposal: the prior of " + variable + " cannot be simulated (it is improper), so it cannot be a part of the proposal: "
           "use fit_proposal(..., prior_weight = 0).");
  }

  arma::colvec mean;
  arma::mat covariance;
  if (node.contains("mean"))
  {
    mean = arma::vectorise(node["mean"].as_matrix());
    covariance = node["covariance"].as_matrix();
  }
  else
  {
    const arma::mat draws = node["draws"].as_matrix();
    if (draws.n_cols != d)
      ilike::stop("proposal: the fitted proposal has " + std::to_string(draws.n_cols) + " parameter values, but the model's " +
           std::to_string(d) + ": was it fitted to a run of this model?");
    arma::colvec weights(draws.n_rows, arma::fill::value(1.0/double(draws.n_rows)));
    if (node.contains("weights"))
      weights = arma::vectorise(node["weights"].as_matrix());
    arma::mat z(draws.n_rows, d);
    Parameters point = shapes.deep_copy();
    for (arma::uword i = 0; i < draws.n_rows; ++i)
    {
      arma::uword offset = 0;
      for (const std::string &variable : variables)
      {
        const arma::uword rows = shapes[variable].n_rows, cols = shapes[variable].n_cols;
        point[variable] = arma::reshape(draws.row(i).subvec(offset, offset + rows*cols - 1).t(), rows, cols);
        offset = offset + rows*cols;
      }
      const arma::colvec moved = (transform == NULL) ? point.get_colvec(variables) : transform->transform(point).get_colvec(variables);
      if (moved.n_elem != d)
        ilike::stop("proposal: a parameter's automatic scale has fewer values than the parameter (a simplex or a correlation matrix), "
             "for which a fitted proposal is not available.");
      z.row(i) = moved.t();
    }
    if (!z.is_finite())
      ilike::stop("proposal: a draw is on or outside the boundary of its parameter's support, so it has no value on the unbounded scale.");
    mean = (weights.t()*z).t();
    const arma::mat deviations = z.each_row() - mean.t();
    covariance = deviations.t()*arma::diagmat(weights)*deviations/(1.0 - arma::accu(arma::square(weights)));
  }
  arma::mat factor;
  if ((mean.n_elem != d) || (covariance.n_rows != d) || (covariance.n_cols != d))
    ilike::stop("proposal: the fitted proposal's mean has " + std::to_string(mean.n_elem) + " values, but the model's parameters " +
         std::to_string(d) + ": was it fitted to a run of this model?");
  if (!covariance.is_finite() || !arma::chol(factor, arma::symmatu(covariance)))
    ilike::stop("proposal: the covariance of the draws is singular (more draws than parameters are needed, and every parameter must vary).");

  std::unique_ptr<LaplaceProposalKernel> fitted(new LaplaceProposalKernel(variables, shapes, mean, arma::symmatu(covariance), transform.get()));
  if (df > 0.0)
    fitted->set_degrees_of_freedom(df);
  if (prior_weight == 0.0)
    return fitted.release();
  std::string label = "component";
  while (first.find_vector(label) != NULL)
    label = label + "_";
  std::vector<IndependentProposalKernel *> components = {NULL, get_prior_as_proposal(model, model_parameters)};
  components[0] = fitted.release();
  return new MixtureProposalKernel(components, {1.0 - prior_weight, prior_weight}, ResamplingScheme::stratified,
                                   MixtureProposalKernel::Heuristic::balance, 1.0, label);
}

IndependentProposalKernel *
get_proposal(const RecipeValue &model, const RecipeValue &model_parameters, Data *data) {
  IndependentProposalKernel *proposal = NULL;
  std::vector<IndependentProposalKernel *> proposals;

  if (model.contains("is_proposal")) {
    RecipeValue is_proposals = model["is_proposal"];

    for (size_t i = 0; i < is_proposals.size(); ++i) {
      if ((is_proposals[i]).is_list()) {
        RecipeValue current_proposal = is_proposals[i];
        if (current_proposal.contains("is_fitted")) {
          proposal = make_fitted_proposal(current_proposal["is_fitted"], model, model_parameters);
        } else if (current_proposal.contains("is_mixture")) {
          // (dev/algorithms/smc.md MIS-1) proposal = mixture([...], ...)
          const RecipeValue &node = current_proposal["is_mixture"];
          std::vector<IndependentProposalKernel *> components;
          const RecipeValue &items = node["components"];
          for (size_t k = 0; k < items.size(); ++k)
            components.push_back(make_builtin_independent_proposal(items[k], BuiltinRole::ISProposal, model_parameters));
          std::string heuristic_name = node["heuristic"].as_string();
          MixtureProposalKernel::Heuristic heuristic = MixtureProposalKernel::Heuristic::balance;
          if (heuristic_name == "power")
            heuristic = MixtureProposalKernel::Heuristic::power;
          else if (heuristic_name == "maximum")
            heuristic = MixtureProposalKernel::Heuristic::maximum;
          else if (heuristic_name == "none")
            heuristic = MixtureProposalKernel::Heuristic::none;
          proposal = new MixtureProposalKernel(components,
                                               node["weights"].as_doubles(),
                                               resampling_scheme_from_name(node["allocation"].as_string(), "mixture"),
                                               heuristic,
                                               node.contains("power") ? node["power"].as_double() : 1.0,
                                               node["label"].as_string(),
                                               node.contains("label_given") && node["label_given"].as_bool(),
                                               mixture_groups(node),
                                               !(model.contains("mixture_gaussian") && !model["mixture_gaussian"].as_bool()));
        } else if (current_proposal.contains("is_proposal")) {
          RecipeValue proposal_info = current_proposal["is_proposal"];

          if ((proposal_info).is_list()) {
            if (proposal_info.contains("type") &&
                proposal_info.contains("variables")) {
              proposal = make_builtin_independent_proposal(proposal_info, BuiltinRole::ISProposal, model_parameters);
            } else {
              ilike::stop("Missing information for proposal in model file.");
            }
          } else {
            ilike::stop("Error in proposal section of model file.");
          }
        } else if (current_proposal.contains(
                       "evaluate_log_is_proposal") &&
                   current_proposal.contains(
                       "simulate_is_proposal") &&
                   current_proposal.contains("type")) {
          RecipeValue evaluate_log_is_proposal_value =
              current_proposal["evaluate_log_is_proposal"];
          RecipeValue simulate_is_proposal_value =
              current_proposal["simulate_is_proposal"];
          size_t type = current_proposal["type"];
          if (type == 1) {
            proposal = new CustomDistributionProposalKernel(
                (simulate_is_proposal_value).function_pointer<SimulateDistributionPtr>(),
                (evaluate_log_is_proposal_value).function_pointer<EvaluateLogDistributionPtr>());
          } else if (type == 2) {
            proposal = new CustomIndependentProposalKernel(
                (simulate_is_proposal_value).function_pointer<SimulateIndependentProposalPtr>(),
                (evaluate_log_is_proposal_value).function_pointer<EvaluateLogIndependentProposalPtr>());
          } else if (type == 3) {
            proposal = new CustomGuidedDistributionProposalKernel(
                (simulate_is_proposal_value).function_pointer<SimulateGuidedDistributionPtr>(),
                (evaluate_log_is_proposal_value).function_pointer<EvaluateLogGuidedDistributionPtr>(),
                data);
          } else if (type == 4) {
            proposal = new CustomGuidedIndependentProposalKernel(
                (simulate_is_proposal_value).function_pointer<SimulateGuidedIndependentProposalPtr>(),
                (evaluate_log_is_proposal_value).function_pointer<EvaluateLogGuidedIndependentProposalPtr>(),
                data);
          } else {
            ilike::stop("Functions read in for proposal are invalid.");
          }
        } else {
          ilike::stop("Invalid importance proposal. Maybe you specified a method to "
               "simulate from the proposal, but no method to evaluate it?");
        }
      } else {
        ilike::stop("Error in importance proposals section of model file.");
      }

      if (proposal != NULL) {
        proposals.push_back(proposal);
      }
    }
  }

  if (proposal == NULL) {
    ilike::stop("No proposal specified.");
  } else {
    if (proposals.size() == 1) {
      return proposal;
    } else {
      return new CompositeIndependentProposalKernel(proposals);
    }
  }
}

IndependentProposalKernel *get_prior_as_proposal(const RecipeValue &model,
                                                 const RecipeValue &model_parameters) {
  IndependentProposalKernel *proposal = NULL;
  std::vector<IndependentProposalKernel *> proposals;

  if (model.contains("factor")) {
    RecipeValue factors = model["factor"];

    for (size_t i = 0; i < factors.size(); ++i) {
      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];
        if (current_factor.contains("prior")) {
          if ((current_factor["prior"]).is_list()) {
            RecipeValue current_prior = current_factor["prior"];
            if (current_prior.contains("type") &&
                current_prior.contains("variables")) {
              proposal = make_builtin_independent_proposal(current_prior, BuiltinRole::Prior, model_parameters);
              proposals.push_back(proposal);
            } else {
              ilike::stop("Missing information for prior in model file.");
            }
          } else {
            ilike::stop("Error in factors section of model file.");
          }
        } else if ((current_factor.contains(
                       "evaluate_log_prior")) &&
                   (current_factor.contains("simulate_prior"))) {
          RecipeValue evaluate_log_prior_value = current_factor["evaluate_log_prior"];

          RecipeValue simulate_prior_value = current_factor["simulate_prior"];
          proposal = new CustomDistributionProposalKernel(
              (simulate_prior_value).function_pointer<SimulateDistributionPtr>(),
              (evaluate_log_prior_value).function_pointer<EvaluateLogDistributionPtr>());

          if (proposal != NULL) {
            proposals.push_back(proposal);
          }
        } else if (current_factor.contains("prior_reads_sequence") && current_factor.contains("evaluate_log_prior") &&
                   current_factor.contains("simulate_prior_given")) {
          // (PS-7) the prior drawn given the sequence's values
          static Parameters no_sequence_proposal_parameters;
          SequenceGivenPriorProposalKernel *given = new SequenceGivenPriorProposalKernel(
              current_factor["simulate_prior_given"].function_pointer<SimulateIndependentProposalPtr>(),
              current_factor["evaluate_log_prior"].function_pointer<EvaluateLogDistributionPtr>());
          given->set_proposal_parameters(&no_sequence_proposal_parameters);
          proposal = given;
          proposals.push_back(proposal);
        } else if (current_factor.contains("latent_field_prior") && current_factor.contains("evaluate_log_prior") &&
                   current_factor.contains("simulate_prior_given")) {
          // (L4) a latent field's prior, drawn given the parameters drawn
          // before it, with its own density (not the integrated variables'
          // priors, which also have simulate_prior_given: those stay out)
          static Parameters no_proposal_parameters;
          GivenPriorProposalKernel *given = new GivenPriorProposalKernel(
              current_factor["simulate_prior_given"].function_pointer<SimulateIndependentProposalPtr>(),
              current_factor["evaluate_log_prior"].function_pointer<EvaluateLogDistributionPtr>());
          given->set_proposal_parameters(&no_proposal_parameters);
          proposal = given;
          proposals.push_back(proposal);
        }
      } else {
        ilike::stop("Error in factors section of model file.");
      }
    }
  }

  if (proposal == NULL) {
    ilike::stop("No suitable prior to use as proposal.");
  }

  if (proposals.size() == 1) {
    return proposal;
  } else {
    return new CompositeIndependentProposalKernel(proposals);
  }
}


// The prior of an intrinsic field (x ~ besag(...), or gmrf(Q, s) with a
// singular Q) is improper and cannot be drawn from. Its simulator returns
// zeros, by design: an MCMC chain then has a place to start, and Laplace the
// shape of x. An algorithm whose first points are meant to be draws of the
// prior would take those zeros as the draws: every particle at 0 with equal
// weights in importance sampling, an SMC sampler started from a point mass.
// So such an algorithm calls this on the prior it is about to draw from. The
// lowering names the variables with a besag or gmrf prior (intrinsic_priors);
// one of them whose two draws are both all zeros is intrinsic (a proper gmrf
// gives two different draws).
// (C4950) prior p = density(simulate = ...) alone: it can be drawn from but not
// evaluated, so it makes no factor. Importance sampling and a particle filter
// that start from it need no more (it cancels in the weights); an algorithm
// that evaluates the target ran with no prior at all, without a message
void refuse_prior_without_density(const RecipeValue &model, const std::string &who)
{
  if (!model.contains("factor"))
    return;
  const RecipeValue factors = model["factor"];
  for (size_t i = 0; i < factors.size(); ++i)
    if (factors[i].is_list() && factors[i].contains("simulate_prior") && !factors[i].contains("prior") &&
        !factors[i].contains("evaluate_log_prior"))
      ilike::stop(who + " evaluates the prior, but factor " + std::to_string(i + 1) + " is a prior given only by its simulator "
           "(density(simulate = ...)): give its log density too, density(log = ..., simulate = ...).");
}

// (C5170) a file with a proposal or moves and no model: the target is 1
// everywhere, so the points were weighted by 1/q alone, whose integral is not
// finite, and a run that writes its results stopped looking for the factors'
// values. (Not for the filters: a state-space model need not have factors)
void refuse_no_model(const RecipeValue &model, const std::string &who)
{
  if (!model.contains("factor") || (model["factor"].size() == 0))
    ilike::stop(who + ": there is no model, so there is no target. Add a model section, or, if the model is in another file, give both files to compile().");
}

void refuse_intrinsic_prior_draws(const RecipeValue &model, IndependentProposalKernel *prior, const std::string &who, bool takes_proposal)
{
  if ((prior == NULL) || !model.contains("intrinsic_priors") || model["intrinsic_priors"].is_null())
    return;
  const std::vector<std::string> names = model["intrinsic_priors"].as_strings();
  if (names.empty())
    return;
  Parameters first, second;
  try
  {
    RandomNumberGenerator rng;
    rng.seed(1);
    first = prior->independent_simulate(rng).deep_copy();
    second = prior->independent_simulate(rng);
  }
  catch (...)
  {
    return; // (a prior that cannot be drawn here says so itself when the run draws from it)
  }
  for (const std::string &name : names)
  {
    if ((first.find_vector(name) == NULL) || (second.find_vector(name) == NULL))
      continue;
    const arma::mat &a = first[name];
    const arma::mat &b = second[name];
    if ((a.n_elem > 0) && !arma::any(arma::vectorise(a) != 0.0) && !arma::any(arma::vectorise(b) != 0.0))
      ilike::stop(who + ": the prior of " + name + " is an intrinsic field (besag, or gmrf with a singular precision matrix), which is improper "
           "and cannot be drawn from, so the first points cannot be draws of the prior: use MCMC with initial values" +
           std::string(takes_proposal ? ", or give a proposal distribution (proposal = ..., e.g. from fit_proposal(..., prior_weight = 0))." : "."));
  }
}

IndependentProposalKernel *
get_prior_as_simulate_only_proposal(const RecipeValue &model,
                                    const RecipeValue &model_parameters) {
  IndependentProposalKernel *proposal = NULL;
  std::vector<IndependentProposalKernel *> proposals;

  if (model.contains("factor")) {
    RecipeValue factors = model["factor"];

    for (size_t i = 0; i < factors.size(); ++i) {
      if ((factors[i]).is_list()) {
        RecipeValue current_factor = factors[i];
        if (current_factor.contains("prior")) {
          if ((current_factor["prior"]).is_list()) {
            RecipeValue current_prior = current_factor["prior"];
            if (current_prior.contains("type") &&
                current_prior.contains("variables")) {
              proposal = make_builtin_independent_proposal(current_prior, BuiltinRole::Prior, model_parameters);
              proposals.push_back(proposal);
            } else {
              ilike::stop("Missing information for prior in model file.");
            }
          } else {
            ilike::stop("Error in factors section of model file.");
          }
        } else if (current_factor.contains("simulate_prior")) {
          RecipeValue simulate_prior_value = current_factor["simulate_prior"];
          proposal = new CustomDistributionProposalKernel(
              (simulate_prior_value).function_pointer<SimulateDistributionPtr>());

          if (proposal != NULL) {
            proposals.push_back(proposal);
          }
        } else if (current_factor.contains("prior_reads_sequence") && current_factor.contains("evaluate_log_prior") &&
                   current_factor.contains("simulate_prior_given")) {
          // (PS-7) the prior drawn given the sequence's values
          static Parameters no_sequence_proposal_parameters;
          SequenceGivenPriorProposalKernel *given = new SequenceGivenPriorProposalKernel(
              current_factor["simulate_prior_given"].function_pointer<SimulateIndependentProposalPtr>(),
              current_factor["evaluate_log_prior"].function_pointer<EvaluateLogDistributionPtr>());
          given->set_proposal_parameters(&no_sequence_proposal_parameters);
          proposal = given;
          proposals.push_back(proposal);
        } else if (current_factor.contains("simulate_prior_given")) {
          // the prior of a variable integrated out (dev/plan.md 3.21, step
          // (b)), simulated given the outer parameters: the kernel merges
          // its (empty) proposal parameters with them
          static Parameters no_proposal_parameters;
          CustomIndependentProposalKernel *given = new CustomIndependentProposalKernel(
              (current_factor["simulate_prior_given"]).function_pointer<SimulateIndependentProposalPtr>());
          given->set_proposal_parameters(&no_proposal_parameters);
          proposal = given;
          proposals.push_back(proposal);
        }
      } else {
        ilike::stop("Error in factors section of model file.");
      }
    }
  }

  if (proposal == NULL) {
    ilike::stop("No suitable prior to use as proposal.");
  } else {
    if (proposals.size() == 1) {
      return proposal;
    } else {
      return new CompositeIndependentProposalKernel(proposals);
    }
  }
}

// choose([...]) (dev/plan.md 3.19 stage S4, C224): the components with their
// own SMC adaptors, and the ChoiceAdaptor tuning each particle's index, with
// the kernels' costs (given, or a random walk 1, langevin and barker 2 (a
// density and a gradient), hmc its steps + 1)
static ProposalKernel *make_choice_proposal(const RecipeValue &node, const RecipeValue &model_parameters) {
  const RecipeValue &items = node["components"];
  std::vector<ProposalKernel*> components;
  std::vector<double> costs;
  for (size_t k = 0; k < items.size(); ++k) {
    ProposalKernel *component = make_builtin_proposal(items[k], BuiltinRole::MHProposal, model_parameters);
    if (node.contains("component_smc_adaptors")) {
      const RecipeValue &adaptor = node["component_smc_adaptors"][k];
      if (adaptor.is_list() && (adaptor.size() > 0)) {
        RecipeValue wrapper = RecipeValue::list();
        wrapper.push_back(adaptor, "smc_adaptor");
        attach_smc_adaptor(component, wrapper, model_parameters);
      }
    }
    double cost = 1.0;
    if (HMCProposalKernel *hamiltonian = dynamic_cast<HMCProposalKernel*>(component))
      cost = double(hamiltonian->get_steps()) + 1.0;
    else if ((dynamic_cast<LangevinProposalKernel*>(component) != NULL) ||
             (dynamic_cast<BarkerDynamicsProposalKernel*>(component) != NULL))
      cost = 2.0;
    costs.push_back(cost);
    components.push_back(component);
  }
  if (node.contains("cost"))
    costs = node["cost"].as_doubles();
  double change = node.contains("change") ? node["change"].as_double() : 0.1;
  ChoiceProposalKernel *choice = new ChoiceProposalKernel(components);
  choice->set_smc_adaptor(new ChoiceAdaptor(node["variables"].as_string(), costs, change, false));
  return choice;
}

// (C3810) an annealed move makes the estimate of a factor again from the same
// random numbers wherever it changes the factor's parameters: they are part
// of the state, and the move leaves the extended target invariant, but only a
// proposal of another move (one of its kernel's, or on its own) makes new
// ones. With none the chain is not ergodic: it stays with the estimate that
// its first random numbers give. Warned in MCMC(); in SMC every particle has
// random numbers of its own from the start, and its weight counts them.
static const AnnealedLatentStep* annealed_step_of(MCMC* move)
{
  if (RatioEstimatingMCMC* symmetric = dynamic_cast<RatioEstimatingMCMC*>(move))
    return dynamic_cast<const AnnealedLatentStep*>(symmetric->estimated_ratio().get_step());
  if (RatioEstimatingMHMCMC* general = dynamic_cast<RatioEstimatingMHMCMC*>(move))
    return dynamic_cast<const AnnealedLatentStep*>(general->estimated_ratio().get_step());
  return NULL;
}
static void warn_of_estimates_kept(const std::vector<MCMC*> &moves, const std::vector<std::vector<size_t>> &own,
                                   const std::vector<LikelihoodEstimator*> &factors, const RecipeValue &model)
{
  std::vector<bool> changed(factors.size(), false), renewed(factors.size(), false);
  for (size_t m = 0; m < moves.size(); ++m)
  {
    const bool annealed = annealed_step_of(moves[m]) != NULL;
    for (size_t f : own[m])
      if ((f < factors.size()) && (factors[f] != NULL) && factors[f]->value_is_estimated())
        (annealed ? changed : renewed)[f] = true;
  }
  std::string names;
  for (size_t f = 0; f < factors.size(); ++f)
    if (changed[f] && !renewed[f])
    {
      std::vector<std::string> given;
      if (model.contains("factor_names") && model["factor_names"].is_string())
        given = model["factor_names"].as_strings();
      names += (names.empty() ? "" : ", ") + (((f < given.size()) && !given[f].empty()) ? given[f] : std::to_string(f + 1));
    }
  if (!names.empty())
    ilike::warning("annealed(...): the estimate of factor " + names + " is made again from the same random numbers at every use of the move, and no "
                  "other move makes new ones, so the chain keeps those that it starts with and its results are wrong. Add a move that does, "
                  "such as metropolis(norm_rw(...)) on the same parameters.");
}

// (C1765) a move on a whole variable in loops to a model indicator: the
// lowering's active_indicator and active_dimension on the proposal's entry;
// kernels that can leave the entries beyond the indicator unchanged
static void set_proposal_active_indicator(ProposalKernel *proposal, const RecipeValue &proposal_info) {
  if ((proposal == NULL) || !proposal_info.is_list() || !proposal_info.contains("active_indicator"))
    return;
  proposal->set_active_indicator(proposal_info["variables"].as_string(), proposal_info["active_indicator"].as_string(),
                                 size_t(proposal_info["active_dimension"].as_double()));
}

ProposalKernel *get_mh_proposal(const RecipeValue &current_proposal,
                                const RecipeValue &model_parameters, Data *data) {
  ProposalKernel *proposal;
  if (current_proposal.contains("mh_proposal")) {
    RecipeValue proposal_info = current_proposal["mh_proposal"];

    if ((proposal_info).is_list()) {
      if (proposal_info.contains("type") && (proposal_info["type"].as_string() == "choose")) {
        proposal = make_choice_proposal(proposal_info, model_parameters);
      } else if (proposal_info.contains("type") &&
          proposal_info.contains("variables")) {
        proposal = make_builtin_proposal(proposal_info, BuiltinRole::MHProposal, model_parameters);
        set_proposal_active_indicator(proposal, proposal_info);
      } else {
        ilike::stop("Missing information for proposal in model file.");
      }
    } else {
      ilike::stop("Error in proposal section of model file.");
    }
  } else if (current_proposal.contains(
                 "evaluate_log_mh_proposal") &&
             current_proposal.contains("simulate_mh_proposal") &&
             current_proposal.contains("type")) {
    RecipeValue evaluate_log_mh_proposal_value =
        current_proposal["evaluate_log_mh_proposal"];
    RecipeValue simulate_mh_proposal_value = current_proposal["simulate_mh_proposal"];
    size_t type = current_proposal["type"];
    if (type == 1) {
      proposal = new CustomNoParamsProposalKernel(
          (simulate_mh_proposal_value).function_pointer<SimulateNoParamsMCMCProposalPtr>(),
          (evaluate_log_mh_proposal_value).function_pointer<EvaluateLogNoParamsMCMCProposalPtr>());
    } else if (type == 2) {
      proposal = new CustomProposalKernel(
          (simulate_mh_proposal_value).function_pointer<SimulateMCMCProposalPtr>(),
          (evaluate_log_mh_proposal_value).function_pointer<EvaluateLogMCMCProposalPtr>());
    } else if (type == 3) {
      proposal = new CustomGuidedNoParamsProposalKernel(
          (simulate_mh_proposal_value).function_pointer<SimulateGuidedNoParamsMCMCProposalPtr>(),
          (evaluate_log_mh_proposal_value).function_pointer<EvaluateLogGuidedNoParamsMCMCProposalPtr>(),
          data);
    } else if (type == 4) {
      proposal = new CustomGuidedProposalKernel(
          (simulate_mh_proposal_value).function_pointer<SimulateGuidedMCMCProposalPtr>(),
          (evaluate_log_mh_proposal_value).function_pointer<EvaluateLogGuidedMCMCProposalPtr>(),
          data);
    } else {
      ilike::stop("Functions read in for proposal are invalid.");
    }
  } else {
    ilike::stop("Invalid mh proposal. Maybe you specified a method to simulate from "
         "the proposal, but no method to evaluate it?");
  }

  if (proposal == NULL) {
    ilike::stop("No suitable proposal found in model file.");
  } else {
    return proposal;
  }
}

// (C539, mcmc-kernels.md Q1) langevin(…, prox = …): the prox map, the
// gradient of the statements it covers (prox = prior) or the factors it
// covers (a user's prox), given to the proximal kernel
// (C545, mcmc-kernels.md F7) a categorical's one-hot gradient, for
// gibbs_with_gradients and discrete_langevin
static void attach_onehot(ProposalKernel *proposal, const RecipeValue &info, Data *data)
{
  if (!info.contains("onehot"))
    return;
  DiscreteGradientProposalKernel *kernel = dynamic_cast<DiscreteGradientProposalKernel*>(proposal);
  if (kernel == NULL)
    ilike::stop("gibbs_with_gradients or discrete_langevin: the move's kernel is missing.");
  kernel->set_onehot(info["onehot"]["function"].function_pointer<OneHotGradientPtr>(), size_t(info["onehot"]["categories"].as_double()), data);
}

static void attach_prox(ProposalKernel *proposal, const RecipeValue &info, Data *data)
{
  if (!info.contains("langevin_prox"))
    return;
  ProximalLangevinProposalKernel *kernel = dynamic_cast<ProximalLangevinProposalKernel*>(proposal);
  if (kernel == NULL)
    ilike::stop("langevin(…, prox = …): the move's kernel is missing.");
  if (proposal->get_transform() != NULL)
    ilike::stop("langevin(…, prox = …): the prox map is in the variable's own coordinates, so transform = … is not available with it.");
  const RecipeValue &prox = info["langevin_prox"];
  ProxGradientPtr covered_gradient = prox.contains("gradient") ? prox["gradient"].function_pointer<ProxGradientPtr>() : NULL;
  std::vector<size_t> covered;
  if (prox.contains("factors"))
  {
    arma::mat numbers = prox["factors"].as_matrix();
    for (arma::uword k = 0; k < numbers.n_elem; ++k)
      covered.push_back(size_t(numbers(k)) - 1);
  }
  kernel->set_prox(prox["function"].function_pointer<ProxMapPtr>(), covered_gradient, data, covered);
}

ProposalKernel *get_unadjusted_proposal(const RecipeValue &current_proposal,
                                        const RecipeValue &model_parameters,
                                        Data *data) {
  ProposalKernel *proposal;
  if (current_proposal.contains("unadjusted_proposal")) {
    RecipeValue proposal_info = current_proposal["unadjusted_proposal"];

    if ((proposal_info).is_list()) {
      if (proposal_info.contains("type") &&
          proposal_info.contains("variables")) {
        proposal = make_builtin_proposal(proposal_info, BuiltinRole::UnadjustedProposal, model_parameters);
        set_proposal_active_indicator(proposal, proposal_info); // (C1766)
      } else {
        ilike::stop("Missing information for proposal in model file.");
      }
    } else {
      ilike::stop("Error in proposal section of model file.");
    }
  } else if (current_proposal.contains(
                 "simulate_unadjusted_proposal") &&
             current_proposal.contains("type")) {
    RecipeValue simulate_unadjusted_proposal_value =
        current_proposal["simulate_unadjusted_proposal"];
    size_t type = current_proposal["type"];
    if (type == 1) {
      proposal = new CustomNoParamsProposalKernel(
          (simulate_unadjusted_proposal_value).function_pointer<SimulateNoParamsMCMCProposalPtr>());
    } else if (type == 2) {
      proposal = new CustomProposalKernel(
          (simulate_unadjusted_proposal_value).function_pointer<SimulateMCMCProposalPtr>());
    } else if (type == 3) {
      proposal = new CustomGuidedNoParamsProposalKernel(
          (simulate_unadjusted_proposal_value).function_pointer<SimulateGuidedNoParamsMCMCProposalPtr>(),
          data);
    } else if (type == 4) {
      proposal = new CustomGuidedProposalKernel(
          (simulate_unadjusted_proposal_value).function_pointer<SimulateGuidedMCMCProposalPtr>(),
          data);
    } else {
      ilike::stop("Functions read in for proposal are invalid.");
    }
  } else {
    ilike::stop("Invalid mh proposal. Maybe you specified a method to simulate from "
         "the proposal, but no method to evaluate it?");
  }

  if (proposal == NULL) {
    ilike::stop("No suitable proposal found in model file.");
  } else {
    return proposal;
  }
}

IndependentProposalKernel *get_imh_proposal(const RecipeValue &current_proposal,
                                            const RecipeValue &model_parameters,
                                            Data *data) {
  IndependentProposalKernel *proposal;
  if (current_proposal.contains("imh_proposal")) {
    RecipeValue proposal_info = current_proposal["imh_proposal"];

    if ((proposal_info).is_list()) {
      if (proposal_info.contains("type") &&
          proposal_info.contains("variables")) {
        proposal = make_builtin_independent_proposal(proposal_info, BuiltinRole::IMHProposal, model_parameters);
      } else {
        ilike::stop("Missing information for proposal in model file.");
      }
    } else {
      ilike::stop("Error in proposal section of model file.");
    }
  } else if (current_proposal.contains(
                 "evaluate_log_imh_proposal") &&
             current_proposal.contains("simulate_imh_proposal") &&
             current_proposal.contains("type")) {
    RecipeValue evaluate_log_imh_proposal_value =
        current_proposal["evaluate_log_imh_proposal"];
    RecipeValue simulate_imh_proposal_value = current_proposal["simulate_imh_proposal"];
    size_t type = current_proposal["type"];
    if (type == 1) {
      proposal = new CustomDistributionProposalKernel(
          (simulate_imh_proposal_value).function_pointer<SimulateDistributionPtr>(),
          (evaluate_log_imh_proposal_value).function_pointer<EvaluateLogDistributionPtr>());
    } else if (type == 2) {
      proposal = new CustomIndependentProposalKernel(
          (simulate_imh_proposal_value).function_pointer<SimulateIndependentProposalPtr>(),
          (evaluate_log_imh_proposal_value).function_pointer<EvaluateLogIndependentProposalPtr>());
    } else if (type == 3) {
      proposal = new CustomGuidedDistributionProposalKernel(
          (simulate_imh_proposal_value).function_pointer<SimulateGuidedDistributionPtr>(),
          (evaluate_log_imh_proposal_value).function_pointer<EvaluateLogGuidedDistributionPtr>(),
          data);
    } else if (type == 4) {
      proposal = new CustomGuidedIndependentProposalKernel(
          (simulate_imh_proposal_value).function_pointer<SimulateGuidedIndependentProposalPtr>(),
          (evaluate_log_imh_proposal_value).function_pointer<EvaluateLogGuidedIndependentProposalPtr>(),
          data);
    } else {
      ilike::stop("Functions read in for proposal are invalid.");
    }
  } else {
    ilike::stop("Invalid imh proposal. Maybe you specified a method to simulate from "
         "the proposal, but no method to evaluate it?");
  }

  if (proposal == NULL) {
    ilike::stop("No suitable prior to use as proposal.");
  } else {
    return proposal;
  }
}

SymmetricProposalKernel *get_m_proposal(const RecipeValue &current_proposal,
                                        const RecipeValue &model_parameters,
                                        Data *data) {
  SymmetricProposalKernel *proposal;
  if (current_proposal.contains("m_proposal")) {
    RecipeValue proposal_info = current_proposal["m_proposal"];

    if ((proposal_info).is_list()) {
      if (proposal_info.contains("type") &&
          proposal_info.contains("variables")) {
        proposal = make_builtin_symmetric_proposal(proposal_info, BuiltinRole::MProposal, model_parameters);
        set_proposal_active_indicator(proposal, proposal_info);
      } else {
        ilike::stop("Missing information for proposal in model file.");
      }
    } else {
      ilike::stop("Error in proposal section of model file.");
    }
  } else if (current_proposal.contains("simulate_m_proposal") &&
             current_proposal.contains("type")) {
    RecipeValue simulate_m_proposal_value = current_proposal["simulate_m_proposal"];
    size_t type = current_proposal["type"];
    if (type == 1) {
      proposal = new CustomNoParamsSymmetricProposalKernel(
          (simulate_m_proposal_value).function_pointer<SimulateNoParamsMCMCProposalPtr>());
    } else if (type == 2) {
      proposal = new CustomSymmetricProposalKernel(
          (simulate_m_proposal_value).function_pointer<SimulateMCMCProposalPtr>());
    } else if (type == 3) {
      proposal = new CustomGuidedNoParamsSymmetricProposalKernel(
          (simulate_m_proposal_value).function_pointer<SimulateGuidedNoParamsMCMCProposalPtr>(),
          data);
    } else if (type == 4) {
      proposal = new CustomGuidedSymmetricProposalKernel(
          (simulate_m_proposal_value).function_pointer<SimulateGuidedMCMCProposalPtr>(), data);
    } else {
      ilike::stop("Functions read in for proposal are invalid.");
    }
  } else {
    ilike::stop("Invalid m proposal. Maybe you specified a method to simulate from "
         "the proposal, but no method to evaluate it?");
  }

  if (proposal == NULL) {
    ilike::stop("No suitable proposal found in model file.");
  } else {
    return proposal;
  }
}

MCMCTermination *make_mcmc_termination(const RecipeValue &model_parameters,
                                       const RecipeValue &mcmc_termination_method) {
  if (!(mcmc_termination_method.contains("method") || mcmc_termination_method.contains("type")))
    ilike::stop("No valid method found for MCMC termination.");
  return make_builtin_mcmc_termination(mcmc_termination_method, model_parameters);
}

// (mcmc-kernels.md BA-1) accept = barker on a move: its entry's "acceptance"
// (rule = "barker"); the move refuses a rule other than Metropolis if its
// accept step cannot take one
static void set_move_acceptance(MCMC *mcmc, const RecipeValue &proposal_info) {
  if (!proposal_info.is_list() || !proposal_info.contains("acceptance"))
    return;
  const RecipeValue &acceptance = proposal_info["acceptance"];
  const std::string rule = acceptance["rule"].as_string();
  if (rule == "barker")
    mcmc->set_acceptance(AcceptanceTest(AcceptanceRule::barker));
  else if (rule == "portkey") // (BA-2)
  {
    const double beta = acceptance["beta"].as_double();
    if (!(beta > 0.0) || !(beta <= 1.0))
      ilike::stop("accept = portkey(beta = …): beta is in (0, 1].");
    mcmc->set_acceptance(AcceptanceTest(AcceptanceRule::portkey, beta));
  }
  else if (rule != "metropolis")
    ilike::stop("accept = " + rule + ": the acceptance rules are metropolis, barker and portkey(beta = …).");
}

// (unbiased MCMC, unbiased-mcmc.md UM-7 (C)) coupling = … on a move: its
// entry's "coupling" (kind, and eta for maximal), read only by unbiased MCMC
static void set_move_coupling(MCMC *mcmc, const RecipeValue &proposal_info) {
  if (!proposal_info.is_list() || !proposal_info.contains("coupling"))
    return;
  const RecipeValue &entry = proposal_info["coupling"];
  const std::string kind = entry["kind"].as_string();
  Coupling coupling;
  if (kind == "automatic")
    coupling.kind = CouplingKind::automatic;
  else if (kind == "reflection")
    coupling.kind = CouplingKind::reflection;
  else if (kind == "maximal")
    coupling.kind = CouplingKind::maximal;
  else if (kind == "common")
    coupling.kind = CouplingKind::common;
  else if (kind == "w2")
    coupling.kind = CouplingKind::w2;
  else if (kind == "gcrn")
    coupling.kind = CouplingKind::gcrn;
  else if (kind == "gcrefl")
    coupling.kind = CouplingKind::gcrefl;
  else if (kind == "maximal_then_common")
    coupling.kind = CouplingKind::maximal_then_common;
  else
    ilike::stop("coupling = " + kind + ": the couplings are automatic, reflection, maximal (or maximal(eta = …)), common, w2, gcrn, gcrefl "
         "and maximal_then_common.");
  // (UM-27.2) reflection(accept = maximal), maximal(accept = maximal)
  if (entry.contains("accept"))
    coupling.maximal_accept = (entry["accept"].as_string() == "maximal");
  if (entry.contains("switch"))
  {
    coupling.switch_distance = entry["switch"].as_double();
    if (!(coupling.switch_distance > 0.0) || !std::isfinite(coupling.switch_distance))
      ilike::stop("coupling = " + kind + "(switch = …): switch is a positive distance.");
  }
  if (entry.contains("eta"))
  {
    coupling.eta = entry["eta"].as_double();
    if (!(coupling.eta > 0.0) || !(coupling.eta <= 1.0))
      ilike::stop("coupling = maximal(eta = …): eta is in (0, 1].");
  }
  mcmc->set_coupling(coupling);
}

// (DA1, mcmc-kernels.md DA) the stages of delayed acceptance: each move with
// screen = […] gets its screens (the move's priors joining the first unless
// screen_prior = false: a screen without the prior would spend the later
// stages on proposals the prior rejects); the last stage is its own factors.
// A surrogate (a factor outside the target, model$factor[[k]]$surrogate) is
// evaluated by nothing else, so (i) a move without it in its screens has it
// as a cut factor (evaluated again after the move is accepted: the moved
// variables may be ones it reads), and (ii) the moves' surrogates are
// evaluated at the start of each chain (returned, for make_mcmc to set on the
// move it returns: set_surrogate_index)
static std::vector<size_t> set_move_stages(const std::vector<MCMC*> &moves, std::vector<MoveFactors> &move_factors,
                                           const RecipeValue &model) {
  if (!model.contains("factor") || !model["factor"].is_list())
    return std::vector<size_t>();
  const RecipeValue &factors = model["factor"];
  auto is_surrogate = [&factors](size_t k) {
    return (k < factors.size()) && factors[k].is_list() && factors[k].contains("surrogate");
  };
  auto is_prior = [&factors](size_t k) {
    return (k < factors.size()) && factors[k].is_list() &&
           (factors[k].contains("prior") || factors[k].contains("evaluate_log_prior"));
  };
  std::vector<size_t> surrogates;
  for (size_t k = 0; k < factors.size(); ++k)
    if (is_surrogate(k))
      surrogates.push_back(k);
  bool any_screen = false;
  for (const MoveFactors &mf : move_factors)
    if (!mf.screens.empty())
      any_screen = true;
  if (surrogates.empty() && !any_screen)
    return std::vector<size_t>();
  if (moves.size() != move_factors.size())
    ilike::stop("screen = […] and surrogate factors: not available with moves on elements (for (…) move …) yet.");
  for (const MoveFactors &mf : move_factors)
    if (mf.unadjusted)
      ilike::stop("surrogate factors and screen = […]: not available with unadjusted moves in the same algorithm yet "
           "(an unadjusted move leaves the surrogates' values out of date).");
  std::vector<size_t> screened; // the surrogates some move's screens read
  for (size_t m = 0; m < moves.size(); ++m) {
    MoveFactors &mf = move_factors[m];
    for (size_t k : mf.used)
      if (is_surrogate(k))
        ilike::stop(mf.label + ": factor " + std::to_string(k + 1) + " is a surrogate, which is not part of the target: "
             "a move uses it only in screen = […].");
    if (mf.screens.empty())
      continue;
    std::vector<std::vector<size_t>> screens = mf.screens;
    if (mf.screen_prior)
      for (size_t k : mf.used)
        if (is_prior(k) && (std::find(screens[0].begin(), screens[0].end(), k) == screens[0].end()))
          screens[0].push_back(k);
    for (const std::vector<size_t> &stage : screens) {
      if (stage.empty())
        ilike::stop(mf.label + ": a stage of screen = […] lists no factors.");
      for (size_t k : stage) {
        if (k >= factors.size())
          ilike::stop(mf.label + ": screen = […]: " + std::to_string(k + 1) + " is not the number of a factor in the model.");
        if (is_surrogate(k) && (std::find(screened.begin(), screened.end(), k) == screened.end()))
          screened.push_back(k);
        if (!is_surrogate(k) && (std::find(mf.used.begin(), mf.used.end(), k) == mf.used.end()))
          ilike::stop(mf.label + ": screen = […]: factor " + std::to_string(k + 1) + " is neither a surrogate nor one of the move's factors.");
      }
    }
    moves[m]->set_acceptance_screens(screens);
    if (mf.refresh_given)
      moves[m]->set_refresh_screens(mf.refresh); // (DA6)
    // (Q-DA6) MCMC(): estimated surrogates refreshed unless refresh is given
    moves[m]->set_refresh_estimated_by_default(model.contains("ilike_refresh_by_default") &&
                                               model["ilike_refresh_by_default"].as_bool());
    // (DA2) gradient = […]: factors of the move's stages (a surrogate of its
    // screens, or one of its own factors)
    if (!mf.gradient.empty()) {
      for (size_t k : mf.gradient) {
        bool staged = (std::find(mf.used.begin(), mf.used.end(), k) != mf.used.end());
        for (const std::vector<size_t> &stage : screens)
          if (std::find(stage.begin(), stage.end(), k) != stage.end())
            staged = true;
        if (!staged)
          ilike::stop(mf.label + ": gradient = […]: factor " + std::to_string(k + 1) + " is in none of the move's stages "
               "(its screens and its own factors).");
      }
      moves[m]->set_gradient_factors(mf.gradient);
    }
    // (DA4) pass(eps, A): only SMC with MCMC moves has a population to pilot
    if (!mf.pass_variable.empty()) {
      if (!model.contains("ilike_pass_allowed"))
        ilike::stop(mf.label + ": smc_adapt = pass(" + mf.pass_variable + ", …) chooses the screen's tolerance from the particles "
             "of SMC_with_MCMC; other algorithms take a fixed tolerance.");
      moves[m]->set_screen_pass(mf.pass_variable, mf.pass_count, mf.pass_reuse);
    }
  }
  // (i) the other moves refresh the surrogates they do not screen with
  for (size_t m = 0; m < moves.size(); ++m) {
    MoveFactors &mf = move_factors[m];
    std::vector<size_t> own;
    for (const std::vector<size_t> &stage : mf.screens)
      own.insert(own.end(), stage.begin(), stage.end());
    std::vector<size_t> cut = mf.cut;
    bool added = false;
    for (size_t k : screened)
      if ((std::find(own.begin(), own.end(), k) == own.end()) && (std::find(cut.begin(), cut.end(), k) == cut.end())) {
        cut.push_back(k);
        added = true;
      }
    if (added) {
      VectorIndex cut_index(cut);
      moves[m]->set_cut_index(&cut_index);
      mf.cut = cut;
    }
  }
  // (ii) evaluated at each chain's start (by make_mcmc, on the move it returns)
  return screened;
}

// (BA-2) every move whose factors include bernoulli_factory factors gets
// their coins (the factor's recipe entry, model$factor[[k]]$bernoulli_factory,
// holds its flip and which bound it is); the move refuses them unless it has
// Barker's rule or portkey and is a Metropolis or Metropolis-Hastings move
static void set_move_bernoulli_factories(const std::vector<MCMC*> &moves, const std::vector<MoveFactors> &move_factors,
                                         const RecipeValue &model, const Data *data) {
  if (!model.contains("factor") || !model["factor"].is_list())
    return;
  const RecipeValue &factors = model["factor"];
  bool any = false;
  // (BA-4) a factor with points = m is an estimate, not a coin
  auto is_coin = [&factors](size_t k) {
    return (k < factors.size()) && factors[k].is_list() && factors[k].contains("bernoulli_factory") &&
           !factors[k]["bernoulli_factory"].contains("points");
  };
  for (size_t k = 0; k < factors.size(); ++k)
    if (is_coin(k))
      any = true;
  if (!any)
    return;
  if (moves.size() != move_factors.size())
    ilike::stop("bernoulli_factory: the moves' factors are not known (moves on elements cannot use bernoulli_factory factors).");
  for (size_t m = 0; m < moves.size(); ++m) {
    std::vector<std::shared_ptr<const BernoulliCoin>> coins;
    size_t lower = 0;
    for (size_t k : move_factors[m].used) {
      if (!is_coin(k))
        continue;
      const RecipeValue &coin = factors[k]["bernoulli_factory"];
      if (coin.contains("flip")) {
        coins.push_back(std::make_shared<FunctionCoin>(coin["flip"].function_pointer<BernoulliFactoryFlipPtr>(), data));
      } else {
        // (BA-3) bernoulli_factory(sbi(…)): the coin get_likelihood_estimators made
        BuildingCoins *built = get_building_coins();
        if ((built == NULL) || (built->find(k) == built->end()))
          ilike::stop(move_factors[m].label + ": the coin of factor " + std::to_string(k + 1) + " was not made.");
        coins.push_back(built->at(k));
      }
      if (coin["bound"].as_string() == "lower")
        lower = lower + 1;
    }
    for (size_t k : move_factors[m].cut)
      if (is_coin(k))
        ilike::stop(move_factors[m].label + ": a bernoulli_factory factor cannot be a cut factor (its value is only a bound).");
    if (coins.empty())
      continue;
    if ((lower != 0) && (lower != coins.size()))
      ilike::stop(move_factors[m].label + ": the move's bernoulli_factory factors mix upper and lower bounds; one move's "
           "factors must all have bound = upper or all bound = lower.");
    moves[m]->set_bernoulli_factory(std::make_shared<const BernoulliFactory>(coins, lower != 0));
  }
}

static MoveFactors set_move_factor_indices(MCMC *mcmc, const RecipeValue &proposal_info,
                                           const std::string &prefix,
                                           const Index *full_index,
                                           bool check_factor_index,
                                           size_t block_number,
                                           const std::vector<size_t> &appended) {
  // every move built from a block passes here, so its acceptance rule is set here too
  set_move_acceptance(mcmc, proposal_info);
  set_move_coupling(mcmc, proposal_info); // (unbiased MCMC)
  MoveFactors move_factors;
  move_factors.label = prefix + "_proposal " + std::to_string(block_number);
  move_factors.unadjusted = (prefix == "unadjusted");
  if (full_index != NULL)
    move_factors.used.assign(full_index->begin(), full_index->end());
  // (DA1) screen = […]: the stages, numbered from 1 in the recipe (set on the
  // move by set_move_stages, once every move is built)
  if (proposal_info.is_list() && proposal_info.contains("screen")) {
    const RecipeValue &screen = proposal_info["screen"];
    for (size_t k = 0; k < screen.size(); ++k) {
      std::vector<size_t> stage;
      for (double value : screen[k].as_doubles()) {
        if ((value < 1) || (value != std::floor(value)))
          ilike::stop(move_factors.label + ": screen = […] lists factors by their numbers, from 1.");
        stage.push_back(size_t(value) - 1);
      }
      move_factors.screens.push_back(stage);
    }
    if (proposal_info.contains("screen_prior"))
      move_factors.screen_prior = proposal_info["screen_prior"].as_bool();
    if (proposal_info.contains("screen_refresh")) {
      move_factors.refresh = proposal_info["screen_refresh"].as_bool();
      move_factors.refresh_given = true;
    }
    if (proposal_info.contains("screen_pass")) {
      move_factors.pass_variable = proposal_info["screen_pass"]["variable"].as_string();
      move_factors.pass_count = size_t(proposal_info["screen_pass"]["passing"].as_double());
      move_factors.pass_reuse = proposal_info["screen_pass"].contains("reuse") && proposal_info["screen_pass"]["reuse"].as_bool();
    }
    if (proposal_info.contains("screen_gradient")) {
      for (double value : proposal_info["screen_gradient"].as_doubles()) {
        if ((value < 1) || (value != std::floor(value)))
          ilike::stop(move_factors.label + ": gradient = […] lists factors by their numbers, from 1.");
        move_factors.gradient.push_back(size_t(value) - 1);
      }
    }
  }

  std::string used_name = prefix + "_factor_index";
  std::string cut_name = prefix + "_cut_factor_index";
  bool has_used = proposal_info.contains(used_name.c_str());
  bool has_cut = proposal_info.contains(cut_name.c_str());
  if (!has_used && !has_cut)
    return move_factors;
  mcmc->set_check_factor_index(check_factor_index, move_factors.label);
  if (full_index == NULL)
    ilike::stop("make_mcmc: full index of factors not available.");

  std::vector<size_t> all_factors(full_index->begin(), full_index->end());

  auto read_index = [&](const std::string &name) {
    RecipeValue index_value = proposal_info[name];
    std::vector<double> index = Rcpp::as<std::vector<double>>((index_value).function_pointer<NumericVectorPtr>()());
    std::vector<size_t> result;
    for (size_t k = 0; k < index.size(); ++k) {
      double value = index[k];
      if ((value < 1) || (value != std::floor(value)) ||
          (std::find(all_factors.begin(), all_factors.end(),
                     size_t(value) - 1) == all_factors.end()))
        ilike::stop(name + ": " + std::to_string(value) +
                   " is not the number of a factor in the model (factors are "
                   "numbered from 1 in the order they appear).");
      if (std::find(result.begin(), result.end(), size_t(value) - 1) ==
          result.end())
        result.push_back(size_t(value) - 1);
    }
    return result;
  };

  std::vector<size_t> cut;
  if (has_cut)
    cut = read_index(cut_name);

  std::vector<size_t> used;
  if (has_used) {
    used = read_index(used_name);
  } else {
    for (auto i = all_factors.begin(); i != all_factors.end(); ++i)
      if (std::find(cut.begin(), cut.end(), *i) == cut.end())
        used.push_back(*i);
  }

  for (auto i = cut.begin(); i != cut.end(); ++i)
    if (std::find(used.begin(), used.end(), *i) != used.end())
      ilike::stop("Factor " + std::to_string(*i + 1) + " is in both " +
                 used_name + " and " + cut_name + ".");

  // (2026-11-27) the factors the algorithm appended (q^(1 - p) in SMC's
  // annealing from an importance proposal; annealed reversible jump's
  // bridges) read the moved variables: a move that leaves them out is
  // invariant for the wrong distribution
  for (size_t a : appended)
    if ((std::find(used.begin(), used.end(), a) == used.end()) &&
        (std::find(cut.begin(), cut.end(), a) == cut.end()))
      used.push_back(a);

  VectorIndex used_index(used); // the setters copy their arguments
  mcmc->set_index_if_null(&used_index);
  if (has_cut) {
    VectorIndex cut_index(cut);
    mcmc->set_cut_index(&cut_index);
  }
  move_factors.used = used;
  move_factors.cut = cut;
  return move_factors;
}

// Unadjusted moves do not evaluate any factor (often the reason for using them
// is to avoid this, and the user may not even supply the functions to do it).
// So after an unadjusted move, the cached values of the factors it changes
// (its factor index and cut factor index) are not valid. A Metropolis or
// Metropolis-Hastings move reads the cached values of the factors in its own
// factor index for its acceptance-ratio denominator, so it may not use any
// factor that an unadjusted move changes.
// (C377) A move that reads no cached value may: conditional_smc(x, …) on the
// complete-data density ssm(inner, path = x) runs the inner filter at the
// current parameters and evaluates its factors anew when the path changes
// (ConditionalSMCMCMC::move), so unadjusted moves on theta in particle Gibbs
// are allowed beside it.
// (C387, the owner's Q3) a jump with streams = shared never refreshes the
// estimates' random numbers: some other move must (one whose factors hold
// the estimate, which draws it afresh when its variables change), or the
// chain would keep them forever
static void check_shared_streams(const std::vector<MoveFactors> &moves, const std::vector<LikelihoodEstimator*> &factors) {
  for (auto u = moves.begin(); u != moves.end(); ++u) {
    if (!u->shared_streams)
      continue;
    for (size_t f : u->used) {
      // (C2990) asked of the factor built
      if ((f >= factors.size()) || (factors[f] == NULL) || (describe(*factors[f]).value != FactorProperties::Value::estimate))
        continue;
      bool refreshed = false;
      for (auto m = moves.begin(); (m != moves.end()) && !refreshed; ++m)
        if ((m != u) && (std::find(m->used.begin(), m->used.end(), f) != m->used.end()))
          refreshed = true;
      if (!refreshed)
        ilike::stop(u->label + " has streams = shared, but no other move's factors hold factor " + std::to_string(f + 1) +
                   ", an estimate, so its random numbers would never change: add a move on the variables it reads.");
    }
  }
}

static void check_unadjusted_compatibility(const std::vector<MoveFactors> &moves) {
  for (auto u = moves.begin(); u != moves.end(); ++u) {
    if (!u->unadjusted)
      continue;
    std::vector<size_t> changed = u->used;
    changed.insert(changed.end(), u->cut.begin(), u->cut.end());
    for (auto m = moves.begin(); m != moves.end(); ++m) {
      if (m->unadjusted || !m->reads_cached)
        continue;
      std::string shared;
      for (auto f = m->used.begin(); f != m->used.end(); ++f)
        if (std::find(changed.begin(), changed.end(), *f) != changed.end())
          shared = shared + (shared.empty() ? "" : ", ") + std::to_string(*f + 1);
      if (!shared.empty())
        ilike::stop("The unadjusted move " + u->label +
                   " does not evaluate factors, but " + m->label +
                   " uses factor(s) " + shared +
                   " (which the unadjusted move changes) in its acceptance "
                   "ratio. Unadjusted moves can only be combined with moves "
                   "whose factor index does not include the factors of the "
                   "unadjusted move (its factor index and cut factor index).");
    }
  }
}

// Adaptive MCMC (dev/plan.md 3.2): what adapts the proposal just built.
// Either a built-in adaptor block after the proposal (/***mh_adaptor,...***/,
// stored in the proposal's part of the recipe under "<prefix>_adaptor"; the
// adaptors, their arguments and defaults are in the registry, builtins.cpp),
// or the user's adaptation function (under "adapt_<prefix>_proposal"), with
// which the only block allowed is ilike::averaged() (Polyak & Juditsky 1992
// averaging of the iterates).
// The scale a proposal moves on (dev/plan.md 3.18 H2, C209): the move's
// transform = …, lowered to a list of {variable, kind, lower, upper}.
Transform *transform_from_recipe(const RecipeValue &list) {
  std::vector<ElementwiseTransformComponent::Spec> specs;
  for (size_t k = 0; k < list.size(); ++k) {
    const RecipeValue &item = list[k];
    ElementwiseTransformComponent::Spec spec;
    spec.variable = item["variable"].as_string();
    std::string kind = item["kind"].as_string();
    spec.kind = (kind == "log") ? ElementwiseTransformComponent::Kind::log
              : (kind == "lower") ? ElementwiseTransformComponent::Kind::lower
              : (kind == "upper") ? ElementwiseTransformComponent::Kind::upper
              : (kind == "simplex") ? ElementwiseTransformComponent::Kind::simplex
              : (kind == "cov") ? ElementwiseTransformComponent::Kind::cov
              : (kind == "corr") ? ElementwiseTransformComponent::Kind::corr
              : (kind == "simplex_rows") ? ElementwiseTransformComponent::Kind::simplex_rows
              : (kind == "ordered") ? ElementwiseTransformComponent::Kind::ordered
              : ElementwiseTransformComponent::Kind::logit;
    if (item.contains("limits")) { // (dev/engine.md TL) limits that are not numbers
      std::shared_ptr<MovingLimits> moving = std::make_shared<MovingLimits>();
      moving->values = item["limits"].function_pointer<TransformLimitsPtr>();
      if (item.contains("limits_gradient"))
        moving->gradient = item["limits_gradient"].function_pointer<TransformLimitsGradientPtr>();
      if (item.contains("reads"))
        moving->reads = item["reads"].as_strings();
      spec.moving = moving;
      spec.lower = -arma::datum::inf;
      spec.upper = arma::datum::inf;
      specs.push_back(spec);
      continue;
    }
    spec.lower = item["lower"].as_double();
    spec.upper = item["upper"].as_double();
    specs.push_back(spec);
  }
  if (specs.empty())
    return NULL;
  return new Transform(new ElementwiseTransformComponent(specs));
}

static void attach_transform(ProposalKernel *proposal, const RecipeValue &proposal_info) {
  if (!proposal_info.contains("transform"))
    return;
  Transform *transform = transform_from_recipe(proposal_info["transform"]);
  // choose(…): the transform goes to each proposal inside, not to the wrapper.
  // Each component then proposes on the transformed scale and adds the
  // Jacobian in its own evaluate_kernel, as it does alone; the wrapper returns
  // the chosen component's density. (With the transform on the wrapper only,
  // as it was, the components moved on the model's scale under the
  // transformed acceptance ratio, and the particles followed the target times
  // the Jacobian; on both, the Jacobian would be counted twice.)
  if (transform != NULL) {
    if (ChoiceProposalKernel *choice = dynamic_cast<ChoiceProposalKernel *>(proposal)) {
      for (size_t k = 0; k < choice->number_of_components(); ++k)
        choice->component(k)->set_transform(transform->duplicate());
      delete transform;
      return;
    }
  }
  if (transform != NULL)
    proposal->set_transform(transform);
}

// (C5290) R has one thread: a move that evaluates the model in several stops
// here if any of the model's functions call R (as parallel = TRUE does for the
// whole run, prepare_parallel in R)
static void refuse_r_functions_in_threads(const RecipeValue &model) {
  if (model.contains("uses_r_functions") && model["uses_r_functions"].as_bool())
    ilike::stop("multiple_try(…, parallel = true) needs a model written in C++ (or with ilike's built-in functions): this model has functions "
                "written in R, Python or Julia, or R expressions, which cannot be called from several threads. Remove parallel = true from the "
                "move: it is exact without it.");
}

// (BA-1) whether a move's block asks for Barker's acceptance rule (accept = barker)
static bool barker_acceptance(const RecipeValue &proposal_info) {
  return proposal_info.is_list() && proposal_info.contains("acceptance") &&
         ((proposal_info["acceptance"]["rule"].as_string() == "barker") ||
          (proposal_info["acceptance"]["rule"].as_string() == "portkey"));
}

void attach_mcmc_adaptor(ProposalKernel *proposal, const RecipeValue &proposal_info,
                         const std::string &prefix,
                         const RecipeValue &model_parameters) {
  std::string adaptor_name = prefix + "_adaptor";
  std::string function_name = "adapt_" + prefix + "_proposal";
  bool has_block = proposal_info.contains(adaptor_name.c_str());
  bool has_function = proposal_info.contains(function_name.c_str());
  if (has_function) {
    // the only blocks allowed with a user's function: ilike::averaged(), and
    // (SA (b)) adam(cpp::h, …), Adam's direction with its gain
    bool function_averaging = false;
    bool with_adam = false;
    double kappa = 0.6, constant = 1.0, beta1 = 0.9, beta2 = 0.999, epsilon = 1e-8;
    if (has_block) {
      RecipeValue block_info = proposal_info[adaptor_name];
      std::string block_type = block_info["type"];
      if (iequals(block_type, "adam")) {
        with_adam = true;
        constant = block_info["rate"].as_double();
        kappa = block_info["decay"].as_double();
        beta1 = block_info["beta1"].as_double();
        beta2 = block_info["beta2"].as_double();
        epsilon = block_info["epsilon"].as_double();
        function_averaging = block_info["averaged"].as_bool();
      }
      else if (!iequals(block_type, "averaged"))
        ilike::stop("A proposal with an " + function_name + " function can have only "
             "the block " + adaptor_name + ",ilike::averaged() with it.");
      else
        function_averaging = true;
    }
    RecipeValue adapt_value = proposal_info[function_name];
    ProposalParameterAdaptor* parameter_adaptor = new ProposalParameterAdaptor(
        (adapt_value).function_pointer<AdaptProposalPtr>(), kappa, constant, function_averaging);
    if (with_adam)
      parameter_adaptor->set_adam(beta1, beta2, epsilon);
    MCMCAdaptor* adaptor = parameter_adaptor;
    if (proposal_info.contains((adaptor_name + "_until").c_str()))
      adaptor->set_until(AdaptationCriterion::from_recipe(proposal_info[adaptor_name + "_until"]));
    proposal->set_mcmc_adaptor(adaptor);
    return;
  }
  // (P) adapt = [a, b, …]: several adaptors, each with its own until
  const std::string list_name = prefix + "_adaptors";
  if (proposal_info.contains(list_name.c_str())) {
    std::string proposal_type = "", moved;
    std::string proposal_name = prefix + "_proposal";
    if (proposal_info.contains(proposal_name.c_str())) {
      RecipeValue proposal_value = proposal_info[proposal_name];
      if (proposal_value.is_list() && proposal_value.contains("variables"))
        moved = proposal_value["variables"].as_string() + ".";
      if ((proposal_value).is_list() && proposal_value.contains("type"))
        proposal_type = (proposal_value["type"]).as_string();
    }
    MCMCAdaptorContext context;
    context.block = adaptor_name;
    context.proposal_type = proposal_type;
    context.barker = barker_acceptance(proposal_info);
    CompositeMCMCAdaptor* composite = new CompositeMCMCAdaptor();
    const RecipeValue &items = proposal_info[list_name];
    for (size_t k = 0; k < items.size(); ++k) {
      MCMCAdaptor* member = make_builtin_mcmc_adaptor(items[k]["adaptor"], context, model_parameters);
      if (items[k].contains("until"))
        member->set_until(AdaptationCriterion::from_recipe(items[k]["until"]));
      composite->add(member, moved + items[k]["adaptor"]["type"].as_string());
    }
    proposal->set_mcmc_adaptor(composite);
    return;
  }
  if (!has_block)
    return;

  std::string proposal_type = "";
  std::string proposal_name = prefix + "_proposal";
  if (proposal_info.contains(proposal_name.c_str())) {
    RecipeValue proposal_value = proposal_info[proposal_name];
    if ((proposal_value).is_list() && proposal_value.contains("type"))
      proposal_type = (proposal_value["type"]).as_string();
  }

  RecipeValue adaptor_info = proposal_info[adaptor_name];
  MCMCAdaptorContext context;
  context.block = adaptor_name;
  context.proposal_type = proposal_type;
  context.barker = barker_acceptance(proposal_info);
  MCMCAdaptor* adaptor = make_builtin_mcmc_adaptor(adaptor_info, context, model_parameters);
  // when to stop adapting (until = …, dev/plan.md 3.18 item 10)
  if (proposal_info.contains((adaptor_name + "_until").c_str()))
    adaptor->set_until(AdaptationCriterion::from_recipe(proposal_info[adaptor_name + "_until"]));
  proposal->set_mcmc_adaptor(adaptor);
}

// Adaptation of a proposal from the SMC particles (dev/plan.md 3.2, B2): the
// block /***smc_adaptor,ilike::gaussian(...)***/ after the proposal (in the
// registry, builtins.cpp), stored in the proposal's part of the recipe under "smc_adaptor". Before
// each move of an SMC algorithm (or ensemble Kalman method), the proposal's
// covariance is set to the weighted covariance of the particles (and a
// mirror's centre to their weighted mean; a principal-components proposal's
// directions to its eigenvectors); with c, the scale to c^2/d (c^2 for
// componentwise and principal-components proposals).
// (R2a) the subspaces of the SMC whose moves are being built
static thread_local const std::map<std::string, std::shared_ptr<SubspaceBasis>> *building_subspaces = NULL;

// (DC-a) the divide-and-conquer node being built
static const DCNodeTarget *building_dc_node = NULL;
void set_building_dc_node(const DCNodeTarget *node) {
  building_dc_node = node;
}
bool is_building_dc_node() { return building_dc_node != NULL; }
const DCNodeTarget *take_building_dc_node() {
  const DCNodeTarget *node = building_dc_node;
  building_dc_node = NULL;
  return node;
}

void set_building_subspaces(const std::map<std::string, std::shared_ptr<SubspaceBasis>> *subspaces) {
  building_subspaces = subspaces;
}
const std::map<std::string, std::shared_ptr<SubspaceBasis>> *get_building_subspaces() {
  return building_subspaces;
}

namespace ilike {
std::shared_ptr<SubspaceBasis> find_building_subspace_if_any(const std::string &name) {
  if (building_subspaces == NULL)
    return std::shared_ptr<SubspaceBasis>();
  return find_building_subspace(name);
}
std::shared_ptr<SubspaceBasis> find_building_subspace(const std::string &name) {
  if (building_subspaces == NULL)
    ilike::stop("subspace " + name + ": low_rank(" + name + ") reads a subspace of the SMC algorithm (subspace " + name + " = active_subspace(…)).");
  auto found = building_subspaces->find(name);
  if (found == building_subspaces->end())
    ilike::stop("no subspace " + name + " in this algorithm (subspace " + name + " = active_subspace(…)).");
  return found->second;
}
}

// (R2a) a move on a block of a subspace: its scale is the subspace's
// coordinates (theta replaced by s_active, s_inactive in the shared basis);
// pcn on a block takes theta's prior of the block given the other
static void attach_subspace(ProposalKernel *proposal, const RecipeValue &proposal_info, const RecipeValue &model_parameters) {
  if (!proposal_info.contains("subspace"))
    return;
  const RecipeValue &on = proposal_info["subspace"];
  const std::string name = on["name"].as_string();
  const std::string block = on["block"].as_string();
  if (building_subspaces == NULL)
    ilike::stop("subspace " + name + ": moves on a subspace are for the moves of an SMC algorithm (SMC_with_MCMC) or of MCMC (MCMC).");
  auto found = building_subspaces->find(name);
  if (found == building_subspaces->end())
    ilike::stop("subspace " + name + " was not found among the algorithm's subspaces.");
  const bool prior_moments = on.contains("prior_moments") && on["prior_moments"].as_bool();
  // (AS8) pcn and prior on a block move theta itself: its prior given the
  // coordinates of the other block, from the basis (no transform). (C460) rho
  // may be tuned by esjd (the builtin refuses the other adaptors)
  if (prior_moments)
  {
    PCNProposalKernel* pcn = dynamic_cast<PCNProposalKernel*>(proposal);
    if (pcn == NULL)
      ilike::stop("subspace " + name + ": the prior's moments are for a pcn proposal.");
    pcn->set_subspace(found->second, block);
    return;
  }
  proposal->set_transform(new Transform(new SubspaceTransformComponent(found->second, block)));
  // (C459) pcn_mala on a block: its reference Gaussian from the basis
  if (on.contains("pcn_mala_reference") && on["pcn_mala_reference"].as_bool())
  {
    PCNLangevinProposalKernel* pcn_mala = dynamic_cast<PCNLangevinProposalKernel*>(proposal);
    if (pcn_mala == NULL)
      ilike::stop("subspace " + name + ": the reference from the basis is for a pcn_mala proposal.");
    pcn_mala->set_subspace_reference(found->second, block);
  }
  // (AS12) fresh = s.inactive: the pseudo-marginal step on the points
  if (on.contains("fresh") && on["fresh"].as_bool())
  {
    // (C458) fresh_rho = r: a number, or a constant given at run time
    double rho = 0.0;
    if (on.contains("fresh_rho"))
    {
      const RecipeValue &r = on["fresh_rho"];
      if (r.is_string())
      {
        const std::string constant = r.as_string();
        if (!model_parameters.contains(constant))
          ilike::stop("fresh_rho = " + constant + ": no constant " + constant + " was given.");
        rho = model_parameters[constant].as_double();
      }
      else
        rho = r.as_double();
      if (!(rho >= 0.0) || !(rho < 1.0))
        ilike::stop("fresh_rho = " + std::to_string(rho) + ": rho is in [0, 1).");
    }
    proposal->set_fresh_inactive(found->second, rho);
  }
}

// (C508, dev/algorithms/hmc.md V2 HR1) hmc(…, metric = hierarchical(…)): the
// specification the lowering resolved, given to the kernel
static void attach_hierarchical(ProposalKernel *proposal, const RecipeValue &proposal_info) {
  if (!proposal_info.contains("hierarchical"))
    return;
  // ((C590) and ilike::langevin: Riemannian MALA and SGLD)
  HMCProposalKernel *kernel = dynamic_cast<HMCProposalKernel*>(proposal);
  LangevinProposalKernel *langevin = dynamic_cast<LangevinProposalKernel*>(proposal);
  if ((kernel == NULL) && (langevin == NULL))
    ilike::stop("metric = hierarchical is for ilike::hmc, ilike::nuts and ilike::langevin.");
  const RecipeValue &spec = proposal_info["hierarchical"];
  HierarchicalMetric metric;
  // (C514) the blocks, each with its variables and its masses' terms
  for (size_t b = 0; b < spec["blocks"].size(); ++b)
  {
    const RecipeValue &block_spec = spec["blocks"][b];
    HierarchicalBlock block;
    for (size_t k = 0; k < block_spec["variables"].size(); ++k)
      block.variables.push_back(block_spec["variables"][k].as_string());
    for (size_t t = 0; t < block_spec["terms"].size(); ++t)
    {
      const RecipeValue &term_spec = block_spec["terms"][t];
      HierarchicalTerm term;
      for (size_t k = 0; k < term_spec["features"].size(); ++k)
      {
        const RecipeValue &f = term_spec["features"][k];
        HierarchicalFeature feature;
        feature.kind = int(f["kind"].as_double());
        if (f.contains("value"))
          feature.value = f["value"].as_double();
        if (f.contains("variable"))
          feature.variable = f["variable"].as_string();
        if (f.contains("element"))
          feature.element = arma::uword(f["element"].as_double());
        if (f.contains("function")) // (C542) an expression
        {
          feature.function = f["function"].function_pointer<MetricFeaturePtr>();
          for (size_t r = 0; r < f["reads"].size(); ++r)
            feature.reads.push_back(f["reads"][r].as_string());
        }
        term.features.push_back(feature);
      }
      std::vector<double> phi = term_spec["phi"];
      term.phi = arma::mat(arma::rowvec(phi));
      block.terms.push_back(term);
    }
    metric.blocks.push_back(block);
  }
  if (kernel != NULL)
  {
    if (kernel->get_chances() > 0)
      ilike::stop("ilike::hmc: chances does not go with metric = hierarchical(...): the extra trajectories are not written for a metric that "
           "changes along them. Leave out chances, or use a constant metric.");
    kernel->set_hierarchical_metric(metric);
  }
  else
    langevin->set_hierarchical_metric(metric);
}

void attach_smc_adaptor(ProposalKernel *proposal, const RecipeValue &proposal_info,
                        const RecipeValue &model_parameters) {
  attach_subspace(proposal, proposal_info, model_parameters);
  attach_hierarchical(proposal, proposal_info);
  if (!proposal_info.contains("smc_adaptor"))
    return;
  const RecipeValue &node = proposal_info["smc_adaptor"];
  if (node.is_list() && !node.contains("type") && !node.contains("builtin") && (node.size() > 0) && node[0].is_list())
  {
    // several, applied in order (C211)
    std::vector<SMCAdaptor*> parts;
    for (size_t k = 0; k < node.size(); ++k)
      parts.push_back(make_builtin_smc_adaptor(node[k], proposal, model_parameters));
    proposal->set_smc_adaptor(new CompositeSMCAdaptor(parts));
    return;
  }
  proposal->set_smc_adaptor(make_builtin_smc_adaptor(node, proposal, model_parameters));
}

// (dev/plan.md 3.22 U5b, C312) MHAAR-RB's step from its settings
static RatioStep* read_averaged_step(const RecipeValue &averaged)
{
  // (U8) the latent variable is the path of an ssm(…, path = z) factor: MHAAR-RB for SSM
  if (averaged.contains("path_factor"))
    return new AveragedPathStep(averaged["variable"].as_string(), size_t(averaged["path_factor"].as_double()) - 1,
                                size_t(averaged["points"].as_double()), averaged["refresh"].as_bool(),
                                averaged.contains("paths") ? size_t(averaged["paths"].as_double()) : size_t(0),
                                averaged.contains("midpoint") && averaged["midpoint"].as_bool());
  std::vector<double> latent = averaged["latent_factors"];
  std::vector<size_t> latent_factors;
  for (double f : latent) latent_factors.push_back(size_t(f) - 1);
  return new AveragedLatentStep(averaged["variable"].as_string(), size_t(averaged["points"].as_double()), averaged["refresh"].as_bool(),
                                averaged["simulate"].function_pointer<SimulateIndependentProposalPtr>(), latent_factors,
                                averaged["own_log"].function_pointer<GetMatrixPtr>(),
                                averaged.contains("midpoint") && averaged["midpoint"].as_bool());
}

// (dev/plan.md 3.22 U1) the fields of an exchange move: one entry per
// unnormalised distribution whose normaliser the move changes
static std::vector<ExchangeField> read_exchange_fields(const RecipeValue &entries, const RecipeValue &model,
                                                       const RecipeValue &model_parameters, Data *data)
{
  std::vector<ExchangeField> fields;
  for (size_t k = 0; k < entries.size(); ++k) {
    RecipeValue entry = entries[k];
    ExchangeField field;
    field.variable = entry["variable"].as_string();
    if (entry.contains("potential"))
      field.potential = entry["potential"].function_pointer<UnnormalisedPotentialPtr>();
    if (entry.contains("sweep"))
      field.sweep = entry["sweep"].function_pointer<UnnormalisedSweepFunctionPtr>();
    if (entry.contains("exact"))
      field.exact = entry["exact"].function_pointer<UnnormalisedExactFunctionPtr>();
    field.sweeps = size_t(entry["sweeps"].as_double());
    if (entry.contains("replicates"))
      field.replicates = size_t(entry["replicates"].as_double());
    if (entry.contains("bridges")) {
      field.bridges = size_t(entry["bridges"].as_double());
      field.bridge_sweeps = size_t(entry["bridge_sweeps"].as_double());
      if (entry.contains("reverse_sweep"))
        field.reverse_sweep = entry["reverse_sweep"].function_pointer<UnnormalisedSweepFunctionPtr>();
    }
    field.normaliser = entry["normaliser"].as_strings();
    if (entry.contains("engine")) {
      // (dev/plan.md 3.22 U4) a distribution written as a block: the general
      // engine, an SMC with one particle on its inner model (annealed
      // importance sampling through the bridges). Its generator and seed
      // counter are redirected to a stream of the move's own at each run;
      // these are placeholders for its construction.
      static RandomNumberGenerator placeholder_rng;
      static size_t placeholder_seed = 0;
      field.engine.reset(make_smc_path(&placeholder_rng, &placeholder_seed, data, model, model_parameters,
                                       entry["engine"].as_string(), "path", 1, field.bridges + 1,
                                       field.bridge_sweeps, 1.0, 0, field.bridges > 0));
    }
    fields.push_back(field);
  }
  return fields;
}

// (C316) the functions of a jump move
InvolutionFunctions *read_involution_functions(const RecipeValue &settings, const std::string &kind, const Data *data)
{
  if (kind == "birth_death") {
    std::vector<std::string> variables = settings["variables"];
    BirthDeathFunctions* functions = new BirthDeathFunctions(settings["indicator"].as_string(), size_t(settings["maximum"].as_double()), variables,
                                   settings["simulate"].function_pointer<SimulateIndependentProposalPtr>(),
                                   settings["log"].function_pointer<EvaluateLogIndependentProposalPtr>(),
                                   settings.contains("gradient") ? settings["gradient"].function_pointer<EvaluateGradientLogDistributionPtr>() : NULL);
    // (U7 item 8) birth_death(…, at = end)
    if (settings.contains("at_end") && settings["at_end"].as_bool())
      functions->set_at_end(true);
    return functions;
  }
  UserInvolutionFunctions* functions = new UserInvolutionFunctions(settings["auxiliary"].function_pointer<InvolutionAuxiliaryPtr>(),
                                     settings["log_auxiliary"].function_pointer<InvolutionLogDensityPtr>(),
                                     settings["map"].function_pointer<InvolutionMapPtr>(),
                                     settings.contains("log_jacobian") ? settings["log_jacobian"].function_pointer<InvolutionLogDensityPtr>() : NULL,
                                     data);
  // (C322) rj(…, gradient = …)
  if (settings.contains("vjp"))
    functions->set_gradients(settings["vjp"].function_pointer<InvolutionVJPPtr>(),
                             settings["gradient_log_auxiliary"].function_pointer<EvaluateGradientLogLikelihoodPtr>(),
                             settings.contains("gradient_log_jacobian") ? settings["gradient_log_jacobian"].function_pointer<EvaluateGradientLogLikelihoodPtr>() : NULL);
  // (C467) the routes declared for TSMC's marginal weights
  if (settings.contains("route"))
    functions->set_routes(settings["route"].as_string(), settings["routes"].function_pointer<InvolutionLogDensityPtr>());
  return functions;
}

// (stage B) annealed reversible jump: the path (bridges = K, kernel = g) of
// a jump move, if it has one
static AnnealedPathKernel read_jump_path(const RecipeValue &info, const RecipeValue &settings, const std::string &kind,
                                         const RecipeValue &model, const RecipeValue &model_parameters, Data *data,
                                         const Index *full_index)
{
  if (!info.contains("path"))
    return AnnealedPathKernel();
  RecipeValue path = info["path"];
  const size_t bridges = size_t(path["bridges"].as_double());
  if (bridges == 0)
    return AnnealedPathKernel();
  std::vector<double> path_factors;
  if (info.contains("mh_factor_index"))
    path_factors = Rcpp::as<std::vector<double>>((info["mh_factor_index"]).function_pointer<NumericVectorPtr>()());
  else
    for (size_t k = 0; k < model["factor"].size(); ++k)
      path_factors.push_back(double(k + 1));
  if (full_index == NULL)
    ilike::stop(kind + "(…, bridges = K): the index of the model's factors is not available.");
  static RandomNumberGenerator placeholder_rng;
  static size_t placeholder_seed = 0;
  // (the path runs in the larger model's coordinates: from the new state's
  // side for a jump up, from the current state's side for a jump down, so
  // that a jump's reverse path is its path read backwards)
  SMCPath *up = make_jump_path(&placeholder_rng, &placeholder_seed, data, model, model_parameters, path, path_factors, false);
  SMCPath *down = make_jump_path(&placeholder_rng, &placeholder_seed, data, model, model_parameters, path, path_factors, true);
  std::vector<size_t> kernel;
  for (double position : static_cast<std::vector<double>>(path["kernel"]))
    kernel.push_back(size_t(position));
  AnnealedPathKernel annealing(bridges, up, full_index->duplicate(), kernel);
  annealing.reverse_path.reset(down);
  return annealing;
}

// (dev/plan.md 3.22 U5a; stage A) AIS MCMC's step: its path, the general
// engine on the model with the kernel's moves (the lowering's "inner"
// algorithm), changing the factors that read the move's parameters (its
// factor index, or all the factors)
static AnnealedLatentStep* read_annealed_step(const RecipeValue &info, const std::string &prefix,
                                              const RecipeValue &model, const RecipeValue &model_parameters, Data *data,
                                              const Index *full_index)
{
  RecipeValue annealed = info["annealed"];
  const size_t bridges = size_t(annealed["bridges"].as_double());
  if (bridges == 0)
    return new AnnealedLatentStep(0, NULL, NULL);
  std::vector<double> path_factors;
  const std::string index_name = prefix + "_factor_index";
  if (info.contains(index_name.c_str()))
    path_factors = Rcpp::as<std::vector<double>>((info[index_name]).function_pointer<NumericVectorPtr>()());
  else
    for (size_t k = 0; k < model["factor"].size(); ++k)
      path_factors.push_back(double(k + 1));
  // (placeholders: the path's SMC is redirected to a stream of the move's own at each run)
  static RandomNumberGenerator placeholder_rng;
  static size_t placeholder_seed = 0;
  // ((B1) sequence = annealing([…]): the bridges' positions; otherwise equal steps)
  std::vector<double> schedule;
  if (annealed.contains("schedule"))
    schedule = static_cast<std::vector<double>>(annealed["schedule"]);
  SMCPath *path = make_annealed_path(&placeholder_rng, &placeholder_seed, data, model, model_parameters,
                                     annealed["inner"], path_factors, bridges + 1,
                                     size_t(annealed["sweeps"].as_double()), schedule,
                                     annealed.contains("geometric") && annealed["geometric"].as_bool()); // (L11)
  if (full_index == NULL)
    ilike::stop("annealed(…): the index of the model's factors is not available.");
  std::vector<size_t> kernel;
  if (annealed.contains("kernel"))
    for (double position : static_cast<std::vector<double>>(annealed["kernel"]))
      kernel.push_back(size_t(position));
  return new AnnealedLatentStep(bridges, path, full_index->duplicate(), kernel);
}

static MCMC *make_mcmc_moves(const RecipeValue &model, const RecipeValue &model_parameters, Data *data,
                             const RecipeValue &mcmc_termination_method,
                             const RecipeValue &mcmc_weights_method, Index *full_index,
                             const std::vector<LikelihoodEstimator*> &factors, std::vector<size_t> &chain_start);

// (DA1) the moves, and the surrogates of their screens evaluated at each
// chain's start
MCMC *make_mcmc(const RecipeValue &model, const RecipeValue &model_parameters, Data *data,
                const RecipeValue &mcmc_termination_method,
                const RecipeValue &mcmc_weights_method, Index *full_index,
                const std::vector<LikelihoodEstimator*> &factors) {
  std::vector<size_t> chain_start;
  MCMC *mcmc = make_mcmc_moves(model, model_parameters, data, mcmc_termination_method, mcmc_weights_method,
                               full_index, factors, chain_start);
  if ((mcmc != NULL) && !chain_start.empty())
  {
    mcmc->set_surrogate_index(chain_start);
    // (DA5b) MCMC(): fitted surrogates refit along each chain
    mcmc->set_fit_along_chain(model.contains("ilike_fit_along_chain") && model["ilike_fit_along_chain"].as_bool());
  }
  return mcmc;
}

static MCMC *make_mcmc_moves(const RecipeValue &model, const RecipeValue &model_parameters, Data *data,
                             const RecipeValue &mcmc_termination_method,
                             const RecipeValue &mcmc_weights_method, Index *full_index,
                             const std::vector<LikelihoodEstimator*> &factors, std::vector<size_t> &chain_start) {
  // (M1) kernel = … is marginal SMC's kernel, not a move
  if (model.contains("smc_kernel"))
    ilike::stop("kernel = … is the kernel of SMC() with weighting = marginal or backward (or of SMC_marginal()); MCMC and SMC with MCMC moves take moves (move = …).");
  MCMCTermination *termination_method =
      make_mcmc_termination(model_parameters, mcmc_termination_method);

  MCMC *mcmc = NULL;

  // Optional consistency check of the factor indices, set by the R wrappers
  // (MCMC(..., check_factor_index = TRUE)) as an element of the recipe.
  bool check_factor_index = false;
  if (model.contains("check_factor_index"))
    check_factor_index = (model["check_factor_index"]).as_bool();

  // MCMC(..., thin): store every thin-th iteration (recipe element mcmc_thin).
  size_t mcmc_thin = 1;
  if (model.contains("mcmc_thin"))
    mcmc_thin = (model["mcmc_thin"]).as_size_t();
  // (IF3, C420) MCMC(..., burn_in): iterations not stored (recipe element mcmc_burn_in)
  size_t mcmc_burn_in = 0;
  if (model.contains("mcmc_burn_in"))
    mcmc_burn_in = (model["mcmc_burn_in"]).as_size_t();

  if (model.contains("order_of_mcmc")) {
    std::vector<double> order_of_mcmc = model["order_of_mcmc"];
    // (2026-11-27) the positions of the factors the algorithm appended after
    // the model's (with_appended_factors): every move's factor index includes them
    std::vector<size_t> appended;
    if (model.contains("ilike_appended_factors"))
      for (double position : static_cast<std::vector<double>>(model["ilike_appended_factors"]))
        appended.push_back(size_t(position));
    // (dev/plan.md 3.22, stage A) the moves as a symmetric scan: in order and
    // then reversed, each iteration a reversible kernel that does not adapt
    // (the kernel of an annealed path inside a Metropolis-Hastings move)
    const bool symmetric = model.contains("symmetric_scan") && model["symmetric_scan"].as_bool();
    // (each move makes one iteration of a scan)
    const bool several = (order_of_mcmc.size() > 1) || symmetric;
    std::vector<MCMC *> moves;
    moves.reserve(order_of_mcmc.size());
    std::vector<MoveFactors> move_factors;

    size_t simulate_mh_proposal_index = 0;
    size_t simulate_unadjusted_proposal_index = 0;
    size_t simulate_imh_proposal_index = 0;
    size_t simulate_m_proposal_index = 0;

    for (auto i = order_of_mcmc.begin(); i != order_of_mcmc.end(); ++i) {

      // a move written as an involution (dev/plan.md 3.22 E2)
      bool involution_move = ((*i) == 1) && model.contains("mh_proposal") &&
                             model["mh_proposal"][simulate_mh_proposal_index].is_list() &&
                             model["mh_proposal"][simulate_mh_proposal_index].contains("involution");
      if (involution_move) {
        RecipeValue info = model["mh_proposal"][simulate_mh_proposal_index];
        RecipeValue settings = info["involution"];
        std::vector<std::string> state_variables = settings["variables"];
        InvolutionLogDensityPtr log_jacobian = NULL;
        if (settings.contains("log_jacobian"))
          log_jacobian = settings["log_jacobian"].function_pointer<InvolutionLogDensityPtr>();
        // (C316) a ratio-estimating MH move: its proposal changes nothing,
        // and its state step draws the auxiliary variables and applies the map
        InvolutionStep *step = new InvolutionStep(
            new UserInvolutionFunctions(settings["auxiliary"].function_pointer<InvolutionAuxiliaryPtr>(),
                                        settings["log_auxiliary"].function_pointer<InvolutionLogDensityPtr>(),
                                        settings["map"].function_pointer<InvolutionMapPtr>(),
                                        log_jacobian, data),
            "", state_variables, size_t(settings["check"].as_double()));
        InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
        if (several)
          mcmc = new RatioEstimatingMHMCMC(1, kernel, step);
        else
          mcmc = new RatioEstimatingMHMCMC(termination_method, kernel, step);
        move_factors.push_back(set_move_factor_indices(
            mcmc, info, "mh", full_index,
            check_factor_index, simulate_mh_proposal_index + 1, appended));
        simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
      } else if (((*i) == 1) && model.contains("mh_proposal") &&
                 model["mh_proposal"][simulate_mh_proposal_index].is_list() &&
                 model["mh_proposal"][simulate_mh_proposal_index].contains("sample_path")) {
        // (dev/algorithms/conditional-smc.md CS4) a latent variable drawn
        // from a factor's current run: the Gibbs draw of k in PMMH or GIMH
        RecipeValue info = model["mh_proposal"][simulate_mh_proposal_index];
        RecipeValue settings = info["sample_path"];
        const std::string variable = settings["variable"].as_string();
        const size_t factor = size_t(settings["factor"].as_double()) - 1;
        const bool backward = settings["backward"].as_bool();
        InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
        // (UM-27.6) pimh(x): a fresh run proposed, then x drawn from it
        const bool independent = settings.contains("independent") && settings["independent"].as_bool();
        if (independent)
        {
          if (several)
            mcmc = new ParticleIndependentMCMC(1, kernel, variable, factor, backward);
          else
            mcmc = new ParticleIndependentMCMC(termination_method, kernel, variable, factor, backward);
        }
        else if (several)
          mcmc = new SamplePathMCMC(1, kernel, variable, factor, backward);
        else
          mcmc = new SamplePathMCMC(termination_method, kernel, variable, factor, backward);
        move_factors.push_back(set_move_factor_indices(
            mcmc, info, "mh", full_index,
            check_factor_index, simulate_mh_proposal_index + 1, appended));
        simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
      } else if (((*i) == 1) && model.contains("mh_proposal") &&
                 model["mh_proposal"][simulate_mh_proposal_index].is_list() &&
                 model["mh_proposal"][simulate_mh_proposal_index].contains("split_merge")) {
        // (T1 stage b, dev/algorithms/conditional-smc.md) particle Gibbs
        // split–merge: an SMCGeneric sampler on the sampler's own copies of
        // the closed forms reading z, its points entering one at a time
        RecipeValue info = model["mh_proposal"][simulate_mh_proposal_index];
        RecipeValue settings = info["split_merge"];
        const std::string variable = settings["variable"].as_string();
        const std::string who = "conditional_smc(" + variable + ", …, sequence = split_merge())";
        const size_t particles = size_t(settings["particles"].as_double());
        const size_t labels = size_t(settings["labels"].as_double());
        const size_t prior_factor = size_t(settings["prior_factor"].as_double());
        // (T1 stage c) the number of anchors, and the paper's annealed sequence
        const size_t anchors = settings.contains("anchors") ? size_t(settings["anchors"].as_double()) : 2;
        const bool anneal = settings.contains("anneal") && settings["anneal"].as_bool();
        std::vector<double> numbers = settings["factors"];
        static RandomNumberGenerator placeholder_rng;
        static size_t placeholder_seed = 0;
        std::vector<LikelihoodEstimator*> estimators;
        std::vector<size_t> positions;
        // (C3410) inside an annealing SMC, each closed form at the power it
        // has in the current target
        refuse_held_sequence(model, who);
        // the number of labellings of a partition is no part of the target, so
        // it is never raised to the power: when the factor of the allocations
        // is, that number is a factor of its own, beside it
        std::vector<std::pair<size_t, bool>> closed_forms;
        for (double f : numbers) {
          closed_forms.push_back(std::make_pair(size_t(f), false));
          if ((size_t(f) == prior_factor) && has_held_power(model, prior_factor))
            closed_forms.push_back(std::make_pair(size_t(f), true));
        }
        for (const std::pair<size_t, bool> &form : closed_forms) {
          const size_t n = form.first;
          const bool count_alone = form.second;
          const bool counts = (n == prior_factor) && (count_alone || !has_held_power(model, n));
          if (!model.contains("factor") || (n == 0) || (n > model["factor"].size()) || !model["factor"][n - 1].is_list() ||
              !model["factor"][n - 1].contains("plate") || !model["factor"][n - 1]["plate"].contains("item")) {
            for (LikelihoodEstimator* e : estimators) delete e;
            ilike::stop(who + ": factor " + std::to_string(n) + " is not a closed form over groups (are plates turned off? "
                 "options(ilike.plate_factors = FALSE) leaves the closed forms whole, which the move cannot take in point by point).");
          }
          PlateLikelihoodEstimator* plate = static_cast<PlateLikelihoodEstimator*>(
              make_model_statement_estimator(model["factor"][n - 1], model, &placeholder_rng, &placeholder_seed, data, false));
          plate->set_entering(variable, SplitMergeMCMC::order_variable(variable), SplitMergeMCMC::count_variable(variable));
          if (counts)
            plate->set_count_labellings(true, count_alone);
          positions.push_back(estimators.size());
          estimators.push_back(count_alone ? plate : at_held_power(model, n, plate, &placeholder_rng, &placeholder_seed, data));
          if (anneal) {
            // (T1 stage c) the target γ_t γ_{min(t, A)}^{ζ_t − 1}: a second
            // copy with only the anchors present once they have entered, at
            // the power the schedule gives
            PlateLikelihoodEstimator* anchors_only = static_cast<PlateLikelihoodEstimator*>(
                make_model_statement_estimator(model["factor"][n - 1], model, &placeholder_rng, &placeholder_seed, data, false));
            anchors_only->set_entering(variable, SplitMergeMCMC::order_variable(variable), SplitMergeMCMC::anchor_count_variable(variable));
            if (counts)
              anchors_only->set_count_labellings(true, count_alone);
            positions.push_back(estimators.size());
            AnnealedLikelihoodEstimator* raised = new AnnealedLikelihoodEstimator(&placeholder_rng, &placeholder_seed, data, anchors_only,
                                                                                  annealing_power, SplitMergeMCMC::power_variable(variable), false);
            estimators.push_back(count_alone ? raised : at_held_power(model, n, raised, &placeholder_rng, &placeholder_seed, data));
          }
        }
        VectorFactors* factors = new VectorFactors(estimators);
        RestrictedGibbsProposalKernel* proposal = new RestrictedGibbsProposalKernel(
            variable, SplitMergeMCMC::order_variable(variable), SplitMergeMCMC::count_variable(variable),
            SplitMergeMCMC::labels_variable(variable), anchors, new VectorIndex(positions));
        // (the threshold is an effective sample size in particles: half of them)
        SMCGeneric* sampler = new SMCGeneric(&placeholder_rng, &placeholder_seed, data, particles, 0.5*double(particles), factors,
                                             new VectorIndex(positions), SplitMergeMCMC::count_variable(variable),
                                             proposal, new InvolutionProposalKernel());
        InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
        if (several)
          mcmc = new SplitMergeMCMC(1, kernel, variable, labels, anchors, anneal, sampler);
        else
          mcmc = new SplitMergeMCMC(termination_method, kernel, variable, labels, anchors, anneal, sampler);
        if (settings.contains("resampling_scheme"))
          static_cast<SplitMergeMCMC*>(mcmc)->set_resampling_scheme(resampling_scheme_from_name(settings["resampling_scheme"].as_string(), who));
        move_factors.push_back(set_move_factor_indices(
            mcmc, info, "mh", full_index,
            check_factor_index, simulate_mh_proposal_index + 1, appended));
        simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
      } else if (((*i) == 1) && model.contains("mh_proposal") &&
                 model["mh_proposal"][simulate_mh_proposal_index].is_list() &&
                 model["mh_proposal"][simulate_mh_proposal_index].contains("conditional_smc")) {
        // (dev/algorithms/conditional-smc.md CS2) conditional SMC on a
        // state-space model's latent path: particle Gibbs's x-step
        RecipeValue info = model["mh_proposal"][simulate_mh_proposal_index];
        RecipeValue settings = info["conditional_smc"];
        const std::string variable = settings["variable"].as_string();
        if (settings.contains("model_variable") && settings["model_variable"].as_bool()) {
          // (CS2b-4) the variable in the model: a conditional sampler from
          // its statement to its full conditional, made backwards from it
          // (B4c) every factor reading u annealed with power t (u's own
          // density, appended to the model's factors, has power 1 - t)
          std::vector<double> latent = settings["latent_factors"];
          std::vector<size_t> latent_factors;
          std::vector<double> annealed_factors = latent;
          for (double f : latent) latent_factors.push_back(size_t(f) - 1);
          if (settings.contains("annealed_factors"))
            annealed_factors = static_cast<std::vector<double>>(settings["annealed_factors"]);
          // (AS13 step 3) on a subspace of theta (AS-MwPG) the prior stays
          // whole and only the other factors are annealed: no own density
          const bool on_subspace = settings.contains("subspace");
          if (!on_subspace)
          {
            bool appended_own = false;
            if (model.contains("conditional_own") && !model["conditional_own"].is_null())
              for (size_t j = 0; j < model["conditional_own"].size(); ++j)
                if (model["conditional_own"][j]["variable"].as_string() == variable)
                  appended_own = true;
            if (!appended_own)
              ilike::stop("conditional_smc(" + variable + ", …): the model's factors lack " + variable + "'s own density (compile the file with ilike::compile).");
          }
          const size_t particles = size_t(settings["particles"].as_double());
          LatentCandidates candidates(variable, "conditional_smc(" + variable + ", …)", particles,
                                      on_subspace ? NULL : settings["simulate"].function_pointer<SimulateIndependentProposalPtr>(),
                                      latent_factors, NULL);
          if (!info.contains("conditional_path"))
            ilike::stop("conditional_smc(" + variable + ", …): the sampler's kernel was not prepared (compile the file with ilike::compile).");
          RecipeValue path = info["conditional_path"];
          const size_t bridges = size_t(path["bridges"].as_double());
          if (full_index == NULL)
            ilike::stop("conditional_smc(" + variable + ", …): the index of the model's factors is not available.");
          // (placeholders: the sampler's SMC is redirected to a stream of the move's own at each run)
          static RandomNumberGenerator placeholder_rng;
          static size_t placeholder_seed = 0;
          // (CS2b-4b) sequence = parameter(epsilon, [...]): the factors reading
          // the parameter, at the given values in turn
          std::string sequence_variable;
          std::vector<double> schedule;
          std::vector<size_t> start_leaves_out;
          if (settings.contains("sequence_variable")) {
            sequence_variable = settings["sequence_variable"].as_string();
            schedule = static_cast<std::vector<double>>(settings["schedule"]);
            annealed_factors = static_cast<std::vector<double>>(settings["sequence_factors"]);
            // (the first particles are draws from u's own distribution: the
            // first weights divide by it, not by the target at the first value)
            for (double f : static_cast<std::vector<double>>(settings["other_factors"]))
              start_leaves_out.push_back(size_t(f) - 1);
          }
          // (B1) sequence = annealing([…]): the powers at the given points
          if (settings.contains("power_schedule"))
            schedule = static_cast<std::vector<double>>(settings["power_schedule"]);
          SMCPath *engine = make_conditional_sampler(&placeholder_rng, &placeholder_seed, data, model, model_parameters,
                                                     path["inner"], annealed_factors, particles,
                                                     schedule.empty() ? bridges + 1 : schedule.size() - 1,
                                                     size_t(path["sweeps"].as_double()), sequence_variable, schedule,
                                                     settings.contains("waste_free") ? size_t(settings["waste_free"].as_double()) : 0,
                                                     conditional_power_variable(variable), start_leaves_out);
          std::vector<size_t> kernel_positions;
          for (double position : static_cast<std::vector<double>>(path["kernel"]))
            kernel_positions.push_back(size_t(position));
          AnnealedPathKernel sampler(bridges, engine, full_index->duplicate(), kernel_positions);
          InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
          if (several)
            mcmc = new ConditionalSMCMCMC(1, kernel, candidates, particles, sampler);
          else
            mcmc = new ConditionalSMCMCMC(termination_method, kernel, candidates, particles, sampler);
          if (settings.contains("resampling_scheme"))
            static_cast<ConditionalSMCMCMC*>(mcmc)->set_resampling_scheme(
                resampling_scheme_from_name(settings["resampling_scheme"].as_string(), "conditional_smc(" + variable + ", …)"));
          if (on_subspace)
          {
            const std::string name = settings["subspace"].as_string();
            if (building_subspaces == NULL)
              ilike::stop("conditional_smc(" + variable + ", subspace = " + name + ".active, …): a subspace of the algorithm is needed (MCMC).");
            std::shared_ptr<SubspaceBasis> basis = find_building_subspace(name);
            if (basis->points() > 0)
              ilike::stop("conditional_smc(" + variable + ", subspace = " + name + ".active, …) is for a subspace of a vector variable, not of points.");
            static_cast<ConditionalSMCMCMC*>(mcmc)->set_subspace(basis);
          }
          move_factors.push_back(set_move_factor_indices(
              mcmc, info, "mh", full_index,
              check_factor_index, simulate_mh_proposal_index + 1, appended));
          simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
          moves.push_back(mcmc);
          continue;
        }
        const size_t factor = size_t(settings["factor"].as_double()) - 1;
        const size_t particles = size_t(settings["particles"].as_double());
        const bool backward = settings["backward"].as_bool();
        const bool ancestor_sampling = settings["ancestor_sampling"].as_bool();
        InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
        if (several)
          mcmc = new ConditionalSMCMCMC(1, kernel, variable, factor, particles, backward, ancestor_sampling);
        else
          mcmc = new ConditionalSMCMCMC(termination_method, kernel, variable, factor, particles, backward, ancestor_sampling);
        if (settings.contains("resampling_scheme"))
          static_cast<ConditionalSMCMCMC*>(mcmc)->set_resampling_scheme(
              resampling_scheme_from_name(settings["resampling_scheme"].as_string(), "conditional_smc(" + variable + ", …)"));
        move_factors.push_back(set_move_factor_indices(
            mcmc, info, "mh", full_index,
            check_factor_index, simulate_mh_proposal_index + 1, appended));
        // (C377) on ssm(inner, path = x) the move reads no cached factor value
        // (on pf(…, path = x) it conditions on the factor's current run; its
        // factor index leaves the pf factor out, and an unadjusted move there
        // has no gradient of the estimate to use)
        if (model.contains("factor") && (factor < model["factor"].size()) && model["factor"][factor].is_list() &&
            model["factor"][factor].contains("algorithmic_likelihood") &&
            model["factor"][factor]["algorithmic_likelihood"].is_list() &&
            model["factor"][factor]["algorithmic_likelihood"].contains("type") &&
            iequals(find_builtin(model["factor"][factor]["algorithmic_likelihood"]["type"],
                                 BuiltinRole::AlgorithmicLikelihood).name, "ssm"))
          move_factors.back().reads_cached = false;
        simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
      } else if (((*i) == 1) && model.contains("mh_proposal") &&
                 model["mh_proposal"][simulate_mh_proposal_index].is_list() &&
                 model["mh_proposal"][simulate_mh_proposal_index].contains("conditional_is")) {
        // (dev/algorithms/conditional-smc.md CS1) conditional importance
        // sampling on a latent variable: Gibbs GIMH's x-step, always accepted
        RecipeValue info = model["mh_proposal"][simulate_mh_proposal_index];
        RecipeValue settings = info["conditional_is"];
        std::vector<double> latent = settings["latent_factors"];
        std::vector<size_t> latent_factors;
        for (double f : latent) latent_factors.push_back(size_t(f) - 1);
        const std::string u = settings["variable"].as_string();
        LatentCandidates candidates(u, "conditional_is(" + u + ", …)", size_t(settings["points"].as_double()),
                                    settings["simulate"].function_pointer<SimulateIndependentProposalPtr>(),
                                    latent_factors, settings["own_log"].function_pointer<GetMatrixPtr>());
        const bool by_element = settings["by_element"].as_bool();
        InvolutionProposalKernel *kernel = new InvolutionProposalKernel();
        if (several)
          mcmc = new ConditionalImportanceMCMC(1, kernel, candidates, by_element);
        else
          mcmc = new ConditionalImportanceMCMC(termination_method, kernel, candidates, by_element);
        move_factors.push_back(set_move_factor_indices(
            mcmc, info, "mh", full_index,
            check_factor_index, simulate_mh_proposal_index + 1, appended));
        simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
      } else if ((*i) == 1) {
        ProposalKernel *proposal;

        if (model.contains("mh_proposal")) {
          RecipeValue proposal_infos = model["mh_proposal"];
          if ((proposal_infos[simulate_mh_proposal_index]).is_list()) {
            proposal =
                get_mh_proposal(proposal_infos[simulate_mh_proposal_index],
                                model_parameters, data);
            attach_transform(proposal, proposal_infos[simulate_mh_proposal_index]);
            attach_prox(proposal, proposal_infos[simulate_mh_proposal_index], data); // (C539)
            attach_onehot(proposal, proposal_infos[simulate_mh_proposal_index], data); // (C545)
            attach_mcmc_adaptor(proposal,
                                proposal_infos[simulate_mh_proposal_index],
                                "mh", model_parameters);
            attach_smc_adaptor(proposal, proposal_infos[simulate_mh_proposal_index],
                               model_parameters);
          } else {
            ilike::stop("Error in mcmc proposals part of model file.");
          }

          // the No-U-Turn sampler: its own move, with the Hamiltonian system
          // of its proposal (C210)
          RecipeValue mh_info = proposal_infos[simulate_mh_proposal_index];
          bool nuts = mh_info.contains("mh_proposal") && mh_info["mh_proposal"].is_list() &&
                      mh_info["mh_proposal"].contains("type") && (mh_info["mh_proposal"]["type"].as_string() == "nuts");
          bool slice = mh_info.contains("mh_proposal") && mh_info["mh_proposal"].is_list() &&
                       mh_info["mh_proposal"].contains("type") && ((mh_info["mh_proposal"]["type"].as_string() == "slice") ||
                                                                   (mh_info["mh_proposal"]["type"].as_string() == "elliptical"));
          // (C520) the discrete-time bouncy sampler: its own move
          bool bouncy = mh_info.contains("mh_proposal") && mh_info["mh_proposal"].is_list() &&
                        mh_info["mh_proposal"].contains("type") && (mh_info["mh_proposal"]["type"].as_string() == "bouncy");
          // (C521) zig_zag and bps: their own move
          bool pdmp = mh_info.contains("mh_proposal") && mh_info["mh_proposal"].is_list() &&
                      mh_info["mh_proposal"].contains("type") && ((mh_info["mh_proposal"]["type"].as_string() == "zig_zag") ||
                                                                  (mh_info["mh_proposal"]["type"].as_string() == "bps") ||
                                                                  (mh_info["mh_proposal"]["type"].as_string() == "boomerang") ||
                                                                  (mh_info["mh_proposal"]["type"].as_string() == "local_bps"));
          if (pdmp) {
            PDMPProposalKernel *settings = dynamic_cast<PDMPProposalKernel*>(proposal);
            if (settings == NULL)
              ilike::stop("zig_zag or bps: the move's kernel is missing.");
            // (C521) bound = user(cpp::f)
            if (mh_info.contains("pdmp_bound"))
            {
              // (C524) f returning a matrix: affine or per-coordinate bounds
              // (C536) f taking the control variate's centre as a fifth argument
              if (mh_info["pdmp_bound"].contains("centred"))
              {
                if (mh_info["pdmp_bound"].contains("matrix"))
                  settings->set_centred_bounds(mh_info["pdmp_bound"]["function"].function_pointer<PDMPCentredBoundsPtr>(), data);
                else
                  settings->set_centred_bound(mh_info["pdmp_bound"]["function"].function_pointer<PDMPCentredBoundPtr>(), data);
              }
              else if (mh_info["pdmp_bound"].contains("matrix"))
                settings->set_user_bounds(mh_info["pdmp_bound"]["function"].function_pointer<PDMPBoundsPtr>(), data);
              else
                settings->set_user_bound(mh_info["pdmp_bound"]["function"].function_pointer<PDMPBoundPtr>(), data);
            }
            if (several)
              mcmc = new PDMPMCMC(1, settings);
            else
              mcmc = new PDMPMCMC(termination_method, settings);
          } else if (bouncy) {
            DiscreteBouncyProposalKernel *settings = dynamic_cast<DiscreteBouncyProposalKernel*>(proposal);
            if (settings == NULL)
              ilike::stop("ilike::bouncy: the move's kernel is missing.");
            if (several)
              mcmc = new DiscreteBouncyMCMC(1, settings);
            else
              mcmc = new DiscreteBouncyMCMC(termination_method, settings);
          } else
          if (slice) {
            // slice sampling (dev/plan.md 3.21 (c3)): its own move, with the
            // settings held by its proposal
            SlicePointProposalKernel *settings = dynamic_cast<SlicePointProposalKernel*>(proposal);
            if (several)
              mcmc = new SliceMCMC(1, settings);
            else
              mcmc = new SliceMCMC(termination_method, settings);
          } else if (proposal_infos[simulate_mh_proposal_index].contains("delayed_rejection")) {
            // (C517) delayed rejection: the later stages' proposals, built as the
            // first ((C542) stages 2, …, k; "second" alone in older recipes)
            const RecipeValue &settings = proposal_infos[simulate_mh_proposal_index]["delayed_rejection"];
            std::vector<RecipeValue> nodes;
            if (settings.contains("stages"))
              for (size_t k = 0; k < settings["stages"].size(); ++k)
                nodes.push_back(settings["stages"][k]);
            else
              nodes.push_back(settings["second"]);
            std::vector<ProposalKernel*> later;
            for (const RecipeValue &node : nodes)
            {
              RecipeValue info = RecipeValue::list();
              info.push_back(node, "mh_proposal");
              later.push_back(get_mh_proposal(info, model_parameters, data));
              if (!later.back()->can_be_evaluated())
                ilike::stop("delayed_rejection: every stage's proposal needs a density.");
            }
            if (!proposal->can_be_evaluated())
              ilike::stop("delayed_rejection: every stage's proposal needs a density.");
            DelayedRejectionMCMC *dr = (several) ? new DelayedRejectionMCMC(1, proposal, later)
                                                 : new DelayedRejectionMCMC(termination_method, proposal, later);
            // (C545, F3) DRAM: the variable whose covariance the stages share
            if (proposal_infos[simulate_mh_proposal_index]["mh_proposal"].contains("variables"))
              dr->set_adapted_variable(proposal_infos[simulate_mh_proposal_index]["mh_proposal"]["variables"].as_string());
            mcmc = dr;
          } else if (proposal_infos[simulate_mh_proposal_index].contains("rj")) {
            // (dev/plan.md 3.22 U6, C315) reversible jump with the user's map
            RecipeValue rj = proposal_infos[simulate_mh_proposal_index]["rj"];
            std::vector<std::string> variables = rj["variables"];
            InvolutionStep *step = new InvolutionStep(read_involution_functions(rj, "rj", data),
                                                      rj["indicator"].as_string(), variables, size_t(rj["check"].as_double()),
                                                      read_jump_path(proposal_infos[simulate_mh_proposal_index], rj, "rj",
                                                                     model, model_parameters, data, full_index));
            if (rj.contains("shared_streams"))
              step->set_shared_streams(true); // (C387)
            RatioEstimatingMHMCMC *rj_move = (several) ? new RatioEstimatingMHMCMC(1, proposal, step)
                                                                       : new RatioEstimatingMHMCMC(termination_method, proposal, step);
            rj_move->estimated_ratio().set_points(size_t(rj["points"].as_double()));
            mcmc = rj_move;
          } else if (proposal_infos[simulate_mh_proposal_index].contains("birth_death")) {
            // (dev/plan.md 3.22 U6, C313) reversible jump: birth and death of
            // entries, a state step of the ratio-estimating move, with the
            // dimension_jump proposal on the indicator
            RecipeValue bd = proposal_infos[simulate_mh_proposal_index]["birth_death"];
            std::vector<std::string> variables = bd["variables"];
            // (C316) the same step as rj(…), with built-in functions
            InvolutionStep *step = new InvolutionStep(read_involution_functions(bd, "birth_death", data),
                                                      bd["indicator"].as_string(), variables, 0,
                                                      read_jump_path(proposal_infos[simulate_mh_proposal_index], bd, "birth_death",
                                                                     model, model_parameters, data, full_index));
            if (bd.contains("shared_streams"))
              step->set_shared_streams(true); // (C387)
            RatioEstimatingMHMCMC *bd_move = (several) ? new RatioEstimatingMHMCMC(1, proposal, step)
                                                                       : new RatioEstimatingMHMCMC(termination_method, proposal, step);
            bd_move->estimated_ratio().set_points(size_t(bd["points"].as_double()));
            mcmc = bd_move;
          } else if (proposal_infos[simulate_mh_proposal_index].contains("multiple_try")) {
            // (C542, mcmc-kernels.md L2) multiple-try Metropolis with a proposal that is not symmetric
            const RecipeValue &settings = proposal_infos[simulate_mh_proposal_index]["multiple_try"];
            MultipleTryStep *step = new MultipleTryStep(size_t(settings["tries"].as_double()), true);
            if (settings.contains("parallel")) { // (C545)
              refuse_r_functions_in_threads(model);
              step->set_parallel(true, model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 1);
            }
            mcmc = (several) ? new RatioEstimatingMHMCMC(1, proposal, step)
                             : new RatioEstimatingMHMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_mh_proposal_index].contains("averaged")) {
            // (U5b) MHAAR-RB with a proposal that is not symmetric
            RatioStep *step = read_averaged_step(proposal_infos[simulate_mh_proposal_index]["averaged"]);
            mcmc = (several) ? new RatioEstimatingMHMCMC(1, proposal, step)
                                              : new RatioEstimatingMHMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_mh_proposal_index].contains("annealed")) {
            // (dev/plan.md 3.22 U5a, C311) AIS MCMC with a proposal that is not
            // symmetric: the same state step, in the Metropolis-Hastings form
            AnnealedLatentStep *step = read_annealed_step(proposal_infos[simulate_mh_proposal_index], "mh", model, model_parameters, data, full_index);
            mcmc = (several) ? new RatioEstimatingMHMCMC(1, proposal, step)
                             : new RatioEstimatingMHMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_mh_proposal_index].contains("exchange")) {
            // the exchange algorithm with a proposal that is not symmetric
            // (MALA-exchange, dev/plan.md 3.22 U1b)
            RecipeValue entries = proposal_infos[simulate_mh_proposal_index]["exchange"];
            std::vector<ExchangeField> fields = read_exchange_fields(entries, model, model_parameters, data);
            RatioEstimatingMHMCMC *ratio_move;
            if (several)
              ratio_move = new RatioEstimatingMHMCMC(1, proposal, new ExchangeRatioStep(fields, data, model.contains("data_tempering_variable") ? model["data_tempering_variable"].as_string() : std::string()));
            else
              ratio_move = new RatioEstimatingMHMCMC(termination_method, proposal, new ExchangeRatioStep(fields, data, model.contains("data_tempering_variable") ? model["data_tempering_variable"].as_string() : std::string()));
            RecipeValue info = proposal_infos[simulate_mh_proposal_index];
            if (info.contains("exchange_points"))
              ratio_move->estimated_ratio().set_points(size_t(info["exchange_points"].as_double()));
            if (info.contains("exchange_noisy"))
              ratio_move->estimated_ratio().set_noisy(info["exchange_noisy"].as_bool());
            if (info.contains("exchange_parallel"))
              ratio_move->estimated_ratio().set_parallel(info["exchange_parallel"].as_bool(),
                                                         model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 1);
            mcmc = ratio_move;
          } else if (nuts) {
            HMCProposalKernel *system = dynamic_cast<HMCProposalKernel*>(proposal);
            if (several)
              mcmc = new NoUTurnMCMC(1, system);
            else
              mcmc = new NoUTurnMCMC(termination_method, system);
          } else if (several) {
            mcmc = new MetropolisHastingsMCMC(1, proposal);
          } else {
            mcmc = new MetropolisHastingsMCMC(termination_method, proposal);
          }

          // The factor indices are stored inside this proposal's block of the
          // recipe (model$mh_proposal[[k]]$mh_factor_index), not in the list.
          RecipeValue current_proposal_info = proposal_infos[simulate_mh_proposal_index];
          move_factors.push_back(set_move_factor_indices(
              mcmc, current_proposal_info, "mh", full_index,
              check_factor_index, simulate_mh_proposal_index + 1, appended));
          // (C387) a jump with streams = shared
          for (const char *kind : {"rj", "birth_death"})
            if (current_proposal_info.contains(kind) && current_proposal_info[kind].is_list() &&
                current_proposal_info[kind].contains("shared_streams"))
              move_factors.back().shared_streams = true;

          simulate_mh_proposal_index = simulate_mh_proposal_index + 1;
        } else {
          ilike::stop("No mh_proposal found.");
        }
      } else if ((*i) == 2) {
        IndependentProposalKernel *proposal;

        if (model.contains("imh_proposal")) {
          RecipeValue proposal_infos = model["imh_proposal"];

          if ((proposal_infos[simulate_imh_proposal_index]).is_list()) {
            proposal =
                get_imh_proposal(proposal_infos[simulate_imh_proposal_index],
                                 model_parameters, data);
            attach_smc_adaptor(proposal, proposal_infos[simulate_imh_proposal_index],
                               model_parameters);
          } else {
            ilike::stop("Error in mcmc proposals part of model file.");
          }

          if (several) {
            mcmc = new MetropolisHastingsMCMC(1, proposal);
          } else {
            mcmc = new MetropolisHastingsMCMC(termination_method, proposal);
          }

          // The factor indices are stored inside this proposal's block of the
          // recipe (model$imh_proposal[[k]]$imh_factor_index), not in the list.
          RecipeValue current_proposal_info = proposal_infos[simulate_imh_proposal_index];
          move_factors.push_back(set_move_factor_indices(
              mcmc, current_proposal_info, "imh", full_index,
              check_factor_index, simulate_imh_proposal_index + 1, appended));

          simulate_imh_proposal_index = simulate_imh_proposal_index + 1;
        } else {
          ilike::stop("No imh_proposal found.");
        }
      } else if ((*i) == 3) {
        SymmetricProposalKernel *proposal;

        if (model.contains("m_proposal")) {
          RecipeValue proposal_infos = model["m_proposal"];

          if ((proposal_infos[simulate_m_proposal_index]).is_list() &&
              proposal_infos[simulate_m_proposal_index].contains("m_elements")) {
            // a scan over elements (I4c): one Metropolis move per element, in
            // order, each with the factor indices of the move's entry
            RecipeValue current_proposal_info = proposal_infos[simulate_m_proposal_index];
            const RecipeValue &elements = current_proposal_info["m_elements"];
            std::string variable = elements["variable"].as_string();
            std::string element_type = elements["type"].as_string();
            ElementStep step = (element_type == "norm_rw") ? ElementStep::normal
                             : (element_type == "unif_rw") ? ElementStep::uniform
                             : (element_type == "gibbs_normal") ? ElementStep::normal_conditional
                             : (element_type == "gibbs_gamma") ? ElementStep::gamma_conditional
                             : (element_type == "gibbs_invgamma") ? ElementStep::invgamma_conditional
                             : (element_type == "gibbs_beta") ? ElementStep::beta_conditional
                             : (element_type == "locally_balanced") ? ElementStep::locally_balanced : ElementStep::flip;
            // gibbs: over the element's states, or from its normal full
            // conditional (gibbs_normal, C206); no move through proposed particles
            bool gibbs = (element_type == "gibbs") || (element_type == "gibbs_normal") || (element_type == "gibbs_gamma") ||
                         (element_type == "gibbs_invgamma") || (element_type == "gibbs_beta") ||
                         (element_type == "locally_balanced"); // (C540: exact ratios, in place only)
            std::vector<double> states;
            if ((element_type == "gibbs") || (element_type == "locally_balanced"))
              states = elements["values"].as_doubles();
            std::vector<double> rows = elements["rows"].as_doubles();
            std::vector<double> columns = elements["columns"].as_doubles();
            std::vector<double> scales = elements["scales"].as_doubles();
            std::vector<MCMC *> element_moves;
            element_moves.reserve(rows.size());
            MoveFactors first_factors;
            // (gibbs has no move through proposed particles)
            // adaptation (dev/plan.md, "adaptation of element moves"): a step per
            // element adapted along the chain (adapt = scale(…)), and/or set from
            // SMC particles (smc_adapt = gaussian(c))
            bool element_adapts = elements.contains("adapt");
            double element_target = 0.44, element_kappa = 0.6, element_gain = 1.0;
            bool element_averaged = false;
            VenterGain element_venter; // (SA (d), C550) gain = venter(…)
            if (element_adapts) {
              BuiltinArguments adaptor = bind_builtin(elements["adapt"], BuiltinRole::MCMCAdaptor, model_parameters);
              if (adaptor.builtin() != "scale")
                ilike::stop("moves on elements adapt with adapt = scale(…).");
              if (adaptor.given("target"))
                element_target = adaptor.real("target");
              element_kappa = adaptor.real("kappa");
              element_gain = adaptor.real("C");
              element_averaged = adaptor.logical("averaged");
              if (adaptor.given("venter_c")) {
                element_venter.on = true;
                element_venter.c = adaptor.real("venter_c");
                if (adaptor.given("venter_floor"))
                  element_venter.floor = adaptor.real("venter_floor");
                if (adaptor.given("venter_decay"))
                  element_venter.c_decay = adaptor.real("venter_decay");
                if (!adaptor.given("kappa"))
                  element_kappa = 1.0; // (C550) Venter's form, 1/k
              }
            }
            double element_smc_constant = 0.0;
            // esjd (C226): one multiplier of every element's step per particle,
            // its adaptor on the first element's kernel (the scan reads it there)
            ESJDAdaptor* element_esjd = NULL;
            if (elements.contains("smc_adapt")) {
              BuiltinArguments adaptor = bind_builtin(elements["smc_adapt"], BuiltinRole::SMCAdaptor, model_parameters);
              if (adaptor.builtin() == "esjd") {
                if (!adaptor.given("scale") || adaptor.given("step") || adaptor.given("steps"))
                  ilike::stop("esjd on elements tunes a multiplier of the elements' steps: esjd(scale = [lower, upper]).");
                arma::colvec r = adaptor.vector("scale");
                if ((r.n_elem != 2) || !(r[0] > 0.0) || !(r[0] <= r[1]))
                  ilike::stop("esjd: scale = [lower, upper], with 0 < lower <= upper.");
                std::string metric = adaptor.string("metric");
                if ((metric != "diagonal") && (metric != "full"))
                  ilike::stop("esjd: metric is \"diagonal\" or \"full\".");
                element_esjd = new ESJDAdaptor(variable, {"scale"}, {r[0]}, {r[1]}, {false}, adaptor.real("a"),
                                               adaptor.real("perturb"), metric == "full", -1);
              } else if (adaptor.builtin() != "gaussian") {
                ilike::stop("moves on elements are set from SMC particles with smc_adapt = gaussian(c) or esjd(scale = [lower, upper]).");
              } else
                element_smc_constant = adaptor.given("c") ? adaptor.real("c") : 2.38;
            }
            for (size_t e = 0; (e < rows.size()) && !gibbs; ++e) {
              ElementRandomWalkProposalKernel *element_kernel =
                  new ElementRandomWalkProposalKernel(variable, size_t(rows[e]), size_t(columns[e]), scales[e], step);
              if (element_adapts)
              {
                ElementScaleAdaptor* element_adaptor = new ElementScaleAdaptor(element_target, element_kappa, element_gain,
                                                                               element_averaged);
                element_adaptor->set_venter(element_venter);
                if (elements.contains("adapt_until"))
                  element_adaptor->set_until(AdaptationCriterion::from_recipe(elements["adapt_until"]));
                element_kernel->set_mcmc_adaptor(element_adaptor);
              }
              if (element_smc_constant > 0.0)
                element_kernel->set_smc_adaptor(new ElementSMCAdaptor(element_smc_constant));
              if ((e == 0) && (element_esjd != NULL))
                element_kernel->set_smc_adaptor(element_esjd);
              MCMC *element_move = new MetropolisMCMC(1, element_kernel);
              MoveFactors factors = set_move_factor_indices(
                  element_move, current_proposal_info, "m", full_index,
                  check_factor_index, simulate_m_proposal_index + 1, appended);
              if (e == 0)
                first_factors = factors;
              element_moves.push_back(element_move);
            }
            // in place (I4c-2), with the moves above for where that does not
            // apply; or (internal option, for tests) the moves above alone
            bool in_place = gibbs || !(model.contains("in_place_moves") && !model["in_place_moves"].as_bool());
            MCMCTermination *scan_termination = (several) ? NULL : termination_method;
            if (in_place) {
              std::vector<size_t> element_rows, element_columns;
              for (size_t e = 0; e < rows.size(); ++e) {
                element_rows.push_back(size_t(rows[e]));
                element_columns.push_back(size_t(columns[e]));
              }
              InPlaceElementScanMCMC *scan = new InPlaceElementScanMCMC(scan_termination, element_moves, variable,
                                                                        element_rows, element_columns, scales, step, states);
              scan->set_smc_constant(element_smc_constant);
              if (elements.contains("free_labels") && elements["free_labels"].as_bool() && (element_type != "locally_balanced"))
                scan->set_free_labels(true);
              if (elements.contains("balance"))
                scan->set_balance_sqrt(elements["balance"].as_string() == "sqrt"); // (C540)
              // (C468) entries beyond the model indicator's value skipped
              if (elements.contains("active_indicator"))
                scan->set_active_indicator(elements["active_indicator"].as_string(), size_t(elements["active_dimension"].as_double()));
              // (unbiased MCMC, UM-27.3) the move's coupling = … for its element draws
              set_move_coupling(scan, current_proposal_info);
              mcmc = scan;
              move_factors.push_back(set_move_factor_indices(mcmc, current_proposal_info, "m", full_index,
                                                             check_factor_index, simulate_m_proposal_index + 1, appended));
            } else {
              move_factors.push_back(first_factors);
              if (scan_termination == NULL)
                mcmc = new DeterministicScanMCMC(element_moves);
              else
                mcmc = new DeterministicScanMCMC(termination_method, element_moves);
            }
            simulate_m_proposal_index = simulate_m_proposal_index + 1;
            moves.push_back(mcmc);
            continue;
          }
          if ((proposal_infos[simulate_m_proposal_index]).is_list()) {
            proposal = get_m_proposal(proposal_infos[simulate_m_proposal_index],
                                      model_parameters, data);
            attach_transform(proposal, proposal_infos[simulate_m_proposal_index]);
            attach_mcmc_adaptor(proposal,
                                proposal_infos[simulate_m_proposal_index],
                                "m", model_parameters);
            attach_smc_adaptor(proposal, proposal_infos[simulate_m_proposal_index],
                               model_parameters);
          } else {
            ilike::stop("Error in mcmc proposals part of model file.");
          }

          if (proposal_infos[simulate_m_proposal_index].contains("multiple_try")) {
            // (C516) multiple-try Metropolis: a state step of the ratio-estimating move
            const RecipeValue &settings = proposal_infos[simulate_m_proposal_index]["multiple_try"];
            MultipleTryStep *step = settings.contains("threshold")
              ? new MultipleTryStep(settings["threshold"].as_double(), size_t(settings["max_tries"].as_double()))
              : new MultipleTryStep(size_t(settings["tries"].as_double()));
            if (settings.contains("parallel")) { // (C545)
              refuse_r_functions_in_threads(model);
              step->set_parallel(true, model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 1);
            }
            mcmc = (several) ? new RatioEstimatingMCMC(1, proposal, step)
                             : new RatioEstimatingMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_m_proposal_index].contains("averaged")) {
            // (dev/plan.md 3.22 U5b) MHAAR-RB: a state step of the ratio-estimating move
            RatioStep *step = read_averaged_step(proposal_infos[simulate_m_proposal_index]["averaged"]);
            mcmc = (several) ? new RatioEstimatingMCMC(1, proposal, step)
                                              : new RatioEstimatingMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_m_proposal_index].contains("annealed")) {
            // (dev/plan.md 3.22 U5a) AIS MCMC: the kernel's moves, named by
            // their positions in the cycle, are attached once the cycle is built
            // (C311: a state step of the ratio-estimating move)
            AnnealedLatentStep *step = read_annealed_step(proposal_infos[simulate_m_proposal_index], "m", model, model_parameters, data, full_index);
            mcmc = (several) ? new RatioEstimatingMCMC(1, proposal, step)
                             : new RatioEstimatingMCMC(termination_method, proposal, step);
          } else if (proposal_infos[simulate_m_proposal_index].contains("exchange")) {
            // the exchange algorithm (dev/plan.md 3.22 U1): one entry per
            // unnormalised distribution whose normaliser the move changes
            RecipeValue entries = proposal_infos[simulate_m_proposal_index]["exchange"];
            std::vector<ExchangeField> fields = read_exchange_fields(entries, model, model_parameters, data);
            RatioEstimatingMCMC *ratio_move;
            if (several)
              ratio_move = new RatioEstimatingMCMC(1, proposal, new ExchangeRatioStep(fields, data, model.contains("data_tempering_variable") ? model["data_tempering_variable"].as_string() : std::string()));
            else
              ratio_move = new RatioEstimatingMCMC(termination_method, proposal, new ExchangeRatioStep(fields, data, model.contains("data_tempering_variable") ? model["data_tempering_variable"].as_string() : std::string()));
            if (proposal_infos[simulate_m_proposal_index].contains("exchange_points"))
              ratio_move->estimated_ratio().set_points(size_t(proposal_infos[simulate_m_proposal_index]["exchange_points"].as_double()));
            if (proposal_infos[simulate_m_proposal_index].contains("exchange_noisy"))
              ratio_move->estimated_ratio().set_noisy(proposal_infos[simulate_m_proposal_index]["exchange_noisy"].as_bool());
            if (proposal_infos[simulate_m_proposal_index].contains("exchange_parallel"))
              ratio_move->estimated_ratio().set_parallel(proposal_infos[simulate_m_proposal_index]["exchange_parallel"].as_bool(),
                                       model.contains("number_of_threads") ? size_t(model["number_of_threads"].as_double()) : 1);
            mcmc = ratio_move;
          } else if (several) {
            mcmc = new MetropolisMCMC(1, proposal);
          } else {
            mcmc = new MetropolisMCMC(termination_method, proposal);
          }

          // The factor indices are stored inside this proposal's block of the
          // recipe (model$m_proposal[[k]]$m_factor_index), not in the list.
          RecipeValue current_proposal_info = proposal_infos[simulate_m_proposal_index];
          move_factors.push_back(set_move_factor_indices(
              mcmc, current_proposal_info, "m", full_index,
              check_factor_index, simulate_m_proposal_index + 1, appended));

          simulate_m_proposal_index = simulate_m_proposal_index + 1;
        } else {
          ilike::stop("No m_proposal found.");
        }
      } else if ((*i) == 4) {
        ProposalKernel *proposal;

        if (model.contains("unadjusted_proposal")) {
          RecipeValue proposal_infos = model["unadjusted_proposal"];
          if ((proposal_infos[simulate_unadjusted_proposal_index]).is_list()) {
            proposal = get_unadjusted_proposal(
                proposal_infos[simulate_unadjusted_proposal_index],
                model_parameters, data);
            attach_transform(proposal, proposal_infos[simulate_unadjusted_proposal_index]);
            attach_prox(proposal, proposal_infos[simulate_unadjusted_proposal_index], data); // (C539)
            attach_onehot(proposal, proposal_infos[simulate_unadjusted_proposal_index], data); // (C545)
            // (R) robbins_monro's function h
            if (proposal_infos[simulate_unadjusted_proposal_index].contains("robbins_monro_h")) {
              OptimiserProposalKernel* root = dynamic_cast<OptimiserProposalKernel*>(proposal);
              if (root == NULL)
                ilike::stop("robbins_monro(…, h = …): the move's kernel is missing.");
              root->set_direction_function(proposal_infos[simulate_unadjusted_proposal_index]["robbins_monro_h"].function_pointer<SimulateIndependentProposalPtr>());
            }
            // (C533) adapt = …: only adaptors that need no acceptance rate
            attach_mcmc_adaptor(proposal,
                                proposal_infos[simulate_unadjusted_proposal_index],
                                "unadjusted", model_parameters);
            if (proposal->adaptor_needs_acceptance())
              ilike::stop("adapt = …: an unadjusted move has no acceptance rate for this adaptor to read; "
                   "the adaptors for unadjusted moves are control_variate(…), with subsample = m, and precondition(until = iterations(n)).");
            attach_smc_adaptor(proposal,
                               proposal_infos[simulate_unadjusted_proposal_index],
                               model_parameters);
          } else {
            ilike::stop("Error in mcmc proposals part of model file.");
          }

          if (several) {
            mcmc = new UnadjustedMCMC(1, proposal);
          } else {
            mcmc = new UnadjustedMCMC(termination_method, proposal);
          }

          // The factor indices are stored inside this proposal's block of the
          // recipe (model$unadjusted_proposal[[k]]$unadjusted_factor_index), not in the list.
          RecipeValue current_proposal_info = proposal_infos[simulate_unadjusted_proposal_index];
          move_factors.push_back(set_move_factor_indices(
              mcmc, current_proposal_info, "unadjusted", full_index,
              check_factor_index, simulate_unadjusted_proposal_index + 1, appended));

          simulate_unadjusted_proposal_index =
              simulate_unadjusted_proposal_index + 1;
        } else {
          ilike::stop("No unadjusted_proposal found.");
        }
      } else {
        ilike::stop("get_mcmc: invalid type in order_of_mcmc.");
      }

      moves.push_back(mcmc);
    }

    check_unadjusted_compatibility(move_factors);
    check_shared_streams(move_factors, factors);
    set_move_bernoulli_factories(moves, move_factors, model, data); // (BA-2)
    chain_start = set_move_stages(moves, move_factors, model); // (DA1)
    // (C2990) what the moves need of their factors, compared with what these
    // are: here, after the stages have set each proposal's gradient factors
    if (moves.size() == move_factors.size()) {
      std::vector<std::vector<size_t>> own;
      for (const MoveFactors &move : move_factors) {
        own.push_back(move.used);
        if (move.used.empty() && move.cut.empty() && (full_index != NULL)) // (no factors named: all)
          own.back().assign(full_index->begin(), full_index->end());
      }
      check_factors(moves, own, factors);
      if (model.contains("ilike_refresh_by_default") && model["ilike_refresh_by_default"].as_bool())
        warn_of_estimates_kept(moves, own, factors, model); // (C3810) MCMC()
    }

    if (symmetric) {
      if (mcmc_weights_method.contains("func"))
        ilike::stop("The kernel of an annealed path is a symmetric scan of its moves, not a random choice among them.");
      for (MCMC *move : moves) {
        std::string why;
        if (!move->reversible_parts(why))
          ilike::stop("The kernel of an annealed path must be reversible, and one of its moves is not (" + why +
               "). Its moves can be Metropolis or Metropolis-Hastings moves (any proposal) or gibbs moves, singly or in loops.");
      }
      MCMC *scan = new SymmetricScanMCMC(termination_method, moves);
      scan->set_index_if_null(full_index);
      scan->set_thin(mcmc_thin);
      scan->set_burn_in(mcmc_burn_in);
      return scan;
    }

    if (model.contains("kernel_only_moves") && mcmc_weights_method.contains("func"))
      ilike::stop("Moves used only as kernels need sweep = deterministic(…), not weights.");
    if (mcmc_weights_method.contains("func")) {
      std::vector<double> mcmc_weights;

      RecipeValue mcmc_weights_value = mcmc_weights_method["func"];
      mcmc_weights = Rcpp::as<std::vector<double>>((mcmc_weights_value).function_pointer<NumericVectorPtr>()());
      // (C3810) simulated tempering adds a move along the path to the
      // section's own, whose weights do not count it (it was then never
      // made): half of the iterations make it
      if (model.contains("ilike_tempering_move") && model["ilike_tempering_move"].as_bool() && (mcmc_weights.size() + 1 == moves.size())) {
        double total = 0.0;
        for (double w : mcmc_weights)
          total += w;
        mcmc_weights.push_back(total);
      }

      if (moves.size() == 1) {
        mcmc->set_index_if_null(full_index);
        mcmc->set_thin(mcmc_thin);
        mcmc->set_burn_in(mcmc_burn_in);
        return mcmc;
      } else {
        MCMC *new_mcmc =
            new StochasticScanMCMC(termination_method, moves, mcmc_weights);
        new_mcmc->set_index_if_null(full_index);
        new_mcmc->set_thin(mcmc_thin);
        new_mcmc->set_burn_in(mcmc_burn_in);
        return new_mcmc;
      }
    } else {
      if (moves.size() == 1) {
        mcmc->set_index_if_null(full_index);
        mcmc->set_thin(mcmc_thin);
        mcmc->set_burn_in(mcmc_burn_in);
        return mcmc;
      } else {
        DeterministicScanMCMC *new_mcmc = new DeterministicScanMCMC(termination_method, moves);
        // (kernel-only moves) moves named only in kernels, left out of the
        // sweep: kept in the list (the paths find them by position), not run
        if (model.contains("kernel_only_moves")) {
          std::vector<double> skipped = model["kernel_only_moves"];
          std::vector<size_t> run;
          for (size_t k = 0; k < moves.size(); ++k)
            if (std::find(skipped.begin(), skipped.end(), double(k)) == skipped.end())
              run.push_back(k);
          new_mcmc->set_order(run);
        }
        new_mcmc->set_index_if_null(full_index);
        new_mcmc->set_thin(mcmc_thin);
        new_mcmc->set_burn_in(mcmc_burn_in);
        return new_mcmc;
      }
    }
  } else {
    ilike::stop("get_mcmc: order_of_mcmc not specified in model.");
  }
}



// [[Rcpp::export]]
size_t ilike_rdtsc() { return rdtsc(); }



// (C366) resampling_scheme = multinomial | stratified | systematic | residual
// in the algorithm's section (a method entry beside adaptive_resampling, so
// it reaches the inner runs of pf, ssm and smc factors too); stratified when
// not given
void apply_resampling_scheme(SMC *smc, const RecipeValue &model, const std::string &who) {
  if ((smc == NULL) || !model.contains("method"))
    return;
  RecipeValue method_info = model["method"];
  for (size_t i = 0; i < method_info.size(); ++i) {
    RecipeValue current_method = method_info[i];
    if (current_method.contains("resampling_scheme")) {
      smc->set_resampling_scheme(resampling_scheme_from_name(current_method["resampling_scheme"].as_string(), who));
      return;
    }
  }
}

void apply_pareto_smoothing(SMC *smc, const RecipeValue &model, bool can_resample) {
  if ((smc == NULL) || !model.contains("method"))
    return;
  RecipeValue method_info = model["method"];
  for (size_t i = 0; i < method_info.size(); ++i) {
    RecipeValue current_method = method_info[i];
    if (current_method.contains("smoothing")) {
      const std::string kind = current_method["smoothing"].as_string();
      int when = 0;
      if (kind == "pareto_when_resampling")
        when = 1;
      else if (kind == "pareto_when_not_resampling")
        when = 2;
      else if (kind == "pareto_for_adaptation")
        when = 3;
      else if (kind != "pareto")
        ilike::stop("smoothing = " + kind + ": smoothing = pareto, pareto(when = resampling), pareto(when = not_resampling) or pareto(use = adaptation).");
      // (P7) importance sampling never resamples; use = adaptation is for
      // the proposal's fits in adaptive importance sampling (iterations, adapt)
      if ((when == 1 || when == 2) && !can_resample)
        ilike::stop("smoothing = pareto(when = ...): importance sampling never resamples; use smoothing = pareto, or "
                   "smoothing = pareto(use = adaptation) with adaptive importance sampling.");
      smc->set_pareto_smoothing(true, when);
      // smoothing = pareto(above = a): only the generations whose raw k-hat is at least a (an entry of its own)
      for (size_t j = 0; j < method_info.size(); ++j)
        if (method_info[j].contains("smoothing_above"))
          smc->set_pareto_smoothing_above(method_info[j]["smoothing_above"].as_double());
      return;
    }
  }
}

SMCCriterion *get_resampling_method(const RecipeValue &model,
                                    const RecipeValue &model_parameters,
                                    size_t number_of_particles) {
  if (model.contains("method")) {
    RecipeValue method_info = model["method"];
    for (size_t i = 0; i < method_info.size(); ++i) {
      RecipeValue current_method = method_info[i];
      if (current_method.contains("adaptive_resampling"))
        return make_builtin_smc_criterion(current_method["adaptive_resampling"],
                                          BuiltinRole::AdaptiveResampling,
                                          model_parameters, number_of_particles);
    }
  }

  inform_once("No method set for adaptive resampling: defaulting to resampling whenever the ESS drops below the number of particles.");
  return new ESSSMCCriterion(double(number_of_particles));
}

SMCCriterion *get_adaptive_target_method(const RecipeValue &model,
                                         const RecipeValue &model_parameters,
                                         const RecipeValue &adaptive_target_method,
                                         size_t number_of_particles) {
  if (!adaptive_target_method.contains("method"))
    ilike::stop("No valid method found for adaptive target (need method).");
  return make_builtin_smc_criterion(adaptive_target_method, BuiltinRole::AdaptiveTarget,
                                    model_parameters, number_of_particles);
}

SMCTermination *get_smc_termination_method(const RecipeValue &model,
                                           const RecipeValue &model_parameters,
                                           const RecipeValue &smc_termination_method) {
  if (smc_termination_method.length() == 0)
    return NULL;
  if (!smc_termination_method.contains("method"))
    ilike::stop("No valid method found for SMC termination (method needed).");
  return make_builtin_smc_termination(smc_termination_method, model_parameters);
}

bool has_enk_shifter_method(const RecipeValue &model) {
  if (!model.contains("method"))
    return false;
  const RecipeValue &method_info = model["method"];
  for (size_t i = 0; i < method_info.size(); ++i)
    if (method_info[i].contains("enk_shifter") && method_info[i]["enk_shifter"].contains("type"))
      return true;
  return false;
}

EnsembleShifter *get_enk_shifter_method(const RecipeValue &model,
                                        const RecipeValue &model_parameters) {
  if (model.contains("method")) {
    RecipeValue method_info = model["method"];
    for (size_t i = 0; i < method_info.size(); ++i) {
      RecipeValue current_method = method_info[i];
      if (current_method.contains("enk_shifter") &&
          current_method["enk_shifter"].contains("type"))
        return make_builtin_enk_shifter(current_method["enk_shifter"], model_parameters);
    }
  }

  inform_once("No method set for shifting ensemble in EnK: defaulting to stochastic approach.");
  return new StochasticEnsembleShifter();
}

// (G, dev/algorithms/optimisation.md) annealing(…, steps = n): n powers added
// between the schedule's points, shared between its intervals by their
// lengths, measured linearly up to 1 and in log beyond 1 (an interval across 1
// is split there); equally spaced, or geometrically spaced above 1
static std::vector<double> annealing_steps(const std::vector<double> &schedule, size_t steps)
{
  for (size_t j = 1; j < schedule.size(); ++j)
    if (!(schedule[j] > schedule[j - 1]))
      ilike::stop("annealing(…, steps = n): the schedule must increase.");
  if (schedule.size() < 2)
    ilike::stop("annealing(…, steps = n): the schedule needs at least two points.");
  std::vector<double> points = {schedule[0]};
  for (size_t j = 1; j < schedule.size(); ++j)
  {
    if ((schedule[j - 1] < 1.0) && (schedule[j] > 1.0))
      points.push_back(1.0);
    points.push_back(schedule[j]);
  }
  std::vector<double> lengths;
  double total = 0.0;
  for (size_t j = 1; j < points.size(); ++j)
  {
    const double length = (points[j - 1] >= 1.0) ? std::log(points[j]/points[j - 1]) : (points[j] - points[j - 1]);
    lengths.push_back(length);
    total += length;
  }
  // the counts by the largest remainders
  std::vector<size_t> counts(lengths.size());
  std::vector<std::pair<double, size_t>> remainders;
  size_t given = 0;
  for (size_t j = 0; j < lengths.size(); ++j)
  {
    const double share = double(steps)*lengths[j]/total;
    counts[j] = size_t(std::floor(share));
    given += counts[j];
    remainders.push_back({share - std::floor(share), j});
  }
  std::sort(remainders.begin(), remainders.end(), [](const std::pair<double, size_t> &a, const std::pair<double, size_t> &b) { return a.first > b.first; });
  for (size_t r = 0; given < steps; ++r, ++given)
    counts[remainders[r % remainders.size()].second] += 1;
  std::vector<double> result = {points[0]};
  for (size_t j = 1; j < points.size(); ++j)
  {
    const double a = points[j - 1], b = points[j];
    const size_t k = counts[j - 1];
    for (size_t i = 1; i <= k; ++i)
    {
      const double u = double(i)/double(k + 1);
      result.push_back((a >= 1.0) ? a*std::pow(b/a, u) : a + u*(b - a));
    }
    result.push_back(b);
  }
  return result;
}

// The SMC sequences (/***smc_sequence,ilike::annealing(power,c(0,0.5,1))***/;
// the registry's role SMCSequence). The R binding evaluates the schedule and
// factor expressions (they are R expressions) and passes one built-in call
// per sequence, {builtin, arguments}, under "sequences" (role: SMCSequence,
// or EnKSequence for EnKI, which allows only annealing). Returned as before:
// (types, variables, schedules, bisections[, factors affected]).
RecipeValue get_smc_sequencer_info(const RecipeValue &model, const RecipeValue &model_parameters,
                            const RecipeValue &smc_sequencer_method, BuiltinRole role) {
  std::vector<std::string> types;
  std::vector<std::string> variables;
  std::vector<std::vector<double>> schedules;
  std::vector<double> factors_affected;
  bool any_factors = false;
  size_t number_of_bisections = 100;
  // (dev/plan.md 3.20, S2) data tempering's options: random order, anneal
  bool data_tempering = false;
  std::vector<double> data_tempering_options;

  if (smc_sequencer_method.contains("sequences")) {
    const RecipeValue &sequences = smc_sequencer_method["sequences"];
    for (size_t i = 0; i < sequences.size(); ++i) {
      BuiltinArguments arguments =
          bind_builtin(sequences[i], role, model_parameters);
      types.push_back(arguments.builtin());
      variables.push_back(arguments.variable("variable"));
      arma::colvec schedule = arguments.vector("schedule");
      schedules.push_back(std::vector<double>(schedule.begin(), schedule.end()));
      // (G) steps = n: the schedule filled in
      if (((arguments.builtin() == "annealing") || (arguments.builtin() == "tempering")) && arguments.given("steps"))
        schedules.back() = annealing_steps(schedules.back(), size_t(arguments.integer("steps")));
      if (arguments.builtin() == "data") {
        std::string order = arguments.string("order");
        if ((order != "random") && (order != "given"))
          ilike::stop("data(...): order is random or given.");
        data_tempering = true;
        data_tempering_options = {(order == "random") ? 1.0 : 0.0, arguments.logical("anneal") ? 1.0 : 0.0};
      }
      if (arguments.given("factors")) {
        any_factors = true;
        arma::colvec factors = arguments.vector("factors");
        factors_affected.insert(factors_affected.end(), factors.begin(), factors.end());
      }
    }
    if (!sequences.is_null() && sequences.size() > 0)
      inform_once("Bisections not set in adaptive target method, using 100.");
  }

  if (data_tempering)
    return RecipeValue::list({types, variables, schedules, number_of_bisections,
                              factors_affected, data_tempering_options});
  if (any_factors)
    return RecipeValue::list({types, variables, schedules, number_of_bisections,
                              factors_affected});
  return RecipeValue::list({types, variables, schedules, number_of_bisections});
}
