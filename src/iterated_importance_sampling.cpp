#include "iterated_importance_sampling.h"
#include "hooks.h"
#include "importance_sampler.h"
#include "smc_output.h"
#include "particles.h"
#include "recipe_value.h"
#include "mixture_proposal_kernel.h"
#include "gaussian_independent_proposal_kernel.h"
#include "utils.h"
#include "pareto_smoothing.h"
#include <memory>
#include <vector>

namespace ilike
{

namespace
{

// The variable a proposal draws (one, perhaps a vector), and whether it is
// a mixture that carries a label
struct ProposalShape
{
  std::string variable;
  const MixtureProposalKernel *mixture = NULL;
};

ProposalShape proposal_shape(const IndependentProposalKernel *proposal, const std::string &adapt)
{
  ProposalShape shape;
  shape.mixture = dynamic_cast<const MixtureProposalKernel*>(proposal);
  std::vector<std::string> variables;
  if (shape.mixture != NULL)
  {
    if (!shape.mixture->uses_gaussian_path())
      ilike::stop("adapt = " + adapt + ": the mixture's components are Gaussians (norm, mvnorm) of the same variable.");
    variables = shape.mixture->get_gaussian_variables();
  }
  else if (const GaussianIndependentProposalKernel *g = dynamic_cast<const GaussianIndependentProposalKernel*>(proposal))
  {
    arma::colvec mean;
    arma::mat covariance;
    if (!g->gaussian_moments(Particle(), variables, mean, covariance))
      ilike::stop("adapt = " + adapt + ": the proposal is a Gaussian without a transform.");
  }
  else
    ilike::stop("adapt = " + adapt + ": the proposal is a Gaussian (norm, mvnorm) or a mixture of them.");
  if (variables.size() != 1)
    ilike::stop("adapt = " + adapt + ": the proposal draws one variable (a vector if need be), not several.");
  shape.variable = variables[0];
  return shape;
}

// a point's Parameters, to evaluate a proposal at
Parameters point_parameters(const ProposalShape &shape, const arma::rowvec &x, double label)
{
  Parameters point;
  point[shape.variable] = arma::mat(x.t());
  if ((shape.mixture != NULL) && std::isfinite(label))
    point[shape.mixture->get_label_name()] = arma::mat(1, 1, arma::fill::value(label));
  return point;
}

}

RecipeValue run_iterated_importance_sampling(ImportanceSampler *alg,
                                             const RecipeValue &model,
                                             const std::string &results_name)
{
  const size_t T = size_t(model["is_iterations"].as_double());
  const std::string adapt = model.contains("is_adapt") ? model["is_adapt"].as_string() : std::string("none");
  if ((adapt != "means") && (adapt != "amis"))
    ilike::stop("adapt is means (APIS: each component's mean moved to its points' weighted mean) or amis (adaptive multiple importance sampling).");
  if (T < 2)
    ilike::stop("adapt = " + adapt + ": iterations is at least 2.");

  const IndependentProposalKernel *initial = alg->get_importance_proposal();
  if (initial == NULL)
    ilike::stop("adapt = " + adapt + ": the section needs an importance proposal (proposal = …).");
  ProposalShape shape = proposal_shape(initial, adapt);
  if (adapt == "means")
  {
    if (shape.mixture == NULL)
      ilike::stop("adapt = means: the proposal is a mixture (proposal = mixture(…)), whose components' means move.");
    if (!shape.mixture->density_of_x_alone())
      ilike::stop("adapt = means: the mixture's heuristic is balance (the default), without groups.");
  }
  if ((adapt == "amis") && (shape.mixture != NULL) && !shape.mixture->density_of_x_alone())
    ilike::stop("adapt = amis: the mixture's heuristic is balance (the default), without groups: every point is reweighted by the "
               "proposals' densities, which must be densities of the point alone.");

  // (P7, smoothing = pareto(use = adaptation)) the next proposal is fitted
  // from Pareto smoothed weights; the estimates and the weighted sample keep
  // the raw ones
  const bool smoothed_fit = alg->is_pareto_smoothing() && (alg->get_pareto_smoothing_when() == 3);
  // (C5150, amis with smoothing = pareto) the weights that count are those of
  // all the points by the mixture of the proposals: they are smoothed, once,
  // from their raw values, at each fit and for the estimate. The runs' own
  // weights are not: that would change each point's log target, which the
  // mixture's weights are made from
  const bool smoothed_combined = (adapt == "amis") && alg->is_pareto_smoothing();
  const bool smoothed_estimate = smoothed_combined && !smoothed_fit;
  const double smoothing_above = alg->get_pareto_smoothing_above();
  if (adapt == "amis")
    alg->set_pareto_smoothing(false);

  std::vector<double> iteration_estimates;
  // (amis) every point so far: its values, log target, and log density
  // under every proposal used (one column per run)
  arma::mat points;
  arma::colvec log_targets;
  arma::mat log_densities;
  std::vector<double> run_sizes;
  std::vector<std::unique_ptr<IndependentProposalKernel>> used; // (each run's proposal, as drawn: a mixture's shares)
  std::unique_ptr<SMCOutput> last_output;
  arma::mat final_means;
  // (amis) the log weight of every point so far by the mixture of the proposals used
  const auto combined_log_weights = [&](bool smooth) {
    const arma::colvec log_shares = arma::log(arma::colvec(run_sizes)/arma::accu(arma::colvec(run_sizes)));
    arma::colvec log_weights(points.n_rows);
    for (size_t i = 0; i < points.n_rows; ++i)
      log_weights[i] = log_targets[i] - log_sum_exp(arma::colvec(log_densities.row(i).t() + log_shares));
    if (smooth)
      pareto_smooth_log_weights_above(log_weights, smoothing_above);
    return log_weights;
  };

  for (size_t t = 0; t < T; ++t)
  {
    std::unique_ptr<SMCOutput> output(alg->run());
    Particles &generation = output->back();
    const double log_estimate = output->log_likelihood;
    iteration_estimates.push_back(log_estimate);
    // the run's proposal, with its generation's shares (prepared as it drew)
    used.emplace_back(alg->get_importance_proposal()->independent_proposal_kernel_duplicate());
    const IndependentProposalKernel *proposal = used.back().get();

    arma::mat x = generation.get_most_recent_matrix_particles({shape.variable});
    const size_t N = x.n_rows;
    arma::colvec labels(N);
    labels.fill(arma::datum::nan);
    const MixtureProposalKernel *mixture = dynamic_cast<const MixtureProposalKernel*>(proposal);
    if (mixture != NULL)
      labels = generation.get_most_recent_matrix_particles({mixture->get_label_name()}).col(0);
    // unnormalised log weights w_i = W_i N Zhat
    arma::colvec log_w = generation.normalised_log_weights + log_estimate + std::log(double(N));

    if (adapt == "amis")
    {
      // the new points' log target (w times the run's own proposal density)
      arma::colvec new_log_targets(N);
      for (size_t i = 0; i < N; ++i)
        new_log_targets[i] = log_w[i] + proposal->evaluate_independent_kernel(point_parameters(shape, x.row(i), labels[i]));
      // every proposal so far at the new points, and the new proposal at the old ones
      arma::mat new_rows(N, used.size());
      for (size_t i = 0; i < N; ++i)
        for (size_t s = 0; s < used.size(); ++s)
          new_rows(i, s) = used[s]->evaluate_independent_kernel(point_parameters(shape, x.row(i), arma::datum::nan));
      arma::colvec new_column(points.n_rows);
      for (size_t i = 0; i < points.n_rows; ++i)
        new_column[i] = proposal->evaluate_independent_kernel(point_parameters(shape, points.row(i), arma::datum::nan));
      if (points.n_rows > 0)
        log_densities.insert_cols(log_densities.n_cols, new_column);
      else
        log_densities.set_size(0, 1);
      log_densities.insert_rows(log_densities.n_rows, new_rows);
      points.insert_rows(points.n_rows, x);
      log_targets.insert_rows(log_targets.n_rows, new_log_targets);
      run_sizes.push_back(double(N));
    }

    if (t + 1 == T)
    {
      last_output = std::move(output);
      break;
    }

    // the next run's proposal
    if (adapt == "means")
    {
      std::unique_ptr<IndependentProposalKernel> next(proposal->independent_proposal_kernel_duplicate());
      MixtureProposalKernel *next_mixture = dynamic_cast<MixtureProposalKernel*>(next.get());
      arma::colvec W = arma::exp(generation.normalised_log_weights);
      if (smoothed_fit && (generation.adaptation_log_weights.n_elem == W.n_elem))
        W = arma::exp(generation.adaptation_log_weights - log_sum_exp(generation.adaptation_log_weights));
      const size_t J = next_mixture->number_of_components();
      final_means.set_size(J, x.n_cols);
      for (size_t j = 0; j < J; ++j)
      {
        arma::uvec own = arma::find(labels == double(j + 1));
        double total = own.n_elem > 0 ? arma::accu(W.elem(own)) : 0.0;
        if (total > 0.0)
        {
          arma::rowvec mean = (W.elem(own).t()*x.rows(own))/total;
          next_mixture->set_component_mean(j, mean.t());
          final_means.row(j) = mean;
        }
        else
          final_means.row(j).fill(arma::datum::nan); // (unchanged: no weight)
      }
      next_mixture->refresh_gaussian();
      alg->replace_importance_proposal(next.release());
    }
    else
    {
      // AMIS's weights of every point so far, and a Gaussian fitted to them
      const arma::colvec log_weights = combined_log_weights(smoothed_combined);
      arma::colvec W = arma::exp(log_weights - log_sum_exp(log_weights));
      arma::rowvec mean = W.t()*points;
      arma::mat centred = points.each_row() - mean;
      arma::mat covariance = centred.t()*(centred.each_col() % W);
      covariance = 0.5*(covariance + covariance.t());
      arma::mat check;
      if (!arma::chol(check, covariance))
        ilike::stop("adapt = amis: the fitted covariance at run " + std::to_string(t + 1) +
                   " is not positive definite (too few points with weight): use more points.");
      alg->replace_importance_proposal(new GaussianIndependentProposalKernel(shape.variable, arma::colvec(mean.t()), covariance));
    }
  }

  RecipeValue result = RecipeValue::list();
  if (adapt == "means")
  {
    result.push_back(log_sum_exp(arma::colvec(iteration_estimates)) - std::log(double(T)), "value");
    result.push_back(std::move(final_means), "component_means");
  }
  else
  {
    const arma::colvec log_weights = combined_log_weights(smoothed_estimate);
    double log_total = log_sum_exp(log_weights);
    result.push_back(log_total - std::log(double(points.n_rows)), "value");
    RecipeValue sample = RecipeValue::list();
    sample.push_back(std::move(points), "points");
    sample.push_back(arma::mat(log_weights - log_total), "log_weight"); // (a matrix of one column, as R has it)
    result.push_back(sample, "weighted_sample");
  }
  result.push_back(iteration_estimates, "iterations");
  if (!results_name.empty())
    last_output->write(results_name.c_str());
  return result;
}

}
