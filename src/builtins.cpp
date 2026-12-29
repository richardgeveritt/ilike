// The table of built-ins (dev/plan.md 3.14, I2): one entry per built-in,
// with its arguments and its constructors. Adding a built-in means adding an
// entry here (and writing the class it builds). The binding of arguments,
// keyword arguments, run-time constants and the messages are in
// builtin_registry.cpp.

#include <typeinfo>
#include "hooks.h"
#include "linear_algebra.h"
#include <cctype>
#include <cmath>

#include "builtin_registry.h"
#include "grid_kernels.h" // (path-sampling.md PS-12)

#include "gaussian_distribution_factor.h"
#include "loggaussian_distribution_factor.h"
#include "gamma_distribution_factor.h"
#include "gaussian_independent_proposal_kernel.h"
#include "loggaussian_independent_proposal_kernel.h"
#include "gamma_independent_proposal_kernel.h"
#include "gaussian_random_walk_proposal_kernel.h"
#include "uniform_random_walk_proposal_kernel.h"
#include "componentwise_random_walk_proposal_kernel.h"
#include "principal_components_proposal_kernel.h"
#include "langevin_proposal_kernel.h"
#include "proximal_langevin_proposal_kernel.h"
#include "discrete_gradient_proposal_kernel.h"
#include "hmc_proposal_kernel.h"
#include "hop_proposal_kernel.h"
#include "normal_block_proposal_kernel.h"
#include "conjugate_block_proposal_kernel.h"
#include "dual_averaging_adaptor.h"
#include "pretune_adaptor.h"
#include "low_rank_smc_adaptor.h"
#include "truncated_normal_distribution_factor.h"
#include "truncated_normal_independent_proposal_kernel.h"
#include "truncated_normal_random_walk_proposal_kernel.h"
#include "dimension_jump_proposal_kernel.h"
#include "pcn_proposal_kernel.h"
#include "pcn_langevin_proposal_kernel.h"
#include "slice_point_proposal_kernel.h"
#include "elliptical_point_proposal_kernel.h"
#include "discrete_bouncy_mcmc.h"
#include "pdmp_mcmc.h"
#include "thermostat_proposal_kernel.h"
#include "optimiser_proposal_kernel.h"
#include "spsa_adaptor.h"
#include "converged_mcmc_termination.h"
#include "stochastic_approximation.h"
#include "control_variate_adaptor.h"
#include "precondition_adaptor.h"
#include "score_fit_adaptor.h"
#include "adaptive_iterations_mcmc_termination.h"
#include "esjd_adaptor.h"
#include "barker_dynamics_proposal_kernel.h"
#include "mirror_proposal_kernel.h"
#include "direct_gradient_estimator.h"
#include "gaussian_mcmc_adaptor.h"
#include "proposal_parameter_adaptor.h"
#include "gaussian_smc_adaptor.h"
#include "iterations_mcmc_termination.h"
#include "ess_smc_criterion.h"
#include "cess_smc_criterion.h"
#include "khat_smc_criterion.h"
#include "unique_smc_criterion.h"
#include "positive_smc_criterion.h"
#include "stable_smc_termination.h"
#include "always_smc_termination.h"
#include "stochastic_ensemble_shifter.h"
#include "square_root_ensemble_shifter.h"
#include "adjustment_ensemble_shifter.h"

namespace ilike
{

typedef ArgumentType T;
typedef BuiltinRole R;

static const std::vector<BuiltinRole> distribution_roles = {R::Prior, R::ISProposal, R::IMHProposal};
static const std::vector<BuiltinRole> random_walk_roles = {R::MHProposal, R::UnadjustedProposal, R::MProposal,
                                                           R::TransitionModel, R::TransitionProposal};

static ArgumentSpec the_variable()
{
  return required("variable", T::Variable, "the variable");
}

// (O2, O3, dev/algorithms/optimisation.md) the internal arguments written by
// the lowering from gradient = spsa(c, decay, common, repeats, measurements),
// and the reading of them into a Langevin-family kernel
static void add_spsa_arguments(Builtin &b)
{
  b.arguments.push_back(optional("spsa_c", T::Real, "internal: written gradient = spsa(c = …), the gradient's SPSA estimate (Spall 1992)").above(0.0));
  b.arguments.push_back(optional("spsa_decay", T::Real, "internal: spsa(decay = gamma), c_k = c/(k+1)^gamma").at_least(0.0));
  b.arguments.push_back(optional("spsa_repeats", T::Integer, "internal: spsa(repeats = q), q estimates averaged").at_least(1.0));
  b.arguments.push_back(optional("spsa_common", T::Logical, "internal: spsa(common = …), common random numbers at the two points"));
  b.arguments.push_back(optional("spsa_measurements", T::Integer, "internal: spsa(measurements = 1 or 2)").at_least(1.0));
  // (Z1) written gradient = zeroth_order(mu, directions, difference, …)
  b.arguments.push_back(optional("spsa_directions", T::String, "internal: zeroth_order(directions = rademacher, gaussian, sphere or coordinates)"));
  b.arguments.push_back(optional("spsa_difference", T::String, "internal: zeroth_order(difference = central, forward or one_point)"));
  // (Z2) written spsa(…, factors = …) and zeroth_order(…, factors = …)
  b.arguments.push_back(optional("spsa_factors", T::String, "internal: factors = estimated (the default: the exact gradient of the factors "
                                                            "that have one, the estimate only of the others) or all"));
  // (Z3) written when the proposal is under an accept step
  b.arguments.push_back(optional("spsa_adjusted", T::Logical, "internal: the gradient's directions fixed for each iteration (an accept step)"));
}

static SimultaneousPerturbation read_perturbation(const BuiltinArguments &a, const std::string &prefix, const std::string &kernel)
{
  SimultaneousPerturbation perturbation;
  if (!a.given(prefix + "_c"))
    return perturbation;
  perturbation.c = a.real(prefix + "_c");
  if (a.given(prefix + "_decay"))
    perturbation.decay = a.real(prefix + "_decay");
  if (a.given(prefix + "_repeats"))
    perturbation.repeats = size_t(a.integer(prefix + "_repeats"));
  if (a.given(prefix + "_common"))
    perturbation.common = a.logical(prefix + "_common");
  if (a.given(prefix + "_measurements"))
  {
    perturbation.measurements = size_t(a.integer(prefix + "_measurements"));
    if (perturbation.measurements > 2)
      ilike::stop(kernel + ": spsa(measurements = …) is 1 or 2.");
  }
  if (a.given(prefix + "_directions"))
  {
    const std::string directions = a.string(prefix + "_directions");
    if (directions == "rademacher")
      perturbation.directions = SimultaneousPerturbation::Directions::rademacher;
    else if (directions == "gaussian")
      perturbation.directions = SimultaneousPerturbation::Directions::gaussian;
    else if (directions == "sphere")
      perturbation.directions = SimultaneousPerturbation::Directions::sphere;
    else if (directions == "coordinates")
      perturbation.directions = SimultaneousPerturbation::Directions::coordinates;
    else
      ilike::stop(kernel + ": zeroth_order(directions = ...) is rademacher, gaussian, sphere or coordinates.");
  }
  if (a.given(prefix + "_difference"))
  {
    const std::string difference = a.string(prefix + "_difference");
    if (difference == "central")
      perturbation.measurements = 2;
    else if (difference == "forward")
    {
      perturbation.measurements = 2;
      perturbation.forward = true;
    }
    else if (difference == "one_point")
      perturbation.measurements = 1;
    else
      ilike::stop(kernel + ": zeroth_order(difference = ...) is central, forward or one_point.");
  }
  return perturbation;
}

static SimultaneousPerturbation read_gradient_perturbation(const BuiltinArguments &a, const std::string &name)
{
  SimultaneousPerturbation perturbation = read_perturbation(a, "spsa", name);
  perturbation.adjusted = perturbation.active() && a.given("spsa_adjusted") && a.logical("spsa_adjusted");
  // (Z2) factors = estimated by default (owner, 2026-12-13, Z-Q3)
  const std::string factors = a.given("spsa_factors") ? a.string("spsa_factors") : std::string("estimated");
  if ((factors != "estimated") && (factors != "all"))
    ilike::stop(name + ": the gradient's factors = ... is estimated or all.");
  perturbation.estimated_only = perturbation.active() && (factors == "estimated");
  if (perturbation.active() && a.given("subsample"))
    ilike::stop(name + ": gradient = spsa(…) and subsample = m are two estimates of the gradient: give one.");
  return perturbation;
}

static void read_spsa(LangevinProposalKernel* kernel, const BuiltinArguments &a, const std::string &name)
{
  kernel->set_spsa(read_gradient_perturbation(a, name));
}

// (SA (d), C550) gain = venter(c, floor, decay), written by the lowering as
// these internal arguments of the acceptance-rate adaptors
static void add_venter_arguments(Builtin &b)
{
  b.arguments.push_back(optional("venter_c", T::Real, "internal: written gain = venter(c = …), the perturbation of the log scale (default 0.2)").above(0.0));
  b.arguments.push_back(optional("venter_floor", T::Real, "internal: venter(floor = …), the least slope used (default 0.05)").above(0.0));
  b.arguments.push_back(optional("venter_decay", T::Real, "internal: venter(decay = …), c_k = c/(k+1)^decay (default 0.101)").at_least(0.0));
}

static VenterGain read_venter(const BuiltinArguments &a)
{
  VenterGain venter;
  if (!a.has("venter_c") || !a.given("venter_c"))
    return venter;
  venter.on = true;
  venter.c = a.real("venter_c");
  if (a.given("venter_floor"))
    venter.floor = a.real("venter_floor");
  if (a.given("venter_decay"))
    venter.c_decay = a.real("venter_decay");
  return venter;
}

// blocking (Spall 2000, guideline 5), for sgd, adam and newton
static void add_blocking_arguments(Builtin &b)
{
  b.arguments.push_back(optional("block_step", T::Real, "a step longer than this (on the step's scale) is not taken (Spall 2000, guideline 5a)").above(0.0));
  b.arguments.push_back(optional("block_objective", T::Real, "a step that lowers the objective by more than this is not taken "
                                                             "(two more evaluations; guideline 5b)").at_least(0.0));
  b.arguments.push_back(optional("block_repeats", T::Integer, RecipeValue(1.0), "pairs of evaluations averaged for block_objective").at_least(1.0));
}

// --- MCMC adaptors (dev/plan.md 3.2; Andrieu & Thoms 2008) --------------------

// The default target acceptance rate for a proposal (0: by the variable's
// dimension, for the mirror proposal: mirror_default_target_acceptance).
// (mcmc-kernels.md BA-1) Under Barker's acceptance rule the random walks'
// default is 0.158, the optimum of Agrawal, Vats, Latuszynski & Roberts
// (2021) in high dimensions; the other defaults (derived for Metropolis, with
// no Barker counterpart known) are kept.
static double default_target(const std::string &proposal_type, bool barker)
{
  std::string p = proposal_type;
  for (char &c : p)
    c = std::tolower((unsigned char)c);
  if (p == "componentwise_rw" || p == "pc_rw")
    return 0.44;
  if ((p == "mirror") || (p == "hop"))
    return 0.0; // (set by the adaptor from the kernel: the mirror's dimension, hop's kappa, C500)
  if (p == "langevin")
    return 0.574;
  if (p == "barker")
    return 0.4;
  if ((p == "hmc") || (p == "nuts") || (p == "hug"))
    return 0.8; // (owner's decision, dev/plan.md 3.18; hug: inside Ludkin & Sherlock's 60-85%, C498)
  return barker ? 0.158 : 0.234;
}

static bool is_one_of(const std::string &type, const std::vector<std::string> &names)
{
  for (const std::string &name : names)
  {
    std::string a = type, b = name;
    if (a.size() != b.size())
      continue;
    bool same = true;
    for (size_t i = 0; i < a.size(); ++i)
      if (std::tolower((unsigned char)a[i]) != std::tolower((unsigned char)b[i]))
        same = false;
    if (same)
      return true;
  }
  return false;
}

// which proposals an adaptor applies to, for the check and its message
struct AdaptorFit
{
  std::vector<std::string> proposals;
  bool user_written;
  std::string fits;
};

static void check_fit(const BuiltinArguments &arguments, const MCMCAdaptorContext &context,
                      const AdaptorFit &fit)
{
  const std::string &proposal_type = context.proposal_type;
  bool user_written = proposal_type.empty();
  bool ok = user_written ? fit.user_written : is_one_of(proposal_type, fit.proposals);
  if (ok)
    return;
  std::string label = context.block + ",ilike::" + arguments.builtin();
  if (is_one_of(proposal_type, {"componentwise_rw"}))
    ilike::stop(label + ": the proposal ilike::componentwise_rw is adapted by ilike::componentwise_am.");
  if (is_one_of(proposal_type, {"pc_rw"}))
    ilike::stop(label + ": the proposal ilike::pc_rw is adapted by ilike::pc_am or ilike::online_pc_am.");
  ilike::stop(label + ": applies to " + fit.fits + ".");
}

// target (if the method has one), kappa, C; the gain C (n+1)^(-kappa)
static void adaptor_settings(const BuiltinArguments &arguments, const MCMCAdaptorContext &context,
                             double &target, double &kappa, double &constant)
{
  target = default_target(context.proposal_type, context.barker);
  if (arguments.given("target"))
    target = arguments.real("target");
  kappa = arguments.real("kappa");
  constant = arguments.real("C");
  if (constant * std::pow(2.0, -kappa) >= 1.0)
    ilike::stop(context.block + ": the gain C (n+1)^(-kappa) must be below 1 from the "
               "first update (C 2^(-kappa) < 1).");
  // (C550) Venter's gain is the optimal one in the form 1/k: kappa 1 unless given
  if (arguments.given("venter_c") && !arguments.given("kappa"))
    kappa = 1.0;
}

// A call bound to its entry, for write_algorithm(): the arguments with their
// defaults, and for an adaptor the target, kappa and C it will use (from
// adaptor_settings, so that the text cannot differ from what runs; a target
// of 0 is one the kernel sets).
RecipeValue bound_builtin(const RecipeValue &node, const std::string &role_name, const RecipeValue &constants,
                          const std::string &proposal_type, bool barker)
{
  for (int r = 0; r <= int(BuiltinRole::ODESolver); ++r)
  {
    const BuiltinRole role = BuiltinRole(r);
    if (role_block(role) != role_name)
      continue;
    const BuiltinArguments bound = bind_builtin(node, role, constants);
    const Builtin &entry = find_builtin(bound.builtin(), role);
    RecipeValue arguments = RecipeValue::list();
    std::vector<std::string> given;
    for (const ArgumentSpec &spec : entry.arguments)
    {
      if (bound.has(spec.name))
        arguments.push_back(bound.value(spec.name), spec.name);
      if (bound.given(spec.name))
        given.push_back(spec.name);
    }
    RecipeValue output = RecipeValue::list();
    output.push_back(RecipeValue(entry.name), "builtin");
    output.push_back(arguments, "arguments");
    output.push_back(RecipeValue(given), "given");
    if ((role == BuiltinRole::MCMCAdaptor) && bound.has("kappa") && bound.has("C"))
    {
      MCMCAdaptorContext context;
      context.block = role_name;
      context.proposal_type = proposal_type;
      context.barker = barker;
      double target, kappa, constant;
      adaptor_settings(bound, context, target, kappa, constant);
      RecipeValue settings = RecipeValue::list();
      settings.push_back(RecipeValue(target), "target");
      settings.push_back(RecipeValue(kappa), "kappa");
      settings.push_back(RecipeValue(constant), "C");
      output.push_back(settings, "settings");
    }
    return output;
  }
  ilike::stop("bound_builtin: no role called " + role_name + ".");
}

static std::function<MCMCAdaptor*(const BuiltinArguments&, const MCMCAdaptorContext&)>
gaussian_adaptor(GaussianAdaptationMethod method, AdaptorFit fit)
{
  return [method, fit](const BuiltinArguments &arguments, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
    check_fit(arguments, context, fit);
    double target, kappa, constant;
    adaptor_settings(arguments, context, target, kappa, constant);
    VenterGain venter = read_venter(arguments);
    size_t refresh = arguments.has("refresh") ? size_t(arguments.integer("refresh")) : 0;
    std::vector<std::string> variables(1, arguments.variable("variable"));
    GaussianMCMCAdaptor* adaptor = new GaussianMCMCAdaptor(variables, method, target, kappa, constant, refresh,
                                                           arguments.logical("averaged"));
    if (venter.on)
      adaptor->set_venter(venter);
    // (C2420) am and rb_am learn the covariance only; hmc, nuts and hug keep
    // the step given, and the user is told so
    if ((method == GaussianAdaptationMethod::AM) || (method == GaussianAdaptationMethod::RB_AM))
    {
      const bool stepped = is_one_of(context.proposal_type, {"hmc", "nuts", "hug"});
      const bool random_walk_step = arguments.logical("random_walk_step");
      if (random_walk_step && !stepped)
      {
        delete adaptor;
        ilike::stop(context.block + ",ilike::" + arguments.builtin() + ": random_walk_step is for the proposals hmc, nuts and hug.");
      }
      adaptor->set_random_walk_step(random_walk_step);
      if (stepped && !random_walk_step)
        ilike::warning("adapt = " + arguments.builtin() + "() on " + context.proposal_type + "(" + stacked_display_name(arguments.variable("variable")) +
                      ", ...) learns the covariance only: the step given is used for the whole run. A step that suits the starting "
                      "covariance may be too small or too large for the learned one. To adapt the step too, use scaled_am(), or "
                      "dual_averaging(until = iterations(n), mass = dense).");
    }
    return adaptor;
  };
}

static ArgumentSpec adaptor_target()
{
  return optional("target", T::Real,
                  "the target acceptance rate (default: 0.234 for random walks and named parameters (0.158 with accept = barker), "
                  "0.44 for componentwise and principal-components moves, by dimension for the mirror "
                  "proposal, 0.574 for Langevin, 0.4 for Barker, 0.8 for hmc, nuts and hug, "
                  "0.4 * 2 Phi(-kappa/2) for hop)").between(0.0, 1.0);
}
static ArgumentSpec adaptor_kappa()
{
  return optional("kappa", T::Real, RecipeValue(0.6), "the exponent of the gain C (n+1)^(-kappa)");
}
static ArgumentSpec adaptor_constant()
{
  return optional("C", T::Real, RecipeValue(1.0), "the constant of the gain C (n+1)^(-kappa)");
}
static ArgumentSpec adaptor_refresh()
{
  return optional("refresh", T::Integer, RecipeValue(0.0),
                  "update the proposal every refresh iterations (0: the default, every d iterations; "
                  "every iteration for online_pc_am)").at_least(0.0);
}
static ArgumentSpec adaptor_random_walk_step()
{
  return optional("random_walk_step", T::Logical, RecipeValue(false),
                  "for hmc, nuts and hug: true sets the step to 2.38/sqrt(d) at the first update, in place of the one given "
                  "(what am and rb_am did before version 0.0.248.2; a rule for random walks)");
}
static ArgumentSpec adaptor_averaged()
{
  return flag("averaged", "use the averages of the iterates (Polyak & Juditsky 1992)");
}

// (C500) hop: am and rb_am adapt its Sigma, scaled_am Sigma and lambda
static const AdaptorFit am_fit = {{"norm_rw", "mvnorm_rw", "mirror", "hmc", "nuts", "hug", "hop"}, false,
                                  "the proposals ilike::norm_rw, ilike::mvnorm_rw, ilike::mirror, ilike::hmc, ilike::nuts, ilike::hug and ilike::hop"};
// (C522) am also learns the velocity covariance of zig_zag and bps (their
// speeds); not scaled_am or rb_am, which read an acceptance rate the
// PDMP moves do not have
static const AdaptorFit am_only_fit = {{"norm_rw", "mvnorm_rw", "mirror", "hmc", "nuts", "hug", "hop", "zig_zag", "bps", "boomerang", "local_bps"}, false,
                                       "the proposals ilike::norm_rw, ilike::mvnorm_rw, ilike::mirror, ilike::hmc, ilike::nuts, ilike::hug and ilike::hop, "
                                       "and the moves ilike::zig_zag and ilike::bps"};
static const AdaptorFit scale_fit = {{"norm_rw", "mvnorm_rw", "mirror", "langevin", "barker", "hmc", "nuts", "hug", "hop"}, false,
                                     "the proposals ilike::norm_rw, ilike::mvnorm_rw, ilike::mirror, "
                                     "ilike::langevin, ilike::barker, ilike::hmc, ilike::nuts, ilike::hug and ilike::hop"};
static const AdaptorFit componentwise_fit = {{"componentwise_rw"}, false, "the proposal ilike::componentwise_rw"};
static const AdaptorFit pc_fit = {{"pc_rw"}, false, "the proposal ilike::pc_rw"};

// --- the table ---------------------------------------------------------------

static std::vector<Builtin> make_registry()
{
  std::vector<Builtin> table;

  // distributions: priors, and independent proposals
  {
    Builtin b;
    b.name = "norm";
    b.description = "normal distribution";
    b.arguments = {the_variable(), required("mean", T::Real, "the mean"),
                   required("sd", T::Real, "the standard deviation")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new GaussianDistributionFactor(a.variable("variable"), a.real("mean"), a.real("sd")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new GaussianIndependentProposalKernel(a.variable("variable"), a.real("mean"), a.real("sd")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "mvnorm";
    b.description = "multivariate normal distribution";
    b.arguments = {the_variable(), required("mean", T::Vector, "the mean"),
                   required("cov", T::Matrix, "the covariance matrix")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new GaussianDistributionFactor(a.variable("variable"), a.vector("mean"), a.matrix("cov")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new GaussianIndependentProposalKernel(a.variable("variable"), a.vector("mean"), a.matrix("cov")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "lnorm";
    b.description = "log-normal distribution";
    b.arguments = {the_variable(), required("meanlog", T::Real, "the mean of the logarithm"),
                   required("sdlog", T::Real, "the standard deviation of the logarithm")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new LogGaussianDistributionFactor(a.variable("variable"), a.real("meanlog"), a.real("sdlog")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new LogGaussianIndependentProposalKernel(a.variable("variable"), a.real("meanlog"), a.real("sdlog")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "mvlnorm";
    b.description = "multivariate log-normal distribution";
    b.arguments = {the_variable(), required("meanlog", T::Vector, "the mean of the logarithm"),
                   required("covlog", T::Matrix, "the covariance matrix of the logarithm")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new LogGaussianDistributionFactor(a.variable("variable"), a.vector("meanlog"), a.matrix("covlog")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new LogGaussianIndependentProposalKernel(a.variable("variable"), a.vector("meanlog"), a.matrix("covlog")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "gamma";
    b.description = "gamma distribution";
    b.arguments = {the_variable(), required("shape", T::Real, "the shape"),
                   required("rate", T::Real, "the rate")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new GammaDistributionFactor(a.variable("variable"), a.real("shape"), a.real("rate")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new GammaIndependentProposalKernel(a.variable("variable"), a.real("shape"), a.real("rate")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "tnorm";
    b.description = "truncated normal distribution";
    b.arguments = {the_variable(), required("mean", T::Real, "the mean of the normal"),
                   required("sd", T::Real, "the standard deviation of the normal").above(0.0),
                   optional("lower", T::Real, RecipeValue(-arma::datum::inf), "the lower limit (default -Inf)"),
                   optional("upper", T::Real, RecipeValue(arma::datum::inf), "the upper limit (default Inf)")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new TruncatedNormalDistributionFactor(a.variable("variable"), a.real("mean"), a.real("sd"),
                                                   a.real("lower"), a.real("upper")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new TruncatedNormalIndependentProposalKernel(a.variable("variable"), a.real("mean"), a.real("sd"),
                                                          a.real("lower"), a.real("upper")); };
    table.push_back(b);
  }

  // random walks
  {
    Builtin b;
    b.name = "tnorm_rw";
    b.description = "truncated normal random walk: each element to a normal(x, sd) draw truncated to [lower, upper]";
    b.arguments = {the_variable(), required("sd", T::Real, "the standard deviation of the step").above(0.0),
                   optional("lower", T::Real, RecipeValue(-arma::datum::inf), "the lower limit (default -Inf)"),
                   optional("upper", T::Real, RecipeValue(arma::datum::inf), "the upper limit (default Inf)")};
    // (not symmetric: the truncated mass depends on the current point)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new TruncatedNormalRandomWalkProposalKernel(a.variable("variable"), a.real("sd"), a.real("lower"), a.real("upper")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "dimension_jump";
    b.description = "a model indicator to k + 1 or k - 1 (forced at the bounds): the proposal of a reversible-jump move (birth_death)";
    b.arguments = {the_variable(), required("minimum", T::Real, "the smallest value of the indicator"),
                   required("maximum", T::Real, "the largest value of the indicator")};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new DimensionJumpProposalKernel(a.variable("variable"), a.real("minimum"), a.real("maximum")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "pcn";
    b.description = "preconditioned Crank-Nicolson: u* = mean + rho (u - mean) + sqrt(1 - rho^2) N(0, cov); "
                    "leaves N(mean, cov) invariant";
    b.arguments = {the_variable(), required("mean", T::Vector, "the mean of u's Gaussian distribution"),
                   required("cov", T::Matrix, "the covariance of u's Gaussian distribution"),
                   required("rho", T::Real, "the autocorrelation, in [0, 1)").at_least(0.0)};
    // (not symmetric: q(u* | u) is N(mean + rho (u - mean), (1 - rho^2) cov))
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new PCNProposalKernel(a.variable("variable"), a.vector("mean"), a.matrix("cov"), a.real("rho")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "pcn_mala";
    b.description = "preconditioned Crank-Nicolson Langevin (pCN-MALA, Cotter et al. 2013): pCN for u with distribution "
                    "N(mean, cov), with a step along the gradient of the other factors; delta > 0 the step size";
    b.arguments = {the_variable(), required("mean", T::Vector, "the mean of u's Gaussian distribution"),
                   required("cov", T::Matrix, "the covariance of u's Gaussian distribution"),
                   required("delta", T::Real, "the step size (delta > 0; small: close to u)").above(0.0)};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new PCNLangevinProposalKernel(a.variable("variable"), a.vector("mean"), a.matrix("cov"), a.real("delta"),
                                           new DirectGradientEstimator()); };
    table.push_back(b);
  }
  {
    // (C499; Ludkin & Sherlock, Hug and Hop, arXiv:1907.13570) a Gaussian
    // proposal centred at x, scale lambda along the gradient and
    // sqrt(lambda kappa) across it, divided by max(1, |gradient|)
    Builtin b;
    b.name = "hop";
    b.description = "Hop proposal: a jump between contours of the target, scale lambda along the gradient and "
                    "sqrt(lambda kappa) across it, both divided by max(1, |gradient|), preconditioned by cov";
    b.arguments = {the_variable(), required("lambda", T::Real, "the scale along the gradient (the first value, when an adaptor tunes it)").above(0.0),
                   required("kappa", T::Real, "mu^2 = lambda kappa, mu the scale across the gradient (the paper: 0.25 to 1)").above(0.0),
                   optional("cov", T::Matrix, "the preconditioning covariance Sigma (default: the identity)"),
                   // (C504) HopHess
                   optional("metric", T::String, RecipeValue(std::string("global")), "global (cov) or hessian (Sigma(x) from the Hessian at each point)"),
                   optional("epsilon", T::Real, RecipeValue(1e-3), "with metric = hessian: the smallest curvature kept").above(0.0)};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      arma::mat cov = a.given("cov") ? a.matrix("cov") : arma::mat(1, 1, arma::fill::ones);
      std::string metric = a.string("metric");
      if ((metric != "global") && (metric != "hessian"))
        ilike::stop("ilike::hop: metric is global or hessian.");
      if ((metric == "hessian") && a.given("cov"))
        ilike::stop("ilike::hop: with metric = hessian the covariance is Sigma(x), from the Hessian: give no cov.");
      HopProposalKernel *kernel = new HopProposalKernel(a.variable("variable"), cov, a.real("lambda"), a.real("kappa"),
                                                        new DirectGradientEstimator());
      if (metric == "hessian")
        kernel->set_hessian_metric(a.real("epsilon"));
      return kernel; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "slice";
    b.description = "slice sampling, each element in turn (a move: move m = slice(...); Neal 2003): the interval "
                    "is [lower, upper] when no width is given, otherwise stepped out by width";
    b.arguments = {the_variable(),
                   optional("width", T::Real, RecipeValue(0.0), "the step of the stepping out (0: the whole of [lower, upper])").at_least(0.0),
                   optional("lower", T::Real, RecipeValue(-arma::datum::inf), "the lower limit (default -Inf)"),
                   optional("upper", T::Real, RecipeValue(arma::datum::inf), "the upper limit (default Inf)"),
                   optional("max_steps", T::Integer, RecipeValue(50.0), "the most steps of the stepping out").at_least(1.0)};
    // (the settings of a SliceMCMC made by the recipe, as nuts's)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new SlicePointProposalKernel(a.variable("variable"), a.real("width"), a.real("lower"), a.real("upper"),
                                          size_t(a.integer("max_steps"))); };
    table.push_back(b);
  }
  {
    // (C507, dev/algorithms/mcmc-kernels.md P1; Murray, Adams & MacKay 2010)
    Builtin b;
    b.name = "elliptical";
    b.description = "elliptical slice sampling (a move: move m = elliptical(...)): a slice of pi(f)/N(f; mean, cov) on an ellipse "
                    "through f, drawn from N(mean, cov); no tuning, no rejection; mean and cov default to f's Gaussian prior";
    b.arguments = {the_variable(),
                   optional("mean", T::Vector, "the mean of the reference Gaussian (default: f's prior's)"),
                   optional("cov", T::Matrix, "the covariance of the reference Gaussian (default: f's prior's)")};
    // (the settings of a SliceMCMC made by the recipe, as slice's; the lowering
    // fills mean and cov from f's prior when they are not given)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      if (!a.given("mean") || !a.given("cov"))
        ilike::stop("ilike::elliptical: give mean and cov, or give f a Gaussian prior known when compiling.");
      return new EllipticalPointProposalKernel(a.variable("variable"), a.vector("mean"), a.matrix("cov")); };
    table.push_back(b);
  }
  {
    // (C520, dev/algorithms/pdmp.md W1-7; Sherlock & Thiery 2017) the
    // discrete-time bouncy particle sampler: a move of its own, whose
    // momentum is kept between iterations
    Builtin b;
    b.name = "bouncy";
    b.description = "discrete-time bouncy particle sampler (a move: move m = bouncy(...)): x + step C p, or else a bounce off the "
                    "gradient there, with the momentum p ~ N(0, mass^-1) kept between iterations (flipped on rejection, partly refreshed)";
    b.arguments = {the_variable(), required("step", T::Real, "the step size epsilon").above(0.0),
                   optional("mass", T::Matrix, "the inverse mass matrix C (a covariance; default: the identity)"),
                   optional("persistence", T::Real, RecipeValue(0.9), "rho: each iteration p <- rho p + sqrt(1 - rho^2) xi, xi ~ N(0, mass^-1)").at_least(0.0),
                   // (C526)
                   optional("bounce", T::String, RecipeValue(std::string("outer")),
                            "after a rejection: outer (the default; Sherlock & Thiery: p reflected at the rejected point, moving on along the contour), "
                            "inner (Vanetti et al.: p reflected at the current point, no move) or normal (p's component along the gradient, "
                            "the default before 0.0.3.64)")};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      double rho = a.real("persistence");
      if (!(rho < 1.0))
        ilike::stop("ilike::bouncy: persistence is in [0, 1) (with 1 the momentum is never refreshed and the sampler need not be ergodic).");
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      DiscreteBouncyProposalKernel *kernel = new DiscreteBouncyProposalKernel(a.variable("variable"), mass, a.real("step"), rho);
      const std::string bounce = a.string("bounce");
      // (each value set here, not left to the kernel's default)
      if (bounce == "outer")
        kernel->bounce = DiscreteBouncyProposalKernel::Bounce::outer;
      else if (bounce == "inner")
        kernel->bounce = DiscreteBouncyProposalKernel::Bounce::inner;
      else if (bounce == "normal")
        kernel->bounce = DiscreteBouncyProposalKernel::Bounce::normal;
      else
        ilike::stop("ilike::bouncy: bounce is outer, inner or normal.");
      return kernel; };
    table.push_back(b);
  }
  {
    // (C521, dev/algorithms/pdmp.md W1) piecewise-deterministic moves: the
    // zig-zag process and the bouncy particle sampler, run for a time on the
    // variable, the velocity kept between iterations; moves of their own
    // (C541, pdmp.md W1-11 (b)) and the Boomerang sampler
    for (const std::string &process : {std::string("zig_zag"), std::string("bps"), std::string("boomerang")})
    {
      Builtin b;
      b.name = process;
      b.description = (process == "zig_zag")
        ? "zig-zag process (a move: move m = zig_zag(...)): x moves at velocity v in {-1, 1}^d, coordinate i's velocity flipping at "
          "rate (v_i dU/dx_i)^+, U = -log pi; run for time Delta, v kept between iterations"
        : (process == "bps")
        ? "bouncy particle sampler (a move: move m = bps(...)): x moves at velocity v ~ N(0, I), reflected in the gradient's "
          "hyperplane at rate (v'grad U)^+ and refreshed at rate refresh; run for time Delta, v kept between iterations"
        : "Boomerang sampler (a move: move m = boomerang(...); Bierkens, Grazzi, Kamatani & Roberts 2020): (x, v) rotates about a "
          "reference N(mean, mass), v ~ N(0, mass), reflected at rate (v'grad U_E)^+ with U_E = U - (x - mean)'mass^-1(x - mean)/2, "
          "refreshed at rate refresh; run for time Delta, v kept between iterations";
      b.arguments = {the_variable(),
                     optional("time", T::Real, RecipeValue(1.0), "Delta, the time the process runs in each iteration (time = exponential(eta): Delta ~ Exp(eta), "
                                                               "which with a move of the other variables is the Gibbs zig-zag sampler)").above(0.0),
                     optional("random_time", T::Real, "eta, when time = exponential(eta) (written that way)").above(0.0),
                     optional("t_max", T::Real, RecipeValue(1.0), "the horizon on which each bound on the event rate holds "
                                                                 "(t_max = tune(until = iterations(n), start = t0): chosen in the first n iterations from t0 2^k, k = -3, …, 3)").above(0.0),
                     optional("tune_iterations", T::Integer, "n, when t_max = tune(until = iterations(n)) (written that way)").at_least(14.0),
                     optional("bound", T::String, RecipeValue(std::string("automatic")),
                              "automatic (the rate's maximum on [0, t_max] found numerically: Brent's method with the end points) or "
                              "monotone (the larger end point: exact where the rate is monotone or convex along each segment, "
                              "as for bps on a log-concave target)"),
                     optional("safety", T::Real, RecipeValue(1.0), "r >= 1: the bound used is r times the one found").at_least(1.0),
                     // (C528)
                     optional("skeleton", T::Logical, RecipeValue(false), "write the path's corners (each run's start, events and end; load_mcmc_skeleton())"),
                     // (C535)
                     optional("subsample", T::Integer, "m: each rate from a fresh minibatch estimate of m of each likelihood's terms (exact while the bound "
                                                       "holds for every minibatch; adapt = control_variate(…) centres it)").at_least(1.0),
                     optional("bound_draws", T::Integer, RecipeValue(10.0), "with subsample and bound = automatic: the fresh estimates at each end "
                                                                            "of a segment whose largest rate makes the bound (not guaranteed)").at_least(1.0),
                     // (C522)
                     optional("mass", T::Matrix, (process == "zig_zag")
                              ? "the velocity's covariance C: the speeds are sqrt(diag C) (default: the identity; adapt = am() learns it)"
                              : "the velocity's covariance C: v ~ N(0, C), reflections in C's metric (default: the identity; adapt = am() learns it)")};
      if (process != "zig_zag")
        b.arguments.push_back(optional("refresh", T::Real, RecipeValue(1.0), "the rate of full refreshments of v").at_least(0.0));
      if (process == "boomerang")
        b.arguments.push_back(optional("mean", T::Vector, "the reference's mean x* (or learnt with adapt = am(), which learns mass too)"));
      // (C541, W1-11 (a); the Boomerang's too, C545) set by the lowering from x's prior's support
      b.arguments.push_back(optional("lower", T::Real, "internal: the lower end of x's support, where the path is reflected"));
      b.arguments.push_back(optional("upper", T::Real, "internal: the upper end of x's support, where the path is reflected"));
      if (process == "zig_zag") // (C525; Bertazzi & Bierkens 2022, section 2.2)
        b.arguments.push_back(optional("rotation", T::String, RecipeValue(std::string("none")),
                                       "none (speeds sqrt(diag C)), cholesky or symmetric: v = M theta, theta in {-1, 1}^d, with M C's Cholesky factor "
                                       "or its symmetric square root; theta_i flips at rate (theta_i (M' grad U)_i)^+"));
      b.roles = {R::MHProposal};
      b.proposal = [process](const BuiltinArguments &a) -> ProposalKernel* {
        const std::string bound = a.string("bound");
        if ((bound != "automatic") && (bound != "monotone"))
          ilike::stop("ilike::" + process + ": bound is automatic or monotone.");
        const bool random_time = a.given("random_time");
        arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
        PDMPProposalKernel *kernel = new PDMPProposalKernel(a.variable("variable"), mass,
                                      (process == "zig_zag") ? PDMPProposalKernel::Process::zig_zag
                                      : ((process == "bps") ? PDMPProposalKernel::Process::bps : PDMPProposalKernel::Process::boomerang),
                                      random_time ? a.real("random_time") : a.real("time"), random_time, a.real("t_max"),
                                      (bound == "automatic") ? PDMPProposalKernel::Bound::automatic : PDMPProposalKernel::Bound::monotone,
                                      a.real("safety"), (process != "zig_zag") ? a.real("refresh") : 0.0);
        if (process == "boomerang")
        {
          if (a.logical("skeleton"))
            ilike::stop("ilike::boomerang: skeleton = true is not available (the path between events is not a straight line).");
          if (a.given("mean"))
            kernel->set_reference_mean(a.vector("mean"));
        }
        kernel->set_support(a.given("lower") ? a.real("lower") : -arma::datum::inf, a.given("upper") ? a.real("upper") : arma::datum::inf);
        if (a.given("tune_iterations"))
          kernel->tune_iterations = size_t(a.integer("tune_iterations"));
        kernel->skeleton = a.logical("skeleton");
        if (a.given("subsample"))
        {
          if (bound == "monotone")
            ilike::stop("ilike::" + process + ": bound = monotone holds for the full data's rate, not for minibatch estimates: with subsample, "
                       "give bound = automatic or bound = user(…).");
          kernel->subsampled.subsample = size_t(a.integer("subsample"));
        }
        kernel->bound_draws = size_t(a.integer("bound_draws"));
        if (process == "zig_zag")
        {
          const std::string rotation = a.string("rotation");
          if (rotation == "cholesky")
            kernel->rotation = PDMPProposalKernel::Rotation::cholesky;
          else if (rotation == "symmetric")
            kernel->rotation = PDMPProposalKernel::Rotation::symmetric;
          else if (rotation != "none")
            ilike::stop("ilike::zig_zag: rotation is none, cholesky or symmetric.");
        }
        return kernel; };
      table.push_back(b);
    }
  }
  {
    // (C541, pdmp.md W1-11 (c)) local BPS on the factor graph of the model's terms
    Builtin b;
    b.name = "local_bps";
    b.description = "local bouncy particle sampler (a move: move m = local_bps(...); Bouchard-Côté, Vollmer & Doucet 2018, section 3): "
                    "each term of the model is a factor with its own clock, a bounce reflecting only the velocity of the elements it reads; "
                    "v ~ N(0, I), refreshed at rate refresh; run for time Delta, v kept between iterations";
    b.arguments = {the_variable(),
                   optional("time", T::Real, RecipeValue(1.0), "Delta, the time the process runs in each iteration (time = exponential(eta): Delta ~ Exp(eta))").above(0.0),
                   optional("random_time", T::Real, "eta, when time = exponential(eta) (written that way)").above(0.0),
                   optional("t_max", T::Real, RecipeValue(1.0), "the horizon on which each factor's bound holds "
                                                               "(t_max = tune(until = iterations(n), start = t0) as for bps)").above(0.0),
                   optional("tune_iterations", T::Integer, "n, when t_max = tune(until = iterations(n)) (written that way)").at_least(14.0),
                   optional("safety", T::Real, RecipeValue(1.0), "r >= 1: each factor's bound used is r times the one found").at_least(1.0),
                   optional("refresh", T::Real, RecipeValue(1.0), "the rate of refreshments of v").at_least(0.0),
                   // (C544, pdmp.md W1-12)
                   optional("bound", T::String, RecipeValue(std::string("automatic")),
                            "automatic (each factor's rate maximised along its window: Brent's method with the end points) or monotone "
                            "(the larger end point: exact where every factor is log-concave in the variable)"),
                   optional("refreshment", T::String, RecipeValue(std::string("global")),
                            "global (all of v redrawn, every factor's clock anew) or local (one factor's elements' velocities redrawn, "
                            "its neighbours' clocks anew; Bouchard-Côté, Vollmer & Doucet section 3.3)"),
                   // (C545, mcmc-kernels.md F4)
                   optional("mass", T::Matrix, "the velocity's covariance C, diagonal: v ~ N(0, C), reflections in C's metric "
                                               "(default: the identity; adapt = am() learns it, its diagonal used)"),
                   // (C546, pdmp.md W1-13 S4) set by the lowering from x's prior's support
                   optional("lower", T::Real, "internal: the lower end of x's support, where each element's path is reflected"),
                   optional("upper", T::Real, "internal: the upper end of x's support, where each element's path is reflected")};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      const bool random_time = a.given("random_time");
      const std::string bound = a.string("bound"), refreshment = a.string("refreshment");
      if ((bound != "automatic") && (bound != "monotone"))
        ilike::stop("ilike::local_bps: bound is automatic or monotone.");
      if ((refreshment != "global") && (refreshment != "local"))
        ilike::stop("ilike::local_bps: refreshment is global or local.");
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      if ((mass.n_rows > 1) && !mass.is_diagmat())
        ilike::stop("ilike::local_bps: mass is diagonal (a full covariance would couple every element, undoing the locality).");
      PDMPProposalKernel *kernel = new PDMPProposalKernel(a.variable("variable"), mass, PDMPProposalKernel::Process::local_bps,
                                                          random_time ? a.real("random_time") : a.real("time"), random_time, a.real("t_max"),
                                                          (bound == "monotone") ? PDMPProposalKernel::Bound::monotone : PDMPProposalKernel::Bound::automatic,
                                                          a.real("safety"), a.real("refresh"));
      kernel->local_refreshment = (refreshment == "local");
      kernel->set_support(a.given("lower") ? a.real("lower") : -arma::datum::inf, a.given("upper") ? a.real("upper") : arma::datum::inf);
      if (a.given("tune_iterations"))
        kernel->tune_iterations = size_t(a.integer("tune_iterations"));
      return kernel; };
    table.push_back(b);
  }
  {
    // (C531, dev/algorithms/mcmc-kernels.md Q4; Leimkuhler & Shang 2016) the
    // adaptive Langevin thermostat (SGNHT when sigma = 0): a proposal of an
    // unadjusted move, langevin's family, with (p, xi) kept between iterations
    Builtin b;
    b.name = "adaptive_langevin";
    b.description = "adaptive Langevin thermostat (move m = unadjusted(adaptive_langevin(...))): Langevin dynamics whose friction xi "
                    "adapts to dissipate a noisy gradient's noise; biased by O(step^2); SGNHT when sigma = 0";
    b.arguments = {the_variable(), required("step", T::Real, "the step size h").above(0.0),
                   optional("sigma", T::Real, RecipeValue(1.0), "sigma_A, the scale of the added noise (0: SGNHT)").at_least(0.0),
                   optional("mu", T::Real, RecipeValue(10.0), "the thermostat's mass (larger: xi moves more slowly)").above(0.0),
                   optional("integrator", T::String, RecipeValue(std::string("badodab")),
                            "badodab (Leimkuhler & Shang's symmetric splitting, second order) or pad (Ding et al.'s, first order)"),
                   optional("mass", T::Matrix, "the inverse mass matrix (a covariance; default: the identity)"),
                   optional("gradient_noise", T::Real, RecipeValue(0.0),
                            "s: the gradient is given noise s M^{1/2} R, R ~ N(0, I), as in Leimkuhler & Shang's tests").at_least(0.0),
                   // (C532)
                   optional("subsample", T::Integer, "m: each likelihood plate's gradient from a minibatch of m of its terms").at_least(1.0),
                   // (C534)
                   optional("zero_variance", T::Logical, RecipeValue(false), "record each move's start point and gradient "
                                                                              "for zero_variance(…, gradients = \"stored\")")};
    b.roles = {R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      const std::string integrator = a.string("integrator");
      if ((integrator != "badodab") && (integrator != "pad"))
        ilike::stop("ilike::adaptive_langevin: integrator is badodab or pad.");
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      ThermostatProposalKernel *kernel = new ThermostatProposalKernel(a.variable("variable"), mass, a.real("step"), a.real("sigma"), a.real("mu"),
                                          (integrator == "pad") ? ThermostatProposalKernel::Integrator::pad
                                                                : ThermostatProposalKernel::Integrator::badodab,
                                          a.real("gradient_noise"), new DirectGradientEstimator());
      if (a.given("subsample"))
        kernel->set_subsample(size_t(a.integer("subsample")));
      kernel->set_record_gradient(a.logical("zero_variance"));
      read_spsa(kernel, a, "ilike::adaptive_langevin");
      return kernel; };
    add_spsa_arguments(b);
    table.push_back(b);
  }
  {
    // (C588, SH in dev/algorithms/mcmc-kernels.md) SGHMC (Chen, Fox & Guestrin
    // 2014): the thermostat's kernel with the friction fixed at C and the
    // added noise 2 (C - B); BAOAB (second order) or their Euler scheme
    Builtin b;
    b.name = "sghmc";
    b.description = "stochastic gradient HMC (move m = unadjusted(sghmc(...)); Chen et al. 2014): underdamped Langevin dynamics with friction C "
                    "and added noise 2 (C - B), B the gradient noise's estimate; biased by O(step^2) with baoab, O(step) with euler";
    b.arguments = {the_variable(), required("step", T::Real, "the step size h").above(0.0),
                   optional("friction", T::Real, RecipeValue(1.0), "C, the friction").above(0.0),
                   optional("noise", T::Real, RecipeValue(0.0), "B, the estimated gradient noise (h Var(F)/2), below C; noise = estimate: "
                            "estimated as the run goes from two half-minibatches").at_least(0.0),
                   optional("estimate_noise", T::Logical, RecipeValue(false), "(set by noise = estimate)"),
                   optional("integrator", T::String, RecipeValue(std::string("baoab")),
                            "baoab (an exact Ornstein-Uhlenbeck step, second order) or euler (Chen et al.'s, first order)"),
                   optional("mass", T::Matrix, "the inverse mass matrix (a covariance; default: the identity)"),
                   optional("gradient_noise", T::Real, RecipeValue(0.0),
                            "s: the gradient is given noise s M^{1/2} R, R ~ N(0, I) (for tests)").at_least(0.0),
                   optional("subsample", T::Integer, "m: each likelihood plate's gradient from a minibatch of m of its terms").at_least(1.0),
                   optional("zero_variance", T::Logical, RecipeValue(false), "record each move's start point and gradient "
                                                                              "for zero_variance(…, gradients = \"stored\")")};
    b.roles = {R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      const std::string integrator = a.string("integrator");
      if ((integrator != "baoab") && (integrator != "euler"))
        ilike::stop("ilike::sghmc: integrator is baoab or euler.");
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      ThermostatProposalKernel *kernel = new ThermostatProposalKernel(a.variable("variable"), mass, a.real("step"), 1.0, 10.0,
                                          (integrator == "euler") ? ThermostatProposalKernel::Integrator::pad
                                                                  : ThermostatProposalKernel::Integrator::badodab,
                                          a.real("gradient_noise"), new DirectGradientEstimator());
      kernel->set_fixed_friction(a.real("friction"), a.real("noise"));
      kernel->set_estimate_noise(a.logical("estimate_noise"));
      if (a.given("subsample"))
        kernel->set_subsample(size_t(a.integer("subsample")));
      kernel->set_record_gradient(a.logical("zero_variance"));
      read_spsa(kernel, a, "ilike::sghmc");
      return kernel; };
    add_spsa_arguments(b);
    table.push_back(b);
  }
  {
    // (O1, O3, dev/algorithms/optimisation.md) stochastic optimisers: moves of
    // their own in the language (move m = sgd(…), adam(…), newton(…)),
    // lowered into an unadjusted move with this proposal; langevin's family,
    // the state in the particle's move state
    for (const std::string method : {"sgd", "adam", "newton"})
    {
      Builtin b;
      b.name = method;
      const bool adam = (method == "adam"), newton = (method == "newton");
      if (adam)
        b.description = "Adam (a move: move m = adam(...); Kingma & Ba 2015): stochastic gradient ascent on the log of the move's factors "
                        "with bias-corrected moment estimates; the posterior mode, or the likelihood's maximum with factors = [...]";
      else if (newton)
        b.description = "adaptive Newton (a move: move m = newton(...); Spall 2000): x <- x + a_k M(Hbar)^-1 g, Hbar the running mean of "
                        "estimates of the negative Hessian: 2SPSA with gradient = spsa(...), 2SG with the model's gradients, "
                        "or the exact Hessian with hessian = model";
      else
        b.description = "stochastic gradient ascent (a move: move m = sgd(...)): x <- x + a_k C g, a_k = rate/(k + 1 + offset)^decay "
                        "(Robbins-Monro), on the log of the move's factors";
      b.arguments = {the_variable(),
                     optional("rate", T::Real, RecipeValue(adam ? 0.01 : (newton ? 1.0 : 0.1)), adam ? "alpha, the step size" : "a, the gain").above(0.0),
                     optional("decay", T::Real, RecipeValue(0.0), adam ? "the rate is alpha/(k+1)^decay (0: constant; 0.5 for noisy gradients)"
                                                                        : "the gain is a/(k+1+A)^decay (0: constant; in (0.5, 1] for noisy gradients)").at_least(0.0)};
      if (adam)
      {
        b.arguments.push_back(optional("beta1", T::Real, RecipeValue(0.9), "the decay of the first moment's average").at_least(0.0));
        b.arguments.push_back(optional("beta2", T::Real, RecipeValue(0.999), "the decay of the second moment's average").at_least(0.0));
        b.arguments.push_back(optional("epsilon", T::Real, RecipeValue(1e-8), "added to the root of the second moment").above(0.0));
        b.arguments.push_back(optional("amsgrad", T::Logical, RecipeValue(false), "AMSGrad (Reddi, Kale & Kumar 2018): the running maximum of the second moment, so the step never grows"));
      }
      else
        b.arguments.push_back(optional("offset", T::Real, RecipeValue(0.0), "A in the gain a/(k+1+A)^decay").at_least(0.0));
      if (method == "sgd")
      {
        b.arguments.push_back(optional("mass", T::Matrix, "a preconditioner C (a covariance; default: the identity)"));
        b.arguments.push_back(optional("sign", T::Logical, RecipeValue(false),
                                       "step along the sign of the gradient, x <- x + a_k C sign(g) (signSGD; ZO-signSGD with zeroth_order)"));
      }
      if (newton)
      {
        b.arguments.push_back(optional("hessian_c", T::Real, "internal: written hessian = spsa(c = …), the Hessian's perturbation").above(0.0));
        b.arguments.push_back(optional("hessian_decay", T::Real, "internal: hessian = spsa(decay = …)").at_least(0.0));
        b.arguments.push_back(optional("hessian_repeats", T::Integer, "internal: hessian = spsa(repeats = …)").at_least(1.0));
        b.arguments.push_back(optional("hessian_common", T::Logical, "internal: hessian = spsa(common = …)"));
        b.arguments.push_back(optional("hessian_model", T::Logical, RecipeValue(false), "internal: written hessian = model, the model's exact Hessian"));
        b.arguments.push_back(optional("hessian_stein", T::Logical, RecipeValue(false),
                                       "internal: written hessian = stein(...), the second-order Gaussian Stein estimate"));
        b.arguments.push_back(optional("hessian_map", T::String, RecipeValue(std::string("sqrt")),
                                       "the positive-definite matrix the step uses: sqrt ((Hbar^2)^1/2 + delta I), shift (Hbar + delta I) "
                                       "or diagonal (|diag Hbar| + delta)"));
        b.arguments.push_back(optional("regularise", T::Real, RecipeValue(1e-4), "delta in hessian_map").at_least(0.0));
        b.arguments.push_back(optional("hessian_initial", T::Real, "h: the mean starts at h I, counted as one estimate").above(0.0));
        b.arguments.push_back(optional("warmup", T::Integer, RecipeValue(0.0), "the first n steps are gradient steps (gain warmup_rate) while the mean accumulates").at_least(0.0));
        b.arguments.push_back(optional("warmup_rate", T::Real, "the gain of the warmup's gradient steps, warmup_rate/(k+1+A)^decay (needed with warmup)").above(0.0));
        b.arguments.push_back(optional("hessian_memory", T::Real, "m: the mean's weights are 1/min(k+1, m) (default: the plain mean)").at_least(1.0));
        b.arguments.push_back(optional("line_search", T::Logical, RecipeValue(false),
                                       "with hessian = model: the step length from a backtracking line search (Armijo), not the gain: "
                                       "Newton's method for exact models"));
      }
      b.arguments.push_back(optional("subsample", T::Integer, "m: each likelihood plate's gradient from a minibatch of m of its terms").at_least(1.0));
      add_spsa_arguments(b);
      add_blocking_arguments(b);
      b.roles = {R::UnadjustedProposal};
      b.proposal = [method, adam, newton](const BuiltinArguments &a) -> ProposalKernel* {
        const std::string name = "ilike::" + method;
        if (adam && ((a.real("beta1") >= 1.0) || (a.real("beta2") >= 1.0)))
          ilike::stop("ilike::adam: beta1 and beta2 are below 1.");
        arma::mat mass = ((method == "sgd") && a.given("mass")) ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
        OptimiserProposalKernel::Method kind = adam ? OptimiserProposalKernel::Method::adam
                                               : (newton ? OptimiserProposalKernel::Method::newton : OptimiserProposalKernel::Method::sgd);
        OptimiserProposalKernel *kernel = new OptimiserProposalKernel(
            a.variable("variable"), kind, mass, a.real("rate"), a.real("decay"), adam ? 0.0 : a.real("offset"),
            adam ? a.real("beta1") : 0.9, adam ? a.real("beta2") : 0.999, adam ? a.real("epsilon") : 1e-8,
            new DirectGradientEstimator());
        if (a.given("subsample"))
          kernel->set_subsample(size_t(a.integer("subsample")));
        read_spsa(kernel, a, name);
        if (method == "sgd")
          kernel->set_sign(a.logical("sign"));
        if (adam)
          kernel->set_amsgrad(a.logical("amsgrad"));
        const SimultaneousPerturbation &gradient_perturbation = kernel->get_spsa();
        if (newton)
        {
          SimultaneousPerturbation hessian = read_perturbation(a, "hessian", name);
          const bool model = a.logical("hessian_model");
          const bool stein = a.logical("hessian_stein");
          if (model && (hessian.active() || stein))
            ilike::stop("ilike::newton: hessian is model, spsa(...) or stein(...): one of them.");
          // (Z5) stein() without mu: the gradient's own points, which must be
          // central differences along Gaussian directions
          bool stein_reuses = false;
          if (stein && !hessian.active())
          {
            if (!gradient_perturbation.active() || (gradient_perturbation.directions != SimultaneousPerturbation::Directions::gaussian) ||
                (gradient_perturbation.measurements != 2) || gradient_perturbation.forward)
              ilike::stop("ilike::newton: hessian = stein() without mu reuses the gradient's points, so it needs gradient = zeroth_order(mu = ..., "
                         "directions = gaussian, difference = central); otherwise give stein(mu = ...) its own perturbation.");
            hessian = gradient_perturbation;
            stein_reuses = true;
          }
          if (!model && !hessian.active())
            ilike::stop("ilike::newton: give hessian = spsa(c = …) (an estimate from perturbations), hessian = stein(…) (the Gaussian Stein estimate) "
                       "or hessian = model (the exact Hessian).");
          // (Z1) 2SPSA's Hessian divides by the gradient's +-1 perturbation
          if (!model && !stein && gradient_perturbation.active() &&
              ((gradient_perturbation.directions != SimultaneousPerturbation::Directions::rademacher) || gradient_perturbation.forward))
            ilike::stop("ilike::newton: hessian = spsa(...) with a perturbed gradient is 2SPSA, which needs the gradient's central differences along "
                       "+-1 directions (spsa(...), or zeroth_order(directions = rademacher, difference = central)); hessian = stein(...) takes any.");
          if (stein)
            kernel->set_stein(stein_reuses);
          if (model && a.given("subsample"))
            ilike::stop("ilike::newton: hessian = model with subsample = m is not available (the Hessian would be of all the data, the gradient of a minibatch).");
          if (model && a.given("hessian_memory"))
            ilike::stop("ilike::newton: hessian = model is exact, so it is not averaged: hessian_memory does not apply.");
          if ((a.integer("warmup") > 0) && !a.given("warmup_rate"))
            ilike::stop("ilike::newton: warmup = n takes gradient steps, which need their own gain: give warmup_rate (stable for the largest curvature).");
          if (model && (a.given("hessian_initial") || (a.integer("warmup") > 0)))
            ilike::stop("ilike::newton: hessian = model is exact from the first step: hessian_initial and warmup do not apply.");
          if (!stein && kernel->get_spsa().active() && (kernel->get_spsa().measurements == 1))
            ilike::stop("ilike::newton: spsa(measurements = 1) is not available here (2SPSA's Hessian reuses the gradient's two measurements).");
          const std::string map = a.string("hessian_map");
          OptimiserProposalKernel::HessianMap hessian_map;
          if (map == "sqrt")
            hessian_map = OptimiserProposalKernel::HessianMap::sqrt;
          else if (map == "shift")
            hessian_map = OptimiserProposalKernel::HessianMap::shift;
          else if (map == "diagonal")
            hessian_map = OptimiserProposalKernel::HessianMap::diagonal;
          else
            ilike::stop("ilike::newton: hessian_map is sqrt, shift or diagonal.");
          if ((hessian_map != OptimiserProposalKernel::HessianMap::sqrt) && (a.real("regularise") <= 0.0))
            ilike::stop("ilike::newton: hessian_map = " + map + " needs regularise above 0.");
          // (E) line_search = true: exact Newton's method, its step from the line search
          if (a.logical("line_search"))
          {
            if (!model)
              ilike::stop("ilike::newton: line_search = true needs hessian = model (a line search needs the exact objective, gradient and Hessian).");
            if (a.given("rate") || a.given("decay") || a.given("offset"))
              ilike::stop("ilike::newton: with line_search = true the line search sets the step: rate, decay and offset do not apply.");
            if (a.given("block_step") || a.given("block_objective"))
              ilike::stop("ilike::newton: with line_search = true no step lowers the objective: blocking does not apply.");
            if (kernel->get_spsa().active())
              ilike::stop("ilike::newton: line_search = true needs the exact gradient, not gradient = spsa(…).");
            kernel->set_line_search(true);
          }
          kernel->set_hessian(hessian, model, hessian_map, a.real("regularise"),
                              a.given("hessian_initial") ? a.real("hessian_initial") : 0.0, size_t(a.integer("warmup")),
                              a.given("warmup_rate") ? a.real("warmup_rate") : 0.0,
                              a.given("hessian_memory") ? a.real("hessian_memory") : arma::datum::inf);
        }
        kernel->set_blocking(a.given("block_step") ? a.real("block_step") : 0.0,
                             a.given("block_objective") ? a.real("block_objective") : arma::datum::nan, size_t(a.integer("block_repeats")));
        return kernel; };
      table.push_back(b);
    }
  }
  {
    // (R, dev/algorithms/optimisation.md) root-finding: Robbins-Monro on a
    // user's function h (move m = robbins_monro(x, h = cpp::h, …)), the
    // optimisers' kernel with h as its direction; jacobian = spsa(c = …):
    // Spall's root-finding 2SG
    Builtin b;
    b.name = "robbins_monro";
    b.description = "root-finding (a move: move m = robbins_monro(x, h = cpp::h, ...); Robbins & Monro 1951): x <- x + a_k C h(x), "
                    "a_k = rate/(k + 1 + offset)^decay, for a function h (possibly noisy) whose zero is sought; with jacobian = spsa(c = ...) "
                    "Spall's 2SG, x <- x - a_k Jbar^-1 h(x), Jbar the mean of Jacobian estimates from h at x +- c Delta; run with find_root()";
    b.arguments = {the_variable(),
                   optional("rate", T::Real, RecipeValue(1.0), "a, the gain").above(0.0),
                   optional("offset", T::Real, RecipeValue(0.0), "A in the gain a/(k+1+A)^decay").at_least(0.0),
                   optional("decay", T::Real, RecipeValue(0.602), "the gain is a/(k+1+A)^decay (Spall's 0.602 for noisy h; 0 constant, "
                                                                  "for an exact h)").at_least(0.0),
                   optional("scale", T::Matrix, "C: x <- x + a_k C h(x), a number or a square matrix (default 1), such that C h(x) points towards the "
                                                "root: for an h that increases through its root, -1"),
                   optional("jacobian_c", T::Real, "internal: written jacobian = spsa(c = ...)").above(0.0),
                   optional("jacobian_decay", T::Real, "internal: jacobian = spsa(decay = ...)").at_least(0.0),
                   optional("jacobian_repeats", T::Integer, "internal: jacobian = spsa(repeats = ...)").at_least(1.0),
                   optional("jacobian_common", T::Logical, "internal: jacobian = spsa(common = ...)"),
                   optional("regularise", T::Real, RecipeValue(1e-4), "with jacobian: the ridge, a multiple of Jbar's largest singular value").at_least(0.0),
                   optional("warmup", T::Integer, RecipeValue(0.0), "with jacobian: the first n steps are Robbins-Monro steps (gain warmup_rate) "
                                                                     "while Jbar accumulates (each estimate is of rank one)").at_least(0.0),
                   optional("warmup_rate", T::Real, "the gain of the warmup's steps, warmup_rate/(k+1+offset)^decay").above(0.0)};
    b.roles = {R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      const std::string name = "ilike::robbins_monro";
      SimultaneousPerturbation jacobian = read_perturbation(a, "jacobian", name);
      arma::mat scale = a.given("scale") ? a.matrix("scale") : arma::mat(1, 1, arma::fill::ones);
      // (any square matrix: a negative one for an h that increases through its root)
      if (a.given("scale") && (!scale.is_square() || !scale.is_finite() || (arma::rank(scale) < scale.n_rows)))
        ilike::stop(name + ": scale is a number other than 0, or a square matrix that has an inverse (with a singular one the steps would "
                   "never reach some points).");
      OptimiserProposalKernel *kernel = new OptimiserProposalKernel(
          a.variable("variable"), jacobian.active() ? OptimiserProposalKernel::Method::newton : OptimiserProposalKernel::Method::sgd,
          arma::mat(1, 1, arma::fill::ones), a.real("rate"), a.real("decay"), a.real("offset"), 0.9, 0.999, 1e-8, new DirectGradientEstimator());
      if (a.given("scale"))
        kernel->set_root_scale(scale);
      if (!jacobian.active() && (a.given("warmup") && (a.integer("warmup") > 0)))
        ilike::stop(name + ": warmup goes with jacobian = spsa(…).");
      if (jacobian.active())
      {
        if (a.given("scale"))
          ilike::stop(name + ": with jacobian = spsa(…) the step uses the Jacobian's estimate: scale does not apply.");
        if ((a.integer("warmup") > 0) && !a.given("warmup_rate"))
          ilike::stop(name + ": warmup = n takes Robbins-Monro steps, which need their own gain: give warmup_rate.");
        kernel->set_hessian(jacobian, false, OptimiserProposalKernel::HessianMap::jacobian, a.real("regularise"), 0.0,
                            size_t(a.integer("warmup")), a.given("warmup_rate") ? a.real("warmup_rate") : 0.0, arma::datum::inf);
      }
      return kernel; };
    table.push_back(b);
  }
  {
    // (E, dev/algorithms/optimisation.md) L-BFGS for exact models: a move of
    // its own (move m = lbfgs(x, memory = 10)), lowered as the other
    // optimisers; the direction from the last `memory` pairs, its length from
    // a backtracking line search; gradients only
    Builtin b;
    b.name = "lbfgs";
    b.description = "L-BFGS (a move: move m = lbfgs(...); Nocedal & Wright 2006, Algorithm 7.4): quasi-Newton ascent on the log of the "
                    "move's factors for exact models, the direction from the last memory pairs of steps and gradient changes, its length "
                    "from a backtracking line search; needs gradients only (the posterior mode, or the likelihood's maximum with factors = [...])";
    b.arguments = {the_variable(),
                   optional("memory", T::Integer, RecipeValue(10.0), "the number of pairs (s, y) kept").at_least(1.0)};
    b.roles = {R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      OptimiserProposalKernel *kernel = new OptimiserProposalKernel(
          a.variable("variable"), OptimiserProposalKernel::Method::lbfgs, arma::mat(1, 1, arma::fill::ones), 1.0, 0.0, 0.0,
          0.9, 0.999, 1e-8, new DirectGradientEstimator());
      kernel->set_lbfgs_memory(size_t(a.integer("memory")));
      return kernel; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "norm_rw";
    b.description = "normal random walk";
    b.arguments = {the_variable(), required("sd", T::Real, "the standard deviation of the step")};
    b.roles = random_walk_roles;
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new GaussianRandomWalkProposalKernel(a.variable("variable"), a.real("sd")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "mvnorm_rw";
    b.description = "multivariate normal random walk, step N(0, scale cov)";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the covariance of the step"),
                   optional("scale", T::Real, RecipeValue(1.0), "the factor s^2 multiplying the covariance")};
    b.roles = random_walk_roles;
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new GaussianRandomWalkProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale")); };
    table.push_back(b);
  }
  // (path-sampling.md PS-12) a variable on a grid of values: its prior with
  // log weights (simulated tempering's pseudo-prior), and a walk between
  // neighbouring values
  {
    Builtin b;
    b.name = "grid";
    b.description = "a distribution on the values of a grid, with log weights (the weights are divided by their sum)";
    b.arguments = {the_variable(), required("values", T::Vector, "the values"),
                   required("log_weights", T::Vector, "their log weights")};
    b.roles = distribution_roles;
    b.prior = [](const BuiltinArguments &a) -> DistributionFactor* {
      return new GridDistributionFactor(a.variable("variable"), a.vector("values"), a.vector("log_weights")); };
    b.independent_proposal = [](const BuiltinArguments &a) -> IndependentProposalKernel* {
      return new GridIndependentProposalKernel(a.variable("variable"), a.vector("values"), a.vector("log_weights")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "grid_rw";
    b.description = "a random walk to a neighbouring value of a grid (staying put at its ends; symmetric)";
    b.arguments = {the_variable(), required("values", T::Vector, "the values")};
    b.roles = {R::MProposal};
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new GridRandomWalkProposalKernel(a.variable("variable"), a.vector("values")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "unif_rw";
    b.description = "uniform random walk, step U(-halfwidth, halfwidth)";
    b.arguments = {the_variable(), required("halfwidth", T::Real, "the half-width of the step")};
    b.roles = random_walk_roles;
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new UniformRandomWalkProposalKernel(a.variable("variable"), a.real("halfwidth")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "mvunif_rw";
    b.description = "multivariate uniform random walk";
    b.arguments = {the_variable(), required("halfwidth", T::Vector, "the half-widths of the step")};
    b.roles = random_walk_roles;
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      arma::colvec halfwidth = a.vector("halfwidth");
      return new UniformRandomWalkProposalKernel(a.variable("variable"), halfwidth); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "componentwise_rw";
    b.description = "random-scan componentwise normal random walk, component k moved by N(0, scale cov[k,k]) "
                    "(Andrieu & Thoms 2008, Algorithm 5)";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the covariance (its diagonal is used)"),
                   optional("scale", T::Real, RecipeValue(1.0), "the factor s^2 multiplying the variances")};
    b.roles = {R::MProposal};
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new ComponentwiseRandomWalkProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "pc_rw";
    b.description = "random walk along one principal direction of cov at a time "
                    "(Andrieu & Thoms 2008, Algorithm 8)";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the covariance"),
                   optional("scale", T::Real, RecipeValue(1.0), "the factor s^2 multiplying the covariance"),
                   optional("directions", T::Integer, RecipeValue(0.0),
                            "use the first directions principal directions (0: all)").at_least(0.0)};
    b.roles = {R::MProposal};
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new PrincipalComponentsProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale"),
                                                   size_t(a.integer("directions"))); };
    table.push_back(b);
  }

  // gradient-based and other proposals
  {
    Builtin b;
    b.name = "langevin";
    b.description = "Langevin (MALA) proposal";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the preconditioning covariance"),
                   required("scale", T::Real, "the factor s^2 multiplying the covariance"),
                   // (C532) SGLD under unadjusted(…)
                   optional("subsample", T::Integer, "m: under unadjusted(…), each likelihood plate's gradient from a minibatch of m of its terms "
                                                     "(stochastic gradient Langevin dynamics)").at_least(1.0),
                   // (C534)
                   optional("zero_variance", T::Logical, RecipeValue(false), "under unadjusted(…), record each move's start point and gradient "
                                                                              "for zero_variance(…, gradients = \"stored\")"),
                   // (C539, mcmc-kernels.md Q1) set by the lowering from prox = …, whose map goes with the move
                   optional("proximal", T::Logical, RecipeValue(false), "internal: written prox = prior or prox = user(cpp::f, factors = [names]), "
                                                                         "proximal MALA (Pereyra 2016)"),
                   // (C591) set by the lowering from metric = expanded_mean
                   optional("expanded_mean", T::Logical, RecipeValue(false), "internal: written metric = expanded_mean, the metric diag(x)^-1 "
                                                                              "of a positive x (Patterson & Teh 2013)")};
    b.roles = {R::MHProposal, R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      LangevinProposalKernel *kernel = a.logical("proximal") ?
        new ProximalLangevinProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale"), new DirectGradientEstimator()) :
        new LangevinProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale"), new DirectGradientEstimator());
      kernel->set_expanded_mean(a.logical("expanded_mean"));
      if (a.given("subsample"))
        kernel->set_subsample(size_t(a.integer("subsample")));
      kernel->set_record_gradient(a.logical("zero_variance"));
      read_spsa(kernel, a, "ilike::langevin");
      return kernel; };
    add_spsa_arguments(b);
    table.push_back(b);
  }
  // (C540, mcmc-kernels.md Q5-Q8 D2, D3) gradient-informed proposals for 0/1 variables
  {
    Builtin b;
    b.name = "gibbs_with_gradients";
    b.description = "Gibbs with gradients (Grathwohl et al. 2021): one element of a 0/1 variable flipped, chosen from the gradient's estimate of each flip's log-ratio";
    b.arguments = {the_variable()};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new DiscreteGradientProposalKernel(a.variable("variable"), DiscreteGradientProposalKernel::Method::gibbs_with_gradients, 1.0,
                                                new DirectGradientEstimator()); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "discrete_langevin";
    b.description = "discrete Langevin proposal (Zhang, Liu & Liu 2022): every element of a 0/1 variable flipped independently, informed by the gradient";
    b.arguments = {the_variable(), required("step", T::Real, "the step size alpha").above(0.0)};
    b.roles = {R::MHProposal, R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new DiscreteGradientProposalKernel(a.variable("variable"), DiscreteGradientProposalKernel::Method::discrete_langevin, a.real("step"),
                                                new DirectGradientEstimator()); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "hmc";
    b.description = "Hamiltonian Monte Carlo proposal: steps leapfrog steps of size step, momentum N(0, mass^-1)";
    b.arguments = {the_variable(), required("step", T::Real, "the leapfrog step size epsilon").above(0.0),
                   optional("steps", T::Integer, "the number of leapfrog steps L").at_least(1.0),
                   optional("length", T::Real, "the trajectory length (L = max(1, round(length/step)))").above(0.0),
                   optional("mass", T::Matrix, "the inverse mass matrix (a covariance; default: the identity)"),
                   // (owner, 2026-12-04: the HMC baseline of the active-subspace papers; Stan's stepsize_jitter)
                   optional("jitter", T::Real, RecipeValue(0.0), "each trajectory's step drawn uniformly from [step (1 - jitter), step (1 + jitter)]").at_least(0.0),
                   optional("max_steps", T::Integer, "with length: at most this many leapfrog steps (L = max(1, min(max_steps, round(length/step))))").at_least(1.0),
                   // (C518; Campos & Sanz-Serna 2015; 2012.14881 section 6.3)
                   optional("chances", T::Integer, RecipeValue(0.0), "extra chances: after a rejected trajectory, up to this many more of the same length from its end, the first that passes the same uniform accepted").at_least(0.0),
                   // (UM-25; Betancourt 2017; Xu et al. 2021)
                   optional("sampling", T::String, RecipeValue(std::string("end")), "end (propose the trajectory's end, accepted or rejected) or multinomial (a uniformly random part of the steps backward, and a point of the trajectory chosen with probability proportional to its joint density)")};
    b.roles = {R::MHProposal, R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      if (a.given("steps") == a.given("length"))
        ilike::stop("ilike::hmc: give the number of leapfrog steps (steps = L) or the trajectory length (length = …), one of them.");
      if (a.given("max_steps") && !a.given("length"))
        ilike::stop("ilike::hmc: max_steps caps the number of leapfrog steps that length gives; with steps = L, give L itself.");
      double jitter = a.real("jitter");
      if (!(jitter < 1.0))
        ilike::stop("ilike::hmc: jitter is in [0, 1) (the step is drawn from [step (1 - jitter), step (1 + jitter)]).");
      double step = a.real("step");
      double from_length = a.given("length") ? std::round(a.real("length")/step) : 0.0;
      if (a.given("max_steps"))
        from_length = std::min(from_length, double(a.integer("max_steps")));
      size_t steps = a.given("steps") ? size_t(a.integer("steps")) : size_t(std::max(1.0, from_length));
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      HMCProposalKernel *kernel = new HMCProposalKernel(a.variable("variable"), mass, step, steps);
      kernel->set_jitter(jitter);
      kernel->set_chances(size_t(a.integer("chances")));
      const std::string sampling = a.string("sampling");
      if ((sampling != "end") && (sampling != "multinomial"))
        ilike::stop("ilike::hmc: sampling is end or multinomial.");
      if ((sampling == "multinomial") && (a.integer("chances") > 0))
        ilike::stop("ilike::hmc: sampling = multinomial chooses a point of the trajectory, and is always accepted: it does not go with chances.");
      kernel->set_multinomial(sampling == "multinomial");
      kernel->set_spsa(read_gradient_perturbation(a, "ilike::hmc")); // (Z3)
      return kernel; };
    add_spsa_arguments(b);
    table.push_back(b);
  }
  {
    // (C498; Ludkin & Sherlock, Hug and Hop, arXiv:1907.13570) hmc's kernel
    // with bounce steps: the velocity reflected off the gradient's tangent
    // plane at each midpoint, so the trajectory follows a contour of pi
    Builtin b;
    b.name = "hug";
    b.description = "Hug proposal: steps bounce steps of size step along a contour of the target, velocity N(0, mass)";
    b.arguments = {the_variable(), required("step", T::Real, "the bounce step size delta").above(0.0),
                   optional("steps", T::Integer, "the number of bounces B").at_least(1.0),
                   optional("length", T::Real, "the integration time T (B = max(1, round(length/step)))").above(0.0),
                   optional("mass", T::Matrix, "the velocity's covariance Sigma, which also preconditions the reflections "
                                               "(as hmc's inverse mass matrix; default: the identity)"),
                   optional("jitter", T::Real, RecipeValue(0.0), "each trajectory's step drawn uniformly from [step (1 - jitter), step (1 + jitter)] "
                                                                 "(the paper's T* ~ U[0.8 T, 1.2 T] is jitter = 0.2)").at_least(0.0),
                   optional("max_steps", T::Integer, "with length: at most this many bounces").at_least(1.0),
                   // (C504) HugHess
                   optional("metric", T::String, RecipeValue(std::string("global")), "global (mass) or hessian (Sigma(x) from the Hessian at each point)"),
                   optional("epsilon", T::Real, RecipeValue(1e-3), "with metric = hessian: the smallest curvature kept (eigenvalues |l| + epsilon where -H is not clearly positive definite)").above(0.0),
                   // (C542, mcmc-kernels.md L4)
                   optional("chances", T::Integer, RecipeValue(0.0), "extra chances: after a rejected trajectory, up to this many more of the same number of bounces from its end, the first that passes the same uniform accepted").at_least(0.0)};
    // (not unadjusted: without the accept step it only follows contours)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      if (a.given("steps") == a.given("length"))
        ilike::stop("ilike::hug: give the number of bounces (steps = B) or the integration time (length = T), one of them.");
      if (a.given("max_steps") && !a.given("length"))
        ilike::stop("ilike::hug: max_steps caps the number of bounces that length gives; with steps = B, give B itself.");
      double jitter = a.real("jitter");
      if (!(jitter < 1.0))
        ilike::stop("ilike::hug: jitter is in [0, 1) (the step is drawn from [step (1 - jitter), step (1 + jitter)]).");
      double step = a.real("step");
      double from_length = a.given("length") ? std::round(a.real("length")/step) : 0.0;
      if (a.given("max_steps"))
        from_length = std::min(from_length, double(a.integer("max_steps")));
      size_t steps = a.given("steps") ? size_t(a.integer("steps")) : size_t(std::max(1.0, from_length));
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      HMCProposalKernel *kernel = new HMCProposalKernel(a.variable("variable"), mass, step, steps);
      kernel->set_jitter(jitter);
      kernel->set_bounce(true);
      std::string metric = a.string("metric");
      if ((metric != "global") && (metric != "hessian"))
        ilike::stop("ilike::hug: metric is global or hessian.");
      if (metric == "hessian")
      {
        if (a.given("mass"))
          ilike::stop("ilike::hug: with metric = hessian the velocity's covariance is Sigma(x), from the Hessian: give no mass.");
        kernel->set_hessian_metric(a.real("epsilon"));
      }
      if (a.integer("chances") > 0)
      {
        if (metric == "hessian")
          ilike::stop("ilike::hug: chances with metric = hessian is not available.");
        kernel->set_chances(size_t(a.integer("chances")));
      }
      return kernel; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "nuts";
    b.description = "the No-U-Turn sampler (a move: move m = nuts(...)), leapfrog step size step, momentum N(0, mass^-1)";
    b.arguments = {the_variable(), required("step", T::Real, "the leapfrog step size epsilon").above(0.0),
                   optional("mass", T::Matrix, "the inverse mass matrix (a covariance; default: the identity)"),
                   optional("max_depth", T::Integer, RecipeValue(10.0), "the maximum depth of the tree (at most 2^max_depth - 1 leapfrog steps)").at_least(1.0),
                   optional("variant", T::String, RecipeValue(std::string("stan")),
                            "stan (the default: multinomial sampling, the generalised U-turn criterion) or paper (Hoffman & Gelman's Algorithm 3: slice sampling)")};
    // (the role of its Hamiltonian system, in a NoUTurnMCMC made by the recipe)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      arma::mat mass = a.given("mass") ? a.matrix("mass") : arma::mat(1, 1, arma::fill::ones);
      HMCProposalKernel* kernel = new HMCProposalKernel(a.variable("variable"), mass, a.real("step"), 1);
      kernel->set_max_depth(size_t(a.integer("max_depth")));
      std::string variant = a.string("variant");
      if ((variant != "paper") && (variant != "stan"))
        ilike::stop("ilike::nuts: variant is paper or stan.");
      kernel->set_stan_variant(variant == "stan");
      return kernel; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "normal_block";
    b.description = "gibbs on a vector (a move: move m = gibbs(beta)): a draw from the block's normal full conditional";
    b.arguments = {the_variable()};
    // (the proposal of the Metropolis-Hastings move that gibbs on a vector is
    // lowered to, C216; refused when written directly)
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new NormalBlockProposalKernel(a.variable("variable")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "dirichlet_block";
    b.description = "gibbs on a Dirichlet-distributed probability vector (a move: move m = gibbs(p))";
    b.arguments = {the_variable()};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new DirichletBlockProposalKernel(a.variable("variable")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "normal_invgamma_block";
    b.description = "gibbs on a mean and a variance (a move: move m = gibbs([mu, v]))";
    b.arguments = {the_variable(), optional("mean_first", T::Logical, RecipeValue(true), "whether the mean comes first")};
    b.roles = {R::MHProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      return new NormalInverseGammaBlockProposalKernel(a.variable("variable"), a.logical("mean_first")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "barker";
    b.description = "Barker proposal";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the preconditioning covariance"),
                   required("scale", T::Real, "the factor s^2 multiplying the covariance")};
    b.roles = {R::MHProposal, R::UnadjustedProposal};
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      BarkerDynamicsProposalKernel* kernel = new BarkerDynamicsProposalKernel(a.variable("variable"), a.matrix("cov"), a.real("scale"),
                                                                              new DirectGradientEstimator());
      kernel->set_spsa(read_gradient_perturbation(a, "ilike::barker")); // (Z3)
      return kernel; };
    add_spsa_arguments(b);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "hamiltonian";
    b.description = "an old name, never written: HMC is ilike::hmc";
    b.arguments = {the_variable(), required("cov", T::Matrix, "the mass matrix")};
    b.roles = {R::MHProposal, R::UnadjustedProposal};
    // An entry of the old registry that never worked (C68 refused it). HMC is
    // `hmc` (C208); this name only says so. It cannot be an alias: it has no
    // step size or number of steps to carry over.
    b.proposal = [](const BuiltinArguments &a) -> ProposalKernel* {
      ilike::stop("MH proposal ilike::hamiltonian was never written; HMC is hmc(theta, step = ..., steps = ..., mass = ...).");
      return nullptr; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "mirror";
    b.description = "mirror proposal: reflection of the current state through mean, plus N(0, scale cov) noise";
    b.arguments = {the_variable(), required("mean", T::Vector, "the centre of the reflection"),
                   required("cov", T::Matrix, "the covariance of the noise"),
                   required("scale", T::Real, "the factor s^2 multiplying the covariance")};
    b.roles = {R::MHProposal, R::UnadjustedProposal, R::MProposal};
    b.symmetric_proposal = [](const BuiltinArguments &a) -> SymmetricProposalKernel* {
      return new MirrorProposalKernel(a.variable("variable"), a.vector("mean"), a.matrix("cov"), a.real("scale")); };
    table.push_back(b);
  }

  // MCMC adaptors
  {
    Builtin b;
    b.name = "scaled_am";
    b.description = "adaptive Metropolis with a scale adapted to a target acceptance rate "
                    "(Andrieu & Thoms 2008, Algorithm 4)";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(),
                   adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::SCALED_AM, am_fit);
    add_venter_arguments(b);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "am";
    b.description = "adaptive Metropolis (Andrieu & Thoms 2008, Algorithm 2)";
    b.arguments = {the_variable(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(), adaptor_averaged(), adaptor_random_walk_step()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::AM, am_only_fit);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "rb_am";
    b.description = "Rao-Blackwellised adaptive Metropolis (Andrieu & Thoms 2008, Algorithm 3)";
    b.arguments = {the_variable(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(), adaptor_averaged(), adaptor_random_walk_step()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::RB_AM, am_fit);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "scale";
    b.description = "the scale recursion of Andrieu & Thoms (2008), Algorithm 4, alone";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(), adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::SCALE, scale_fit);
    add_venter_arguments(b);
    table.push_back(b);
  }
  {
    // (C509, dev/algorithms/hmc.md V2 HR2; Kailas, Vihola & Wallin, arXiv:2604.09832)
    Builtin b;
    b.name = "score_fit";
    b.description = "learns the masses of hmc(…, metric = hierarchical(…)) from the scores at the chain's states (a Gaussian fit of the "
                    "score given the upper variables), and the step by the scale recursion";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(),
                   optional("step", T::Logical, RecipeValue(true), "also adapt the step (the scale recursion towards target)"),
                   optional("upper", T::Logical, RecipeValue(true), "also learn the upper variables' masses"),
                   optional("centre", T::Logical, RecipeValue(false), "fit the score less its running mean (off by default: it fails on chains that mix slowly)"),
                   optional("step_floor", T::Real, RecipeValue(0.01), "the step is kept at or above step_floor times its first value").between(0.0, 1.0),
                   optional("precondition", T::Logical, RecipeValue(true),
                            "precondition the update of phi by a running estimate of E[x x'] of the features (Fisher scoring; a change from the paper)"),
                   optional("step_rule", T::String, RecipeValue(std::string("scale")),
                            "scale (the scale recursion towards target) or kesten (nuts only: the paper's accelerated Robbins-Monro "
                            "with Polyak averaging, from the acceptance of the tree's last doubling)"),
                   optional("clip", T::Logical, RecipeValue(true), "cap the score's norm at a running quantile of it"),
                   optional("quantile", T::Real, RecipeValue(0.9), "the quantile at which the score is clipped").between(0.0, 1.0),
                   optional("n0", T::Real, RecipeValue(5.0), "the offset of the gains (k + n0)^-rate").at_least(0.0),
                   optional("rate", T::Real, RecipeValue(0.75), "the exponent of the gains (k + n0)^-rate").between(0.5, 1.0),
                   // (C542, mcmc-kernels.md L5)
                   optional("passes", T::Integer, RecipeValue(3.0), "in smc_adapt: the passes over the weighted particles at each target").at_least(1.0)};
    // (C542) also smc_adapt = score_fit(…): the masses fitted to each generation's scores
    b.roles = {R::MCMCAdaptor, R::SMCAdaptor};
    b.smc_adaptor = [](const BuiltinArguments &arguments, ProposalKernel *proposal) -> SMCAdaptor* {
      HierarchicalMetricKernel* holder = dynamic_cast<HierarchicalMetricKernel*>(proposal);
      if ((holder == NULL) || !holder->get_hierarchical())
        ilike::stop("smc_adapt = score_fit(...) is for ilike::hmc, ilike::nuts and ilike::langevin with metric = hierarchical(...).");
      ScoreFitAdaptor* fit = new ScoreFitAdaptor(NULL, arguments.logical("upper"), arguments.logical("centre"), arguments.logical("clip"),
                                                 arguments.real("quantile"), arguments.real("n0"), arguments.real("rate"), arguments.real("step_floor"));
      fit->set_precondition(arguments.logical("precondition"));
      return new ScoreFitSMCAdaptor(fit, size_t(arguments.integer("passes"))); };
    b.mcmc_adaptor = [](const BuiltinArguments &arguments, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      static const AdaptorFit fit = {{"hmc", "nuts", "langevin"}, false, "ilike::hmc, ilike::nuts and ilike::langevin with metric = hierarchical(...)"};
      check_fit(arguments, context, fit);
      GaussianMCMCAdaptor* step = NULL;
      if (arguments.logical("step"))
      {
        double target, kappa, constant;
        adaptor_settings(arguments, context, target, kappa, constant);
        step = new GaussianMCMCAdaptor(std::vector<std::string>(1, arguments.variable("variable")), GaussianAdaptationMethod::SCALE,
                                       target, kappa, constant, 0, false);
      }
      const std::string rule = arguments.string("step_rule");
      if ((rule != "scale") && (rule != "kesten"))
        ilike::stop(context.block + ": score_fit's step_rule is scale or kesten.");
      if ((rule == "kesten") && !is_one_of(context.proposal_type, {"nuts"}))
        ilike::stop(context.block + ": score_fit(step_rule = kesten) is for nuts (it reads the acceptance of the tree's last doubling).");
      ScoreFitAdaptor* adaptor = new ScoreFitAdaptor((rule == "kesten") ? NULL : step, arguments.logical("upper"), arguments.logical("centre"),
                                                     arguments.logical("clip"), arguments.real("quantile"), arguments.real("n0"),
                                                     arguments.real("rate"), arguments.real("step_floor"));
      adaptor->set_precondition(arguments.logical("precondition"));
      if (rule == "kesten")
      {
        delete step;
        double target, kappa, constant;
        adaptor_settings(arguments, context, target, kappa, constant);
        if (arguments.logical("step"))
          adaptor->set_kesten_step(target);
      }
      return adaptor; };
    table.push_back(b);
  }
  {
    // (C533, dev/algorithms/mcmc-kernels.md Q4 T3) control variates for
    // minibatch gradients (Baker, Fearnhead, Fox & Nemeth 2019)
    Builtin b;
    b.name = "control_variate";
    b.description = "control variates for subsample = m (needs until = iterations(n)): the centre learnt from the warm-up, "
                    "then each likelihood's minibatch gradient centred there (Baker et al. 2019); centre = start: the chain's "
                    "starting point (e.g. where maximise() ended), with no warm-up";
    b.arguments = {the_variable(),
                   optional("centre", T::String, RecipeValue(std::string("mean")),
                            "mean (the warm-up's mean, with until = iterations(n)) or start (the chain's starting point)")};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = [](const BuiltinArguments &arguments, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      static const AdaptorFit fit = {{"langevin", "adaptive_langevin", "zig_zag", "bps", "boomerang"}, false,
                                     "the proposals ilike::langevin and ilike::adaptive_langevin under unadjusted(…), and the moves ilike::zig_zag "
                                     "and ilike::bps, with subsample = m"};
      check_fit(arguments, context, fit);
      const std::string centre = arguments.string("centre");
      if ((centre != "mean") && (centre != "start"))
        ilike::stop("ilike::control_variate: centre is mean (learnt from the warm-up) or start (the chain's starting point).");
      ControlVariateAdaptor* adaptor = new ControlVariateAdaptor();
      adaptor->set_centre_at_start(centre == "start");
      return adaptor; };
    table.push_back(b);
  }
  {
    // (P, dev/algorithms/optimisation.md) a diagonal mass for Langevin moves,
    // learnt over a warm-up and then fixed
    Builtin b;
    b.name = "precondition";
    b.description = "a diagonal mass for langevin and adaptive_langevin, learnt over the warm-up (needs until = iterations(n)) and then fixed: "
                    "the inverse slope of the gradient on the position, Var(x)/(-Cov(x, g)) (source = gradients: by Stein's identity the "
                    "variance at stationarity, the local curvature before) or the draws' variances (source = draws)";
    b.arguments = {the_variable(),
                   optional("source", T::String, RecipeValue(std::string("gradients")), "gradients (Var(x)/(-Cov(x, g))) or draws (the variances)"),
                   optional("epsilon", T::Real, RecipeValue(1e-12), "the floor of the mass's elements").above(0.0),
                   optional("dense", T::Logical, RecipeValue(false), "a full mass, (-Cov(x, g))^-1 Var(x) (or Var(x) from the draws); "
                                                                     "the diagonal one where it is not positive definite")};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = [](const BuiltinArguments &arguments, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      static const AdaptorFit fit = {{"langevin", "adaptive_langevin"}, false,
                                     "the proposals ilike::langevin (under unadjusted(…) or metropolis_hastings(…)) and ilike::adaptive_langevin"};
      check_fit(arguments, context, fit);
      const std::string source = arguments.string("source");
      if ((source != "gradients") && (source != "draws"))
        ilike::stop("ilike::precondition: source is gradients (the inverse slope of the gradient on the position) or draws (the draws' variances).");
      return new PreconditionAdaptor(source == "gradients", arguments.real("epsilon"), arguments.logical("dense")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "dual_averaging";
    b.description = "the step size of hmc or nuts by dual averaging (Hoffman & Gelman 2014, Algorithms 4-6); needs until = …";
    b.arguments = {the_variable(),
                   optional("target", T::Real, "the target acceptance statistic delta (default 0.8)").between(0.0, 1.0),
                   optional("gamma", T::Real, RecipeValue(0.05), "the shrinkage towards mu = log(10 eps0)").above(0.0),
                   optional("t0", T::Real, RecipeValue(10.0), "stabilises the first iterations").at_least(0.0),
                   optional("kappa", T::Real, RecipeValue(0.75), "the weights of the average of log eps, m^-kappa").between(0.0, 1.0),
                   optional("find_step", T::Logical, RecipeValue(true),
                            "start from FindReasonableEpsilon (Algorithm 4) rather than the step given"),
                   optional("mass", T::String, RecipeValue(std::string("none")),
                            "none, diagonal or dense: also estimate the inverse mass matrix in Stan's windows "
                            "(needs until = iterations(n))")};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = [](const BuiltinArguments &arguments, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      static const AdaptorFit fit = {{"hmc", "nuts", "hug"}, false, "the proposals ilike::hmc, ilike::nuts and ilike::hug"};
      check_fit(arguments, context, fit);
      double target = arguments.given("target") ? arguments.real("target") : 0.8;
      std::string mass = arguments.string("mass");
      if ((mass != "none") && (mass != "diagonal") && (mass != "dense"))
        ilike::stop(context.block + ": dual_averaging's mass is none, diagonal or dense.");
      return new DualAveragingAdaptor(target, arguments.real("gamma"), arguments.real("t0"), arguments.real("kappa"),
                                      arguments.logical("find_step"), mass); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "componentwise_am";
    b.description = "componentwise adaptive scaling (Andrieu & Thoms 2008, Algorithm 5)";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(),
                   adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::COMPONENTWISE_AM, componentwise_fit);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "pc_am";
    b.description = "principal-components adaptation by eigen-decomposition every refresh iterations "
                    "(Andrieu & Thoms 2008, Algorithm 8)";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(),
                   adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::PC_EIGEN, pc_fit);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "online_pc_am";
    b.description = "principal-components adaptation by the online PCA recursion "
                    "(Andrieu & Thoms 2008, Algorithm 8)";
    b.arguments = {the_variable(), adaptor_target(), adaptor_kappa(), adaptor_constant(), adaptor_refresh(),
                   adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = gaussian_adaptor(GaussianAdaptationMethod::PC_ONLINE, pc_fit);
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "acceptance_rate";
    b.description = "adapts a named proposal parameter of a proposal written by the user to a target "
                    "acceptance rate";
    b.arguments = {required("parameter", T::Variable, "the name of the proposal parameter"), adaptor_target(),
                   adaptor_kappa(), adaptor_constant(), adaptor_averaged()};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = [](const BuiltinArguments &a, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      check_fit(a, context, AdaptorFit{{}, true, "proposals written by the user (with proposal_parameters)"});
      double target, kappa, constant;
      adaptor_settings(a, context, target, kappa, constant);
      std::vector<std::string> names(1, a.variable("parameter"));
      VenterGain venter = read_venter(a);
      ProposalParameterAdaptor* adaptor = new ProposalParameterAdaptor(names, target, kappa, constant, a.logical("averaged"));
      adaptor->set_venter(venter);
      return adaptor; };
    add_venter_arguments(b);
    table.push_back(b);
  }
  {
    // (SA (c), C549, dev/algorithms/optimisation.md) the settings of
    // norm_rw, mvnorm_rw, langevin, hmc or nuts tuned along the chain by
    // simultaneous perturbation, for the squared jump per unit of cost
    Builtin b;
    b.name = "spsa";
    b.description = "tunes a proposal's settings (scale of norm_rw, mvnorm_rw, componentwise_rw, pc_rw, langevin and hop; step and steps of hmc; step of nuts) "
                    "for the expected squared jump per unit of cost, by simultaneous perturbation with the chain's own "
                    "iterations as measurements (Spall 1992); no extra evaluations";
    b.arguments = {the_variable(),
                   optional("settings", T::String, RecipeValue(std::string("")),
                            "the settings tuned, written settings = step or settings = [step, steps] (default: scale, or step for hmc and nuts)"),
                   optional("c", T::Real, RecipeValue(0.1), "the perturbation of log tau, c_k = c/(k+1)^c_decay").above(0.0),
                   optional("c_decay", T::Real, RecipeValue(0.101), "the decay of the perturbation (Spall's 0.101)").at_least(0.0),
                   optional("rate", T::Real, RecipeValue(0.05), "a in the gain a/(k+1+offset)^decay").above(0.0),
                   optional("decay", T::Real, RecipeValue(0.602), "the decay of the gain (Spall's 0.602), in (0.5, 1]"),
                   optional("offset", T::Real, RecipeValue(0.0), "offset in the gain").at_least(0.0),
                   optional("repeats", T::Integer, RecipeValue(10.0), "the iterations averaged in each measurement").at_least(1.0),
                   optional("measurements", T::Integer, RecipeValue(2.0), "2 (blocks at log tau +- c Delta) or 1 (one block at + c Delta)").at_least(1.0),
                   optional("criterion", T::String, RecipeValue(std::string("jump")), "what is maximised: jump (the expected squared jump per unit of cost)")};
    b.roles = {R::MCMCAdaptor};
    b.mcmc_adaptor = [](const BuiltinArguments &a, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      const double decay = a.real("decay");
      if ((decay <= 0.5) || (decay > 1.0))
        ilike::stop(context.block + ", spsa: decay is in (0.5, 1], so that the adaptation diminishes (Robbins-Monro).");
      if ((a.integer("measurements") != 1) && (a.integer("measurements") != 2))
        ilike::stop(context.block + ", spsa: measurements is 1 or 2.");
      if (a.string("criterion") != "jump")
        ilike::stop(context.block + ", spsa: criterion is jump (the expected squared jump per unit of cost).");
      std::vector<std::string> settings;
      std::string list = a.string("settings");
      size_t start = 0;
      while (start < list.size())
      {
        size_t end = list.find(',', start);
        if (end == std::string::npos)
          end = list.size();
        if (end > start)
          settings.push_back(list.substr(start, end - start));
        start = end + 1;
      }
      return new SPSAAdaptor(a.variable("variable"), settings, a.real("c"), a.real("c_decay"), a.real("rate"), decay,
                             a.real("offset"), size_t(a.integer("repeats")), size_t(a.integer("measurements"))); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "averaged";
    b.description = "Polyak-Juditsky averaging for a user's adaptation function (adapt_m_proposal, "
                    "adapt_mh_proposal)";
    b.roles = {R::MCMCAdaptor};
    // handled where the adaptor is attached (attach_mcmc_adaptor), since it
    // goes with a user's function, not with a built-in adaptor
    b.mcmc_adaptor = [](const BuiltinArguments &a, const MCMCAdaptorContext &context) -> MCMCAdaptor* {
      std::string prefix = context.block.substr(0, context.block.find("_adaptor"));
      ilike::stop(context.block + ",ilike::averaged() goes with an adapt_" + prefix + "_proposal function; "
                 "for built-in adaptors, give \"averaged\" as an argument (e.g. ilike::scaled_am(theta,averaged)).");
      return nullptr; };
    table.push_back(b);
  }

  // SMC adaptor
  {
    Builtin b;
    b.name = "esjd";
    b.description = "tunes the proposal for each particle from its squared jump distance (Fearnhead & Taylor 2013; "
                    "Buchholz, Chopin & Jacob 2021): scale (norm_rw, mvnorm_rw, componentwise_rw, pc_rw, langevin), step and steps (hmc), step (nuts), "
                    "beta (pcn), delta (pcn_mala), fresh (the correlation of a move with fresh = s.inactive)";
    b.arguments = {the_variable(),
                   optional("scale", T::Vector, "the range of the first multipliers of the step (random walks, langevin)"),
                   optional("step", T::Vector, "the range of the first step sizes (hmc, nuts)"),
                   optional("steps", T::Vector, "the range of the first numbers of leapfrog steps (hmc)"),
                   optional("beta", T::Vector, "the range of the first beta = sqrt(1 - rho^2), in (0, 1] (pcn)"),
                   optional("delta", T::Vector, "the range of the first delta, in (0, 2] (pcn_mala)"),
                   optional("fresh", T::Vector, "the range of the first beta = sqrt(1 - rho^2), in (0, 1], of the fresh "
                                                "points' correlation (a move with fresh = s.inactive)"),
                   optional("a", T::Real, RecipeValue(0.0), "the constant a of the weights a + jump").at_least(0.0),
                   optional("perturb", T::Real, RecipeValue(0.05), "the sd of the multiplicative perturbation (log scale)").above(0.0),
                   optional("metric", T::String, RecipeValue(std::string("diagonal")), "diagonal or full: the particles' variances or covariance"),
                   optional("initial", T::String, RecipeValue(std::string("uniform")), "uniform or log_uniform: the first values of beta, delta and fresh uniform or log-uniform on their ranges")};
    b.roles = {R::SMCAdaptor};
    b.smc_adaptor = [](const BuiltinArguments &a, ProposalKernel *proposal) -> SMCAdaptor* {
      std::string variable = a.variable("variable");
      auto range = [&](const std::string &name) {
        arma::colvec r = a.vector(name);
        if ((r.n_elem != 2) || !(r[0] > 0.0) || !(r[0] <= r[1]))
          ilike::stop("esjd: " + name + " = [lower, upper], with 0 < lower <= upper.");
        return r;
      };
      std::vector<std::string> names;
      std::vector<double> lower, upper;
      std::vector<bool> integer;
      std::vector<double> maximum;
      int cost = -1;
      HMCProposalKernel* hamiltonian = dynamic_cast<HMCProposalKernel*>(proposal);
      PCNLangevinProposalKernel* pcn_mala = dynamic_cast<PCNLangevinProposalKernel*>(proposal);
      PCNProposalKernel* pcn = dynamic_cast<PCNProposalKernel*>(proposal);
      const double none = arma::datum::inf;
      // (C3800) the thermostats derive from langevin's kernel, but have a step of
      // their own and do not read a particle's value: the setting was taken and
      // changed nothing. (With no acceptance step, the jump would also favour
      // steps that are too large.)
      if (dynamic_cast<ThermostatProposalKernel*>(proposal) != NULL)
        ilike::stop("esjd does not tune ilike::sghmc or ilike::adaptive_langevin: with no acceptance step, the largest jumps come from "
                   "steps that are too large. Use smc_adapt = gaussian() to set their mass from the particles.");
      if ((pcn == NULL) && a.given("beta"))
        ilike::stop("esjd: beta = [lower, upper] tunes pcn.");
      if ((pcn_mala == NULL) && a.given("delta"))
        ilike::stop("esjd: delta = [lower, upper] tunes pcn_mala.");
      if ((hamiltonian != NULL) || (pcn != NULL) || (pcn_mala != NULL))
        if (a.given("fresh"))
          ilike::stop("esjd: fresh = [lower, upper] tunes the correlation of a random walk's or langevin's move with fresh = s.inactive.");
      if (hamiltonian != NULL)
      {
        if (a.given("scale"))
          ilike::stop("esjd: hmc and nuts are tuned by step (and steps for hmc), not scale.");
        if (!a.given("step"))
          ilike::stop("esjd: give the range of the step sizes, step = [lower, upper].");
        arma::colvec r = range("step");
        names = {"step", "steps"};
        lower = {r[0], 0.0};
        upper = {r[1], 0.0};
        integer = {false, true};
        if (a.given("steps"))
        {
          arma::colvec s = range("steps");
          lower[1] = std::max(1.0, std::round(s[0]));
          upper[1] = std::max(lower[1], std::round(s[1]));
        }
        else
          lower[1] = upper[1] = double(hamiltonian->get_steps());
        cost = 1; // (a leapfrog step's cost: Buchholz et al.)
        maximum = {none, none};
      }
      else if (pcn_mala != NULL)
      {
        // (C460) pcn_mala (a langevin, so before the langevin case): delta,
        // at most 2 (a = (2 - delta)/(2 + delta) >= 0)
        if (a.given("scale") || a.given("step") || a.given("steps"))
          ilike::stop("esjd: pcn_mala is tuned by delta, delta = [lower, upper].");
        if (!a.given("delta"))
          ilike::stop("esjd: give the range of the first values of pcn_mala's delta, delta = [lower, upper].");
        arma::colvec r = range("delta");
        if (r[1] > 2.0)
          ilike::stop("esjd: delta = [lower, upper] with upper <= 2.");
        names = {"delta"};
        lower = {r[0]};
        upper = {r[1]};
        integer = {false};
        maximum = {2.0};
      }
      else if (pcn != NULL)
      {
        // (C460) pcn: beta = sqrt(1 - rho^2), at most 1 (rho = 0, a draw
        // from the reference); on the log scale, so values of rho near 1
        // (beta near 0) are reached as easily as small ones
        if (a.given("scale") || a.given("step") || a.given("steps"))
          ilike::stop("esjd: pcn is tuned by beta = sqrt(1 - rho^2), beta = [lower, upper].");
        if (!a.given("beta"))
          ilike::stop("esjd: give the range of the first values of pcn's beta = sqrt(1 - rho^2), beta = [lower, upper].");
        arma::colvec r = range("beta");
        if (r[1] > 1.0)
          ilike::stop("esjd: beta = [lower, upper] with upper <= 1.");
        names = {"beta"};
        lower = {r[0]};
        upper = {r[1]};
        integer = {false};
        maximum = {1.0};
        // on a block of a subspace pcn moves theta itself (no
        // transform): the jump is theta's
        if (pcn->is_on_subspace())
          variable = pcn->get_moved_variable();
      }
      else if ((dynamic_cast<GaussianRandomWalkProposalKernel*>(proposal) != NULL) ||
               (dynamic_cast<LangevinProposalKernel*>(proposal) != NULL))
      {
        if (a.given("step") || a.given("steps"))
          ilike::stop("esjd: random walks and langevin are tuned by scale (a multiplier of the step).");
        if (!a.given("scale") && !a.given("fresh"))
          ilike::stop("esjd: give the range of the first multipliers of the step, scale = [lower, upper].");
        // (C460) fresh alone: the step's multiplier fixed at 1 (value 0 is
        // always the kernel's multiplier)
        arma::colvec r = a.given("scale") ? range("scale") : arma::colvec({1.0, 1.0});
        names = {"scale"};
        lower = {r[0]};
        upper = {r[1]};
        integer = {false};
        maximum = {none};
      }
      else
        ilike::stop("esjd is available for ilike::norm_rw, ilike::mvnorm_rw, ilike::componentwise_rw, ilike::pc_rw, ilike::langevin, ilike::hmc, ilike::nuts, "
                   "ilike::pcn and ilike::pcn_mala.");
      bool model_scale = false;
      if (a.given("fresh"))
      {
        // (C460) the correlated pseudo-marginal's beta = sqrt(1 - rho^2),
        // scored by the jump of every point (active and inactive parts) on
        // the model's scale: the points' inactive parts are the method's
        // output, so their movement counts, as the active part's
        if (!proposal->has_fresh_inactive())
          ilike::stop("esjd: fresh = [lower, upper] tunes the correlation of a move with fresh = s.inactive.");
        arma::colvec r = range("fresh");
        if (r[1] > 1.0)
          ilike::stop("esjd: fresh = [lower, upper] with upper <= 1.");
        names.push_back("fresh");
        lower.push_back(r[0]);
        upper.push_back(r[1]);
        integer.push_back(false);
        maximum.push_back(1.0);
        proposal->set_fresh_tuning_index(int(names.size()) - 1);
        variable = proposal->fresh_variable();
        model_scale = true;
      }
      std::string metric = a.string("metric");
      if ((metric != "diagonal") && (metric != "full"))
        ilike::stop("esjd: metric is \"diagonal\" or \"full\".");
      ESJDAdaptor* adaptor = new ESJDAdaptor(variable, names, lower, upper, integer, a.real("a"), a.real("perturb"), metric == "full", cost);
      adaptor->set_maximum(maximum);
      if (model_scale)
        adaptor->measure_on_model_scale();
      std::string initial = a.string("initial");
      if ((initial != "uniform") && (initial != "log_uniform"))
        ilike::stop("esjd: initial is \"uniform\" or \"log_uniform\".");
      if (initial == "log_uniform")
      {
        // (beta, delta and fresh only: a random walk's scale and hmc's step
        // and steps start uniform, as without initial)
        std::vector<bool> which;
        for (const std::string &name : names)
          which.push_back((name == "beta") || (name == "delta") || (name == "fresh"));
        adaptor->start_log_uniform(which);
      }
      return adaptor; };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "pretune";
    b.description = "tunes hmc's step and steps for each particle from trial moves before each SMC move "
                    "(Buchholz, Chopin & Jacob 2021, pre-tuning)";
    b.arguments = {the_variable(),
                   optional("max_step", T::Real, "the first upper limit eps* of the trial steps (default: twice hmc's step)").above(0.0),
                   optional("max_steps", T::Integer, RecipeValue(100.0), "the first upper limit L_max of the trial numbers of steps").at_least(1.0),
                   optional("target", T::Real, RecipeValue(0.9), "the acceptance rate that sets eps*").between(0.0, 1.0),
                   optional("metric", T::String, RecipeValue(std::string("diagonal")), "diagonal or full: the particles' variances or covariance"),
                   optional("raise_share", T::Real, RecipeValue(0.5), "L_max is raised when more than this share of the chosen L ...").between(0.0, 1.0),
                   optional("raise_above", T::Real, RecipeValue(0.8), "... are above this fraction of L_max").between(0.0, 1.0),
                   optional("lower_share", T::Real, RecipeValue(0.9), "L_max is lowered when more than this share of the chosen L ...").between(0.0, 1.0),
                   optional("lower_below", T::Real, RecipeValue(0.5), "... are below this fraction of L_max").between(0.0, 1.0),
                   optional("steps_change", T::Integer, RecipeValue(5.0), "how much L_max is raised or lowered (0: fixed)").at_least(0.0)};
    b.roles = {R::SMCAdaptor};
    b.smc_adaptor = [](const BuiltinArguments &a, ProposalKernel *proposal) -> SMCAdaptor* {
      HMCProposalKernel* hamiltonian = dynamic_cast<HMCProposalKernel*>(proposal);
      if (hamiltonian == NULL)
        ilike::stop("pretune is available for ilike::hmc (in metropolis_hastings).");
      // (C498) its regression of the energy error on the step is leapfrog's
      if (hamiltonian->get_bounce())
        ilike::stop("pretune is available for ilike::hmc, not ilike::hug: its rule for the step is made for leapfrog steps; tune hug's step with esjd(step = [lower, upper]).");
      std::string metric = a.string("metric");
      if ((metric != "diagonal") && (metric != "full"))
        ilike::stop("pretune: metric is \"diagonal\" or \"full\".");
      double max_step = a.given("max_step") ? a.real("max_step") : 2.0*hamiltonian->step_size();
      return new PretuneAdaptor(a.variable("variable"), max_step, size_t(a.integer("max_steps")), a.real("target"),
                                metric == "full", a.real("raise_share"), a.real("raise_above"), a.real("lower_share"),
                                a.real("lower_below"), size_t(a.integer("steps_change"))); };
    table.push_back(b);
  }
  {
    // (dev/algorithms/active-subspaces.md R2b) the low-rank-plus-prior
    // preconditioner, from a declared subspace
    Builtin b;
    b.name = "low_rank";
    b.description = "sets the proposal's covariance (hmc: its mass) to A S_a A' + the prior's scale on the other directions, "
                    "from a subspace of the algorithm, before each move";
    b.arguments = {the_variable(),
                   required("subspace", T::Variable, "the subspace (subspace s = active_subspace(theta, …))"),
                   optional("sd", T::Real, "the prior's standard deviation on the other directions (default: from theta's Gaussian prior)").above(0.0)};
    b.roles = {R::SMCAdaptor};
    b.smc_adaptor = [](const BuiltinArguments &a, ProposalKernel *proposal) -> SMCAdaptor* {
      std::string variable = a.variable("variable");
      if (proposal->uses_local_metric()) // (C504)
        ilike::stop("smc_adaptor,ilike::low_rank: the proposal's metric is local (metric = hessian or hierarchical), so it has no covariance to set.");
      if (proposal->get_gaussian_proposal_info(variable) == NULL)
        ilike::stop("smc_adaptor,ilike::low_rank: the proposal has no covariance to set for " + variable + " (langevin, hmc, mvnorm_rw).");
      return new LowRankSMCAdaptor(find_building_subspace(a.variable("subspace")), variable, a.given("sd") ? a.real("sd") : -1.0);
    };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "gaussian";
    b.description = "sets the proposal's covariance (and a mirror's centre, a principal-components "
                    "proposal's directions) from the weighted particles before each move";
    b.arguments = {the_variable(),
                   optional("c", T::Real, "with c, the scale is set to c^2/d (c^2 for componentwise and "
                                          "principal-components proposals; for hmc and nuts the step to c/sqrt(d))").above(0.0),
                   optional("step_scale", T::Real, "hmc and nuts only: the step is set to step_scale d^(-1/4), "
                                                   "HMC's optimal scaling with the dimension").above(0.0)};
    b.roles = {R::SMCAdaptor};
    b.smc_adaptor = [](const BuiltinArguments &a, ProposalKernel *proposal) -> SMCAdaptor* {
      std::string variable = a.variable("variable");
      double constant = a.given("c") ? a.real("c") : -1.0;
      // (C504) a local metric has no global covariance to set ((C3880) nor
      // has langevin's; but gaussian(c) sets its scale, which it does use)
      if (proposal->uses_local_metric() && !(a.given("c") && (dynamic_cast<LangevinProposalKernel*>(proposal) != NULL) &&
                                             (dynamic_cast<HopProposalKernel*>(proposal) == NULL)))
        ilike::stop(std::string("smc_adaptor,ilike::gaussian: the proposal's metric is local (metric = hessian, hierarchical or expanded_mean), so it has no covariance "
                               "to set from the particles") + ((dynamic_cast<LangevinProposalKernel*>(proposal) != NULL) &&
                                                              (dynamic_cast<HopProposalKernel*>(proposal) == NULL) ? "; gaussian(c) sets its scale, to c^2/d." : "."));
      // (C500) hop's scale is lambda^2, which does not follow c^2/d
      if (a.given("c") && (dynamic_cast<HopProposalKernel*>(proposal) != NULL))
        ilike::stop("smc_adaptor,ilike::gaussian: c sets a random walk's scale; hop's lambda is tuned with esjd(scale = [lower, upper]) (gaussian() sets its cov).");
      // (C460) pcn_mala keeps its reference covariance: langevin's, which
      // gaussian() would set, is not used
      if (dynamic_cast<PCNLangevinProposalKernel*>(proposal) != NULL)
        ilike::stop("smc_adaptor,ilike::gaussian: pcn_mala's covariance is its reference Gaussian's; tune its delta with esjd(delta = [lower, upper]).");
      if (proposal->get_gaussian_proposal_info(variable) == NULL)
        ilike::stop("smc_adaptor,ilike::gaussian: the proposal has no Gaussian covariance "
                   "for " + variable + " (available for ilike::norm_rw, ilike::mvnorm_rw, "
                   "ilike::componentwise_rw, ilike::pc_rw, ilike::mirror, ilike::langevin, "
                   "ilike::barker, ilike::hmc, ilike::nuts, ilike::hug, ilike::hop, and the independent proposals ilike::norm and ilike::mvnorm).");
      // (C497) step_scale: hmc's and nuts's step, eps = step_scale d^(-1/4)
      double step_scale = -1.0;
      if (a.given("step_scale"))
      {
        if ((proposal == NULL) || (typeid(*proposal) != typeid(HMCProposalKernel)) ||
            dynamic_cast<HMCProposalKernel*>(proposal)->get_bounce())
          ilike::stop("smc_adaptor,ilike::gaussian: step_scale sets the step of ilike::hmc and ilike::nuts only; for other proposals use c.");
        if (a.given("c"))
          ilike::stop("smc_adaptor,ilike::gaussian: give c or step_scale, not both (for hmc and nuts, step_scale gives the step step_scale d^(-1/4)).");
        step_scale = a.real("step_scale");
      }
      return new GaussianSMCAdaptor(variable, constant, step_scale); };
    table.push_back(b);
  }

  // MCMC terminations
  {
    Builtin b;
    b.name = "iterations";
    b.description = "a fixed number of iterations";
    b.arguments = {required("n", T::Integer, "the number of iterations").at_least(0.0)};
    b.roles = {R::MCMCTermination};
    b.mcmc_termination = [](const BuiltinArguments &a) -> MCMCTermination* {
      return new IterationsMCMCTermination(size_t(a.integer("n"))); };
    table.push_back(b);
  }
  {
    // (O4, C551) for optimiser moves: stop when every optimiser's last gradient is small
    Builtin b;
    b.name = "converged";
    b.description = "for optimiser moves (sgd, adam, newton): stop when the norm of each optimiser's last gradient is below "
                    "gradient, or at max_iterations";
    b.arguments = {optional("gradient", T::Real, RecipeValue(1e-8), "the tolerance on the gradient's norm").above(0.0),
                   optional("max_iterations", T::Integer, RecipeValue(10000.0), "the largest number of iterations").at_least(1.0)};
    b.roles = {R::MCMCTermination};
    b.mcmc_termination = [](const BuiltinArguments &a) -> MCMCTermination* {
      return new ConvergedMCMCTermination(a.real("gradient"), size_t(a.integer("max_iterations"))); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "adaptive_iterations";
    b.description = "in SMC, each step's number of iterations from the particles' acceptance rate p in one "
                    "pilot iteration: ceil(log c / log(1 - p)), so each particle moves with probability about "
                    "1 - c (South, Pettitt & Drovandi 2019)";
    b.arguments = {optional("c", T::Real, RecipeValue(0.2), "the probability of a particle not moving"),
                   optional("max", T::Integer, RecipeValue(100.0), "the largest number of iterations").at_least(1.0)};
    b.roles = {R::MCMCTermination};
    b.mcmc_termination = [](const BuiltinArguments &a) -> MCMCTermination* {
      return new AdaptiveIterationsMCMCTermination(a.real("c"), size_t(a.integer("max"))); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "se";
    b.description = "stop when the Monte Carlo standard error is below a threshold (not written yet)";
    b.arguments = {required("threshold", T::Real, "the threshold"),
                   optional("max_iterations", T::Integer, "the maximum number of iterations").at_least(0.0)};
    b.roles = {R::MCMCTermination};
    // SEMCMCTermination::terminate() ignores its threshold and stops only at
    // the maximum number of iterations, so refuse it until the rule is written.
    b.mcmc_termination = [](const BuiltinArguments &a) -> MCMCTermination* {
      ilike::stop("MCMC termination ilike::se is not written yet: use ilike::iterations.");
      return nullptr; };
    table.push_back(b);
  }

  // SMC: adaptive resampling and adaptive targets (criteria)
  {
    Builtin b;
    b.name = "ess";
    // (C3370) not for the next target: it counts the unevenness that the
    // weights had before the step (see target_ess_refusal)
    b.description = "effective sample size: resample when the ESS falls below proportion times the number "
                    "of particles";
    b.arguments = {required("proportion", T::Real, "the proportion of the number of particles")};
    b.roles = {R::AdaptiveResampling};
    b.smc_criterion = [](const BuiltinArguments &a, size_t number_of_particles) -> SMCCriterion* {
      return new ESSSMCCriterion(a.real("proportion") * double(number_of_particles)); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "cess";
    b.description = "conditional effective sample size: choose the next target so that the CESS is "
                    "proportion times the number of particles";
    b.arguments = {required("proportion", T::Real, "the proportion of the number of particles")};
    b.roles = {R::AdaptiveTarget};
    b.smc_criterion = [](const BuiltinArguments &a, size_t number_of_particles) -> SMCCriterion* {
      return new CESSSMCCriterion(a.real("proportion") * double(number_of_particles)); };
    table.push_back(b);
  }
  {
    // (dev/algorithms/smc.md P7, stage 2) the Pareto k-hat of the weights
    Builtin b;
    b.name = "khat";
    b.description = "Pareto k-hat: the shape of a generalised Pareto distribution fitted to the largest weights. "
                    "Resample when that of the weights exceeds the threshold (adaptive_resampling), or choose the "
                    "next target so that that of the step's incremental weights, each particle counted by its "
                    "weight before the step as in the CESS, is the threshold (adaptive_target). Weights with k-hat above 0.7 give unreliable "
                    "estimates (Vehtari et al. 2024)";
    b.arguments = {optional("threshold", T::Real, RecipeValue(0.7), "the largest k-hat allowed")};
    b.roles = {R::AdaptiveResampling, R::AdaptiveTarget};
    b.smc_criterion = [](const BuiltinArguments &a, size_t number_of_particles) -> SMCCriterion* {
      if (number_of_particles < 25)
        ilike::stop("khat(...) needs at least 25 particles: k-hat is fitted to the largest fifth of the weights, "
                   "and needs at least 5 of them (" + std::to_string(number_of_particles) + " particles given).");
      return new KhatSMCCriterion(a.real("threshold"), a.role() == R::AdaptiveTarget); };
    table.push_back(b);
  }
  {
    // (DA4, abc.md) unique(U): U distinct particles after resampling
    Builtin b;
    b.name = "unique";
    b.description = "choose the next target so that the step's resampling keeps the given number of distinct particles "
                    "(predicted exactly, from the uniforms the resampling will use)";
    b.arguments = {required("particles", T::Real, "the number of distinct particles to keep")};
    b.roles = {R::AdaptiveTarget};
    b.smc_criterion = [](const BuiltinArguments &a, size_t number_of_particles) -> SMCCriterion* {
      const double U = a.real("particles");
      if ((U < 1.0) || (U > double(number_of_particles)) || (U != std::floor(U)))
        ilike::stop("unique(U): U is a whole number of particles from 1 to the number of particles (" +
                   std::to_string(number_of_particles) + ").");
      return new UniqueSMCCriterion(U); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "positive";
    b.description = "no adaptation: the next target is the next value of the schedule (the default when none is given)";
    b.roles = {R::AdaptiveTarget};
    b.smc_criterion = [](const BuiltinArguments &a, size_t number_of_particles) -> SMCCriterion* {
      return new PositiveSMCCriterion(); };
    table.push_back(b);
  }

  // SMC terminations
  {
    // (NS) nested sampling's stopping rule: the estimated remaining share of
    // the evidence, R_t/(R_t + Z so far), at most epsilon
    Builtin b;
    b.name = "remaining";
    b.description = "stop nested sampling when the estimated share of the evidence still to come is at most epsilon";
    b.arguments = {required("epsilon", T::Real, "the share").at_least(0.0)};
    b.roles = {R::SMCTermination};
    b.smc_termination = [](const BuiltinArguments &a) -> SMCTermination* {
      return new StableSMCTermination(1, a.real("epsilon")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "stable";
    b.description = "stop when the absolute value of the algorithm's termination score is at most "
                    "threshold for consecutive iterations in a row";
    b.arguments = {required("threshold", T::Real, "the threshold"),
                   required("consecutive", T::Integer, "the number of iterations in a row").at_least(1.0)};
    b.roles = {R::SMCTermination};
    b.smc_termination = [](const BuiltinArguments &a) -> SMCTermination* {
      // the constructor takes (number in a row, threshold)
      return new StableSMCTermination(size_t(a.integer("consecutive")), a.real("threshold")); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "always";
    b.description = "stop at the first check";
    b.roles = {R::SMCTermination};
    b.smc_termination = [](const BuiltinArguments &a) -> SMCTermination* {
      return new AlwaysSMCTermination(); };
    table.push_back(b);
  }

  // ensemble Kalman shifters
  {
    Builtin b;
    b.name = "stochastic";
    b.description = "stochastic (perturbed observations) ensemble shift";
    b.roles = {R::EnKShifter};
    b.enk_shifter = [](const BuiltinArguments &a) -> EnsembleShifter* { return new StochasticEnsembleShifter(); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "sqrt";
    b.description = "square-root ensemble shift";
    b.roles = {R::EnKShifter};
    b.enk_shifter = [](const BuiltinArguments &a) -> EnsembleShifter* { return new SquareRootEnsembleShifter(); };
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "adjustment";
    b.description = "adjustment ensemble shift";
    b.roles = {R::EnKShifter};
    b.enk_shifter = [](const BuiltinArguments &a) -> EnsembleShifter* { return new AdjustmentEnsembleShifter(); };
    table.push_back(b);
  }

  // SMC sequences (the schedules are values: evaluated by the R binding,
  // which runs R expressions such as seq(0, 1, length.out = 11))
  {
    Builtin b;
    b.name = "annealing";
    b.description = "anneal the factors with a power variable along a schedule from 0 to 1 (beyond 1 for optimisation)";
    b.arguments = {required("variable", T::Variable, "the name of the power: any name that is not a variable of the model"),
                   required("schedule", T::Vector, "the powers"),
                   optional("factors", T::Vector, "the factors (numbered from 1) raised to the power (default: all)"),
                   optional("steps", T::Integer, "n powers added between the schedule's points: equally spaced up to 1, "
                                                 "geometrically above 1 (G)").at_least(1.0)};
    b.roles = {R::SMCSequence, R::EnKSequence};
    table.push_back(b);
  }
  {
    // (X, dev/algorithms/optimisation.md) the cross-entropy method as SMC on
    // level sets: the targets p(theta) 1{l(theta) >= gamma}, gamma rising
    // (with target = cess(rho): the elite fraction rho survives each step)
    Builtin b;
    b.name = "level_set";
    b.description = "the level sets of the objective, p(theta) 1{l(theta) >= gamma} with gamma rising along the schedule "
                    "(the cross-entropy method as SMC: target = cess(rho) keeps the elite fraction rho at each step)";
    b.arguments = {required("variable", T::Variable, "the name of the level"),
                   optional("schedule", T::Vector, RecipeValue(std::vector<double>{-1e6, 1e6}),
                            "the range of the level (finite; default [-1e6, 1e6])")};
    b.roles = {R::SMCSequence};
    table.push_back(b);
  }
  {
    // (NS, dev/algorithms/smc.md V4) nested sampling as SMC (arXiv-1805.03924):
    // the level sets of the likelihood under the prior, with the dropped
    // particles kept as a weighted posterior sample and the evidence estimated
    Builtin b;
    b.name = "nested_sampling";
    b.description = "nested sampling as SMC: the prior restricted to L(theta) > gamma, gamma rising (adaptive with target = cess(alpha); "
                    "a schedule of levels and no target: NS-SMC); returns the evidence and a weighted posterior sample";
    b.arguments = {required("variable", T::Variable, "the name of the level"),
                   optional("schedule", T::Vector, RecipeValue(std::vector<double>{-1e6, 1e6}),
                            "the range of the level (adaptive) or the levels (fixed)")};
    b.roles = {R::SMCSequence};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "tempering";
    b.description = "as annealing";
    b.arguments = {required("variable", T::Variable, "the name of the power: any name that is not a variable of the model"),
                   required("schedule", T::Vector, "the powers"),
                   optional("factors", T::Vector, "the factors (numbered from 1) raised to the power (default: all)"),
                   optional("steps", T::Integer, "as annealing's steps").at_least(1.0)};
    b.roles = {R::SMCSequence};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "parameter";
    b.description = "a sequence of values of a parameter of the target (e.g. an ABC tolerance)";
    b.arguments = {required("variable", T::Variable, "the name of the parameter"),
                   required("schedule", T::Vector, "the values"),
                   optional("factors", T::Vector, "the factors (numbered from 1) that depend on the parameter "
                                                  "(default: all)")};
    b.roles = {R::SMCSequence};
    table.push_back(b);
  }

  {
    Builtin b;
    b.name = "data";
    b.description = "data tempering: the data points of factors written as model statements enter along a schedule of "
                    "fractions from 0 to 1, each annealed in";
    b.arguments = {required("variable", T::Variable, "the name of the fraction of the data"),
                   required("schedule", T::Vector, "the fractions"),
                   optional("factors", T::Vector, "the factors (numbered from 1) whose data points enter (default: all "
                                                  "the likelihood factors)"),
                   optional("order", T::String, RecipeValue(std::string("random")),
                            "the order in which the data points enter: random (fixed by the seed) or given"),
                   optional("anneal", T::Logical, RecipeValue(true),
                            "anneal each data point in (else add whole data points)")};
    b.roles = {R::SMCSequence};
    table.push_back(b);
  }

  // simulation-based likelihoods (bound only: built in recipe_factors.cpp)
  {
    auto points = [] { return required("number_of_points", T::Integer, "the number of simulations per evaluation").at_least(0.0); };
    auto tolerance_variable = [] { return required("tolerance_variable", T::Variable,
                                                   "the name of the tolerance (an SMC sequence on it makes it adaptive)"); };
    auto store = [] { return optional("store_output", T::Logical, RecipeValue(false), "store the simulations"); };
    auto scale_variable = [] { return optional("scale_variable", T::Variable, "the name of a variable holding the scale of the summaries"); };
    auto scale = [] { return optional("scale", T::Vector, "the scale of the summaries"); };
    auto parallel = [] { return optional("parallel", T::Logical, RecipeValue(false), "simulate in parallel"); };
    auto grain = [](double g) { return optional("grain_size", T::Integer, RecipeValue(g), "simulations per parallel task").at_least(0.0); };

    Builtin b;
    b.roles = {R::SBILikelihood};
    b.name = "euclidean_uniform_abc";
    b.description = "ABC likelihood with a uniform kernel on the Euclidean distance between summaries";
    b.arguments = {points(), tolerance_variable(), required("tolerance", T::Real, "the tolerance (if not adaptive)"),
                   store(), scale_variable(), scale(), parallel(), grain(100000)};
    table.push_back(b);

    b.name = "gaussian_abc";
    b.description = "ABC likelihood with a Gaussian kernel";
    table.push_back(b);

    b.name = "lp_uniform_abc";
    b.description = "ABC likelihood with a uniform kernel on the L^p distance between summaries";
    b.arguments = {points(), tolerance_variable(), required("tolerance", T::Real, "the tolerance (if not adaptive)"),
                   required("p", T::Real, "the power of the L^p distance"),
                   store(), scale_variable(), scale(), parallel(), grain(100000)};
    table.push_back(b);

    b.name = "ienki_abc";
    b.description = "ABC by iterative ensemble Kalman inversion (epsilon = 0 with estimator product, gaussian or "
                    "unbiased_gaussian: synthetic likelihood)";
    b.arguments = {points(), optional("estimator_type", T::Integer, "the estimator as a number (0-4; or give estimator)").at_least(0.0),
                   tolerance_variable(), required("epsilon", T::Real, "the tolerance"),
                   required("shifter", T::String, "the ensemble shifter: stochastic, sqrt or adjustment"),
                   required("number_of_targets", T::Integer, "the number of intermediate targets").at_least(1.0),
                   optional("significance_level", T::Real, RecipeValue(1.0), "the significance level"),
                   optional("lag", T::Integer, RecipeValue(0.0), "the lag").at_least(0.0),
                   scale_variable(), scale(),
                   optional("on_summary", T::Logical, RecipeValue(true), "work on the summaries"),
                   parallel(), grain(64),
                   optional("estimator", T::String, "the estimator: product, gaussian, unbiased_gaussian, path or corrected_path "
                            "(estimator_type 0-4)")};
    table.push_back(b);

    b.name = "sl";
    b.description = "synthetic likelihood";
    b.arguments = {points(), optional("unbiased", T::Logical, RecipeValue(false), "use the unbiased estimator"),
                   store(), parallel(), grain(100000)};
    table.push_back(b);

    // (GB7, dev/algorithms/generalised-bayes.md GB-8) ABC on a discrepancy
    // between whole data sets (built in recipe_factors.cpp)
    auto lags = [] { return optional("lags", T::Vector,
                                     "a delay embedding: row t of the data becomes (x_t, x_{t - l} for each lag l), e.g. [0, 1, 2]"); };
    auto abc_kernel = [] { return optional("kernel", T::String, RecipeValue(std::string("uniform")),
                                           "the kernel of the discrepancy: uniform (D <= epsilon) or gaussian"); };
    b.name = "wasserstein_abc";
    b.description = "ABC with the Wasserstein distance between the simulated and observed data sets (their rows as points)";
    b.arguments = {points(), tolerance_variable(), required("tolerance", T::Real, "the tolerance (if not adaptive)"),
                   optional("p", T::Real, RecipeValue(1.0), "the order of the Wasserstein distance").at_least(1.0),
                   optional("method", T::String, RecipeValue(std::string("exact")),
                            "exact (the optimal assignment), sort (one dimension), hilbert (along a Hilbert curve) or swapping (hilbert improved by swaps)"),
                   lags(),
                   optional("curve", T::Real, "curve matching: lambda, adding lambda |t - s| to the cost between rows t and s").at_least(0.0),
                   abc_kernel(), store(), parallel(), grain(100000)};
    table.push_back(b);

    b.name = "mmd_abc";
    b.description = "ABC with the maximum mean discrepancy (Gaussian kernel) between the simulated and observed data sets";
    b.arguments = {points(), tolerance_variable(), required("tolerance", T::Real, "the tolerance (if not adaptive)"),
                   optional("bandwidth", T::Real, "the Gaussian kernel's bandwidth (default: the median distance between observations)").at_least(0.0),
                   lags(), abc_kernel(), store(), parallel(), grain(100000)};
    table.push_back(b);

    // (GB1, dev/algorithms/generalised-bayes.md) scoring rules: the factor is
    // exp(-rate * loss), the loss estimated from the simulations (built in
    // recipe_factors.cpp; rate is given to sbi(…) and passed here by the language)
    auto rate = [] { return optional("rate", T::Real, RecipeValue(1.0),
                                     "the learning rate w: the factor is exp(-w * loss), the loss summed over the observations").at_least(0.0); };
    auto bandwidth = [] { return optional("bandwidth", T::Real,
                                          "the Gaussian kernel's bandwidth (default: the median distance between observations)").at_least(0.0); };
    b.name = "energy_score";
    b.description = "generalised Bayes with the energy score, estimated without bias from the simulations (one observation each)";
    b.arguments = {points(), optional("beta", T::Real, RecipeValue(1.0), "the power of the distances, in (0, 2]").between(0.0, 2.0, false),
                   rate(), store(), parallel(), grain(100000)};
    table.push_back(b);

    b.name = "kernel_score";
    b.description = "generalised Bayes with the kernel score (Gaussian kernel), estimated without bias from the simulations (one observation each)";
    b.arguments = {points(), bandwidth(), rate(), store(), parallel(), grain(100000)};
    table.push_back(b);

    b.name = "mmd";
    b.description = "generalised Bayes with the loss n times the squared maximum mean discrepancy (Gaussian kernel) between the "
                    "simulations (one observation each) and the observations";
    b.arguments = {points(), bandwidth(),
                   optional("statistic", T::String, RecipeValue(std::string("u")),
                            "the estimate of the squared MMD: u (unbiased, the default) or v (including the diagonal terms)"),
                   rate(), store(), parallel(), grain(100000)};
    table.push_back(b);
  }

  // algorithmic likelihoods: a filter run on an inner model file (bound only)
  {
    auto model = [] { return required("model", T::String, "the inner model file"); };
    auto parallel = [] { return optional("parallel", T::Logical, RecipeValue(false), "run in parallel"); };
    Builtin b;
    b.roles = {R::AlgorithmicLikelihood};
    b.name = "kf";
    b.description = "Kalman filter on a linear-Gaussian inner model";
    b.arguments = {model(), optional("iterations_to_store", T::Integer, RecipeValue(0.0), "filter iterations stored").at_least(0.0),
                   // (C276) off by default
                   optional("steady_state", T::Real, RecipeValue(0.0),
                            "freeze the covariances once the predicted covariance changes by at most this (relative) between steps; 0: never").at_least(0.0)};
    table.push_back(b);

    // (FS1, dev/algorithms/state-space.md FS) the forward algorithm: the
    // exact likelihood of an inner model whose state takes the values 1..K
    b.name = "forward";
    b.description = "forward algorithm: the exact likelihood of an inner model whose state takes finitely many values";
    b.arguments = {model(), optional("states", T::Integer, RecipeValue(0.0),
                                     "the number of values of the state (1 to K); 0: the size of the transition's matrix").at_least(0.0),
                   // (FS2)
                   optional("path", T::String, RecipeValue(), "MCMC: the variable sample_path(x) draws exactly (the inner state, one row per time)")};
    table.push_back(b);

    b.name = "enkf";
    b.description = "ensemble Kalman filter on an inner model";
    b.arguments = {model(), required("ensemble_members", T::Integer, "the number of ensemble members").at_least(0.0),
                   required("shifter", T::String, "the ensemble shifter: stochastic, sqrt or adjustment"),
                   optional("iterations_to_store", T::Integer, RecipeValue(0.0), "filter iterations stored").at_least(0.0),
                   parallel(),
                   optional("grain_size", T::Integer, RecipeValue(64.0), "members per parallel task").at_least(0.0),
                   // (dev/plan.md 3.21 (c2'''), C267) set by increase = exchange(below, multiply, max)
                   optional("exchange_below", T::Real, RecipeValue(),
                            "SMC^2: exchange for more members when the acceptance rate is below this").at_least(0.0),
                   optional("exchange_multiply", T::Real, RecipeValue(2.0), "SMC^2: the factor by which an exchange multiplies the members").at_least(1.0),
                   optional("exchange_max", T::Integer, RecipeValue(), "SMC^2: the largest number of members after an exchange").at_least(1.0),
                   // (dev/plan.md 3.22 U9 R3b) correlated pseudo-marginal MCMC
                   optional("correlated", T::Logical, RecipeValue(false),
                            "MCMC: each member's random numbers from its own seed, and a proposal keeping all but refresh members' (correlated estimates)"),
                   optional("refresh", T::Integer, RecipeValue(1.0), "MCMC with correlated = true: the number of members whose random numbers a proposal replaces").at_least(1.0),
                   // (C306) set by correlated = crank_nicolson(sd = s)
                   optional("crank_nicolson_sd", T::Real, RecipeValue(), "MCMC: the Crank-Nicolson step on the members' standard normals").at_least(0.0),
                   // (dev/algorithms/kalman.md QM-5)
                   optional("estimator", T::String, RecipeValue(std::string("gaussian")),
                            "each observation's density: gaussian (the Gaussian density with the ensemble's mean and covariance) or "
                            "unbiased_gaussian (its unbiased estimate, which needs more members than the measurement's size plus 3)"),
                   // (dev/algorithms/kalman.md QM-4) random_numbers = rqmc, or
                   // rqmc(scramble = …), which sets rqmc_scramble
                   optional("random_numbers", T::String, RecipeValue(std::string("independent")),
                            "the members' random numbers: independent, or rqmc (randomised quasi-Monte Carlo: at each step the members' "
                            "standard normals from a scrambled Sobol' point set)"),
                   optional("rqmc_scramble", T::String, RecipeValue(std::string("owen")),
                            "random_numbers = rqmc(scramble = …): owen (nested uniform scrambling) or shift (a random digital shift)"),
                   // (dev/algorithms/kalman.md QM-12) data through a latent Gaussian observation
                   optional("latent_draws", T::Integer, RecipeValue(100.0),
                            "data whose density reads a latent Gaussian observation (the measurement factor's data): the draws of it that "
                            "estimate each step's density").at_least(1.0),
                   optional("sweeps", T::Integer, RecipeValue(5.0),
                            "data whose density reads a latent Gaussian observation: the Gibbs sweeps of each update (pseudo-observation, then state)").at_least(1.0),
                   optional("latent_random_numbers", T::String, RecipeValue(std::string("rqmc")),
                            "data whose density reads a latent Gaussian observation: the draws that estimate each step's density, rqmc "
                            "(randomised quasi-Monte Carlo points, the default) or independent"),
                   // (dev/algorithms/kalman.md QM-13) set by path = x
                   optional("path", T::String, RecipeValue(), "MCMC: the state variable whose smoothed paths each run keeps (the ensemble Kalman smoother), for sample_path(x)"),
                   optional("lag", T::Integer, RecipeValue(0.0), "with path = x: the smoother updates only the last lag times at each step (0: all)").at_least(0.0)};
    table.push_back(b);

    b.name = "pf";
    b.description = "particle filter on an inner model";
    b.arguments = {model(), required("particles", T::Integer, "the number of particles").at_least(0.0),
                   optional("iterations_to_store", T::Integer, RecipeValue(1.0),
                            "generations stored for each outer point (1: the final one)").at_least(0.0),
                   parallel(),
                   optional("grain_size", T::Integer, RecipeValue(64.0), "particles per parallel task").at_least(0.0),
                   // (dev/plan.md 3.21 (c2''), F2) set by increase = exchange(below, multiply, max)
                   optional("exchange_below", T::Real, RecipeValue(),
                            "SMC^2: exchange for more particles when the acceptance rate is below this").at_least(0.0),
                   optional("exchange_multiply", T::Real, RecipeValue(2.0), "SMC^2: the factor by which an exchange multiplies the particles").at_least(1.0),
                   optional("exchange_max", T::Integer, RecipeValue(), "SMC^2: the largest number of particles after an exchange").at_least(1.0),
                   // (dev/plan.md 3.22 U9 R3c, C307) set by correlated = crank_nicolson(sd = s)
                   optional("correlated", T::Logical, RecipeValue(false), "MCMC: correlated estimates (correlated = crank_nicolson(sd = s))"),
                   optional("crank_nicolson_sd", T::Real, RecipeValue(), "MCMC: the Crank-Nicolson step on the filter's standard normals").at_least(0.0),
                   // (dev/algorithms/state-space.md QM-S) random_numbers = rqmc,
                   // or rqmc(scramble = …), which sets rqmc_scramble
                   optional("random_numbers", T::String, RecipeValue(std::string("independent")),
                            "the particles' random numbers: independent, or rqmc (sequential quasi-Monte Carlo: at each step the particles' "
                            "resampling and moves take the points of a scrambled Sobol' point set)"),
                   optional("rqmc_scramble", T::String, RecipeValue(std::string("owen")),
                            "random_numbers = rqmc(scramble = …): owen (nested uniform scrambling) or shift (a random digital shift)"),
                   // (dev/algorithms/conditional-smc.md CS4) set by path = x
                   optional("path", T::String, RecipeValue(), "MCMC: the variable sample_path(x) draws from the filter's current run (the inner state; all generations kept)")};
    table.push_back(b);

    // (dev/algorithms/conditional-smc.md CS2) factor latent = ssm(inner,
    // path = x): the complete-data density of the inner state-space model
    // with its latent path x a variable of the outer model (the same name as
    // the inner file's state); conditional_smc(x, …) moves it
    b.name = "ssm";
    b.description = "complete-data density of a state-space model whose latent path is a variable";
    b.arguments = {model(), required("path", T::String, "the variable holding the path (the inner file's state, one row per time)"),
                   // (dev/algorithms/conditional-smc.md B2) the inner file's filter's, if it has one
                   optional("particles", T::Integer, RecipeValue(), "particles of the filter that draws a first path when none is given (for a chain, or for each point of IS and SMC, which weight it)").at_least(1.0)};
    table.push_back(b);

    // integrate u with is(points = N) (dev/plan.md 3.21, step (b)): the
    // "model" is the variable integrated out (set by the lowering)
    b.name = "is";
    b.description = "importance sampling over a variable integrated out of the model";
    b.arguments = {required("model", T::String, "the variable integrated out"),
                   required("points", T::Integer, "the number of importance points").at_least(1.0),
                   parallel(),
                   optional("grain_size", T::Integer, RecipeValue(100000.0), "points per parallel task").at_least(0.0),
                   // (dev/algorithms/conditional-smc.md CS4) GIMH's draws of u: sample_path(u)
                   optional("keep", T::Logical, RecipeValue(false), "MCMC: keep the points, so that sample_path(u) can draw u from them"),
                   // (dev/algorithms/active-subspaces.md AS4) under an outer annealing SMC
                   optional("anneal", T::String, RecipeValue(std::string("outside")),
                            "under an annealing SMC: outside (the power on the estimate) or inside (the power on the inner likelihood: the inner sampler follows the annealing)"),
                   // (dev/algorithms/active-subspaces.md R2c) the points as a variable
                   optional("as", T::String, RecipeValue(std::string("")),
                            "the variable that holds the points, one row per point (they are then not drawn by the sampler)"),
                   // (P7 stage 3) Pareto smoothed importance sampling
                   optional("smoothing", T::String, RecipeValue(std::string("none")),
                            "pareto: the largest weights replaced by those of a generalised Pareto distribution fitted to them (the estimate is then biased); none (the default)"),
                   // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc, or
                   // rqmc(scramble = …), which sets rqmc_scramble
                   optional("random_numbers", T::String, RecipeValue(std::string("independent")),
                            "the points' random numbers: independent, or rqmc (randomised quasi-Monte Carlo: the variable's standard normals "
                            "from a scrambled Sobol' point set; for a variable with norm or mvnorm distributions)"),
                   optional("rqmc_scramble", T::String, RecipeValue(std::string("owen")),
                            "random_numbers = rqmc(scramble = …): owen (nested uniform scrambling) or shift (a random digital shift)")};
    table.push_back(b);

    // (I1, C553) integrate x with laplace(tolerance, max_iterations): the
    // Laplace approximation over the variable integrated out
    b.name = "laplace";
    b.description = "the Laplace approximation over a variable integrated out of the model (deterministic)";
    b.arguments = {required("model", T::String, "the variable integrated out"),
                   optional("tolerance", T::Real, RecipeValue(1e-8), "Newton's method stops when the gradient's norm is below this").above(0.0),
                   optional("max_iterations", T::Integer, RecipeValue(100.0), "the most Newton iterations at each point").at_least(1.0),
                   // (I3b, C556)
                   optional("sparse", T::String, RecipeValue(std::string("auto")),
                            "auto (sparse above 200 elements), true or false: the Hessian from its sparsity pattern and a sparse Cholesky"),
                   // (C557)
                   optional("hessian", T::String, RecipeValue(std::string("exact")),
                            "exact (a term without second derivatives is refused) or differences (of the exact gradient)")};
    table.push_back(b);

    // integrate u with smc(particles = N, move = …, sequence = …) (dev/plan.md
    // 3.21, (c1)): the moves, sequence, termination, target and resampling
    // are lowered into the inner algorithm, not passed here
    b.name = "smc";
    b.description = "SMC with MCMC moves over a variable integrated out of the model";
    b.arguments = {required("model", T::String, "the variable integrated out"),
                   required("particles", T::Integer, "the number of particles").at_least(1.0),
                   parallel(),
                   optional("grain_size", T::Integer, RecipeValue(64.0), "particles per parallel task").at_least(0.0),
                   optional("keep", T::Logical, RecipeValue(false), "MCMC: keep the final generation, so that sample_path(u) can draw u from it"),
                   // (dev/algorithms/active-subspaces.md AS4) under an outer annealing SMC
                   optional("anneal", T::String, RecipeValue(std::string("outside")),
                            "under an annealing SMC: outside (the power on the estimate) or inside (the power on the inner likelihood: the inner SMC follows the annealing, as in SMC^2)")};
    table.push_back(b);
  }

  // state-space model settings (bound only)
  {
    Builtin b;
    b.name = "ssm";
    b.description = "the time index of a state-space model";
    b.arguments = {required("index", T::Variable, "the name of the time index"),
                   required("first_index", T::Integer, "the first index").at_least(0.0),
                   required("last_index", T::Integer, "the last index").at_least(0.0),
                   required("time", T::Variable, "the name of the time variable"),
                   required("initial_time", T::Real, "the initial time"),
                   required("time_difference", T::Variable, "the name of the time-step variable"),
                   required("time_step", T::Real, "the time between updates"),
                   required("predictions_per_update", T::Integer, "the number of predictions per update").at_least(1.0)};
    b.roles = {R::SSM};
    table.push_back(b);
  }
  // (TW2, dev/algorithms/state-space.md) a particle filter's look-ahead
  // (lookahead = predictive_mean() in an algorithm section; bound only: the
  // filter builds it, since it needs the filter's transition and measurements)
  {
    Builtin b;
    b.name = "predictive_mean";
    b.description = "the auxiliary particle filter's look-ahead: the measurements at the next time's data, at the mean of the transition (Pitt and Shephard)";
    b.arguments = {};
    b.roles = {R::Lookahead};
    table.push_back(b);
  }
  // (TW5) a particle filter's twisting by a log-quadratic policy, fitted by
  // pilot runs (twisting = controlled(…) or iapf(…) in an algorithm
  // section; bound only)
  {
    Builtin b;
    b.name = "controlled";
    b.description = "controlled SMC (Heng, Bishop, Deligiannidis and Doucet): pilot runs, each followed by a fit of a log-quadratic policy, then the run whose estimate is returned";
    b.arguments = {optional("iterations", T::Integer, RecipeValue(3.0), "the pilot runs (fits); with ess, the most").at_least(0.0),
                   optional("refine", T::String, RecipeValue(std::string("incremental")),
                            "incremental (the policy multiplied by a fit to the run's weights) or direct (refitted to the measurements)"),
                   optional("ess", T::Real, "stop when the smallest relative ESS over time reaches this, or stops improving").between(0.0, 1.0, false),
                   // (TW-S3)
                   optional("diagonal", T::Logical, RecipeValue(false), "fit a diagonal quadratic term (fewer coefficients, for high dimensions)"),
                   optional("warm_start", T::String, RecipeValue(std::string("none")),
                            "across runs (one per parameter value in PMMH): none (fit from scratch each run), fixed (keep the first run's policy, "
                            "no pilot runs after it; exact) or previous (start each run's fits from the last policy; not exact)"),
                   // (FN2)
                   optional("start", T::String, RecipeValue(std::string("none")),
                            "the policy the fits start from: none (psi = 1, so the first pilot run is the bootstrap filter) or coarse "
                            "(a filter with bridges: fitted on points from the filter without bridges, for when the bootstrap filter "
                            "fails between observations)")};
    b.roles = {R::Twisting};
    table.push_back(b);
  }
  // (SD1, dev/algorithms/state-space.md) the numerical scheme of an SDE
  // (x ~ sde(…)): scheme = … in the algorithm section; bound only
  {
    Builtin b;
    b.name = "euler_maruyama";
    b.description = "the Euler–Maruyama scheme: x + h (A x + gamma(x)) plus N(0, h Sigma Sigma')";
    b.arguments = {};
    b.roles = {R::SDEScheme};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "lie_trotter";
    b.description = "the Lie–Trotter splitting scheme (Buckwar et al.): the flow of the nonlinear part, then the exact Ornstein–Uhlenbeck step";
    b.arguments = {optional("flow_steps", T::Integer, RecipeValue(10.0), "without flow = …: the RK4 sub-steps that integrate the nonlinear part").at_least(1.0),
                   optional("flow_tolerance", T::Real, RecipeValue(0.0), "if above 0, the nonlinear part is integrated by rk45 with this relative and absolute tolerance, not by flow_steps equal steps").at_least(0.0),
                   optional("stiff", T::Logical, RecipeValue(false), "integrate the nonlinear part by the implicit method for stiff equations (flow_tolerance is then 1e-6 unless given; needs it as expressions)")};
    b.roles = {R::SDEScheme};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "strang";
    b.description = "the Strang splitting scheme: half a flow, the exact Ornstein–Uhlenbeck step, half a flow (needs the nonlinear part as expressions, or its flow, inverse flow and log-Jacobian)";
    b.arguments = {optional("flow_steps", T::Integer, RecipeValue(10.0), "without flow = …: the RK4 sub-steps that integrate the nonlinear part over half a step").at_least(1.0)};
    b.roles = {R::SDEScheme};
    table.push_back(b);
  }
  {
    // (OD6)
    Builtin b;
    b.name = "linear_noise";
    b.description = "the linear noise approximation: the mean follows the equation without noise, and the covariance the drift's Jacobian along it (needs the drift as expressions, or linear)";
    b.arguments = {optional("tolerance", T::Real, RecipeValue(1e-6), "the largest relative error of a step of rk45, which solves for both").above(0.0),
                   optional("absolute_tolerance", T::Real, RecipeValue(1e-10), "the largest absolute error of a step (the two are added)").above(0.0),
                   optional("stiff", T::Logical, RecipeValue(false), "solve for both by the implicit method for stiff equations, not rk45")};
    b.roles = {R::SDEScheme};
    table.push_back(b);
  }
  // (OD2) how z <- ode(…) is solved: solver = … in the algorithm section; bound only
  {
    Builtin b;
    b.name = "rk45";
    b.description = "the Dormand–Prince Runge–Kutta method of order 5, each step's length chosen from an estimate of its error";
    b.arguments = {optional("tolerance", T::Real, RecipeValue(1e-6), "the largest relative error of a step").above(0.0),
                   optional("absolute_tolerance", T::Real, RecipeValue(1e-6), "the largest absolute error of a step (the two are added)").above(0.0),
                   optional("max_steps", T::Integer, RecipeValue(100000.0), "the most steps tried in one solution; a point that needs more has density 0").at_least(1.0)};
    b.roles = {R::ODESolver};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "implicit";
    b.description = "for stiff equations: a diagonally implicit Runge–Kutta method of order 4 (SDIRK4, Hairer and Wanner), each step's length chosen from an estimate of its error";
    b.arguments = {optional("tolerance", T::Real, RecipeValue(1e-6), "the largest relative error of a step").above(0.0),
                   optional("absolute_tolerance", T::Real, RecipeValue(1e-6), "the largest absolute error of a step (the two are added)").above(0.0),
                   optional("max_steps", T::Integer, RecipeValue(100000.0), "the most steps tried in one solution; a point that needs more has density 0").at_least(1.0)};
    b.roles = {R::ODESolver};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "rk4";
    b.description = "the classical Runge–Kutta method of order 4, with steps of equal length";
    b.arguments = {optional("steps", T::Integer, RecipeValue(10.0), "the steps between each two of the times").at_least(1.0)};
    b.roles = {R::ODESolver};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "iapf";
    b.description = "the iterated auxiliary particle filter's iterations (Guarniero, Johansen and Lee): stop when the relative sd of the last k + 1 estimates is below tau, doubling the particles when they do not increase";
    b.arguments = {optional("k", T::Integer, RecipeValue(3.0), "the estimates compared are the last k + 1").at_least(1.0),
                   optional("tau", T::Real, RecipeValue(0.5), "the relative standard deviation below which the iterations stop").above(0.0),
                   optional("max_iterations", T::Integer, RecipeValue(20.0), "the most pilot runs (fits)").at_least(1.0),
                   optional("refine", T::String, RecipeValue(std::string("direct")),
                            "direct (refitted to the measurements, as iAPF) or incremental")};
    b.roles = {R::Twisting};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "linear_gaussian_data_model";
    b.description = "data y ~ N(A x, covariance) given the state x";
    b.arguments = {required("variable", T::Variable, "the data variable"),
                   required("state_variables", T::String, "the state variable(s), separated by ;"),
                   required("matrix", T::Matrix, "the matrix A"),
                   required("covariance", T::Matrix, "the covariance")};
    b.roles = {R::LinearGaussianDataModel};
    table.push_back(b);
  }
  {
    Builtin b;
    b.name = "linear_gaussian_transition_model";
    b.description = "state x_t ~ N(A x_{t-1}, covariance)";
    b.arguments = {required("variable", T::Variable, "the state variable"),
                   required("matrix", T::Matrix, "the matrix A"),
                   required("covariance", T::Matrix, "the covariance")};
    b.roles = {R::LinearGaussianTransitionModel};
    table.push_back(b);
  }

  // every role listed has a constructor
  for (const Builtin &b : table)
    for (BuiltinRole role : b.roles)
    {
      bool ok = true;
      switch (role)
      {
        case R::Prior: ok = bool(b.prior) && bool(b.independent_proposal); break;
        case R::ISProposal: case R::IMHProposal: ok = bool(b.independent_proposal); break;
        case R::MHProposal: case R::UnadjustedProposal: ok = bool(b.proposal) || bool(b.symmetric_proposal); break;
        case R::MProposal: case R::TransitionModel: case R::TransitionProposal: ok = bool(b.symmetric_proposal); break;
        case R::MCMCAdaptor: ok = bool(b.mcmc_adaptor); break;
        case R::SMCAdaptor: ok = bool(b.smc_adaptor); break;
        case R::MCMCTermination: ok = bool(b.mcmc_termination); break;
        case R::AdaptiveResampling: case R::AdaptiveTarget: ok = bool(b.smc_criterion); break;
        case R::SMCTermination: ok = bool(b.smc_termination); break;
        case R::EnKShifter: ok = bool(b.enk_shifter); break;
        case R::SMCSequence: case R::EnKSequence: case R::SBILikelihood: case R::AlgorithmicLikelihood: case R::SSM:
        case R::LinearGaussianDataModel: case R::LinearGaussianTransitionModel: case R::Lookahead: case R::Twisting: case R::SDEScheme: case R::ODESolver: break;
      }
      if (!ok)
        ilike::stop("Registry: ilike::" + b.name + " lists " + role_block(role) + " but has no constructor for it.");
    }

  return table;
}

const std::vector<Builtin> &builtin_registry()
{
  static const std::vector<Builtin> table = make_registry();
  return table;
}

}
