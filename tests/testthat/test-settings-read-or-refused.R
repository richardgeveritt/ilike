# A setting that a user gives is either used or refused with a message: these
# were accepted and then ignored (or, for tempering, refused where annealing,
# the same thing under another name, was accepted).

extdata_file = function(name) system.file("extdata", name, package = "ilike")

test_that("bridges in the section of KF or EnKF is refused (it is the particle filter's)", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c(readLines(extdata_file("lang_ssm_one_line.ilike")), "algorithm plain { }", "algorithm bridged { bridges = 4 }"), f)
  recipe = ilike::compile(f)
  expect_true(is.finite(ilike::KF(recipe, algorithm = "plain")))
  expect_error(ilike::KF(recipe, algorithm = "bridged"), "KF: bridges is a setting of the particle filter (PF) only", fixed = TRUE)
  expect_error(ilike::EnKF(recipe, algorithm = "bridged", number_of_ensemble_members = 10, seed = 1),
               "EnKF: bridges is a setting of the particle filter (PF) only", fixed = TRUE)
})

test_that("tempering is taken wherever annealing is: backward and marginal weighting, and rounds", {
  f = tempfile(fileext = ".ilike")
  g = tempfile(fileext = ".ilike")
  on.exit(unlink(c(f, g)), add = TRUE)
  lines = readLines(extdata_file("lang_smc_backward.ilike"))
  expect_true(any(grepl("annealing(", lines, fixed = TRUE)))
  writeLines(gsub("annealing(", "tempering(", lines, fixed = TRUE), f)
  annealing = ilike::compile(extdata_file("lang_smc_backward.ilike"))
  tempering = ilike::compile(f)
  for (a in c("random_walk", "marginal", "invariant"))
    expect_identical(suppressMessages(ilike::SMC(tempering, algorithm = a, number_of_particles = 50, seed = 1)),
                     suppressMessages(ilike::SMC(annealing, algorithm = a, number_of_particles = 50, seed = 1)))
  lines = readLines(extdata_file("lang_smc_rounds.ilike"))
  writeLines(gsub("annealing(", "tempering(", lines, fixed = TRUE), g)
  expect_identical(as.numeric(suppressMessages(ilike::SMC_with_MCMC(g, algorithm = "rounds", number_of_particles = 50, seed = 1))),
                   as.numeric(suppressMessages(ilike::SMC_with_MCMC(extdata_file("lang_smc_rounds.ilike"), algorithm = "rounds", number_of_particles = 50, seed = 1))))
})

test_that("sl(M, unbiased = true) with too few simulations for the unbiased estimate is refused", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(extdata_file("lang_sbi_sl.ilike"))
  expect_true(any(grepl("sl(100)", lines, fixed = TRUE)))
  # one summary statistic: the unbiased estimate needs more than 4 simulations
  writeLines(sub("sl(100)", "sl(4, unbiased = true)", lines, fixed = TRUE), f)
  expect_error(ilike::evaluate_log(f, parameters = list(theta = 0.5), seed = 1),
               "the unbiased estimate needs more than d + 3 simulations, d the number of summary statistics (here d = 1 and M = 4)", fixed = TRUE)
  writeLines(sub("sl(100)", "sl(5, unbiased = true)", lines, fixed = TRUE), f)
  expect_true(is.finite(ilike::evaluate_log(f, parameters = list(theta = 0.5), seed = 1)))
})

test_that("evaluate_log says that grain_size has no effect", {
  recipe = ilike::compile(extdata_file("lang_gaussian_posterior.ilike"))
  point = list(theta = 0.3)
  value = ilike::evaluate_log(recipe, parameters = point, algorithm = "mcmc")
  expect_warning(again <- ilike::evaluate_log(recipe, parameters = point, algorithm = "mcmc", grain_size = 10), "grain_size has no effect", fixed = TRUE)
  expect_identical(again, value)
})

test_that("until = stable(...) on an adaptor with nothing to watch is refused", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # acceptance_rate adapts a parameter of the user's proposal: there is no scale or covariance for stable to watch,
  # and the adaptation used to stop, without a message, as soon as the window of 20 was full
  writeLines(c("model {", "  theta ~ norm(0, 1)", "}", "algorithm a {",
               "  move m = metropolis(cpp::step, adapt = acceptance_rate(sd, 0.44, until = stable(0.01, 20)))", "  termination = iterations(60)", "}",
               "algorithm b {",
               "  move m = metropolis(cpp::step, adapt = acceptance_rate(sd, 0.44, until = iterations(21)))", "  termination = iterations(60)", "}",
               "cpp {", "Parameters step(RandomNumberGenerator &rng, const Parameters &parameters, const Parameters &proposal_parameters) {",
               "  return Parameters(\"theta\", rnorm(rng, parameters[\"theta\"][0], proposal_parameters[\"sd\"][0]));", "}", "}"), f)
  recipe = ilike::compile(f)
  directory = tempfile()
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  run = function(algorithm, name)
    suppressMessages(ilike::MCMC(recipe, algorithm = algorithm, constants = list(sd = 1), results_path = directory, results_name = name, seed = 1))
  dir.create(directory)
  expect_error(run("a", "stable"), "has nothing that stable(…) can watch", fixed = TRUE)
  run("b", "iterations")
  expect_true(all(is.finite(ilike::load_mcmc_output(file.path(directory, "iterations"))$Value)))
})

test_that("smc_adapt = esjd(...) is refused with weighting = backward or marginal, on the kernel and on a rejuvenating move", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(extdata_file("lang_smc_backward.ilike"))
  section = function(name, weighting, kernel, move = character(0))
    c(paste0("algorithm ", name, " {"), paste0("  weighting = ", weighting), paste0("  kernel = ", kernel), move,
      "  sequence = annealing(power, [0, 0.5, 1])", "}")
  esjd = "smc_adapt = esjd(scale = [0.01, 0.05])"
  writeLines(c(lines, section("backward_esjd", "backward", paste0("mvnorm_rw(theta, diag(2), ", esjd, ")")),
               section("marginal_esjd", "marginal", paste0("mvnorm_rw(theta, diag(2), smc_adapt = [gaussian(c = 0.5), esjd(scale = [0.01, 0.05])])")),
               section("move_esjd", "backward", "mvnorm_rw(theta, diag(2))",
                       c(paste0("  move m = metropolis(norm_rw(theta, 0.5), ", esjd, ")"), "  termination = iterations(1)"))), f)
  recipe = ilike::compile(f)
  for (a in c("backward_esjd", "marginal_esjd", "move_esjd"))
    expect_error(suppressMessages(ilike::SMC(recipe, algorithm = a, number_of_particles = 20, seed = 1)),
                 "smc_adapt = esjd(…) is for SMC with MCMC moves", fixed = TRUE)
})

test_that("ienki_abc uses a scale given without scale_variable, as the other ABC kernels do", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  kernel = function(e, scale) paste0("sbi(ienki_abc(number_of_points = 12, tolerance_variable = ", e, ", estimator = gaussian, epsilon = 0.5, ",
                                     "shifter = stochastic, number_of_targets = 3", scale, "), simulate = cpp::draw, data = y)")
  writeLines(c("data { y = [0.6, -0.4] }", "cpp {", "Data draw(RandomNumberGenerator &rng, const Parameters &p)", "{", "  arma::colvec x(2);",
               "  x[0] = rnorm(rng, p[\"theta\"][0], 1.0);", "  x[1] = 0.5*x[0] + rnorm(rng, 0.0, 0.8);", "  return Data(\"y\", x);", "}", "}",
               "model {", "  theta ~ norm(0, 1)", paste0("  factor plain = ", kernel("e1", "")), paste0("  factor ones = ", kernel("e2", ", scale = [1, 1]")),
               paste0("  factor scaled = ", kernel("e3", ", scale = [2, 2]")), "}"), f)
  recipe = ilike::compile(f)
  value = function(k) ilike::evaluate_log(recipe, parameters = list(theta = 0.3), index = k, seed = 1)
  # (a factor's random numbers depend on its position, so each is compared with itself at another scale by its value)
  expect_true(is.finite(value(2)))
  expect_true(is.finite(value(4)))
  # summaries divided by 2 with the same tolerance: a different (wider) kernel. It was the value of scale = [1, 1], whatever was given
  wide = function(scale) {
    writeLines(c("data { y = [0.6, -0.4] }", "cpp {", "Data draw(RandomNumberGenerator &rng, const Parameters &p)", "{", "  arma::colvec x(2);",
                 "  x[0] = rnorm(rng, p[\"theta\"][0], 1.0);", "  x[1] = 0.5*x[0] + rnorm(rng, 0.0, 0.8);", "  return Data(\"y\", x);", "}", "}",
                 "model {", "  theta ~ norm(0, 1)", paste0("  factor one = ", kernel("e1", scale)), "}"), f)
    ilike::evaluate_log(f, parameters = list(theta = 0.3), index = 2, seed = 1)
  }
  none = wide("")
  expect_equal(wide(", scale = [1, 1]"), none, tolerance = 1e-12)
  expect_gt(abs(wide(", scale = [2, 2]") - none), 1e-3)
})

test_that("a gradient-based move on a parameter read by an argument without a derivative: refused if unadjusted, a warning if adjusted", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  section = function(name, move) c(paste0("algorithm ", name, " {"), paste0("  move b = ", move), "  termination = iterations(20)", "}")
  model = c("data { k = 12 }", "model {", "  n ~ norm(25, 8)", "  k ~ binom(n, 0.3)", "}")
  # the number of trials of a binomial: its gradient leaves the statement out. An unadjusted move would sample n's prior
  writeLines(c(model, section("ula", "unadjusted(langevin(n, cov = 1, scale = 1))")), f)
  expect_error(ilike::compile(f), "n is read by the number of trials of binom, in which the density has no derivative here", fixed = TRUE)
  writeLines(c(model, section("zz", "zig_zag(n)")), f)
  expect_error(ilike::compile(f), "n is read by the number of trials of binom", fixed = TRUE)
  # with a Metropolis-Hastings acceptance the move is exact: one warning a move, and it runs
  writeLines(c(model, section("mala", "metropolis_hastings(langevin(n, 1, 6))"), section("nuts", "nuts([n], step = 2)"),
               section("rw", "metropolis(norm_rw(n, 6))")), f)
  warnings = character(0)
  recipe = withCallingHandlers(ilike::compile(f), warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  about = grep("The move is still exact", warnings, fixed = TRUE, value = TRUE)
  expect_length(about, 2)
  expect_true(all(grepl("n is read by the number of trials of binom", about, fixed = TRUE)))
  # the gradient in n is the prior's alone
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, list(n = 30), "n", algorithm = "rw")), -(30 - 25)/64, tolerance = 1e-12)
  directory = tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  suppressMessages(ilike::MCMC(recipe, algorithm = "mala", results_path = directory, results_name = "mala", seed = 1))
  expect_true(all(is.finite(ilike::load_mcmc_output(file.path(directory, "mala"))$Value)))
  # a move on another parameter of the same statement is not affected
  writeLines(c("data { y = 2.5 }", "model {", "  u ~ norm(0, 1)", "  eps ~ lnorm(0, 0.5)", "  y ~ abc_gaussian(u, eps)", "}",
               section("ula", "unadjusted(langevin(u, cov = 1, scale = 0.05))")), f)
  expect_no_warning(recipe <- ilike::compile(f))
  expect_equal(as.numeric(ilike:::evaluate_gradient_log(recipe, list(u = 1, eps = 1.5), "u")), -1 + (2.5 - 1)/1.5^2, tolerance = 1e-10)
})

# abc_gaussian is a normal density in its summaries, with standard deviation
# epsilon times scale: its derivatives in the three, and an optimum in epsilon
test_that("abc_gaussian has derivatives in its tolerance and scale, and maximise is right on them", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { y = [2.5, -0.4] }", "model {", "  u ~ norm(0, 1)", "  eps ~ lnorm(0, 0.5)", "  for (j in 1:2) s[j] ~ lnorm(0, 1)", "  c ~ lnorm(0, 1)",
               "  a <- [u, 2*u]", "  y ~ abc_gaussian(a, eps*c, scale = s)", "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  at = list(u = 0.8, eps = 1.3, s = c(0.7, 1.9), c = 0.6)
  sd = at$eps*at$c*at$s
  exact = dnorm(0.8, log = TRUE) + dlnorm(1.3, 0, 0.5, log = TRUE) + sum(dlnorm(at$s, log = TRUE)) + dlnorm(0.6, log = TRUE) +
    sum(dnorm(c(2.5, -0.4), c(0.8, 1.6), sd, log = TRUE))
  expect_equal(ilike::evaluate_log(recipe, parameters = at), exact, tolerance = 1e-10)
  check = ilike::check_gradient(recipe, at)
  expect_setequal(unique(sub("\\[.*", "", as.character(check$variable))), c("u", "eps", "s", "c"))
  expect_lt(max(check$error), 1e-7)
  q = c("data { y = 2.5 }", "model {", "  u ~ norm(0, 1)", "  eps ~ lnorm(0, 0.5)", "  y ~ abc_gaussian(u, STATEMENT", "}", "algorithm a {", "  move m = lbfgs([u, eps])",
        "  termination = converged(gradient = 1e-8, max_iterations = 2000)", "}")
  target = function(p) dnorm(p[1], log = TRUE) + dlnorm(p[2], 0, 0.5, log = TRUE) + dnorm(2.5, p[1], p[2], log = TRUE)
  exact = optim(c(1, 1), target, control = list(fnscale = -1, reltol = 1e-15, maxit = 5000))$par
  for (statement in c("eps)", "1, scale = eps)"))
  {
    writeLines(sub("STATEMENT", statement, q, fixed = TRUE), f)
    r = suppressWarnings(suppressMessages(ilike::maximise(f, initial_values = list(list(u = 0, eps = 1)))))
    expect_equal(c(r$optimum[[1]]$u, r$optimum[[1]]$eps), exact, tolerance = 1e-4)
  }
  # the number of trials of binom has no derivative: refused, and the others are optimised
  b = c("data { y = 9 }", "model {", "  n ~ norm(25, 8)", "  p ~ beta(2, 2)", "  y ~ binom(n, p)", "}", "algorithm a {", "  move m = MOVE", "  termination = iterations(5)", "}")
  for (move in c("adam([n, p], rate = 0.1)", "sgd(n, rate = 0.1)", "lbfgs(n)"))
  {
    writeLines(sub("MOVE", move, b, fixed = TRUE), f)
    expect_error(ilike::compile(f), "climbs the gradient of the log density, but n is read by the number of trials of binom", fixed = TRUE)
  }
  writeLines(sub("MOVE", "adam(p, rate = 0.01)", b, fixed = TRUE), f)
  expect_no_error(suppressMessages(ilike::compile(f)))
  # pgd, which is not a move but the section's update of the held parameters
  h = c("data { y = 9 }", "model {", "  n ~ norm(25, 8)", "  p ~ beta(2, 2)", "  z ~ norm(0, 1)", "  y ~ binom(n, p)", "}", "algorithm a {",
        "  move g = gibbs(z)", "  move m = pgd(HELD, iterations = 5)", "  particles = 5", "}")
  for (held in c("n", "[n, p]"))
  {
    writeLines(sub("HELD", held, h, fixed = TRUE), f)
    expect_error(ilike::compile(f), "climbs the gradient of the log density, but n is read by the number of trials of binom", fixed = TRUE)
  }
  writeLines(sub("HELD", "p", h, fixed = TRUE), f)
  expect_no_error(suppressMessages(ilike::compile(f)))
})

test_that("refresh = 0 warns where the chain can be trapped, and only there", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  compile = function(moves) {
    writeLines(c("model {", "  x ~ mvnorm([0, 0], [[1, 0], [0, 1]])", "  z ~ norm(0, 1)", "}", "algorithm a {", paste0("  move m", seq_along(moves), " = ", moves),
                 "  termination = iterations(5)", "}"), f)
    suppressMessages(ilike::compile(f))
  }
  for (move in c("bps(x, 1, refresh = 0)", "boomerang(x, time = 1, refresh = 0)", "bps([x, z], 1, refresh = 0)"))
    expect_warning(compile(move), "never redraws its velocity")
  expect_no_warning(compile(c("bps(x, 1)", "bps(z, 1, refresh = 0)", "zig_zag(x, time = 1)")))
})

test_that("evaluate_log gives the sign of an estimate that can be negative, and no attribute otherwise", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  writeLines(c("data { x = [1, 1, 0, 1]; from = [1, 2, 3]; to = [2, 3, 4]; E = 3 }", "model {", "  beta ~ unif(0, 1)",
               "  x ~ unnormalised(simulate = sweeps(5), normaliser = estimate(smc(particles = 5, steps = 2), debias = roulette(continue = 0.8, scale = 0.2))) {",
               "    for (i in 1:4) x[i] ~ bern(0.5)", "    for (k in 1:E) log += beta * (2 * x[from[k]] - 1) * (2 * x[to[k]] - 1)", "  }", "}"), f)
  recipe = suppressMessages(ilike::compile(f))
  v = lapply(1:400, function(s) ilike::evaluate_log(recipe, parameters = list(beta = 0.9), seed = s))
  sign = vapply(v, function(e) attr(e, "sign"), 1)
  expect_setequal(unique(sign), c(-1, 1))
  # unbiased with the sign, too large without it
  states = 2*as.matrix(expand.grid(rep(list(0:1), 4))) - 1
  z = mean(exp(0.9*(states[, 1]*states[, 2] + states[, 2]*states[, 3] + states[, 3]*states[, 4])))
  exact = 0.5^4*exp(0.9*(1 - 1 - 1))/z
  estimate = exp(vapply(v, as.numeric, 1))
  expect_lt(abs(mean(sign*estimate) - exact), 4*sd(sign*estimate)/sqrt(400))
  expect_gt(mean(estimate), mean(sign*estimate))
  writeLines(c("model {", "  x ~ norm(0, 1)", "}"), f)
  expect_null(attributes(ilike::evaluate_log(f, parameters = list(x = 0.1))))
})

test_that("sl(parallel = true) stops with a message that says why", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(extdata_file("lang_sbi_sl.ilike"))
  writeLines(sub("sl(100)", "sl(100, parallel = true)", lines, fixed = TRUE), f)
  # (this crashed R)
  expect_error(ilike::evaluate_log(f, parameters = list(theta = 0.5), seed = 1), "parallel = true is not available for sl", fixed = TRUE)
})

test_that("robbins_monro takes a negative scale for a function that increases through its root", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # h increases through its root, 2^(1/3): the step must be along -h
  model = function(scale, sign) c("model {", "  theta ~ norm(0, 10)", "}", "algorithm rm {",
               paste0("  move m = robbins_monro(theta, h = cpp::h, rate = 0.1, decay = 0", scale, ")"),
               "  termination = converged(gradient = 1e-10, max_iterations = 5000)", "}", "cpp {",
               "Parameters h(RandomNumberGenerator &rng, const Parameters &parameters) {", "  double t = parameters[\"theta\"][0];",
               "  Parameters out;", paste0("  out[\"theta\"] = arma::mat(1, 1, arma::fill::value(", sign, "(t*t*t - 2.0)));"), "  return out;", "}", "}")
  start = list(list(theta = 0.5))
  writeLines(model(", scale = 0", ""), f)
  expect_error(suppressMessages(ilike::find_root(ilike::compile(f), algorithm = "rm", initial_values = start)), "a number other than 0", fixed = TRUE)
  for (way in list(model(", scale = -1", ""), model("", "-")))
  {
    writeLines(way, f)
    root = suppressMessages(ilike::find_root(ilike::compile(f), algorithm = "rm", initial_values = start))
    expect_equal(as.numeric(unlist(root$root)[1]), 2^(1/3), tolerance = 1e-6)
  }
})

test_that("a second sequence line, and a section's proposal with tree = ..., are refused", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  # two sequences: the run never ended, or ended with a wrong evidence
  writeLines(c("data { y = [1.2, 0.4] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:2) y[i] ~ norm(mu, 1)", "}", "algorithm two {",
               "  move m = metropolis(norm_rw(mu, 0.5))", "  termination = iterations(1)",
               "  sequence = annealing(power, [0, 0.5, 1])", "  sequence = annealing(power2, [0, 0.5, 1])", "}"), f)
  expect_error(ilike::compile(f), "sequence is set more than once: a section follows one sequence", fixed = TRUE)
  # a tree: each node starts from its own prior or its own proposal, and the section's proposal changed nothing
  section = function(name, tree, extra = character(0))
    c(paste0("algorithm ", name, " {"), paste0("  tree = ", tree), extra, "  move m0 = metropolis(norm_rw(mu0, 0.5))",
      "  for (j in 1:2) move m = metropolis(norm_rw(mu[j], 0.5))", "  sequence = annealing(power, [0, 0.5, 1])", "  termination = iterations(1)", "}")
  writeLines(c("data {", "  y = [-2.68, -0.42, -4.12, -3.64]", "  group = [1, 1, 2, 2]", "}", "model {", "  mu0 ~ norm(0, 10)",
               "  for (j in 1:2) mu[j] ~ norm(mu0, 1)", "  for (i in 1:4) y[i] ~ norm(mu[group[i]], 1)", "}",
               section("plain", "node(mu0, nodes(mu))"), section("with_proposal", "node(mu0, nodes(mu))", "  proposal = norm(mu0, 30, 0.1)"),
               section("node_proposal", "node(mu0, nodes(mu), proposal = norm(0, 5))")), f)
  recipe = ilike::compile(f)
  run = function(a, ...) suppressMessages(ilike::SMC_with_MCMC(recipe, algorithm = a, number_of_particles = 30, seed = 1, ...))
  expect_true(is.finite(run("plain")))
  expect_error(run("with_proposal"), "a proposal belongs to a node", fixed = TRUE)
  # (the proposal argument replaces the section's, so it takes the file)
  expect_error(suppressMessages(ilike::SMC_with_MCMC(f, algorithm = "plain", number_of_particles = 30, seed = 1, proposal = "norm(mu0, 30, 0.1)")),
               "a proposal belongs to a node", fixed = TRUE)
  expect_true(is.finite(run("node_proposal")))
})

test_that("bridges with a transition that is not written in terms of the time step: a note says what model it is", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  extdata_file = function(name) system.file("extdata", name, package = "ilike")
  writeLines(c(readLines(extdata_file("lang_ssm_one_line.ilike")), "algorithm bridged { bridges = 4 }", "algorithm plain { }"), f)
  messages = character(0)
  recipe = withCallingHandlers(ilike::compile(f), message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
  note = grep("bridges = 4: the transition of x (linear_gaussian) is not written in terms of the time step", messages, fixed = TRUE, value = TRUE)
  expect_length(note, 1)
  expect_match(note, "as predictions_per_update = 4", fixed = TRUE)
  # a state that follows an SDE reads the step: no note
  messages = character(0)
  withCallingHandlers(ilike::compile(extdata_file("lang_ssm_sde.ilike")), message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_length(grep("is not written in terms of the time step", messages, fixed = TRUE), 0)
})

test_that("every argument of an exported function is used in its body", {
  # An argument that the body never mentions is taken and dropped (as grain_size of evaluate_log was). The three
  # old parameter lists are found by name in the call (refuse_old_parameter_lists) and stop with a message.
  namespace = asNamespace("ilike")
  replaced = c("model_parameter_list", "algorithm_parameter_list", "fixed_parameter_list")
  unused = character(0)
  for (name in sort(getNamespaceExports("ilike")))
  {
    f = get(name, namespace)
    if (!is.function(f))
      next
    used = all.names(body(f))
    # (prepare_call() and options_given() pass on those that the core knows, by the function's own name; and prepare_call()
    # the recipe, the section, and how the file is compiled)
    passed_on = c(if (any(c("prepare_call", "options_given") %in% used)) names(ilike:::entry_points_table()[[name]]$options),
                  if ("prepare_call" %in% used) c("recipe", "algorithm", ilike:::compile_arguments))
    # (some have a plan: a function that reads their arguments in their own environment)
    plan = intersect(used, c("inla_plan", "path_sampling_plan", "bridge_sampling_plan"))
    if (length(plan) > 0)
      used = c(used, all.names(body(get(plan, namespace))))
    never = setdiff(names(formals(f)), c("...", replaced, used, passed_on))
    if (length(never) > 0)
      unused = c(unused, paste0(name, "(", paste(never, collapse = ", "), ")"))
    if (any(replaced %in% names(formals(f))))
      expect_true(any(c("refuse_old_parameter_lists", "prepare_call") %in% used), info = name)
  }
  expect_identical(unused, character(0))
})

test_that("an algorithm passes over the lines of its section that are another algorithm's, and refuses an entry that nothing reads", {
  f = tempfile(fileext = ".ilike")
  on.exit(unlink(f), add = TRUE)
  lines = readLines(system.file("extdata", "lang_smc_backward.ilike", package = "ilike"))
  section = function(name, extra) c(paste0("algorithm ", name, " {"), "  move m = metropolis(mvnorm_rw(theta, diag(2)))", "  termination = iterations(1)",
                                    extra, "  sequence = annealing(power, [0, 0.5, 1])", "}")
  writeLines(c(lines, section("plain", character(0)), section("bridged", "  bridges = 3"), section("shifted", "  shifter = stochastic()")), f)
  recipe = ilike::compile(f)
  directory = tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  smc = function(a, r = recipe) suppressMessages(ilike::SMC_with_MCMC(r, algorithm = a, number_of_particles = 20, seed = 1))
  value = smc("plain")
  expect_true(is.finite(value))
  # one section may hold what several algorithms need: bridges is the particle filter's and shifter an
  # ensemble Kalman method's, so SMC and a chain pass over them, with no message, and run as without them
  expect_no_warning(bridged <- smc("bridged"))
  expect_identical(as.numeric(bridged), as.numeric(value))
  expect_identical(as.numeric(smc("shifted")), as.numeric(value))
  expect_error(suppressMessages(ilike::MCMC(recipe, algorithm = "bridged", results_path = directory, results_name = "chain", seed = 1)), NA)
  # importance sampling on a section written for SMC uses its model and passes over the moves, the termination and the sequence
  expect_true(is.finite(suppressMessages(ilike::IS(recipe, algorithm = "plain", number_of_importance_points = 50, seed = 1))))
  # run-time settings likewise: particles is SMC's, and a chain and importance sampling pass over it; chains is a
  # chain's, and SMC passes over it; a name that no algorithm function has is still refused
  writeLines(c(lines, section("shared", c("  particles = 20", "  chains = 1")), section("typo", "  particls = 20")), f)
  shared = ilike::compile(f)
  expect_identical(as.numeric(suppressMessages(ilike::SMC_with_MCMC(shared, algorithm = "shared", seed = 1))), as.numeric(value))
  expect_true(is.finite(suppressMessages(ilike::IS(shared, algorithm = "shared", number_of_importance_points = 50, seed = 1))))
  expect_error(suppressMessages(ilike::MCMC(shared, algorithm = "shared", results_path = directory, results_name = "shared", seed = 1)), NA)
  expect_error(ilike::IS(shared, algorithm = "typo"), "The setting particls in the algorithm section is not a setting of this algorithm, or of any other", fixed = TRUE)
  # an entry that no algorithm reads is refused (the language has none: one is put in the compiled recipe by hand)
  odd = recipe
  odd$algorithms$plain$made_up_entry = 3
  expect_error(smc("plain", odd), "SMC_with_MCMC: the entry \"made_up_entry\" of the algorithm section is not read by this algorithm, or by any other", fixed = TRUE)
  # the environment variable turns the refusal into a warning, or off
  old = Sys.getenv("ILIKE_UNREAD_SETTINGS", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("ILIKE_UNREAD_SETTINGS") else Sys.setenv(ILIKE_UNREAD_SETTINGS = old), add = TRUE)
  Sys.setenv(ILIKE_UNREAD_SETTINGS = "warn")
  expect_warning(warned <- smc("plain", odd), "made_up_entry", fixed = TRUE)
  Sys.setenv(ILIKE_UNREAD_SETTINGS = "off")
  expect_identical(as.numeric(smc("plain", odd)), as.numeric(value))
  expect_identical(as.numeric(warned), as.numeric(value))
})
