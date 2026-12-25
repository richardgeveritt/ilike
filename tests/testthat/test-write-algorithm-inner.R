# write_algorithm(): likelihoods estimated by a sampler over a variable integrated out,
# integrate u with smc(...), and is(...) whose points follow a sequence. The inner runs
# that are stored are recomputed from the formulas in the text.

inner_model = function(inner, abc = FALSE)
  c("data { y = 1.5; z = 0.3 }", "model {", "  w ~ norm(0, 1)", paste0("  integrate u with ", inner), "  u ~ norm(0.5*w, 1)",
    if (abc) "  y ~ abc_gaussian(u, epsilon)" else c("  y ~ norm(u, 0.5)", "  z ~ norm(u, 2)"), "}")
inner_prior = function(u, w) dnorm(u, 0.5 * w, 1, log = TRUE)
inner_g = function(u) dnorm(1.5, u, 0.5, log = TRUE) + dnorm(0.3, u, 2, log = TRUE)
inner_abc = function(u, s) dnorm(1.5, u, s, log = TRUE)
inner_ess = function(W) sum(W)^2 / sum(W^2)

in_inner_folder = function(model, section, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(c(model, "algorithm s {", paste0("  ", section), "}"), "m.ilike")
  suppressMessages(body("m.ilike"))
}
target_value = function(text) as.numeric(sub(".*=([^;=]*);?$", "\\1", as.character(text)))

# IS() of w with the inner sampler: its text, the points of w with their weights, and
# each one's inner generations (points u, weights W, parents, target, and the log
# estimate, which is stored for the whole run only)
run_inner = function(inner, abc = FALSE, points = 4, seed = 3)
  in_inner_folder(inner_model(inner, abc), "seed = 1", function(file)
  {
    text = ilike::write_algorithm(IS(file, number_of_importance_points = points), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_false(grepl("OUTER", text, fixed = TRUE))
    value = ilike::IS(file, number_of_importance_points = points, seed = seed, results_name = "r")
    outer = ilike::load_smc_output("r", wide = TRUE)
    o = ilike::load_smc_output("r", nesting_level = 1, factor = 2, wide = TRUE)
    runs = lapply(split(o, o$ExternalParticle), function(p) lapply(split(p, p$Target), function(g)
    {
      g = g[order(g$Particle), ]
      W = exp(g$LogWeight)
      list(u = g$u_1, W = W / sum(W), parent = g$AncestorIndex, Z = g$NormalisingConstant[1], target = target_value(g$TargetParameters[1]))
    }))
    list(text = as.character(text), value = as.numeric(value), w = outer$w_1, W = exp(outer$LogWeight), runs = unname(runs))
  })
# the estimates are what the points of w are weighted by
expect_outer_weights = function(run, log_z)
{
  expect_equal(run$W, exp(log_z) / sum(exp(log_z)), tolerance = 1e-5)
  expect_equal(run$value, log(mean(exp(log_z))), tolerance = 1e-5)
}

test_that("a run of its own, with MCMC moves: the targets, weights, resampling and value", {
  skip_on_cran()
  recompute = function(run, log_g, below, criterion = NULL, smooth = identity)
    expect_outer_weights(run, vapply(seq_along(run$runs), function(j)
    {
      P = length(run$runs[[j]][[1]]$u)
      W = rep(1 / P, P)
      Z = 0
      before = NULL
      for (g in run$runs[[j]])
      {
        w = exp(log_g(g$u, g$target) - (if (is.null(before)) 0 else log_g(g$u, before)))
        if (!is.null(criterion) && (g$target != 1))
          expect_equal(P * sum(W * w)^2 / sum(W * w^2), criterion * P, tolerance = 1e-4)
        v = smooth(W * w)
        Z = Z + log(sum(v))
        W = v / sum(v)
        expect_equal(g$W, W, tolerance = 1e-4)
        before = g$target
        if (inner_ess(W) < below * P)
          W = rep(1 / P, P)
      }
      expect_equal(g$Z, Z, tolerance = 1e-5)
      Z
    }, numeric(1)))
  annealed = function(u, l) l * inner_g(u)
  # (a run keeps its last two targets, or all of them with keep = true)
  run = run_inner("smc(particles = 30, move = metropolis(norm_rw(u, 1), smc_adapt = gaussian(2.38)), termination = iterations(2), resampling = ess(0.5), target = cess(0.7), keep = true, sequence = annealing(p, [0, 1]))", points = 1)
  expect_gt(length(run$runs[[1]]), 2)
  recompute(run, annealed, 0.5, 0.7)
  expect_match(run$text, "\\gamma_{t}\\left(u\\right) &= p\\left(u \\mid X\\right) \\, g\\left(u, X\\right)^{\\lambda_{t}}", fixed = TRUE)
  expect_match(run$text, "draw $u_{i} \\sim p\\left(\\cdot \\mid X\\right)$", fixed = TRUE)
  expect_match(run$text, "It is not exactly an unbiased estimate of $f_{\\mathrm{u}}\\left(X\\right)$, because the targets are chosen and the moves are adapted from the same particles", fixed = TRUE)
  expect_match(run$text, "## Move 1 of the sampler for $f_{\\mathrm{u}}$: $u$", fixed = TRUE)
  # a fixed schedule, and smoothing
  smooth = function(v) exp(as.vector(ilike:::do_pareto_smooth_log_weights(log(v))))
  run = run_inner("smc(particles = 40, move = metropolis(norm_rw(u, 1)), smoothing = pareto, sequence = annealing(p, [0, 0.2, 1]))")
  recompute(run, annealed, 1, smooth = smooth)
  expect_match(run$text, "because the weights are smoothed", fixed = TRUE)
  # tolerances
  run = run_inner("smc(particles = 30, move = metropolis(norm_rw(u, 1)), sequence = parameter(epsilon, [Inf, 2, 0.7]))", abc = TRUE)
  recompute(run, inner_abc, 1)
  expect_match(run$text, "with $s_{t}$ the value of `epsilon` in $g$.", fixed = TRUE)
  expect_match(run$text, "It is an unbiased estimate of $f_{\\mathrm{u}}\\left(X\\right)$", fixed = TRUE)
})

test_that("a run of its own, with a kernel: both weightings", {
  skip_on_cran()
  for (weighting in c("backward", "marginal"))
  {
    run = run_inner(paste0("smc(particles = 25, weighting = ", weighting, ", kernel = norm_rw(u, 0.8), resampling = ess(0.6), sequence = annealing(p, [0, 0.3, 1]))"))
    expect_match(run$text, "## The kernel $K$ of the sampler for $f_{\\mathrm{u}}$: $u$", fixed = TRUE)
    expect_outer_weights(run, vapply(seq_along(run$runs), function(j)
    {
      w0 = run$w[j]
      gamma = function(u, l) inner_prior(u, w0) + l * inner_g(u)
      P = 25
      W = rep(1 / P, P)
      Z = 0
      last = NULL
      for (g in run$runs[[j]])
      {
        before = if (is.null(last)) 0 else last$target
        if (!is.null(last))
        {
          resampled = inner_ess(last$W) < 0.6 * P
          V = if (resampled) rep(1 / P, P) else last$W
          from = last$u[g$parent]
          c = V * exp(gamma(g$u, before) - (if (weighting == "marginal") log(vapply(g$u, function(u) sum(last$W * dnorm(u, last$u, 0.8)), 1)) else gamma(from, before)))
          Z = (if (weighting == "marginal") 0 else Z) + log(sum(c))
          W = c / sum(c)
        }
        w = exp((g$target - before) * inner_g(g$u))
        Z = Z + log(sum(W * w))
        W = W * w / sum(W * w)
        expect_equal(g$W, W, tolerance = 1e-4)
        last = g
      }
      expect_equal(g$Z, Z, tolerance = 1e-5)
      Z
    }, numeric(1)))
  }
})

# SMC() on w whose moves are never accepted (steps of 1e8), so that each particle keeps
# its inner particles, or its parent's, from one target to the next
run_following = function(inner, sequence, abc = FALSE)
  in_inner_folder(inner_model(inner, abc), c("move m = metropolis(norm_rw(w, 1e8))", paste("sequence =", sequence)), function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = 6), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    expect_false(grepl("OUTER", text, fixed = TRUE))
    value = ilike::SMC(file, number_of_particles = 6, seed = 5, results_name = "r", smc_iterations_to_store = 50, progress = FALSE)
    outer = ilike::load_smc_output("r", wide = TRUE)
    o = ilike::load_smc_output("r", nesting_level = 1, factor = 2, wide = TRUE)
    list(text = as.character(text), value = as.numeric(value), targets = lapply(split(outer, outer$Target), function(g)
    {
      g = g[order(g$Particle), ]
      inner = o[o$ExternalTarget == g$Target[1], ]
      list(w = g$w_1, W = exp(g$LogWeight), parent = g$AncestorIndex, Z = g$NormalisingConstant[1], target = target_value(g$TargetParameters[1]),
           u = lapply(split(inner, inner$ExternalParticle), function(p)
           {
             p = p[p$Target == max(p$Target), ]
             p = p[order(p$Particle), ]
             W = exp(p$LogWeight)
             list(u = p$u_1, W = W / sum(W), Z = p$NormalisingConstant[1])
           }))
    }))
  })

test_that("samplers that follow the targets outside: what is kept, and the value at each target", {
  skip_on_cran()
  # value(t, i, before): the factor's log value at target t for particle i; before: its parent's at the last one
  follow = function(run, value)
  {
    P = 6
    W = rep(1 / P, P)
    Z = 0
    old = NULL
    for (g in run$targets)
    {
      if (!is.null(old))
        expect_equal(g$w, old$g$w[g$parent])
      before = if (is.null(old)) rep(0, P) else old$value[g$parent]
      now = vapply(seq_len(P), function(i) value(g, i, before[i], if (is.null(old)) NULL else list(target = old$g$target, u = old$g$u[[g$parent[i]]])), numeric(1))
      expect_equal(vapply(g$u, function(p) p$Z, numeric(1)), now, tolerance = 1e-5, ignore_attr = TRUE)
      v = W * exp(now - before)
      Z = Z + log(sum(v))
      expect_equal(g$W, v / sum(v), tolerance = 1e-4)
      expect_equal(g$Z, Z, tolerance = 1e-5)
      W = rep(1 / P, P)
      old = list(g = g, value = now)
    }
    expect_equal(run$value, Z, tolerance = 1e-5)
  }
  # an inner SMC. Its particles are stored as they are after they were advanced to a target (resampled, so with equal
  # weights, and moved), and at the last target, to which they are not advanced, as they were reweighted. So the value at
  # a target is found from those stored at the one before; at the first, from the draws, which are not stored
  from_smc = function(log_g) function(g, i, before, old)
  {
    p = g$u[[i]]
    if (is.null(old))
      return(p$Z)
    expect_equal(old$u$W, rep(1 / 12, 12), tolerance = 1e-4)
    w = exp(log_g(old$u$u, g$target) - log_g(old$u$u, old$target))
    if (g$target %in% c(1, 0.6))
    {
      expect_equal(p$u, old$u$u)
      expect_equal(p$W, w / sum(w), tolerance = 1e-4)
    }
    else
    {
      # (some of them did not move, and so are among the old ones; each has one of them as its parent)
      expect_false(isTRUE(all.equal(sort(p$u), sort(old$u$u))))
      expect_true(any(p$u %in% old$u$u))
    }
    before + log(mean(w))
  }
  run = run_following("smc(particles = 12, move = metropolis(norm_rw(u, 1)), anneal = inside, keep = true)", "annealing(p, [0, 0.2, 0.5, 1])")
  expect_match(run$text, "It has no targets of its own: it has one for each target of the sampler for $X$, with the same $\\lambda_{t}$", fixed = TRUE)
  expect_match(run$text, "Advance the inner particles of each $X_{i}$, for $f_{\\mathrm{u}}$, to target $t$, as in its section.", fixed = TRUE)
  expect_match(run$text, "f_{\\mathrm{u}}\\left(X; \\lambda_{t}\\right)", fixed = TRUE)
  follow(run, from_smc(function(u, l) l * inner_g(u)))
  run = run_following("smc(particles = 12, move = metropolis(norm_rw(u, 1)))", "parameter(epsilon, [Inf, 3, 1.5, 0.6])", abc = TRUE)
  follow(run, from_smc(inner_abc))
  # importance sampling: the points stay as they were drawn, and the value is afresh from them
  from_points = function(log_g) function(g, i, before, old)
  {
    p = g$u[[i]]
    if (!is.null(old))
      expect_equal(p$u, old$u$u)
    w = exp(log_g(p$u, g$target))
    expect_equal(p$W, w / sum(w), tolerance = 1e-4)
    log(mean(w))
  }
  run = run_following("is(points = 12, anneal = inside, keep = true)", "annealing(p, [0, 0.2, 0.5, 1])")
  expect_match(run$text, "The points of a value of $X$ are drawn once and kept from one target to the next", fixed = TRUE)
  follow(run, from_points(function(u, l) l * inner_g(u)))
  run = run_following("is(points = 12, keep = true)", "parameter(epsilon, [Inf, 2, 1, 0.6])", abc = TRUE)
  follow(run, from_points(inner_abc))
})

test_that("inner samplers: what is not written out, and what stops", {
  section = "move m = metropolis(norm_rw(w, 1))"
  written = function(inner, section, call, abc = FALSE) in_inner_folder(inner_model(inner, abc), section, function(file) eval(call, list(file = file), environment()))
  mcmc = quote(ilike::write_algorithm(MCMC(file), format = "markdown"))
  walk = "smc(particles = 10, move = metropolis(norm_rw(u, 1)), sequence = annealing(p, [0, 1])"
  # in MCMC the rest of a run may be skipped, for kernels with decreasing tolerances
  text = written("smc(particles = 10, move = metropolis(norm_rw(u, 1)), sequence = parameter(epsilon, [Inf, 2, 1]))", section, mcmc, TRUE)
  expect_match(text, "the run is stopped as soon as the estimate so far", fixed = TRUE)
  expect_no_match(written(paste0(walk, ")"), section, mcmc), "the run is stopped as soon as", fixed = TRUE)
  text = written("smc(particles = 10, weighting = backward, kernel = langevin(u, 1, 0.5), sequence = annealing(p, [0, 0.3, 0.6, 1]), twisting = controlled(iterations = 1))", section, mcmc)
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "\\psi_{t}", fixed = TRUE)
  text = written("smc(particles = 10, move = metropolis(norm_rw(u, 1), smc_adapt = esjd(scale = [0.1, 3])), sequence = annealing(p, [0, 1]))", section, mcmc)
  expect_match(text, "are kept from one run of this sampler to the next", fixed = TRUE)
  expect_error(written("smc(particles = 10, move = metropolis(norm_rw(u, 1)))", section, mcmc), "needs a sequence")
  smc = c(section, "sequence = annealing(p, [0, 1])")
  expect_error(written(paste0(walk, ", anneal = inside)"), smc, quote(ilike::write_algorithm(SMC(file, number_of_particles = 10)))), "takes no sequence of its own")
  text = written("is(points = 10, random_numbers = rqmc)", section, mcmc)
  expect_length(attr(text, "not_described"), 0)
})

test_that("the LaTeX of inner samplers compiles", {
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "")
  compiles = function(inner, section, abc = FALSE)
    in_inner_folder(inner_model(inner, abc), section, function(file)
    {
      ilike::write_algorithm(SMC(file, number_of_particles = 10), file = "a.tex", standalone = TRUE)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "a.tex"), stdout = FALSE, stderr = FALSE), 0)
    })
  compiles("smc(particles = 10, move = metropolis(norm_rw(u, 1), smc_adapt = gaussian(2.38)))", c("move m = metropolis(norm_rw(w, 1))", "sequence = parameter(epsilon, [Inf, 1])", "target = cess(0.9)"), TRUE)
  compiles("smc(particles = 10, weighting = marginal, kernel = norm_rw(u, 1), sequence = annealing(q, [0, 0.5, 1]))", c("move m = metropolis(norm_rw(w, 1))", "sequence = annealing(p, [0, 1])"))
})

test_that("integrate mu with smc(..., tree = ...): the nodes in the text give the same distribution of estimates", {
  skip_on_cran()
  y = c(0.5, 1.4, -0.3)
  lines = function(tree, section = "seed = 1", m = "unif(0.1999999, 0.2000001)")
    c("data { y = [0.5, 1.4, -0.3] }", "model {", paste0("  m ~ ", m), paste0("  integrate mu with smc(particles = 6, tree = ", tree, ", sequence = annealing(p, [0, 1]))"),
      "  for (j in 1:3) mu[j] ~ norm(m, 1)", "  for (j in 1:3) y[j] ~ norm(mu[j], 0.7)", "}", "algorithm g {", paste0("  ", section), "}")
  P = 6
  # (at_root: the prior is a term of the root, as the text says)
  estimate = function(at_root)
  {
    Z = 1; root = rep(1, P)
    for (j in 1:3)
    {
      # the leaf: a_j fitted to 200 draws given m, and its term p(y_j | mu_j)
      fit = rnorm(200, 0.2, 1)
      a = c(mean(fit), sd(fit))
      x = rnorm(P, a[1], a[2])
      prior = dnorm(x, 0.2, 1)
      w = dnorm(y[j], x, 0.7) * (if (at_root) 1 else prior)
      Z = Z * mean(w)
      # the root takes a_j out again, and has the prior of mu_j
      k = sample(P, P, replace = TRUE, prob = w)
      root = root * (if (at_root) prior[k] else 1) / dnorm(x[k], a[1], a[2])
    }
    log(Z * mean(root))
  }
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  for (tree in c("node(nodes(mu))", "automatic"))
  {
    file = paste0(substr(tree, 1, 4), ".ilike")
    writeLines(lines(tree), file)
    text = suppressMessages(ilike::write_algorithm(IS(file, number_of_importance_points = 6000), format = "markdown"))
    expect_length(attr(text, "not_described"), 0)
    for (part in c("Nodes 2 to 4 hold one each of $\\mu_{1}, \\mu_{2}, \\mu_{3}$", "to 200 draws from $p\\left(\\cdot \\mid X\\right)$", "is $\\hat{Z}$ of the root. It is an unbiased estimate", "the whole of it is a term of the root"))
      expect_match(text, part, fixed = TRUE)
    suppressMessages(ilike::IS(file, number_of_importance_points = 20000, seed = 1, results_name = paste0("r_", substr(tree, 1, 4)), progress = FALSE))
    o = ilike::load_smc_output(paste0("r_", substr(tree, 1, 4)))
    set.seed(3)
    seen = o$LogWeight + o$NormalisingConstant[1] + log(nrow(o))
    expect_gt(suppressWarnings(ks.test(seen, replicate(20000, estimate(TRUE))))$p.value, 1e-3)
    expect_lt(suppressWarnings(ks.test(seen, replicate(20000, estimate(FALSE))))$p.value, 1e-4)
  }
  # the example with data that say which group a row is in
  text = suppressMessages(ilike::write_algorithm(MCMC(system.file("extdata", "lang_dc_pmmh.ilike", package = "ilike"), initial_values = list(list(tau = 1, mu0 = 0))), format = "markdown"))
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, "Nodes 2 to 5 hold one each", fixed = TRUE)
  # in a chain, whose starting value is used to find the tree
  writeLines(lines("automatic", c("move a = metropolis(norm_rw(m, 0.5))", "  termination = iterations(10)"), "norm(0, 1)"), "chain.ilike")
  expect_length(attr(suppressMessages(ilike::write_algorithm(MCMC("chain.ilike", initial_values = list(list(m = 0.3))))), "not_described"), 0)
})

test_that("integrate ... with smc(...) and a sequence of its own: the text stops where the run does", {
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  lines = function(own, factors) c("data { y = [0.4, 1.1]; z = [0.2] }", "model {", "  mu ~ norm(0, 1)", paste0("  integrate u with smc(particles = 10", own, ", kernel = norm_rw(u, 0.5))"), "  for (i in 1:2) u[i] ~ norm(mu, 1)",
                                   "  for (i in 1:2) y[i] ~ norm(u[i], 1)", "  z ~ norm(mu, s)", "}", "algorithm g {", "  move m = metropolis(norm_rw(mu, 0.5))", paste0("  sequence = parameter(s, [2, 1]", factors, ")"), "  termination = iterations(1)", "}")
  own = ", sequence = annealing(p, [0, 1])"
  # (without factors = [...] the sequence outside is taken to change every factor)
  writeLines(lines(own, ""), "m.ilike")
  expect_error(suppressMessages(ilike::write_algorithm(SMC("m.ilike", number_of_particles = 10))), "takes no sequence of its own", fixed = TRUE)
  expect_error(suppressMessages(ilike::SMC("m.ilike", number_of_particles = 10, results_name = "r")), "remove sequence", fixed = TRUE)
  writeLines(lines("", ", factors = [z]"), "m.ilike")
  expect_error(suppressMessages(ilike::write_algorithm(SMC("m.ilike", number_of_particles = 10))), "needs a sequence", fixed = TRUE)
  writeLines(lines(own, ", factors = [z]"), "m.ilike")
  expect_length(attr(suppressMessages(ilike::write_algorithm(SMC("m.ilike", number_of_particles = 10))), "not_described"), 0)
})
