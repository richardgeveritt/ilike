# write_algorithm(): delayed acceptance (screen = [...]) inside SMC. The stored particles before and
# after the moves of one target are compared with the acceptance probabilities in the text: the number
# that moved, and how far, against their expectations (found by quadrature over the proposals).

screen_y = c(0.8, 1.6, 0.3)
screen_model = function(surrogate, move, ..., sequence = "annealing(p, [0, 0.4, 1])")
  c("data { y = [0.8, 1.6, 0.3] }", "cpp {",
    "double l(const Parameters &p, const Data &d) { return -0.5*arma::accu(arma::square(d[\"y\"] - p[\"theta\"][0])); }",
    "arma::mat dl(const std::string &variable, const Parameters &p, const Data &d) { return arma::mat(1, 1, arma::fill::value(arma::accu(d[\"y\"] - p[\"theta\"][0]))); }",
    "double cheap(const Parameters &p, const Data &d) { return -1.2*std::pow(p[\"theta\"][0] - 0.2, 2.0); }",
    "arma::mat dcheap(const std::string &variable, const Parameters &p, const Data &d) { return arma::mat(1, 1, arma::fill::value(-2.4*(p[\"theta\"][0] - 0.2))); }",
    "Data sim(RandomNumberGenerator &rng, const Parameters &p) { arma::colvec x(1); x[0] = rnorm(rng, p[\"theta\"][0], 0.6); return Data(\"y\", x); }",
    "Data mean_of(const Data &d) { arma::colvec s(1); s[0] = arma::mean(arma::vectorise(d[\"y\"])); return Data(\"y\", s); }", "}",
    "model {", "  theta ~ norm(0, 1)", "  factor lik = density(log = cpp::l, gradient = cpp::dl)", surrogate, "}",
    "algorithm s {", paste0("  move m = ", move), paste0("  sequence = ", sequence), ..., "}")
screen_abc = "  surrogate s = sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = e1, tolerance = 1), simulate = cpp::sim, data = y, summaries = cpp::mean_of)"

in_screen_folder = function(lines, body)
{
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(folder, recursive = TRUE) })
  writeLines(lines, "m.ilike")
  suppressMessages(body("m.ilike"))
}
screen_run = function(lines, matches, P = 20000)
  in_screen_folder(lines, function(file)
  {
    text = ilike::write_algorithm(SMC(file, number_of_particles = P), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (match in matches)
      expect_match(text, match, fixed = TRUE)
    ilike::SMC(file, number_of_particles = P, seed = 3, results_name = "r", smc_iterations_to_store = 10)
    o = ilike::load_smc_output("r", wide = TRUE)
    before = o[o$Target == 1, ]
    after = o[o$Target == 2, ]
    list(first = before$theta_1, x = before$theta_1[after$AncestorIndex], y = after$theta_1, parameters = as.character(before$TargetParameters[1]))
  })

log_prior_of = function(x) dnorm(x, 0, 1, log = TRUE)
log_lik_of = function(x) vapply(x, function(v) -0.5 * sum((screen_y - v)^2), numeric(1))
cheap_of = function(x) -1.2 * (x - 0.2)^2
# the moves from each x with proposal N(mean(x), sd^2), and stages given as the logs of the D_k
check_moves = function(run, stages, sd = 1, mean = function(x) x, wrong = FALSE)
{
  grid = seq(-6, 7, length.out = 1301)
  h = grid[2] - grid[1]
  at_grid = lapply(stages, function(D) D(grid))
  points = seq(-5, 6, length.out = 441)
  # (as functions of x, interpolated)
  found = vapply(points, function(x)
  {
    log_r = lapply(seq_along(stages), function(k) at_grid[[k]] - stages[[k]](x) - if (k == 1) 0 else at_grid[[k - 1]] - stages[[k - 1]](x))
    log_r[[1]] = log_r[[1]] + dnorm(x, mean(grid), sd, log = TRUE) - dnorm(grid, mean(x), sd, log = TRUE)
    a = dnorm(grid, mean(x), sd) * Reduce(`*`, lapply(log_r, function(r) pmin(1, exp(r)))) * h
    c(sum(a), sum(a * (grid - x)), sum(a * (grid - x)^2))
  }, numeric(3))
  at = lapply(1:3, function(k) approx(points, found[k, ], run$x)$y)
  moved = run$y != run$x
  z = c((sum(moved) - sum(at[[1]])) / sqrt(sum(at[[1]] * (1 - at[[1]]))), (sum(run$y - run$x) - sum(at[[2]])) / sqrt(sum(at[[3]] - at[[2]]^2)))
  if (wrong) expect_gt(max(abs(z)), 5) else expect_lt(max(abs(z)), 3.5)
}
target_at = function(power) function(x) log_prior_of(x) + power * log_lik_of(x)

test_that("screens in SMC: the powers of the stages", {
  skip_on_cran()
  move = "metropolis(norm_rw(theta, 1), screen = [s])"
  run = screen_run(screen_model("  surrogate s = density(log = cpp::cheap) for lik", move), c("- $D_{2}$: $\\gamma_{t}$", "$f_{\\mathrm{s}}$ is raised to the same power as $f_{\\mathrm{lik}}$"))
  first = function(power) function(x) log_prior_of(x) + power * cheap_of(x)
  check_moves(run, list(first(0.4), target_at(0.4)))
  check_moves(run, list(first(1), target_at(0.4)), wrong = TRUE)
  check_moves(run, list(first(0.4), target_at(1)), wrong = TRUE)
  run = screen_run(screen_model("  surrogate s = density(log = cpp::cheap)", move), "$f_{\\mathrm{s}}$ is not raised to a power")
  check_moves(run, list(first(1), target_at(0.4)))
  # a stage without the prior, and one with a factor of the target
  run = screen_run(screen_model("  surrogate s = density(log = cpp::cheap) for lik", "metropolis(norm_rw(theta, 1), screen = [[s], [lik]], screen_prior = false)"), "in 3 stages")
  check_moves(run, list(function(x) 0.4 * cheap_of(x), function(x) 0.4 * log_lik_of(x), target_at(0.4)))
})

test_that("screens in SMC: a proposal with the gradient of some factors, and a fitted surrogate", {
  skip_on_cran()
  drift = "metropolis_hastings(langevin(theta, cov = 1, scale = 0.6), screen = [s], gradient = [theta, s])"
  run = screen_run(screen_model("  surrogate s = density(log = cpp::cheap, gradient = cpp::dcheap) for lik", drift),
                   c("\\nabla \\log G\\left(\\theta\\right)", "the proposal uses the gradient of these factors only"))
  stages = list(function(x) log_prior_of(x) + 0.4 * cheap_of(x), target_at(0.4))
  check_moves(run, stages, sd = sqrt(0.6), mean = function(x) x + 0.3 * (-x - 0.4 * 2.4 * (x - 0.2)))
  check_moves(run, stages, sd = sqrt(0.6), mean = function(x) x + 0.3 * (-x + 0.4 * (sum(screen_y) - 3 * x)), wrong = TRUE)
  # fitted to a likelihood that is not quadratic
  lines = screen_model("  surrogate s = fitted(lik, variables = [theta])", "metropolis(norm_rw(theta, 1), screen = [s])", sequence = "annealing(p, [0, 0.9, 1])")
  lines[3] = "double l(const Parameters &p, const Data &d) { return -std::exp(1.5*p[\"theta\"][0]); }"
  run = screen_run(lines, c("Fit the surrogates of the moves with delayed acceptance", "a quadratic function, fitted to the values of $\\log f_{\\mathrm{lik}}$"))
  lik = function(x) -exp(1.5 * x)
  # (all the particles count alike, before they are resampled)
  fit_to = function(points)
  {
    F = cbind(1, points, points^2)
    c = solve(crossprod(F) + 1e-8 * max(1, sum(diag(crossprod(F))) / 3) * diag(3), crossprod(F, lik(points)))
    function(x) as.vector(cbind(1, x, x^2) %*% c)
  }
  fit = fit_to(run$first)
  target = function(x) log_prior_of(x) + 0.9 * lik(x)
  check_moves(run, list(function(x) log_prior_of(x) + 0.9 * fit(x), target))
  check_moves(run, list(function(x) log_prior_of(x) + fit(x), target), wrong = TRUE)
  after = fit_to(run$x)
  check_moves(run, list(function(x) log_prior_of(x) + 0.9 * after(x), target), wrong = TRUE)
})

test_that("screens in SMC: the tolerance of the first stage, chosen from the particles", {
  skip_on_cran()
  # the expected number of proposals that pass the first stage at a tolerance, from the points x
  passing = function(x, epsilon)
  {
    grid = seq(-8, 8, length.out = 641)
    near = function(t) pnorm(0.9 + epsilon, t, 0.6) - pnorm(0.9 - epsilon, t, 0.6)
    sum(vapply(split(x, cut(x, 400)), function(b) if (length(b) == 0) 0 else { m = mean(b); length(b) * sum(dnorm(grid, m) * near(grid) * (1 - near(m) + near(m) * pmin(1, exp(log_prior_of(grid) - log_prior_of(m))))) * 0.025 }, numeric(1)))
  }
  for (reuse in c("", ", reuse = true"))
    in_screen_folder(screen_model(screen_abc, paste0("metropolis(norm_rw(theta, 1), screen = [s], smc_adapt = pass(e1, 5000", reuse, "))")), function(file)
    {
      text = ilike::write_algorithm(SMC(file, number_of_particles = 20000), format = "markdown")
      expect_length(attr(text, "not_described"), 0)
      expect_match(text, "Choose the tolerance of the first stage of the moves with delayed acceptance", fixed = TRUE)
      expect_match(text, "\\alpha_{1, i}\\left(\\epsilon\\right) \\ge 5000$", fixed = TRUE)
      expect_match(text, if (nzchar(reuse)) "Use $Y_{i}$ as the first proposal of particle $i$" else "The $Y_{i}$ are not used again.", fixed = TRUE)
      ilike::SMC(file, number_of_particles = 20000, seed = 3, results_name = "r", smc_iterations_to_store = 10)
      o = ilike::load_smc_output("r", wide = TRUE)
      # (the tolerance is written with the next target)
      epsilon = as.numeric(sub(".*e1=([^;]*);.*", "\\1", o$TargetParameters[o$Target == 2][1]))
      x = o$theta_1[o$Target == 1]
      # (copies of a particle share its simulation)
      expect_lt(abs(passing(x[o$AncestorIndex[o$Target == 2]], epsilon) - 5000), 6 * sqrt(5000))
      # not from the particles before they are resampled
      expect_gt(abs(passing(x, epsilon) - 5000), 10 * sqrt(5000))
    })
})

test_that("screens in SMC: estimated surrogates, other sequences, and the LaTeX", {
  skip_on_cran()
  estimated = "the value of $f_{\\mathrm{s}}$ at the current point is estimated again"
  move = function(more) paste0("metropolis(norm_rw(theta, 1), screen = [s]", more, ")")
  text = function(lines, ...) in_screen_folder(lines, function(file)
  {
    out = ilike::write_algorithm(SMC(file, number_of_particles = 10), format = "markdown")
    expect_length(attr(out, "not_described"), 0)
    if (Sys.which("pdflatex") != "")
    {
      ilike::write_algorithm(SMC(file, number_of_particles = 10), file = "a.tex", standalone = TRUE)
      expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "a.tex"), stdout = FALSE, stderr = FALSE), 0)
    }
    as.character(out)
  })
  one = text(screen_model(screen_abc, move("")))
  expect_match(one, "is not made again until a proposal is accepted", fixed = TRUE)
  expect_false(grepl(estimated, one, fixed = TRUE))
  expect_match(text(screen_model(screen_abc, move(", refresh = true"))), estimated, fixed = TRUE)
  text(screen_model("  surrogate s = fitted(lik, variables = [theta])", move("")))
  text(screen_model(screen_abc, move(", smc_adapt = pass(e1, 5)")))
  # moves with other options are still listed
  in_screen_folder(screen_model("  surrogate s = density(log = cpp::cheap)", move(""), sequence = "annealing(p, [0, 1, 5], objective = posterior)"), function(file)
    expect_match(paste(attr(ilike::write_algorithm(SMC(file, number_of_particles = 10)), "not_described"), collapse = " "), "move", fixed = TRUE))
})


test_that("a surrogate fitted along the chains of MCMC(): its fits, and what a chain leaves for the next", {
  skip_on_cran()
  # a likelihood that is not quadratic, so that the fit matters
  log_lik = function(x) -0.5 * (x - 1)^2 - 0.4 * x^4
  lines = c("cpp {", "double l(const Parameters &p, const Data &d) { double x = p[\"theta\"][0]; return -0.5*std::pow(x - 1.0, 2.0) - 0.4*std::pow(x, 4.0); }", "}",
            "model {", "  theta ~ norm(0, 1)", "  factor lik = density(log = cpp::l)", "  surrogate s = fitted(lik, variables = [theta])", "}",
            "algorithm g {", "  move m = metropolis(norm_rw(theta, 1.5), screen = [s])", "  termination = iterations(12)", "}")
  n = 5000
  chains = function(fresh)
  {
    last = numeric(0)
    t(vapply(seq_len(n), function(chain) {
      kept = if (fresh) numeric(0) else last
      s = function(x) if (length(kept) == 0) 0 else sum(c(1, x, x^2) * kept)
      x = 1.5; here = 0; rows = NULL; out = numeric(12)
      for (i in 1:12)
      {
        y = x + 1.5 * rnorm(1)
        prior = dnorm(y, log = TRUE) - dnorm(x, log = TRUE)
        there = s(y)
        if ((log(runif(1)) < prior + there - here) && (log(runif(1)) < log_lik(y) - log_lik(x) - there + here)) { x = y; here = there }
        rows = c(rows, x)
        if ((i %in% c(1, 2, 4, 8)) && (i >= 6))
        {
          F = cbind(1, rows, rows^2)
          G = crossprod(F)
          kept = last <<- solve(G + 1e-8 * max(1, sum(diag(G)) / 3) * diag(3), crossprod(F, log_lik(rows)))
          here = s(x)
        }
        out[i] = x
      }
      out
    }, numeric(12)))
  }
  in_screen_folder(lines, function(file)
  {
    text = ilike::write_algorithm(MCMC(file, number_of_chains = 3, initial_values = rep(list(list(theta = 1.5)), 3)), format = "markdown")
    expect_length(attr(text, "not_described"), 0)
    for (part in c("is fitted along the chain", "When $n$ is a power of 2", "a chain starts with the $c$ that the one before it left"))
      expect_match(text, part, fixed = TRUE)
    expect_match(ilike::write_algorithm(MCMC(file, burn_in = 5, initial_values = list(list(theta = 1.5))), format = "markdown"), "After each iteration $n \\le B$", fixed = TRUE)
    ilike::MCMC(file, number_of_chains = n, initial_values = rep(list(list(theta = 1.5)), n), seed = 2, results_name = "r", progress = FALSE)
    o = ilike::load_mcmc_output("r")
    seen = matrix(o$Value[order(o$Iteration, o$Chain)], n)
    set.seed(5)
    simulated = chains(FALSE)
    set.seed(6)
    apart = chains(TRUE)
    changes = function(x, last) rowSums(cbind(x[, 1] != 1.5, x[, 2:last] != x[, 1:(last - 1)]))
    p = function(a, b, last) { t = cbind(tabulate(changes(a, last) + 1, 13), tabulate(changes(b, last) + 1, 13)); suppressWarnings(chisq.test(t[rowSums(t) > 20, ]))$p.value }
    expect_gt(p(seen, simulated, 7), 1e-3)
    expect_gt(p(seen, simulated, 12), 1e-3)
    expect_gt(suppressWarnings(ks.test(seen[, 12], simulated[, 12]))$p.value, 1e-3)
    # chains that each start without a fit are different ones
    expect_lt(p(seen, apart, 7), 1e-6)
  })
})
