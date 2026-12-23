# write_algorithm() for proposals made by fit_proposal(), in IS(), SMC() and
# MFDS(correct = TRUE): the weights are recomputed from the formulas in the text.

in_folder = function(lines, body)
{
  file = tempfile(fileext = ".ilike")
  writeLines(lines, file)
  folder = tempfile()
  dir.create(folder)
  old = setwd(folder)
  on.exit({ setwd(old); unlink(c(folder, file), recursive = TRUE) })
  suppressMessages(body(file))
}
described = function(text, ...)
{
  expect_length(attr(text, "not_described"), 0)
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
}
log_t = function(u, m, C, nu)
{
  d = length(m)
  z = colSums(solve(t(chol(C)), t(u) - m)^2)
  if (is.infinite(nu)) return(-0.5 * z - 0.5 * d * log(2 * pi) - 0.5 * log(det(C)))
  lgamma((nu + d) / 2) - lgamma(nu / 2) - 0.5 * d * log(nu * pi) - 0.5 * log(det(C)) - (nu + d) / 2 * log(1 + z / nu)
}

y = c(0.3, 1.4, 0.9)
lines = c("data { y = [0.3, 1.4, 0.9] }", "model {", "  a ~ norm(0.5, 2)", "  b ~ lnorm(0.2, 0.6)", "  for (i in 1:3) y[i] ~ norm(a + i*b, 0.8)", "}")
log_prior = function(x) dnorm(x[, 1], 0.5, 2, log = TRUE) + dlnorm(x[, 2], 0.2, 0.6, log = TRUE)
log_lik = function(x) rowSums(sapply(1:3, function(i) dnorm(y[i], x[, 1] + i * x[, 2], 0.8, log = TRUE)))
points_of = function(o) { o = o[order(o$Particle), ]; list(x = cbind(o$Value[o$ParameterName == "a"], o$Value[o$ParameterName == "b"]), l = o$LogWeight[o$ParameterName == "a"], part = o$Value[o$ParameterName == "component"], target = o$Target[o$ParameterName == "a"]) }
# log q of the text; fitted: the points it was fitted to, on the scale (a, log b), and their weights
log_q = function(p, fitted, W, nu)
{
  m = colSums(fitted * W)
  centred = sweep(fitted, 2, m)
  C = crossprod(centred * sqrt(W)) / (1 - sum(W^2))
  first = log_t(cbind(p$x[, 1], log(p$x[, 2])), m, C, nu) - log(p$x[, 2])
  if (length(p$part) == 0) return(first)
  c2 = mean(p$part == 2)
  log((1 - c2) * exp(first) + c2 * exp(log_prior(p$x)))
}

test_that("MFDS(correct = TRUE): the proposal, the weights and the evidence in the text are the engine's", {
  skip_on_cran()
  for (case in list(list(df = 5, prior_weight = 0.1), list(df = Inf, prior_weight = 0)))
    in_folder(lines, function(file)
    {
      described(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 12, correct = TRUE, draws = 300, df = case$df, prior_weight = case$prior_weight), format = "markdown"), "## The correction", "$P = 300$",
                "&= \\log b", "\\left|\\frac{\\partial z}{\\partial X}\\right|", if (case$prior_weight > 0) c("t_{\\nu}", "c_{2} \\, p\\left(X\\right)", "stratified") else "A normal proposal (df = Inf)")
      expect_length(list.files(), 0)
      fit = ilike::MFDS(file, results_name = "r", number_of_ensemble_members = 12, correct = TRUE, draws = 300, df = case$df, prior_weight = case$prior_weight, seed = 3)
      o = ilike::load_enk_output("r")
      o = o[o$Target == max(o$Target), ]
      members = cbind(o$Value[o$ParameterName == "a"][order(o$Particle[o$ParameterName == "a"])], log(o$Value[o$ParameterName == "b"][order(o$Particle[o$ParameterName == "b"])]))
      p = points_of(ilike::load_smc_output(file.path("r", "corrected")))
      expect_equal(nrow(p$x), 300)
      if (case$prior_weight > 0) expect_equal(mean(p$part == 2), 0.1, tolerance = 0.05)
      w = log_prior(p$x) + log_lik(p$x) - log_q(p, members, rep(1 / 12, 12), case$df)
      expect_equal(p$l, w - log(sum(exp(w))), tolerance = 1e-6)
      expect_equal(as.numeric(attr(fit, "importance_log_evidence")), log(mean(exp(w))), tolerance = 1e-6)
    })
})

test_that("IS() and SMC() with a fitted proposal: the text's weights are the engine's", {
  skip_on_cran()
  in_folder(lines, function(file)
  {
    # fitted to a weighted sample
    ilike::IS(file, number_of_importance_points = 400, results_name = "first", seed = 1)
    before = points_of(ilike::load_smc_output("first"))
    fitted = cbind(before$x[, 1], log(before$x[, 2]))
    W = exp(before$l) / sum(exp(before$l))
    q = ilike::fit_proposal("first", df = 7, prior_weight = 0.2)
    described(ilike::write_algorithm(IS(file, number_of_importance_points = 250, proposal = q), format = "markdown"), "over the 400 points that the proposal was fitted to, with their weights", "$\\nu = 7$", "$\\rho = 0.2$")
    z = ilike::IS(file, number_of_importance_points = 250, proposal = q, results_name = "second", seed = 2)
    p = points_of(ilike::load_smc_output("second"))
    w = log_prior(p$x) + log_lik(p$x) - log_q(p, fitted, W, 7)
    expect_equal(p$l, w - log(sum(exp(w))), tolerance = 1e-6)
    expect_equal(as.numeric(z), log(mean(exp(w))), tolerance = 1e-6)
    # SMC from the same proposal: the first weights are its target over q
    writeLines(c(readLines(file), "algorithm s {", "  sequence = annealing(p, [0, 0.4, 1])", "  move m = metropolis(mvnorm_rw([a, b], diag(2)), transform = [log(b)])", "}"), file)
    described(ilike::write_algorithm(SMC(file, number_of_particles = 200, proposal = q), format = "markdown"), "a proposal fitted to another run", "q\\left(X\\right)^{1 - \\lambda_{t}}", "from part $L_{i}$ of the proposal")
    ilike::SMC(file, number_of_particles = 200, proposal = q, results_name = "third", seed = 3, smc_iterations_to_store = 5, progress = FALSE)
    o = ilike::load_smc_output("third")
    p = points_of(o[o$Target == 1, ])
    w = 0.4 * (log_prior(p$x) + log_lik(p$x) - log_q(p, fitted, W, 7))
    expect_equal(p$l, w - log(sum(exp(w))), tolerance = 1e-6)
  })
  # a model without bounds: the fitted mean and covariance are written as numbers
  in_folder(c("data { y = 1.4 }", "model {", "  a ~ norm(0.5, 2)", "  y ~ norm(a, 1)", "}"), function(file)
  {
    q = ilike::fit_proposal(data.frame(ParameterName = "a", Dimension = 1, Particle = 1:4, Value = c(1, 2, 0, 1.5)), prior_weight = 0)
    described(ilike::write_algorithm(IS(file, number_of_importance_points = 50, proposal = q), format = "markdown"), "$1.125$", "$0.729167", "q\\left(X\\right) &= t_{\\nu}\\left(X; m, C\\right)")
  })
})

test_that("a correction that cannot be made stops the text, and the LaTeX compiles", {
  skip_on_cran()
  simulator = c("cpp {", "Data sim(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", p[\"a\"][0] + rnorm(rng)); }", "}", "data { y = 0.8 }", "model {", "  a ~ norm(0.5, 1)", "  factor o = sbi(simulate = cpp::sim, data = y)", "}")
  in_folder(simulator, function(file) expect_error(ilike::write_algorithm(MFDS(file, number_of_ensemble_members = 30, number_of_iterations = 5, correct = TRUE)), "not a simulator alone", fixed = TRUE))
  skip_if(Sys.which("pdflatex") == "")
  tex = tempfile(fileext = ".tex")
  on.exit(unlink(sub("tex$", "*", tex)))
  suppressMessages(writeLines(ilike::write_algorithm(MFDS(system.file("extdata", "lang_mfds.ilike", package = "ilike"), correct = TRUE), standalone = TRUE), tex))
  expect_equal(system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", paste0("-output-directory=", dirname(tex)), tex), stdout = FALSE, stderr = FALSE), 0)
})
