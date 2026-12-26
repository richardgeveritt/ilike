# write_model(): state-space models, Gaussian data models, likelihoods made by
# simulation or by a filter, variables integrated out, fields and spectra. Each
# formula is checked by computing it here, from what the text says, and
# comparing with the engine's value.

model_file = function(lines)
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  f
}
text_of = function(f, ...)
{
  text = ilike::write_model(f, format = "markdown", ...)
  expect_length(attr(text, "not_described"), 0)
  text
}
normal_log_density = function(x, m, C)
  -0.5 * (length(x) * log(2 * pi) + as.numeric(determinant(C)$modulus) + sum((x - m) * solve(C, x - m)))

test_that("a state-space model is written with its times, its data's rows and the uses of its transition", {
  skip_on_cran()
  f = model_file(c("data { y = [9, 0.5, 1.0, 0.2] }",
                   "model {",
                   "  x ~ norm(0.3, 1.2)",
                   "  transition x = linear_gaussian(matrix = 0.9, covariance = dt * t)",
                   "  factor obs = linear_gaussian(y, x, matrix = 0.5 * t, covariance = 0.4)",
                   "  time = ssm(i, 1, 3, t, 1, dt, 0.5, 2)",
                   "}"))
  text = text_of(f)
  expect_match(text, "x_{1} &\\sim \\mathcal{N}\\left(0.3, 1.2^{2}\\right)", fixed = TRUE)
  expect_match(text, "x_{i} &\\sim \\mathcal{N}\\left(0.9 \\, x_{i - 1}, \\mathrm{dt} \\, t_{i}\\right), && i = 2, 3", fixed = TRUE)
  expect_match(text, "y_{i} &\\sim \\mathcal{N}\\left(0.5 \\, t_{i} \\, x_{i}, 0.4\\right), && i = 1, 2, 3", fixed = TRUE)
  expect_match(text, "$t_{i} = 1 + 0.5 \\, \\left(i - 1\\right)$. The data at index $i$ are row $i + 1$ of each data variable", fixed = TRUE)
  expect_match(text, "$\\mathrm{dt} = 0.5 / 2$ is the time that one use of the transition takes. The transition is made 2 times in turn", fixed = TRUE)
  expect_match(text, "Observed: $y_{1}, \\ldots, y_{3}$. Unknown: $x_{1}, \\ldots, x_{3}$.", fixed = TRUE)
  # the joint normal distribution of the observations, from the text alone
  time = function(i) 1 + 0.5 * (i - 1)
  step = 0.5 / 2
  m = 0.3
  C = matrix(1.2^2)
  for (i in 2:3)
  {
    # (two uses: x_i = 0.9^2 x_{i - 1} + noise)
    last = nrow(C)
    across = 0.9^2 * C[last, ]
    own = 0.9^4 * C[last, last] + (0.9^2 + 1) * step * time(i)
    C = rbind(cbind(C, across), c(across, own))
    m = c(m, 0.9^2 * m[last])
  }
  H = diag(0.5 * time(1:3))
  expect_equal(as.numeric(ilike::KF(f)), normal_log_density(c(0.5, 1.0, 0.2), as.vector(H %*% m), H %*% unname(C) %*% H + 0.4 * diag(3)), tolerance = 1e-8)
})

test_that("a state of several variables, a random walk and nodes are at the times they hold", {
  f = model_file(c("data { y = [[1, 2], [0.5, 1], [2, 3]]; w = [1, 2, 3]; k = 5 }",
                   "model {",
                   "  x ~ norm(0, 1)", "  v ~ norm(0, 1)", "  g ~ norm(0, 1)",
                   "  transition x = linear_gaussian(state = [x, v], matrix = [[0.7, 0.3]], covariance = 0.5)",
                   "  transition v = linear_gaussian(state = [x, v], matrix = [[0.4, 0.5]], covariance = 0.2, given = [x])",
                   "  transition g = norm_rw(g, 0.2, lower = 0)",
                   "  m <- exp(x) * k",
                   "  for (j in 1:2) y[j] ~ norm(m + g[1], 1)",
                   "  factor obs = density(log = cpp::f, previous = [x])",
                   "  factor h += -0.5 * (w - x)^2",
                   "  time = ssm(i, 0, 2, t, 0, dt, 1, 1)", "}",
                   "cpp { double f(const Parameters &p, const Data &d) { return 0.0; } }"))
  text = text_of(f, code = FALSE)
  expect_match(text, "x_{i} &\\sim \\mathcal{N}\\left(\\begin{pmatrix} 0.7 & 0.3 \\end{pmatrix} \\, \\begin{pmatrix} x_{i - 1} \\\\ v_{i - 1} \\end{pmatrix}, 0.5\\right), && i = 1, 2", fixed = TRUE)
  # (v reads the new value of x)
  expect_match(text, "\\begin{pmatrix} 0.4 & 0.5 \\end{pmatrix} \\, \\begin{pmatrix} x_{i} \\\\ v_{i - 1} \\end{pmatrix}", fixed = TRUE)
  expect_match(text, "g_{i} &\\sim \\mathcal{N}_{\\left[0, \\infty\\right]}\\left(g_{i - 1}, 0.2^{2}\\right)", fixed = TRUE)
  # (k has fewer values than there are times: it is the same at each)
  expect_match(text, "m_{i} &= \\exp\\left(x_{i}\\right) \\, k, && i = 0, 1, 2", fixed = TRUE)
  expect_match(text, "y_{i, j} &\\sim \\mathcal{N}\\left(m_{i} + g_{i, 1}, 1\\right), && i = 0, 1, 2, \\; j = 1, 2", fixed = TRUE)
  expect_match(text, "\\log f_{\\mathrm{h}, i} &= -0.5 \\, \\left(w_{i} - x_{i}\\right)^{2}, && i = 0, 1, 2", fixed = TRUE)
  expect_match(text, "which also reads $x_{i - 1}$ (at the first index there is no such factor)", fixed = TRUE)
})

test_that("a model that imports another has it written after it, and what a filter's likelihood is", {
  text = text_of(system.file("extdata", "lang_algorithmic_pf.ilike", package = "ilike"))
  expect_match(text, "`pf(inner)`: the density of the data under the model `inner` (imported, and written below) given the parameters, with that model's states integrated out. It is estimated, without bias, by a particle filter.", fixed = TRUE)
  expect_match(text, "## Model `inner`: statements", fixed = TRUE)
  expect_match(text, "y_{i} &\\sim \\mathcal{N}\\left(\\mathrm{data\\_matrix} \\, x_{i}, \\mathrm{data\\_covariance}\\right)", fixed = TRUE)
  expect_match(text, "arma::mat transition_matrix", fixed = TRUE)
  text = text_of(system.file("extdata", "lang_unbiased_smoothing.ilike", package = "ilike"))
  expect_match(text, "Unknown: $a$, $x$.", fixed = TRUE)
  text = text_of(system.file("extdata", "lang_delayed_acceptance.ilike", package = "ilike"))
  expect_match(text, "proportional to the product of the densities of the variables with distributions and $f_{\\mathrm{filt}}$.", fixed = TRUE)
})

test_that("likelihoods from simulations are the expectations the text gives", {
  skip_on_cran()
  y = c(1.3, 0.2)
  f = model_file(c("data { y = [1.3, 0.2] }",
                   "model {",
                   "  theta ~ norm(0, 3)",
                   "  factor u = sbi(euclidean_uniform_abc(400000, e1, 0.8, scale_variable = q, scale = [1, 2]), simulate = cpp::s, data = y)",
                   "  factor l = sbi(lp_uniform_abc(400000, e2, 0.8, 1), simulate = cpp::s, data = y)",
                   "  factor g = sbi(gaussian_abc(400000, e3, 0.5), simulate = cpp::s, data = y)",
                   "  factor s = sbi(sl(400000), simulate = cpp::s, data = y)",
                   "  factor e = sbi(energy_score(4000), simulate = cpp::one, data = y, rate = 2)",
                   "  factor k = sbi(kernel_score(4000, 1.5), simulate = cpp::one, data = y)",
                   "  factor d = sbi(mmd(4000, 1.5), simulate = cpp::one, data = y)",
                   "}",
                   "cpp {",
                   "Data s(RandomNumberGenerator &rng, const Parameters &p) { arma::colvec x(2); for (int i = 0; i < 2; ++i) x[i] = rnorm(rng, p[\"theta\"][0], 1.0); return Data(\"y\", x); }",
                   "Data one(RandomNumberGenerator &rng, const Parameters &p) { return Data(\"y\", rnorm(rng, p[\"theta\"][0], 1.0)); }",
                   "}"))
  text = text_of(f)
  expect_match(text, "\\sqrt{\\sum_{l} \\left((D^{*}_{l} - D_{l}) / \\sigma_{l}\\right)^{2}} \\le e_{1}$", fixed = TRUE)
  expect_match(text, "\\sum_{l} \\left|D^{*}_{l} - D_{l}\\right| \\le e_{2}$", fixed = TRUE)
  expect_match(text, "of $\\mathcal{N}(D^{*}, e_{3}^{2} \\, \\mathbf{I})$", fixed = TRUE)
  expect_match(text, "$\\log f_{\\mathrm{e}} = -2 \\, \\sum_{r} \\left(2 \\, E\\|z - o_{r}\\| - E\\|z - z'\\|\\right)$", fixed = TRUE)
  theta = 0.6
  recipe = ilike::compile(f)
  value = function(k) as.numeric(ilike::evaluate_log(recipe, parameters = list(theta = theta), index = k, seed = 3))
  # E K for the uniform kernels: the probability of the region over its volume, by quadrature
  mass = function(inside_half_width, r)
  {
    x = seq(-r, r, length.out = 20001)
    half = inside_half_width(x)
    sum(dnorm(y[1] + x, theta) * (pnorm(y[2] + half, theta) - pnorm(y[2] - half, theta))) * (x[2] - x[1])
  }
  expect_equal(value(2), log(mass(function(x) 2 * sqrt(pmax(0, 0.8^2 - x^2)), 0.8) / (pi * 0.8^2 * 2)), tolerance = 0.01)
  expect_equal(value(3), log(mass(function(x) 0.8 - abs(x), 0.8) / (2 * 0.8^2)), tolerance = 0.01)
  expect_equal(value(4), sum(dnorm(y, theta, sqrt(1 + 0.5^2), log = TRUE)), tolerance = 0.01)
  expect_equal(value(5), sum(dnorm(y, theta, 1, log = TRUE)), tolerance = 0.01)
  # E|z - o| for a normal z, and |z - z'| with variance 2
  distance = function(m, v) sqrt(2 * v / pi) * exp(-m^2 / (2 * v)) + m * (1 - 2 * pnorm(-m / sqrt(v)))
  expect_equal(value(6), -2 * sum(2 * distance(theta - y, 1) - distance(0, 2)), tolerance = 0.03)
  kernel = function(m, v) 1.5 / sqrt(1.5^2 + v) * exp(-m^2 / (2 * (1.5^2 + v)))
  expect_equal(value(7), -sum(kernel(0, 2) - 2 * kernel(theta - y, 1)), tolerance = 0.03)
  expect_equal(value(8), -2 * (kernel(0, 2) + exp(-diff(y)^2 / (2 * 1.5^2)) - sum(kernel(theta - y, 1))), tolerance = 0.05)
})

test_that("variables integrated out are in the integral the text gives", {
  skip_on_cran()
  model = function(how) c("data { y = [0.4, 1.9, 1.1] }", "model {", "  m ~ norm(0, 2)", "  for (i in 1:3) u[i] ~ norm(m, 0.8)",
                          "  for (i in 1:3) y[i] ~ norm(u[i], 0.5)", paste("  integrate u with", how), "}")
  exact = normal_log_density(c(0.4, 1.9, 1.1), rep(0.7, 3), diag(0.8^2 + 0.5^2, 3)) + dnorm(0.7, 0, 2, log = TRUE)
  for (how in c("laplace()", "conjugate", "is(points = 20000, by = element)"))
  {
    f = model_file(model(how))
    text = text_of(f)
    expect_match(text, "Unknown: $m$. Integrated out: $u$.", fixed = TRUE)
    expect_match(text, "proportional to the product of the densities of the variables with distributions, integrated over $u$. The integral over $u$ is", fixed = TRUE)
    expect_equal(as.numeric(ilike::evaluate_log(f, parameters = list(m = 0.7), seed = 1)), exact, tolerance = if (startsWith(how, "is")) 0.01 else 1e-6)
  }
  expect_match(text, "the average, over $20000$ draws of $u$ from its distribution above, of the densities that read it. This is done for each element of $u$ apart", fixed = TRUE)
})

test_that("a reparameterised model's unknowns, and the subspace the text describes", {
  skip_on_cran()
  lines = c("constants { vector one = rep(1, 3) }", "data { ybar = 0.4 }", "model {", "  theta ~ mvnorm([1, 0, -1], [[2, 0.5, 0], [0.5, 1, 0.2], [0, 0.2, 1.5]])",
            "  reparameterise theta = active_subspace(active = a, inactive = i, k = 0.9, draws = 50, seed = 2)",
            "  g <- t(one) %*% theta", "  ybar ~ norm(g[1], 0.5)", "}")
  f = model_file(lines)
  text = text_of(f)
  expect_match(text, "\\theta &= A \\, a + B \\, i", fixed = TRUE)
  expect_match(text, "Unknown: $a$, $i$.", fixed = TRUE)
  expect_match(text, "the smallest number of eigenvalues that add up to at least $0.9$ of the sum of them all", fixed = TRUE)
  recipe = ilike::compile(f)
  A = recipe$reparameterisation$A
  B = recipe$reparameterisation$B
  # one direction, that of the gradient, which is a multiple of (1, 1, 1)
  expect_equal(abs(as.vector(A)), rep(1 / sqrt(3), 3), tolerance = 1e-8)
  a = 0.3
  i = c(-0.5, 0.8)
  theta = as.vector(A * a + B %*% i)
  S = rbind(c(2, 0.5, 0), c(0.5, 1, 0.2), c(0, 0.2, 1.5))
  expect_equal(as.numeric(ilike::evaluate_log(recipe, parameters = list(a = a, i = i))),
               normal_log_density(theta, c(1, 0, -1), S) + dnorm(0.4, sum(theta), 0.5, log = TRUE), tolerance = 1e-8)
})

test_that("copies, fields, partitions, kernels and spectra have the densities in the text", {
  skip_on_cran()
  # pro: the mixture over the copies
  f = model_file(c("data { y = [-1, 0.5, 2] }", "model {", "  mu ~ norm(0, 3)", "  for (i in 1:3) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 2, rate = 1.5)", "}"))
  expect_match(text_of(f), "\\prod_{l} \\left(\\frac{1}{2} \\sum_{j = 1}^{2} p_{l, j}\\right)^{1.5}", fixed = TRUE)
  mu = c(-0.5, 1.2)
  y = c(-1, 0.5, 2)
  expect_equal(as.numeric(ilike::evaluate_log(f, parameters = list(mu = mu))),
               sum(dnorm(mu, 0, 3, log = TRUE)) + 1.5 * sum(log(0.5 * dnorm(y, mu[1]) + 0.5 * dnorm(y, mu[2]))), tolerance = 1e-8)

  f = model_file(c("data { E = [[1, 2], [2, 3], [3, 4], [2, 4]]; nb = [[2, 0], [1, 3], [2, 0]]; nn = [1, 2, 1]; y = [0.2, 0.5, -0.4, 1.0, 0.3, 0.1, -0.7, 0.9] }",
                   "model {",
                   "  s ~ gamma(2, 1)", "  x ~ besag(E, s, 4)", "  z ~ pitman_yor(1.3, 0.2, 5)", "  w ~ dirichlet_process(0.7, 4)", "  b ~ ising(0.6, nb, nn, field = 0.3)", "  q ~ potts(0.8, 3, nb, nn)",
                   "  c ~ norm(0, 1)", "  for (j in 1:2) r[j] <- c + j", "  p ~ unif(-1, 1)", "  y ~ whittle(ar_spectrum(p, s), mean = c)", "}"))
  text = text_of(f)
  recipe = ilike::compile(f)
  start = list(s = 1.4, x = c(0.1, -0.3, 0.4, 0.2), z = c(1, 1, 3, 1, 5), w = c(2, 2, 2, 1), b = c(1, 0, 0), q = c(2, 2, 3), c = 0.2, p = 0.4)
  value = function(...) { new = list(...); at = start; at[names(new)] = new; as.numeric(ilike::evaluate_log(recipe, parameters = at)) }
  change = function(...) value(...) - value()
  # besag, whose density is known up to a constant (c = 1 part)
  E = rbind(c(1, 2), c(2, 3), c(3, 4), c(2, 4))
  besag = function(x) -sum((x[E[, 1]] - x[E[, 2]])^2) / (2 * 1.4^2)
  x = c(1, 0, 0.5, -0.2)
  expect_equal(change(x = x), besag(x) - besag(start$x), tolerance = 1e-8)
  partition = function(z, alpha, d)
  {
    n = length(z); m = as.vector(table(z)); J = length(m)
    lfactorial(n - J) - lfactorial(n) + sum(log(alpha + (0:(J - 1)) * d)) - sum(log(alpha + 0:(n - 1))) + sum(unlist(lapply(m, function(k) if (k > 1) log(1:(k - 1) - d))))
  }
  z = c(2, 2, 2, 1, 1)
  expect_equal(change(z = z), partition(z, 1.3, 0.2) - partition(start$z, 1.3, 0.2), tolerance = 1e-8)
  w = c(1, 4, 3, 2)
  expect_equal(change(w = w), partition(w, 0.7, 0) - partition(start$w, 0.7, 0), tolerance = 1e-8)
  neighbours = list(2, c(1, 3), 2)
  ising = function(b) { s = 2 * b - 1; 0.3 * sum(sapply(1:3, function(i) s[i] * sum(s[neighbours[[i]]]))) + 0.3 * sum(s) }
  potts = function(q) 0.4 * sum(sapply(1:3, function(i) sum(q[i] == q[neighbours[[i]]])))
  expect_equal(change(b = c(1, 1, 0)), ising(c(1, 1, 0)) - ising(start$b), tolerance = 1e-8)
  expect_equal(change(q = c(1, 1, 1)), potts(c(1, 1, 1)) - potts(start$q), tolerance = 1e-8)
  # the Whittle likelihood of a series with a mean, n even
  y = c(0.2, 0.5, -0.4, 1.0, 0.3, 0.1, -0.7, 0.9)
  whittle = function(p, m)
  {
    n = 8; k = 0:4; o = 2 * pi * k / n
    I = sapply(o, function(u) Mod(sum(y * exp(-1i * u * (1:n))))^2 / (2 * pi * n))
    I[1] = n * (mean(y) - m)^2 / (2 * pi)
    g = 1.4 / (2 * pi) * Mod(1 - p * exp(-1i * o))^-2
    -n / 2 * log(2 * pi) - sum(c(0.5, 1, 1, 1, 0.5) * (log(2 * pi * g) + I / g))
  }
  expect_equal(change(p = -0.3), whittle(-0.3, 0.2) - whittle(0.4, 0.2), tolerance = 1e-8)
  expect_equal(change(c = 0.9), whittle(0.4, 0.9) - whittle(0.4, 0.2) + dnorm(0.9, log = TRUE) - dnorm(0.2, log = TRUE), tolerance = 1e-8)
  expect_match(text, "$\\frac{1}{Z} \\exp\\left(\\frac{\\beta}{2} \\sum_{i} \\sum_{k = 1}^{m_{i}} s_{i} \\, s_{N_{i, k}} + \\sum_{i} h_{i} s_{i}\\right)$", fixed = TRUE)
})

test_that("kernels of a tolerance and a scaled field are the densities in the text", {
  skip_on_cran()
  f = model_file(c("data { y = [0.5, 1.2]; v = 0.9; E = [[1, 2], [2, 3]]; n = 3 }", "model {", "  u ~ norm(0, 1)", "  for (j in 1:2) s[j] <- u",
                   "  y ~ abc_uniform(s, 1.5, scale = [1, 2], p = 1)", "  v ~ abc_gaussian(u, 0.7, scale = 2)",
                   "  phi ~ unif(0, 1)", "  x ~ bym2(E, 1.3, phi, 3)", "}"))
  text = text_of(f)
  expect_match(text, "y &\\sim \\mathrm{Ball}_{1}\\left(s, 1.5, \\left(1, 2\\right)\\right)", fixed = TRUE)
  recipe = ilike::compile(f)
  x = c(0.4, -0.2, 0.1)
  z = c(0.3, 0.1, -0.4)
  at = function(u, z, x) as.numeric(ilike::evaluate_log(recipe, parameters = list(u = u, phi = 0.3, x_structured = z, x = x)))
  L = rbind(c(1, -1, 0), c(-1, 2, -1), c(0, -1, 1))
  # the number that makes the geometric mean of the variances 1
  e = eigen(L)
  V = e$vectors[, 1:2] %*% diag(1 / e$values[1:2]) %*% t(e$vectors[, 1:2])
  scale = exp(mean(log(diag(V))))
  field = function(z, x) -0.5 * scale * sum(z * (L %*% z)) + sum(dnorm(x, 1.3 * sqrt(0.3) * z, 1.3 * sqrt(0.7), log = TRUE))
  expect_equal(at(0.8, z, x) - at(0.8, x, z), field(z, x) - field(x, z), tolerance = 1e-7)
  ball = -log(2^2 / 2 * 1.5^2 * 2) # (the volume of |a| + |b| / 2 <= 1.5)
  kernel = function(u) dnorm(u, log = TRUE) + dnorm(0.9, u, 0.7 * 2, log = TRUE) + (if (sum(abs(c(0.5, 1.2) - u) / c(1, 2)) <= 1.5) ball else -Inf)
  expect_equal(at(0.8, z, x) - at(1.1, z, x), kernel(0.8) - kernel(1.1), tolerance = 1e-7)
  expect_equal(at(3, z, x), -Inf)
})

test_that("the local Whittle likelihood of a filter is the one in the text", {
  skip_on_cran()
  # (the state is almost fixed at phi, so that the filter's likelihood is the sum of the terms at phi)
  set.seed(4)
  y = round(rnorm(24), 3)
  model = function(estimate, last) model_file(c(paste0("data { y = [", paste(y, collapse = ", "), "] }"), "model {", "  phi ~ norm(0.3, 0.0000001)", "  transition phi = linear_gaussian(1, 1e-14)",
    paste0("  factor obs = local_whittle(data = y, spectrum = ar_spectrum(phi, 1.5), estimate = ", estimate, ", frequencies = 4, hop = 3, weight = 0.8)"), paste0("  time = ssm(i, 0, ", last, ", t, 0, dt, 1, 1)"), "}"))
  o = pi * (1:4) / 4
  f = 1.5 / (2 * pi) * Mod(1 - 0.3 * exp(-1i * o))^-2
  term = function(I) -0.8 * sum(log(2 * pi * f) + I / f)
  recursive = model("recursive(0.9, 0.7)", 3)
  expect_match(text_of(recursive), "after the first $3 \\, (i + 1)$ values of the signal $y$", fixed = TRUE)
  total = 0
  for (i in 0:3)
  {
    m = y[1]; S = 0; A = B = rep(0i, 4)
    for (l in 2:(3 * (i + 1)))
    {
      m = 0.1 * y[l] + 0.9 * m
      e = y[l] - m
      S = 0.1 * e^2 + 0.9 * S
      A = 0.1 * e * B + 0.9 * A
      B = 0.7 * exp(-1i * o) * (e + B)
    }
    total = total + term(pmax(0, (S + 2 * Re(A)) / (2 * pi)))
  }
  expect_equal(as.numeric(ilike::PF(recursive, number_of_particles = 10, seed = 1)), total, tolerance = 1e-5)
  short = model("short_time(window = 8)", 2)
  expect_match(text_of(short), "that end at number $8 + 3 \\, i$", fixed = TRUE)
  total = 0
  for (i in 0:2)
  {
    u = y[3 * i + 1:8]
    h = 0.5 * (1 - cos(2 * pi * ((1:8) - 0.5) / 8))
    total = total + term(sapply(o, function(v) Mod(sum(h * (u - mean(u)) * exp(-1i * v * (1:8))))^2) / (2 * pi * sum(h^2)))
  }
  expect_equal(as.numeric(ilike::PF(short, number_of_particles = 10, seed = 1)), total, tolerance = 1e-5)
})

test_that("distributions known up to a constant, and likelihoods at two levels, are written out", {
  text = function(lines)
  {
    f = tempfile(fileext = ".ilike")
    writeLines(lines, f)
    out = ilike::write_model(f, format = "markdown", code = FALSE)
    expect_length(attr(out, "not_described"), 0)
    paste(out, collapse = "\n")
  }
  block = text(c("data { x = [1, 0, 1, 1]; E = 3 }", "model {", "  beta ~ unif(0, 1)", "  x ~ unnormalised(simulate = sweeps(5)) {", "    for (i in 1:4) x[i] ~ bern(0.5)",
                 "    for (k in 1:E) log += beta * x[k] * x[k + 1]", "  }", "}"))
  for (e in c("p\\left(x \\mid \\beta\\right) &= \\frac{1}{Z\\left(\\beta\\right)} \\, p_{0}\\left(x\\right) \\, e^{u\\left(x\\right)}", "u\\left(x\\right) &= \\sum_{k = 1}^{E} \\beta", "x_{i} &\\overset{p_{0}}{\\sim} \\mathrm{Bernoulli}\\left(0.5\\right), && i = 1, \\ldots, 4"))
    expect_match(block, e, fixed = TRUE)
  own = text(c("data { y = [1, 0.3] }", "model {", "  theta ~ gamma(2, 1)", "  y ~ unnormalised(log = cpp::my_potential, given = [theta], simulate = exact(cpp::draw))", "}"))
  expect_match(own, "p\\left(y \\mid \\theta\\right) &= \\frac{1}{Z\\left(\\theta\\right)} \\, e^{u\\left(y\\right)}", fixed = TRUE)
  expect_match(own, "u\\left(y\\right) &= \\mathrm{my\\_potential}\\left(y\\right)", fixed = TRUE)
  kept = text(c("data { y = 0.5 }", "model {", "  s ~ exp(1)", "  u ~ norm(0, 1)", "  y ~ norm(u, s)", "  integrate u with is(points = 4, as = V)", "}"))
  expect_match(kept, "The draws are kept, as the rows of $V$", fixed = TRUE)
  level = function(e) paste0("sbi(euclidean_uniform_abc(number_of_points = 1, tolerance_variable = ", e, ", tolerance = 0.3), simulate = cpp::sim, data = y)")
  two = text(c("data { y = [1, 0.3] }", "model {", "  theta ~ norm(0, 1)", paste0("  factor mf = multifidelity(low = ", level("e1"), ", high = ", level("e2"), ", continuation = [0.3, 0.1])"), "}"))
  expect_match(two, "the expected value of the estimate is that of $f_{\\mathrm{mf\\_high}}$", fixed = TRUE)
  expect_match(two, "Observed: $y$", fixed = TRUE)
})

test_that("a likelihood by simulation in place of a density with an unknown constant is written out, and is what the text says", {
  lists = "nb = [[2, 3], [1, 4], [1, 4], [2, 3]]; nn = [2, 2, 2, 2]"
  file = function(lines, parameter) { f = tempfile(fileext = ".ilike"); writeLines(c(lines, "algorithm mcmc {", paste0("  move m = metropolis(norm_rw(", parameter, ", 0.3))"), "  termination = iterations(3)", "}"), f); f }
  both = function(f, start)
  {
    model = ilike::write_model(f, format = "markdown", code = FALSE)
    algorithm = ilike::write_algorithm(MCMC(f, initial_values = list(start)), format = "markdown")
    expect_length(attr(model, "not_described"), 0)
    expect_length(attr(algorithm, "not_described"), 0)
    list(model = paste(model, collapse = "\n"), algorithm = paste(algorithm, collapse = "\n"))
  }
  has = function(text, ...) for (e in c(...)) expect_match(text, e, fixed = TRUE)
  # a field, by ABC with exact draws
  f = file(c(paste0("data { x = [1, 1, 0, 1]; ", lists, " }"), "model {", "  beta ~ unif(0, 1)", "  x ~ ising(beta, nb, nn, likelihood = abc(points = 20, tolerance = 2.5))", "}"), "beta")
  t = both(f, list(beta = 0.4))
  has(t$model, "an approximate likelihood takes its place", "what $\\beta$ multiplies in the logarithm of the density", "an exact draw, by coupling from the past", "The tolerance is $\\epsilon = 2.5$ (`x_epsilon`)", "over $20$ simulations")
  has(t$algorithm, "Summaries, $S$: what $\\beta$ multiplies in the logarithm of the density, a single number", "a data set given $X$ is an exact draw, by coupling from the past")
  # (its expected value, by the text: the probability of a statistic within the tolerance, over the length 2 * 2.5)
  neighbours = rbind(c(2, 3), c(1, 4), c(1, 4), c(2, 3)); states = as.matrix(expand.grid(rep(list(0:1), 4)))
  S = apply(states, 1, function(z) { s = 2 * z - 1; 0.5 * sum(s * (s[neighbours[, 1]] + s[neighbours[, 2]])) })
  p = exp(0.4 * S); p = p / sum(p); at = S[states[, 1] == 1 & states[, 2] == 1 & states[, 3] == 0 & states[, 4] == 1]
  r = suppressMessages(ilike::compile(f))
  v = vapply(1:300, function(s) exp(as.numeric(ilike::evaluate_log(r, parameters = list(beta = 0.4), seed = s))), 1)
  expect_lt(abs(mean(v) - sum(p[abs(S - at) <= 2.5]) / 5), 4 * sd(v) / sqrt(300))
  # synthetic likelihood, with sweeps; and a tolerance and a summary of the file's own
  t = both(file(c(paste0("data { x = [1, 1, 0, 1]; ", lists, " }"), "model {", "  beta ~ unif(0, 1)", "  x ~ ising(beta, nb, nn, likelihood = sl(points = 10, simulate = sweeps(5)))", "}"), "beta"), list(beta = 0.4))
  has(t$model, "(synthetic likelihood)", "the result of $5$ sweeps", "of $10$ simulations are used")
  has(t$algorithm, "a data set given $X$ is the result of $5$ sweeps")
  cpp = c("cpp {", "double pot(const arma::mat &field, const Parameters &parameters, const Data &data) { return -parameters[\"theta\"][0]*arma::accu(field); }",
          "Parameters draw(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data) { double t = parameters[\"theta\"][0]; arma::mat u(4, 1); for (int i = 0; i < 4; ++i) u(i) = rexp(rng, t); return Parameters(\"y\", u); }",
          "arma::colvec largest(const arma::mat &field, const Data &data) { return arma::colvec({field.max()}); }", "}")
  t = both(file(c("data { y = [0.5, 1, 0.2, 0.7] }", "model {", "  theta ~ gamma(2, 1)", "  y ~ unnormalised(log = cpp::pot, given = [theta], simulate = exact(cpp::draw), likelihood = abc(points = 5, tolerance = 0.5, kernel = gaussian, summary = cpp::largest, scale = 2))", "}", cpp), "theta"), list(theta = 1))
  has(t$model, "be the value of `cpp::largest`", "a draw made by `cpp::draw`", "the normal densities with standard deviation $\\epsilon \\, \\sigma_{l}$", "the scales are $\\sigma = 2$")
  has(t$algorithm, "Summaries, $S$: the value of `cpp::largest`", "a data set given $X$ is a draw made by `cpp::draw`")
  # a distribution written as a block
  t = both(file(c("data { x = [1, 0, 1, 1]; E = 3 }", "model {", "  beta ~ unif(0, 1)", "  x ~ unnormalised(simulate = sweeps(5), likelihood = sl(points = 10)) {", "    for (i in 1:4) x[i] ~ bern(0.5)", "    for (k in 1:E) log += beta * x[k] * x[k + 1]", "  }", "}"), "beta"), list(beta = 0.4))
  has(t$model, "what each of the parameters of the constant multiplies", "starting from a draw by the block's own distributions")
  has(t$algorithm, "starting from a draw by the block's own distributions")
})
