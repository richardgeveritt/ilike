# write_model(): models written as LaTeX or markdown, from the syntax tree
# (nothing is compiled, so these tests are fast).

write_text = function(lines, ..., format = "markdown")
{
  f = tempfile(fileext = ".ilike")
  writeLines(lines, f)
  on.exit(unlink(f))
  ilike::write_model(f, format = format, ...)
}
# the line of the equations for one statement (or its right-hand side)
equation = function(statement, before = character(0), after = character(0))
{
  text = write_text(c(before, "model {", statement, after, "}"))
  expect_length(attr(text, "not_described"), 0)
  lines = strsplit(text, "\n", fixed = TRUE)[[1]]
  sub(" \\\\\\\\$", "", trimws(lines[which(lines == "\\begin{aligned}") + 1]))
}
right_side = function(expression) sub("^a &= ", "", equation(paste("a <-", expression)))

test_that("eight schools is written as its equations", {
  text = ilike::write_model(system.file("extdata", "lang_model_schools.ilike", package = "ilike"))
  expect_s3_class(text, "ilike_text")
  expect_length(attr(text, "not_described"), 0)
  expect_match(text, paste("\\begin{align*}",
                           "  \\mu &\\sim \\mathcal{N}\\left(0, 10^{2}\\right) \\\\",
                           "  \\theta_{j} &\\sim \\mathcal{N}\\left(\\mu, \\tau^{2}\\right), && j = 1, \\ldots, J \\\\",
                           "  y_{j} &\\sim \\mathcal{N}\\left(\\theta_{j}, s_{j}^{2}\\right), && j = 1, \\ldots, J",
                           "\\end{align*}", sep = "\n"), fixed = TRUE)
  expect_match(text, "Observed: $y$. Unknown: $\\mu$, $\\theta$.", fixed = TRUE)
  expect_output(print(text), "subsection*{Model}", fixed = TRUE)
})

test_that("expressions keep their meaning: brackets, signs, powers and functions", {
  expect_equal(right_side("(b + c) * d"), "\\left(b + c\\right) \\, d")
  expect_equal(right_side("b - (c - d)"), "b - \\left(c - d\\right)")
  expect_equal(right_side("b - c - d"), "b - c - d")
  expect_equal(right_side("(-b)^2"), "\\left(-b\\right)^{2}")
  expect_equal(right_side("-b^2"), "-b^{2}")
  expect_equal(right_side("(b^c)^d"), "\\left(b^{c}\\right)^{d}")
  expect_equal(right_side("(b / c)^2"), "\\left(\\frac{b}{c}\\right)^{2}")
  expect_equal(right_side("b * -2"), "b \\, \\left(-2\\right)")
  expect_equal(right_side("2 * 3"), "2 \\times 3")
  expect_equal(right_side("-0.5 * b * (c - d)^2"), "-0.5 \\, b \\, \\left(c - d\\right)^{2}")
  expect_equal(right_side("b - -0.5 * c"), "b - \\left(-0.5 \\, c\\right)")
  expect_equal(right_side("sum(k in 1:n, x[k]) + b"), "\\left(\\sum_{k = 1}^{n} x_{k}\\right) + b")
  expect_equal(right_side("b * sum(k in 1:n, x[k] - c)"), "b \\, \\left(\\sum_{k = 1}^{n} \\left(x_{k} - c\\right)\\right)")
  expect_equal(right_side("pow(b + c, 2)"), "\\left(b + c\\right)^{2}")
  expect_equal(right_side("inv_logit(b) + log1p(-c) + expm1(d)"),
               "\\operatorname{logit}^{-1}\\left(b\\right) + \\log\\left(1 + \\left(-c\\right)\\right) + \\exp\\left(d\\right) - 1")
  expect_equal(right_side("2 * expm1(d)"), "2 \\, \\left(\\exp\\left(d\\right) - 1\\right)")
  expect_equal(right_side("t(L) %*% solve(A, b)"), "L^{\\top} \\, A^{-1} \\, b")
  expect_equal(right_side("1e-5 * b"), "10^{-5} \\, b")
  expect_equal(right_side("equals(b, 1) + step(c)"), "\\mathbf{1}\\left\\{b = 1\\right\\} + \\mathbf{1}\\left\\{c \\ge 0\\right\\}")
  expect_equal(right_side("x[g[1], ]"), "x_{g_{1}, \\cdot}")
  expect_equal(right_side("ifelse(b > 0 && !(c <= -1 || d), log(b), -c) * 2"),
               paste0("\\begin{cases} \\log\\left(b\\right) & \\text{if } b > 0 \\text{ and } \\left(\\text{not } \\left(c \\le -1 \\text{ or } d \\neq 0\\right)\\right) \\\\ ",
                      "-c & \\text{otherwise} \\end{cases} \\times 2"))
})

test_that("names become symbols, no two of them the same", {
  expect_equal(right_side("tau0 * sigma_obs * prior_sd * x_t"), "\\tau_{0} \\, \\sigma_{\\mathrm{obs}} \\, \\mathrm{prior\\_sd} \\, x_{t}")
  # (an indexed theta1 must not look like theta[1, j])
  expect_equal(right_side("theta1[2] + theta[1, 2]"), "\\theta^{(1)}_{2} + \\theta_{1, 2}")
  expect_equal(right_side("theta1 + theta_1"), "\\mathrm{theta1} + \\mathrm{theta\\_1}")
  text = write_text(c("model {", "b ~ norm(0, prior_sd)", "}"), symbols = list(prior_sd = "\\sigma_0"))
  expect_match(text, "\\mathcal{N}\\left(0, \\sigma_0^{2}\\right)", fixed = TRUE)
})

test_that("distributions are written in the parameterisation they are evaluated in", {
  expect_equal(equation("b ~ norm(0, sqrt(v))"), "b &\\sim \\mathcal{N}\\left(0, v\\right)")
  expect_equal(equation("b ~ norm(sd = 2, mean = 1)"), "b &\\sim \\mathcal{N}\\left(1, 2^{2}\\right)")
  expect_equal(equation("b ~ norm(0, 1 / sqrt(v))"), "b &\\sim \\mathcal{N}\\left(0, \\left(\\frac{1}{\\sqrt{v}}\\right)^{2}\\right)")
  expect_equal(equation("b ~ tnorm(0, 1, 0, Inf)"), "b &\\sim \\mathcal{N}_{\\left[0, \\infty\\right]}\\left(0, 1\\right)")
  expect_equal(equation("b ~ ordered(norm(0, 2), 3)"), "b &\\sim \\mathrm{Ordered}_{3}\\left(\\mathcal{N}\\left(0, 2^{2}\\right)\\right)")
  expect_equal(equation("b ~ ordered(3)"), "b &\\sim \\mathrm{Ordered}_{3}\\left(\\mathrm{Flat}\\right)")
  expect_equal(equation("b ~ mvnorm([0, 0], diag(2))"), "b &\\sim \\mathcal{N}\\left(\\left(0, 0\\right), \\mathbf{I}_{2}\\right)")
  expect_equal(equation("for (k in 1:3) for (i in [1, 5]) x[k, i] ~ exp(2)"),
               "x_{k, i} &\\sim \\mathrm{Exponential}\\left(2\\right), && k = 1, 2, 3, \\; i \\in \\left\\{1, 5\\right\\}")
})

test_that("every distribution of the language is written out or on the list of those that are not", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("data { y = [1, 2] }", "model {", "  a ~ norm(0, 1)", "  for (i in 1:2) y[i] ~ nosuch(a)", "}"), f)
  message = tryCatch(ilike::compile(f), error = conditionMessage)
  listed = strsplit(sub(".*in a model statement \\(([^)]*)\\).*", "\\1", message), ", ", fixed = TRUE)[[1]]
  listed = sub("^and the improper prior ", "", listed)
  expect_gt(length(listed), 20)
  priors = unique(subset(ilike:::builtin_table(), grepl("^prior", roles))$builtin)
  known = c(names(ilike:::model_distributions), names(ilike:::model_fields), ilike:::model_distributions_not_described)
  # (grid is made by the package, not written in files)
  expect_equal(setdiff(c(listed, priors), c(known, "grid")), character(0))
})

test_that("factor terms, losses and learning rates give the log density ilike evaluates", {
  expect_equal(equation("for (k in 1:K) factor s += -0.5 * b[k]^2"),
               "\\log f_{\\mathrm{s}} &= \\sum_{k = 1}^{K} \\left(-0.5 \\, b_{k}^{2}\\right)")
  expect_equal(equation("factor s += b", after = "factor s += -c"), "\\log f_{\\mathrm{s}} &= b + \\left(-c\\right)")
  expect_equal(equation("for (i in 1:3) factor s += loss(abs(b - i))", after = "rate s = 2"),
               "\\log f_{\\mathrm{s}} &= -2 \\, \\sum_{i = 1}^{3} \\left|b - i\\right|")
  text = write_text(c("data { y = [1, 2] }", "model {", "m ~ norm(0, 1)", "for (i in 1:2) y[i] ~ norm(m, 1)", "rate y = 0.5", "}"))
  expect_match(text, "the density of $y$ is raised to the power $0.5$", fixed = TRUE)
  text = write_text(c("model {", "factor med = loss(cpp::f, rate = 2)", "}", "cpp {", "double f() { return 1; }", "}"))
  expect_match(text, "a loss, with $\\log f_{\\mathrm{med}}$ equal to $-2$ times the value of `cpp::f`", fixed = TRUE)
  expect_match(text, "```cpp\ndouble f() { return 1; }\n```", fixed = TRUE)
})

test_that("structured priors are written as the statements they stand for", {
  text = write_text(c("model {", "x ~ rw2(s, n)", "z ~ ar1(rho, s, n)", "}"))
  expect_match(text, "x_{i} &\\sim \\mathcal{N}\\left(2 \\, x_{i - 1} - x_{i - 2}, s^{2}\\right), && i = 3, \\ldots, n", fixed = TRUE)
  expect_match(text, "\\left(\\frac{\\sum_{i = 1}^{n} x_{i}}{0.001 \\, \\sqrt{n}}\\right)^{2}", fixed = TRUE)
  expect_match(text, "z_{1} &\\sim \\mathcal{N}\\left(0, \\left(\\frac{s}{\\sqrt{1 - \\rho^{2}}}\\right)^{2}\\right)", fixed = TRUE)
  expect_no_match(as.character(write_text(c("model {", "x ~ rw1(s, n, constraint = none)", "}"))), "sum_to_zero", fixed = TRUE)
})

test_that("a statement that cannot be written exactly is listed, or refused with strict", {
  lines = c("data { y = [1, 2] }", "model {", "x ~ norm(0, 1)", "transition x = linear_gaussian(0.9, 0.5)", "b <- cpp::f(x)", "}")
  text = write_text(lines)
  expect_equal(attr(text, "not_described"), c("transition x = linear_gaussian(0.9, 0.5)", "b <- cpp::f(x)"))
  expect_match(text, "This leaves out what is listed under \"Not described\"", fixed = TRUE)
  expect_error(write_text(lines, strict = TRUE), "not written out: transition x = linear_gaussian(0.9, 0.5)", fixed = TRUE)
  # a factor's extra argument that changes the density is never dropped
  text = write_text(c("model {", "factor g = density(log = cpp::f, previous = [x])", "}"))
  expect_equal(attr(text, "not_described"), "factor g = density(log = cpp::f, previous = [x])")
})

test_that("files, sizes and errors", {
  long = write_text(c(paste0("data { y = [", paste(1:20, collapse = ", "), "] }"), "model {", "for (i in 1:20) y[i] ~ norm(0, s)", "}"))
  expect_match(long, "a vector of 20 values", fixed = TRUE)
  expect_match(long, "Also unknown, with no distribution in the equations: $s$.", fixed = TRUE)
  out = tempfile(fileext = ".tex")
  schools = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
  expect_invisible(ilike::write_model(schools, file = out, standalone = TRUE))
  expect_equal(readLines(out)[1], "\\documentclass{article}")
  expect_error(ilike::write_model(schools, file = out), "overwrite = TRUE")
  expect_error(ilike::write_model("nosuch.ilike"), "does not exist")
  expect_error(ilike::write_model(list()), "a compiled recipe no longer has")
  expect_error(write_text("algorithm a { particles = 5 }"), "no model statements")
})

test_that("every shipped model is written in both formats, as LaTeX that compiles", {
  files = list.files(system.file("extdata", package = "ilike"), "[.]ilike$", full.names = TRUE)
  directory = tempfile("write_model")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  bodies = character(0)
  for (f in files)
    for (format in c("markdown", "latex"))
    {
      text = tryCatch(ilike::write_model(f, format = format), error = function(e) conditionMessage(e))
      if (!inherits(text, "ilike_text"))
        expect_match(text, "no model statements", info = f)
      else
      {
        expect_length(attr(text, "not_described"), 0)
        if (format == "latex")
          bodies = c(bodies, text)
      }
    }
  expect_gt(length(bodies), 100)
  skip_on_cran()
  skip_if(Sys.which("pdflatex") == "", "pdflatex is not installed")
  # one document of all the models: one run of LaTeX
  writeLines(c("\\documentclass{article}", "\\usepackage[T1]{fontenc}", "\\usepackage{amsmath, amssymb, textcomp}", "\\begin{document}",
               bodies, "\\end{document}"), file.path(directory, "all.tex"))
  old = setwd(directory)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  status = system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error", "all.tex"), stdout = FALSE, stderr = FALSE)
  expect_equal(status, 0L)
})
