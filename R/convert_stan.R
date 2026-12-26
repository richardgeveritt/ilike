# Converting Stan programs to the ilike language (dev/plan.md 3.4, C230).
# A tokenizer and a recursive-descent parser for the subset of Stan described
# in convert_stan_model's documentation, and a translation of its data,
# transformed data, parameters, transformed parameters and model blocks into
# a data section and model statements. Vectorised statements become loops
# (their lengths from the declarations), matrix-vector products become sums
# (their lengths from the data), and the constraints of parameters become
# the supports of their priors.

#' Convert a Stan program to the ilike language
#'
#' Translates a Stan program into a model in the ilike language, with a data
#' section holding the data given, so that it can be run by any of ilike's
#' algorithms. What is translated: the blocks data, parameters, transformed
#' parameters and model (generated quantities are left out, with a warning;
#' a program's own functions are translated as described below). The transformed data block is computed from the
#' data (with loops, if, and Stan's common functions of numbers, vectors and
#' matrices), and those of its variables that the model uses are written as data.
#' In the other blocks: declarations of int,
#' real, vector, row_vector, matrix, simplex, cov_matrix and corr_matrix
#' variables, arrays of them (`array[N] real` and the older `real y[N]`), with
#' lower and upper bounds; for loops; assignments (as deterministic nodes);
#' sampling statements, vectorised ones included (as loops over the elements),
#' with truncation `T[a, b]` for normal; target += with a log density function
#' (y ~ dist(...) written as target += dist_lpdf(y | ...)) or an expression;
#' arithmetic, comparisons, !, && and ||, and choices a ? b : c (as ifelse),
#' element-wise functions (exp, log, sqrt, square, inv_logit,
#' logit, inv, fabs, abs, log1p, expm1, lgamma, sin, cos, tanh, fmin, fmax,
#' pow), and matrix-vector products X * beta whose inner length is known from
#' the data. Distributions: normal, std_normal, lognormal, gamma, inv_gamma, beta,
#' exponential, uniform, cauchy, student_t, double_exponential, logistic,
#' weibull, chi_square, von_mises, poisson, poisson_log, bernoulli,
#' bernoulli_logit, binomial, binomial_logit, neg_binomial, neg_binomial_2,
#' bernoulli_logit_glm, poisson_log_glm, normal_id_glm, categorical,
#' multinomial, dirichlet, multi_normal, multi_student_t,
#' wishart, inv_wishart, lkj_corr. A constrained parameter's prior becomes the
#' distribution on its support (normal with bounds: tnorm; normal(0, s),
#' cauchy(0, s) and student_t(nu, 0, s) with lower = 0: halfnorm, halfcauchy,
#' halft), or, where ilike has none, a flat prior between the bounds with the
#' density as a term of the target, which is what Stan computes; a parameter with both bounds and no prior gets the uniform
#' distribution, a simplex the uniform Dirichlet, an ordered or positive_ordered
#' vector a flat distribution over the increasing vectors, ordered(K) (its own
#' densities are then terms of the target), and a correlation matrix lkj(1); any other parameter with no prior gets a flat one, as in Stan, with a
#' warning. Anything else (while, other constraints) stops with a message
#' naming the statement.
#'
#' Calls of the program's own functions (its functions block) are translated
#' where they are used. A function that only computes a formula, with if and
#' local variables, is replaced by the formula, so that a vectorised statement
#' stays a loop. One with loops, assignments to elements or matrices is run when
#' converting, on the names of the parameters, and each element of its result
#' becomes an expression (for results of up to 200 elements, whose sizes and
#' loops depend on the data only). Functions f_lpdf and f_lpmf can be used with
#' ~ or target +=. Not translated: functions that change the target (_lp).
#'
#' Differential equations solved by ode_rk45, ode_ckrk, ode_adams or ode_bdf,
#' their _tol forms, or the older integrate_ode_rk45, integrate_ode_adams and
#' integrate_ode_bdf, become z <- ode(drift = [...], ...), and the tolerances
#' given go to the algorithm section, in solver = rk45(...), or implicit(...) for
#' bdf, Stan's method for stiff equations. The times must be data. One solved in a
#' loop, for each subject, becomes `[u[j], v[j]] <- ode(...)` in a loop.
#'
#' A product of large matrices is written as sums, with a node for each part that
#' is itself a sum. A term of the target written with eigenvectors_sym() and
#' eigenvalues_sym() of two matrices becomes y ~ matnorm(0, U, V, v) if it is that
#' density, which is checked by running the program at random values.
#'
#' A parameter `cholesky_factor_corr[K] L` is written as its correlation matrix,
#' L_corr ~ lkj(eta, K) for L ~ lkj_corr_cholesky(eta), which is the same model:
#' initial values and results are of L_corr. L, and cholesky_decompose(S), are
#' deterministic nodes where the program reads their elements.
#'
#' A variable of the transformed parameters or model block that is assigned in
#' parts (`s[1] = a;` and a loop from 2), or changed after it is assigned, becomes
#' one deterministic node, with ifelse for its parts; a series may be defined
#' from its own earlier elements. One used within a pass of a loop
#' is written into the statements that read it, and one that depends on the data
#' only is computed. A variable that is read before it is changed again is
#' refused, as a node has one value. Data of three dimensions, `x[a, b, c]`,
#' become one matrix, the matrices `x[1, , ]`, `x[2, , ]`, ... one below the other. if statements choose between terms of the target.
#'
#' The ilike model has normalised densities, so its evidence is that of the
#' model, unless it has flat priors, which are improper; Stan's target drops
#' constants, which does not change the posterior. An algorithm section is added with a NUTS move on
#' all the parameters (with dual averaging of the step and a diagonal mass matrix learnt over the first 1000
#' iterations), when they can all be moved by it.
#'
#' @param model The Stan program: a file name, or the program as a character string.
#' @param data A list with the data, named as in the data block.
#' @param output (optional) The file to write.
#' @param overwrite (optional) If TRUE, an existing output file is replaced.
#' @param data_file (optional) A file to write the data to (as an RDS file), for data too large to write as text. The vectors and matrices go there, and the converted file reads them when it is run; the numbers become constants of the file.
#' @return Invisibly, the converted text.
#' @export
convert_stan_model <- function(model, data = list(), output = NULL, overwrite = FALSE, data_file = NULL)
{
  if ((length(model) == 1) && file.exists(model))
    text = paste(readLines(model, warn = FALSE), collapse = "\n")
  else
    text = paste(model, collapse = "\n")
  tokens = stan_tokens(text)
  program = stan_parse_program(tokens)
  # (before the data file is written)
  if (!is.null(output) && file.exists(output) && !overwrite)
    stop("convert_stan_model: ", output, " exists (use overwrite = TRUE to replace it).")
  lines = stan_translate(program, data, data_file, overwrite)
  if (!is.null(output))
  {
    writeLines(lines, output)
  }
  invisible(paste(lines, collapse = "\n"))
}

# --- tokens ---------------------------------------------------------------------

stan_tokens <- function(text)
{
  # comments: /* ... */, // ... and # ...
  text = gsub("(?s)/\\*.*?\\*/", " ", text, perl = TRUE)
  text = gsub("//[^\n]*", "", text)
  text = gsub("#[^\n]*", "", text)
  pattern = paste0("(?:[0-9]+\\.?[0-9]*(?:[eE][-+]?[0-9]+)?|\\.[0-9]+(?:[eE][-+]?[0-9]+)?)",
                   "|[A-Za-z_][A-Za-z0-9_]*",
                   "|<=|>=|==|!=|&&|\\|\\||\\+=|-=|\\*=|/=|\\.\\*|\\./|\\.\\^|<-",
                   "|[-+*/^%<>=!?:;,()\\[\\]{}~|']")
  matches = regmatches(text, gregexpr(pattern, text, perl = TRUE))[[1]]
  rest = gsub(pattern, "", text, perl = TRUE)
  if (grepl("[^[:space:]]", rest))
    stop("convert_stan_model: unexpected characters in the program: ", substr(gsub("[[:space:]]", "", rest), 1, 20))
  matches
}

# a cursor over the tokens
stan_cursor <- function(tokens)
{
  state = new.env()
  state$tokens = tokens
  state$i = 1
  state
}
stan_peek <- function(s, k = 0) if (s$i + k <= length(s$tokens)) s$tokens[s$i + k] else ""
stan_next <- function(s) { t = stan_peek(s); s$i = s$i + 1; t }
stan_expect <- function(s, t)
{
  got = stan_next(s)
  if (got != t)
    stop("convert_stan_model: expected \"", t, "\" but found \"", got, "\" near: ",
         paste(s$tokens[max(1, s$i - 6):min(length(s$tokens), s$i + 3)], collapse = " "))
}
stan_accept <- function(s, t) { if (stan_peek(s) == t) { s$i = s$i + 1; TRUE } else FALSE }
stan_is_name <- function(t) grepl("^[A-Za-z_][A-Za-z0-9_]*$", t)
stan_is_number <- function(t) grepl("^([0-9]|\\.[0-9])", t)

# --- parser ---------------------------------------------------------------------

stan_parse_program <- function(tokens)
{
  s = stan_cursor(tokens)
  blocks = list()
  while (s$i <= length(tokens))
  {
    name = stan_next(s)
    if ((name == "transformed") || (name == "generated"))
      name = paste(name, stan_next(s))
    if (name == "functions")
    {
      stan_expect(s, "{")
      blocks[[name]] = stan_parse_functions(s)
      stan_expect(s, "}")
      next
    }
    if (!(name %in% c("data", "transformed data", "parameters", "transformed parameters", "model", "generated quantities")))
      stop("convert_stan_model: unknown block \"", name, "\".")
    stan_expect(s, "{")
    statements = list()
    while (stan_peek(s) != "}")
      statements[[length(statements) + 1]] = stan_parse_statement(s)
    stan_expect(s, "}")
    blocks[[name]] = statements
  }
  blocks
}

stan_types <- c("int", "real", "vector", "row_vector", "matrix", "simplex", "unit_vector", "ordered", "positive_ordered",
                "cov_matrix", "corr_matrix", "cholesky_factor_cov", "cholesky_factor_corr", "array", "complex")

stan_parse_statement <- function(s)
{
  t = stan_peek(s)
  if (t == "{")
  {
    stan_next(s)
    body = list()
    while (stan_peek(s) != "}")
      body[[length(body) + 1]] = stan_parse_statement(s)
    stan_expect(s, "}")
    return(list(kind = "block", body = body))
  }
  if (t == "for")
  {
    stan_next(s); stan_expect(s, "(")
    variable = stan_next(s); stan_expect(s, "in")
    from = stan_parse_expression(s); stan_expect(s, ":"); to = stan_parse_expression(s)
    stan_expect(s, ")")
    return(list(kind = "for", variable = variable, from = from, to = to, body = stan_parse_statement(s)))
  }
  if (t == "if")
  {
    stan_next(s); stan_expect(s, "(")
    condition = stan_parse_expression(s); stan_expect(s, ")")
    yes = stan_parse_statement(s)
    return(list(kind = "if", condition = condition, yes = yes, no = if (stan_accept(s, "else")) stan_parse_statement(s)))
  }
  if (t == "while")
  {
    stan_next(s); stan_expect(s, "(")
    condition = stan_parse_expression(s); stan_expect(s, ")")
    return(list(kind = "while", condition = condition, body = stan_parse_statement(s)))
  }
  if (t == "return")
  {
    stan_next(s)
    value = if (stan_peek(s) == ";") NULL else stan_parse_expression(s)
    stan_expect(s, ";")
    return(list(kind = "return", value = value))
  }
  if (t %in% c( "break", "continue", "return", "reject", "fatal_error"))
    stop("convert_stan_model: \"", t, "\" statements cannot be translated.")
  if (t == "print")
  {
    depth = 0
    repeat { x = stan_next(s); if (x == "(") depth = depth + 1; if (x == ")") depth = depth - 1; if ((x == ";") && (depth == 0)) break }
    return(list(kind = "skip"))
  }
  if (t %in% stan_types)
    return(stan_parse_declaration(s))
  if (t == "target")
  {
    stan_next(s); stan_expect(s, "+=")
    value = stan_parse_expression(s); stan_expect(s, ";")
    return(list(kind = "target", value = value))
  }
  lhs = stan_parse_expression(s)
  op = stan_next(s)
  if (op == "~")
  {
    distribution = stan_next(s)
    stan_expect(s, "(")
    arguments = stan_parse_arguments(s, ")")
    truncation = NULL
    if (stan_peek(s) == "T" && stan_peek(s, 1) == "[")
    {
      stan_next(s); stan_next(s)
      lower = if (stan_peek(s) == ",") NULL else stan_parse_expression(s)
      stan_expect(s, ",")
      upper = if (stan_peek(s) == "]") NULL else stan_parse_expression(s)
      stan_expect(s, "]")
      truncation = list(lower = lower, upper = upper)
    }
    stan_expect(s, ";")
    return(list(kind = "sample", target = lhs, distribution = distribution, arguments = arguments, truncation = truncation))
  }
  if (op %in% c("=", "<-"))
  {
    value = stan_parse_expression(s); stan_expect(s, ";")
    return(list(kind = "assign", target = lhs, value = value))
  }
  if (op %in% c("+=", "-=", "*=", "/="))
  {
    value = stan_parse_expression(s); stan_expect(s, ";")
    return(list(kind = "assign", target = lhs, value = value, op = substr(op, 1, 1)))
  }
  stop("convert_stan_model: the statement with \"", op, "\" cannot be translated (only =, ~ and target +=).")
}

stan_parse_arguments <- function(s, close)
{
  arguments = list()
  if (stan_accept(s, close))
    return(arguments)
  repeat
  {
    arguments[[length(arguments) + 1]] = stan_parse_expression(s)
    if (stan_accept(s, "|")) { arguments[[length(arguments) + 1]] = list(kind = "bar"); next }
    if (stan_accept(s, close)) break
    stan_expect(s, ",")
  }
  arguments
}

# type<constraints>[sizes] name[dims] (= value);  or  array[dims] type<...>[sizes] name;
stan_parse_declaration <- function(s)
{
  array_dims = list()
  type = stan_next(s)
  if (type == "array")
  {
    stan_expect(s, "[")
    array_dims = stan_parse_arguments(s, "]")
    type = stan_next(s)
  }
  # (C2790) a vector whose elements increase (a constraint of parameters: a check elsewhere)
  ordered = type %in% c("ordered", "positive_ordered")
  positive = type == "positive_ordered"
  if (ordered) type = "vector"
  if (type %in% c("unit_vector", "cholesky_factor_cov", "complex"))
    stop("convert_stan_model: ", type, " variables cannot be translated.")
  lower = if (positive) list(kind = "number", value = 0, text = "0"); upper = NULL
  if (stan_accept(s, "<"))
  {
    repeat
    {
      key = stan_next(s); stan_expect(s, "=")
      value = stan_parse_expression(s, no_greater = TRUE)
      if (key == "lower") lower = value
      else if (key == "upper") upper = value
      else if (!(key %in% c("offset", "multiplier"))) stop("convert_stan_model: unknown constraint ", key, ".")
      if (stan_accept(s, ">")) break
      stan_expect(s, ",")
    }
  }
  sizes = list()
  if (stan_accept(s, "["))
    sizes = stan_parse_arguments(s, "]")
  name = stan_next(s)
  if (stan_accept(s, "["))
    array_dims = c(array_dims, stan_parse_arguments(s, "]"))
  value = NULL
  if (stan_accept(s, "=") || stan_accept(s, "<-"))
    value = stan_parse_expression(s)
  stan_expect(s, ";")
  list(kind = "declare", name = name, type = type, lower = lower, upper = upper, sizes = sizes, array_dims = array_dims, value = value, ordered = ordered)
}

# expressions, by precedence
stan_parse_expression <- function(s, no_greater = FALSE)
{
  e = stan_parse_binary(s, 1, no_greater)
  if (stan_accept(s, "?"))
  {
    a = stan_parse_expression(s, no_greater); stan_expect(s, ":"); b = stan_parse_expression(s, no_greater)
    return(list(kind = "choice", condition = e, yes = a, no = b))
  }
  e
}

stan_levels <- list(c("||"), c("&&"), c("==", "!="), c("<", "<=", ">", ">="), c("+", "-"), c("*", "/", "%", ".*", "./"))

stan_parse_binary <- function(s, level, no_greater)
{
  if (level > length(stan_levels))
    return(stan_parse_unary(s, no_greater))
  left = stan_parse_binary(s, level + 1, no_greater)
  repeat
  {
    op = stan_peek(s)
    if (!(op %in% stan_levels[[level]]) || (no_greater && (op == ">")))
      break
    stan_next(s)
    right = stan_parse_binary(s, level + 1, no_greater)
    left = list(kind = "binary", op = op, left = left, right = right)
  }
  left
}

stan_parse_unary <- function(s, no_greater)
{
  if (stan_accept(s, "-")) return(list(kind = "unary", op = "-", operand = stan_parse_unary(s, no_greater)))
  if (stan_accept(s, "+")) return(stan_parse_unary(s, no_greater))
  if (stan_accept(s, "!")) return(list(kind = "unary", op = "!", operand = stan_parse_unary(s, no_greater)))
  base = stan_parse_postfix(s)
  if (stan_accept(s, "^") || stan_accept(s, ".^"))
    return(list(kind = "binary", op = "^", left = base, right = stan_parse_unary(s, no_greater)))
  base
}

stan_parse_postfix <- function(s)
{
  e = stan_parse_primary(s)
  repeat
  {
    if (stan_peek(s) == "[")
    {
      stan_next(s)
      indices = list()
      repeat
      {
        if (stan_peek(s) %in% c(",", "]")) indices[[length(indices) + 1]] = list(kind = "all")
        else
        {
          a = if (stan_peek(s) == ":") NULL else stan_parse_expression(s)
          if (stan_accept(s, ":"))
          {
            to = if (stan_peek(s) %in% c(",", "]")) NULL else stan_parse_expression(s)
            a = if (is.null(a) && is.null(to)) list(kind = "all") else list(kind = "range", from = a, to = to)
          }
          indices[[length(indices) + 1]] = a
        }
        if (stan_accept(s, "]")) break
        stan_expect(s, ",")
      }
      e = list(kind = "index", target = e, indices = indices)
    }
    else if (stan_accept(s, "'"))
      e = list(kind = "transpose", operand = e)
    else
      break
  }
  e
}

stan_parse_primary <- function(s)
{
  t = stan_next(s)
  if (stan_is_number(t))
    return(list(kind = "number", value = as.numeric(t), text = t))
  if (t == "(")
  {
    e = stan_parse_expression(s); stan_expect(s, ")")
    return(e)
  }
  if (t == "[")
    return(list(kind = "vector", elements = stan_parse_arguments(s, "]")))
  if (t == "{")
    return(list(kind = "vector", elements = stan_parse_arguments(s, "}"), array = TRUE))
  if (stan_is_name(t))
  {
    if (stan_accept(s, "("))
      return(list(kind = "call", name = t, arguments = stan_parse_arguments(s, ")")))
    return(list(kind = "name", name = t))
  }
  stop("convert_stan_model: unexpected \"", t, "\".")
}

# --- translation ----------------------------------------------------------------

stan_translate <- function(program, data, data_file = NULL, overwrite = FALSE)
{
  if (!is.null(program[["generated quantities"]]))
    warning("convert_stan_model: the generated quantities block is left out.")
  tr = new.env()
  tr$data = data
  tr$functions = program[["functions"]]
  tr$declarations = list()   # name -> declaration, with role
  tr$statements = character(0)
  tr$depth = 1
  tr$indices = character(0)  # loop indices in scope
  tr$counter = 0
  tr$priors = character(0)   # parameters with a prior statement
  tr$factor_count = 0
  for (st in program[["data"]])
  {
    if (st$kind != "declare") stop("convert_stan_model: the data block holds declarations only.")
    st$role = "data"
    tr$declarations[[st$name]] = st
    if (is.null(data[[st$name]]))
      stop("convert_stan_model: the data ", st$name, " is not in the data given.")
  }
  # (C2640) the transformed data are computed, and become data
  tr$computed = character(0)
  if (length(program[["transformed data"]]) > 0)
  {
    values = stan_transformed_data(tr$declarations, program[["transformed data"]], data, tr$functions)
    tr$computed = names(values)
    for (name in tr$computed) tr$data[[name]] = values[[name]]
    for (st in program[["transformed data"]])
      if (st$kind == "declare")
      {
        st$role = "data"
        st$value = NULL
        tr$declarations[[st$name]] = st
      }
  }
  for (st in program[["parameters"]])
  {
    if (st$kind != "declare") stop("convert_stan_model: the parameters block holds declarations only.")
    if (!is.null(st$value)) stop("convert_stan_model: a parameter cannot be assigned (", st$name, ").")
    st$role = "parameter"
    st = stan_known_sizes(tr, st)
    if (st$type == "cholesky_factor_corr") stan_declare_factor(tr, st) # (C2940)
    else tr$declarations[[st$name]] = st
  }
  program = stan_find_kronecker(tr, program)
  stan_emit(tr, "// transformed parameters", program[["transformed parameters"]], "transformed parameters")
  stan_emit(tr, "// model", program[["model"]], "model")
  # parameters without a prior statement
  defaults = character(0)
  for (name in names(tr$declarations))
  {
    d = tr$declarations[[name]]
    if ((d$role != "parameter") || (name %in% tr$priors))
      next
    defaults = c(defaults, stan_default_prior(tr, d))
    for (L in names(tr$correlation)) if (tr$correlation[[L]] == name) defaults = c(defaults, stan_flat_factor(tr, L))
  }
  tr$statements = c(tr$statements, tr$later)
  # (the factor of a parameter may be read by the priors only)
  body = length(tr$statements)
  tr$statements = c(tr$statements, defaults)
  stan_emit_vectors(tr) # (C3790)
  stan_emit_sums(tr) # (C3160)
  stan_emit_vectors(tr) # (that the sums read)
  stan_emit_factors(tr)
  if (length(defaults) > 0) tr$statements = tr$statements[-(body + seq_along(defaults))]
  stan_emit_odes(tr)
  if (length(tr$correlation) > 0)
    warning("convert_stan_model: ", paste(names(tr$correlation), collapse = ", "), if (length(tr$correlation) == 1) " is a Cholesky factor, written as its correlation matrix " else " are Cholesky factors, written as their correlation matrices ",
            paste(unlist(tr$correlation), collapse = ", "), ": give the initial values of, and read in the results, the correlations.", call. = FALSE)
  if (length(tr$ordered) > 0)
    warning("convert_stan_model: ", paste(tr$ordered, collapse = ", "), if (length(tr$ordered) == 1) " has" else " have", " a flat prior over the increasing vectors, ",
            "and any density of its own is a term of the target, as in Stan. A flat prior cannot be drawn from: give MCMC initial values, in increasing order.", call. = FALSE)
  if (length(tr$beside) > 0)
    warning("convert_stan_model: the density of ", paste(unique(tr$beside), collapse = ", "), " is written as a term of the target beside a prior that is flat between the bounds, as Stan ",
            "does not divide it by the probability of the bounds. The evidence then has no normalising constant for it, and a prior with no limit on one side cannot be drawn from: give MCMC initial values.", call. = FALSE)
  if (length(tr$flat) > 0)
    warning("convert_stan_model: ", paste(tr$flat, collapse = ", "), if (length(tr$flat) == 1) " has" else " have", " no prior in the program, so ",
            "a flat one, as in Stan. It is improper: give MCMC initial values, and do not compare the evidence with that of another model.")
  # the data section
  data_names = names(tr$declarations)[vapply(tr$declarations, function(d) d$role == "data", logical(1))]
  # (what the block computed only if the model reads it, and what it read alone not if ilike cannot hold it)
  read = unique(unlist(regmatches(c(tr$statements, defaults), gregexpr("[A-Za-z_][A-Za-z0-9_]*", c(tr$statements, defaults)))))
  data_names = data_names[(data_names %in% read) | !((data_names %in% tr$computed) |
                          vapply(data_names, function(name) (length(tr$computed) > 0) && (length(dim(tr$data[[name]])) > 2), logical(1)))]
  if (!is.null(data_file)) # (C3580)
    data_section = data_file_sections(lapply(tr$data[data_names], function(x) if (is.logical(x)) x + 0 else if (length(dim(x)) == 3) stan_stack(x) else x),
                                      data_file, overwrite, "convert_stan_model", converted_number)
  else data_items = vapply(data_names, function(name) paste0(name, " = ", stan_data_value(tr$data[[name]], name)), character(1))
  parameters = names(tr$declarations)[vapply(tr$declarations, function(d) d$role == "parameter", logical(1))]
  out = c(paste0("// ilike-version: ", current_ilike_version()), "// converted from Stan by convert_stan_model()")
  if (!is.null(data_file)) out = c(out, data_section)
  else if (length(data_items) > 0)
    out = c(out, paste0("data { ", paste(data_items, collapse = "; "), " }"))
  out = c(out, "model {", if (length(defaults) > 0) c("  // priors from the parameters' constraints (none in the program)", defaults),
          tr$statements, "}")
  # (simplex, cov_matrix and corr_matrix through nuts's automatic transforms, C232)
  movable = all(vapply(parameters, function(name) tr$declarations[[name]]$type %in%
                         c("real", "vector", "row_vector", "matrix", "simplex", "cov_matrix", "corr_matrix"), logical(1)))
  if (movable && (length(parameters) > 0))
    out = c(out, "algorithm mcmc {", stan_ode_solver_line(tr),
            paste0("  move m = nuts([", paste(parameters, collapse = ", "), "], step = 0.1, adapt = dual_averaging(until = iterations(1000), mass = diagonal))"),
            "  termination = iterations(3000)", "}")
  else if (length(parameters) > 0)
    out = c(out, "// (no algorithm section: some parameters are of types nuts cannot move)")
  out
}

stan_data_value <- function(x, name)
{
  if (is.logical(x)) x = as.numeric(x)
  if (!is.numeric(x)) stop("convert_stan_model: the data ", name, " is not numeric.")
  if (any(is.na(x))) stop("convert_stan_model: the data ", name, " has missing values.")
  # the shortest text that reads back as the same number
  number = converted_number
  if (is.matrix(x))
    return(paste0("[", paste(apply(x, 1, function(r) paste0("[", paste(number(r), collapse = ", "), "]")), collapse = ", "), "]"))
  if (length(dim(x)) == 3) return(stan_data_value(stan_stack(x), name)) # (C2980)
  if (!is.null(dim(x)) && length(dim(x)) > 3)
    stop("convert_stan_model: the data ", name, " has more than three dimensions.")
  if (length(x) == 1) return(number(x))
  paste0("[", paste(number(x), collapse = ", "), "]")
}

# the numeric value of a size expression, from the data
stan_value <- function(tr, e)
{
  if (e$kind == "number") return(e$value)
  if (e$kind == "name" && !is.null(tr$data[[e$name]]) && length(tr$data[[e$name]]) == 1) return(as.numeric(tr$data[[e$name]]))
  if (e$kind == "binary" && e$op %in% c("+", "-", "*", "/"))
  {
    a = stan_value(tr, e$left); b = stan_value(tr, e$right)
    if (is.null(a) || is.null(b)) return(NULL)
    return(switch(e$op, "+" = a + b, "-" = a - b, "*" = a*b, "/" = a/b))
  }
  NULL
}

# a declaration with the sizes that call a function (sum(m) - 1) as numbers
stan_known_sizes <- function(tr, st)
{
  number = function(e)
  {
    if (!is.null(stan_value(tr, e))) return(e)
    value = stan_known(tr, e)
    if (is.null(value)) e else stan_number_node(value)
  }
  st$sizes = lapply(st$sizes, number)
  st$array_dims = lapply(st$array_dims, number)
  st
}

stan_line <- function(tr, text) tr$statements = c(tr$statements, paste0(strrep("  ", tr$depth), text))

stan_new_index <- function(tr)
{
  repeat
  {
    tr$counter = tr$counter + 1
    name = paste0("i", tr$counter)
    if (is.null(tr$declarations[[name]]) && !(name %in% tr$indices)) return(name)
  }
}

stan_emit <- function(tr, comment, statements, block)
{
  if (length(statements) == 0) return(invisible())
  tr$mode = list(); tr$pieces = list(); tr$locals = list(); tr$loops = list(); tr$conditions = list()
  stan_plan(tr, statements)
  header = length(tr$statements) + 1
  stan_line(tr, comment)
  for (st in statements) stan_statement(tr, st, block)
  # (C2980) a node has one value: is it the one that each statement read?
  inline = Filter(function(name) identical(tr$mode[[name]], "inline"), names(tr$inline))
  order = if (any(lengths(tr$pieces) > 1) || length(inline) > 0) stan_trace(tr, statements, c(names(tr$pieces), inline))
  if (length(inline) > 0 && (is.null(order) || any(inline %in% c(order$self, order$last))))
    stop("convert_stan_model: the assignments to ", paste(inline, collapse = ", "), " (more than two dimensions) change an element more than once, or their order cannot be followed: this cannot be translated.")
  if (length(order$early) > 0)
    stop("convert_stan_model: ", paste(order$early, collapse = ", "), if (length(order$early) == 1) " is" else " are", " read by another statement before the last assignment, so with a value that is changed later: this cannot be translated.")
  for (name in names(tr$pieces)) stan_join(tr, name, order)
  if (length(tr$statements) == header) tr$statements = tr$statements[-header]
}

stan_statement <- function(tr, st, block)
{
  # y ~ f(a) with the program's f_lpdf is target += f_lpdf(y | a)
  if (st$kind == "sample")
    for (f in paste0(st$distribution, c("_lpdf", "_lpmf"))) if (!is.null(tr$functions[[f]]))
      return(stan_statement(tr, list(kind = "target", value = list(kind = "call", name = f, arguments = c(list(st$target), st$arguments))), block))
  if (st$kind == "assign")
  {
    st$target = stan_flat_index(st$target)
    name = stan_base_name(st$target)
    if (identical(tr$mode[[name]], "data")) return(invisible())
    if (!is.null(tr$locals[[name]])) return(stan_run_scratch(tr, list(st)))
    if (!is.null(st$op)) { st$value = list(kind = "binary", op = st$op, left = st$target, right = st$value); st$op = NULL }
    # (OD3) z = ode_rk45(...): the node is z itself
    if (st$target$kind == "name" && st$value$kind == "call" && stan_is_ode(st$value$name) && is.null(tr$functions[[st$value$name]]) && length(tr$indices) == 0 &&
        identical(tr$mode[[name]], "simple") && !(name %in% tr$assigned) && length(stan_dims(tr$declarations[[name]])) == 2) return(stan_assign_ode(tr, name, st$value))
    # (z[j] = ode_rk45(...) in a loop over j, z with a third dimension for the state)
    if (identical(tr$mode[[name]], "inline") && st$value$kind == "call" && stan_is_ode(st$value$name) && is.null(tr$functions[[st$value$name]]))
      return(stan_assign_ode_each(tr, name, st$target, st$value))
  }
  # loops and branches that only assign scratch variables are run
  if (st$kind %in% c("for", "if"))
  {
    inside = stan_collect(if (st$kind == "for") list(st$body) else Filter(Negate(is.null), list(st$yes, st$no)))
    assigned = unique(vapply(inside$assigned, function(a) a$name, character(1)))
    if (!inside$emits && length(assigned) > 0 && all(assigned %in% c(names(tr$locals), inside$declared))) return(stan_run_scratch(tr, list(st)))
  }
  # (C2710) calls of functions that ilike does not have are replaced
  density = (st$kind == "target") && (st$value$kind == "call") && grepl("_(lpdf|lpmf|log)$", st$value$name) && is.null(tr$functions[[st$value$name]])
  if (density) st$value$arguments = lapply(st$value$arguments, function(a) if (a$kind == "bar") a else stan_expand(tr, a))
  else if (st$kind %in% c("assign", "target", "for", "sample"))
    for (part in c("target", "value", "from", "to")) if (!is.null(st[[part]]) && !(part == "target" && st$kind == "sample" && stan_whole_matrix(tr, st$target))) st[[part]] = stan_expand(tr, st[[part]])
  if (st$kind == "sample") st$arguments = lapply(st$arguments, function(a) stan_expand(tr, a))
  switch(st$kind,
    skip = invisible(),
    kronecker = stan_emit_kronecker(tr, st),
    block = for (b in st$body) stan_statement(tr, b, block),
    declare = {
      if (block %in% c("data", "parameters"))
        stop("convert_stan_model: unexpected declaration of ", st$name, ".")
      mode = if (length(tr$indices) > 0 || length(tr$conditions) > 0) "scratch" else if (is.null(tr$mode[[st$name]])) "simple" else tr$mode[[st$name]]
      value = st$value
      if (mode == "scratch")
      {
        stan_new_scratch(tr, st)
        if (!is.null(value)) stan_run_scratch(tr, list(list(kind = "assign", target = list(kind = "name", name = st$name), value = value)))
        return(invisible())
      }
      if (mode == "inline") return(invisible())
      st$role = if (mode == "data") "data" else "node"
      st$value = NULL
      st = stan_known_sizes(tr, st)
      tr$declarations[[st$name]] = st
      if (!is.null(value) && mode != "data") stan_statement(tr, list(kind = "assign", target = list(kind = "name", name = st$name), value = value), block)
    },
    assign = {
      if (identical(tr$mode[[name]], "inline")) return(invisible())
      if (identical(tr$mode[[name]], "pieces"))
        tr$pieces[[name]] = c(tr$pieces[[name]], list(list(target = st$target, value = st$value, loops = tr$loops, conditions = tr$conditions)))
      else stan_assign(tr, st$target, st$value)
    },
    "if" = {
      # (one whose condition depends on the data only is decided now)
      chosen = stan_known(tr, st$condition)
      if (!is.null(chosen))
      {
        branch = if (chosen != 0) st$yes else st$no
        if (!is.null(branch)) stan_statement(tr, branch, block)
        return(invisible())
      }
      # its terms are 0 on the other branch, and scratch variables a choice
      condition = stan_expand(tr, st$condition)
      before = tr$locals
      outer = tr$conditions
      tr$conditions = c(outer, list(condition))
      stan_statement(tr, st$yes, block)
      yes = tr$locals
      tr$locals = before
      tr$conditions = c(outer, list(list(kind = "unary", op = "!", operand = condition)))
      if (!is.null(st$no)) stan_statement(tr, st$no, block)
      tr$conditions = outer
      for (v in names(before)) if (!identical(yes[[v]], tr$locals[[v]]))
        tr$locals[[v]] = stan_make(stan_text_choose(stan_condition(tr, condition), stan_text(yes[[v]]$v), stan_text(tr$locals[[v]]$v)), before[[v]]$inner, before[[v]]$arrays, dims = stan_shape(before[[v]]))
      tr$locals = tr$locals[names(before)]
    },
    "for" = {
      if (!is.null(tr$declarations[[st$variable]])) stop("convert_stan_model: the loop index ", st$variable, " is also a variable.")
      header = length(tr$statements) + 1
      stan_line(tr, paste0("for (", st$variable, " in ", condition_operand(stan_expr(tr, st$from)), ":", condition_operand(stan_expr(tr, st$to)), ") {"))
      # a scratch variable has no value from one pass to the next: reading one is refused
      carried = intersect(assigned, names(tr$locals))
      empty = function() for (v in carried) tr$locals[[v]]$v <- stan_make(rep(NaN, length(tr$locals[[v]]$v)), tr$locals[[v]]$inner, tr$locals[[v]]$arrays, dims = stan_shape(tr$locals[[v]]))$v
      empty()
      outside = names(tr$locals)
      tr$indices = c(tr$indices, st$variable)
      tr$loops = c(tr$loops, list(list(variable = st$variable, from = st$from, to = st$to)))
      tr$depth = tr$depth + 1
      stan_statement(tr, st$body, block)
      tr$depth = tr$depth - 1
      tr$indices = setdiff(tr$indices, st$variable)
      tr$loops = tr$loops[-length(tr$loops)]
      tr$locals = tr$locals[outside]
      empty()
      if (length(tr$statements) == header) tr$statements = tr$statements[-header] # (nothing is written in it)
      else stan_line(tr, "}")
    },
    sample = {
      if (block != "model") stop("convert_stan_model: sampling statements belong in the model block.")
      stan_sample(tr, st$target, st$distribution, st$arguments, st$truncation)
    },
    target = {
      if (block != "model") stop("convert_stan_model: target += belongs in the model block.")
      v = st$value
      if (density)
      {
        bar = which(vapply(v$arguments, function(a) a$kind == "bar", logical(1)))
        if (length(bar) != 1) stop("convert_stan_model: target += ", v$name, "(y | ...) needs its | .")
        distribution = sub("_(lpdf|lpmf|log)$", "", v$name)
        y = v$arguments[[1]]
        if (distribution %in% c("multi_normal", "multi_normal_cholesky", "lkj_corr_cholesky")) # (C2940)
          return(stan_sample(tr, y, distribution, v$arguments[-(1:bar)], NULL))
        # (a density of what is not a variable with a distribution is a term)
        if (is.null(stan_base_name(y)) || length(tr$conditions) > 0 || (identical(tr$declarations[[stan_base_name(y)]]$role, "node")))
          return(stan_term(tr, v))
        stan_sample(tr, v$arguments[[1]], distribution, v$arguments[-(1:bar)], NULL)
      }
      else stan_term(tr, v, expanded = TRUE)
    },
    stop("convert_stan_model: a statement of kind ", st$kind, " cannot be translated."))
}

# to_vector(M), M a matrix of the program: sampled by columns (stan_sample)
stan_whole_matrix <- function(tr, e)
  e$kind == "call" && e$name %in% c("to_vector", "to_array_1d") && length(e$arguments) == 1 && e$arguments[[1]]$kind == "name" && identical(tr$declarations[[e$arguments[[1]]$name]]$role, "parameter")

# target += v: a term of a factor, or one for each element of a vector
stan_term <- function(tr, v, expanded = FALSE)
{
  if (!expanded) v = stan_expand(tr, v)
  n = stan_length(tr, v)
  if (n == "matrix") stop("convert_stan_model: target += with a matrix cannot be translated.")
  i = if (n != "") stan_new_index(tr)
  tr$factor_count = tr$factor_count + 1
  text = stan_expr(tr, v, i)
  if (length(tr$conditions) > 0) text = paste0("ifelse(", stan_condition(tr, Reduce(stan_and, tr$conditions)), ", ", text, ", 0)")
  stan_line(tr, paste0(if (n != "") paste0("for (", i, " in 1:", condition_operand(n), ") "), "factor target", tr$factor_count, " += ", text))
}

# the value of an expression that depends on the data only, or NULL
stan_known <- function(tr, e)
{
  x = tryCatch(stan_symbolic_compute(tr, e), error = function(err) NULL)
  if (is.null(x) || stan_symbolic(x) || !stan_is_number_value(x) || is.na(x$v)) NULL else x$v
}

# whether an expression reads a parameter, or a variable computed from one
stan_varies <- function(tr, e)
  any(vapply(stan_reads(e), function(name) isTRUE(tr$declarations[[name]]$role %in% c("parameter", "node")), logical(1)))

# the declaration of the variable an expression refers to (name or indexed name)
stan_base_name <- function(e)
{
  if (e$kind == "name") return(e$name)
  if (e$kind == "index") return(stan_base_name(e$target))
  NULL
}

# dimensions of a declared variable: array dims then vector/matrix sizes
stan_dims <- function(d)
{
  sizes = d$sizes
  if (d$type %in% c("simplex", "cov_matrix", "corr_matrix")) sizes = if (d$type == "simplex") d$sizes else c(d$sizes, d$sizes)
  c(d$array_dims, sizes)
}

# the length (as ilike text) of a one-dimensional expression; "" for a
# scalar; stops for a matrix-valued expression used element-wise
stan_length <- function(tr, e)
{
  switch(e$kind,
    number = "",
    computed = if (length(e$dims) == 0) "" else if (length(e$dims) == 1) as.character(e$dims) else "matrix",
    name = {
      if (e$name %in% tr$indices) return("")
      d = tr$declarations[[e$name]]
      if (is.null(d)) stop("convert_stan_model: unknown variable ", e$name, ".")
      dims = stan_dims(d)
      if (length(dims) == 0) return("")
      if (length(dims) == 1) return(stan_expr(tr, dims[[1]]))
      return("matrix")
    },
    index = {
      if (e$target$kind == "computed") return(if (length(e$dims) == length(e$indices)) "" else if (length(e$target$dims) == 1) "" else "matrix")
      d = tr$declarations[[stan_base_name(e)]]
      several = vapply(e$indices, function(i) !(i$kind %in% c("range", "all")) && (stan_length(tr, i) != ""), logical(1))
      if (sum(several) > 1) stop("convert_stan_model: an element with two indices that are arrays cannot be translated.")
      if (e$target$kind != "name")
      {
        if (length(e$indices) == 2) return("")
        if (length(e$indices) != 1 || stan_length(tr, e$target) %in% c("", "matrix")) stop("convert_stan_model: this index of an expression cannot be translated.")
        return(if (any(several)) stan_length(tr, e$indices[[1]]) else "")
      }
      dims = stan_dims(d)
      if (any(several))
      {
        if (length(e$indices) < length(dims)) stop("convert_stan_model: rows of ", e$target$name, " chosen by an array cannot be translated.")
        return(stan_length(tr, e$indices[[which(several)]]))
      }
      left = length(dims) - length(e$indices)
      ranges = vapply(e$indices, function(i) i$kind %in% c("range", "all"), logical(1))
      if (sum(ranges) == 1 && left == 0 && !any(several)) # (x[a:b], x[, j])
      {
        k = which(ranges)
        i = e$indices[[k]]
        if (i$kind == "all") return(stan_expr(tr, dims[[k]]))
        from = if (is.null(i$from)) 1 else stan_known(tr, i$from)
        to = if (is.null(i$to)) stan_value(tr, dims[[k]]) else stan_known(tr, i$to)
        if (is.null(from) || is.null(to))
        {
          # (C2790) limits that move with a loop: x[(t - 3):(t - 1)]
          if (stan_varies(tr, i$from) || stan_varies(tr, i$to)) stop("convert_stan_model: the limits of a slice (x[a:b]) must not depend on parameters.")
          return(paste0(if (is.null(i$to)) stan_expr(tr, dims[[k]]) else condition_operand(stan_expr(tr, i$to)), " - ",
                        if (is.null(i$from)) "1" else condition_operand(stan_expr(tr, i$from)), " + 1"))
        }
        return(as.character(max(0, to - from + 1)))
      }
      if (any(ranges)) stop("convert_stan_model: slices (x[a:b], x[, j]) cannot be translated.")
      if (left <= 0) return("")
      if (left == 1) return(stan_expr(tr, dims[[length(dims)]]))
      "matrix"
    },
    unary = stan_length(tr, e$operand),
    choice = {
      n = c(stan_length(tr, e$yes), stan_length(tr, e$no))
      if (stan_length(tr, e$condition) != "") stop("convert_stan_model: the condition of a ? b : c must be a number.")
      if (any(n == "matrix")) stop("convert_stan_model: a choice (a ? b : c) between matrices cannot be translated.")
      if (n[1] != "") n[1] else n[2]
    },
    binary = {
      if ((e$op == "*") && (stan_length(tr, e$left) == "matrix"))
      {
        # a matrix times a vector: a vector with the matrix's rows
        if (e$left$kind != "name") # (C2980)
        {
          shape = stan_shape_of(tr, e)
          if (is.null(shape) || length(shape$n) != 1) stop("convert_stan_model: this product of a matrix cannot be translated.")
          return(as.character(shape$n))
        }
        d = tr$declarations[[stan_base_name(e$left)]]
        return(stan_expr(tr, stan_dims(d)[[1]]))
      }
      a = stan_length(tr, e$left); b = stan_length(tr, e$right)
      if (a == "matrix" || b == "matrix") stop("convert_stan_model: matrix arithmetic other than a matrix times a vector cannot be translated.")
      if (a != "") a else b
    },
    call = {
      if (e$name %in% stan_reductions) { lapply(e$arguments, function(a) stan_length(tr, a)); return("") }
      if (is.na(stan_functions[e$name]) && !(e$name %in% c("square", "inv")) && !is.null(stan_known(tr, e))) return("") # (a number from the data, as sd(y))
      if (is.na(stan_functions[e$name]) && !(e$name %in% c("square", "inv")))
        stop("convert_stan_model: the function ", e$name, " cannot be translated.")
      ls = vapply(e$arguments, function(a) stan_length(tr, a), character(1))
      ls = ls[ls != ""]
      if (length(ls) == 0) "" else ls[1]
    },
    transpose = stan_length(tr, e$operand),
    stop("convert_stan_model: an expression of kind ", e$kind, " cannot be translated."))
}

stan_functions <- c(exp = "exp", log = "log", sqrt = "sqrt", inv_logit = "inv_logit", logit = "logit", fabs = "abs", abs = "abs",
                    log1p = "log1p", expm1 = "expm1", lgamma = "lgamma", sin = "sin", cos = "cos", tanh = "tanh",
                    fmin = "min", fmax = "max", pow = "pow")

# an expression as ilike text; `element` (a loop index) takes element
# `element` of one-dimensional parts (for vectorised statements)
stan_expr <- function(tr, e, element = NULL)
{
  paren = function(x) paste0("(", x, ")")
  switch(e$kind,
    number = e$text,
    computed = stan_computed_text(e, element),
    transpose = {
      if (is.null(element) || stan_length(tr, e) == "matrix") stop("convert_stan_model: the transpose of a matrix cannot be translated here.")
      stan_expr(tr, e$operand, element)
    },
    name = {
      if (!is.null(element) && stan_length(tr, e) != "") paste0(e$name, "[", element, "]") else e$name
    },
    index = {
      ranges = vapply(e$indices, function(i) i$kind %in% c("range", "all"), logical(1))
      if (any(ranges))
      {
        if (is.null(element) || e$target$kind != "name") stop("convert_stan_model: slices (x[a:b], x[, j]) are translated element by element only.")
        stan_length(tr, e) # (whether it can be)
        e$indices[[which(ranges)]] = { i = e$indices[[which(ranges)]]; from = if (i$kind == "all" || is.null(i$from)) 1 else stan_known(tr, i$from)
                                       if (is.null(from)) list(kind = "computed", text = paste0(condition_operand(stan_expr(tr, i$from)), " + ", element, " - 1"), dims = numeric(0), inner = "scalar", arrays = 0) else
                                       list(kind = "computed", text = if (from == 1) element else paste(element, "+", from - 1), dims = numeric(0), inner = "scalar", arrays = 0) }
        return(stan_expr(tr, e))
      }
      indices = vapply(e$indices, function(i) stan_expr(tr, i), character(1))
      if (length(indices) == 2 && e$target$kind != "name") return(stan_element(tr, e$target, indices))
      if (e$target$kind == "computed")
      {
        if (length(indices) != 1 || length(e$target$dims) != 1) stop("convert_stan_model: an element of a matrix computed by a function cannot be translated.")
        return(stan_computed_text(e$target, indices))
      }
      # (x[g] for the element i of the array g: x[g[i]])
      several = vapply(e$indices, function(i) stan_length(tr, i) != "", logical(1))
      if (any(several))
      {
        if (is.null(element)) stop("convert_stan_model: ", stan_expr(tr, e$target), " indexed by an array is translated element by element only.")
        indices[several] = vapply(e$indices[several], function(i) stan_expr(tr, i, element), character(1))
      }
      if (e$target$kind != "name") # ((a * b)[i] is a[i] * b[i])
        return(tryCatch(stan_expr(tr, e$target, indices), error = function(err) tryCatch(stan_element(tr, e$target, indices), error = function(other) stop(err))))
      if (any(several)) return(paste0(e$target$name, "[", paste(indices, collapse = ", "), "]"))
      if (!is.null(element) && stan_length(tr, e) != "") indices = c(indices, element)
      if (e$target$kind == "name" && stan_is_stacked(tr, e$target$name)) return(stan_place(tr, e$target$name, indices)) # (C2980)
      paste0(stan_expr(tr, e$target), "[", paste(indices, collapse = ", "), "]")
    },
    choice = paste0("ifelse(", stan_condition(tr, e$condition), ", ", stan_expr(tr, e$yes, element), ", ", stan_expr(tr, e$no, element), ")"),
    unary = if (e$op == "!") paste0("ifelse(", stan_condition(tr, e), ", 1, 0)") else if (e$operand$kind == "number") paste0("-", e$operand$text) else paste0("-", condition_operand(stan_expr(tr, e$operand, element))),
    binary = {
      if ((e$op == "*") && (stan_length(tr, e$left) == "matrix"))
      {
        if (is.null(element)) stop("convert_stan_model: a matrix-vector product is translated element by element only (in a vectorised statement or an assignment to a vector).")
        X = e$left
        if (X$kind != "name") return(stan_element(tr, e, element)) # (C2980)
        d = tr$declarations[[stan_base_name(X)]]
        K = stan_value(tr, stan_dims(d)[[2]])
        if (is.null(K)) stop("convert_stan_model: the number of columns of ", stan_base_name(X), " must be known from the data.")
        rowname = stan_expr(tr, X)
        # (a long product by ilike's own: written out it would be very long)
        if ((K > 20) && (X$kind == "name") && (e$right$kind == "name"))
          return(paren(paste0(rowname, "[", element, ", ] %*% ", e$right$name)))
        # (C3790: a vector with a formula for its elements is a node, computed once)
        node = if ((X$kind == "name") && (e$right$kind != "name")) stan_vector_node(tr, e$right, K)
        if (!is.null(node)) return(paren(paste0(rowname, "[", element, ", ] %*% ", node)))
        terms = vapply(seq_len(K), function(k)
          paste0(rowname, "[", element, ", ", k, "] * ", stan_expr(tr, list(kind = "index", target = e$right, indices = list(list(kind = "number", value = k, text = as.character(k)))))),
          character(1))
        return(paren(paste(terms, collapse = " + ")))
      }
      op = switch(e$op, ".*" = "*", "./" = "/", e$op)
      # (a condition used as a number is 1 or 0)
      if (op %in% stan_conditions) return(paste0("ifelse(", stan_condition(tr, e), ", 1, 0)"))
      if (op == "%")
        stop("convert_stan_model: the operator ", e$op, " cannot be translated.")
      paste0(condition_operand(stan_expr(tr, e$left, element)), " ", op, " ", condition_operand(stan_expr(tr, e$right, element)))
    },
    call = {
      if (is.na(stan_functions[e$name]) && !(e$name %in% c("square", "inv", stan_reductions)) && !is.null(stan_known(tr, e)))
        return(condition_operand(stan_number_text(stan_known(tr, e))))
      args = if (!(e$name %in% stan_reductions)) vapply(e$arguments, function(a) stan_expr(tr, a, element), character(1))
      if (e$name == "square") return(paste0("pow(", args[1], ", 2)"))
      if (e$name == "inv") return(paste0("1 / (", args[1], ")"))
      if (e$name %in% stan_reductions) return(stan_reduction(tr, e))
      if (e$name %in% c("rep_vector", "rep_array", "segment", "head", "tail", "cumulative_sum"))
        stop("convert_stan_model: the function ", e$name, " cannot be translated.")
      f = stan_functions[e$name]
      if (is.na(f)) stop("convert_stan_model: the function ", e$name, " cannot be translated.")
      paste0(f, "(", paste(args, collapse = ", "), ")")
    },
    vector = paste0("[", paste(vapply(e$elements, function(a) stan_expr(tr, a), character(1)), collapse = ", "), "]"),
    stop("convert_stan_model: an expression of kind ", e$kind, " cannot be translated."))
}

# sums over the elements of vectors, by ilike's sum, and the sizes of variables
stan_reductions <- c("sum", "mean", "dot_product", "dot_self", "rows", "size", "num_elements")
stan_reduction <- function(tr, e)
{
  a = e$arguments
  if (length(a) != (if (e$name == "dot_product") 2 else 1)) stop("convert_stan_model: the function ", e$name, " takes other arguments.")
  n = stan_length(tr, a[[1]])
  if (n == "matrix" || n == "") stop("convert_stan_model: the function ", e$name, " is translated for vectors only.")
  if (e$name %in% c("rows", "size", "num_elements")) return(n)
  term = switch(e$name, dot_product = list(kind = "binary", op = ".*", left = a[[1]], right = a[[2]]),
                dot_self = list(kind = "call", name = "square", arguments = a), a[[1]])
  i = stan_new_index(tr)
  total = paste0("sum(", i, " in 1:", condition_operand(n), ", ", stan_expr(tr, term, i), ")")
  if (e$name == "mean") paste0("(", total, " / ", condition_operand(n), ")") else total
}

stan_conditions <- c("||", "&&", "==", "!=", "<", "<=", ">", ">=")

# an expression as the condition of ifelse: a comparison, or a number (true unless 0)
stan_condition <- function(tr, e)
{
  if ((e$kind == "unary") && (e$op == "!")) return(paste0("!(", stan_condition(tr, e$operand), ")"))
  if ((e$kind != "binary") || !(e$op %in% stan_conditions)) return(stan_expr(tr, e))
  part = if (e$op %in% c("||", "&&")) stan_condition else stan_expr
  if ((stan_length(tr, e$left) != "") || (stan_length(tr, e$right) != ""))
    stop("convert_stan_model: the operator ", e$op, " is translated between numbers only.")
  paste(condition_operand(part(tr, e$left)), e$op, condition_operand(part(tr, e$right)))
}

# (brackets unless it is a name, a number or an element; also convert_bugs_model's)
condition_operand <- function(text)
  if (grepl("^[A-Za-z0-9_.]+(\\[[^][]*\\])?$", text)) text else paste0("(", text, ")")

stan_assign <- function(tr, target, value)
{
  name = stan_base_name(target)
  d = tr$declarations[[name]]
  if (is.null(d) || !(d$role %in% c("node", "data_node")))
    stop("convert_stan_model: only local and transformed variables can be assigned (", name, ").")
  # a node of ilike is defined once, by one expression in the indices of its loops
  indices = if (target$kind == "index") vapply(target$indices, function(i) if (identical(i$kind, "name")) i$name else "", character(1)) else character(0)
  if (name %in% tr$assigned)
    stop("convert_stan_model: ", name, " is assigned in more than one place, which cannot be translated (write it in one assignment, with a ? b : c if parts differ).")
  if (!setequal(indices, tr$indices) || anyDuplicated(indices))
    stop("convert_stan_model: the assignment to ", stan_expr(tr, target), if (length(tr$indices) > 0) paste0(" in a loop over ", paste(tr$indices, collapse = ", ")),
         " cannot be translated: its indices must be those of its loops.")
  if (target$kind == "name" && length(stan_dims(d)) == 2) return(stan_assign_matrix(tr, name, value))
  tr$assigned = c(tr$assigned, name)
  n = stan_length(tr, target)
  if (n == "matrix") stop("convert_stan_model: assigning a whole matrix (", name, ") cannot be translated.")
  if (n == "")
  {
    stan_line(tr, paste0(stan_expr(tr, target), " <- ", stan_expr(tr, value)))
    return(invisible())
  }
  # ({a, b, c}: a choice between its elements)
  if (value$kind == "vector") value = tryCatch(stan_symbolic_call(tr, value), error = function(err) value)
  i = stan_new_index(tr)
  # (a node can be read whole, in %*%, only if its loop ends at a number)
  size = tr$data[[n]]
  if ((length(size) == 1) && (size > 20)) n = as.character(size)
  stan_line(tr, paste0("for (", i, " in 1:", condition_operand(n), ") ", stan_expr(tr, target, i), " <- ", stan_expr(tr, value, i)))
}

# M = e: a node written by its elements, or, if e is not known by elements and M
# is small, a scratch variable
stan_assign_matrix <- function(tr, name, value)
{
  # (C2940) a Cholesky factor: the matrix it is of is kept, and its node added if it is read
  if (value$kind == "call" && value$name == "cholesky_decompose") return(invisible(stan_factor_node(tr, value$arguments[[1]], name)))
  if (value$kind == "name" && !is.null(tr$covariance[[value$name]]) && isTRUE(startsWith(value$name, "chol")))
  {
    # (cholesky_decompose, already given a name of its own)
    S = tr$covariance[[value$name]]
    tr$covariance[[value$name]] = NULL
    tr$declarations[[value$name]] = NULL
    return(invisible(stan_factor_node(tr, S, name)))
  }
  S = stan_covariance_of(tr, value)
  if (!is.null(S)) tr$products[[name]] = S
  if (value$kind != "computed" && stan_large_product(tr, value))
  {
    tr$large_elements = TRUE
    on.exit(tr$large_elements <- FALSE)
  }
  dims = vapply(stan_dims(tr$declarations[[name]]), function(e) { v = stan_value(tr, e); if (is.null(v)) NA else v }, numeric(1))
  at = c(stan_new_index(tr), stan_new_index(tr))
  text = if (value$kind != "computed") tryCatch({
    s = stan_shape_of(tr, value)
    if (!is.null(s) && !identical(as.numeric(s$n), as.numeric(dims))) stop("convert_stan_model: ", name, " is given a matrix of another size.")
    stan_element(tr, value, at) }, error = function(err) NULL)
  if (!is.null(text))
  {
    tr$assigned = c(tr$assigned, name)
    return(stan_line(tr, paste0("for (", at[1], " in 1:", dims[1], ") for (", at[2], " in 1:", dims[2], ") ", name, "[", at[1], ", ", at[2], "] <- ", text)))
  }
  d = tr$declarations[[name]]
  tr$declarations[[name]] = NULL
  tr$assigned = c(tr$assigned, name)
  stan_new_scratch(tr, d)
  stan_run_scratch(tr, list(list(kind = "assign", target = list(kind = "name", name = name), value = value)))
}

# Stan's distributions: the ilike call (as text) from the arguments' texts
stan_distribution <- function(name, a, n_trials = NULL)
{
  f = function(g, ...) paste0(g, "(", paste(c(...), collapse = ", "), ")")
  switch(name,
    normal = f("norm", a[1], a[2]), std_normal = "norm(0, 1)", lognormal = f("lnorm", a[1], a[2]), gamma = f("gamma", a[1], a[2]),
    inv_gamma = f("invgamma", a[1], a[2]), beta = f("beta", a[1], a[2]), exponential = f("exp", a[1]),
    uniform = f("unif", a[1], a[2]), cauchy = f("cauchy", a[1], a[2]), student_t = f("t", a[1], a[2], a[3]),
    double_exponential = f("laplace", a[1], a[2]), logistic = f("logis", a[1], a[2]), weibull = f("weibull", a[1], a[2]),
    chi_square = f("chisq", a[1]), von_mises = f("vonmises", a[1], a[2]),
    poisson = f("pois", a[1]), poisson_log = f("pois", paste0("exp(", a[1], ")")),
    bernoulli = f("bern", a[1]), bernoulli_logit = f("bern", paste0("inv_logit(", a[1], ")")),
    binomial = f("binom", a[1], a[2]), binomial_logit = f("binom", a[1], paste0("inv_logit(", a[2], ")")),
    neg_binomial = f("negbinom", a[1], paste0("(", a[2], ") / (1 + (", a[2], "))")),
    neg_binomial_2 = f("negbinom", a[2], paste0("(", a[2], ") / ((", a[1], ") + (", a[2], "))")),
    categorical = f("categorical", a[1]), multinomial = f("multinom", n_trials, a[1]), dirichlet = f("dirichlet", a[1]),
    multi_normal = f("mvnorm", a[1], a[2]), multi_student_t = f("mvt", a[1], a[2], a[3]),
    wishart = f("wishart", a[1], a[2]), inv_wishart = f("invwishart", a[1], a[2]),
    lkj_corr = f("lkj", a[1]),
    stop("convert_stan_model: the distribution ", name, " cannot be translated."))
}

stan_vector_distributions <- c("categorical", "multinomial", "dirichlet", "multi_normal", "multi_student_t", "wishart", "inv_wishart", "lkj_corr")

stan_sample <- function(tr, target, distribution, arguments, truncation)
{
  # y ~ bernoulli_logit_glm(x, alpha, beta) is y ~ bernoulli_logit(alpha + x * beta)
  glm = c(bernoulli_logit_glm = "bernoulli_logit", poisson_log_glm = "poisson_log", normal_id_glm = "normal")
  if (distribution %in% names(glm) && length(arguments) >= 3)
  {
    mean = list(kind = "binary", op = "+", left = arguments[[2]], right = list(kind = "binary", op = "*", left = arguments[[1]], right = arguments[[3]]))
    arguments = c(list(mean), arguments[-(1:3)])
    distribution = glm[[distribution]]
  }
  # to_vector(M) ~ d(a, b): each column of M
  if (target$kind == "call" && target$name %in% c("to_vector", "to_array_1d") && target$arguments[[1]]$kind == "name" && length(tr$conditions) == 0 &&
      length(stan_dims(tr$declarations[[target$arguments[[1]]$name]])) == 2 && all(vapply(arguments, function(a) stan_length(tr, a) == "", logical(1))))
  {
    M = target$arguments[[1]]
    j = stan_new_index(tr)
    return(stan_statement(tr, list(kind = "for", variable = j, from = stan_number_node(1), to = stan_dims(tr$declarations[[M$name]])[[2]],
                                   body = list(kind = "sample", target = list(kind = "index", target = M, indices = list(list(kind = "all"), list(kind = "name", name = j))),
                                               distribution = distribution, arguments = arguments, truncation = truncation)), "model"))
  }
  if (distribution == "multi_normal_cholesky" && length(arguments) == 2)
  {
    L = arguments[[2]]
    S = if (L$kind == "name" && !is.null(tr$products[[L$name]])) tr$products[[L$name]] else stan_covariance_of(tr, L)
    y = stan_base_name(target)
    if (is.null(S) || is.null(y) || length(tr$conditions) > 0 || identical(tr$declarations[[y]]$role, "node")) return(stan_multi_normal_term(tr, target, arguments[[1]], L = L))
    distribution = "multi_normal"
    arguments[[2]] = stan_expand(tr, S)
  }
  # L ~ lkj_corr_cholesky(eta) is its correlations' lkj(eta)
  if (distribution == "lkj_corr_cholesky")
  {
    R = if (target$kind == "name") tr$correlation[[target$name]]
    if (is.null(R) || length(tr$conditions) > 0) stop("convert_stan_model: lkj_corr_cholesky is translated for a parameter that is a cholesky_factor_corr.")
    target = stan_name_node(R)
    distribution = "lkj_corr"
  }
  if (distribution == "multi_normal" && length(arguments) == 2 && (is.null(stan_base_name(target)) || length(tr$conditions) > 0 || identical(tr$declarations[[stan_base_name(target)]]$role, "node")))
    return(stan_multi_normal_term(tr, target, arguments[[1]], S = arguments[[2]]))
  name = stan_base_name(target)
  d = if (is.null(name) || length(tr$conditions) > 0 || distribution == "categorical_logit") list(role = "node") else tr$declarations[[name]]
  if (is.null(d)) stop("convert_stan_model: unknown variable ", name, ".")
  # (Stan adds the density of a transformed variable to the target, as any other term, with no Jacobian)
  # (nor does it divide by the probability of the order: any density of an ordered vector is a term, C2790)
  in_order = (d$role == "parameter") && isTRUE(d$ordered)
  if ((d$role == "node") || in_order)
  {
    density = paste0(distribution, c("_lpdf", "_lpmf"))
    density = density[density %in% names(stan_library_functions())]
    if (length(density) == 0 || !is.null(truncation))
      stop("convert_stan_model: the distribution ", distribution, " of ", if (is.null(name)) "an expression" else paste(if (in_order) "the ordered vector" else "the transformed variable", name), " cannot be translated.")
    return(stan_term(tr, list(kind = "call", name = density[1], arguments = c(list(target), arguments))))
  }
  # Stan does not divide by the probability of a parameter's bounds (a T[,] does)
  inside = FALSE
  if ((d$role == "parameter") && (!is.null(d$lower) || !is.null(d$upper)) && !(distribution %in% c("dirichlet", "wishart", "inv_wishart", "lkj_corr")))
  {
    whole_variable = stan_covers(tr, target, d)
    if (!is.null(truncation))
    {
      if (!whole_variable) stop("convert_stan_model: a truncation T[,] on part of ", name, ", which has bounds of its own, cannot be translated.")
    }
    else
    {
      support = stan_support(distribution, arguments)
      inside = whole_variable && stan_within(tr, support, list(d$lower, d$upper))
      if (!inside && !(whole_variable && stan_has_counterpart(tr, distribution, arguments, d)))
        return(stan_bounded_term(tr, name, target, distribution, arguments, support, whole_variable))
    }
  }
  if (d$role == "parameter") tr$priors = c(tr$priors, name)
  whole = distribution %in% stan_vector_distributions && distribution != "categorical"
  n = if (whole) "" else stan_length(tr, target)
  # (a row of an array of vectors, or of a matrix, is x[i, ])
  row = function(e) e$kind == "index" && e$target$kind == "name" && length(e$indices) == 1 && length(stan_dims(tr$declarations[[e$target$name]])) == 2 && stan_length(tr, e$indices[[1]]) == ""
  row_text = function(e) paste0(e$target$name, "[", stan_expr(tr, e$indices[[1]]), ", ]")
  if (n == "matrix") stop("convert_stan_model: a vectorised statement on the matrix ", name, " cannot be translated.")
  element = if (n == "") NULL else stan_new_index(tr)
  args = vapply(arguments, function(a) {
    if (whole || distribution == "categorical")
    {
      if (row(a) && !(distribution %in% c("wishart", "inv_wishart", "lkj_corr"))) return(row_text(a))
      if (!(a$kind %in% c("name", "number", "vector", "computed", "index"))) a = stan_symbolic_call(tr, a)
      if (!(a$kind %in% c("name", "number", "vector", "computed"))) stop("convert_stan_model: the vector arguments of ", distribution, " must be variables or numbers (", name, ").")
      return(stan_expr(tr, a))
    }
    stan_expr(tr, a, element)
  }, character(1))
  n_trials = NULL
  if (distribution == "multinomial")
  {
    if (is.null(tr$data[[name]])) stop("convert_stan_model: multinomial needs its counts (", name, ") as data.")
    n_trials = as.character(sum(tr$data[[name]]))
  }
  if (distribution == "lkj_corr")
  {
    K = stan_value(tr, stan_dims(d)[[1]])
    args = c(args, if (is.null(K)) character(0) else as.character(K))
  }
  call = stan_distribution(distribution, args, n_trials)
  if (distribution == "lkj_corr" && length(args) == 2) call = paste0("lkj(", args[1], ", ", args[2], ")")
  # truncation, and the parameter's constraints
  lower = if (!is.null(truncation$lower)) stan_expr(tr, truncation$lower) else NULL
  upper = if (!is.null(truncation$upper)) stan_expr(tr, truncation$upper) else NULL
  if (!is.null(truncation) && distribution != "normal")
    stop("convert_stan_model: truncation T[,] is translated for normal only (", name, ").")
  if ((d$role == "parameter") && is.null(truncation) && !inside)
  {
    lower = if (!is.null(d$lower)) stan_expr(tr, d$lower) else NULL
    upper = if (!is.null(d$upper)) stan_expr(tr, d$upper) else NULL
  }
  if (!is.null(lower) || !is.null(upper))
    call = stan_constrained(name, distribution, args, lower, upper, call)
  if (whole && row(target))
  {
    return(stan_line(tr, paste0(row_text(target), " ~ ", call)))
  }
  targettext = if (is.null(element)) stan_expr(tr, target) else stan_expr(tr, target, element)
  if (is.null(element))
    stan_line(tr, paste0(targettext, " ~ ", call))
  else
    stan_line(tr, paste0("for (", element, " in 1:", condition_operand(n), ") ", targettext, " ~ ", call))
}

# --- a parameter with bounds (C2880) ---
# A distribution is kept as the prior if it is on the whole variable and its
# support is within the bounds, or ilike has it on the bounds (stan_constrained).
# Otherwise the prior is flat (or uniform) between the bounds, and the density a
# term of the target, as in Stan.

# whether a statement is on every element: x, or x[i] in a loop over all of them
stan_covers <- function(tr, target, d)
{
  if (target$kind == "name") return(TRUE)
  if (target$kind != "index" || target$target$kind != "name") return(FALSE)
  dims = stan_dims(d)
  if (length(target$indices) > length(dims)) return(FALSE)
  names = character(0)
  for (k in seq_along(target$indices))
  {
    i = target$indices[[k]]
    if (i$kind == "all") next
    loop = if (i$kind == "name") Filter(function(l) l$variable == i$name, tr$loops)
    if (length(loop) != 1 || i$name %in% names) return(FALSE)
    names = c(names, i$name)
    from = stan_known(tr, loop[[1]]$from); to = stan_known(tr, loop[[1]]$to); size = stan_known(tr, dims[[k]])
    if (is.null(from) || is.null(to) || is.null(size) || from != 1 || to != size) return(FALSE)
  }
  TRUE
}

# the support of a distribution: its limits (NULL for none)
stan_support <- function(distribution, arguments)
{
  if (distribution %in% c("lognormal", "gamma", "inv_gamma", "exponential", "weibull", "chi_square")) return(list(stan_number_node(0), NULL))
  if (distribution == "beta") return(list(stan_number_node(0), stan_number_node(1)))
  if (distribution == "uniform") return(arguments[1:2])
  list(NULL, NULL)
}

# a limit as a number (NA if it is not known): side 1 the lower one, 2 the upper
stan_limit <- function(tr, e, side)
{
  if (is.null(e)) return(c(-Inf, Inf)[side])
  value = stan_known(tr, e)
  if (is.null(value)) NA else as.numeric(value)
}

# whether the interval a is within b (limits that are not numbers: only if they are the same)
stan_within <- function(tr, a, b)
  all(vapply(1:2, function(side)
  {
    if (is.null(b[[side]]) || (!is.null(a[[side]]) && stan_same_expression(a[[side]], b[[side]]))) return(TRUE)
    x = stan_limit(tr, a[[side]], side); y = stan_limit(tr, b[[side]], side)
    isTRUE(if (side == 1) x >= y else x <= y)
  }, logical(1)))

# whether stan_constrained has the distribution between the bounds, up to a constant factor
stan_has_counterpart <- function(tr, distribution, arguments, d)
{
  half = is.null(d$upper) && identical(stan_limit(tr, d$lower, 1), 0)
  centre = switch(distribution, normal = , cauchy = arguments[[1]], student_t = arguments[[2]], NULL)
  if (half && !is.null(centre) && identical(as.numeric(stan_known(tr, centre)), 0)) return(TRUE)
  (distribution %in% c("normal", "std_normal")) && !any(vapply(c(arguments, list(d$lower, d$upper)), function(e) stan_varies(tr, e), logical(1)))
}

stan_bounded_term <- function(tr, name, target, distribution, arguments, support, whole_variable)
{
  d = tr$declarations[[name]]
  if (distribution == "std_normal")
  {
    distribution = "normal"
    arguments = list(stan_number_node(0), stan_number_node(1))
  }
  binary = function(op, a, b) list(kind = "binary", op = op, left = a, right = b)
  # (a uniform density: -log(b - a) for each element)
  density = if (distribution == "uniform")
      binary("-", binary(".*", stan_number_node(0), target), list(kind = "call", name = "log", arguments = list(binary("-", arguments[[2]], arguments[[1]]))))
    else list(kind = "call", name = paste0(distribution, "_lpdf"), arguments = c(list(target), arguments))
  if ((distribution != "uniform") && !(density$name %in% names(stan_library_functions())))
    stop("convert_stan_model: the prior of ", name, " is ", distribution, " on a constrained range, or on some of its elements, which cannot be translated.")
  if (!stan_within(tr, list(d$lower, d$upper), support))
  {
    if (whole_variable)
      # (the prior is on the bounds and the support, as Stan's density is 0 outside it)
      for (side in 1:2)
      {
        key = c("lower", "upper")[side]
        if (is.null(support[[side]])) next
        x = stan_limit(tr, d[[key]], side); y = stan_limit(tr, support[[side]], side)
        if (is.null(d[[key]]) || isTRUE(if (side == 1) y > x else y < x)) tr$declarations[[name]][[key]] = support[[side]]
        else if (is.na(x - y) && !stan_same_expression(d[[key]], support[[side]]))
          stop("convert_stan_model: ", name, " has a bound and a ", distribution, " prior with another limit, which depend on parameters: this cannot be translated.")
      }
    else
    {
      outside = Filter(Negate(is.null), list(if (!is.null(support[[1]])) binary("<", target, support[[1]]), if (!is.null(support[[2]])) binary(">", target, support[[2]])))
      density = list(kind = "choice", condition = Reduce(function(a, b) binary("||", a, b), outside),
                     yes = list(kind = "call", name = "negative_infinity", arguments = list()), no = density)
    }
  }
  tr$beside = c(tr$beside, name)
  stan_term(tr, density)
}

# the distribution between the bounds, where ilike has it (stan_has_counterpart, or a T[,])
stan_constrained <- function(name, distribution, a, lower, upper, call)
{
  zero = function(x) !is.null(x) && suppressWarnings(!is.na(as.numeric(x))) && as.numeric(x) == 0
  if (distribution %in% c("dirichlet", "wishart", "inv_wishart", "lkj_corr")) return(call)
  if (distribution == "std_normal")
  {
    distribution = "normal"
    a = c("0", "1")
  }
  if (distribution == "normal")
  {
    if (zero(lower) && is.null(upper) && zero(a[1])) return(paste0("halfnorm(", a[2], ")"))
    return(paste0("tnorm(", a[1], ", ", a[2], ", ", if (is.null(lower)) "-Inf" else lower, ", ", if (is.null(upper)) "Inf" else upper, ")"))
  }
  if (distribution == "cauchy") return(paste0("halfcauchy(", a[2], ")"))
  if (distribution == "student_t") return(paste0("halft(", a[1], ", ", a[3], ")"))
  stop("convert_stan_model: the prior of ", name, " is ", distribution, " on a constrained range, which cannot be translated.")
}

# a parameter with no sampling statement: the prior its constraints imply, which
# is uniform, or flat (improper) if they do not bound it
stan_default_prior <- function(tr, d)
{
  name = d$name
  dims = stan_dims(d)
  if (d$type == "simplex")
  {
    K = stan_value(tr, d$sizes[[1]])
    if (is.null(K)) stop("convert_stan_model: the size of the simplex ", name, " must be known from the data.")
    if (length(dims) > 2) stop("convert_stan_model: the parameter ", name, " has more than two dimensions.")
    # (an array of simplexes: a row each)
    return(paste0("  ", if (length(dims) == 2) paste0("for (i0 in 1:", condition_operand(stan_expr(tr, dims[[1]])), ") "), name, if (length(dims) == 2) "[i0, ]",
                  " ~ dirichlet([", paste(rep("1", K), collapse = ", "), "])"))
  }
  if (d$type == "corr_matrix")
  {
    K = stan_value(tr, d$sizes[[1]])
    return(paste0("  ", name, " ~ lkj(1", if (is.null(K)) "" else paste0(", ", K), ")"))
  }
  if (!(d$type %in% c("real", "vector", "row_vector", "matrix")) || (length(dims) > 2))
    stop("convert_stan_model: the parameter ", name, " has no prior: a flat prior is translated for numbers, vectors and matrices only.")
  if (isTRUE(d$ordered)) # (C2790)
  {
    if (length(dims) > 1) stop("convert_stan_model: ", name, " is an array of ordered vectors, which cannot be translated.")
    tr$ordered = c(tr$ordered, name)
    K = stan_expr(tr, dims[[1]])
    return(paste0("  ", name, " ~ ordered(", if (!is.null(d$lower)) "flat(0, Inf), ", K, ")"))
  }
  if (!is.null(d$lower) && !is.null(d$upper))
    call = paste0("unif(", stan_expr(tr, d$lower), ", ", stan_expr(tr, d$upper), ")")
  else
  {
    if (!(name %in% tr$beside)) tr$flat = c(tr$flat, name)
    call = if (is.null(d$lower) && is.null(d$upper)) "flat()" else
      paste0("flat(", if (is.null(d$lower)) "-Inf" else stan_expr(tr, d$lower), ", ", if (is.null(d$upper)) "Inf" else stan_expr(tr, d$upper), ")")
  }
  indices = c("i0", "j0")[seq_along(dims)]
  loops = vapply(seq_along(dims), function(k) paste0("for (", indices[k], " in 1:", condition_operand(stan_expr(tr, dims[[k]])), ") "), character(1))
  start = paste0("  ", paste(loops, collapse = ""))
  c(paste0(start, name, if (length(dims) > 0) paste0("[", paste(indices, collapse = ", "), "]"), " ~ ", call),
    # (C2740) flat between the bounds: unif's density is 1/(upper - lower)
    if (!is.null(d$lower) && !is.null(d$upper) && (stan_varies(tr, d$lower) || stan_varies(tr, d$upper)))
      paste0(start, "factor range_", name, " += log((", stan_expr(tr, d$upper), ") - (", stan_expr(tr, d$lower), "))"))
}
