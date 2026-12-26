# Functions in Stan programs: the program's own (its functions block), and some
# of Stan's that ilike does not have, written in Stan below (dev/done.md C2710).
#
# In the transformed data block a call is run, on numbers (convert_stan_data.R).
# Elsewhere its arguments may read parameters, and there are two ways:
#   1. by substitution: if the body only declares, assigns whole variables,
#      chooses (if) and returns, the call is replaced by the returned expression
#      with the arguments in it. Vectors stay vectors, so a vectorised statement
#      stays a loop.
#   2. by running it symbolically: each element of a value is a number or the
#      text of an ilike expression, so loops, assignments to elements and matrix
#      algebra are carried out, and the result is one expression an element
#      (a node of kind "computed"). For results of known, moderate size.

stan_library_source <- '
real log1m(real x) { return log1p(-x); }
real log1p_exp(real x) { return x > 0 ? x + log1p(exp(-x)) : log1p(exp(x)); }
real log_inv_logit(real x) { return -log1p_exp(-x); }
real log1m_inv_logit(real x) { return -log1p_exp(x); }
real log1m_exp(real x) { return log1p(-exp(x)); }
real log_sum_exp(real a, real b) { return a > b ? a + log1p(exp(b - a)) : b + log1p(exp(a - b)); }
real log_diff_exp(real a, real b) { return a + log1p(-exp(b - a)); }
real log_mix(real theta, real a, real b) { return log_sum_exp(log(theta) + a, log1p(-theta) + b); }
real inv_sqrt(real x) { return 1 / sqrt(x); }
real inv_square(real x) { return 1 / square(x); }
real log10(real x) { return log(x) / 2.302585092994046; }
real log2(real x) { return log(x) / 0.6931471805599453; }
real exp2(real x) { return exp(x * 0.6931471805599453); }
real lbeta(real a, real b) { return lgamma(a) + lgamma(b) - lgamma(a + b); }
real lchoose(real n, real k) { return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1); }
real binomial_coefficient_log(real n, real k) { return lchoose(n, k); }
real fma(real a, real b, real c) { return a .* b + c; }
real lmultiply(real a, real b) { return a .* log(b); }
real multiply_log(real a, real b) { return a .* log(b); }
real normal_lpdf(real y, real m, real s) { return -0.9189385332046728 - log(s) - 0.5 * square((y - m) ./ s); }
real std_normal_lpdf(real y) { return -0.9189385332046728 - 0.5 * square(y); }
real lognormal_lpdf(real y, real m, real s) { return -0.9189385332046728 - log(s) - log(y) - 0.5 * square((log(y) - m) ./ s); }
real exponential_lpdf(real y, real r) { return log(r) - r .* y; }
real gamma_lpdf(real y, real a, real b) { return a .* log(b) - lgamma(a) + (a - 1) .* log(y) - b .* y; }
real inv_gamma_lpdf(real y, real a, real b) { return a .* log(b) - lgamma(a) - (a + 1) .* log(y) - b ./ y; }
real beta_lpdf(real y, real a, real b) { return (a - 1) .* log(y) + (b - 1) .* log1p(-y) - lbeta(a, b); }
real cauchy_lpdf(real y, real m, real s) { return -1.1447298858494002 - log(s) - log1p(square((y - m) ./ s)); }
real double_exponential_lpdf(real y, real m, real s) { return -log(2 * s) - fabs(y - m) ./ s; }
real logistic_lpdf(real y, real m, real s) { return -(y - m) ./ s - log(s) - 2 * log1p_exp(-(y - m) ./ s); }
real student_t_lpdf(real y, real nu, real m, real s) { return lgamma((nu + 1) / 2) - lgamma(nu / 2) - 0.5 * log(3.141592653589793 * nu) - log(s) - (nu + 1) / 2 .* log1p(square((y - m) ./ s) ./ nu); }
real chi_square_lpdf(real y, real nu) { return -nu / 2 * log(2) - lgamma(nu / 2) + (nu / 2 - 1) .* log(y) - y / 2; }
real weibull_lpdf(real y, real a, real s) { return log(a) - log(s) + (a - 1) .* log(y ./ s) - pow(y ./ s, a); }
real bernoulli_lpmf(int y, real p) { return y == 1 ? log(p) : log1p(-p); }
real bernoulli_logit_lpmf(int y, real x) { return y == 1 ? log_inv_logit(x) : log1m_inv_logit(x); }
real binomial_lpmf(int y, int n, real p) { return lchoose(n, y) + y .* log(p) + (n - y) .* log1p(-p); }
real binomial_logit_lpmf(int y, int n, real x) { return lchoose(n, y) + y .* log_inv_logit(x) + (n - y) .* log1m_inv_logit(x); }
real poisson_lpmf(int y, real m) { return y .* log(m) - m - lgamma(y + 1); }
real poisson_log_lpmf(int y, real x) { return y .* x - exp(x) - lgamma(y + 1); }
real neg_binomial_2_lpmf(int y, real m, real p) { return lgamma(y + p) - lgamma(p) - lgamma(y + 1) + p .* log(p ./ (m + p)) + y .* log(m ./ (m + p)); }
real dirichlet_lpdf(vector p, vector a) { return lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) .* log(p)); }
real categorical_lpmf(int y, vector p) { return log(p[y]); }
real categorical_logit_lpmf(int y, vector x) { return log_softmax(x)[y]; }
'

# densities with a vector for a point or a parameter (the others are of numbers, summed over vectors)
stan_of_vectors <- c("categorical_lpmf", "categorical_logit_lpmf", "dirichlet_lpdf")

# --- parsing --------------------------------------------------------------------

# the statements of a functions block: name -> a list of definitions
stan_parse_functions <- function(s, close = "}")
{
  functions = list()
  while (stan_peek(s) != close)
  {
    type = stan_parse_function_type(s)
    name = stan_next(s)
    stan_expect(s, "(")
    formals = character(0)
    types = character(0)
    if (!stan_accept(s, ")"))
      repeat
      {
        types = c(types, stan_parse_function_type(s))
        formals = c(formals, stan_next(s))
        if (stan_accept(s, ")")) break
        stan_expect(s, ",")
      }
    if (stan_accept(s, ";")) next # (declared before its definition)
    functions[[name]] = c(functions[[name]], list(list(name = name, type = type, formals = formals, types = types, body = stan_parse_statement(s))))
  }
  functions
}

stan_parse_function_type <- function(s)
{
  stan_accept(s, "data")
  type = stan_next(s)
  array = type == "array"
  if (array)
  {
    stan_expect(s, "[")
    while (stan_accept(s, ",")) {}
    stan_expect(s, "]")
    type = stan_next(s)
  }
  if (stan_accept(s, "[")) # (the older real[] and real[,])
  {
    array = TRUE
    while (stan_accept(s, ",")) {}
    stan_expect(s, "]")
  }
  if (!(type %in% c("real", "int", "vector", "row_vector", "matrix", "void")))
    stop("convert_stan_model: the functions block has the type ", type, ", which cannot be translated.")
  if (array) paste("array", type) else type
}

stan_library <- new.env()
stan_library_functions <- function()
{
  if (is.null(stan_library$functions))
  {
    tokens = stan_tokens(stan_library_source)
    stan_library$functions = stan_parse_functions(stan_cursor(tokens), "")
  }
  stan_library$functions
}

# the function a call names: the program's first
stan_find_function <- function(functions, name, n)
{
  found = c(functions[[name]], if (is.null(functions[[name]])) stan_library_functions()[[name]])
  if (is.null(found)) return(NULL)
  right = Filter(function(f) length(f$formals) == n, found)
  if (length(right) == 0) stop("convert_stan_model: the function ", name, " is called with ", n, " argument(s), but takes ", length(found[[1]]$formals), ".")
  if (length(right) > 1) stop("convert_stan_model: the function ", name, " is defined more than once for ", n, " argument(s), which cannot be translated.")
  right[[1]]
}

# --- 1. by substitution -----------------------------------------------------------

stan_not_simple <- function(...) stop(structure(class = c("stan_not_simple", "error", "condition"), list(message = paste0(...), call = NULL)))

stan_children <- c("left", "right", "operand", "condition", "yes", "no", "target", "from", "to")

# an expression with every part replaced by f(part)
stan_map <- function(e, f)
{
  for (part in stan_children) if (!is.null(e[[part]])) e[[part]] = f(e[[part]])
  for (part in c("arguments", "indices", "elements")) if (!is.null(e[[part]])) e[[part]] = lapply(e[[part]], f)
  e
}

stan_size_of <- function(e) # (the number of its parts)
{
  n = 1
  stan_map(e, function(part) { n <<- n + stan_size_of(part); part })
  n
}

stan_substitute <- function(e, values)
{
  if (e$kind == "name")
  {
    if (is.null(values[[e$name]])) return(e)
    if (identical(values[[e$name]], NA)) stan_not_simple(e$name, " is used before it is assigned.")
    return(values[[e$name]])
  }
  stan_map(e, function(part) stan_substitute(part, values))
}

# what a list of statements returns, given the values of the function's variables
# (NULL if it does not return: then `values` in the result are the variables')
stan_inline <- function(statements, values)
{
  while (length(statements) > 0)
  {
    st = statements[[1]]
    statements = statements[-1]
    if (st$kind == "block") statements = c(st$body, statements)
    else if (st$kind == "skip") next
    else if (st$kind == "return")
    {
      if (is.null(st$value)) stan_not_simple("it returns nothing.")
      return(list(result = stan_substitute(st$value, values)))
    }
    else if (st$kind == "declare")
      values[[st$name]] = if (is.null(st$value)) NA else stan_substitute(st$value, values)
    else if (st$kind == "assign" && st$target$kind == "name")
    {
      value = if (is.null(st$op)) st$value else list(kind = "binary", op = st$op, left = st$target, right = st$value)
      values[[st$target$name]] = stan_substitute(value, values)
    }
    else if (st$kind == "if")
    {
      # each branch goes on with the statements after it
      condition = stan_substitute(st$condition, values)
      yes = stan_inline(c(list(st$yes), statements), values)
      no = stan_inline(c(if (!is.null(st$no)) list(st$no), statements), values)
      if (is.null(yes$result) || is.null(no$result)) stan_not_simple("a branch does not return.")
      return(list(result = list(kind = "choice", condition = condition, yes = yes$result, no = no$result)))
    }
    else stan_not_simple("it has a loop, or an assignment to an element.")
  }
  list(result = NULL, values = values)
}

# an expression with the calls of functions that ilike does not have replaced
stan_expand <- function(tr, e, depth = 0)
{
  if (is.null(e)) return(NULL)
  if (depth > 40) stop("convert_stan_model: a function that calls itself cannot be translated.")
  if (e$kind == "computed") return(e)
  if (e$kind == "index" && isTRUE(stan_base_name(e) %in% names(tr$inline)) && !(stan_base_name(e) %in% names(tr$locals))) return(stan_inline_element(tr, e, depth)) # (C2980)
  # a scratch variable's value
  if (e$kind %in% c("name", "index") && isTRUE(stan_base_name(e) %in% names(tr$locals)))
    return(tryCatch(stan_symbolic_call(tr, e), error = function(err) stop("convert_stan_model: ", stan_base_name(e), ": ",
      sub("^convert_stan_model: (transformed data: )?", "", conditionMessage(err)), call. = FALSE)))
  # (a product of large matrices: written by its elements, as sums, so what it is
  # made of is not written out)
  if (!isTRUE(tr$large) && stan_large_product(tr, e))
  {
    tr$large = TRUE
    on.exit(tr$large <- FALSE)
  }
  if (!(e$kind == "call" && stan_is_ode(e$name))) # (whose first argument is a function)
    e = stan_map(e, function(part) stan_expand(tr, part, depth))
  if (isTRUE(tr$large) && e$kind == "call" && e$name %in% c("append_col", "append_row") && is.null(tr$functions[[e$name]])) return(e)
  # (a matrix of texts: the operation is carried out)
  if (e$kind %in% c("binary", "unary", "transpose") && any(vapply(list(e$left, e$right, e$operand), function(a) identical(a$kind, "computed") && length(a$dims) == 2, logical(1))))
    return(stan_symbolic_call(tr, e))
  # (C2980) a row times a vector is a number
  if (e$kind == "binary" && e$op == "*" && e$left$kind != "number" && e$right$kind != "number")
  {
    a = stan_shape_of(tr, e$left); b = stan_shape_of(tr, e$right)
    if (identical(a$inner, "row") && identical(b$inner, "vector"))
      return(stan_expand(tr, stan_call_node("dot_product", if (e$left$kind == "transpose") e$left$operand else e$left, e$right), depth + 1))
  }
  if (e$kind != "call") return(e)
  # a two-dimensional array as a matrix: the same elements
  if (e$name == "to_matrix" && length(e$arguments) == 1 && is.null(tr$functions[[e$name]]) && e$arguments[[1]]$kind == "name" &&
      length(stan_dims(tr$declarations[[e$arguments[[1]]$name]])) == 2) return(e$arguments[[1]])
  if (e$name %in% stan_slice_calls && is.null(tr$functions[[e$name]])) # (C2980)
  {
    slice = stan_slice(tr, e)
    if (!is.null(slice)) return(slice)
  }
  # (C2940) the Cholesky factor of what reads parameters: a node, by its name
  if (e$name == "cholesky_decompose" && length(e$arguments) == 1 && is.null(tr$functions[[e$name]]) && !is.null(tr$declarations))
  {
    value = tryCatch(stan_symbolic_compute(tr, e), error = function(err) NULL)
    if (is.null(value) || stan_symbolic(value)) return(stan_factor_node(tr, e$arguments[[1]]))
  }
  if (e$name %in% stan_matrix_calls && is.null(tr$functions[[e$name]]))
  {
    # (written by its elements if it is large, or of nodes, or has a short formula for them)
    shape = stan_shape_of(tr, e)
    if (!is.null(shape) && (!(e$name %in% stan_symbolic_functions) || e$name %in% c("gp_exp_quad_cov", "cov_exp_quad", "diag_matrix") || prod(shape$n) > 200)) return(e)
  }
  e$arguments = Filter(function(a) a$kind != "bar", e$arguments) # (f_lpdf(y | a))
  own = !is.null(tr$functions[[e$name]])
  if (!own) stan_refuse_ode(e$name)
  if (!own && stan_is_ode(e$name)) # (the solution's node, by its name)
  {
    if (length(tr$indices) > 0) return(stan_symbolic_call(tr, e)) # (in a loop: the elements)
    return(stan_name_node(stan_solve_ode(stan_symbolic_environment(tr), e)$ode))
  }
  if (grepl("_(lcdf|lccdf|cdf)$", e$name) && !own) # (of numbers: a constant)
  {
    value = stan_known(tr, e)
    if (is.null(value)) stop("convert_stan_model: the function ", e$name, " is translated only when its arguments are numbers known from the data.")
    return(list(kind = "number", value = value, text = stan_number_text(value)))
  }
  if (!own && ((e$name %in% c("square", "inv")) || !is.na(stan_functions[e$name]))) return(e)
  if (!own && e$name == "log_sum_exp" && length(e$arguments) == 1) # (C3160)
  {
    sum = stan_running_sum(tr, e$arguments[[1]])
    if (!is.null(sum)) return(sum)
  }
  f = if (!own && ((e$name == "log_sum_exp" && length(e$arguments) == 1) || e$name == "categorical_logit_lpmf")) NULL else stan_find_function(tr$functions, e$name, length(e$arguments))
  if (is.null(f))
  {
    if (!(e$name %in% c(stan_symbolic_functions, "log_sum_exp", "categorical_logit_lpmf"))) return(e) # (refused, if it must be, where it is used)
    f = NULL
  }
  why = NULL
  if (!is.null(f))
  {
    if (grepl("_lp$", e$name) || (f$type == "void"))
      stop("convert_stan_model: the function ", e$name, " changes the target, or returns nothing, which cannot be translated.")
    simple = tryCatch({
      vectors = f$type == "real" && !own && any(vapply(e$arguments, function(a) stan_length(tr, a) != "", logical(1)))
      out = stan_inline(list(f$body), stats::setNames(e$arguments, f$formals))$result
      if (is.null(out)) stan_not_simple("it does not return.")
      if (stan_size_of(out) > 3000) stan_not_simple("its expression is too long.")
      out = stan_expand(tr, out, depth + 1)
      # Stan's own densities of vectors are the sums of their elements'
      if (vectors && grepl("_(lpdf|lpmf)$", e$name) && !(e$name %in% stan_of_vectors))
        out = list(kind = "call", name = "sum", arguments = list(out))
      n = stan_length(tr, out)
      if (n == "matrix") stan_not_simple("a matrix.")
      stan_expr(tr, out, if (n == "") NULL else "i0") # (whether it can be written)
      out
    }, error = function(err) { why <<- conditionMessage(err); NULL })
    if (!is.null(simple)) return(simple)
    split = stan_split_lengths(tr, e, depth) # (C2980)
    if (!is.null(split)) return(split)
  }
  tryCatch(stan_symbolic_call(tr, e), error = function(err)
    stop("convert_stan_model: the function ", e$name, " cannot be translated here: ",
         sub("^convert_stan_model: (transformed data: )?", "", conditionMessage(err)), call. = FALSE))
}

# (C3160) log_sum_exp of a long vector: written out, each element needs the maximum
# of all of them. Instead a node of the logs of the partial sums, each from the
# one before it, computed once in an evaluation; its last element is the value.
# NULL where it does not apply (short, inside a loop, or no expression for its
# elements). tr$sums holds the nodes; stan_emit_sums writes those that are read.
stan_running_sum <- function(tr, x)
{
  if (length(tr$indices) > 0 || is.null(tr$declarations)) return(NULL)
  x = stan_expand(tr, x)
  shape = tryCatch(stan_shape_of(tr, x), error = function(err) NULL)
  if (is.null(shape) || length(shape$n) != 1 || shape$n < 20) return(NULL)
  n = shape$n
  if (is.null(tryCatch(stan_element(tr, x, "i0"), error = function(err) NULL))) return(NULL)
  found = Filter(function(s) identical(s$x, x), tr$sums)
  if (length(found) > 0) name = found[[1]]$name
  else
  {
    name = stan_fresh_name(tr, paste0("log_sum", length(tr$sums) + 1))
    tr$declarations[[name]] = list(kind = "declare", name = name, type = "vector", sizes = list(stan_number_node(n)), array_dims = list(), role = "node")
    tr$assigned = c(tr$assigned, name)
    tr$sums = c(tr$sums, list(list(name = name, x = x, n = n)))
  }
  list(kind = "index", target = stan_name_node(name), indices = list(stan_number_node(n)))
}

stan_emit_sums <- function(tr)
{
  tr$depth = 1
  tr$indices = character(0)
  # (the last first: one may read another, which was made before it)
  for (s in rev(tr$sums))
    if (stan_reads_name(tr, s$name))
    {
      i = stan_new_index(tr)
      text = function(at) stan_element(tr, s$x, at)
      before = paste0(s$name, "[", i, " - 1]")
      stan_line(tr, "// the log of a sum of exponentials, by its partial sums")
      this = text(i)
      if (s$x$kind != "name")
      {
        # (its elements are read several times)
        of = stan_fresh_name(tr, paste0(s$name, "_term"))
        stan_line(tr, paste0("for (", i, " in 1:", s$n, ") ", of, "[", i, "] <- ", this))
        this = paste0(of, "[", i, "]")
      }
      # (a term may be log(0))
      stan_line(tr, paste0("for (", i, " in 1:", s$n, ") ", s$name, "[", i, "] <- ifelse(", i, " == 1, ", sub(paste0("[", i, "]"), "[1]", this, fixed = TRUE),
                           ", ifelse(", this, " == -Inf, ", before, ", max(", before, ", ", this, ") + log1p(exp(-abs(", before, " - ", this, ")))))"))
    }
}

# (C3790) X*v, where the elements of v are computed, by functions: written inside
# every element of the product they would be computed again for each of its rows.
# Instead v is a node, and the product reads it whole. The name of the node for the
# vector x of n elements, or NULL where it does not apply (short, depending on the
# index of a loop around it, elements without a function, or without one expression
# for all of them).
# stan_emit_vectors writes the nodes that are read.
stan_vector_node <- function(tr, x, n)
{
  if (is.null(tr$declarations) || n < 5) return(NULL)
  text = tryCatch(vapply(seq_len(n), function(k) stan_expr(tr, list(kind = "index", target = x, indices = list(stan_number_node(k)))), character(1)), error = function(err) NULL)
  if (is.null(text) || !any(grepl("[A-Za-z0-9_]\\(", text))) return(NULL)
  if (any(unlist(regmatches(text, gregexpr("[A-Za-z_][A-Za-z0-9_]*", text))) %in% tr$indices)) return(NULL)
  found = Filter(function(s) identical(s$text, text), tr$vectors)
  if (length(found) > 0) return(found[[1]]$name)
  one = stan_same_but_numbers(text)
  if (is.null(one)) return(NULL)
  name = stan_fresh_name(tr, paste0("weights", length(tr$vectors) + 1))
  declare = function(name, role) list(kind = "declare", name = name, type = "vector", sizes = list(stan_number_node(n)), array_dims = list(), role = role)
  tr$declarations[[name]] = declare(name, "node")
  tr$assigned = c(tr$assigned, name)
  # (numbers that differ between the elements become data)
  data = character(0)
  for (k in seq_along(one$numbers))
  {
    data[k] = stan_fresh_name(tr, paste0(name, "_x", k))
    tr$declarations[[data[k]]] = declare(data[k], "data")
    tr$data[[data[k]]] = one$numbers[[k]]
    tr$computed = c(tr$computed, data[k])
  }
  tr$vectors = c(tr$vectors, list(list(name = name, text = text, n = n, parts = one$parts, filled = one$filled, data = data)))
  name
}

# the one expression that texts are, with numbers in it that are the text's
# position or change from text to text: its parts, what stands between them (the
# number, "position", or which of the changing numbers) and the changing numbers
stan_same_but_numbers <- function(text)
{
  number = "(?<![A-Za-z0-9_.])[0-9]+([.][0-9]*)?([eE][-+]?[0-9]+)?(?![A-Za-z0-9_.])"
  at = gregexpr(number, text, perl = TRUE)
  rest = vapply(regmatches(text, at, invert = TRUE), paste, character(1), collapse = "\1")
  if (length(unique(rest)) > 1 || at[[1]][1] < 0) return(NULL)
  numbers = do.call(rbind, regmatches(text, at))
  filled = numbers[1, ]
  changing = list()
  for (k in seq_len(ncol(numbers)))
  {
    if (length(unique(numbers[, k])) == 1) next
    if (all(numbers[, k] == as.character(seq_along(text)))) { filled[k] = "position"; next }
    value = as.numeric(numbers[, k])
    same = which(vapply(changing, identical, logical(1), value))
    if (length(same) == 0) { changing = c(changing, list(value)); same = length(changing) }
    filled[k] = paste0("number", same)
  }
  # (an index that changes some other way, z[g[k]] with g known: no whole number of the data does as one)
  if (any(vapply(changing, function(v) all(v == round(v)), logical(1)))) return(NULL)
  list(parts = regmatches(text[1], at[1], invert = TRUE)[[1]], filled = filled, numbers = changing)
}

stan_emit_vectors <- function(tr)
{
  tr$depth = 1
  tr$indices = character(0)
  for (k in rev(seq_along(tr$vectors)))
  {
    s = tr$vectors[[k]]
    if (isTRUE(s$written) || !stan_reads_name(tr, s$name)) next
    tr$vectors[[k]]$written = TRUE
    i = stan_new_index(tr)
    filled = s$filled
    filled[filled == "position"] = i
    for (d in seq_along(s$data)) filled[filled == paste0("number", d)] = paste0(s$data[d], "[", i, "]")
    stan_line(tr, "// a vector that a product reads, computed once")
    stan_line(tr, paste0("for (", i, " in 1:", s$n, ") ", s$name, "[", i, "] <- ", paste0(c(rbind(s$parts, c(filled, ""))), collapse = "")))
  }
}

# whether an expression has a product of matrices of more than 5,000
# multiplications, or a matrix of more than 5,000 elements joined from others
stan_large_product <- function(tr, e)
{
  if (!(e$kind %in% c("binary", "call", "unary", "transpose")) || length(tr$indices) > 0 || is.null(tr$declarations)) return(FALSE)
  if (e$kind == "call" && (!is.null(tr$functions[[e$name]]) || stan_is_ode(e$name))) return(FALSE)
  shape = function(x) tryCatch(stan_shape_of(tr, x), error = function(err) NULL)
  if (e$kind == "binary" && e$op == "*")
  {
    a = shape(e$left); b = shape(e$right)
    if (!is.null(a) && !is.null(b) && identical(a$inner, "matrix") && identical(b$inner, "matrix") && prod(a$n)*b$n[2] > 5000) return(TRUE)
  }
  any(vapply(if (e$kind == "call") e$arguments else Filter(Negate(is.null), list(e$left, e$right, e$operand)), function(x) stan_large_product(tr, x), logical(1)))
}

# calls that stan_shape_of and stan_element take element by element
stan_matrix_calls <- c("diag_pre_multiply", "diag_post_multiply", "quad_form_diag", "multiply_lower_tri_self_transpose", "tcrossprod", "diag_matrix", "rep_vector", "rep_row_vector",
                       "gp_exp_quad_cov", "cov_exp_quad")

# --- 2. symbolically --------------------------------------------------------------

# Stan's functions of whole vectors that a call of may be computed on its own
stan_symbolic_functions <- c("softmax", "log_softmax", "cumulative_sum", "append_row", "append_col", "rep_vector", "rep_row_vector", "head", "tail", "segment", "diag_matrix",
                             "to_vector", "reverse", "gp_exp_quad_cov", "cov_exp_quad", "quad_form_diag", "prod")

stan_number_text <- function(v)
{
  out = format(v, digits = 15, trim = TRUE)
  out = vapply(v, function(u) { t = format(u, digits = 15); if (is.na(u)) "NaN" else if (is.infinite(u)) (if (u > 0) "Inf" else "-Inf") else
    if (as.numeric(t) == u) t else sprintf("%.17g", u) }, character(1))
  as.vector(out)
}

stan_text <- function(v) if (is.character(v)) as.vector(v) else stan_number_text(as.numeric(v))
stan_text_number <- function(v)
{
  out = rep(NA_real_, length(v))
  at = grepl("^-?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$|^-?Inf$", v)
  out[at] = as.numeric(v[at])
  out
}
stan_symbolic <- function(x) is.character(x$v)

# (brackets unless it is a name, a number, an element or one call)
stan_bracket <- function(v)
{
  atom = grepl("^[A-Za-z0-9_.]+(\\[[^][]*\\])?$", v) | grepl("^[A-Za-z_][A-Za-z0-9_]*\\([^()]*\\)$", v)
  ifelse(atom, v, paste0("(", v, ")"))
}

# an operation on the elements of two values, folding numbers
stan_text_operate <- function(op, a, b)
{
  n = max(length(a), length(b))
  a = rep_len(stan_text(a), n); b = rep_len(stan_text(b), n)
  x = stan_text_number(a); y = stan_text_number(b)
  out = paste(stan_bracket(a), op, stan_bracket(b))
  if (op == "+") out = ifelse(!is.na(x) & x == 0, b, ifelse(!is.na(y) & y == 0, a, out))
  if (op == "-") out = ifelse(!is.na(y) & y == 0, a, ifelse(!is.na(x) & x == 0, paste0("-", stan_bracket(b)), out))
  if (op == "*") out = ifelse((!is.na(x) & x == 0) | (!is.na(y) & y == 0), "0", ifelse(!is.na(x) & x == 1, b, ifelse(!is.na(y) & y == 1, a, out)))
  if (op == "/") out = ifelse(!is.na(x) & x == 0, "0", ifelse(!is.na(y) & y == 1, a, out))
  known = !is.na(x) & !is.na(y)
  if (any(known)) out[known] = stan_number_text(do.call(op, list(x[known], y[known])))
  out[a == "NaN" | b == "NaN"] = "NaN"
  if (any(nchar(out) > 20000)) stan_compute_stop("an expression is too long to be written out.")
  out
}
stan_text_sum <- function(v) Reduce(function(a, b) stan_text_operate("+", a, b), as.list(v), "0")
stan_text_choose <- function(condition, a, b) ifelse(a == b, a, paste0("ifelse(", condition, ", ", a, ", ", b, ")"))

stan_text_condition <- function(op, a, b) paste(stan_bracket(stan_text(a)), op, stan_bracket(stan_text(b)))

# functions of values with symbolic elements (the rest: convert_stan_data.R's
# stan_call, which moves elements without reading them)
stan_symbolic_function <- function(env, name, a)
{
  v = function(k) stan_text(a[[k]]$v)
  one = length(a) == 1
  same = function(text) stan_make(text, a[[1]]$inner, a[[1]]$arrays, dims = stan_shape(a[[1]]))
  if (one && !is.na(stan_functions[name]) && !(name %in% c("fmin", "fmax", "pow")))
    return(same(paste0(stan_functions[[name]], "(", v(1), ")")))
  number = function(text) stan_make(text, dims = integer(0))
  square = function(text) ifelse(is.na(stan_text_number(text)), paste0(stan_bracket(text), "^2"), stan_text_operate("*", text, text))
  switch(name,
    square = if (one) same(square(v(1))),
    inv = if (one) same(stan_text_operate("/", "1", v(1))),
    pow = if (length(a) == 2) stan_operate(".^", a[[1]], a[[2]]),
    fmin = , fmax = , min = , max = {
      all = unlist(lapply(seq_along(a), v))
      number(Reduce(function(x, y) paste0(sub("^f", "", name), "(", x, ", ", y, ")"), all))
    },
    sum = if (one) number(stan_text_sum(v(1))),
    prod = if (one) number(Reduce(function(x, y) stan_text_operate("*", x, y), as.list(v(1)), "1")),
    mean = if (one) number(stan_text_operate("/", stan_text_sum(v(1)), length(a[[1]]$v))),
    dot_product = if (length(a) == 2 && length(v(1)) == length(v(2))) number(stan_text_sum(stan_text_operate("*", v(1), v(2)))),
    dot_self = if (one) number(stan_text_sum(square(v(1)))),
    cumulative_sum = if (one) same(Reduce(function(x, y) stan_text_operate("+", x, y), v(1), accumulate = TRUE)),
    softmax = , log_softmax = if (one) same(stan_softmax_text(v(1), name == "log_softmax")),
    log_sum_exp = if (one) {
      # (each element is written with the maximum of all of them)
      if (length(a[[1]]$v) > 50) stan_compute_stop("log_sum_exp of ", length(a[[1]]$v), " elements is too long to write out (50 at most).")
      largest = Reduce(function(x, y) paste0("max(", x, ", ", y, ")"), v(1))
      products = if (length(v(1)) > 1 && !is.null(env$translation)) stan_log_products(env$translation, v(1))
      long = if (length(v(1)) == 1) v(1) else paste0(largest, " + log(", paste(paste0("exp(", stan_text_operate("-", v(1), largest), ")"), collapse = " + "), ")")
      number(if (is.null(products)) long else paste0("ifelse(", products, " > 1e-290, log(", products, "), ", long, ")")) },
    quad_form_diag = if (length(a) == 2) {
      s = v(2); n = length(s)
      stan_make(stan_text_operate("*", stan_text_operate("*", rep(s, n), rep(s, each = n)), v(1)), "matrix", dims = c(n, n)) },
    NULL)
}

# (C3820) the elements of softmax(x), or their logs: exp(x[k]) / sum(exp(x)) while the
# sum is far from overflow and from 0 (330: the ratio, and the sum's square, which the
# gradient divides by, are then in range too). Beyond that the largest element is taken
# out, as Stan does. (exp(-log(sum)) and not 1 / sum, whose gradient squares it.) The long forms are not the only ones because they
# compute each x several times.
stan_softmax_text <- function(x, log)
{
  e = paste0("exp(", x, ")")
  total = paste(e, collapse = " + ")
  largest = Reduce(function(a, b) paste0("max(", a, ", ", b, ")"), x)
  from = function(at) paste(paste0("exp(", stan_bracket(x), " - ", stan_bracket(at), ")"), collapse = " + ")
  vapply(seq_along(x), function(k)
  {
    at = stan_bracket(x[k])
    far = if (log) paste0(at, " - ", largest, " - log(", from(largest), ")") else paste0("ifelse(", largest, " - ", at, " < 700, exp(-log(", from(x[k]), ")), 0)")
    if (nchar(far) > 20000) return(paste0(if (log) "log", "(", e[k], " / (", total, "))")) # (too long to write out)
    near = paste0("abs(log(", total, ")) < 330", if (log) paste0(" && ", at, " > -330"))
    paste0("ifelse(", near, ", ", if (log) "log(", e[k], " / (", total, ")", if (log) ")", ", ", far, ")")
  }, character(1))
}

# log_sum_exp of terms that are each a sum of logs, log(a) + log(b): the sum of
# their products, a*b + ..., as text, or NULL. Its log is the value, without the
# maximum of the terms, which is written again for each of them. Where the
# products underflow the long form is still needed (the caller's choice between
# them). Only for factors that are probabilities, by the declaration of a parameter
# or by the data: products of others could overflow, and that of two negative ones
# would be a number, where Stan's logs are not. (The bounds of a transformed
# parameter are only a check in Stan, so they say nothing here.)
stan_log_products <- function(tr, texts)
{
  probability = function(e)
  {
    if (is.numeric(e)) return(e >= 0 && e <= 1)
    name = if (is.name(e)) e else if (is.call(e) && identical(e[[1]], as.name("["))) e[[2]]
    if (!is.name(name)) return(FALSE)
    name = as.character(name)
    d = tr$declarations[[name]]
    if (is.null(d) || !is.null(tr$locals[[name]])) return(FALSE)
    if (d$role == "data") { x = tr$data[[name]]; return(is.numeric(x) && !anyNA(x) && all(x >= 0 & x <= 1)) }
    if (!identical(d$role, "parameter")) return(FALSE)
    if (identical(d$type, "simplex")) return(TRUE)
    bound = function(b) { x = if (!is.null(b)) tryCatch(stan_value(tr, b), error = function(err) NULL); if (length(x) == 1 && !is.na(x)) x else NaN }
    isTRUE(bound(d$lower) >= 0 && bound(d$upper) <= 1)
  }
  factors = function(e)
  {
    if (is.call(e) && identical(e[[1]], as.name("(")) && length(e) == 2) return(factors(e[[2]]))
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3)
    {
      a = factors(e[[2]]); b = factors(e[[3]])
      return(if (is.null(a) || is.null(b)) NULL else c(a, b))
    }
    if (!is.call(e) || !identical(e[[1]], as.name("log")) || length(e) != 2 || !probability(e[[2]])) return(NULL)
    paste(deparse(e[[2]], width.cutoff = 500), collapse = " ")
  }
  products = character(0)
  for (text in texts)
  {
    f = tryCatch(factors(parse(text = text, keep.source = FALSE)[[1]]), error = function(err) NULL)
    if (is.null(f)) return(NULL)
    products = c(products, paste(f, collapse = "*"))
  }
  paste(products, collapse = " + ")
}

# the covariance matrix s^2 exp(-|x_i - x_j|^2/(2 l^2)) of numbers or vectors x (data)
stan_squared_exponential <- function(a)
{
  x = a[[1]]
  if (stan_symbolic(x)) stan_compute_stop("the points of a covariance function must be data.")
  points = if (length(stan_shape(x)) == 2) x$v else matrix(x$v, ncol = 1)
  n = nrow(points)
  d = as.numeric(as.matrix(stats::dist(points))^2)
  if (!stan_symbolic(a[[2]]) && !stan_symbolic(a[[3]])) return(stan_make(array(a[[2]]$v^2*exp(-d/(2*a[[3]]$v^2)), c(n, n)), "matrix"))
  s = paste0(stan_bracket(stan_text(a[[2]]$v)), "^2"); l = paste0(stan_bracket(stan_text(a[[3]]$v)), "^2")
  stan_make(ifelse(d == 0, s, paste0(s, " * exp(", stan_number_text(-d/2), " / ", l, ")")), "matrix", dims = c(n, n))
}

# a call run with the program's variables: numbers for the data, names for the rest
stan_symbolic_compute <- function(tr, e)
{
  stan_plain(stan_compute(stan_symbolic_environment(tr), e))
}

stan_symbolic_call <- function(tr, e)
{
  x = stan_symbolic_compute(tr, e)
  text = stan_text(x$v)
  if (any(text == "NaN")) stan_compute_stop("a value is used before it is assigned.")
  if (length(text) > 200) stan_compute_stop("its result has ", length(text), " elements, more than the 200 that are written out.")
  list(kind = "computed", text = text, dims = stan_shape(x), inner = x$inner, arrays = x$arrays)
}

# a variable of the model as a value, for a symbolic run. With whole = FALSE, one
# with more elements than are written out is only a shape (its texts are NA), for
# stan_symbolic_index, which writes the elements that are read.
stan_most_elements <- 5000
stan_symbolic_variable <- function(tr, name, whole = TRUE)
{
  d = tr$declarations[[name]]
  if (is.null(d)) stan_compute_stop("the variable ", name, " is not known here.")
  data = tr$data[[name]]
  size = function(e) { v = stan_value(tr, e); if (is.null(v)) stan_compute_stop("the size of ", name, " must be known from the data."); v }
  sizes = vapply(d$sizes, size, numeric(1))
  if (d$type %in% c("cov_matrix", "corr_matrix")) sizes = c(sizes, sizes)
  inner = switch(d$type, int = , real = "scalar", row_vector = "row", matrix = , cov_matrix = , corr_matrix = "matrix", "vector")
  outer = vapply(d$array_dims, size, numeric(1))
  shape = list(dims = c(outer, sizes), inner = inner, arrays = length(outer), int = d$type == "int")
  if (d$role == "data") return(stan_as_declared(shape, data, name))
  dims = shape$dims
  if (length(dims) > 2) stan_compute_stop(name, " has more than two dimensions.")
  if (prod(dims) > stan_most_elements)
  {
    if (whole) stan_compute_stop(name, " has too many elements to be written out.")
    return(c(stan_make(rep(NA_character_, prod(dims)), inner, shape$arrays, shape$int, dims = dims), list(shape_only = TRUE)))
  }
  text = if (length(dims) == 0) name else if (length(dims) == 1) paste0(name, "[", seq_len(dims), "]") else
    paste0(name, "[", rep(seq_len(dims[1]), dims[2]), ", ", rep(seq_len(dims[2]), each = dims[1]), "]")
  stan_make(text, inner, shape$arrays, shape$int, dims = dims)
}

# x[i, ...] with i known only when the model runs (a loop's index): the texts x[i, k]
stan_symbolic_index <- function(env, x, indices, e)
{
  if (e$target$kind != "name" || is.null(env$translation) || !is.null(env$values[[e$target$name]]))
    stan_compute_stop("an element whose position is known only when the model runs is read from a value that is not a variable of the model.")
  name = e$target$name
  dims = stan_shape(x)
  if (length(dims) > 2 || length(indices) > length(dims)) stan_compute_stop(name, " has other than one or two indices.")
  at = lapply(seq_along(dims), function(k)
  {
    if (k > length(indices) || indices[[k]]$kind == "all") return(list(text = as.character(seq_len(dims[k])), kept = TRUE))
    if (indices[[k]]$kind == "range")
    {
      from = if (is.null(indices[[k]]$from)) 1 else stan_compute_number(env, indices[[k]]$from)
      to = if (is.null(indices[[k]]$to)) dims[k] else stan_compute_number(env, indices[[k]]$to)
      return(list(text = as.character(if (from <= to) seq(from, to) else integer(0)), kept = TRUE))
    }
    i = stan_compute(env, indices[[k]])
    list(text = stan_text(i$v), kept = !stan_is_number_value(i))
  })
  for (k in seq_along(dims))
  {
    number = stan_text_number(at[[k]]$text)
    if (any(at[[k]]$text == "NaN")) stan_compute_stop("a value is used before it is assigned.")
    if (any(!is.na(number) & (number < 1 | number > dims[k]))) stan_compute_stop("an index of ", name, " is outside 1 to ", dims[k], ".")
  }
  if (prod(vapply(at, function(i) length(i$text), numeric(1))) > stan_most_elements) stan_compute_stop("too many elements of ", name, " are read to be written out.")
  kept = vapply(at, function(i) i$kept, logical(1))
  text = if (length(dims) == 1) at[[1]]$text else paste0(rep(at[[1]]$text, length(at[[2]]$text)), ", ", rep(at[[2]]$text, each = length(at[[1]]$text)))
  arrays = sum(kept[seq_len(x$arrays)])
  inside = kept[seq_along(kept) > x$arrays]
  inner = switch(x$inner, scalar = "scalar", vector = , row = if (inside) x$inner else "scalar",
                 matrix = if (all(inside)) "matrix" else if (inside[1]) "vector" else if (inside[2]) "row" else "scalar")
  stan_make(paste0(name, "[", text, "]"), inner, arrays, x$int, dims = vapply(at[kept], function(i) length(i$text), numeric(1)))
}

# an element of a computed value at an index known only when the model runs: a
# choice between its expressions, halving at each step
# (or the one expression they all are with the position's number in it, as
# a[1, 2], a[2, 2], a[3, 2])
stan_choose_element <- function(text, index, from = 1)
{
  if (length(text) == 1) return(text)
  if (length(unique(text)) == 1) return(text[1])
  same = stan_same_but_position(text, index, from)
  if (!is.null(same)) return(same)
  half = length(text) %/% 2
  paste0("ifelse(", index, " <= ", from + half - 1, ", ", stan_choose_element(text[seq_len(half)], index, from), ", ",
         stan_choose_element(text[-seq_len(half)], index, from + half), ")")
}

stan_same_but_position <- function(text, index, from)
{
  if (length(text) < 3) return(NULL)
  whole = "(?<![A-Za-z0-9_.])[0-9]+(?![A-Za-z0-9_.])" # (whole numbers that are not part of a name or of another number)
  at = gregexpr(whole, text, perl = TRUE)
  rest = vapply(regmatches(text, at, invert = TRUE), paste, character(1), collapse = "\1")
  if (length(unique(rest)) > 1) return(NULL)
  numbers = do.call(rbind, regmatches(text, at))
  varies = apply(numbers, 2, function(v) length(unique(v)) > 1)
  if (!all(numbers[, varies] == as.character(from + seq_along(text) - 1))) return(NULL)
  parts = regmatches(text[1], at[1], invert = TRUE)[[1]]
  paste0(c(rbind(parts, c(ifelse(varies, index, numbers[1, ]), ""))), collapse = "")
}

# a computed value as ilike text: whole, or its element
stan_computed_text <- function(e, element = NULL)
{
  if (length(e$dims) == 0) return(e$text)
  if (!is.null(element))
  {
    if (length(e$dims) != 1) stop("convert_stan_model: a matrix computed by a function is used where a vector is needed.")
    number = stan_text_number(element)
    return(if (is.na(number)) stan_choose_element(e$text, element) else e$text[number])
  }
  if (length(e$dims) == 1) return(paste0("[", paste(e$text, collapse = ", "), "]"))
  m = array(e$text, e$dims)
  paste0("[", paste(apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]")), collapse = ", "), "]")
}
