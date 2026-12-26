# The transformed data block of a Stan program, computed when it is converted
# (dev/done.md C2640): convert_stan_model() writes its results as data. An
# interpreter of the parsed statements (R/convert_stan.R). In that block
# everything has a value; the functions of a program are also run with
# parameters (R/convert_stan_functions.R), and then v holds texts, each a number
# or an ilike expression.
#
# A value is a list: v, an array of the variable's dimensions (those of the
# Stan array first, then those of the vector or matrix; none for a number);
# inner, what each element of the array is ("scalar", "vector", "row" or
# "matrix"); arrays, the number of dimensions of the array; int, whether it is
# made of integers (for Stan's integer division).

stan_make <- function(v, inner = "scalar", arrays = 0, int = FALSE, dims = NULL)
{
  if (is.null(dims))
    dims = if (inner == "scalar" && arrays == 0) integer(0) else if (is.null(dim(v))) length(v) else dim(v)
  if (is.character(v))
  {
    numbers = stan_text_number(as.vector(v))
    v = if (anyNA(numbers)) as.vector(v) else numbers
  }
  else v = as.numeric(v)
  if (length(dims) > 0) v = array(v, dims)
  list(v = v, inner = inner, arrays = arrays, int = int)
}

# the value of a comparison that depends on parameters: the text of a condition
stan_make_condition <- function(text) c(stan_make(text, dims = integer(0), int = TRUE), list(condition = TRUE))
# a value as numbers or texts (a condition as 1 or 0)
stan_plain <- function(x) if (isTRUE(x$condition)) stan_make(paste0("ifelse(", x$v, ", 1, 0)"), dims = integer(0), int = TRUE) else x
# its elements as texts, in its shape
stan_as_text <- function(x) { t = stan_text(x$v); x$v = if (length(stan_shape(x)) > 0) array(t, stan_shape(x)) else t; x }

stan_scalar <- function(x, int = FALSE) stan_make(x, int = int)
stan_shape <- function(x) if (is.null(dim(x$v))) integer(0) else dim(x$v)
stan_is_number_value <- function(x) (x$inner == "scalar") && (x$arrays == 0)

stan_compute_stop <- function(...) stop("convert_stan_model: transformed data: ", ..., call. = FALSE)

# the declared dimensions of a variable, and what its elements are
stan_declared <- function(env, d)
{
  sizes = vapply(d$sizes, function(e) stan_compute_number(env, e), numeric(1))
  if (d$type %in% c("cov_matrix", "corr_matrix")) sizes = c(sizes, sizes)
  inner = switch(d$type, int = , real = "scalar", vector = , simplex = "vector", row_vector = "row",
                 matrix = , cov_matrix = , corr_matrix = "matrix")
  outer = vapply(d$array_dims, function(e) stan_compute_number(env, e), numeric(1))
  list(dims = c(outer, sizes), inner = inner, arrays = length(outer), int = d$type == "int")
}

# a value given to a declared variable, in its shape
stan_as_declared <- function(shape, x, name)
{
  if (length(x) != prod(shape$dims))
    stan_compute_stop(name, " has ", length(x), " values where its declaration has ", prod(shape$dims), ".")
  stan_make(x, shape$inner, shape$arrays, shape$int, dims = shape$dims)
}

# the variables of the block, as R vectors and matrices
stan_transformed_data <- function(declarations, statements, data, functions = list())
{
  env = new.env()
  env$functions = functions
  env$values = list()
  env$declared = character(0)
  env$depth = 0
  for (name in names(declarations))
  {
    if (!is.numeric(data[[name]]) && !is.logical(data[[name]])) next # (an error only if the block reads it)
    env$values[[name]] = stan_as_declared(stan_declared(env, declarations[[name]]), data[[name]], name)
  }
  stan_run_all(env, statements)
  out = env$values[env$declared]
  lapply(out, function(x) if (length(stan_shape(x)) < 2) as.numeric(x$v) else x$v)
}

# statements in turn, until one returns (env$result)
stan_run_all <- function(env, statements)
{
  while ((length(statements) > 0) && is.null(env$result))
  {
    st = statements[[1]]
    statements = statements[-1]
    if (st$kind == "block" && isTRUE(env$inside)) statements = c(st$body, statements)
    else if (st$kind == "if")
    {
      condition = stan_compute(env, st$condition)
      branches = list(list(st$yes), if (!is.null(st$no)) list(st$no))
      if (stan_symbolic(condition)) return(stan_run_choice(env, condition$v, branches, statements))
      chosen = if (stan_is_true(condition)) branches[[1]] else branches[[2]]
      if (isTRUE(env$inside)) statements = c(chosen, statements) else stan_run_all(env, list(list(kind = "block", body = chosen)))
    }
    else stan_run(env, st)
  }
  invisible()
}

stan_is_true <- function(x)
{
  if (!stan_is_number_value(x)) stan_compute_stop("a condition is a number, not a vector, a matrix or an array.")
  if (is.na(x$v)) stan_compute_stop("a value is used before it is assigned, or is not a number.")
  x$v != 0
}

# an if whose condition depends on parameters: both branches go on with the
# statements after it, and what they return, or the variables they leave, become
# choices between the two
stan_run_choice <- function(env, condition, branches, rest)
{
  ends = lapply(branches, function(branch)
  {
    e = as.environment(as.list(env, all.names = TRUE))
    stan_run_all(e, c(branch, rest))
    e
  })
  a = ends[[1]]; b = ends[[2]]
  merge = function(x, y, name)
  {
    if (identical(x, y)) return(x)
    if (is.null(x) || is.null(y)) return(NULL) # (a variable declared in one branch)
    if (!identical(stan_shape(x), stan_shape(y))) stan_compute_stop("the branches of an if give ", name, " different sizes.")
    x = stan_plain(x); y = stan_plain(y)
    stan_make(stan_text_choose(condition, stan_text(x$v), stan_text(y$v)), x$inner, x$arrays, x$int && y$int, dims = stan_shape(x))
  }
  if (is.null(a$result) != is.null(b$result))
    stan_compute_stop("one branch of an if that depends on parameters returns, and the other does not.")
  if (!is.null(a$result)) env$result = merge(a$result, b$result, "the result")
  names_of = union(names(a$values), names(b$values))
  values = stats::setNames(lapply(names_of, function(n) merge(a$values[[n]], b$values[[n]], n)), names_of)
  env$values = values[!vapply(values, is.null, logical(1))]
  invisible()
}

stan_run <- function(env, st)
{
  switch(st$kind,
    skip = invisible(),
    block = {
      env$depth = env$depth + 1
      stan_run_all(env, st$body)
      env$depth = env$depth - 1
    },
    "return" = {
      if (is.null(st$value)) stan_compute_stop("a function returns nothing.")
      env$result = stan_plain(stan_compute(env, st$value))
    },
    "while" = {
      passes = 0
      while (is.null(env$result) && stan_compute_number(env, st$condition) != 0)
      {
        passes = passes + 1
        if (passes > 1e6) stan_compute_stop("a while loop does not end.")
        stan_run_all(env, list(st$body))
      }
    },
    declare = {
      shape = stan_declared(env, st)
      env$values[[st$name]] = stan_make(rep(NaN, prod(shape$dims)), shape$inner, shape$arrays, shape$int, dims = shape$dims)
      if (env$depth == 0) env$declared = c(env$declared, st$name)
      if (!is.null(st$value)) stan_run(env, list(kind = "assign", target = list(kind = "name", name = st$name), value = st$value))
    },
    assign = {
      value = stan_plain(stan_compute(env, if (is.null(st$op)) st$value else list(kind = "binary", op = st$op, left = st$target, right = st$value)))
      name = stan_base_name(st$target)
      old = env$values[[name]]
      if (is.null(old)) stan_compute_stop(name, " is assigned but not declared.")
      if (st$target$kind == "name")
        env$values[[name]] = stan_as_declared(list(dims = stan_shape(old), inner = old$inner, arrays = old$arrays, int = old$int), value$v, name)
      else
      {
        if (st$target$target$kind != "name") # x[i][j] is x[i, j]
        {
          st$target = list(kind = "index", target = st$target$target$target, indices = c(st$target$target$indices, st$target$indices))
          return(stan_run(env, st))
        }
        at = stan_positions(env, old, st$target$indices, name)
        n = prod(lengths(at))
        if (length(value$v) != n) stan_compute_stop("an assignment to ", name, " of ", length(value$v), " values where it has ", n, ".")
        if (stan_symbolic(old) || stan_symbolic(value)) { old = stan_as_text(old); value = stan_as_text(value) }
        old$v = do.call(`[<-`, c(list(old$v), at, list(value = as.vector(value$v))))
        env$values[[name]] = stan_make(old$v, old$inner, old$arrays, old$int, dims = stan_shape(old))
      }
    },
    "for" = {
      from = stan_compute_number(env, st$from); to = stan_compute_number(env, st$to)
      saved = env$values[[st$variable]]
      if (from <= to) for (i in seq(from, to))
      {
        env$values[[st$variable]] = stan_scalar(i, TRUE)
        env$depth = env$depth + 1
        stan_run_all(env, list(st$body))
        env$depth = env$depth - 1
        if (!is.null(env$result)) break
      }
      env$values[[st$variable]] = saved
    },
    stan_compute_stop("a statement of kind ", st$kind, " cannot be computed."))
  invisible()
}

stan_compute_number <- function(env, e)
{
  x = stan_compute(env, e)
  if (!stan_is_number_value(x)) stan_compute_stop("a number is needed, not a vector, a matrix or an array.")
  if (stan_symbolic(x)) stan_compute_stop("a size, an index or a loop's end depends on a parameter or on the index of a loop of the model.")
  if (is.na(x$v)) stan_compute_stop("a value is used before it is assigned, or is not a number.")
  x$v
}

# the positions named by the indices of a value, one vector for each dimension
stan_positions <- function(env, x, indices, name)
{
  dims = stan_shape(x)
  if (length(indices) > length(dims)) stan_compute_stop(name, " has ", length(dims), " dimension(s) but ", length(indices), " indices.")
  lapply(seq_along(dims), function(k)
  {
    i = if (k <= length(indices)) indices[[k]] else list(kind = "all")
    at = if (i$kind == "all") seq_len(dims[k])
         else if (i$kind == "range") { a = if (is.null(i$from)) 1 else stan_compute_number(env, i$from); b = if (is.null(i$to)) dims[k] else stan_compute_number(env, i$to); if (a <= b) seq(a, b) else integer(0) }
         else as.numeric(stan_compute(env, i)$v)
    if (any(is.na(at)) || any(at < 1) || any(at > dims[k])) stan_compute_stop("an index of ", name, " is outside 1 to ", dims[k], ".")
    at
  })
}

stan_index <- function(env, x, indices, name, e)
{
  late = vapply(indices, function(i) !(i$kind %in% c("all", "range")) && stan_symbolic(stan_compute(env, i)), logical(1))
  if (any(late))
  {
    if (e$target$kind == "name" && !is.null(env$translation) && is.null(env$values[[e$target$name]])) return(stan_symbolic_index(env, x, indices, e))
    # an element of a value: a choice between its elements
    refused = function() stan_compute_stop("an index of ", name, " depends on a parameter or on the index of a loop of the model.")
    if (sum(late) != 1) refused()
    i = stan_plain(stan_compute(env, indices[[which(late)]]))
    if (!stan_is_number_value(i)) refused()
    if (length(indices) > 1)
    {
      # (z[n, 2]: the others first, the whole of this dimension kept)
      all = indices
      all[[which(late)]] = list(kind = "all")
      number = vapply(indices, function(k) !(k$kind %in% c("all", "range")) && stan_is_number_value(stan_compute(env, k)), logical(1))
      if (!all(number) || length(indices) != length(stan_shape(x))) refused() # (one element)
      x = stan_index(env, x, all, name, e)
    }
    if (length(stan_shape(x)) > 2) refused()
    text = matrix(stan_text(x$v), stan_shape(x)[1])
    if (nrow(text) > 200) stan_compute_stop("an index of ", name, " depends on the index of a loop, and it has more than 200 elements.")
    chosen = apply(text, 2, stan_choose_element, index = i$v)
    if (length(stan_shape(x)) == 1) return(stan_make(chosen, dims = integer(0), int = x$int))
    return(stan_make(chosen, if (x$arrays == 0) "row" else if (x$arrays == 1) x$inner else "scalar", max(0, x$arrays - 1), x$int, dims = ncol(text)))
  }
  at = stan_positions(env, x, indices, name)
  # an index that is one number drops its dimension; a range, or an array, keeps it
  dropped = vapply(seq_along(at), function(k) (k <= length(indices)) && !(indices[[k]]$kind %in% c("all", "range")) &&
                     stan_is_number_value(stan_compute(env, indices[[k]])), logical(1))
  v = do.call(`[`, c(list(x$v), at, list(drop = FALSE)))
  kept = !dropped
  arrays = sum(kept[seq_len(x$arrays)])
  inside = kept[seq_along(kept) > x$arrays]
  inner = switch(x$inner, scalar = "scalar",
                 vector = , row = if (inside) x$inner else "scalar",
                 matrix = if (all(inside)) "matrix" else if (inside[1]) "vector" else if (inside[2]) "row" else "scalar")
  stan_make(v, inner, arrays, x$int, dims = lengths(at)[kept])
}

stan_compute <- function(env, e)
{
  switch(e$kind,
    number = stan_scalar(e$value, !grepl("[.eE]", e$text)),
    name = {
      x = env$values[[e$name]]
      if (is.null(x) && !is.null(env$translation)) x = stan_symbolic_variable(env$translation, e$name)
      if (is.null(x)) stan_compute_stop("the variable ", e$name, " is not known here.")
      x
    },
    index = if (e$target$kind == "name" && is.null(env$values[[e$target$name]]) && !is.null(env$translation) &&
                isTRUE((x <- stan_symbolic_variable(env$translation, e$target$name, whole = FALSE))$shape_only)) stan_symbolic_index(env, x, e$indices, e)
      else stan_index(env, stan_compute(env, e$target), e$indices, if (is.null(stan_base_name(e))) "an expression" else stan_base_name(e), e),
    transpose = {
      x = stan_compute(env, e$operand)
      if (x$arrays > 0) stan_compute_stop("an array cannot be transposed.")
      switch(x$inner, vector = stan_make(x$v, "row"), row = stan_make(x$v, "vector"), matrix = stan_make(t(x$v), "matrix"),
             stan_compute_stop("a number cannot be transposed."))
    },
    unary = {
      x = stan_compute(env, e$operand)
      if (e$op == "!") return(if (stan_symbolic(x)) stan_make_condition(paste0("!(", x$v, ")")) else stan_scalar(as.numeric(x$v == 0), TRUE))
      x = stan_plain(x)
      if (stan_symbolic(x)) return(stan_make(stan_text_operate("-", "0", x$v), x$inner, x$arrays, x$int, dims = stan_shape(x)))
      x$v = -x$v
      x
    },
    choice = {
      condition = stan_compute(env, e$condition)
      if (!stan_symbolic(condition)) return(stan_compute(env, if (stan_is_true(condition)) e$yes else e$no))
      a = stan_plain(stan_compute(env, e$yes)); b = stan_plain(stan_compute(env, e$no))
      if (!identical(stan_shape(a), stan_shape(b))) stan_compute_stop("the two values of a ? b : c have different sizes.")
      stan_make(stan_text_choose(condition$v, stan_text(a$v), stan_text(b$v)), a$inner, a$arrays, a$int && b$int, dims = stan_shape(a))
    },
    computed = stan_make(e$text, e$inner, e$arrays, dims = e$dims),
    vector = stan_literal(lapply(e$elements, function(a) stan_plain(stan_compute(env, a))), isTRUE(e$array)),
    binary = stan_operate(e$op, stan_compute(env, e$left), if (e$op %in% c("&&", "||")) NULL else stan_compute(env, e$right), env, e),
    call = if (stan_is_ode(e$name) && is.null(env$functions[[e$name]])) stan_solve_ode(env, e) else
      stan_call_any(env, e$name, lapply(Filter(function(a) a$kind != "bar", e$arguments), function(a) stan_plain(stan_compute(env, a)))),
    stan_compute_stop("an expression of kind ", e$kind, " cannot be computed."))
}

# [a, b] is a row vector, [r1, r2] of row vectors the matrix with these rows, and {a, b} an array
stan_literal <- function(items, array)
{
  int = all(vapply(items, function(x) x$int, logical(1)))
  shapes = lapply(items, stan_shape)
  if (length(items) == 0 || length(unique(shapes)) != 1) stan_compute_stop("the elements of [...] or {...} have different sizes.")
  if (any(vapply(items, stan_symbolic, logical(1)))) items = lapply(items, stan_as_text)
  if (all(vapply(items, stan_is_number_value, logical(1))))
    return(stan_make(unlist(lapply(items, function(x) x$v)), if (array) "scalar" else "row", as.numeric(array), int, dims = length(items)))
  if (array)
  {
    d = shapes[[1]]
    v = aperm(array(unlist(lapply(items, function(x) as.vector(x$v))), c(d, length(items))), c(length(d) + 1, seq_along(d)))
    return(stan_make(v, items[[1]]$inner, items[[1]]$arrays + 1, int))
  }
  if (!all(vapply(items, function(x) (x$inner == "row") && (x$arrays == 0), logical(1)))) stan_compute_stop("[...] takes numbers or row vectors.")
  stan_make(do.call(rbind, lapply(items, function(x) as.vector(x$v))), "matrix")
}

stan_operate <- function(op, a, b, env = NULL, e = NULL)
{
  if (op %in% c("&&", "||")) # (the right side only when it matters)
  {
    if (stan_symbolic(a) || (stan_is_true(a) != (op == "||")))
    {
      right = stan_compute(env, e$right)
      if (stan_symbolic(a) || stan_symbolic(right))
      {
        if (!stan_symbolic(a)) return(right)
        if (!stan_symbolic(right)) return(if (stan_is_true(right) == (op == "||")) stan_scalar(as.numeric(op == "||"), TRUE) else a)
        return(stan_make_condition(paste0("(", a$v, ") ", op, " (", right$v, ")")))
      }
    }
    left = stan_is_true(a)
    if (left == (op == "||")) return(stan_scalar(as.numeric(left), TRUE))
    return(stan_scalar(as.numeric(stan_compute_number(env, e$right) != 0), TRUE))
  }
  a = stan_plain(a); b = stan_plain(b)
  if (a$arrays > 0 || b$arrays > 0) stan_compute_stop("the operator ", op, " does not take arrays.")
  numbers = c(stan_is_number_value(a), stan_is_number_value(b))
  int = a$int && b$int
  symbolic = stan_symbolic(a) || stan_symbolic(b)
  if (symbolic && (op == "%" || (op == "/" && int))) stan_compute_stop("integer division of what depends on a parameter or on the index of a loop.")
  if (op %in% stan_conditions)
  {
    if (!all(numbers)) stan_compute_stop("the operator ", op, " compares numbers.")
    if (symbolic) return(stan_make_condition(stan_text_condition(op, a$v, b$v)))
    return(stan_scalar(as.numeric(do.call(op, list(a$v, b$v))), TRUE))
  }
  if (all(numbers) && symbolic) return(stan_make(stan_text_operate(sub("^[.]", "", op), a$v, b$v), dims = integer(0), int = int && op != "^"))
  if (all(numbers))
    return(switch(op, "+" = stan_scalar(a$v + b$v, int), "-" = stan_scalar(a$v - b$v, int), "*" = , ".*" = stan_scalar(a$v * b$v, int),
                  "/" = , "./" = stan_scalar(if (int) trunc(a$v / b$v) else a$v / b$v, int),
                  "%" = stan_scalar(a$v - b$v*trunc(a$v / b$v), int), "^" = , ".^" = stan_scalar(a$v ^ b$v)))
  if (op == "*" && !any(numbers))
  {
    A = if (a$inner == "matrix") a$v else if (a$inner == "row") matrix(a$v, 1) else matrix(a$v, ncol = 1)
    B = if (b$inner == "matrix") b$v else if (b$inner == "row") matrix(b$v, 1) else matrix(b$v, ncol = 1)
    inner = paste(a$inner, b$inner)
    if (inner %in% c("vector vector", "row row")) stan_compute_stop("* does not take these two vectors (use .* for their elements).")
    if (ncol(A) != nrow(B)) stan_compute_stop("the sizes of a matrix product do not conform.")
    if (symbolic)
    {
      A = matrix(stan_text(A), nrow(A)); B = matrix(stan_text(B), nrow(B))
      if (nrow(A)*ncol(B) > 200) stan_compute_stop("a matrix product of ", nrow(A)*ncol(B), " elements is too large to be written out.")
      text = vapply(seq_len(ncol(B)), function(j) vapply(seq_len(nrow(A)), function(i) stan_text_sum(stan_text_operate("*", A[i, ], B[, j])), character(1)), character(nrow(A)))
      return(stan_make(text, switch(inner, "row vector" = "scalar", "matrix vector" = "vector", "row matrix" = "row", "matrix"),
                       dims = switch(inner, "row vector" = integer(0), "matrix vector" = nrow(A), "row matrix" = ncol(B), c(nrow(A), ncol(B)))))
    }
    return(switch(inner, "row vector" = stan_scalar(sum(A %*% B)), "matrix vector" = stan_make(as.numeric(A %*% B), "vector"),
                  "row matrix" = stan_make(as.numeric(A %*% B), "row"), "vector row" = , "matrix matrix" = , "vector matrix" = ,
                  "matrix row" = stan_make(A %*% B, "matrix")))
  }
  if (!any(numbers) && (!identical(stan_shape(a), stan_shape(b)) || a$inner != b$inner))
    stan_compute_stop("the two sides of ", op, " have different sizes.")
  if (!(op %in% c("+", "-", "*", "/", ".*", "./", "^", ".^")) || (op == "/" && !numbers[2]))
    stan_compute_stop("the operator ", op, " does not take these operands.")
  like = if (numbers[1]) b else a
  f = switch(op, ".*" = "*", "./" = "/", ".^" = "^", op)
  if (symbolic) return(stan_make(stan_text_operate(f, a$v, b$v), like$inner, dims = stan_shape(like)))
  stan_make(do.call(f, list(as.numeric(a$v), as.numeric(b$v))), like$inner, dims = stan_shape(like))
}

# functions that move elements, or count them, without reading them
stan_moving_functions <- c("size", "num_elements", "rows", "cols", "dims", "rep_vector", "rep_row_vector", "rep_matrix", "rep_array", "to_vector", "to_row_vector",
                           "to_array_1d", "to_matrix", "append_col", "append_row", "append_array", "diag_matrix", "diagonal", "col", "row", "head", "tail", "segment",
                           "reverse", "transpose")

# functions of each element, keeping the shape
stan_elementwise <- list(exp = exp, log = log, sqrt = sqrt, square = function(x) x^2, inv = function(x) 1/x, inv_logit = stats::plogis, logit = stats::qlogis,
                         fabs = abs, abs = abs, log1p = log1p, expm1 = expm1, lgamma = lgamma, tgamma = gamma, digamma = digamma, sin = sin, cos = cos, tan = tan,
                         sinh = sinh, cosh = cosh, tanh = tanh, asin = asin, acos = acos, atan = atan, floor = floor, ceil = ceiling, trunc = trunc,
                         round = function(x) sign(x)*floor(abs(x) + 0.5), log10 = log10, log2 = log2, cbrt = function(x) sign(x)*abs(x)^(1/3),
                         inv_sqrt = function(x) 1/sqrt(x), inv_square = function(x) 1/x^2, exp2 = function(x) 2^x, Phi = stats::pnorm,
                         inv_Phi = stats::qnorm, log1m = function(x) log1p(-x), log1p_exp = function(x) log1p(exp(x)),
                         log_inv_logit = function(x) stats::plogis(x, log.p = TRUE), step = function(x) as.numeric(x >= 0))

# a call: a function of the program, one that is computed here, or one of the
# library written in Stan (convert_stan_functions.R)
stan_call_any <- function(env, name, a)
{
  if (!is.null(env$functions[[name]])) return(stan_run_function(env, stan_find_function(env$functions, name, length(a)), a))
  if (name %in% c("gp_exp_quad_cov", "cov_exp_quad") && length(a) == 3) return(stan_squared_exponential(a))
  library = stan_library_functions()[[name]]
  if (any(vapply(a, stan_symbolic, logical(1))))
  {
    out = stan_symbolic_function(env, name, a)
    if (!is.null(out)) return(out)
    if (is.null(library)) return(stan_call(env, name, lapply(a, stan_as_text)))
  }
  else if (is.null(library) || !is.null(stan_elementwise[[name]]) || (name %in% c("log_sum_exp", "lchoose"))) return(stan_call(env, name, a))
  # the library's functions are of numbers: element by element, a density summed
  f = stan_find_function(list(), name, length(a))
  if (name %in% stan_of_vectors) return(stan_run_function(env, f, a))
  sizes = vapply(a, function(x) length(x$v), numeric(1))
  if (all(sizes == 1)) return(stan_run_function(env, f, a))
  n = max(sizes)
  if (!all(sizes %in% c(1, n))) stan_compute_stop("the arguments of ", name, " have different sizes.")
  parts = lapply(seq_len(n), function(i) stan_run_function(env, f, lapply(a, function(x) stan_make(as.vector(x$v)[if (length(x$v) == 1) 1 else i], dims = integer(0), int = x$int)))$v)
  if (any(vapply(parts, is.character, logical(1)))) parts = lapply(parts, stan_text)
  parts = unlist(parts)
  if (grepl("_(lpdf|lpmf)$", name)) return(stan_make(if (is.character(parts)) stan_text_sum(parts) else sum(parts), dims = integer(0)))
  like = a[[which(sizes == n)[1]]]
  stan_make(parts, like$inner, like$arrays, dims = stan_shape(like))
}

stan_run_function <- function(env, f, a)
{
  if (f$type == "void") stan_compute_stop("the function ", f$name, " returns nothing.")
  level = if (is.null(env$level)) 1 else env$level + 1
  if (level > 100) stan_compute_stop("the function ", f$name, " calls itself too many times.")
  inner = new.env()
  inner$values = stats::setNames(a, f$formals)
  for (k in seq_along(a)) if (f$types[k] == "real") inner$values[[k]]$int = FALSE # (an integer given to a real argument)
  inner$declared = character(0)
  inner$depth = 1
  inner$functions = env$functions
  inner$inside = TRUE
  inner$ode_translation = if (is.null(env$translation)) env$ode_translation else env$translation
  inner$level = level
  stan_run_all(inner, list(f$body))
  if (is.null(inner$result)) stan_compute_stop("the function ", f$name, " does not return.")
  inner$result
}

# log distribution functions of numbers: R's function, and how its arguments follow from Stan's
stan_cumulative <- list(normal = stats::pnorm, student_t = function(q, df, m, s, ...) stats::pt((q - m)/s, df, ...), cauchy = stats::pcauchy,
                        exponential = stats::pexp, gamma = stats::pgamma, lognormal = stats::plnorm, beta = stats::pbeta, logistic = stats::plogis,
                        uniform = stats::punif, std_normal = stats::pnorm, chi_square = stats::pchisq,
                        weibull = stats::pweibull, poisson = stats::ppois, binomial = stats::pbinom)

stan_call <- function(env, name, a)
{
  if (grepl("_(lcdf|lccdf|cdf)$", name))
  {
    f = stan_cumulative[[sub("_(lcdf|lccdf|cdf)$", "", name)]]
    if (is.null(f) || any(vapply(a, stan_symbolic, logical(1)))) stan_compute_stop("the function ", name, " cannot be computed.")
    p = do.call(f, c(lapply(a, function(x) as.numeric(x$v)), list(lower.tail = !grepl("_lccdf$", name), log.p = !grepl("_cdf$", name))))
    return(stan_scalar(if (grepl("_cdf$", name)) prod(p) else sum(p)))
  }
  text = any(vapply(a, stan_symbolic, logical(1)))
  if (!is.null(stan_elementwise[[name]]) && (length(a) == 1) && !text)
  {
    # (abs of integers is an integer; the other functions give real numbers)
    return(stan_make(stan_elementwise[[name]](as.numeric(a[[1]]$v)), a[[1]]$inner, a[[1]]$arrays, a[[1]]$int && (name == "abs"), dims = stan_shape(a[[1]])))
  }
  value = function(k) { if (!stan_is_number_value(a[[k]])) stan_compute_stop(name, " takes a number there."); a[[k]]$v }
  number = function(k)
  {
    v = value(k)
    if (is.character(v)) v = stan_text_number(v)
    if (is.na(v)) stan_compute_stop(name, " takes a known number there.")
    v
  }
  all_of = function(k = 1) as.vector(a[[k]]$v)
  if (text && !(name %in% stan_moving_functions)) stan_compute_stop("the function ", name, " of what depends on a parameter or on the index of a loop.")
  as_matrix = function(k, column = TRUE) { x = a[[k]]; if (x$inner == "matrix") x$v else if (x$inner == "row" || !column) matrix(x$v, 1) else matrix(x$v, ncol = 1) }
  n = length(a)
  one = n == 1
  piece = function(at) # (a part of a vector or a one-dimensional array)
  {
    x = a[[1]]
    if (length(stan_shape(x)) != 1) stan_compute_stop(name, " takes a vector or an array of numbers.")
    if (any(at < 1) || any(at > length(x$v))) stan_compute_stop(name, " goes outside its argument.")
    stan_make(all_of()[at], x$inner, x$arrays, x$int, dims = length(at))
  }
  result = switch(name,
    sum = if (one) stan_scalar(sum(all_of()), a[[1]]$int), prod = if (one) stan_scalar(prod(all_of()), a[[1]]$int),
    mean = if (one) stan_scalar(mean(all_of())), sd = if (one) stan_scalar(if (length(all_of()) == 1) 0 else stats::sd(all_of())),
    variance = if (one) stan_scalar(if (length(all_of()) == 1) 0 else stats::var(all_of())),
    min = , max = stan_scalar(do.call(name, lapply(seq_len(n), all_of)), all(vapply(a, function(x) x$int, logical(1)))),
    fmin = if (n == 2) stan_scalar(min(number(1), number(2))), fmax = if (n == 2) stan_scalar(max(number(1), number(2))),
    pow = if (n == 2) stan_operate(".^", a[[1]], a[[2]]), fmod = if (n == 2) stan_scalar(number(1) - number(2)*trunc(number(1)/number(2))),
    size = if (one) stan_scalar(if (length(stan_shape(a[[1]])) == 0) 1 else if (a[[1]]$arrays > 0) stan_shape(a[[1]])[1] else length(a[[1]]$v), TRUE),
    num_elements = if (one) stan_scalar(length(a[[1]]$v), TRUE),
    rows = if (one) stan_scalar(nrow(as_matrix(1)), TRUE), cols = if (one) stan_scalar(ncol(as_matrix(1)), TRUE),
    dot_product = if (n == 2 && length(all_of(1)) == length(all_of(2))) stan_scalar(sum(all_of(1)*all_of(2))), dot_self = if (one) stan_scalar(sum(all_of()^2)),
    log_sum_exp = { x = unlist(lapply(seq_len(n), all_of)); stan_scalar(max(x) + log(sum(exp(x - max(x))))) },
    dims = if (one) stan_make(stan_shape(a[[1]]), "scalar", 1, TRUE, dims = length(stan_shape(a[[1]]))),
    softmax = if (one) { x = a[[1]]; e = exp(all_of() - max(all_of())); x$v[] = e/sum(e); x$int = FALSE; x },
    log_softmax = if (one) { x = a[[1]]; e = all_of() - max(all_of()); x$v[] = e - log(sum(exp(e))); x$int = FALSE; x },
    # (in increasing order, as Stan's; a vector's sign is arbitrary)
    eigenvalues_sym = if (one && a[[1]]$inner == "matrix") stan_make(rev(eigen(a[[1]]$v, symmetric = TRUE, only.values = TRUE)$values), "vector"),
    eigenvectors_sym = if (one && a[[1]]$inner == "matrix") stan_make({ Q = eigen(a[[1]]$v, symmetric = TRUE)$vectors; Q[, rev(seq_len(ncol(Q))), drop = FALSE] }, "matrix"),
    transpose = if (one) switch(a[[1]]$inner, vector = stan_make(all_of(), "row"), row = stan_make(all_of(), "vector"), matrix = stan_make(t(a[[1]]$v), "matrix")),
    quad_form_diag = if (n == 2) stan_make(a[[1]]$v*outer(all_of(2), all_of(2)), "matrix"),
    rep_vector = if (n == 2) stan_make(rep(value(1), number(2)), "vector", dims = number(2)), rep_row_vector = if (n == 2) stan_make(rep(value(1), number(2)), "row", dims = number(2)),
    zeros_vector = if (one) stan_make(rep(0, number(1)), "vector"), ones_vector = if (one) stan_make(rep(1, number(1)), "vector"),
    rep_matrix = if (n == 3) stan_make(matrix(value(1), number(2), number(3)), "matrix")
                 else if (n == 2 && a[[1]]$inner == "vector") stan_make(matrix(all_of(), length(all_of()), number(2)), "matrix")
                 else if (n == 2 && a[[1]]$inner == "row") stan_make(matrix(all_of(), number(2), length(all_of()), byrow = TRUE), "matrix"),
    rep_array = if (n >= 2) { outer = vapply(2:n, number, numeric(1)); d = stan_shape(a[[1]])
                              stan_make(rep(all_of(), each = prod(outer)), a[[1]]$inner, a[[1]]$arrays + length(outer), a[[1]]$int, dims = c(outer, d)) },
    linspaced_vector = if (n == 3) stan_make(seq(number(2), number(3), length.out = number(1)), "vector"),
    to_vector = if (one) stan_make(all_of(), "vector"), to_row_vector = if (one) stan_make(all_of(), "row"),
    to_array_1d = if (one) { x = a[[1]]; stan_make(if (x$arrays > 1) as.numeric(aperm(x$v)) else all_of(), "scalar", 1, x$int, dims = length(x$v)) },
    to_matrix = if (one && length(stan_shape(a[[1]])) == 2) stan_make(a[[1]]$v, "matrix") else if (one) stan_make(as_matrix(1), "matrix")
                else if (n == 3) stan_make(matrix(all_of(), number(2), number(3)), "matrix"),
    append_col = if (n == 2) { if (a[[1]]$inner == "row" && a[[2]]$inner == "row" || stan_is_number_value(a[[1]]) && a[[2]]$inner == "row" ||
                                   a[[1]]$inner == "row" && stan_is_number_value(a[[2]])) stan_make(c(all_of(1), all_of(2)), "row")
                               else if (nrow(as_matrix(1)) == nrow(as_matrix(2))) stan_make(cbind(as_matrix(1), as_matrix(2)), "matrix") },
    append_row = if (n == 2) { if (a[[1]]$inner != "matrix" && a[[2]]$inner != "matrix" && a[[1]]$inner != "row" && a[[2]]$inner != "row") stan_make(c(all_of(1), all_of(2)), "vector")
                               else if (ncol(as_matrix(1)) == ncol(as_matrix(2))) stan_make(rbind(as_matrix(1), as_matrix(2)), "matrix") },
    append_array = if (n == 2 && length(stan_shape(a[[1]])) == 1) stan_make(c(all_of(1), all_of(2)), "scalar", 1, a[[1]]$int && a[[2]]$int, dims = length(all_of(1)) + length(all_of(2))),
    diag_matrix = if (one) { v = all_of(); m = matrix(if (text) "0" else 0, length(v), length(v)); m[cbind(seq_along(v), seq_along(v))] = v; stan_make(m, "matrix") }, identity_matrix = if (one) stan_make(diag(number(1)), "matrix"),
    diagonal = if (one) { m = a[[1]]$v; k = seq_len(min(dim(m))); stan_make(m[cbind(k, k)], "vector", dims = length(k)) }, crossprod = if (one) stan_make(crossprod(a[[1]]$v), "matrix"),
    tcrossprod = if (one) stan_make(tcrossprod(a[[1]]$v), "matrix"),
    inverse = if (one) stan_make(solve(a[[1]]$v), "matrix"), cholesky_decompose = if (one) stan_make(t(chol(a[[1]]$v)), "matrix"),
    log_determinant = if (one) stan_scalar(as.numeric(determinant(a[[1]]$v)$modulus)),
    col = if (n == 2) stan_make(a[[1]]$v[, number(2)], "vector"), row = if (n == 2) stan_make(a[[1]]$v[number(2), ], "row"),
    head = if (n == 2) piece(seq_len(number(2))), tail = if (n == 2) piece(length(a[[1]]$v) - number(2) + seq_len(number(2))),
    segment = if (n == 3) piece(number(2) - 1 + seq_len(number(3))), cumulative_sum = if (one) { x = a[[1]]; x$v[] = cumsum(all_of()); x },
    sort_asc = if (one) piece(order(all_of())), sort_desc = if (one) piece(order(-all_of())), reverse = if (one) piece(rev(seq_along(a[[1]]$v))),
    lchoose = if (n == 2) stan_scalar(lchoose(number(1), number(2))), choose = if (n == 2) stan_scalar(choose(number(1), number(2)), TRUE),
    pi = stan_scalar(base::pi), e = stan_scalar(exp(1)), sqrt2 = stan_scalar(sqrt(2)), positive_infinity = stan_scalar(Inf), negative_infinity = stan_scalar(-Inf),
    int_step = if (one) stan_scalar(as.numeric(number(1) > 0), TRUE),
    stan_compute_stop("the function ", name, " cannot be computed."))
  if (is.null(result)) stan_compute_stop("the function ", name, " cannot be computed with these arguments.")
  result
}
