# Assignments in the transformed parameters and model blocks of a Stan program
# (dev/done.md C2720). Stan's variables are assigned in order, in parts, and
# again; a node of ilike is defined once, by one expression in the indices of
# its loops. So a variable is, by how the block assigns it:
#   data     what it is made of depends on the data only: it is computed;
#   simple   one assignment, whose indices are its loops': a node as written
#            (stan_assign, R/convert_stan.R);
#   pieces   assigned in parts, or again: the parts are gathered, and joined in
#            one node, s[i] <- ifelse(i == 1, a, f(s[i - 1]));
#   scratch  used within a pass of a loop (declared in it, or assigned in it
#            without its index), or a small matrix: no node, but a value whose
#            elements are the texts of expressions (as in a function run on
#            parameters, R/convert_stan_functions.R), put where it is read.

# --- what a block does --------------------------------------------------------------

# x[i][j] is x[i, j]
stan_flat_index <- function(e)
{
  while (e$kind == "index" && e$target$kind == "index" && all(vapply(e$target$indices, function(i) !(i$kind %in% c("all", "range")), logical(1))))
    e = list(kind = "index", target = e$target$target, indices = c(e$target$indices, e$indices))
  e
}

# the names of the variables an expression reads (with repeats)
stan_reads <- function(e)
{
  if (is.null(e)) return(character(0))
  if (e$kind == "name") return(e$name)
  if (e$kind == "computed") return(unlist(regmatches(e$text, gregexpr("[A-Za-z_][A-Za-z0-9_]*", e$text))))
  out = character(0)
  stan_map(e, function(part) { out <<- c(out, stan_reads(part)); part })
  out
}

# every assignment of a list of statements, with the loops and conditions around it
stan_collect <- function(statements, loops = list(), conditions = list(), nested = FALSE)
{
  out = list(assigned = list(), declared = character(0), emits = FALSE)
  add = function(more) { out$assigned <<- c(out$assigned, more$assigned); out$declared <<- c(out$declared, more$declared); out$emits <<- out$emits || more$emits }
  for (st in statements)
    switch(st$kind,
      block = add(stan_collect(st$body, loops, conditions, nested)),
      declare = {
        if (length(loops) == 0 && length(conditions) == 0) out$declared = c(out$declared, st$name)
        if (!is.null(st$value)) out$assigned = c(out$assigned, list(list(name = st$name, target = list(kind = "name", name = st$name), value = st$value, loops = loops, conditions = conditions,
                                                                         sizes = c(st$sizes, st$array_dims))))
      },
      assign = {
        target = stan_flat_index(st$target)
        out$assigned = c(out$assigned, list(list(name = stan_base_name(target), target = target, value = st$value, op = st$op, loops = loops, conditions = conditions)))
      },
      "for" = add(stan_collect(list(st$body), c(loops, list(list(variable = st$variable, from = st$from, to = st$to))), conditions, TRUE)),
      "if" = { add(stan_collect(list(st$yes), loops, c(conditions, list(st$condition)), nested))
               if (!is.null(st$no)) add(stan_collect(list(st$no), loops, c(conditions, list(list(kind = "unary", op = "!", operand = st$condition))), nested)) },
      sample = , target = { out$emits = TRUE },
      NULL)
  out
}

# the variables of a block that depend on the data only, computed
stan_block_data <- function(tr, statements, found)
{
  known = names(tr$declarations)[vapply(tr$declarations, function(d) d$role == "data", logical(1))]
  candidates = setdiff(unique(vapply(found$assigned, function(a) a$name, character(1))), known)
  candidates = intersect(candidates, found$declared)
  reads = function(a) unlist(c(lapply(c(list(a$value), if (a$target$kind == "index") a$target$indices, a$conditions, a$sizes), stan_reads),
                               lapply(a$loops, function(l) c(stan_reads(l$from), stan_reads(l$to)))))
  repeat
  {
    fails = Filter(function(name) any(vapply(Filter(function(a) a$name == name, found$assigned), function(a)
      length(setdiff(reads(a), c(known, candidates, vapply(a$loops, function(l) l$variable, character(1))))) > 0, logical(1))), candidates)
    if (length(fails) == 0) break
    candidates = setdiff(candidates, fails)
  }
  if (length(candidates) == 0) return(character(0))
  keep = function(statements) Filter(Negate(is.null), lapply(statements, function(st) switch(st$kind,
    block = list(kind = "block", body = keep(st$body)),
    declare = if (st$name %in% candidates) st,
    assign = if (stan_base_name(st$target) %in% candidates) st,
    "for" = { st$body = list(kind = "block", body = keep(list(st$body))); if (length(st$body$body) > 0) st },
    "if" = { st$yes = list(kind = "block", body = keep(list(st$yes))); if (!is.null(st$no)) st$no = list(kind = "block", body = keep(list(st$no))); st },
    NULL)))
  # (a block within the block is flattened: its variables are the block's here)
  flat = function(statements) unlist(lapply(statements, function(st) if (st$kind == "block") flat(st$body) else list(st)), recursive = FALSE)
  data = tr$declarations[known]
  values = tryCatch(stan_transformed_data(data, flat(keep(statements)), tr$data, tr$functions), error = function(err) NULL)
  values = values[vapply(values, function(v) !anyNA(v), logical(1))]
  for (name in names(values)) tr$data[[name]] = values[[name]]
  tr$computed = c(tr$computed, names(values))
  names(values)
}

# how each variable of a block is written
stan_plan <- function(tr, statements)
{
  found = stan_collect(statements)
  # (the declarations, for the sizes)
  data = stan_block_data(tr, statements, found)
  for (name in data) tr$mode[[name]] = "data"
  for (name in setdiff(found$declared, data))
  {
    parts = Filter(function(a) identical(a$name, name), found$assigned)
    variables = function(a) vapply(a$loops, function(l) l$variable, character(1))
    indices = function(a) if (a$target$kind == "index") vapply(a$target$indices, function(i) if (identical(i$kind, "name")) i$name else "", character(1)) else character(0)
    in_target = function(a) if (a$target$kind == "index") unlist(lapply(a$target$indices, stan_reads)) else character(0)
    simple = length(parts) <= 1 && all(vapply(parts, function(a) length(a$conditions) == 0 && is.null(a$op) && setequal(indices(a), variables(a)) && !anyDuplicated(indices(a)), logical(1)))
    within = any(vapply(parts, function(a) !all(variables(a) %in% in_target(a)), logical(1)))
    tr$mode[[name]] = if (simple) "simple" else if (within) "scratch" else "pieces"
    # (C2980) more than two dimensions: its elements' formula, put where they are read
    d = Filter(function(s) s$kind == "declare" && s$name == name, stan_declarations(statements))[[1]]
    if (length(stan_dims(d)) > 2 && length(parts) > 0 && all(vapply(parts, function(a) is.null(a$op), logical(1))))
    {
      tr$mode[[name]] = "inline"
      tr$declarations[[name]] = utils::modifyList(d, list(role = "node", value = NULL))
      at = paste0("at_", seq_along(stan_dims(d)), "_")
      tr$inline[[name]] = list(at = at, value = stan_join_value(tr, name, parts, at, FALSE)$value)
    }
  }
}

# the declarations of a list of statements, in blocks too
stan_declarations <- function(statements)
  unlist(lapply(statements, function(st) if (st$kind == "block") stan_declarations(st$body) else if (st$kind == "declare") list(st)), recursive = FALSE)

# --- scratch variables ----------------------------------------------------------------

stan_symbolic_environment <- function(tr)
{
  env = new.env()
  env$values = tr$locals
  env$declared = character(0)
  env$depth = 1
  env$inside = TRUE
  env$functions = tr$functions
  env$translation = tr
  for (i in tr$indices) env$values[[i]] = stan_make(i, dims = integer(0), int = TRUE)
  env
}

# statements that only assign scratch variables, run
stan_run_scratch <- function(tr, statements)
{
  env = stan_symbolic_environment(tr)
  tryCatch(stan_run_all(env, statements), error = function(err)
  {
    # (C2980) a number that cannot be run, as a sum over a slice that moves with a loop: its expression
    st = statements[[1]]
    if (length(statements) == 1 && st$kind == "assign" && st$target$kind == "name" && is.null(st$op) && !is.null(tr$locals[[st$target$name]]) &&
        length(stan_shape(tr$locals[[st$target$name]])) == 0)
    {
      text = tryCatch({ v = stan_expand(tr, st$value); if (stan_length(tr, v) == "") stan_expr(tr, v) }, error = function(other) NULL)
      if (!is.null(text)) { env$values[[st$target$name]] = stan_make(text, dims = integer(0)); return(invisible()) }
    }
    stop("convert_stan_model: ", sub("^convert_stan_model: (transformed data: )?", "", conditionMessage(err)), call. = FALSE)
  })
  tr$locals = env$values[setdiff(names(env$values), tr$indices)]
}

# a scratch variable as it is before it is assigned
stan_new_scratch <- function(tr, st)
{
  env = stan_symbolic_environment(tr)
  shape = stan_declared(env, st)
  tr$locals[[st$name]] = stan_make(rep(NaN, prod(shape$dims)), shape$inner, shape$arrays, shape$int, dims = shape$dims)
}

# --- variables assigned in parts ---------------------------------------------------------

stan_number_node <- function(x) list(kind = "number", value = x, text = as.character(x))
stan_and <- function(a, b) if (is.null(a)) b else if (is.null(b)) a else list(kind = "binary", op = "&&", left = a, right = b)
stan_same_expression <- function(a, b) identical(a, b)

# an expression with loop indices renamed (in texts already made, too)
stan_rename <- function(e, names, values)
{
  if (is.null(e)) return(NULL)
  if (e$kind == "name")
  {
    k = match(e$name, names)
    return(if (is.na(k)) e else values[[k]])
  }
  if (e$kind == "computed")
  {
    for (k in seq_along(names)) e$text = gsub(paste0("\\b", names[k], "\\b"), stan_index_text(values[[k]]), e$text, perl = TRUE)
    return(e)
  }
  stan_map(e, function(part) stan_rename(part, names, values))
}
stan_index_text <- function(e) if (e$kind == "name") e$name else if (e$kind == "number") e$text else
  paste0("(", stan_index_text(e$left), " ", e$op, " ", stan_index_text(e$right), ")")

# the pieces of a variable, joined: its node's statement. `order` is the block's
# (stan_trace, NULL if it is not known)
stan_join <- function(tr, name, order = NULL)
{
  pieces = tr$pieces[[name]]
  if (length(pieces) == 0) return(invisible())
  # (C2980) its earlier elements may be read as they are if none is assigned again after that
  final = !is.null(order) && !(name %in% c(order$self, order$last))
  counter = tr$counter
  joined = if (!final) stan_join_value(tr, name, pieces, NULL, FALSE) else
    tryCatch(stan_join_value(tr, name, pieces, NULL, FALSE), error = function(err) { tr$counter = counter; stan_join_value(tr, name, pieces, NULL, TRUE) })
  at = joined$at
  dims = joined$dims
  value = joined$value
  saved = tr$indices
  tr$indices = c(saved, at)
  text = stan_expr(tr, value)
  tr$indices = saved
  loops = if (length(dims) > 0) paste0("for (", at, " in 1:", dims, ") ", collapse = "") else ""
  stan_line(tr, paste0(loops, name, if (length(dims) > 0) paste0("[", paste(at, collapse = ", "), "]"), " <- ", text))
}

# the value of the element `at` (new names if NULL) of a variable assigned in
# pieces, the last one that assigns it; final: what the pieces read of the
# variable itself is not assigned again
stan_join_value <- function(tr, name, pieces, at, final)
{
  refuse = function(...) stop("convert_stan_model: the assignments to ", name, " cannot be joined in one: ", ..., ".")
  dims = vapply(stan_dims(tr$declarations[[name]]), function(e) { v = stan_value(tr, e); if (is.null(v)) refuse("its size must be known from the data") else v }, numeric(1))
  if (is.null(at) && length(dims) > 2) refuse("it has more than two dimensions")
  if (is.null(at)) at = vapply(seq_along(dims), function(k) stan_new_index(tr), character(1))
  nodes = lapply(at, function(i) list(kind = "name", name = i))
  known = function(e) stan_known(tr, e)
  itself = if (length(dims) == 0) list(kind = "name", name = name) else list(kind = "index", target = list(kind = "name", name = name), indices = nodes)
  parts = lapply(pieces, function(p)
  {
    loops = vapply(p$loops, function(l) l$variable, character(1))
    given = if (p$target$kind == "index") p$target$indices else list()
    replaced = list(); condition = NULL; free = list(); alias = nodes
    low = rep(NA_real_, length(dims)); high = rep(NA_real_, length(dims))
    limit = function(k, from, to) # (from <= i <= to, unless it is all of the dimension)
    {
      a = known(from); b = known(to)
      low[k] <<- if (is.null(a)) NA else a; high[k] <<- if (is.null(b)) NA else b
      if (!is.null(a) && !is.null(b) && a == b) return(condition <<- stan_and(condition, list(kind = "binary", op = "==", left = nodes[[k]], right = from)))
      if (is.null(a) || a > 1) condition <<- stan_and(condition, list(kind = "binary", op = ">=", left = nodes[[k]], right = from))
      if (is.null(b) || b < dims[k]) condition <<- stan_and(condition, list(kind = "binary", op = "<=", left = nodes[[k]], right = to))
    }
    ranges = list()
    for (k in seq_along(dims))
    {
      i = if (k <= length(given)) given[[k]] else list(kind = "all")
      if (i$kind == "all") { free[[length(free) + 1]] = nodes[[k]]; low[k] = 1; high[k] = dims[k] }
      else if (i$kind == "range")
      {
        from = if (is.null(i$from)) stan_number_node(1) else i$from
        to = if (is.null(i$to)) stan_number_node(dims[k]) else i$to
        ranges[[length(ranges) + 1]] = list(k = k, from = from, to = to)
        start = known(from)
        free[[length(free) + 1]] = if (identical(as.numeric(start), 1)) nodes[[k]] else
          list(kind = "binary", op = "-", left = nodes[[k]], right = if (is.null(start)) list(kind = "binary", op = "-", left = from, right = stan_number_node(1)) else stan_number_node(start - 1))
      }
      else if (i$kind == "name" && i$name %in% loops)
      {
        if (!is.null(replaced[[i$name]])) condition = stan_and(condition, list(kind = "binary", op = "==", left = nodes[[k]], right = replaced[[i$name]])) # x[i, i]
        if (!is.null(replaced[[i$name]])) alias[[k]] = replaced[[i$name]] # (read there as x[i, i] too, C2940)
        else
        {
          replaced[[i$name]] = nodes[[k]]
          loop = p$loops[[match(i$name, loops)]]
          ranges[[length(ranges) + 1]] = list(k = k, from = loop$from, to = loop$to)
        }
      }
      # (one that reads the other indices, as x[j, n[j]], is a condition too; the loops must all be indices, below)
      else ranges[[length(ranges) + 1]] = list(k = k, from = i, to = i)
    }
    if (!all(loops %in% names(replaced))) refuse("a loop's index is not one of its indices")
    rename = function(e) stan_rename(e, names(replaced), unname(replaced))
    for (r in ranges) limit(r$k, rename(r$from), rename(r$to))
    for (c in p$conditions) condition = stan_and(condition, rename(c))
    value = rename(p$value)
    if (length(free) > 0 && !(value$kind == "number")) value = list(kind = "index", target = value, indices = free)
    list(value = value, condition = condition, low = low, high = high, given = length(p$conditions) > 0, alias = alias)
  })
  meet = function(a, b) length(dims) == 0 || anyNA(c(a$low, a$high, b$low, b$high)) || all(a$low <= b$high & b$low <= a$high)
  n = length(parts)
  overlap = n > 1 && any(vapply(seq_len(n - 1), function(i) any(vapply((i + 1):n, function(j) meet(parts[[i]], parts[[j]]), logical(1))), logical(1)))
  if (!overlap)
  {
    counts = vapply(parts, function(p) prod(p$high - p$low + 1), numeric(1))
    complete = length(dims) > 0 && !anyNA(counts) && sum(counts) == prod(dims) && !any(vapply(parts, function(p) p$given, logical(1)))
    value = NULL
    for (p in rev(parts))
      value = if (is.null(value) && (complete || is.null(p$condition))) p$value else
        list(kind = "choice", condition = p$condition, yes = p$value, no = if (is.null(value)) list(kind = "number", value = NaN, text = "NaN") else value)
  }
  else
  {
    # each part may read the element it assigns, as the parts before left it
    before = function(e, value)
    {
      if (identical(e, itself) || (length(dims) > 0 && identical(e, list(kind = "index", target = list(kind = "name", name = name), indices = alias)))) return(value)
      if (e$kind == "name" && e$name == name) refuse("one reads other elements than the one it assigns")
      if (e$kind == "computed" && name %in% stan_reads(e)) refuse("one reads it through another variable")
      stan_map(e, function(part) before(part, value))
    }
    value = NULL
    for (k in seq_along(parts))
    {
      p = parts[[k]]
      alias = p$alias
      reads = !final && name %in% stan_reads(stan_flat_value(p$value))
      if (reads && k == 1) refuse("the first reads it, and others change it")
      new = if (reads) before(stan_flat_value(p$value), value) else p$value
      condition = if (is.null(p$condition)) NULL else if (name %in% stan_reads(p$condition)) before(p$condition, value) else p$condition
      value = if (is.null(condition)) new else list(kind = "choice", condition = condition, yes = new, no = if (is.null(value)) list(kind = "number", value = NaN, text = "NaN") else value)
      if (stan_size_of(value) > 3000) refuse("the expression is too long")
    }
  }
  list(at = at, dims = dims, value = value)
}

# (x)[i] of an elementwise expression, written on the elements: a[i] + b[i]
stan_flat_value <- function(e)
{
  if (e$kind != "index" || e$target$kind %in% c("name", "computed")) return(e)
  inner = e$target
  if (inner$kind == "index") return(e)
  push = function(part) if (part$kind == "number") part else stan_flat_value(list(kind = "index", target = part, indices = e$indices))
  if (inner$kind %in% c("binary", "unary") || (inner$kind == "call" && (inner$name %in% c("square", "inv") || !is.na(stan_functions[inner$name])))) return(stan_map(inner, push))
  e
}

# --- matrices, element by element ---------------------------------------------------------

# the size and kind of an expression: list(n = its dimensions, inner = ...), or NULL
stan_shape_of <- function(tr, e)
{
  scalar = list(n = numeric(0), inner = "scalar")
  switch(e$kind,
    number = scalar,
    computed = list(n = as.numeric(e$dims), inner = if (length(e$dims) == 0) "scalar" else e$inner),
    name = {
      if (e$name %in% tr$indices) return(scalar)
      d = tr$declarations[[e$name]]
      if (is.null(d)) return(NULL)
      n = lapply(stan_dims(d), function(s) stan_value(tr, s))
      if (any(vapply(n, is.null, logical(1)))) return(NULL)
      inner = switch(d$type, int = , real = if (length(n) == 0) "scalar" else "array", row_vector = "row", matrix = , cov_matrix = , corr_matrix = "matrix", "vector")
      list(n = as.numeric(unlist(n)), inner = if (length(d$array_dims) > 0 && length(n) == 2) "array" else inner, matrix = d$type == "matrix")
    },
    unary = stan_shape_of(tr, e$operand),
    transpose = { s = stan_shape_of(tr, e$operand); if (is.null(s)) return(NULL); switch(s$inner, vector = list(n = s$n, inner = "row"), row = list(n = s$n, inner = "vector"), matrix = list(n = rev(s$n), inner = "matrix"), NULL) },
    index = {
      s = stan_shape_of(tr, e$target)
      if (!is.null(s) && length(s$n) == 3 && length(e$indices) < 3 && !any(vapply(e$indices, function(i) i$kind %in% c("all", "range"), logical(1)))) # (C2980)
        return(if (length(e$indices) == 1) list(n = s$n[2:3], inner = if (isTRUE(s$matrix)) "matrix" else "array") else list(n = s$n[3], inner = if (isTRUE(s$matrix)) "row" else "vector"))
      if (is.null(s) || any(vapply(e$indices, function(i) i$kind %in% c("all", "range"), logical(1)))) return(NULL)
      if (length(e$indices) == length(s$n)) scalar else if (length(s$n) == 2 && length(e$indices) == 1) list(n = s$n[2], inner = if (s$inner == "matrix") "row" else "vector") else NULL
    },
    choice = stan_shape_of(tr, e$yes),
    binary = {
      a = stan_shape_of(tr, e$left); b = stan_shape_of(tr, e$right)
      if (is.null(a) || is.null(b)) return(NULL)
      if (length(a$n) == 0) return(b)
      if (length(b$n) == 0) return(a)
      if (e$op != "*") return(a)
      switch(paste(a$inner, b$inner), "matrix matrix" = list(n = c(a$n[1], b$n[2]), inner = "matrix"), "matrix vector" = list(n = a$n[1], inner = "vector"),
             "row matrix" = list(n = b$n[2], inner = "row"), "vector row" = list(n = c(a$n, b$n), inner = "matrix"), "row vector" = scalar, NULL)
    },
    call = {
      a = lapply(e$arguments, function(x) stan_shape_of(tr, x))
      if (any(vapply(a, is.null, logical(1)))) return(NULL)
      size = function(k) stan_value(tr, e$arguments[[k]])
      columns = function(s) if (s$inner == "matrix") s$n else if (s$inner == "row") c(1, s$n) else if (s$inner == "vector") c(s$n, 1) else c(1, 1)
      if (e$name %in% stan_reductions) return(scalar)
      # (C2940)
      square = function(s) if (s$inner == "matrix") s
      if (e$name %in% c("diag_pre_multiply", "diag_post_multiply") && length(a) == 2) return(square(a[[if (e$name == "diag_pre_multiply") 2 else 1]]))
      if (e$name == "quad_form_diag" && length(a) == 2) return(square(a[[1]]))
      if (e$name %in% c("multiply_lower_tri_self_transpose", "tcrossprod") && length(a) == 1) return(if (a[[1]]$inner == "matrix") list(n = rep(a[[1]]$n[1], 2), inner = "matrix"))
      if (e$name == "diag_matrix" && length(a) == 1) return(if (length(a[[1]]$n) == 1) list(n = rep(a[[1]]$n, 2), inner = "matrix"))
      if (e$name %in% c("rep_vector", "rep_row_vector") && length(a) == 2) return(if (!is.null(size(2))) list(n = size(2), inner = if (e$name == "rep_vector") "vector" else "row"))
      if (e$name %in% c("gp_exp_quad_cov", "cov_exp_quad") && length(a) == 3) return(if (length(a[[1]]$n) == 1 && !stan_varies(tr, e$arguments[[1]])) list(n = rep(a[[1]]$n, 2), inner = "matrix"))
      if (e$name == "rep_matrix" && length(a) == 3) return(if (!is.null(size(2)) && !is.null(size(3))) list(n = c(size(2), size(3)), inner = "matrix"))
      if (e$name == "rep_matrix" && length(a) == 2 && !is.null(size(2))) return(list(n = if (a[[1]]$inner == "row") c(size(2), a[[1]]$n) else c(a[[1]]$n, size(2)), inner = "matrix"))
      if (e$name == "append_col" && length(a) == 2) { x = columns(a[[1]]); y = columns(a[[2]]); return(list(n = c(x[1], x[2] + y[2]), inner = "matrix")) }
      if (e$name == "append_row" && length(a) == 2) { x = columns(a[[1]]); y = columns(a[[2]]); return(if (x[2] == 1 && y[2] == 1) list(n = x[1] + y[1], inner = "vector") else list(n = c(x[1] + y[1], x[2]), inner = "matrix")) }
      if (e$name %in% c("square", "inv") || !is.na(stan_functions[e$name])) { for (s in a) if (length(s$n) > 0) return(s); return(scalar) }
      NULL
    },
    NULL)
}

# element (i, j) of a product of large matrices: a sum over each of the blocks
# that they are joined from, [A, B] * [C; D] = A * C + B * D, with a part that is
# itself computed by a sum as a node, so that it is computed once
stan_product_element <- function(tr, e, i, j, inner, of)
{
  joined = function(x, by) x$kind == "call" && x$name == by && is.null(tr$functions[[x$name]])
  size = function(x, by) { s = stan_shape_of(tr, x); if (by == "append_col") (if (s$inner == "matrix") s$n[2] else if (s$inner == "row") s$n else 1) else (if (s$inner %in% c("matrix", "vector")) s$n[1] else 1) }
  ends = function(x, by) if (joined(x, by)) { n = size(x$arguments[[1]], by); c(ends(x$arguments[[1]], by), n + ends(x$arguments[[2]], by)) } else size(x, by)
  # the block that holds position `from`, and the position in it
  block = function(x, by, from)
  {
    if (!joined(x, by)) return(list(x = x, from = from))
    n = size(x$arguments[[1]], by)
    if (from <= n) block(x$arguments[[1]], by, from) else block(x$arguments[[2]], by, from - n)
  }
  last = sort(unique(c(ends(e$left, "append_col"), ends(e$right, "append_row"))))
  first = c(1, last[-length(last)] + 1)
  terms = vapply(seq_along(last), function(b)
  {
    left = block(e$left, "append_col", first[b]); right = block(e$right, "append_row", first[b])
    n = last[b] - first[b] + 1
    k = if (n > 1) stan_new_index(tr) else NULL
    place = function(from) if (is.null(k)) as.character(from) else if (from == 1) k else paste(k, "+", from - 1)
    parts = condition_operand_product(c(of(stan_layer(tr, left$x), i, place(left$from)), of(stan_layer(tr, right$x), place(right$from), j)))
    if (is.null(k)) parts else paste0("sum(", k, " in 1:", n, ", ", parts, ")")
  }, character(1))
  paste(terms, collapse = " + ")
}
# a * b, leaving out a factor 1
condition_operand_product <- function(parts)
{
  parts = parts[!(parts %in% c("1", "(1)"))]
  if (length(parts) == 0) "1" else paste(vapply(parts, condition_operand, character(1)), collapse = " * ")
}
# an expression with a product inside it, as a node of its own
stan_layer <- function(tr, x)
{
  has_product = function(x) x$kind == "binary" && x$op == "*" && length(stan_shape_of(tr, x)$n) == 2 || any(vapply(if (x$kind == "call") x$arguments else Filter(Negate(is.null), list(x$left, x$right, x$operand)), has_product, logical(1)))
  if (x$kind == "name" || !has_product(x)) return(x)
  shape = stan_shape_of(tr, x)$n
  if (length(shape) != 2) return(x)
  same = Filter(function(l) identical(l$x, x), tr$layers)
  if (length(same) > 0) return(stan_name_node(same[[1]]$name))
  name = stan_fresh_name(tr, paste0("layer", length(tr$layers) + 1))
  stan_declare_node(tr, name, shape)
  tr$layers = c(tr$layers, list(list(name = name, x = x)))
  at = c(stan_new_index(tr), stan_new_index(tr))
  text = stan_element(tr, x, at)
  tr$later = c(tr$later, paste0("  for (", at[1], " in 1:", shape[1], ") for (", at[2], " in 1:", shape[2], ") ", name, "[", at[1], ", ", at[2], "] <- ", text))
  stan_name_node(name)
}

# the element at the indices `at` (texts) of an expression, a vector or a matrix
stan_element <- function(tr, e, at)
{
  s = stan_shape_of(tr, e)
  if (is.null(s)) stop("convert_stan_model: this matrix expression cannot be translated.")
  if (length(s$n) == 0) return(stan_expr(tr, e))
  if (length(s$n) != length(at)) stop("convert_stan_model: this matrix expression cannot be translated.")
  known = function(text) { v = stan_text_number(text); if (is.na(v)) NULL else v }
  pick = function(index, size, first, second) # (the first `size` positions from one, the others from another)
  {
    v = known(index)
    if (!is.null(v)) return(if (v <= size) first(index) else second(as.character(v - size)))
    paste0("ifelse(", index, " <= ", size, ", ", first(index), ", ", second(paste(index, "-", size)), ")")
  }
  of = function(x, i, j) # element (i, j) of a vector, a row or a matrix used as a matrix
  {
    t = stan_shape_of(tr, x)
    if (length(t$n) == 0) stan_expr(tr, x) else if (length(t$n) == 2) stan_element(tr, x, c(i, j)) else if (t$inner == "row") stan_element(tr, x, j) else stan_element(tr, x, i)
  }
  switch(e$kind,
    computed = {
      v = lapply(at, known)
      if (length(at) == 1) return(stan_computed_text(e, at))
      m = matrix(e$text, e$dims[1])
      rows = vapply(seq_len(nrow(m)), function(i) if (is.null(v[[2]])) stan_choose_element(m[i, ], at[2]) else m[i, v[[2]]], character(1))
      if (is.null(v[[1]])) stan_choose_element(rows, at[1]) else rows[v[[1]]]
    },
    name = paste0(e$name, "[", paste(at, collapse = ", "), "]"),
    index = stan_place(tr, stan_base_name(e), c(vapply(stan_flat_index(e)$indices, function(i) stan_expr(tr, i), character(1)), at)),
    transpose = stan_element(tr, e$operand, rev(at)),
    unary = paste0("-", condition_operand(stan_element(tr, e$operand, at))),
    choice = paste0("ifelse(", stan_condition(tr, e$condition), ", ", stan_element(tr, e$yes, at), ", ", stan_element(tr, e$no, at), ")"),
    binary = {
      a = stan_shape_of(tr, e$left); b = stan_shape_of(tr, e$right)
      if (e$op == "*" && length(a$n) > 0 && length(b$n) > 0)
      {
        i = if (a$inner == "row") "1" else at[1]
        j = if (b$inner == "vector") "1" else at[length(at)]
        inner = if (a$inner == "matrix") a$n[2] else if (a$inner == "row") a$n else 1
        if (isTRUE(tr$large_elements)) return(stan_product_element(tr, e, i, j, inner, of))
        if (inner == 1) return(paste(condition_operand(of(e$left, i, "1")), "*", condition_operand(of(e$right, "1", j))))
        k = stan_new_index(tr)
        return(paste0("sum(", k, " in 1:", inner, ", ", condition_operand(of(e$left, i, k)), " * ", condition_operand(of(e$right, k, j)), ")"))
      }
      one = function(x, s) condition_operand(if (length(s$n) == 0) stan_expr(tr, x) else stan_element(tr, x, at))
      paste(one(e$left, a), sub("^[.]", "", e$op), one(e$right, b))
    },
    call = switch(e$name,
      rep_matrix = if (length(e$arguments) == 3) stan_expr(tr, e$arguments[[1]]) else stan_element(tr, e$arguments[[1]], if (stan_shape_of(tr, e$arguments[[1]])$inner == "row") at[2] else at[1]),
      # (C2940)
      diag_pre_multiply = paste(condition_operand(stan_element(tr, e$arguments[[1]], at[1])), "*", condition_operand(stan_element(tr, e$arguments[[2]], at))),
      diag_post_multiply = paste(condition_operand(stan_element(tr, e$arguments[[1]], at)), "*", condition_operand(stan_element(tr, e$arguments[[2]], at[2]))),
      quad_form_diag = paste(condition_operand(stan_element(tr, e$arguments[[2]], at[1])), "*", condition_operand(stan_element(tr, e$arguments[[1]], at)), "*", condition_operand(stan_element(tr, e$arguments[[2]], at[2]))),
      multiply_lower_tri_self_transpose = , tcrossprod = stan_element(tr, list(kind = "binary", op = "*", left = e$arguments[[1]], right = list(kind = "transpose", operand = e$arguments[[1]])), at),
      diag_matrix = paste0("ifelse(", at[1], " == ", at[2], ", ", stan_element(tr, e$arguments[[1]], at[1]), ", 0)"),
      rep_vector = , rep_row_vector = stan_expr(tr, e$arguments[[1]]),
      gp_exp_quad_cov = , cov_exp_quad = { x = function(i) condition_operand(stan_element(tr, e$arguments[[1]], i))
        paste0(condition_operand(stan_expr(tr, e$arguments[[2]])), "^2 * exp(-0.5 * (", x(at[1]), " - ", x(at[2]), ")^2 / ", condition_operand(stan_expr(tr, e$arguments[[3]])), "^2)") },
      append_col = { s = stan_shape_of(tr, e$arguments[[1]]); n = if (s$inner == "matrix") s$n[2] else if (s$inner == "row") s$n else 1
                     pick(at[2], n, function(j) of(e$arguments[[1]], at[1], j), function(j) of(e$arguments[[2]], at[1], j)) },
      append_row = { s = stan_shape_of(tr, e$arguments[[1]]); n = if (s$inner %in% c("matrix", "vector")) s$n[1] else 1
                     column = if (length(at) == 2) at[2] else "1"
                     pick(at[1], n, function(i) of(e$arguments[[1]], i, column), function(i) of(e$arguments[[2]], i, column)) },
      {
        parts = vapply(e$arguments, function(x) if (length(stan_shape_of(tr, x)$n) == 0) stan_expr(tr, x) else stan_element(tr, x, at), character(1))
        if (e$name == "square") paste0("pow(", parts[1], ", 2)") else if (e$name == "inv") paste0("1 / ", condition_operand(parts[1])) else
          paste0(stan_functions[[e$name]], "(", paste(parts, collapse = ", "), ")")
      }),
    stop("convert_stan_model: this matrix expression cannot be translated."))
}
