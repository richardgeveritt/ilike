# convert_stan_model(): a Gaussian process with a Kronecker covariance, written
# with the eigenvectors of its two matrices.
#
# The density of a matrix y with cov(vec(y)) = V (x) U + v I costs little when it
# is written with eigenvectors_sym() and eigenvalues_sym() of U and V, as Stan
# programs do. ilike has this density as a distribution, matnorm(0, U, V, v). The
# programs' algebra differs from one to another, so it is not read: the term of
# the target that uses the eigenvectors is computed by running the program at
# random values of what it reads, and compared with the distribution's. It is
# replaced only if the two agree at each of them, up to a constant.

stan_eigen_calls <- c("eigenvectors_sym", "eigenvalues_sym")

stan_calls_in <- function(e)
{
  if (!is.list(e)) return(character(0))
  c(if (identical(e$kind, "call")) e$name, unlist(lapply(e, stan_calls_in)))
}

# the density of matnorm(0, U, V, v) at Y, without its constant
stan_matnorm <- function(Y, U, V, v)
{
  U = eigen(U, symmetric = TRUE); V = eigen(V, symmetric = TRUE)
  E = outer(U$values, V$values) + v
  -0.5*sum((t(U$vectors) %*% Y %*% V$vectors)^2/E) - 0.5*sum(log(E))
}

stan_find_kronecker <- function(tr, program)
{
  blocks = c("transformed parameters", "model")
  flat = function(statements) unlist(lapply(statements, function(st) if (st$kind == "block") flat(st$body) else list(st)), recursive = FALSE)
  statements = flat(unlist(unname(program[blocks]), recursive = FALSE))
  if (!any(stan_calls_in(statements) %in% stan_eigen_calls)) return(program)
  refuse = function(...) stop("convert_stan_model: the program uses the eigenvectors of a matrix that depends on parameters, which can be translated only in the density of a matrix whose covariance is ",
                              "the Kronecker product of two matrices, with or without noise (", ..., ").", call. = FALSE)

  # the eigenvectors and values, what is computed from them, and the term that uses it
  assigned = stan_collect(statements)$assigned
  of = list()
  for (a in assigned)
    if (a$value$kind == "call" && a$value$name %in% stan_eigen_calls)
    {
      if (a$target$kind != "name" || a$value$arguments[[1]]$kind != "name") refuse(a$name, " is not that of a whole matrix with a name")
      of[[a$name]] = a$value$arguments[[1]]$name
    }
  derived = names(of)
  repeat
  {
    more = setdiff(unique(unlist(lapply(assigned, function(a) if (any(stan_reads(a$value) %in% derived)) a$name))), derived)
    if (length(more) == 0) break
    derived = c(derived, more)
  }
  sources = unique(unlist(of))
  uses = function(st) any(derived %in% unlist(c(stan_reads(st$value), stan_reads(st$target), lapply(st$arguments, stan_reads))))
  terms = which(vapply(statements, function(st) st$kind %in% c("target", "sample") && uses(st), logical(1)))
  if (length(sources) != 2 || length(terms) != 1 || statements[[terms]]$kind != "target") refuse("it is not one term of the target with the eigenvectors of two matrices")
  term = statements[[terms]]
  # (a statement is kept, or belongs wholly to what is replaced)
  names_of = function(st) if (st$kind == "declare") st$name else unique(vapply(stan_collect(list(st))$assigned, function(a) a$name, character(1)))
  mine = vapply(statements, function(st) st$kind %in% c("declare", "assign", "for") && length(names_of(st)) > 0 && all(names_of(st) %in% derived), logical(1))

  # what the term is made from: data, the two matrices, and numbers
  read = setdiff(unique(unlist(c(stan_reads(term$value), lapply(assigned[vapply(assigned, function(a) a$name %in% derived && !(a$name %in% names(of)), logical(1))], function(a) stan_reads(a$value))))), c(derived, sources))
  loops = unique(unlist(lapply(assigned, function(a) vapply(a$loops, function(l) l$variable, character(1)))))
  is_data = function(name) identical(tr$declarations[[name]]$role, "data")
  scalars = Filter(function(name) !is_data(name) && !(name %in% loops), read)
  declared = c(tr$declarations, stats::setNames(Filter(function(st) st$kind == "declare", statements), vapply(Filter(function(st) st$kind == "declare", statements), function(st) st$name, character(1))),
               stats::setNames(Filter(function(st) st$kind == "declare", flat(program[["parameters"]])), vapply(Filter(function(st) st$kind == "declare", flat(program[["parameters"]])), function(st) st$name, character(1))))
  if (any(vapply(scalars, function(name) !identical(declared[[name]]$type, "real") || length(declared[[name]]$array_dims) > 0, logical(1)))) refuse("the term reads other parameters than numbers")
  sizes = vapply(sources, function(name) { d = declared[[name]]; v = if (is.null(d)) NULL else stan_value(tr, stan_dims(d)[[1]]); if (is.null(v)) NA else v }, numeric(1))
  observed = Filter(function(name) is_data(name) && is.matrix(tr$data[[name]]), read)
  if (anyNA(sizes) || length(observed) == 0) refuse("the sizes of the matrices, or the data, are not known")

  # (L * L' of a parameter that is a Cholesky factor of correlations is that
  # parameter in ilike, and is then not computed, unless something else reads it)
  alias = lapply(sources, function(name)
  {
    a = Filter(function(a) a$name == name, assigned)
    if (length(a) != 1 || a[[1]]$target$kind != "name") return(NULL)
    v = a[[1]]$value
    L = if (v$kind == "call" && v$name %in% c("multiply_lower_tri_self_transpose", "tcrossprod")) v$arguments[[1]] else
      if (v$kind == "binary" && v$op == "*" && v$right$kind == "transpose" && identical(v$left, v$right$operand)) v$left
    if (!is.null(L) && L$kind == "name") tr$correlation[[L$name]]
  })
  unread = vapply(seq_along(sources), function(k) !is.null(alias[[k]]) &&
    !any(vapply(seq_along(statements), function(i) !mine[i] && i != terms && !identical(names_of(statements[[i]]), sources[k]) &&
                  sources[k] %in% unlist(c(stan_reads(statements[[i]]$value), stan_reads(statements[[i]]$target), lapply(statements[[i]]$arguments, stan_reads), lapply(stan_collect(list(statements[[i]]))$assigned, function(a) stan_reads(a$value)))), logical(1))), logical(1))

  # the program's value, and the distribution's for each way it could be
  old = if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(1)
  points = lapply(1:4, function(k) list(S = lapply(sizes, function(n) { A = matrix(stats::rnorm(n^2), n); A %*% t(A)/n + diag(stats::runif(n, 0.2, 2)) }), v = stats::runif(length(scalars), 0.3, 2)))
  program_value = function(point)
  {
    env = new.env()
    env$functions = tr$functions; env$values = list(); env$declared = character(0); env$depth = 1
    for (name in names(tr$declarations))
      if (is_data(name) && is.numeric(tr$data[[name]])) env$values[[name]] = stan_as_declared(stan_declared(env, tr$declarations[[name]]), tr$data[[name]], name)
    for (k in seq_along(sources)) env$values[[sources[k]]] = stan_make(point$S[[k]], "matrix")
    for (k in seq_along(scalars)) env$values[[scalars[k]]] = stan_scalar(point$v[k])
    stan_run_all(env, statements[mine])
    stan_compute(env, term$value)$v
  }
  values = tryCatch(vapply(points, program_value, numeric(1)), error = function(err) refuse("the term could not be computed: ", sub("^convert_stan_model: (transformed data: )?", "", conditionMessage(err))))
  noise = c(lapply(seq_along(scalars), function(k) list(value = function(point) point$v[k], text = scalars[k])),
            lapply(seq_along(scalars), function(k) list(value = function(point) point$v[k]^2, text = paste0(scalars[k], "^2"))), list(list(value = function(point) 0, text = NULL)))
  for (y in observed)
    for (rows in 1:2)
    {
      Y = tr$data[[y]]
      if (nrow(Y) != sizes[rows] || ncol(Y) != sizes[3 - rows]) next
      for (v in noise)
      {
        difference = values - vapply(points, function(point) stan_matnorm(Y, point$S[[rows]], point$S[[3 - rows]], v$value(point)), numeric(1))
        if (max(abs(difference - difference[1])) > 1e-8*max(1, abs(values))) next
        replaced = list(kind = "kronecker", y = y, U = sources[rows], V = sources[3 - rows], v = v$text, constant = difference[1] + 0.5*length(Y)*log(2*pi))
        named = function(k) if (is.null(alias[[k]])) sources[k] else alias[[k]]
        replaced$U = named(rows); replaced$V = named(3 - rows)
        mine = mine | vapply(statements, function(st) st$kind %in% c("declare", "assign") && length(names_of(st)) == 1 && names_of(st) %in% sources[unread], logical(1))
        first = length(flat(program[[blocks[1]]]))
        keep = function(range) { out = statements[range]; out[mine[range]] = NULL; lapply(out, function(st) if (identical(st, term)) replaced else st) }
        program[[blocks[1]]] = keep(seq_len(first))
        program[[blocks[2]]] = keep(setdiff(seq_along(statements), seq_len(first)))
        return(program)
      }
    }
  refuse("the term is not that density: its values differ from it at random values of its parameters")
}

# the statement that replaces the term
stan_emit_kronecker <- function(tr, st)
{
  stan_line(tr, paste0(st$y, " ~ matnorm(0, ", st$U, ", ", st$V, if (!is.null(st$v)) paste0(", ", st$v), ")"))
  if (abs(st$constant) > 1e-6)
  {
    tr$factor_count = tr$factor_count + 1
    stan_line(tr, paste0("factor target", tr$factor_count, " += ", stan_number_text(st$constant), " // (the program leaves this constant out)"))
  }
}
