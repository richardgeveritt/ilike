# Slices whose place or length moves with a loop, arrays of three dimensions, and
# the order of a block's assignments (C2980).

# --- slices ----------------------------------------------------------------------

# sub_col, tail, segment and the others as an index with a range, x[a:b], where
# their limits are not numbers (those are computed). The range keeps its length.
stan_slice <- function(tr, e)
{
  a = e$arguments
  plus = function(x, y) list(kind = "binary", op = "+", left = x, right = y)
  minus = function(x, y) list(kind = "binary", op = "-", left = x, right = y)
  one = stan_number_node(1)
  range = function(from, n) list(kind = "range", from = from, to = if (identical(from, one)) n else minus(plus(from, n), one), n = n)
  of = function(...) stan_flat_index(list(kind = "index", target = a[[1]], indices = list(...)))
  if (!(a[[1]]$kind %in% c("name", "index")) || is.null(stan_base_name(a[[1]]))) return(NULL)
  if (e$name == "sub_col" && length(a) == 4) return(of(range(a[[2]], a[[4]]), a[[3]]))
  if (e$name == "sub_row" && length(a) == 4) return(of(a[[2]], range(a[[3]], a[[4]])))
  if (e$name == "col" && length(a) == 2) return(of(list(kind = "all"), a[[2]]))
  if (e$name == "row" && length(a) == 2) return(of(a[[2]], list(kind = "all")))
  n = switch(e$name, head = , tail = if (length(a) == 2) a[[2]], segment = if (length(a) == 3) a[[3]], NULL)
  if (is.null(n) || (!is.null(stan_known(tr, n)) && (e$name != "segment" || !is.null(stan_known(tr, a[[2]]))))) return(NULL)
  if (e$name == "head") return(of(range(one, n)))
  if (e$name == "segment") return(of(range(a[[2]], n)))
  size = stan_shape_of(tr, a[[1]])
  if (is.null(size) || length(size$n) != 1) return(NULL)
  of(range(plus(minus(stan_number_node(size$n), n), one), n))
}
stan_slice_calls <- c("sub_col", "sub_row", "col", "row", "head", "tail", "segment")

# the value of an expression of data and of loop indices, given as numbers (vars)
stan_quick <- function(tr, e, vars)
{
  value = function(x) stan_quick(tr, x, vars)
  switch(e$kind,
    number = e$value,
    name = if (!is.null(vars[[e$name]])) vars[[e$name]] else if (!is.null(tr$data[[e$name]])) tr$data[[e$name]] else stop("not known"),
    index = {
      x = value(e$target)
      do.call(`[`, c(list(x), lapply(e$indices, function(i) if (i$kind == "all") TRUE else if (i$kind == "range") stan_quick_range(tr, i, vars, NA) else value(i))))
    },
    unary = if (e$op == "-") -value(e$operand) else if (e$op == "!") as.numeric(value(e$operand) == 0) else stop("not known"),
    binary = { a = value(e$left); b = value(e$right)
               as.numeric(switch(e$op, "+" = a + b, "-" = a - b, "*" = a*b, "/" = a/b, "==" = a == b, "!=" = a != b, "<" = a < b, "<=" = a <= b, ">" = a > b, ">=" = a >= b,
                                 "&&" = a != 0 && b != 0, "||" = a != 0 || b != 0, stop("not known"))) },
    stop("not known"))
}
stan_quick_range <- function(tr, i, vars, size)
{
  a = if (is.null(i$from)) 1 else stan_quick(tr, i$from, vars)
  b = if (is.null(i$to)) size else stan_quick(tr, i$to, vars)
  if (is.na(b)) stop("not known")
  if (a <= b) seq(a, b) else integer(0)
}

# the distinct values of a size in the loops around a statement, or NULL
stan_loop_values <- function(tr, e, most = 12)
{
  tryCatch({
    found = numeric(0)
    walk = function(loops, vars)
    {
      if (length(loops) == 0) { found <<- unique(c(found, stan_quick(tr, e, vars))); if (length(found) > most) stop("too many"); return(invisible()) }
      from = stan_quick(tr, loops[[1]]$from, vars); to = stan_quick(tr, loops[[1]]$to, vars)
      if (from <= to) for (v in seq(from, to)) { vars[[loops[[1]]$variable]] = v; walk(loops[-1], vars) }
    }
    reads = stan_reads(e)
    used = rep(FALSE, length(tr$loops)) # (only the loops it depends on)
    for (k in rev(seq_along(tr$loops))) if (tr$loops[[k]]$variable %in% reads) { used[k] = TRUE; reads = c(reads, stan_reads(tr$loops[[k]]$from), stan_reads(tr$loops[[k]]$to)) }
    walk(tr$loops[used], list())
    sort(found)
  }, error = function(err) NULL)
}

# a call f(..., x[a:b], ...) of the program's own function, where the length of
# x[a:b] is data but changes with the loop: a choice between the lengths, each
# with the slice written as the vector of its elements
stan_split_lengths <- function(tr, e, depth)
{
  moving = which(vapply(e$arguments, function(a) a$kind == "index" && sum(vapply(a$indices, function(i) i$kind == "range" && !is.null(i$n), logical(1))) == 1, logical(1)))
  if (length(moving) == 0) return(NULL)
  k = moving[1]
  a = e$arguments[[k]]
  at = which(vapply(a$indices, function(i) i$kind == "range", logical(1)))
  range = a$indices[[at]]
  sizes = stan_loop_values(tr, range$n)
  if (is.null(sizes) || any(sizes < 1) || any(sizes > 50)) return(NULL)
  value = NULL
  for (n in rev(sizes))
  {
    elements = lapply(seq_len(n), function(j)
    {
      i = a
      i$indices[[at]] = if (j == 1) range$from else list(kind = "binary", op = "+", left = range$from, right = stan_number_node(j - 1))
      i
    })
    call = e
    call$arguments[[k]] = list(kind = "transpose", operand = list(kind = "vector", elements = elements))
    call = stan_expand(tr, call, depth + 1)
    value = if (is.null(value)) call else list(kind = "choice", condition = list(kind = "binary", op = "==", left = range$n, right = stan_number_node(n)), yes = call, no = value)
  }
  value
}

# --- arrays of three dimensions ---------------------------------------------------------

# data x[a, b, c] is the matrix of its slices one below the other, x[(a - 1) * B + b, c]
stan_is_stacked <- function(tr, name) length(dim(tr$data[[name]])) == 3
stan_stack <- function(x) matrix(aperm(x, c(2, 1, 3)), dim(x)[1]*dim(x)[2], dim(x)[3])
stan_place <- function(tr, name, at)
{
  if (length(at) == 3 && stan_is_stacked(tr, name))
    at = c(paste0("(", condition_operand(at[1]), " - 1) * ", dim(tr$data[[name]])[2], " + ", at[2]), at[3])
  paste0(name, "[", paste(at, collapse = ", "), "]")
}

# a local array of three dimensions or more is not a variable of the file: each
# element read is replaced by its formula (tr$inline: at, the names of the
# positions, and the value in terms of them)
stan_inline_element <- function(tr, e, depth)
{
  e = stan_flat_index(e)
  given = tr$inline[[e$target$name]]
  if (length(e$indices) != length(given$at) || any(vapply(e$indices, function(i) i$kind %in% c("all", "range") || stan_length(tr, i) != "", logical(1))))
    stop("convert_stan_model: ", e$target$name, " has more than two dimensions, and is read other than by its elements.")
  if (depth > 30) stop("convert_stan_model: ", e$target$name, " has more than two dimensions, and is computed from its own elements: this cannot be translated.")
  # (a branch whose condition is known now, as 2 >= 3, is chosen)
  choose = function(v)
  {
    if (v$kind != "choice") return(v)
    known = stan_known(tr, v$condition)
    if (is.null(known)) { v$yes = choose(v$yes); v$no = choose(v$no); v } else choose(if (known != 0) v$yes else v$no)
  }
  value = choose(stan_rename(given$value, given$at, e$indices))
  if (stan_size_of(value) > 3000) stop("convert_stan_model: the expression of ", e$target$name, " is too long.")
  stan_expand(tr, value, depth + 1)
}

# --- the order of the assignments -----------------------------------------------------------

# A node has one value, its last. That is what Stan's program computes only if
# no statement reads an element that is assigned again later. The block is
# followed with the data's loops and indices, without the values: the time each
# element is last written, then the times at which elements are read. Returns
# list(early = the variables read too early by others, self = by their own
# assignments, last = those whose last assignment to some element is not the last
# in the text), or NULL if the order depends on parameters or is too long.
stan_trace <- function(tr, statements, tracked)
{
  sizes = lapply(tracked, function(name) vapply(stan_dims(tr$declarations[[name]]), function(s) { v = stan_value(tr, s); if (is.null(v)) NA else v }, numeric(1)))
  names(sizes) = tracked
  if (any(vapply(sizes, function(n) anyNA(n) || prod(n) > 1e5, logical(1)))) return(NULL)
  positions = function(name, indices, vars)
  {
    n = sizes[[name]]
    if (length(n) == 0) return(1)
    at = lapply(seq_along(n), function(k)
    {
      i = if (k <= length(indices)) indices[[k]] else list(kind = "all")
      if (i$kind == "all") seq_len(n[k]) else if (i$kind == "range") stan_quick_range(tr, i, vars, n[k]) else stan_quick(tr, i, vars)
    })
    if (length(n) == 1) return(at[[1]])
    offset = cumprod(c(1, n[-length(n)]))
    out = at[[1]]
    for (k in seq_along(n)[-1]) out = as.vector(outer(out, (at[[k]] - 1)*offset[k], "+"))
    out
  }
  reads = function(e, vars) # (the elements of tracked variables that it reads)
  {
    if (is.null(e)) return(NULL)
    if (e$kind == "call" && e$name %in% stan_slice_calls) { s = stan_slice_plain(tr, e); if (!is.null(s)) e = s }
    if (e$kind == "name") return(if (e$name %in% tracked) list(list(name = e$name, at = positions(e$name, list(), vars))))
    if (e$kind == "index")
    {
      e = stan_flat_index(e)
      inner = unlist(lapply(e$indices, function(i) c(reads(i$from, vars), reads(i$to, vars), if (!(i$kind %in% c("all", "range"))) reads(i, vars))), recursive = FALSE)
      if (e$target$kind == "name") return(c(inner, if (e$target$name %in% tracked) list(list(name = e$target$name, at = positions(e$target$name, e$indices, vars)))))
    }
    out = NULL
    stan_map(e, function(part) { out <<- c(out, reads(part, vars)); part })
    out
  }
  time = 0; piece = 0; pass = 1
  written = lapply(sizes, function(n) numeric(max(1, prod(n)))); by = written; last = written
  early = character(0); own = character(0)
  check = function(found, name, live) if (pass == 2 && live)
    for (r in found) if (any(written[[r$name]][r$at] >= time)) if (identical(r$name, name)) own <<- unique(c(own, name)) else early <<- unique(c(early, r$name))
  ids = new.env() # (the assignments, numbered in the order of the text)
  number = function(st, path) switch(st$kind,
    block = for (k in seq_along(st$body)) number(st$body[[k]], c(path, k)),
    declare = , assign = { piece <<- piece + 1; ids[[paste(path, collapse = ".")]] = piece },
    "for" = number(st$body, c(path, 1)),
    "if" = { number(st$yes, c(path, 1)); if (!is.null(st$no)) number(st$no, c(path, 2)) },
    NULL)
  for (k in seq_along(statements)) number(statements[[k]], k)
  write = function(name, at, id) { if (pass == 1) { written[[name]][at] <<- time; by[[name]][at] <<- id; last[[name]][at] <<- pmax(last[[name]][at], id) } }
  walk = function(st, vars, path)
  {
    time <<- time + 1
    if (time > 2e5) stop("too long")
    switch(st$kind,
      skip = NULL,
      block = for (k in seq_along(st$body)) walk(st$body[[k]], vars, c(path, k)),
      declare = , assign = {
        if (is.null(st$value)) return(invisible())
        target = if (st$kind == "declare") list(kind = "name", name = st$name) else stan_flat_index(st$target)
        name = stan_base_name(target)
        at = if (name %in% tracked) positions(name, if (target$kind == "index") target$indices else list(), vars)
        if (pass == 2) check(c(reads(st$value, vars), if (!is.null(st$op)) list(list(name = name, at = at))[name %in% tracked], if (target$kind == "index") unlist(lapply(target$indices, reads, vars), recursive = FALSE)),
                             name, !(name %in% tracked) || any(written[[name]][at] == time))
        if (name %in% tracked) write(name, at, ids[[paste(path, collapse = ".")]])
      },
      sample = if (pass == 2) check(unlist(lapply(c(list(st$target), st$arguments), reads, vars), recursive = FALSE), "", TRUE),
      target = if (pass == 2) check(reads(st$value, vars), "", TRUE),
      "for" = {
        from = stan_quick(tr, st$from, vars); to = stan_quick(tr, st$to, vars)
        if (from <= to) for (v in seq(from, to)) { vars[[st$variable]] = v; walk(st$body, vars, c(path, 1)) }
      },
      "if" = {
        if (pass == 2) check(reads(st$condition, vars), "", TRUE)
        if (stan_quick(tr, st$condition, vars) != 0) walk(st$yes, vars, c(path, 1)) else if (!is.null(st$no)) walk(st$no, vars, c(path, 2))
      },
      stop("not known"))
    invisible()
  }
  run = function() { time <<- 0; for (k in seq_along(statements)) walk(statements[[k]], list(), k) }
  tryCatch({
    run()
    pass = 2
    run()
    list(early = early, self = own, last = Filter(function(name) any(by[[name]] != last[[name]]), tracked))
  }, error = function(err) NULL)
}

# sub_col(x, ...) as an index, without the sizes of what is not a variable
stan_slice_plain <- function(tr, e) tryCatch(stan_slice(tr, e), error = function(err) NULL)
