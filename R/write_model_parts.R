# write_model(): state-space models (time = ssm(...), transition ...), Gaussian
# data models, likelihoods made by simulation or by an algorithm (sbi, pf, kf,
# enkf, forward, ssm, bernoulli_factory, pro, local_whittle), variables that
# are integrated out, surrogates and reparameterise. Each is written from what
# the language reference says it is; how an algorithm computes it is for
# write_algorithm().

# --- small helpers -------------------------------------------------------------

call_of <- function(e, names)
  identical(e$expression, "call") && (e$namespace %in% c("", "ilike")) && (e[["function"]] %in% names)

# the names in a name, a list of names, or an element of one of them
listed_names <- function(e)
{
  if (identical(e$expression, "vector"))
    return(vapply(e$elements, function(x) if (is.null(x$name)) not_described(paste("it lists", source_text(x))) else x$name, character(1)))
  if (identical(e$expression, "index"))
    return(listed_names(e$target))
  if (is.null(e$name))
    not_described(paste("it has", source_text(e), "in place of a name"))
  e$name
}

# x_{i}, and x_{i, 1} from x_{1}
with_subscript <- function(symbol, subscript)
{
  parts = regmatches(symbol, regexec("^(.*)_\\{(.*)\\}$", symbol))[[1]]
  if (length(parts) == 3) paste0(parts[2], "_{", parts[3], ", ", subscript, "}") else paste0(symbol, "_{", subscript, "}")
}

unused_symbol <- function(candidates, w)
{
  free = setdiff(candidates, c(unname(w$symbols), w$letters))
  symbol = c(free, candidates[length(candidates)])[1]
  w$letters = c(w$letters, symbol)
  symbol
}

add_note <- function(text, w) w$notes = unique(c(w$notes, text))

column_tex <- function(x) if (length(x) == 1) x else paste0("\\begin{pmatrix} ", paste(x, collapse = " \\\\ "), " \\end{pmatrix}")

and_list <- function(x) if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])

is_foreign <- function(e) (e$expression %in% c("name", "call")) && !(e$namespace %in% c("", "ilike"))

# A matrix or a function's value in an equation: numbers and expressions as they
# are, a function of the file by its name, and code in a call by a letter; the
# last two are explained in the notation. of: what a function is applied to.
value_part <- function(e, w, letters, of = NULL)
{
  if (!is_foreign(e))
    return(tex_part(e, w))
  symbol = if (e$expression == "name") upright(e$name) else unused_symbol(letters, w)
  # (explained together in the notation, by function_notes())
  key = if (is.null(of)) "parameters" else "argument"
  w$given_functions[[key]] = unique(c(w$given_functions[[key]], paste0("$", symbol, "$ (", w$code(source_text(e)), ")")))
  list(tex = paste0(symbol, if (is.null(of)) "" else bracketed(of)), level = 5)
}

function_notes <- function(w)
{
  also = if (is.null(w$time)) "" else paste0(", and may read ", w$time$readable)
  one = function(key, what)
  {
    f = w$given_functions[[key]]
    if (length(f) == 0) NULL else paste0(paste(f, collapse = ", "), if (length(f) == 1) " is a function" else " are functions", " of the file, of ", what, also, ".")
  }
  c(one("parameters", "the parameters"), one("argument", if (length(w$given_functions[["argument"]]) == 1) "its argument and the parameters" else "their arguments and the parameters"))
}

normal_of <- function(mean, covariance, w)
{
  add_note(normal_note, w)
  paste0("\\mathcal{N}", bracketed(paste0(mean, ", ", covariance)))
}

# matrix * state (1 is left out)
times_state <- function(matrix, state, w)
{
  if (is_number(matrix, 1))
    return(state)
  part = value_part(matrix, w, c("A", "H", "F", "G", "M"))
  w$matrix_product = w$matrix_product || !is_number(matrix)
  paste0(if (isTRUE(part$minus)) part$tex else at_level(part, 2), " \\, ", state)
}

# --- the time of a state-space model ---------------------------------------------

ssm_arguments = c("index", "first_index", "last_index", "time", "initial_time", "time_difference", "time_step", "predictions_per_update")

is_time_statement <- function(st) identical(st$target$name, "time") && identical(st$operator, "=") && !is.null(st$value) && call_of(st$value, "ssm")

all_statements <- function(statements)
  do.call(c, lapply(statements, function(st) if (identical(st$keyword, "for")) all_statements(st$body) else list(st)))

# w$time: the index and its range, the state's variables, and the names that have
# a value at each time (the state, the rows of the data, the time, and nodes that read any of them)
find_time <- function(model, data, w)
{
  flat = all_statements(model)
  found = Filter(is_time_statement, flat)
  if (length(found) == 0)
    return(NULL)
  a = matched_arguments(found[[1]]$value, ssm_arguments)
  number = function(e, what) if (is_number(e)) e$value else not_described(paste("its", what, "is not a number"))
  time = list(index = a$index$name, first = number(a$first_index, "first index"), last = a$last_index, time = a$time$name, difference = a$time_difference$name,
              start = a$initial_time, step = a$time_step, predictions = number(a$predictions_per_update, "number of predictions per update"))
  time$i = w$symbols[[time$index]]
  time$readable = paste0("$", time$i, "$, $", with_subscript(w$symbols[[time$time]], time$i), "$ and $", w$symbols[[time$difference]], "$")
  # (the data: a row for each time, unless there are fewer rows than times)
  last = if (is_number(time$last)) time$last$value else NA
  rows = function(st) { v = if (is.null(st$value)) NULL else literal_value(st$value); if (is.null(v)) NA else if (is.matrix(v)) nrow(v) else length(v) }
  data_names = setdiff(unlist(lapply(data, function(st) st$target$name)), "data")
  short = vapply(data, function(st) isTRUE(rows(st) < last + 1), logical(1))
  # (local_whittle reads the whole signal; a Gaussian factor names its data, which another file may hold)
  gaussian = c("linear_gaussian", "nonlinear_gaussian")
  factor_data = function(kinds) unlist(lapply(flat, function(st) if (identical(st$keyword, "factor") && call_of(st$value, kinds))
    listed_names(matched_arguments(st$value, switch(st$value[["function"]], linear_gaussian = c("data", "state", "matrix", "covariance"), nonlinear_gaussian = c("data", "function", "covariance"),
                                                    c("data", "spectrum", "estimate", "frequencies", "hop", "weight")), optional = c("estimate", "frequencies", "hop", "weight"))$data)))
  data_names = unique(c(data_names, factor_data(gaussian)))
  in_time = setdiff(data_names, c(unlist(lapply(data[short], function(st) st$target$name)), factor_data("local_whittle")))
  own = unlist(lapply(flat, function(st)
  {
    v = st$value
    if ((identical(st$keyword, "transition") && !call_of(v, "density")) || (identical(st$operator, "~") && is_sde_call(v))) listed_names(st$target)
    else if (identical(st$keyword, "factor") && call_of(v, "linear_gaussian")) listed_names(matched_arguments(v, c("data", "state", "matrix", "covariance"))$state)
  }))
  priors = unlist(lapply(flat, function(st) if (identical(st$keyword, "") && identical(st$operator, "~")) listed_names(st$target)))
  # (a variable of the model that is not data is part of the state)
  time$states = setdiff(unique(c(own, priors)), data_names)
  measured = Filter(function(st) identical(st$keyword, "") && identical(st$operator, "~") && !is_sde_call(st$value), flat)
  targets = setdiff(unique(unlist(lapply(measured, function(st) listed_names(st$target)))), time$states)
  timed = unique(c(time$states, in_time, targets, time$time))
  # (the nodes that read them, and those that read these)
  repeat
  {
    nodes = unlist(lapply(flat, function(st) if (identical(st$operator, "<-") && any(variables_read(st$value) %in% c(timed, time$index, time$difference))) listed_names(st$target)))
    if (all(nodes %in% timed)) break
    timed = unique(c(timed, nodes))
  }
  time$timed = timed
  w$many_columns = unlist(lapply(data, function(st) { v = if (is.null(st$value)) NULL else literal_value(st$value); if (is.matrix(v) && (ncol(v) > 1)) st$target$name }))
  time$rows = length(intersect(timed, data_names)) > 0
  time
}

# the index's range from first + after, "i = 1, ..., 4"
time_range <- function(w, after = 0)
{
  time = w$time
  untimed = w$timed
  w$timed = character(0)
  on.exit(w$timed <- untimed)
  range_tex(time$index, list(expression = "binary", operator = ":", left = list(expression = "number", value = time$first + after), right = time$last), w)
}

# evaluate code with the names of the model at one time: the states at `states`, the rest at i
at_time <- function(w, states, code, new = character(0), range = NULL)
{
  if (is.null(w$time))
    return(force(code))
  before = list(w$timed, w$range)
  on.exit({ w$timed <- before[[1]]; w$range <- before[[2]] })
  timed = structure(rep(w$time$i, length(w$time$timed)), names = w$time$timed)
  timed[setdiff(w$time$states, new)] = states
  w$timed = timed
  w$range = range
  force(code)
}

# the symbol of a name at the time in w$timed
timed_symbol <- function(name, w)
{
  symbol = w$symbols[[name]]
  if (!is.null(w$timed) && (name %in% names(w$timed))) with_subscript(symbol, w$timed[[name]]) else symbol
}
stacked_symbols <- function(names, w) column_tex(vapply(names, timed_symbol, character(1), w = w))

# x_{0}, ..., x_{4}, for the sentences
over_time <- function(name, w)
{
  symbol = w$symbols[[name]]
  if (is.null(w$time) || !(name %in% w$time$timed))
    return(symbol)
  last = tex(w$time$last, w)
  paste0(with_subscript(symbol, number_tex(w$time$first)), ", \\ldots, ", with_subscript(symbol, last))
}

time_text <- function(w, document)
{
  time = w$time
  i = time$i
  t = with_subscript(w$symbols[[time$time]], i)
  from = if (time$first == 0) i else bracketed(paste(i, "-", number_tex(time$first)))
  step = at_level(tex_part(time$step, w), 2)
  offset = if (is_number(time$step, 1)) (if (time$first == 0) i else paste(i, "-", number_tex(time$first))) else paste0(step, " \\, ", from)
  start = if (is_number(time$start, 0)) "" else paste0(tex(time$start, w), " + ")
  several = time$predictions != 1
  # (the length of a step matters to the functions of the file and to an equation that reads it)
  read = (length(w$given_functions) > 0) || (length(w$functions) > 0) || (time$difference %in% w$read) || (length(w$sde_state) > 0) || several || any(grepl("may also read", w$notes, fixed = TRUE))
  text = c(paste0("Here $", i, "$ indexes the times of the observations, $", t, " = ", start, offset, "$."),
           if (time$rows) paste0("The data at index $", i, "$ are row $", i, " + 1$ of each data variable (element $", i, " + 1$ of a vector)."),
           if (read) paste0("$", w$symbols[[time$difference]], " = ", if (several) paste0(tex(time$step, w), " / ", number_tex(time$predictions)) else tex(time$step, w), "$ is the time that one use of the transition takes."),
           if (several) paste0("The transition is made ", number_tex(time$predictions), " times in turn between one index and the next: the equation above for it is for each of these uses, with $", i, " - 1$ standing for the state before the use and $", i,
                               "$ for the state after it, and what is read at $", i, "$ is that of the next observation."),
           if (length(w$sde_state) > 0) paste0("$", paste(vapply(w$sde_state, function(n) with_subscript(w$symbols[[n]], i), character(1)), collapse = "$, $"), "$ ", if (length(w$sde_state) > 1) "are the values" else "is the value",
                                               " of the solution of the stochastic differential equation at time $", t, "$, which starts from the state at index ", number_tex(time$first), "."))
  document$paragraph(paste(text, collapse = " "))
}

# --- transitions -------------------------------------------------------------------

transition_statement <- function(st, w)
{
  if (is.null(w$time))
    not_described("the model has no time = ssm(...)")
  v = st$value
  if (!identical(v$expression, "call"))
    not_described("its right-hand side is not a transition of the language")
  f = v[["function"]]
  i = w$time$i
  own = listed_names(st$target)
  given = if (is.null(v$arguments[["given"]])) character(0) else listed_names(v$arguments[["given"]])
  before = paste(i, "- 1")
  target = with_subscript(w$symbols[[own[1]]], i)
  add = function(text) w$lines = c(w$lines, paste0(text, ", && ", time_range(w, 1)))
  at_time(w, before, new = given,
  {
    previous = stacked_symbols(own, w)
    if (f == "linear_gaussian")
    {
      a = matched_arguments(v, c("matrix", "covariance", "state", "given", "reads"), optional = c("state", "given", "reads"))
      state = stacked_symbols(if (is.null(a$state)) own else listed_names(a$state), w)
      add(paste0(target, " &\\sim ", normal_of(times_state(a$matrix, state, w), value_part(a$covariance, w, c("Q", "C", "V"))$tex, w)))
    }
    else if (f == "nonlinear_gaussian")
    {
      a = matched_arguments(v, c("function", "covariance", "given", "reads"), optional = c("given", "reads"))
      states = stacked_symbols(unique(c(w$time$states, given)), w)
      add(paste0(target, " &\\sim ", normal_of(value_part(a[["function"]], w, c("f", "g", "h", "m"), of = states)$tex, value_part(a$covariance, w, c("Q", "C", "V"))$tex, w)))
    }
    else if (f == "categorical")
    {
      P = value_part(matched_arguments(v, "matrix")$matrix, w, c("P", "Q", "T"))
      k = unused_symbol(c("k", "l", "m"), w); j = unused_symbol(c("j", "h", "n"), w)
      add(paste0("\\Pr", bracketed(paste0(target, " = ", k, " \\mid ", previous, " = ", j)), " &= ", if (P$level < 5) bracketed(P$tex) else P$tex, "_{", j, k, "}"))
    }
    else if (f == "density")
    {
      a = v$arguments
      unknown = setdiff(names(a), c("simulate", "log", "gradient", "second_gradient", "given"))
      if (is.null(names(a)) || length(unknown) > 0)
        not_described("this form of density(...) is not written out")
      whole = !(own[1] %in% w$time$states) # (named for itself, not for a variable: it moves the whole state)
      moved = if (whole) w$time$states else own
      if (length(moved) == 0)
        not_described("the variables of the state are not named in the model's statements")
      symbol = paste0("p_{", upright(own[1]), "}")
      new = column_tex(vapply(moved, function(n) with_subscript(w$symbols[[n]], i), character(1)))
      old = stacked_symbols(unique(c(w$time$states, given)), w)
      add(paste0(new, " &\\sim ", symbol, bracketed(paste0("\\cdot \\mid ", old))))
      made = c(if (!is.null(a$simulate)) paste0("a draw from it is made by ", w$code(source_text(a$simulate))), if (!is.null(a$log)) paste0("its log density is the value of ", w$code(source_text(a$log))))
      add_note(paste0("$", symbol, "$ is a distribution given by functions of the file, of the state before and of the parameters (they may also read ", w$time$readable, "): ", and_list(made), "."), w)
    }
    else if (f %in% c("norm_rw", "mvnorm_rw", "unif_rw", "mvunif_rw"))
    {
      # (the variable may be written first)
      keys = if (is.null(names(v$arguments))) rep("", length(v$arguments)) else names(v$arguments)
      first = which(keys == "")
      if ((length(first) > 0) && identical(v$arguments[[first[1]]]$name, own) && identical(v$arguments[[first[1]]]$namespace, ""))
        v$arguments = v$arguments[-first[1]]
      v$arguments = v$arguments[setdiff(seq_along(v$arguments), which(names(v$arguments) == "variable"))]
      if (f == "norm_rw")
      {
        a = matched_arguments(v, c("sd", "lower", "upper"), optional = c("lower", "upper"))
        variance = square_tex(a$sd, w)
        if (length(a) == 1)
        {
          add(paste0(target, " &\\sim ", normal_of(previous, paste0(variance, " \\, \\mathbf{I}"), w)))
          add_note("$\\mathbf{I}$ is an identity matrix (1 for a single number).", w)
        }
        else
        {
          bound = function(e, otherwise) if (is.null(e)) otherwise else tex(e, w)
          add(paste0(target, " &\\sim \\mathcal{N}_{\\left[", bound(a$lower, "-\\infty"), ", ", bound(a$upper, "\\infty"), "\\right]}", bracketed(paste0(previous, ", ", variance))))
          add_note(paste(model_distributions$tnorm[[3]], "The elements of a vector are drawn independently."), w)
        }
      }
      else if (f == "mvnorm_rw")
      {
        a = matched_arguments(v, c("cov", "scale"), optional = "scale")
        add(paste0(target, " &\\sim ", normal_of(previous, paste0(if (is.null(a$scale)) "" else paste0(at_level(tex_part(a$scale, w), 2), " \\, "), if (is.null(a$scale)) tex(a$cov, w) else at_level(tex_part(a$cov, w), 2)), w)))
      }
      else
      {
        h = tex_part(matched_arguments(v, "halfwidth")$halfwidth, w)
        add(paste0(target, " &\\sim \\mathrm{Uniform}", bracketed(paste0(previous, " - ", at_level(h, 2), ", ", previous, " + ", h$tex))))
        add_note(paste(model_distributions$unif[[3]], "The elements of a vector are drawn independently."), w)
      }
    }
    else
      not_described(paste0("the transition ", f, "(...) is not written out yet"))
  })
}

# --- Gaussian data models ------------------------------------------------------------

gaussian_data_statement <- function(st, w)
{
  v = st$value
  linear = v[["function"]] == "linear_gaussian"
  a = matched_arguments(v, if (linear) c("data", "state", "matrix", "covariance") else c("data", "function", "covariance"))
  y = listed_names(a$data)
  at_time(w, w$time$i, range = if (is.null(w$time)) NULL else time_range(w),
  {
    mean = if (linear) times_state(a$matrix, stacked_symbols(listed_names(a$state), w), w)
           else value_part(a[["function"]], w, c("h", "g", "f", "m"), of = if (is.null(w$time) || length(w$time$states) == 0) "\\cdot" else stacked_symbols(w$time$states, w))$tex
    # (outside a state-space model a function reads the parameters alone)
    if (is.null(w$time) || length(w$time$states) == 0)
      mean = sub("\\left(\\cdot\\right)", "", mean, fixed = TRUE)
    w$lines = c(w$lines, with_loops(paste0(stacked_symbols(y, w), " &\\sim ", normal_of(mean, value_part(a$covariance, w, c("R", "S", "V"))$tex, w)), list(), w))
  })
  w$read = unique(c(w$read, variables_read(a[["function"]]), variables_read(a$state), variables_read(a$matrix), variables_read(a$covariance)))
  w$random = unique(c(w$random, y))
  w$observed_by_factors = c(w$observed_by_factors, y)
}

# --- likelihoods that are not a formula of the file --------------------------------------

model_likelihoods = c("sbi", "pf", "kf", "enkf", "forward", "ssm", "bernoulli_factory", "pro", "local_whittle", "multifidelity")

# the text for one of them: what follows "f_{name}, a likelihood factor, "
likelihood_statement <- function(st, w)
{
  v = st$value
  symbol = factor_symbol(st$target$name)
  # (the letters that a text introduces are its own)
  letters_before = w$letters
  on.exit(w$letters <- letters_before)
  if (!is.null(w$time))
    symbol = with_subscript(symbol, w$time$i)
  text = switch(v[["function"]],
                sbi = simulated_likelihood(v, symbol, w),
                bernoulli_factory = coin_likelihood(v, symbol, w),
                pro = copies_likelihood(v, symbol, w),
                local_whittle = local_whittle_likelihood(v, symbol, w),
                multifidelity = multifidelity_likelihood(v, st$target$name, w),
                filter_likelihood(v, w))
  if (v[["function"]] == "pro")
    w$copies$name = st$target$name
  w$functions = c(w$functions, list(list(kind = st$keyword, name = st$target$name, symbol = symbol, source = source_text(v), text = text)))
}

# multifidelity(low = ..., high = ..., continuation = ..., scale = s): the expectation of the high level's value
multifidelity_likelihood <- function(v, name, w)
{
  a = matched_arguments(v, c("low", "high", "continuation", "scale", "common_seeds"), optional = c("scale", "common_seeds"))
  symbols = c(factor_symbol(paste0(name, "_low")), factor_symbol(paste0(name, "_high")))
  level = function(e, symbol)
    if (call_of(e, "sbi")) simulated_likelihood(e, symbol, w)
    else if (call_of(e, c("pf", "kf", "enkf", "forward"))) filter_likelihood(e, w)
    else
    {
      f = if (call_of(e, "density")) (if (!is.null(e$arguments[["log"]])) e$arguments[["log"]] else if (is.null(names(e$arguments)) || (names(e$arguments)[1] == "")) e$arguments[[1]]) else e
      if (is.null(f) || !(f$expression %in% c("name", "call")) || (f$namespace %in% c("", "ilike")))
        not_described("one of its levels is not a likelihood of the language")
      paste0("$\\exp$ of the value of ", w$code(source_text(f)), " at the parameters and the data.")
    }
  low = level(a$low, symbols[1])
  high = level(a$high, symbols[2])
  paste0("the likelihood $", symbols[2], "$ below, which is expensive, estimated with the help of a cheaper one, $", symbols[1], "$", if (is.null(a$scale)) "" else paste0(" (multiplied by $", tex(a$scale, w), "$)"),
         ": the cheaper one is found at every point, and the expensive one only at some of them, chosen at random, so that the expected value of the estimate is that of $", symbols[2], "$. $", symbols[1], "$ is ", low, " $", symbols[2], "$ is ", high)
}

# x ~ unnormalised(log = cpp::f, ...), or with the statements of a block
unnormalised_statement <- function(st, loops, w)
{
  if (length(loops) > 0)
    not_described("it is in a loop")
  a = matched_arguments(st$value, c("log", "given", "simulate", "normaliser", "gradient", "base", "n", "replicates", "likelihood"),
                        optional = c("log", "given", "simulate", "normaliser", "gradient", "base", "n", "replicates", "likelihood"))
  name = st$target$name
  x = w$symbols[[name]]
  # (what the block says, and not the rest of the model)
  body = list(lines = character(0), terms = character(0), given = character(0))
  visit = function(statements, loops)
    for (s in statements)
    {
      if (!is.null(s$body) && !is.null(s$index))
      {
        visit(s$body, c(loops, list(list(index = s$index, range = s$range))))
        next
      }
      if (identical(s$keyword, "move"))
        next
      if (!(s$operator %in% c("~", "+=")) || !(s$keyword %in% c("", "factor")))
        not_described("its block has a statement that is not written out yet")
      read = setdiff(variables_read(s$value), vapply(loops, function(l) l$index, character(1)))
      body$given <<- unique(c(body$given, read))
      if (s$operator == "~") body$lines <<- c(body$lines, tilde_line(s, loops, w))
      else body$terms <<- c(body$terms, term_of_factor(s, loops, w)$tex)
    }
  visit(st$body, list())
  given = if (is.null(a$given)) intersect(body$given, c(w$random, w$read)) else listed_names(a$given)
  given = setdiff(given, c(name, names(w$observed)))
  w$read = unique(c(w$read, setdiff(body$given, name), given))
  depends = if (length(given) == 0) "" else bracketed(paste(vapply(given, function(v) w$symbols[[v]], character(1)), collapse = ", "))
  u = unused_symbol(c("u", "V", "\\mathcal{V}"), w)
  Z = unused_symbol(c("Z", "\\mathcal{Z}"), w)
  p0 = unused_symbol(c("p_{0}", "q_{0}"), w)
  base = (length(body$lines) > 0) || !is.null(a$base)
  value = c(body$terms, if (!is.null(a$log)) paste0("\\mathrm{", gsub("_", "\\_", sub("^.*::", "", source_text(a$log)), fixed = TRUE), "}\\left(", x, "\\right)"))
  each = !is.null(a$replicates)
  one = if (each) paste0(x, "_{r}") else x
  if (each)
    value = gsub(paste0("\\left(", x, "\\right)"), paste0("\\left(", one, "\\right)"), value, fixed = TRUE)
  w$lines = c(w$lines,
    paste0("p\\left(", one, if (nzchar(depends)) sub("\\left(", " \\mid ", depends, fixed = TRUE) else "\\right)", " &= \\frac{1}{", Z, depends, "} \\, ", if (base) paste0(p0, bracketed(one), " \\, ") else "", "e^{", u, bracketed(one), "}", if (each) paste0(", && r = 1, \\ldots, ", tex(a$replicates, w)) else ""),
    paste0(u, bracketed(one), " &= ", if (length(value) == 0) "0" else paste(ifelse(seq_along(value) > 1 & !startsWith(value, "-"), paste("+", value), value), collapse = " ")),
    if (length(body$lines) > 0) sub(" &\\sim ", paste0(" &\\overset{", p0, "}{\\sim} "), body$lines, fixed = TRUE)
    else if (base) paste0(x, "_{i} &\\overset{", p0, "}{\\sim} ", distribution_tex(a$base, w), if (is.null(a$n)) "" else paste0(", && i = 1, \\ldots, ", tex(a$n, w))))
  w$notes = unique(c(w$notes, paste0("The distribution of $", x, "$ is known only up to its normalising constant $", Z, depends, "$.",
    if (base) paste0(" $", p0, "$ is the distribution of $", x, "$ given by the lines marked with it, before it is changed by $", u, "$.") else "",
    if (nzchar(depends)) paste0(" $", u, "$ depends on $", sub("^\\\\left\\((.*)\\\\right\\)$", "\\1", depends), "$ too.") else "",
    if (!is.null(a$log)) paste0(" $\\mathrm{", gsub("_", "\\_", sub("^.*::", "", source_text(a$log)), fixed = TRUE), "}$ is the function ", w$code(source_text(a$log)), " of the file, which may read the parameters and the data.") else "",
    if (each) paste0(" Each of the $", tex(a$replicates, w), "$ rows $", one, "$ of $", x, "$ is independent, with this distribution.") else "",
    if (is.null(a$normaliser)) "" else paste0(" The constant is estimated: ", w$code(paste("normaliser =", source_text(a$normaliser))), "."),
    if (is.null(a$likelihood)) "" else paste0(" ", field_likelihood_text(st$value, name, x, w)))))
  w$random = unique(c(w$random, name))
}

# likelihood = abc(...) | sl(...) of ising, potts and unnormalised: what the engine makes of it (draw_method() and
# sbi_likelihood_factor() of the lowering), from the call as it is written; block: the distribution is a block of statements
field_likelihood_settings <- function(call, block = FALSE)
{
  f = call[["function"]]
  a = call$arguments
  method = a$likelihood
  if (!call_of(method, c("abc", "sl")))
    not_described(paste("it has likelihood =", source_text(method)))
  b = matched_arguments(method, c("points", "tolerance", "kernel", "tolerance_variable", "scale", "simulate", "summary"), optional = c("points", "tolerance", "kernel", "tolerance_variable", "scale", "simulate", "summary"))
  own = a$simulate
  # exact where the distribution has an exact draw, else sweeps (100 unless a number is given)
  exact = if (f == "ising") TRUE else call_of(own, "exact")
  # (simulate = sweeps(m), or sweeps(cpp::f, m) in the statement: the last argument, if it is a number)
  sweeps_of = function(e) { n = if (call_of(e, "sweeps")) Filter(function(x) identical(x$expression, "number"), e$arguments); if (length(n) > 0) n[[length(n)]]$value else NULL }
  number = sweeps_of(own)
  if (!is.null(b$simulate))
  {
    exact = !call_of(b$simulate, "sweeps")
    if (!exact) number = sweeps_of(b$simulate)
  }
  functions = if (is.null(own)) list() else Filter(function(x) !identical(x$expression, "number"), own$arguments)
  list(abc = method[["function"]] == "abc", points = b$points, tolerance = b$tolerance, gaussian = identical(b$kernel$name, "gaussian"), variable = b$tolerance_variable$name, scale = b$scale, summary = b$summary,
       exact = exact, sweeps = if (is.null(number)) 100 else number, by = if (length(functions) > 0) functions[[1]], block = block, built_in = f != "unnormalised", replicates = !is.null(a$replicates))
}
# how its simulations are made, and what their summary is; code: how a name of the file is set
field_simulation_text <- function(s, code)
  paste0(if (s$exact) (if (is.null(s$by)) "an exact draw, by coupling from the past" else paste0("a draw made by ", code(source_text(s$by)))) else
           paste0("the result of $", number_tex(s$sweeps), "$ ", if (s$sweeps == 1) "sweep" else "sweeps", if (s$block && isTRUE(s$own_moves)) " by the moves of its block, starting from a draw by the block's own distributions" else if (s$block) ", each of which draws every element in turn from its distribution given the others, starting from a draw by the block's own distributions" else if (is.null(s$by)) ", each of which draws every element in turn from its distribution given the others, starting from independent elements with equal probabilities" else paste0(" by ", code(source_text(s$by)))))
field_summary_text <- function(s, code)
  paste0(if (!is.null(s$summary)) paste0("the value of ", code(source_text(s$summary))) else if (s$built_in) "what $\\beta$ multiplies in the logarithm of the density, a single number" else "what each of the parameters of the constant multiplies in the logarithm of the density, which has to be linear in them",
         if (s$replicates) ", summed over the replicates" else "")

field_likelihood_text <- function(call, name, x, w)
{
  s = field_likelihood_settings(call, block = (call[["function"]] == "unnormalised") && is.null(call$arguments$log))
  S = unused_symbol(c("S", "T", "\\mathcal{S}"), w)
  N = if (is.null(s$points)) "100" else tex(s$points, w)
  drawn = paste0(x, "^{*}")
  start = paste0("This probability is not used as it is: an approximate likelihood takes its place, from simulations. Let $", S, "\\left(", x, "\\right)$ be ", field_summary_text(s, w$code), ", and let $", drawn, "$ have the same distribution as $", x, "$ (", field_simulation_text(s, w$code), if (s$exact) "" else ", so approximately", "). ")
  if (!s$abc)
  {
    add_note(normal_note, w)
    return(paste0(start, "The likelihood is the density at $", S, "\\left(", x, "\\right)$ of $\\mathcal{N}(m, C)$ (synthetic likelihood), with $m$ and $C$ the mean and the covariance matrix of $", S, "\\left(", drawn, "\\right)$, in place of which the sample mean and covariance matrix of $", N, "$ simulations are used."))
  }
  # (the tolerance is a parameter that a sequence may change: x_epsilon, or the name given)
  variable = if (is.null(s$variable)) paste0(name, "_epsilon") else s$variable
  e = if (variable %in% names(w$symbols)) w$symbols[[variable]] else "\\epsilon"
  scaled = !is.null(s$scale)
  gap = paste0(if (scaled) "\\frac{" else "", S, "_{l}\\left(", drawn, "\\right) - ", S, "_{l}\\left(", x, "\\right)", if (scaled) "}{\\sigma_{l}}" else "")
  paste0(start, "The likelihood is the expectation of $K$ over $", drawn, "$ (approximate Bayesian computation), where ",
         if (s$gaussian) paste0("$K$ is the product over $l$ of the normal densities with standard deviation $", e, if (scaled) " \\, \\sigma_{l}" else "", "$ and mean 0 at $", S, "_{l}\\left(", drawn, "\\right) - ", S, "_{l}\\left(", x, "\\right)$")
         else paste0("$K = 1 / V$ if $\\sqrt{\\sum_{l} \\left(", gap, "\\right)^{2}} \\le ", e, "$ and $K = 0$ otherwise, with $V$ the volume of the set where it is not 0"),
         ". The tolerance is $", e, " = ", tex(s$tolerance, w), "$ (", w$code(variable), ") unless the algorithm changes it", if (scaled) paste0(", and the scales are $\\sigma = ", tex(s$scale, w), "$") else "", ". It is estimated by the average of $K$ over $", N, "$ simulations.")
}

filter_likelihood <- function(v, w)
{
  f = v[["function"]]
  given = v$arguments
  keys = if (is.null(names(given))) rep("", length(given)) else names(given)
  model = c(given[keys == "model"], given[keys == ""])
  if ((length(model) == 0) || is.null(model[[1]]$name))
    not_described("the model it is for is not named")
  name = w$code(model[[1]]$name)
  path = if (is.null(given[["path"]])) NULL else listed_names(given[["path"]])
  marginal = paste0("the density of the data under the model ", name, " (imported, and written below) given the parameters, with that model's states integrated out")
  if (f == "ssm")
  {
    w$random = unique(c(w$random, path))
    w$factor_variables = unique(c(w$factor_variables, path))
    return(paste0("the density under the model ", name, " (imported, and written below) of its states and data together, given the parameters. The states are unknowns of this model: $", w$symbols[[path]], "$ has a row for each time."))
  }
  paste0(switch(f,
                pf = paste0(marginal, ". It is estimated, without bias, by a particle filter."),
                kf = paste0(marginal, ". It is computed exactly by the Kalman filter."),
                forward = paste0(marginal, ". The states have finitely many values, and it is the sum over all their paths, computed exactly by the forward algorithm."),
                enkf = paste0("an approximation, by an ensemble Kalman filter, of ", marginal, ".")),
         if (is.null(path)) "" else paste0(" $", w$symbols[[path]], "$ is the path of those states: given the data and the parameters it has its distribution under ", name, if (f == "enkf") ", as the filter approximates it" else "", "."))
}

# a number, or an expression, of a method's setting
setting_tex <- function(e, w, default = NULL) if (is.null(e)) default else tex(e, w)

# "simulated by ...", or a generator applied to noise
simulator_text <- function(a, w)
{
  if (!is.null(a$generator) || !is.null(a$noise))
  {
    h = if (is.null(a$generator)) a$forecast else a$generator
    noise = if (call_of(a$noise, "normal")) paste(tex(a$noise$arguments[[1]], w), "independent standard normal variables", if (!is.null(a$covariates) || !is.null(a$forecast)) "for each row" else "") else paste("the noise drawn by", w$code(source_text(a$noise)))
    return(paste0("the value of ", w$code(source_text(h)), " at the parameters and ", trimws(noise)))
  }
  f = if (is.null(a$simulate)) a$forecast else a$simulate
  if (is.null(f))
    not_described("it has no simulator")
  paste0("a draw made by ", w$code(source_text(f)), " at the parameters")
}

simulated_likelihood <- function(v, symbol, w, coin = FALSE)
{
  a = matched_arguments(v, c("method", "simulate", "data", "summaries", "summaries_gradient", "rate", "generator", "noise", "gradient", "forecast", "from", "debias", "seeds", "random_numbers", "covariates", "rows"),
                        optional = c("method", "simulate", "summaries", "summaries_gradient", "rate", "generator", "noise", "gradient", "forecast", "from", "debias", "seeds", "random_numbers", "covariates", "rows"))
  if (is.null(w$time) == FALSE)
    not_described("it is in a state-space model")
  data = listed_names(a$data)
  w$observed_by_factors = c(w$observed_by_factors, data)
  shown = paste0("$", vapply(data, function(n) w$symbols[[n]], character(1)), "$")
  simulator = simulator_text(a, w)
  if (is.null(a$method))
    return(paste0("the density of ", and_list(shown), if (is.null(a$summaries)) "" else paste0(", computed from the data by ", w$code(source_text(a$summaries)), ","), " when it is ", simulator, ". It is known only through these simulations; no approximation of it is named in the file."))
  method = a$method
  if (!identical(method$expression, "call"))
    not_described("its method is not a call")
  f = method[["function"]]
  with_covariates = if (is.null(a$covariates)) "" else paste0(", with the observed ", and_list(paste0("$", vapply(listed_names(a$covariates), function(n) w$symbols[[n]], character(1)), "$")))
  if (f %in% c("energy_score", "kernel_score", "mmd"))
    return(scoring_rule_likelihood(method, a, shown, simulator, with_covariates, symbol, w))
  s = unused_symbol(c("s", "D", "\\mathcal{S}"), w)
  z = paste0(s, "^{*}")
  opening = paste0("Let $", s, "$ be ", if (is.null(a$summaries)) paste0("the data ", and_list(shown)) else paste0("the summaries ", and_list(shown), " that ", w$code(source_text(a$summaries)), " gives for the data"),
                   ", and $", z, "$ the same for ", simulator, with_covariates, ".")
  common = c("store_output", "parallel", "grain_size")
  if (f == "sl")
  {
    b = matched_arguments(method, c("number_of_points", "unbiased", common), optional = c("unbiased", common))
    unbiased = !is.null(b$unbiased) && (tolower(source_text(b$unbiased)) == "true")
    add_note(normal_note, w)
    return(paste0("a synthetic likelihood. ", opening, " $", symbol, "$ is the density at $", s, "$ of $\\mathcal{N}(m, C)$, with $m$ and $C$ the mean and the covariance matrix of $", z, "$, which are functions of the parameters. ",
                  "It is estimated from $", tex(b$number_of_points, w), "$ simulations, ", if (unbiased) paste0("by an estimator of the normal density that has no bias if $", z, "$ is normal.") else "whose sample mean and covariance matrix take the place of $m$ and $C$."))
  }
  kernels = c("euclidean_uniform_abc", "lp_uniform_abc", "gaussian_abc", "wasserstein_abc", "mmd_abc")
  if (!(f %in% kernels))
    not_described(paste0("the method ", f, "(...) is not written out yet"))
  formal = c("number_of_points", "tolerance_variable", "tolerance",
             switch(f, lp_uniform_abc = "p", wasserstein_abc = c("p", "method", "lags", "curve", "kernel"), mmd_abc = c("bandwidth", "lags", "kernel"), character(0)), common, if (!(f %in% kernels[4:5])) c("scale_variable", "scale"))
  if (f == "euclidean_uniform_abc" || f == "gaussian_abc")
    formal = c("number_of_points", "tolerance_variable", "tolerance", "store_output", "scale_variable", "scale", "parallel", "grain_size")
  if (f == "lp_uniform_abc")
    formal = c("number_of_points", "tolerance_variable", "tolerance", "p", "store_output", "scale_variable", "scale", "parallel", "grain_size")
  b = matched_arguments(method, formal, optional = setdiff(formal, c("number_of_points", "tolerance_variable", "tolerance", if (f == "lp_uniform_abc") "p")))
  e = w$symbols[[b$tolerance_variable$name]]
  M = tex(b$number_of_points, w)
  scaled = !is.null(b$scale)
  difference = if (scaled) paste0("(", z, "_{l} - ", s, "_{l}) / \\sigma_{l}") else paste0(z, "_{l} - ", s, "_{l}")
  scale_text = if (scaled) paste0(" The scales are $\\sigma = ", tex(b$scale, w), "$.") else ""
  tail = paste0(" The tolerance is $", e, " = ", tex(b$tolerance, w), "$ (", w$code(b$tolerance_variable$name), ") unless the algorithm changes it.", scale_text,
                if (coin) " It is not evaluated: each simulation gives one flip of a coin, which is heads with probability $K$ divided by its largest value."
                else paste0(" It is estimated by the average of $K$ over $", M, "$ simulation", if (M == "1") "" else "s", "."))
  head = paste0("an approximate Bayesian computation (ABC) likelihood. ", opening, " $", symbol, "$ is the expectation of $K$ over $", z, "$, where ")
  if (f == "gaussian_abc")
  {
    add_note(normal_note, w)
    return(paste0(head, "$K$ is the density at $", s, "$ of $\\mathcal{N}(", z, ", ", e, "^{2} \\, ", if (scaled) "\\operatorname{diag}(\\sigma^{2})" else "\\mathbf{I}", ")$", if (scaled) "." else ", with $\\mathbf{I}$ an identity matrix.", tail))
  }
  if (f %in% c("euclidean_uniform_abc", "lp_uniform_abc"))
  {
    p = if (f == "lp_uniform_abc") tex(b$p, w) else "2"
    distance = if (p == "2") paste0("\\sqrt{\\sum_{l} \\left(", difference, "\\right)^{2}}") else if (p == "1") paste0("\\sum_{l} \\left|", difference, "\\right|") else paste0("\\left(\\sum_{l} \\left|", difference, "\\right|^{", p, "}\\right)^{1 / ", p, "}")
    return(paste0(head, "$K = 1 / V$ if $", distance, " \\le ", e, "$ and $K = 0$ otherwise, with $V$ the volume of the set of $", s, "$ for which it is not 0.", tail))
  }
  # whole data sets, compared as sets of rows
  gaussian = !is.null(b$kernel) && (source_text(b$kernel) == "gaussian")
  rows = if (is.null(b$lags)) "rows" else paste0("rows, each joined with the rows ", and_list(setdiff(vapply(b$lags$elements, tex, character(1), w = w), "0")), " places before it")
  distance = if (f == "mmd_abc") paste0("the maximum mean discrepancy between their ", rows, ", with the kernel $\\exp(-\\|u - v\\|^{2} / (2 h^{2}))$ and $h$ ", if (is.null(b$bandwidth)) "the median distance between two rows of the data" else paste0("$= ", tex(b$bandwidth, w), "$"))
             else
             {
               p = setting_tex(b$p, w, "1")
               how = if (is.null(b$method)) "exact" else source_text(b$method)
               paste0("the Wasserstein distance of order $", p, "$ between their ", rows, if (is.null(b$curve)) "" else paste0(" (pairing times $t$ and $t'$ costs $", at_level(tex_part(b$curve, w), 2), " \\, |t - t'|$ more)"),
                      if (how %in% c("exact", "sort")) "" else paste0(", as approximated by ", w$code(paste("method =", how)), ", which need not find the best pairing of the rows"))
             }
  paste0(head, if (gaussian) paste0("$K = \\exp(-\\rho^{2} / (2 \\, ", e, "^{2}))$") else paste0("$K = 1$ if $\\rho \\le ", e, "$ and $K = 0$ otherwise"), ", with $\\rho$ the distance between $", s, "$ and $", z, "$: ", distance, ". $K$ is not divided by its integral.", tail)
}

scoring_rule_likelihood <- function(method, a, shown, simulator, with_covariates, symbol, w)
{
  f = method[["function"]]
  formal = c("number_of_points", switch(f, energy_score = "beta", kernel_score = "bandwidth", mmd = c("bandwidth", "statistic")), "store_output", "parallel", "grain_size")
  b = matched_arguments(method, formal, optional = setdiff(formal, c("number_of_points", if (f != "energy_score") "bandwidth")))
  M = tex(b$number_of_points, w)
  rate = if (is.null(a$rate) || is_number(a$rate, 1)) "" else paste0(at_level(tex_part(a$rate, w), 2), " \\, ")
  y = unused_symbol(c("y", "o", "v"), w); z = unused_symbol(c("z", "u", "q"), w); l = unused_symbol(c("l", "r", "m"), w)
  by_row = !is.null(a$forecast)
  rows = if (!is.null(a$rows)) paste0("the rows listed in $", w$symbols[[listed_names(a$rows)]], "$") else if (!is.null(a$from)) paste0("the rows from $", tex(a$from, w), "$ on") else "the rows"
  opening = paste0("Let $", y, "_{", l, "}$ be row $", l, "$ of ", if (is.null(a$summaries)) paste0("the data ", and_list(shown)) else paste0("the summaries ", and_list(shown), " that ", w$code(source_text(a$summaries)), " gives for the data"),
                   ", and $", z, "$ and $", z, "'$ two independent ", if (by_row) "forecasts of it, each " else "simulations of it, each ", simulator, with_covariates, if (by_row) " and the rows before it" else "", ".")
  sum = paste0("\\sum_{", l, "}")
  one = paste0(y, "_{", l, "}")
  beta = setting_tex(b$beta, w, "1")
  power = if (beta == "1") "" else paste0("^{", beta, "}")
  k = function(u, v) paste0("k(", u, ", ", v, ")")
  kernel = if (f == "energy_score") "" else paste0(" Here $k(u, v) = \\exp(-\\|u - v\\|^{2} / (2 h^{2}))$ with $h = ", tex(b$bandwidth, w), "$.")
  biased = (f == "mmd") && !is.null(b$statistic) && (source_text(b$statistic) == "v")
  if (biased)
    not_described("its statistic is v")
  loss = switch(f,
                energy_score = paste0(sum, " \\left(2 \\, E\\|", z, " - ", one, "\\|", power, " - E\\|", z, " - ", z, "'\\|", power, "\\right)"),
                kernel_score = paste0(sum, " \\left(E ", k(z, paste0(z, "'")), " - 2 \\, E ", k(z, one), "\\right)"),
                mmd = paste0("n \\left(E ", k(z, paste0(z, "'")), " + \\frac{1}{n (n - 1)} \\sum_{", l, " \\ne ", l, "'} ", k(one, paste0(y, "_{", l, "'}")), " - \\frac{2}{n} ", sum, " E ", k(z, one), "\\right)"))
  if (f == "mmd") kernel = paste0(kernel, " $n$ is the number of rows.")
  paste0("a loss in place of a log-likelihood, ", switch(f, energy_score = "the energy score", kernel_score = "the kernel score", mmd = "the squared maximum mean discrepancy"), ". ", opening,
         " $\\log ", symbol, " = -", rate, loss, "$, the sum being over ", rows, ".", kernel,
         " The expectations are estimated from $", M, "$ simulations", if (by_row) " of each row" else "", if (is.null(a$debias)) "." else paste0(", and $", symbol, "$ itself without bias, as ", w$code(paste("debias =", source_text(a$debias))), " says."))
}

coin_likelihood <- function(v, symbol, w)
{
  given = v$arguments
  if ((length(given) == 1) && call_of(given[[1]], "sbi"))
    return(simulated_likelihood(given[[1]], symbol, w, coin = TRUE))
  a = matched_arguments(v, c("flip", "log_bound", "bound", "points"), optional = c("bound", "points"))
  lower = !is.null(a$bound) && (source_text(a$bound) == "lower")
  paste0("which is not evaluated but known through a coin. $", symbol, " = ", if (lower) "b / p" else "b \\, p", "$, where $p$ is the probability, given the parameters, that ", w$code(source_text(a$flip)), " gives heads (true), and $\\log b$ is the value of ", w$code(source_text(a$log_bound)),
         ", so that $b$ is ", if (lower) "a lower" else "an upper", " bound of $", symbol, "$.", if (is.null(a$points)) "" else paste0(" It is estimated, without bias, from $", tex(a$points, w), "$ draws of the coin."))
}

copies_likelihood <- function(v, symbol, w)
{
  a = matched_arguments(v, c("factor", "copies", "rate"), optional = "rate")
  inner = listed_names(a$factor)
  m = tex(a$copies, w)
  rate = if (is.null(a$rate)) a$copies else a$rate
  j = unused_symbol(c("j", "k", "c"), w)
  power = if (is_number(rate, 1)) "" else paste0("^{", tex(rate, w), "}")
  # (what is scored: the densities of a variable of the model, or a factor with a scoring rule; known once all the statements are read)
  w$copies = list(inner = inner, m = m, text = function(terms)
    if (terms) paste0("$", symbol, " = \\prod_{l} \\left(\\frac{1}{", m, "} \\sum_{", j, " = 1}^{", m, "} p_{l, ", j, "}\\right)", power, "$, with $p_{l, ", j, "}$ the density above of the $l$th observation of $", w$symbols[[inner]], "$ at copy $", j, "$ of the parameters.")
    else paste0("$\\log ", symbol, "$ is ", if (power == "") "" else paste0("$", tex(rate, w), "$ times "), "$\\log ", factor_symbol(inner), "$ with the simulations made from the mixture: each at a copy of the parameters, the copies having equal weights."))
  paste0("which takes the place of $", if (inner %in% names(w$symbols)) w$symbols[[inner]] else factor_symbol(inner), "$ and scores a mixture over $", m, "$ copies of the parameters. ",
         "Every unknown above stands for $", m, "$ copies of it, independent a priori, each with the prior above.")
}

# --- spectra --------------------------------------------------------------------------

spectral_densities = c("ar_spectrum", "arma_spectrum", "sde_spectrum", "lorentzian")

# the symbol of a spectral density with its arguments, explained in the notation
spectrum_tex <- function(e, w)
{
  if (is_foreign(e))
    return(value_part(e, w, c("f", "g"))$tex)
  if (!call_of(e, spectral_densities))
    return(tex(e, w))
  f = e[["function"]]
  formal = switch(f, ar_spectrum = c("phi", "s2"), arma_spectrum = c("phi", "theta", "s2"), sde_spectrum = c("linear", "diffusion", "observe", "noise", "time_step"), lorentzian = c("a", "mu", "v", "c"))
  a = matched_arguments(e, formal, optional = switch(f, sde_spectrum = c("noise", "time_step"), lorentzian = "c", character(0)))
  if (f == "sde_spectrum")
  {
    if (is.null(a$noise)) a$noise = list(expression = "number", value = 0)
    if (is.null(a$time_step)) a$time_step = list(expression = "number", value = 1)
  }
  parts = vapply(a[intersect(formal, names(a))], function(x) value_part(x, w, c("A", "B", "C"))$tex, character(1))
  name = switch(f, ar_spectrum = "\\mathrm{AR}", arma_spectrum = "\\mathrm{ARMA}", sde_spectrum = "\\mathrm{SDE}", lorentzian = "\\mathrm{L}")
  add_note(switch(f,
                  ar_spectrum = "$f_{\\mathrm{AR}}(\\phi, v)$ is the spectral density of $y_{t} = \\sum_{j} \\phi_{j} y_{t - j} + e_{t}$, with $e_{t}$ of variance $v$: $f(\\omega) = \\frac{v}{2 \\pi} \\left|1 - \\sum_{j} \\phi_{j} e^{-i j \\omega}\\right|^{-2}$ (in it $\\pi$ is the number and $i$ the imaginary unit).",
                  arma_spectrum = "$f_{\\mathrm{ARMA}}(\\phi, \\theta, v)$ is the spectral density of $y_{t} = \\sum_{j} \\phi_{j} y_{t - j} + e_{t} + \\sum_{j} \\theta_{j} e_{t - j}$, with $e_{t}$ of variance $v$: $f(\\omega) = \\frac{v}{2 \\pi} \\left|1 + \\sum_{j} \\theta_{j} e^{-i j \\omega}\\right|^{2} \\left|1 - \\sum_{j} \\phi_{j} e^{-i j \\omega}\\right|^{-2}$ (in it $\\pi$ is the number and $i$ the imaginary unit).",
                  sde_spectrum = "$f_{\\mathrm{SDE}}(A, \\Sigma, H, R, \\delta)$ is the spectral density of $H x(l \\delta) + e_{l}$, $l = 1, 2, \\ldots$, where $\\mathrm{d}x = A x \\, \\mathrm{d}t + \\Sigma \\, \\mathrm{d}W$ is stationary, $W$ is a Brownian motion and the $e_{l}$ are independent $\\mathcal{N}(0, R)$.",
                  lorentzian = "$f_{\\mathrm{L}}(a, \\mu, v, c)$ is the spectral density $f(\\omega) = c + \\sum_{j} \\frac{a_{j}}{1 + (\\omega - \\mu_{j})^{2} / v_{j}}$ ($c$ is 0 if it is not given)."), w)
  paste0("f_{", name, "}", bracketed(paste(parts, collapse = ", ")))
}

# y ~ whittle(spectrum, mean = mu) for a series y (whittle(f, w) for ordinates is in model_distributions)
whittle_series_tex <- function(call, w)
{
  a = matched_arguments(call, c("spectrum", "mean"), optional = "mean")
  add_note(paste0("$y \\sim \\mathrm{Whittle}(f)$, for a series $y$ of $n$ values and a spectral density $f$, is the Whittle likelihood: the log density is taken to be $-\\frac{n}{2} \\log 2 \\pi - \\sum_{k = 1}^{\\lfloor n / 2 \\rfloor} c_{k} \\left(\\log 2 \\pi f(\\omega_{k}) + I_{k} / f(\\omega_{k})\\right)$, with $\\omega_{k} = 2 \\pi k / n$, ",
                  "$I_{k} = \\left|\\sum_{t} y_{t} e^{-i \\omega_{k} t}\\right|^{2} / (2 \\pi n)$, and $c_{k} = 1$, but $1 / 2$ at $k = n / 2$ ($\\pi$ is the number and $i$ the imaginary unit). For several series $f$ and $I_{k}$ are matrices, and the term is $\\log \\det 2 \\pi f(\\omega_{k}) + \\operatorname{tr}(f(\\omega_{k})^{-1} I_{k})$, with $n$ times the number of series in place of $n$ in the first term.",
                  if (is.null(a$mean)) "" else " $\\mathrm{Whittle}(f, m)$ is for a series with mean $m$: it has the term $k = 0$ too, with $c_{0} = 1 / 2$ and $I_{0} = n (\\bar{y} - m)^{2} / (2 \\pi)$, $\\bar{y}$ the average of $y$."), w)
  paste0("\\mathrm{Whittle}", bracketed(paste(c(spectrum_tex(a$spectrum, w), if (!is.null(a$mean)) tex(a$mean, w)), collapse = ", ")))
}

local_whittle_likelihood <- function(v, symbol, w)
{
  if (is.null(w$time))
    not_described("the model has no time = ssm(...)")
  a = matched_arguments(v, c("data", "spectrum", "estimate", "frequencies", "hop", "weight"), optional = c("estimate", "frequencies", "hop", "weight"))
  M = setting_tex(a$frequencies, w, "64")
  y = listed_names(a$data)
  w$observed_by_factors = c(w$observed_by_factors, y)
  f = at_time(w, w$time$i, spectrum_tex(a$spectrum, w))
  weight = if (is.null(a$weight)) "\\frac{1}{2}" else at_level(tex_part(a$weight, w), 2)
  hop = setting_tex(a$hop, w, "1")
  i = w$time$i
  if (y %in% w$many_columns)
    not_described("its signal has several columns")
  name = w$symbols[[y]]
  samples = if (hop == "1") "" else paste0(hop, " \\, ")
  estimate = if (is.null(a$estimate)) list(expression = "call", "function" = "recursive", namespace = "", arguments = list()) else a$estimate
  if (call_of(estimate, "recursive"))
  {
    b = matched_arguments(estimate, c("forgetting", "lag_window"), optional = c("forgetting", "lag_window"))
    rho = setting_tex(b$forgetting, w, "0.97"); nu = setting_tex(b$lag_window, w, "0.97")
    how = paste0("$\\hat{I}_{", i, "}(\\omega) = \\max\\{0, (S + 2 \\operatorname{Re} A) / (2 \\pi)\\}$ after the first $", samples, "(", i, " + 1)$ values of the signal $", name, "$. It is found by going through them: at the first, $m = ", with_subscript(name, "1"),
                 "$ and $S = A = B = 0$; at each later value $", with_subscript(name, "l"), "$, in this order, $m \\leftarrow (1 - \\rho) ", with_subscript(name, "l"), " + \\rho m$, $e = ", with_subscript(name, "l"), " - m$, $S \\leftarrow (1 - \\rho) e^{2} + \\rho S$, ",
                 "$A \\leftarrow (1 - \\rho) e B + \\rho A$ and $B \\leftarrow \\nu e^{-\\mathrm{i} \\omega} (e + B)$, with $\\rho = ", rho, "$, $\\nu = ", nu, "$ and $\\mathrm{i}$ the imaginary unit ($A$ and $B$ are complex, one for each $\\omega_{k}$).")
  }
  else if (call_of(estimate, "short_time"))
  {
    b = matched_arguments(estimate, c("window", "taper"), optional = "taper")
    L = tex(b$window, w)
    taper = if (is.null(b$taper)) "hann" else source_text(b$taper)
    if (!(taper %in% c("hann", "none")))
      not_described(paste("it has taper =", taper))
    how = paste0("$\\hat{I}_{", i, "}(\\omega) = \\left|\\sum_{l = 1}^{", L, "} h_{l} (u_{l} - \\bar{u}) e^{-\\mathrm{i} \\omega l}\\right|^{2} / (2 \\pi \\sum_{l} h_{l}^{2})$, with $u_{1}, \\ldots, u_{", L, "}$ the $", L, "$ values of the signal $", name, "$ that end at number $", L, " + ", samples, i,
                 "$, $\\bar{u}$ their average, $\\mathrm{i}$ the imaginary unit and $h_{l} = ", if (taper == "none") "1" else paste0("\\frac{1}{2} (1 - \\cos(2 \\pi (l - \\frac{1}{2}) / ", L, "))"), "$.")
  }
  else
    not_described(paste("its estimate is", source_text(estimate)))
  paste0("a local Whittle likelihood at each time. $\\log ", symbol, " = -", weight, " \\sum_{k = 1}^{", M, "} \\left(\\log 2 \\pi f(\\omega_{k}) + \\hat{I}_{", i, "}(\\omega_{k}) / f(\\omega_{k})\\right)$, with $\\omega_{k} = \\pi k / ", M, "$ ($\\pi$ is the number) and $f$ the spectral density $", f, "$. ",
         "$\\hat{I}_{", i, "}$ is an estimate of the spectrum near that time: ", how)
}

# --- variables integrated out ------------------------------------------------------------

integrate_statement <- function(st, w)
{
  v = st$value
  method = if (identical(v$expression, "name")) v$name else v[["function"]]
  names_out = listed_names(st$target)
  if (is.null(method) || !(method %in% c("is", "abc", "smc", "rare_event_abc", "laplace", "conjugate", "forward", "enumeration")))
    not_described("its method is not written out yet")
  a = if (identical(v$expression, "call")) v$arguments else list()
  if (!is.null(a[["as"]]) && !(identical(a[["as"]]$expression, "name") && (method == "is")))
    not_described("its points are variables of the model")
  w$integrated = c(w$integrated, list(list(names = names_out, method = method, arguments = a, source = source_text(v))))
}

integral_text <- function(item, w)
{
  u = paste0("$", paste(vapply(item$names, function(n) w$symbols[[n]], character(1)), collapse = "$, $"), "$")
  a = item$arguments
  each = identical(a[["by"]]$name, "element")
  points = c(a[names(a) == "points"], a[names(a) == ""])
  first = paste0("The integral over ", u, " is ")
  switch(item$method,
         is = , abc = paste0(first, "estimated, without bias, by importance sampling: the average, over $", if (length(points) == 0) not_described("it has no number of points") else tex(points[[1]], w), "$ draws of ", u, " from its distribution above, of the densities that read it",
                             if (each) paste0(". This is done for each element of ", u, " apart, and the averages are multiplied") else "", " (", w$code(item$source), ").", if (!is.null(a[["as"]])) kept_points_text(a[["as"]]$name, u, w)),
         smc = , rare_event_abc = paste0(first, "estimated by an SMC sampler over ", u, ", for each value of the other unknowns (", w$code(item$source), ")."),
         laplace = paste0(first, "approximated by Laplace's method: with $g$ the product of the densities that ", u, " is in and $d$ its number of elements, by $g(\\hat{u}) \\, (2 \\pi)^{d / 2} \\, \\left|H\\right|^{-1 / 2}$, where $\\hat{u}$ is the mode of $g$ in ", u, " and $H$ the negative Hessian of $\\log g$ there ($\\pi$ is the number). It is exact when $g$ is a normal density in ", u, " times a constant.", if (w$exact_sums) " The integral is over the values that meet the constraints above, and the approximation is made on them." else ""),
         conjugate = paste0(first, "found exactly, in closed form."),
         enumeration = paste0("The integral over ", u, " is a sum over the values of each of its elements, computed exactly."),
         forward = paste0("The integral over ", u, " is a sum over all its paths, computed exactly by the forward algorithm."))
}

# is(points = N, as = T): the points are unknowns of the model, on an extended space
kept_points_text <- function(name, u, w)
{
  symbol = if (name %in% names(w$symbols)) w$symbols[[name]] else default_symbol(name, FALSE)
  paste0(" The draws are kept, as the rows of $", symbol, "$ (", w$code(name), "), which is an unknown of the model too: the rows are independent, each with the distribution of ", u, " above, and the average over them takes the place of the integral. The posterior density of the other unknowns is that with the integral, whatever the number of draws.")
}

# --- reparameterise --------------------------------------------------------------------------

reparameterise_statement <- function(st, w)
{
  theta = st$target$name
  v = st$value
  symbol = w$symbols[[theta]]
  if (call_of(v, "active_subspace"))
  {
    a = matched_arguments(v, c("active", "inactive", "k", "draws", "seed"), optional = c("k", "draws", "seed"))
    new = c(a$active$name, a$inactive$name)
    A = unused_symbol(c("A", "V", "\\mathcal{A}"), w); B = unused_symbol(c("B", "U", "\\mathcal{B}"), w); C = unused_symbol(c("C", "M", "\\mathcal{C}"), w)
    k = if (is.null(a$k)) list(expression = "number", value = 0.9) else a$k
    share = is_number(k) && (k$value < 1)
    how = paste0("$", A, "$ has as its columns the first $k$ eigenvectors, by decreasing eigenvalue, of $", C, " = \\frac{1}{J} \\sum_{j = 1}^{J} g_{j} g_{j}^{\\top}$, and $", B, "$ the others. Here $g_{j}$ is the gradient in $", symbol,
                 "$ of the sum of the log likelihood factors, at the $j$th of $J = ", setting_tex(a$draws, w, "1000"), "$ draws from the prior (with the seed ", setting_tex(a$seed, w, "1"), "), and $k$ is ",
                 if (share) paste0("the smallest number of eigenvalues that add up to at least $", tex(k, w), "$ of the sum of them all") else paste0("$", tex(k, w), "$"), ". They are found when the file is compiled.")
    text = paste0(symbol, " &= ", A, " \\, ", w$symbols[[new[1]]], " + ", B, " \\, ", w$symbols[[new[2]]])
    pair = paste0("\\left[", A, ", ", B, "\\right]")
  }
  else
  {
    if (!identical(v$operator, "+") || !identical(v$left$operator, "%*%") || !identical(v$right$operator, "%*%"))
      not_described("this form of reparameterise is not written out")
    new = c(listed_names(v$left$right), listed_names(v$right$right))
    text = paste0(symbol, " &= ", tex(v, w))
    pair = paste0("\\left[", tex(v$left$left, w), ", ", tex(v$right$left, w), "\\right]")
    how = NULL
  }
  w$matrix_product = TRUE
  w$lines = c(w$lines, text)
  both = paste0("$", w$symbols[[new[1]]], "$ and $", w$symbols[[new[2]]], "$")
  w$reparameterised = list(variable = theta, new = new,
                           text = paste(c(paste0("The unknowns are ", both, " in place of $", symbol, "$. Their joint prior density is that of $", symbol, "$ above, at the $", symbol, "$ that they give: the columns of $", pair, "$ are orthonormal, so the change of variables has no Jacobian."), how), collapse = " "))
}

# --- distributions of a whole vector or field ---------------------------------------------------

# settings: arguments that say how something is computed, which do not change the distribution
field_arguments <- function(call, formal, optional = character(0), settings = character(0))
  matched_arguments(call, c(formal, settings), optional = c(optional, settings))

is_true <- function(e) !is.null(e) && (tolower(source_text(e)) == "true" || is_number(e, 1))

exact_sum_note <- function(e, parts, w)
{
  if (is.null(e) || (source_text(e) == "none"))
    return("")
  if (source_text(e) != "exact")
    not_described(paste("it has constraint =", source_text(e)))
  w$exact_sums = TRUE
  paste0(" Its elements are constrained to sum to 0 over each ", parts, ".")
}

besag_note = "$\\mathrm{Besag}(E, s)$, for a graph whose edges are the rows of $E$, has density proportional to $s^{-(n - c)} \\exp\\left(-\\sum_{(a, b) \\in E} (x_{a} - x_{b})^{2} / (2 s^{2})\\right)$, with $n$ the number of elements and $c$ the number of connected parts of the graph (it is improper: adding a constant to a part changes nothing)."

besag_scaled_note = "$\\mathrm{Besag}^{*}(E, s)$ is $\\mathrm{Besag}(E, s)$ with the sum over the edges of each connected part of the graph multiplied by a number, chosen so that the geometric mean of the variances of its elements, each part having sum 0, is $s^{2}$; an element with no edge is $\\mathcal{N}(0, s^{2})$."

model_fields = list(
  besag = function(call, w)
  {
    a = field_arguments(call, c("edges", "s", "n", "scaled", "constraint"), c("scaled", "constraint"))
    scaled = is_true(a$scaled)
    add_note(paste0(besag_note, if (scaled) paste0(" ", besag_scaled_note) else "", exact_sum_note(a$constraint, "connected part of the graph", w)), w)
    paste0("\\mathrm{Besag}", if (scaled) "^{*}" else "", bracketed(paste0(tex(a$edges, w), ", ", tex(a$s, w))))
  },
  bym2 = function(call, w)
  {
    a = field_arguments(call, c("edges", "s", "phi", "n", "constraint"), "constraint")
    add_note(besag_note, w)
    add_note(paste0(besag_scaled_note, ""), w)
    add_note(paste0("$\\mathrm{BYM2}(E, s, \\varphi)$ is the distribution of $s \\left(\\sqrt{1 - \\varphi} \\, v + \\sqrt{\\varphi} \\, u\\right)$, with the elements of $v$ independent and $\\mathcal{N}(0, 1)$ and $u \\sim \\mathrm{Besag}^{*}(E, 1)$. $u$ is an unknown too.",
                    sub("Its elements", "The elements of $u$", exact_sum_note(a$constraint, "connected part of the graph with two elements or more", w))), w)
    paste0("\\mathrm{BYM2}", bracketed(paste(tex(a$edges, w), tex(a$s, w), tex(a$phi, w), sep = ", ")))
  },
  pc_bym2_phi = function(call, w)
  {
    a = field_arguments(call, c("edges", "n", "u", "alpha"), c("u", "alpha"))
    add_note(paste0("$\\mathrm{PC}(E, u, \\alpha)$ is the penalised-complexity prior of the share $\\varphi$ of a $\\mathrm{BYM2}$ field on the graph with edges $E$: $\\sqrt{2 \\, K(\\varphi)}$ is exponential, with $K(\\varphi)$ the Kullback-Leibler divergence of that field from the one with $\\varphi = 0$, cut at its value for $\\varphi = 1 - 10^{-12}$, and its rate is the one for which, with the cut, $P(\\varphi < u) = \\alpha$."), w)
    paste0("\\mathrm{PC}", bracketed(paste(tex(a$edges, w), setting_tex(a$u, w, "0.5"), setting_tex(a$alpha, w, "2 / 3"), sep = ", ")))
  },
  abc_uniform = function(call, w)
  {
    a = field_arguments(call, c("summaries", "epsilon", "scale", "p"), c("scale", "p"))
    p = setting_tex(a$p, w, "2")
    scaled = !is.null(a$scale)
    add_note(paste0("$\\mathrm{Ball}_{p}(s, \\epsilon", if (scaled) ", \\sigma" else "", ")$ is uniform on the $y$ with $\\left\\|", if (scaled) "(y - s) / \\sigma" else "y - s", "\\right\\|_{p} \\le \\epsilon$ (the $p$-norm", if (scaled) ", of the elements divided by the scales $\\sigma$" else "", "). For $\\epsilon = \\infty$ its density is taken as 1."), w)
    paste0("\\mathrm{Ball}_{", p, "}", bracketed(paste(c(tex(a$summaries, w), tex(a$epsilon, w), if (scaled) tex(a$scale, w)), collapse = ", ")))
  },
  abc_gaussian = function(call, w)
  {
    a = field_arguments(call, c("summaries", "epsilon", "scale"), "scale")
    scaled = !is.null(a$scale)
    add_note(paste0("$\\mathrm{Kernel}(s, \\epsilon", if (scaled) ", \\sigma" else "", ")$ is the distribution of independent normal variables with means the elements of $s$ and standard deviations $\\epsilon", if (scaled) " \\, \\sigma" else "", "$. For $\\epsilon = \\infty$ its density is taken as 1."), w)
    paste0("\\mathrm{Kernel}", bracketed(paste(c(tex(a$summaries, w), tex(a$epsilon, w), if (scaled) tex(a$scale, w)), collapse = ", ")))
  },
  dirichlet_process = function(call, w) partition_tex(field_arguments(call, c("alpha", "n")), w),
  pitman_yor = function(call, w) partition_tex(field_arguments(call, c("alpha", "discount", "n")), w),
  ising = function(call, w) spins_tex(call, FALSE, w),
  potts = function(call, w) spins_tex(call, TRUE, w))

partition_tex <- function(a, w)
{
  py = !is.null(a$discount)
  add_note(paste0("$z \\sim \\mathrm{", if (py) "PitmanYor}(\\alpha, d" else "DirichletProcess}(\\alpha", ", n)$ gives $n$ points labels from 1 to $n$: with $J$ labels in use, by $n_{1}, \\ldots, n_{J}$ points, the probability of $z$ is $\\frac{(n - J)!}{n!} \\, \\frac{\\prod_{j = 0}^{J - 1} (\\alpha", if (py) " + j d" else "", ")}{\\prod_{l = 0}^{n - 1} (\\alpha + l)} \\, \\prod_{j = 1}^{J} \\prod_{l = 1}^{n_{j} - 1} ",
                  if (py) "(l - d)" else "l", "$."), w)
  paste0("\\mathrm{", if (py) "PitmanYor" else "DirichletProcess", "}", bracketed(paste(vapply(a, tex, character(1), w = w), collapse = ", ")))
}

spins_tex <- function(call, potts, w)
{
  settings = c("normaliser", "simulate", "gradient", "n", "likelihood")
  a = field_arguments(call, c("beta", if (potts) "q", "neighbours", "numbers", if (!potts) "field", "replicates"), c("field", "replicates"), settings)
  h = !is.null(a$field)
  copies = if (is.null(a$replicates)) "" else paste0(" The $", tex(a$replicates, w), "$ rows of the variable are independent, each with this distribution.")
  add_note(paste0(if (potts) "$\\mathrm{Potts}(\\beta, q, N, m)$ is a distribution of $x_{1}, x_{2}, \\ldots \\in \\left\\{1, \\ldots, q\\right\\}$ with probability $\\frac{1}{Z} \\exp\\left(\\frac{\\beta}{2} \\sum_{i} \\sum_{k = 1}^{m_{i}} \\mathbf{1}\\left\\{x_{i} = x_{N_{i, k}}\\right\\}\\right)$"
                  else paste0("$\\mathrm{Ising}(\\beta, N, m", if (h) ", h" else "", ")$ is a distribution of $x_{1}, x_{2}, \\ldots \\in \\left\\{0, 1\\right\\}$ with probability $\\frac{1}{Z} \\exp\\left(\\frac{\\beta}{2} \\sum_{i} \\sum_{k = 1}^{m_{i}} s_{i} \\, s_{N_{i, k}}", if (h) " + \\sum_{i} h_{i} s_{i}" else "", "\\right)$, where $s_{i} = 2 x_{i} - 1$"),
                  ". $N_{i, k}$ is the $k$th of the $m_{i}$ neighbours of $i$. The normalising constant $Z$ depends on $\\beta$", if (h) " and $h$" else "", " and is not known.", copies,
                  if (is.null(a$normaliser)) "" else paste0(" It is estimated: ", w$code(paste("normaliser =", source_text(a$normaliser))), "."),
                  if (is.null(a$likelihood)) "" else paste0(" ", field_likelihood_text(call, "x", "x", w))), w)
  paste0("\\mathrm{", if (potts) "Potts" else "Ising", "}", bracketed(paste(c(vapply(a[c("beta", if (potts) "q", "neighbours", "numbers")], tex, character(1), w = w), if (h) tex(a$field, w)), collapse = ", ")))
}
