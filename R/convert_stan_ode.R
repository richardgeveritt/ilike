# convert_stan_model(): differential equations (dev/interface.md 3.4f, OD3).
#
# z = ode_rk45(f, y0, t0, ts, ...) becomes the node z <- ode(drift = [...], ...).
# The program's function f is run when converting, on the names of the state
# (z[1], z[2], ...), the time and the parameters, as its other functions are, so
# that the drift is one expression for each element of the state.

stan_ode_old <- c("integrate_ode", "integrate_ode_rk45", "integrate_ode_bdf", "integrate_ode_adams")
stan_ode_new <- c("ode_rk45", "ode_ckrk", "ode_adams", "ode_bdf")
stan_is_ode <- function(name) (name %in% c(stan_ode_old, stan_ode_new, paste0(stan_ode_new, "_tol")))
stan_refuse_ode <- function(name)
  if (grepl("^(ode|dae)_|^integrate_ode|^dae$", name) && !stan_is_ode(name))
    stop("convert_stan_model: ", name, if (grepl("^dae", name)) ": differential-algebraic equations cannot be translated." else " cannot be translated (the solvers ode_rk45, ode_ckrk, ode_adams and ode_bdf can).", call. = FALSE)

# the solution's node, written among the statements (once for each different
# call), and its elements as a value. env: where the call is computed; into: the
# program's name for the solution, if it is assigned whole
stan_solve_ode <- function(env, e, into = NULL)
{
  tr = if (is.null(env$translation)) env$ode_translation else env$translation
  if (is.null(tr)) stan_compute_stop("a differential equation (", e$name, ") is solved there, which can be translated only where it depends on the parameters.")
  if (length(tr$indices) > 1) stan_compute_stop("a differential equation is solved inside two loops of the model; it can be inside one, with an equation for each value of its index.")
  loop = if (length(tr$indices) == 1) Filter(function(l) identical(l$variable, tr$indices), tr$loops)[1][[1]] else NULL
  if (length(tr$indices) == 1 && is.null(loop)) stan_compute_stop("a differential equation is solved for each element of a vector: write it in a statement of its own.")
  a = e$arguments
  old = e$name %in% stan_ode_old
  tol = grepl("_tol$", e$name)
  if ((old && !(length(a) %in% c(7, 10))) || (length(a) < if (tol) 7 else 4) || a[[1]]$kind != "name")
    stan_compute_stop(e$name, " has other arguments than expected.")
  value = lapply(a[-1], function(x) stan_plain(stan_compute(env, x)))
  settings = NULL
  if (old)
  {
    passed = value[4:6]
    if (length(a) == 10) settings = value[7:9]
  }
  else if (tol) { settings = value[4:6]; passed = value[-(1:6)] }
  else passed = value[-(1:3)]
  initial = value[[1]]
  own_times = if (!is.null(loop) && stan_symbolic(value[[3]])) stan_row_of_data(tr, value[[3]]$v, tr$indices) # (ts[j], a row of data for each)
  if (any(vapply(c(if (is.null(loop)) value[2], if (is.null(own_times)) value[3], settings), stan_symbolic, logical(1))))
    stan_compute_stop("the times and tolerances of ", e$name, " must be known from the data.")
  start = stan_text(value[[2]]$v)
  times = if (is.null(own_times)) as.numeric(value[[3]]$v) else rep(NA_real_, length(value[[3]]$v))
  if (!is.null(loop)) return(stan_solve_ode_each(tr, env, e, f_name = a[[1]]$name, value[[1]], start, times, own_times, passed, settings, loop, old))
  f = stan_find_function(env$functions, a[[1]]$name, 2 + length(passed))
  if (is.null(f)) stan_compute_stop("the function ", a[[1]]$name, " of ", e$name, " is not in the program.")
  d = length(initial$v)

  # (a name for the solution: the program's, or a new one)
  name = if (is.null(into)) stan_fresh_name(tr, paste0("ode", length(tr$odes) + 1)) else into
  time = stan_fresh_name(tr, "t")
  if (time == name) time = "t_"
  text_with = function(name)
  {
    state = stan_make(paste0(name, "[", seq_len(d), "]"), initial$inner, initial$arrays, dims = d)
    rate = stan_run_function(env, f, c(list(stan_make(time, dims = integer(0)), state), passed))
    if (length(rate$v) != d) stan_compute_stop("the function ", a[[1]]$name, " gives ", length(rate$v), " rates of change for a state of ", d, ".")
    drift = stan_text(rate$v)
    paste0("ode(drift = [", paste(drift, collapse = ", "), "], initial = [", paste(stan_text(initial$v), collapse = ", "), "], initial_time = ", start,
           ", times = ", stan_times_text(tr, times),
           if (any(grepl(paste0("(^|[^A-Za-z0-9_.])", time, "($|[^A-Za-z0-9_.(])"), drift))) paste0(", time = ", time), ")")
  }
  # (the same call, met again as an expression is worked out in several ways)
  key = text_with("ilike_same")
  stan_ode_settings(tr, e$name, settings, length(times))
  if (!is.null(tr$odes[[key]]) && is.null(into)) name = tr$odes[[key]]
  else
  {
    tr$odes[[key]] = name
    if (is.null(into)) stan_declare_node(tr, name, c(length(times), d))
    tr$ode_lines = c(tr$ode_lines, stats::setNames(paste0("  ", name, " <- ", text_with(name)), name))
  }
  text = paste0(name, "[", rep(seq_along(times), d), ", ", rep(seq_len(d), each = length(times)), "]")
  c(stan_make(text, if (old) "scalar" else initial$inner, if (old) 2 else 1, dims = c(length(times), d)), list(ode = name))
}

# "ts[j, ]" if the texts are ts[j, 1], ts[j, 2], ... for all the columns of data
stan_row_of_data <- function(tr, texts, index)
{
  name = sub("\\[.*$", "", texts[1])
  data = tr$data[[name]]
  if (is.null(data) || length(dim(data)) != 2 || !identical(tr$declarations[[name]]$role, "data")) return(NULL)
  if (length(texts) == ncol(data) && all(texts == paste0(name, "[", index, ", ", seq_len(ncol(data)), "]"))) paste0(name, "[", index, ", ]") else NULL
}

# in for (j in 1:J), an equation for each j: a node for each element of the
# state, ode1_1[j, n] and so on, in a loop of their own
stan_solve_ode_each <- function(tr, env, e, f_name, initial, start, times, own_times, passed, settings, loop, old)
{
  j = tr$indices
  if (length(tr$conditions) > 0) stan_compute_stop("a differential equation is solved in one branch of an if.")
  f = stan_find_function(env$functions, f_name, 2 + length(passed))
  if (is.null(f)) stan_compute_stop("the function ", f_name, " of ", e$name, " is not in the program.")
  from = stan_expr(tr, loop$from); to = stan_expr(tr, loop$to)
  size = stan_value(tr, loop$to)
  if (from != "1" || is.null(size)) stan_compute_stop("a differential equation is solved in a loop that does not go from 1 to a number in the data.")
  d = length(initial$v)
  prefix = paste0("ode", length(tr$odes) + 1)
  names_of = function(prefix) paste0(prefix, "_", seq_len(d))
  while (any(names_of(prefix) %in% names(tr$declarations))) prefix = paste0(prefix, "_")
  time = stan_fresh_name(tr, "t")
  text_with = function(prefix)
  {
    state = stan_make(names_of(prefix), initial$inner, initial$arrays, dims = d)
    rate = stan_run_function(env, f, c(list(stan_make(time, dims = integer(0)), state), passed))
    if (length(rate$v) != d) stan_compute_stop("the function ", f_name, " gives ", length(rate$v), " rates of change for a state of ", d, ".")
    drift = stan_text(rate$v)
    paste0("for (", j, " in ", from, ":", to, ") [", paste0(names_of(prefix), "[", j, "]", collapse = ", "), "] <- ode(drift = [", paste(drift, collapse = ", "),
           "], initial = [", paste(stan_text(initial$v), collapse = ", "), "], initial_time = ", start, ", times = ", if (!is.null(own_times)) own_times else stan_times_text(tr, times),
           if (any(grepl(paste0("(^|[^A-Za-z0-9_.])", time, "($|[^A-Za-z0-9_.(])"), drift))) paste0(", time = ", time), ")")
  }
  key = text_with("ilike_same")
  stan_ode_settings(tr, e$name, settings, length(times))
  if (!is.null(tr$odes[[key]])) prefix = tr$odes[[key]]
  else
  {
    tr$odes[[key]] = prefix
    for (name in names_of(prefix)) stan_declare_node(tr, name, c(size, length(times)))
    tr$ode_lines = c(tr$ode_lines, stats::setNames(paste0("  ", text_with(prefix)), paste0(prefix, "_1")))
    tr$ode_names[[paste0(prefix, "_1")]] = names_of(prefix)
  }
  text = paste0(rep(names_of(prefix), each = length(times)), "[", j, ", ", rep(seq_along(times), d), "]")
  stan_make(text, if (old) "scalar" else initial$inner, if (old) 2 else 1, dims = c(length(times), d))
}

# the times, by name if they are data
stan_times_text <- function(tr, times)
{
  data = names(tr$declarations)[vapply(tr$declarations, function(x) x$role == "data", logical(1))]
  same = Filter(function(n) is.numeric(tr$data[[n]]) && length(tr$data[[n]]) == length(times) && all(tr$data[[n]] == times), data)
  if (length(same) > 0 && length(times) > 1) same[1] else paste0("[", paste(stan_number_text(times), collapse = ", "), "]")
}

# the program's tolerances, and whether it asks for a method for stiff equations
# (bdf), for the algorithm's solver = rk45(...) or implicit(...): one for the file
stan_ode_settings <- function(tr, solver, settings, n)
{
  if (grepl("bdf", solver)) tr$ode_stiff = TRUE
  # (Stan's limit on the steps is between two of the times, ilike's for the whole solution)
  new = if (is.null(settings)) character(0) else
    c(tolerance = stan_number_text(as.numeric(settings[[1]]$v)), absolute_tolerance = stan_number_text(as.numeric(settings[[2]]$v)),
      max_steps = format(max(1, as.numeric(settings[[3]]$v)*n), scientific = FALSE))
  if (!is.null(tr$ode_settings) && !identical(unname(tr$ode_settings), unname(new)))
    stop("convert_stan_model: the program solves two differential equations with different tolerances, which cannot be translated (one solver = ... serves the model).", call. = FALSE)
  tr$ode_settings = new
}

# z = ode_rk45(...) with z declared and assigned as a whole: the node is z
stan_assign_ode <- function(tr, name, value)
{
  dims = vapply(stan_dims(tr$declarations[[name]]), function(e) { v = stan_value(tr, e); if (is.null(v)) NA else v }, numeric(1))
  d = tr$declarations[[name]]
  x = stan_solve_ode(stan_symbolic_environment(tr), value, name)
  if (!identical(as.numeric(dims), as.numeric(stan_shape(x)))) stop("convert_stan_model: ", name, " has another size than the solution given to it.", call. = FALSE)
  tr$assigned = c(tr$assigned, name)
  invisible(name)
}

# z[j] = ode_rk45(...) for each j: z[j, n, k] is read as the element k's node
stan_assign_ode_each <- function(tr, name, target, value)
{
  if (length(tr$indices) != 1 || target$kind != "index" || length(target$indices) != 1 || !identical(target$indices[[1]], stan_name_node(tr$indices)))
    stop("convert_stan_model: ", name, " is given the solution of a differential equation, which can be translated only as ", name, "[j] = ... in one loop over j.", call. = FALSE)
  x = stan_solve_ode(stan_symbolic_environment(tr), value)
  nodes = unique(sub("\\[.*$", "", x$v))
  at = tr$inline[[name]]$at
  if (length(at) != 3) stop("convert_stan_model: ", name, " has another size than the solution given to it.", call. = FALSE)
  read = function(k) list(kind = "index", target = stan_name_node(nodes[k]), indices = lapply(at[1:2], stan_name_node))
  choice = read(length(nodes))
  for (k in rev(seq_len(length(nodes) - 1)))
    choice = list(kind = "choice", condition = list(kind = "binary", op = "==", left = stan_name_node(at[3]), right = stan_number_node(k)), yes = read(k), no = choice)
  tr$inline[[name]]$value = choice
  invisible(name)
}

# the solutions that are read, before the statements that read them
stan_emit_odes <- function(tr)
{
  if (length(tr$ode_lines) == 0) return(invisible())
  read = character(0)
  repeat
  {
    text = c(tr$statements, tr$ode_lines[read])
    more = Filter(function(name) !(name %in% read) && any(vapply(c(name, tr$ode_names[[name]]), function(n) any(grepl(paste0("(^|[^A-Za-z0-9_])", n, "\\["), text)), logical(1))), names(tr$ode_lines))
    if (length(more) == 0) break
    read = c(read, more)
  }
  tr$ode_lines = tr$ode_lines[names(tr$ode_lines) %in% read]
  tr$statements = c(if (length(read) > 0) c(paste0("  // differential equations: ", if (length(tr$ode_names) < length(tr$ode_lines)) "z[n, k] is element k of the state at the n-th time", if (length(tr$ode_names) > 0 && length(tr$ode_names) < length(tr$ode_lines)) "; ", if (length(tr$ode_names) > 0) "in a loop over j, u[j, n] is the element u of the state of equation j at the n-th time"), unname(tr$ode_lines)), tr$statements)
  if (length(read) == 0) return(invisible())
  if (length(tr$ode_settings) > 0 && max(as.numeric(tr$ode_settings[1:2])) > 1e-5)
    warning("convert_stan_model: the program's tolerances for its differential equation, ", tr$ode_settings[1], " and ", tr$ode_settings[2], ", are kept in solver = ", if (isTRUE(tr$ode_stiff)) "implicit" else "rk45", "(...). ",
            "With smaller ones (ilike's default is 1e-6) the solution and its gradient are more accurate.", call. = FALSE)
  invisible()
}
stan_ode_solver_line <- function(tr)
  if (length(tr$ode_lines) == 0) character(0) else
    paste0("  solver = ", if (isTRUE(tr$ode_stiff)) "implicit" else "rk45", "(", if (length(tr$ode_settings) > 0) paste(names(tr$ode_settings), "=", tr$ode_settings, collapse = ", ") else "tolerance = 1e-6", ")")
