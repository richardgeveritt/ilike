# What the core holds about the functions that run a model (src/entry_points.cpp):
# the options of each, which test-entry-points.R holds against the arguments here.

# What a function of the core returned, or the error that it refused with, raised
# as R's own (or_refusal() in src/r_interface.cpp), after the warnings it gave
from_core <- function(value, warn = TRUE)
{
  for (w in if (warn) attr(value, "warnings"))
    warning(w, call. = FALSE)
  if (inherits(value, "ilike_refusal"))
    stop(value[1], call. = FALSE)
  value
}

# Run-time settings from the chosen algorithm section: each sets the argument of
# the same name (or short name), unless it was given in the call
# (dev/ilike-language.md 4.7). entry: the function, by its name in the core;
# given: the names of the arguments in the call; env: the calling function's
# environment. unknown: "refuse" (an algorithm runner: a setting that no algorithm
# has is a typo) or "ignore" (evaluate_log: it borrows the section of whatever
# algorithm the file runs, so it takes the settings it has, seed above all, and
# leaves the algorithm's own, particles and so on, to that algorithm; C1661).
apply_algorithm_settings <- function(entry, settings, given, env, unknown = "refuse")
{
  if (length(settings) == 0)
    return(invisible(NULL))
  keys = names(settings)
  set = from_core(options_set_by_section(entry, keys, as.character(given), unknown == "ignore"))
  for (k in which(set != ""))
    assign(set[k], settings[[keys[k]]], envir = env)
  invisible(NULL)
}
