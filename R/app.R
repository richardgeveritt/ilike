# The app (dev/interface.md, "A Shiny app, run locally"): a front end to
# compile(), the algorithms and the load_* functions, run by the user on their
# own machine. Every check and every run happens in an R process of its own
# (callr), so that the app stays responsive, a run can be stopped, and a crash
# in a model's C++ does not end the user's session.
#
# Parts: the arguments and the code of a run; the worker process and what runs
# in it; what the Results tab shows for MCMC and SMC; the user interface; the
# server. The list of algorithms and the results of the others are in
# R/app_results.R, and the chat panel's own functions in R/app_chat.R.

#' An app for writing, running and looking at ilike models
#'
#' Opens an app in the browser, running on your own machine, with three tabs.
#' \emph{Model}: an editor for an .ilike file (one of yours, or one of the
#' examples installed with ilike), with a button that checks that it compiles.
#' \emph{Run}: runs one of the file's algorithms, shows its progress, and gives
#' the R code that does the same. \emph{Results}: plots and tables of the run.
#'
#' The algorithms are those of \code{\link{MCMC}}, \code{\link{SMC}},
#' \code{\link{IS}}, the filters \code{\link{PF}}, \code{\link{KF}} and
#' \code{\link{EnKF}}, \code{\link{IENKI}}, \code{\link{Laplace}},
#' \code{\link{INLA}} and \code{\link{maximise}}. The app chooses the one that a section of the file seems
#' to be for; choose another under \emph{Run by} if it is not what you want.
#'
#' Each check and each run happens in a separate R process, so a run can be
#' stopped, and a crash in a model's code does not end your R session. The app
#' runs whatever code is in the model file, as \code{\link{compile}} does, so
#' open only files you trust. It is reached only from your own machine.
#'
#' \emph{Assistant}, at the right of every tab, is the chat of
#' \code{\link{ilike_assistant}}, which here can also see what is in the app:
#' the text in the editor, the last check and the last run (a box in the panel
#' turns this off). It can propose a new version of the file, shown as a list of
#' changes that you accept or reject, and fill in the Run tab for you; it never
#' changes your file or starts a run itself. It needs the packages \pkg{ellmer}
#' and \pkg{shinychat} (version 0.5.0 or later) and your own account with a
#' model's provider, who is sent what the assistant reads and charges you for
#' its use; see \code{\link{ilike_assistant}}. Nothing is sent before you write
#' to it, and the rest of the app works without it.
#'
#' The app needs the packages \pkg{shiny}, \pkg{bslib} and \pkg{callr}. With
#' \pkg{shinyAce} the editor has line numbers and colours; without it, it is a
#' plain text box. The table of an MCMC run comes from \pkg{ggilike} when it is
#' installed. The plots need \pkg{ggmcmc} (MCMC) and \pkg{ggsmc} (version
#' 0.3.0 or later: the algorithms with particles).
#'
#' Results are written to a temporary folder, deleted at the next run and when
#' the app's page is closed, unless they are kept: give them a name on the Run
#' tab before the run, or on the Results tab after it. They are then in a folder
#' of that name beside the model file, which the \code{load_} functions read; the
#' Results tab shows the R code for it. The Results tab also downloads the
#' sample (or, for \code{KF}, the means and standard deviations) and each table
#' as a CSV file, and the whole result as an .rds file, which \code{readRDS()}
#' reads: a list with \code{value} (what the function returned; NULL for
#' \code{MCMC}), \code{output} (the results as loaded; NULL when the run wrote
#' none, as with \code{INLA}), \code{algorithm} and \code{code}. For
#' \code{INLA} and \code{maximise} there is no folder to keep, so this file is
#' the way to keep their results.
#'
#' @param file (optional) The .ilike file to open.
#' @param directory (optional) The folder to work in: its .ilike files are
#'   offered for opening, and files that a new model imports or reads by
#'   relative paths are looked for there. By default the folder of \code{file},
#'   or the working directory.
#' @param chat (optional) The chat the assistant uses, as in
#'   \code{\link{ilike_assistant}}: an \pkg{ellmer} chat object, a string such as
#'   \code{"anthropic/claude-sonnet-4-5"}, or NULL for the default. FALSE leaves
#'   the assistant out.
#' @param documentation (optional) How much of the book the assistant is given:
#'   \code{"core"}, \code{"full"} or \code{"none"}, as in
#'   \code{\link{ilike_assistant}}.
#' @param check_models (optional) If TRUE, the assistant can compile the files it
#'   writes (in a separate R process), to check them. Such a file may contain
#'   code in C++ and R.
#' @return A Shiny app object, which starts when it is printed (as it is when
#'   \code{ilike_app()} is typed at the console).
#' @examples
#' \dontrun{
#' ilike_app()
#' ilike_app("model.ilike")
#' }
#' @export
ilike_app = function(file = NULL, directory = NULL, chat = NULL, documentation = c("core", "full", "none"),
                     check_models = TRUE)
{
  documentation = match.arg(documentation)
  if (!is.null(chat) && !identical(chat, FALSE) && !(is.character(chat) && length(chat) == 1) && !inherits(chat, "Chat"))
    stop("ilike_app: chat must be an ellmer chat, a string naming a provider and model, NULL or FALSE.", call. = FALSE)
  check_assistant_packages(c("shiny", "bslib", "callr"), "ilike_app()")
  if (!is.null(file))
  {
    if (!is.character(file) || length(file) != 1 || !file.exists(file) || dir.exists(file))
      stop("ilike_app: file must be the name of one existing .ilike file.", call. = FALSE)
    file = normalizePath(file, "/")
  }
  if (is.null(directory))
    directory = if (is.null(file)) getwd() else dirname(file)
  if (!dir.exists(directory))
    stop("ilike_app: there is no folder ", directory, ".", call. = FALSE)
  directory = normalizePath(directory, "/")
  use_ace = requireNamespace("shinyAce", quietly = TRUE)
  # the host: only this machine, whatever options(shiny.host) says
  assistant = if (identical(chat, FALSE)) NULL else list(chat = chat, documentation = documentation, check_models = check_models)
  shiny::shinyApp(app_ui(app_read_file(file), directory, use_ace, assistant), app_server(file, directory, use_ace, assistant),
                  options = list(host = "127.0.0.1"))
}

app_read_file = function(file)
{
  if (is.null(file)) "" else paste(readLines(file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

app_write_file = function(text, file)
{
  connection = file(file, open = "wb")
  on.exit(close(connection))
  writeLines(enc2utf8(text), connection, useBytes = TRUE)
}

# ---- The arguments and the code of a run ----

# The algorithm sections of a file's text, the function that most likely runs
# each, and the number of particles it sets (NA: none). Read from the text, so
# that the choices are there before anything is compiled. A section without a
# name is called main, as compile() calls it.
app_algorithm_sections = function(text)
{
  text = gsub("(?s)/\\*.*?\\*/", "", paste(text, collapse = "\n"), perl = TRUE)
  text = gsub("//[^\n]*", "", text)
  start = gregexpr("\\balgorithm(\\s+[A-Za-z_][A-Za-z0-9_]*)?\\s*\\{", text, perl = TRUE)[[1]]
  if (start[1] == -1)
    return(structure(data.frame(name = character(0), entry = character(0), count = numeric(0)), alone = app_guess_entry("", text)))
  headers = regmatches(text, list(start))[[1]]
  end = c(start[-1] - 1L, nchar(text))
  bodies = substring(text, start + attr(start, "match.length"), end)
  # (only the section itself, not what follows its closing brace)
  bodies = vapply(bodies, function(b)
  {
    letters = strsplit(b, "")[[1]]
    depth = cumsum((letters == "{") - (letters == "}"))
    closed = which(depth < 0)
    if (length(closed) == 0) b else substr(b, 1, closed[1] - 1)
  }, character(1), USE.NAMES = FALSE)
  name = sub("^algorithm\\s*([A-Za-z0-9_]*)\\s*\\{$", "\\1", headers, perl = TRUE)
  entry = vapply(bodies, app_guess_entry, character(1), text = text, USE.NAMES = FALSE)
  data.frame(name = ifelse(name == "", "main", name), entry = entry,
             count = unlist(Map(app_section_count, bodies, entry), use.names = FALSE))
}

app_whole_number = function(value, name, minimum)
{
  if (length(value) != 1 || is.na(value) || value != round(value) || value < minimum)
    stop(name, " must be a whole number, at least ", minimum, ".", call. = FALSE)
  as.numeric(value)
}

# The arguments of the run, from the inputs of the Run tab: only those that
# differ from the function's defaults, so that the code shown stays short.
app_run_arguments = function(settings)
{
  arguments = list()
  given = function(value) length(value) == 1 && !is.na(value)
  shown = function(argument) app_shows(settings$entry, argument)
  if (length(settings$algorithm) == 1 && nzchar(settings$algorithm))
    arguments$algorithm = settings$algorithm
  if (settings$entry == "MCMC")
  {
    arguments$number_of_chains = app_whole_number(settings$chains, "The number of chains", 1)
    burn_in = app_whole_number(settings$burn_in, "The burn-in", 0)
    thin = app_whole_number(settings$thin, "Thinning", 1)
    if (burn_in > 0) arguments$burn_in = burn_in
    if (thin > 1) arguments$thin = thin
  }
  count = app_count_argument(settings$entry)
  # (left empty: what the section says)
  if (!is.null(count) && given(settings$particles))
    arguments[[count]] = app_whole_number(settings$particles, paste("The", gsub("_", " ", count)), 1)
  if (shown("initial_values"))
  {
    listed = function(text)
    {
      values = app_named_values(text, "The starting values")
      if (length(values) > 0) as.call(c(as.name("list"), values))
    }
    # (maximise() has a line for each start)
    start = if (settings$entry != "maximise") listed(settings$initial)
            else Filter(Negate(is.null), lapply(strsplit(if (is.null(settings$initial)) "" else settings$initial, "\r?\n")[[1]], listed))
    if (length(start) > 0)
      arguments$initial_values = if (settings$entry == "maximise") as.call(c(as.name("list"), start)) else start
  }
  if (settings$entry == "maximise" && given(settings$starts))
  {
    if (!is.null(arguments$initial_values))
      stop("Give either starting values, one line for each start, or a number of starts from the prior.", call. = FALSE)
    arguments$number_of_chains = app_whole_number(settings$starts, "The number of starts", 1)
  }
  if (shown("draws") && given(settings$draws))
    arguments$draws = app_whole_number(settings$draws, "The number of draws", 0)
  if (shown("correct") && isTRUE(settings$correct))
    arguments$correct = TRUE
  store = trimws(strsplit(if (is.null(settings$store)) "" else settings$store, ",")[[1]])
  store = store[nzchar(store)]
  if (shown("store") && length(store) > 0)
    arguments$store = store
  if (shown("seed") && given(settings$seed))
    arguments$seed = app_whole_number(settings$seed, "The seed", 0)
  if (shown("parallel") && isTRUE(settings$parallel))
    arguments$parallel = TRUE
  c(arguments, app_other_arguments(settings$other, settings$entry))
}

# The "other arguments" box: R code, such as grain_size = 2, constants = list(n = 10)
app_other_arguments = function(text, entry)
{
  arguments = app_named_values(text, "The other arguments")
  shown = intersect(names(arguments), c(app_shown_arguments[[entry]], "recipe"))
  if (length(shown) > 0)
    stop("Set ", paste(shown, collapse = " and "), " with the inputs above, not in the other arguments.", call. = FALSE)
  arguments
}

# R code of the form name = value, name = value, as a list of the values' code.
# what: what the user calls them, for the errors.
app_named_values = function(text, what)
{
  if (is.null(text) || !nzchar(trimws(text)))
    return(list())
  parsed = tryCatch(parse(text = paste0("list(", text, "\n)"), keep.source = FALSE),
                    error = function(e) stop(what, " are not R code of the form name = value, name = value: ",
                                             conditionMessage(e), call. = FALSE))
  if (length(parsed) != 1 || !identical(parsed[[1]][[1]], as.name("list")))
    stop(what, " must be of the form name = value, name = value.", call. = FALSE)
  arguments = as.list(parsed[[1]])[-1]
  if (length(arguments) == 0)
    return(list())
  if (is.null(names(arguments)) || any(names(arguments) == ""))
    stop(what, ": each needs a name, as in name = value.", call. = FALSE)
  empty = vapply(seq_along(arguments), function(i) identical(arguments[[i]], quote(expr = )), logical(1))
  if (any(empty))
    stop(what, ": ", names(arguments)[empty][1], " has no value.", call. = FALSE)
  if (anyDuplicated(names(arguments)))
    stop(what, " give ", names(arguments)[anyDuplicated(names(arguments))], " twice.", call. = FALSE)
  arguments
}

app_run_call = function(entry, file, arguments)
{
  as.call(c(list(call("::", as.name("ilike"), as.name(entry)), file), arguments))
}

# The R code that does the same as the run, to copy
app_run_code = function(entry, file, arguments, threads = NA, results_name = "", results_path = NULL, saved = TRUE)
{
  start = c(if (!saved) "# save the model first: the text in the editor is not in this file",
            if (isTRUE(arguments$parallel) && !is.na(threads)) paste0("RcppParallel::setThreadOptions(numThreads = ", threads, ")"))
  if (!app_keeps_folder(entry))
    return(c(start, paste("fit =", paste(deparse(app_run_call(entry, file, arguments), width.cutoff = 80), collapse = "\n"))))
  results = list(results_name = if (nzchar(results_name)) results_name else "results")
  if (!is.null(results_path))
    results$results_path = results_path
  folder = if (is.null(results_path)) results$results_name else paste0(sub("/$", "", results_path), "/", results$results_name)
  code = paste(deparse(app_run_call(entry, file, c(arguments, results)), width.cutoff = 80), collapse = "\n")
  draws = if (entry == "Laplace") "draws" else "output"
  c(start,
    if (entry == "MCMC") code else paste(if (entry == "Laplace") "fit =" else "log_evidence =", code),
    if (!identical(arguments$draws, 0)) paste0(draws, " = ilike::", app_loaders[[app_output_kinds[[entry]]]], "(", deparse(folder), ")"))
}

# ---- The worker process ----

# Runs one of the functions below in a new R process, its messages and its
# progress going to a log file. The process and what it starts (the compiler)
# end with it: kill_tree() in app_stop_worker().
app_start_worker = function(task, arguments, directory, log)
{
  callr::r_bg(function(task, arguments) utils::getFromNamespace(task, "ilike")(arguments),
              args = list(task = task, arguments = arguments), stdout = log, stderr = "2>&1",
              wd = directory, supervise = TRUE)
}

app_stop_worker = function(process)
{
  if (!is.null(process))
    try(process$kill_tree(), silent = TRUE)
  invisible(NULL)
}

# What the worker returned, or, when it crashed, an error saying so
app_worker_result = function(process, log)
{
  tryCatch(process$get_result(), error = function(e)
  {
    status = process$get_exit_status()
    cause = if (is.null(e$parent)) NULL else conditionMessage(e$parent)
    if (is.null(cause))
      cause = paste0("The R process ended unexpectedly",
                     if (!is.null(status) && !is.na(status) && status != 0) paste0(" (exit status ", status, ")"),
                     ": the model's code, or ilike's, probably crashed.")
    list(ok = FALSE, message = paste(c(cause, utils::tail(app_log_messages(log), 5)), collapse = "\n"))
  })
}

# The same, with the compiler's errors, and the file's name in place of its
# path or of the name of a temporary copy
app_job_result = function(process, log, model, name)
{
  result = app_worker_result(process, log)
  result$log = app_log_messages(log)
  if (!result$ok)
    result$message = paste(c(result$message, app_compiler_errors(result$log)), collapse = "\n")
  if (!is.null(result$message))
  {
    result$message = gsub(model$path, name, result$message, fixed = TRUE)
    if (model$temporary)
      result$message = gsub(basename(model$path), name, result$message, fixed = TRUE)
  }
  result
}

app_log_lines = function(log)
{
  if (!file.exists(log))
    return(character(0))
  lines = readLines(log, warn = FALSE, encoding = "UTF-8")
  lines[nzchar(trimws(lines))]
}

# cli writes a progress bar to a file as a new line every few seconds
app_is_progress = function(lines) grepl("[0-9]%", lines) & grepl("ETA|\u25A0", lines)

# (the bar itself is left out: the page draws its own)
app_progress = function(log)
{
  lines = app_log_lines(log)
  lines = lines[app_is_progress(lines)]
  if (length(lines) == 0)
    return(NULL)
  line = utils::tail(lines, 1)
  percent = as.numeric(sub("^[^%]*?([0-9]+)%.*$", "\\1", line, perl = TRUE))
  text = gsub("\\s+", " ", sub("^[^%]*%\\s*\\|?\\s*", "", line))
  list(percent = percent, text = trimws(text))
}

app_log_messages = function(log)
{
  lines = app_log_lines(log)
  lines[!app_is_progress(lines)]
}

# The compiler's errors in a log, each with the lines of code it points at:
# the error of a failed build says only that there was one
app_compiler_errors = function(messages, most = 5)
{
  at = grep("(^|[^a-zA-Z])(fatal )?error: ", messages)
  if (length(at) == 0)
    return(character(0))
  shown = utils::head(at, most)
  end = pmin(shown + 2, c(at[-1] - 1, length(messages))[seq_along(shown)])
  lines = unlist(Map(function(a, b) messages[a:b], shown, end))
  # the folders the code was built in mean nothing to the user
  c(gsub("(^|\\s)(/|[A-Za-z]:[/\\\\])[^\\s:]*[/\\\\]([^/\\\\\\s:]+)(?=:)", "\\1\\3", lines, perl = TRUE),
    if (length(at) > most) paste("... and", length(at) - most, "more"))
}

# In the worker: compile the file
app_task_check = function(arguments)
{
  compiled = compile_and_report(arguments$file)
  cat(compiled$printed, sep = "\n") # to the log
  list(ok = isTRUE(attr(compiled$report, "ok")), message = as.character(compiled$report),
       algorithms = names(compiled$recipe$algorithms))
}

# In the worker: run the algorithm, and read its results
app_task_run = function(arguments)
{
  if (!is.na(arguments$threads))
    RcppParallel::setThreadOptions(numThreads = arguments$threads)
  warnings = character(0)
  error = NULL
  value = NULL
  output = NULL
  chains = NULL
  elapsed = NA_real_
  withCallingHandlers(
    tryCatch(
    {
      started = proc.time()[["elapsed"]]
      value = eval(arguments$call, new.env(parent = globalenv()))
      elapsed = proc.time()[["elapsed"]] - started
      output = app_load_results(arguments$entry, arguments$folder, value)
      if (arguments$entry == "MCMC")
        chains = app_chain_diagnostics(output)
    }, error = function(e) error <<- conditionMessage(e)),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(ok = is.null(error), message = error, warnings = unique(warnings), entry = arguments$entry,
       value = if (arguments$entry != "MCMC") value, output = output, chains = chains, elapsed = elapsed)
}

# ---- What the Results tab shows ----

# For each parameter of an MCMC run (the output in ggmcmc's format): R-hat
# (split_rhat(), as check_chains uses), the effective sample size (ggmcmc's
# estimate; it needs two chains, so one chain is cut in two), and the share of
# the stored iterations at which the value moved.
app_chain_diagnostics = function(output)
{
  parameters = levels(output$Parameter)
  rows = split(seq_len(nrow(output)), output$Parameter)
  rhat = vapply(rows, function(i) split_rhat(output$value[i], output$Chain[i]), numeric(1))
  moved = vapply(rows, function(i)
  {
    i = i[order(output$Chain[i], output$Iteration[i])]
    same_chain = diff(output$Chain[i]) == 0
    mean((diff(output$value[i]) != 0)[same_chain])
  }, numeric(1))
  data.frame(Parameter = parameters, Moved = unname(moved), ESS = app_effective_size(output), Rhat = unname(rhat))
}

app_effective_size = function(output)
{
  parameters = levels(output$Parameter)
  missing = rep(NA_real_, length(parameters))
  if (!requireNamespace("ggmcmc", quietly = TRUE))
    return(missing)
  draws = nrow(output)/length(parameters)
  if (length(unique(output$Chain)) == 1)
  {
    half = max(output$Iteration) %/% 2
    if (half < 2)
      return(missing)
    kept = app_keep_rows(output, output$Iteration <= 2*half)
    second = kept$Iteration > half
    kept$Chain = ifelse(second, 2L, 1L)
    kept$Iteration[second] = kept$Iteration[second] - half
    attr(kept, "nChains") = 2
    attr(kept, "nIterations") = half
    output = kept
  }
  proportion = tryCatch(suppressWarnings(as.data.frame(ggmcmc::ggs_effective(output, proportion = TRUE, plot = FALSE))),
                        error = function(e) NULL)
  if (is.null(proportion) || !all(c("Parameter", "Effective") %in% names(proportion)))
    return(missing)
  proportion$Effective[match(parameters, as.character(proportion$Parameter))]*draws
}

# Rows of an output in ggmcmc's format, with the attributes its plots read
app_keep_rows = function(output, keep)
{
  kept = output[keep, , drop = FALSE]
  for (name in c("nChains", "nParameters", "nIterations", "nBurnin", "nThin", "description"))
    attr(kept, name) = attr(output, name)
  kept$Parameter = droplevels(kept$Parameter)
  attr(kept, "nParameters") = nlevels(kept$Parameter)
  # (not parameters, though ggmcmc's pairs plot would draw them as such)
  kept$ExternalIndex = NULL
  kept$Time = NULL
  kept
}

app_mcmc_plots = c("Traces" = "trace", "Densities" = "density", "Autocorrelations" = "autocorrelation", "Running means" = "running")

app_mcmc_plot = function(output, parameters, kind, most_points = 2000)
{
  kept = app_keep_rows(output, output$Parameter %in% parameters)
  if (kind == "trace")
  {
    # drawing every iteration of a long run takes a long time and looks the
    # same: only the drawing leaves iterations out
    every = ceiling(attr(kept, "nIterations")/most_points)
    if (every > 1)
    {
      drawn = app_keep_rows(kept, kept$Iteration %% every == 0)
      drawn$Iteration = drawn$Iteration/every
      attr(drawn, "nIterations") = max(drawn$Iteration)
      attr(drawn, "nThin") = attr(kept, "nThin")*every
      kept = drawn
    }
    plot = ggmcmc::ggs_traceplot(kept)
    if (every > 1)
      plot = plot + ggplot2::labs(caption = paste("One in", every, "stored iterations is drawn;\nthe tables and the other plots use all of them."))
    return(plot)
  }
  switch(kind,
         density = ggmcmc::ggs_density(kept),
         autocorrelation = ggmcmc::ggs_autocorrelation(kept),
         running = ggmcmc::ggs_running(kept))
}

# The mean, SD and quantiles of each parameter: from ggilike's summarise_mcmc()
# when it is installed, and otherwise the same calculation here (the SD without
# a correction for bias, and quantiles that are draws), so that the table is
# there without it. Missing values, which summarise_mcmc() does not take, are
# left out here.
app_mcmc_summary = function(output, use_ggilike = requireNamespace("ggilike", quietly = TRUE))
{
  parameters = levels(output$Parameter)
  if (use_ggilike && !anyNA(output$value))
  {
    summary = ggilike::summarise_mcmc(data.frame(Chain = output$Chain, Iteration = output$Iteration, ParameterName = as.character(output$Parameter),
                                                 Dimension = 1L, Value = output$value), probs = c(0.025, 0.5, 0.975))
    summary = summary[match(parameters, summary$ParameterName), ]
    return(data.frame(Parameter = parameters, summary[, c("Mean", "SD", "Q2.5", "Q50", "Q97.5")], row.names = NULL, check.names = FALSE))
  }
  rows = lapply(split(output$value, output$Parameter), function(x) x[!is.na(x)])
  quantiles = t(vapply(rows, stats::quantile, numeric(3), probs = c(0.025, 0.5, 0.975), type = 1, names = FALSE))
  data.frame(Parameter = parameters, Mean = vapply(rows, mean, numeric(1)), SD = vapply(rows, function(x) sqrt(mean((x - mean(x))^2)), numeric(1)),
             "Q2.5" = quantiles[, 1], Q50 = quantiles[, 2], "Q97.5" = quantiles[, 3], row.names = NULL, check.names = FALSE)
}

app_mcmc_table = function(output, chains)
{
  summary = app_mcmc_summary(output)
  data.frame(summary, chains[match(summary$Parameter, chains$Parameter), c("ESS", "Rhat", "Moved")], row.names = NULL, check.names = FALSE)
}

app_smc_plots = c("Effective sample size" = "ess", "Density" = "density", "Histogram" = "histogram")

# The variables of an output with columns ParameterName and Dimension, one entry
# for each dimension
app_smc_parameters = function(output)
{
  pairs = unique(output[, c("ParameterName", "Dimension")])
  several = pairs$ParameterName %in% pairs$ParameterName[pairs$Dimension > 1]
  pairs$Label = ifelse(several, paste0(pairs$ParameterName, "[", pairs$Dimension, "]"), pairs$ParameterName)
  pairs
}

app_smc_targets = function(output)
{
  first = output[!duplicated(output$Target), ]
  label = sub(";$", "", as.character(first$TargetParameters))
  stats::setNames(first$Target, ifelse(is.na(label) | label == "", first$Target, paste0(first$Target, ": ", label)))
}

app_smc_plot = function(output, kind, label, target)
{
  if (kind == "ess")
    return(ggsmc::plot_ess(output))
  pairs = app_smc_parameters(output)
  chosen = pairs[match(label, pairs$Label), ]
  plot = if (kind == "density") ggsmc::plot_density else ggsmc::plot_histogram
  plot(output, parameter = chosen$ParameterName, dimension = chosen$Dimension, target = target)
}

app_smc_table = function(output, target)
{
  table = as.data.frame(ggsmc::summarise_output(output, target = target))
  pairs = app_smc_parameters(output)
  at = match(paste(table$ParameterName, table$Dimension), paste(pairs$ParameterName, pairs$Dimension))
  data.frame(Parameter = pairs$Label[at], table[, setdiff(names(table), c("ExternalTarget", "Target", "ParameterName", "Dimension"))],
             check.names = FALSE)
}

# NULL when the package the results are shown with is there, or what to install
app_missing_for_results = function(entry)
{
  if (entry == "MCMC" && !requireNamespace("ggmcmc", quietly = TRUE))
    return("The plots need the package ggmcmc: install.packages(\"ggmcmc\").")
  if (entry %in% c("KF", "INLA", "maximise") && !requireNamespace("ggplot2", quietly = TRUE))
    return("The plots need the package ggplot2: install.packages(\"ggplot2\").")
  if (entry %in% c("SMC", "IS", "PF", "EnKF", "IENKI", "Laplace") && (!requireNamespace("ggsmc", quietly = TRUE) || utils::packageVersion("ggsmc") < "0.3.0"))
    return("The plots and the table need the package ggsmc, version 0.3.0 or later: remotes::install_github(\"richardgeveritt/ggsmc\").")
  NULL
}

app_format_table = function(table)
{
  for (name in names(table))
    if (is.numeric(table[[name]]))
      table[[name]] = if (name %in% c("ESS", "Start", "Iterations")) format(round(table[[name]]), big.mark = ",") else formatC(table[[name]], digits = 4, format = "g", flag = "#")
  table
}

app_format_time = function(seconds)
{
  seconds = round(as.numeric(seconds))
  if (seconds < 1) "less than 1 s"
  else if (seconds < 60) paste(seconds, "s")
  else if (seconds < 3600) sprintf("%d min %02d s", as.integer(seconds %/% 60), as.integer(seconds %% 60))
  else sprintf("%d h %02d min", as.integer(seconds %/% 3600), as.integer((seconds %% 3600) %/% 60))
}

# ---- The user interface ----

app_directory_files = function(directory) list.files(directory, pattern = "\\.ilike$")

app_ui = function(text, directory, use_ace, assistant = NULL)
{
  editor = if (use_ace)
    shiny::tagList(shinyAce::aceEditor("editor", value = text, mode = "text", theme = "textmate", height = "65vh", fontSize = 13,
                                       debounce = 100, tabSize = 2, showPrintMargin = FALSE),
                   shiny::tags$script(shiny::HTML(paste(readLines(system.file("app", "ilike-mode.js", package = "ilike"), warn = FALSE), collapse = "\n"))))
  else
    shiny::textAreaInput("editor", NULL, value = text, width = "100%", height = "65vh")

  bslib::page_navbar(
    title = "ilike", id = "tab", fillable = FALSE,
    sidebar = if (!is.null(assistant)) app_chat_ui(),
    header = shiny::tags$style(shiny::HTML(paste(
      "textarea#editor { font-family: monospace; font-size: 13px; }",
      ".app-code, .app-report { white-space: pre-wrap; overflow-wrap: anywhere; }",
      ".app-diff { white-space: pre-wrap; overflow-wrap: anywhere; font-size: 13px; max-height: 50vh; overflow-y: auto; }",
      ".app-diff div { min-height: 1.4em; } .app-added { background: #dafbe1; } .app-removed { background: #ffebe9; }",
      ".app-editor .shiny-input-container { width: 100% !important; }"))),
    bslib::nav_panel("Model",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 260,
          shiny::selectInput("open_file", "A file in this folder", choices = c("Choose a file" = "", app_directory_files(directory))),
          shiny::selectInput("open_example", "Or an example", choices = c("Choose an example" = "", names(ilike_example_files()))),
          shiny::actionButton("open", "Open"),
          shiny::textInput("save_name", "Save as", placeholder = "model.ilike"),
          shiny::actionButton("save", "Save"),
          shiny::div(class = "small text-muted app-report", paste("Folder:", directory))),
        shiny::div(class = "d-flex justify-content-between align-items-center", shiny::uiOutput("file_status"),
                   shiny::actionButton("check", "Check", class = "btn-primary")),
        shiny::uiOutput("proposal"),
        shiny::uiOutput("check_report"),
        shiny::div(class = "app-editor", editor))),
    bslib::nav_panel("Run",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(width = 280,
          shiny::selectInput("algorithm", "Algorithm section", choices = c("The only one" = "")),
          shiny::selectInput("entry", "Run by", choices = app_entry_labels),
          shiny::conditionalPanel(app_condition("burn_in"),
            shiny::numericInput("chains", "Number of chains", 4, min = 1, step = 1),
            shiny::numericInput("burn_in", "Burn-in (iterations left out)", 0, min = 0, step = 1),
            shiny::numericInput("thin", "Store one iteration in", 1, min = 1, step = 1)),
          shiny::conditionalPanel(app_condition("number_of_particles", "number_of_importance_points", "number_of_ensemble_members"),
            shiny::numericInput("particles", "Number of particles, points or members (empty: as the file says)", 1000, min = 1, step = 1)),
          shiny::conditionalPanel(app_condition("initial_values"),
            shiny::textAreaInput("initial", "Starting values, for the search for the mode", placeholder = "mu = 0, tau = 1", rows = 2)),
          shiny::conditionalPanel("input.entry == 'maximise'",
            shiny::p(class = "small text-muted", "A line for each start. Empty: drawn from the prior (saem and pgd need one line; a global search takes none)."),
            shiny::numericInput("starts", "Number of starts from the prior (empty: 1)", NA, min = 1, step = 1)),
          shiny::conditionalPanel(app_condition("draws"),
            shiny::numericInput("draws", "Draws (empty: as the file says, or 10,000)", NA, min = 0, step = 1),
            shiny::checkboxInput("correct", "Weight the draws by the posterior (importance sampling)", FALSE)),
          shiny::conditionalPanel(app_condition("seed"),
            shiny::numericInput("seed", "Seed (empty: the default)", 1, min = 0, step = 1)),
          shiny::conditionalPanel(app_condition("parallel"),
            shiny::checkboxInput("parallel", "In parallel", FALSE)),
          shiny::conditionalPanel(paste(app_condition("parallel"), "&& input.parallel"),
            shiny::numericInput("threads", "Threads", max(1, RcppParallel::defaultNumThreads() - 1), min = 1, step = 1)),
          shiny::conditionalPanel(app_condition("store"),
            shiny::textInput("store", "Variables to store (empty: all)", placeholder = "mu, tau")),
          shiny::conditionalPanel("['INLA', 'maximise'].indexOf(input.entry) < 0",
            shiny::textInput("results_name", "Keep the results as (empty: not kept)", placeholder = "results")),
          shiny::textAreaInput("other", "Other arguments", placeholder = "constants = list(n_iter = 1000)", rows = 2)),
        shiny::div(shiny::actionButton("run", "Run", class = "btn-primary"), " ", shiny::actionButton("stop", "Stop")),
        shiny::uiOutput("run_status"),
        shiny::h5("The same in R"),
        shiny::uiOutput("code"))),
    bslib::nav_panel("Results", shiny::uiOutput("results")))
}

# ---- The server ----

app_server = function(file, directory, use_ace, assistant = NULL)
{
  function(input, output, session)
  {
    folder = tempfile("ilike_app_")
    dir.create(folder)
    folder = normalizePath(folder, "/")
    state = shiny::reactiveValues(
      file = file,                      # the open file (NULL: not saved yet)
      saved = app_read_file(file),      # its text when it was opened or saved
      check = NULL,                     # the last check's result
      job = NULL,                       # the worker at work: kind, process, log, started, ...
      run = NULL,                       # the last run's result
      kept_folder = NULL,               # where its results are kept (NULL: nowhere)
      stopped = FALSE,
      proposal = NULL,                  # the assistant's proposed file: text, explanation
      last_proposal = NULL,             # what became of the one before: "accepted", "rejected"
      chat_problem = NULL)              # why the assistant cannot be used
    runs = 0

    text = shiny::reactive(if (is.null(input$editor)) state$saved else input$editor)
    # (editors may add or drop the end of the last line)
    same_text = function(a, b) identical(sub("\\s+$", "", gsub("\r", "", a)), sub("\\s+$", "", gsub("\r", "", b)))
    changed = shiny::reactive(!same_text(text(), state$saved))
    notify = function(message, type = "error") shiny::showNotification(message, type = type, duration = 8)

    # ---- the file ----

    disk_time = if (is.null(file)) NA else file.mtime(file)

    set_editor = function(new_text)
    {
      if (use_ace)
        shinyAce::updateAceEditor(session, "editor", value = if (nzchar(new_text)) new_text else " ")
      else
        shiny::updateTextAreaInput(session, "editor", value = new_text)
    }

    output$file_status = shiny::renderUI(shiny::p(
      shiny::strong(if (is.null(state$file)) "Not saved yet" else basename(state$file)),
      if (changed() && !is.null(state$file)) shiny::span(class = "text-muted", "(changed since it was saved)")))

    pending_open = NULL
    open_now = function()
    {
      choice = pending_open
      pending_open <<- NULL
      if (choice$example)
      {
        new_text = app_read_file(ilike_example_files()[[choice$name]])
        state$file = NULL
        disk_time <<- NA
        shiny::updateTextInput(session, "save_name", value = choice$name)
      }
      else
      {
        path = file.path(directory, choice$name)
        if (!file.exists(path))
          return(notify(paste("There is no file", choice$name, "in the folder any more.")))
        new_text = app_read_file(path)
        state$file = path
        disk_time <<- file.mtime(path)
        shiny::updateTextInput(session, "save_name", value = choice$name)
      }
      state$saved = new_text
      state$check = NULL
      state$proposal = NULL
      state$last_proposal = NULL
      set_editor(new_text)
      shiny::updateSelectInput(session, "open_file", selected = "")
      shiny::updateSelectInput(session, "open_example", selected = "")
    }
    shiny::observeEvent(input$open,
    {
      from_file = nzchar(input$open_file)
      if (from_file && nzchar(input$open_example))
        return(notify("Choose either a file or an example, not both."))
      if (!from_file && !nzchar(input$open_example))
        return(notify("Choose a file or an example to open."))
      pending_open <<- list(example = !from_file, name = if (from_file) input$open_file else input$open_example)
      if (changed())
        shiny::showModal(shiny::modalDialog("The text in the editor has changes that are not saved. Opening another file loses them.",
          footer = shiny::tagList(shiny::modalButton("Cancel"), shiny::actionButton("open_anyway", "Open anyway"))))
      else
        open_now()
    })
    shiny::observeEvent(input$open_anyway, { shiny::removeModal(); open_now() })
    if (!is.null(file))
      shiny::updateTextInput(session, "save_name", value = basename(file))

    pending_save = NULL
    save_now = function()
    {
      path = pending_save
      pending_save <<- NULL
      new_text = text()
      problem = tryCatch(suppressWarnings({ app_write_file(new_text, path); NULL }), error = conditionMessage)
      if (!is.null(problem))
        return(notify(paste("The file could not be saved:", problem)))
      state$file = path
      state$saved = new_text
      disk_time <<- file.mtime(path)
      shiny::updateSelectInput(session, "open_file", choices = c("Choose a file" = "", app_directory_files(directory)))
      notify(paste("Saved", basename(path)), "message")
    }
    shiny::observeEvent(input$save,
    {
      name = trimws(input$save_name)
      if (!nzchar(name))
        return(notify("Give a name to save the file as."))
      if (basename(name) != name)
        return(notify("Give a file name only: the file is saved in the folder shown."))
      if (!grepl("\\.ilike$", name))
        name = paste0(name, ".ilike")
      folder_of_file = if (is.null(state$file)) directory else dirname(state$file)
      path = file.path(folder_of_file, name)
      pending_save <<- path
      # the open file is written back; any other file, or the open one changed
      # by another program since, only when the user says so
      own = !is.null(state$file) && identical(path, state$file)
      if (file.exists(path) && (!own || !identical(file.mtime(path), disk_time)))
        shiny::showModal(shiny::modalDialog(
          if (own) paste(name, "has been changed by another program since it was opened here. Saving replaces it.")
          else paste("There is already a file", name, "in the folder. Saving replaces it."),
          footer = shiny::tagList(shiny::modalButton("Cancel"), shiny::actionButton("save_anyway", "Replace it"))))
      else
        save_now()
    })
    shiny::observeEvent(input$save_anyway, { shiny::removeModal(); save_now() })

    # The file to compile: the open file, or, when the editor's text is not in
    # it, a copy beside it (so that imports and data are found), removed when
    # the worker ends
    model_file = function()
    {
      if (!nzchar(trimws(text())))
        stop("There is no model in the editor: open a file or write one.", call. = FALSE)
      if (!is.null(state$file) && file.exists(state$file) && !changed() && same_text(app_read_file(state$file), text()))
        return(list(path = state$file, temporary = FALSE))
      temporary_copy(text())
    }
    temporary_copy = function(contents)
    {
      place = if (is.null(state$file)) directory else dirname(state$file)
      path = tempfile(".ilike_app_", place, ".ilike")
      problem = tryCatch(suppressWarnings({ app_write_file(contents, path); NULL }), error = conditionMessage)
      if (!is.null(problem))
        stop("The app cannot write in the folder ", place, ": ", problem, call. = FALSE)
      list(path = normalizePath(path, "/"), temporary = TRUE)
    }
    display_name = function() if (is.null(state$file)) "model.ilike" else basename(state$file)

    # ---- the worker ----

    # (the same job outside the reactive values, for when the session ends)
    current = NULL
    chat_checks = list() # the assistant's checks at work
    finish_job = function()
    {
      if (!is.null(current) && current$model$temporary)
        unlink(current$model$path)
      current <<- NULL
      state$job = NULL
    }
    stop_job = function()
    {
      if (!is.null(current))
        app_stop_worker(current$process)
      finish_job()
    }
    start_job = function(kind, task, arguments, model, ...)
    {
      log = tempfile("log_", folder, ".txt")
      process = tryCatch(app_start_worker(task, arguments, dirname(model$path), log), error = function(e)
      {
        if (model$temporary)
          unlink(model$path)
        notify(paste("The R process could not be started:", conditionMessage(e)))
        NULL
      })
      if (is.null(process))
        return(invisible(NULL))
      current <<- list(kind = kind, process = process, log = log, model = model, name = display_name(), started = Sys.time(), ...)
      state$job = current
    }
    session$onSessionEnded(function()
    {
      if (!is.null(current))
      {
        app_stop_worker(current$process)
        if (current$model$temporary)
          unlink(current$model$path)
      }
      for (check in chat_checks)
      {
        app_stop_worker(check$process)
        unlink(check$path)
      }
      unlink(folder, recursive = TRUE)
    })

    shiny::observe(
    {
      job = state$job
      shiny::req(job)
      if (job$process$is_alive())
      {
        shiny::invalidateLater(300)
        return()
      }
      result = app_job_result(job$process, job$log, job$model, job$name)
      if (job$kind == "check")
        state$check = c(result, list(text = job$text))
      else
      {
        for (name in c("folder", "code", "name", "home"))
          result[[name]] = job[[name]]
        state$kept_folder = if (job$kept && !is.null(result$output)) job$folder
        downloaded <<- FALSE
        state$run = result
        if (result$ok)
          bslib::nav_select("tab", "Results", session = session)
      }
      finish_job()
    })

    # ---- check ----

    shiny::observeEvent(input$check,
    {
      if (identical(state$job$kind, "run"))
        return(notify("A run is going: wait for it to finish, or stop it, before checking."))
      stop_job()
      model = tryCatch(model_file(), error = function(e) { notify(conditionMessage(e)); NULL })
      shiny::req(model)
      state$check = NULL
      start_job("check", "app_task_check", list(file = model$path), model, text = text())
    })
    output$check_report = shiny::renderUI(
    {
      if (identical(state$job$kind, "check"))
        return(shiny::div(class = "alert alert-info", "Compiling. A new model takes some seconds."))
      check = state$check
      shiny::req(check)
      shiny::tagList(
        shiny::div(class = paste("alert app-report", if (check$ok) "alert-success" else "alert-danger"), check$message),
        if (!check$ok) ask_button("explain_check", "Explain this error"),
        if (!same_text(check$text, text())) shiny::p(class = "text-muted", "The text has changed since this check."))
    })

    # ---- run ----

    sections = shiny::reactive(
    {
      found = app_algorithm_sections(text())
      # sections the text alone does not show (those of imported files)
      check = state$check
      if (isTRUE(check$ok) && same_text(check$text, text()))
      {
        more = setdiff(check$algorithms, found$name)
        found = rbind(found, data.frame(name = more, entry = rep("MCMC", length(more)), count = rep(NA_real_, length(more))))
      }
      found
    })
    shiny::observe(
    {
      names = sections()$name
      selected = shiny::isolate(input$algorithm)
      shiny::updateSelectInput(session, "algorithm", choices = if (length(names) == 0) c("The only one" = "") else names,
                               selected = if (isTRUE(selected %in% names)) selected else names[1])
    })
    # The function and the number of particles follow the section, when it is
    # chosen or when what it says changes: not at every change of the text,
    # which would undo the user's own choice.
    filled_in = NULL
    shiny::observe(
    {
      found = sections()
      at = match(input$algorithm, found$name)
      now = if (length(at) == 1 && !is.na(at)) found[at, ]
            else if (nrow(found) == 0) data.frame(name = "", entry = attr(found, "alone"), count = NA_real_)
      shiny::req(now)
      now = as.list(now)
      if (identical(now, filled_in) || !nzchar(trimws(text())))
        return()
      filled_in <<- now
      shiny::updateSelectInput(session, "entry", selected = now$entry)
      if (!is.na(now$count))
        shiny::updateNumericInput(session, "particles", value = now$count)
    })

    settings = shiny::reactive(list(algorithm = input$algorithm, entry = input$entry, chains = input$chains, burn_in = input$burn_in,
                                    thin = input$thin, particles = input$particles, seed = input$seed, parallel = input$parallel,
                                    initial = input$initial, starts = input$starts, draws = input$draws, correct = input$correct,
                                    store = input$store, other = input$other))
    threads = shiny::reactive(if (isTRUE(input$parallel) && app_shows(input$entry, "parallel")) app_whole_number(input$threads, "The number of threads", 1) else NA)
    results_name = shiny::reactive(
    {
      name = trimws(if (is.null(input$results_name) || !app_keeps_folder(input$entry)) "" else input$results_name)
      if (basename(name) != name || name %in% c(".", ".."))
        stop("Give the results a folder name only: they are written in the model's folder.", call. = FALSE)
      name
    })

    output$code = shiny::renderUI(
    {
      shiny::req(input$entry)
      saved = !is.null(state$file) && !changed()
      place = if (is.null(state$file)) directory else dirname(state$file)
      code = tryCatch(app_run_code(input$entry, file.path(place, display_name()), app_run_arguments(settings()), threads(), results_name(),
                                   if (nzchar(results_name())) place, saved),
                      error = function(e) structure(conditionMessage(e), class = "problem"))
      if (inherits(code, "problem"))
        return(shiny::div(class = "alert alert-warning", unclass(code)))
      shiny::pre(class = "app-code", paste(code, collapse = "\n"))
    })

    start_run = function()
    {
      stop_job()
      state$stopped = FALSE
      prepared = tryCatch(
      {
        arguments = app_run_arguments(settings())
        name = results_name()
        number = threads()
        kept = nzchar(name)
        place = if (is.null(state$file)) directory else dirname(state$file)
        if (kept && file.exists(file.path(place, name)))
          stop("There is already something called ", name, " in the model's folder: give another name for the results.", call. = FALSE)
        list(arguments = arguments, name = name, threads = number, kept = kept, place = place, home = place, model = model_file())
      }, error = function(e) { notify(conditionMessage(e)); NULL })
      shiny::req(prepared)
      if (!prepared$kept)
      {
        # only the last run is held
        unlink(file.path(folder, paste0("run", runs)), recursive = TRUE)
        runs <<- runs + 1
        prepared$name = paste0("run", runs)
        prepared$place = folder
      }
      state$run = NULL
      state$kept_folder = NULL
      results = file.path(prepared$place, prepared$name)
      place = list(results_name = prepared$name, results_path = prepared$place, progress = TRUE)
      call = app_run_call(input$entry, prepared$model$path, c(prepared$arguments, place[app_shows(input$entry, names(place))]))
      start_job("run", "app_task_run", list(call = call, entry = input$entry, threads = prepared$threads, folder = results), prepared$model,
                folder = results, kept = prepared$kept, home = prepared$home, code = app_run_code(input$entry, display_name(), prepared$arguments, prepared$threads))
    }
    shiny::observeEvent(input$run,
    {
      if (identical(state$job$kind, "run"))
        shiny::showModal(shiny::modalDialog("A run is going. Stop it and start this one?",
          footer = shiny::tagList(shiny::modalButton("Cancel"), shiny::actionButton("run_anyway", "Stop it and run"))))
      else if (isTRUE(state$run$ok) && is.null(state$kept_folder) && !downloaded && !isTRUE(input$no_asking))
        shiny::showModal(shiny::modalDialog("The results of the last run are not kept: a new run deletes them. You can keep or download them on the Results tab.",
          shiny::checkboxInput("no_asking", "Do not ask again", FALSE, width = "100%"),
          footer = shiny::tagList(shiny::modalButton("Cancel"), shiny::actionButton("run_anyway", "Delete them and run", class = "btn-primary"))))
      else
        start_run()
    })
    shiny::observeEvent(input$run_anyway, { shiny::removeModal(); start_run() })
    shiny::observeEvent(input$stop,
    {
      if (!identical(state$job$kind, "run"))
        return(notify("Nothing is running.", "message"))
      kept = current$kept
      results = current$folder
      stop_job()
      state$stopped = TRUE
      if (kept && file.exists(results))
        notify(paste("What the run had written is left in", results), "message")
    })

    output$run_status = shiny::renderUI(
    {
      job = state$job
      if (identical(job$kind, "run"))
      {
        shiny::invalidateLater(500)
        progress = app_progress(job$log)
        percent = if (is.null(progress)) 0 else progress$percent
        return(shiny::div(
          shiny::p(paste0("Running for ", app_format_time(difftime(Sys.time(), job$started, units = "secs")), ". "),
                   if (is.null(progress)) "No progress reported (there is none while the model compiles, while chains run in parallel, while the results are read, or for the algorithms that report none)." else paste0(percent, "%, ", progress$text)),
          shiny::div(class = "progress", shiny::div(class = "progress-bar", style = paste0("width: ", percent, "%")))))
      }
      if (state$stopped)
        return(shiny::div(class = "alert alert-warning", "The run was stopped."))
      run = state$run
      shiny::req(run)
      shiny::tagList(
        shiny::div(class = paste("alert app-report", if (run$ok) "alert-success" else "alert-danger"),
                   if (run$ok) paste0("Finished in ", app_format_time(run$elapsed), ".") else run$message),
        if (!run$ok) ask_button("explain_run", "Explain this error"),
        if (length(run$warnings) > 0) shiny::div(class = "alert alert-warning app-report", paste(run$warnings, collapse = "\n")),
        if (length(run$log) > 0) shiny::tags$details(shiny::tags$summary("Messages"), shiny::pre(class = "app-code", paste(run$log, collapse = "\n"))))
    })

    # ---- results ----

    # (the whole result has been downloaded, so a new run loses nothing)
    downloaded = FALSE

    # Apart from the rest of the tab, so that keeping the results does not draw
    # it again and lose the plot chosen
    output$keeping = shiny::renderUI(
    {
      run = state$run
      shiny::req(isTRUE(run$ok))
      kept = state$kept_folder
      where = if (!is.null(kept)) shiny::tagList(
          shiny::p("Kept in ", shiny::code(kept), " ", shiny::actionButton("show_folder", "Open the folder", class = "btn-sm")),
          shiny::p("To load them in R:"), shiny::pre(class = "app-code", app_load_code(run$entry, kept)))
        else if (is.null(run$output) || !app_keeps_folder(run$entry)) shiny::p("Not kept: this run has no results folder to keep. To keep its result, download it as an .rds file.")
        else shiny::tagList(
          shiny::p("Not kept: these results are deleted at the next run, or when this page is closed."),
          shiny::div(class = "d-flex align-items-end gap-2 mb-3",
                     shiny::textInput("keep_name", "Keep them beside the model, in a folder called", value = app_free_name(run$home)),
                     shiny::actionButton("keep", "Keep", class = "btn-primary btn-sm mb-3")))
      bslib::card(bslib::card_header("Working with these results elsewhere"), where,
        shiny::div(class = "d-flex flex-wrap gap-2",
          if (!is.null(run$output)) shiny::downloadButton("save_sample", if (run$entry == "KF") "Means and SDs (CSV)" else if (run$entry == "maximise" && !app_has_targets(run)) "Path (CSV)" else "Sample (CSV)", class = "btn-sm"),
          shiny::downloadButton("save_rds", "Everything, for R (.rds)", class = "btn-sm")),
        shiny::p(class = "small text-muted mb-0", "The CSV file opens in Python, Julia, Excel and so on. Read the .rds file in R by readRDS(): it also has what the function returned."))
    })
    # (at the top of the tab, since the card is below the plot and the tables)
    output$kept_line = shiny::renderUI(
    {
      shiny::req(isTRUE(state$run$ok))
      shiny::p(class = "text-muted", if (is.null(state$kept_folder)) "These results are not kept yet. " else "These results are kept. ",
               shiny::tags$a(href = "#keep_results", if (is.null(state$kept_folder)) "Keep or download them" else "Load or download them"))
    })
    shiny::observeEvent(input$keep,
    {
      run = state$run
      shiny::req(isTRUE(run$ok), run$output, app_keeps_folder(run$entry), is.null(state$kept_folder))
      kept = tryCatch(app_keep_results(run$folder, run$home, input$keep_name), error = function(e) { notify(conditionMessage(e)); NULL })
      shiny::req(kept)
      state$kept_folder = kept
      notify(paste("The results are kept in", kept), "message")
    })
    download_name = function(what) paste0(sub("\\.ilike$", "", state$run$name), "_", state$run$entry, "_", what)
    # (a long sample takes some seconds to write, and the page waits)
    with_notice = function(write)
    {
      notice = shiny::showNotification("Writing the file.", duration = NULL, session = session)
      on.exit(shiny::removeNotification(notice, session = session))
      write
    }
    output$save_sample = shiny::downloadHandler(
      filename = function() download_name(if (state$run$entry == "maximise" && !app_has_targets(state$run)) "path.csv" else "sample.csv"),
      content = function(path) with_notice(utils::write.csv(state$run$output, path, row.names = FALSE)))
    output$save_rds = shiny::downloadHandler(
      filename = function() download_name("results.rds"),
      content = function(path)
      {
        with_notice(saveRDS(app_whole_result(state$run), path))
        downloaded <<- TRUE
      })
    # The tables shown, by title, with all their digits and rows
    current_tables = shiny::reactive(
    {
      run = state$run
      shiny::req(isTRUE(run$ok))
      target = if (!app_has_targets(run)) NA else { shiny::req(input$target); as.numeric(input$target) }
      shiny::req(is.na(target) || target %in% run$output$Target)
      app_run_tables(run, target)
    })
    # (no algorithm has more than two)
    lapply(1:2, function(i) output[[paste0("save_table_", i)]] = shiny::downloadHandler(
      filename = function() download_name(paste0(gsub("[^a-z]+", "_", tolower(names(current_tables())[i])), ".csv")),
      content = function(path) utils::write.csv(current_tables()[[i]], path, row.names = FALSE)))
    table_button = function(i) shiny::div(class = "mb-3", shiny::downloadButton(paste0("save_table_", i), "This table (CSV)", class = "btn-sm"))

    output$results = shiny::renderUI(
    {
      run = state$run
      if (is.null(run) || !run$ok)
        return(shiny::p("Results are shown here when a run has finished."))
      missing = app_missing_for_results(run$entry)
      # (uiOutput() has no box of its own for the link at the top to go to)
      keeping = shiny::div(id = "keep_results", shiny::uiOutput("keeping"))
      ask_about = shiny::tagList(shiny::uiOutput("kept_line"), ask_button("ask_results", "Ask about these results"))
      plot = shiny::tagList(shiny::plotOutput("plot", height = "60vh"), shiny::div(shiny::downloadButton("save_plot", "Save the plot")))
      if (run$entry == "MCMC")
      {
        parameters = levels(run$output$Parameter)
        bslib::layout_sidebar(
          sidebar = bslib::sidebar(
            shiny::selectInput("plot_kind", "Plot", app_mcmc_plots),
            shiny::selectizeInput("plot_parameters", "Parameters", parameters, selected = utils::head(parameters, 4), multiple = TRUE)),
          ask_about,
          if (is.null(missing)) plot else shiny::div(class = "alert alert-warning", missing),
          shiny::h5("Summary"), shiny::div(style = "overflow-x: auto", shiny::tableOutput("table")),
          table_button(1),
          shiny::p(class = "small text-muted", "ESS: the effective sample size, over all chains. Rhat: near 1 when the chains agree; above 1.05 they do not. ",
                   "Moved: the share of the stored iterations at which the value changed. The names are those of the variables, with the number of the element."),
          keeping)
      }
      else
      {
        kind = app_output_kinds[[run$entry]]
        targets = if (app_has_targets(run)) app_smc_targets(run$output) else character(0)
        choose_target = shiny::selectInput("target", "Target", targets, selected = utils::tail(targets, 1))
        plots = app_plots(run)
        # (the tables of the particles are made by the package that plots them)
        tables = is.null(missing) || !(kind %in% c("particles", "ensemble"))
        bslib::layout_sidebar(
          sidebar = bslib::sidebar(
            if (length(plots) > 0) shiny::tagList(shiny::selectInput("plot_kind", "Plot", plots),
                                                  shiny::selectInput("plot_parameter", "Parameter", app_plot_parameters(run))),
            if (length(targets) > 1) choose_target else shiny::div(style = "display: none", choose_target)),
          lapply(app_run_notes(run), shiny::p),
          ask_about,
          if (!is.null(missing)) shiny::div(class = "alert alert-warning", missing) else if (length(plots) > 0) plot,
          if (tables) shiny::uiOutput("tables"),
          if (tables) shiny::p(class = "small text-muted", switch(kind,
            particles = "Weighted by the particles' weights. ESS: the effective sample size of the weights.",
            ensemble = "The members of the ensemble have equal weights.",
            gaussians = "Mean and SD: given the data up to this time. PredictedMean and PredictedSD: given the data before it.",
            laplace = "SD: of the Gaussian at the mode, taken to the model's scale.",
            optimum = "Optimum: the last point. Average: the mean of the second half of the steps, better when the gradient is noisy. BestSeen: the best point of the whole search. SE: from the Hessian, or for saem and pgd from the observed information.",
            inla = "Q2.5, Q50 and Q97.5: the quantiles of the posterior of each element.")),
          keeping)
      }
    })

    current_plot = shiny::reactive(
    {
      run = state$run
      shiny::req(isTRUE(run$ok), input$plot_kind)
      if (run$entry == "MCMC")
      {
        shiny::req(input$plot_kind %in% app_mcmc_plots)
        shiny::validate(shiny::need(length(input$plot_parameters) > 0, "Choose a parameter."))
        shiny::req(all(input$plot_parameters %in% levels(run$output$Parameter)))
        app_mcmc_plot(run$output, input$plot_parameters, input$plot_kind)
      }
      else
      {
        shiny::req(input$plot_kind %in% app_plots(run), input$plot_parameter %in% app_plot_parameters(run))
        # (a run with no targets, such as INLA's, does not use this)
        target = if (!app_has_targets(run)) NA else { shiny::req(input$target); as.numeric(input$target) }
        shiny::req(is.na(target) || target %in% run$output$Target)
        app_run_plot(run, input$plot_kind, input$plot_parameter, target)
      }
    })
    output$plot = shiny::renderPlot(current_plot())
    output$save_plot = shiny::downloadHandler(
      filename = function() paste0("ilike_", input$plot_kind, ".pdf"),
      content = function(path) ggplot2::ggsave(path, current_plot(), device = "pdf", width = 9, height = 7))
    output$table = shiny::renderTable(
    {
      run = state$run
      shiny::req(isTRUE(run$ok), run$entry == "MCMC")
      app_format_table(current_tables()[[1]])
    })
    # (the other algorithms have one table or two; a long one is cut short)
    most_rows = 200
    output$tables = shiny::renderUI(
    {
      run = state$run
      shiny::req(isTRUE(run$ok), run$entry != "MCMC")
      tables = current_tables()
      lapply(seq_along(tables), function(title) shiny::tagList(
        shiny::h5(names(tables)[title]),
        shiny::div(style = "overflow-x: auto", app_table_ui(app_format_table(utils::head(tables[[title]], most_rows)))),
        if (nrow(tables[[title]]) > most_rows) shiny::p(class = "small text-muted", paste("The first", most_rows, "of", nrow(tables[[title]]), "rows. The CSV file has them all.")),
        table_button(title)))
    })
    shiny::observeEvent(input$show_folder, utils::browseURL(state$kept_folder))

    # ---- the assistant (R/app_chat.R) ----

    editor_text = function() text() # (some tools have an argument called text)

    # What its tools do. They are called by ellmer, outside Shiny's reactive
    # code, so each is run in the session, reading without depending.
    in_session = function(expr) shiny::withReactiveDomain(session, shiny::isolate(expr))
    shared = function() !identical(input$chat_share, FALSE)
    not_shared = "The user has turned off reading what is in the app. Ask them to paste what you need, or to tick the box in the assistant's panel."

    assistant_tools = list(
      read_editor = function() in_session(
      {
        if (!shared()) not_shared
        else app_describe_editor(text(), if (is.null(state$file)) NULL else basename(state$file), changed(), state$proposal, state$last_proposal)
      }),
      read_last_check = function() in_session(
      {
        if (!shared()) not_shared
        else if (is.null(state$check)) "Nothing has been checked since the file was opened."
        else paste0(state$check$message, if (!same_text(state$check$text, text())) "\n(The text in the editor has changed since this check.)")
      }),
      read_last_run = function() in_session(
      {
        if (!shared()) not_shared
        else if (identical(state$job$kind, "run"))
          paste0("A run is going", if (!is.null(app_progress(state$job$log))) paste0(" (", app_progress(state$job$log)$percent, "%)"), ". Its results can be read when it has finished.")
        else if (state$stopped) "The user stopped the last run."
        else if (is.null(state$run)) "Nothing has been run yet."
        else app_describe_run(state$run)
      }),
      propose_file = function(text, explanation) in_session(
      {
        if (!nzchar(trimws(text)))
          "The proposed file is empty: give the complete text of the file."
        else if (same_text(text, editor_text()))
          "The proposed file is the same as the text in the editor."
        else
        {
          state$proposal = list(text = text, explanation = explanation)
          bslib::nav_select("tab", "Model", session = session)
          "The proposal is shown to the user beside the editor, as a list of changes. It is not in the editor: the user decides."
        }
      }),
      set_run_settings = function(algorithm = NULL, run_by = NULL, chains = NULL, starts = NULL, particles = NULL, burn_in = NULL, thin = NULL, seed = NULL,
                                  parallel = NULL, store = NULL, initial_values = NULL, draws = NULL, correct = NULL, other = NULL) in_session(
      {
        given = Filter(Negate(is.null), list(algorithm = algorithm, chains = chains, starts = starts, particles = particles, burn_in = burn_in, thin = thin,
                                             seed = seed, parallel = parallel, store = store, initial = initial_values, draws = draws,
                                             correct = correct, other = other))
        found = sections()
        problem = NULL
        if (length(given) == 0 && is.null(run_by))
          problem = "No setting was given."
        else if (!is.null(algorithm) && !(algorithm %in% found$name))
          problem = paste0("The file in the editor has no algorithm section called ", algorithm, ". It has: ", paste(found$name, collapse = ", "), ".")
        else if (!is.null(run_by) && !(run_by %in% app_entry_labels))
          problem = paste0("The app does not run ", run_by, ". run_by is one of: ", paste(app_entry_labels, collapse = ", "), ".")
        else
        {
          entry = if (!is.null(run_by)) run_by else if (is.null(algorithm)) input$entry else found$entry[match(algorithm, found$name)]
          problem = tryCatch({ app_run_arguments(utils::modifyList(settings(), c(given, list(entry = entry)))); NULL }, error = conditionMessage)
        }
        if (is.null(problem))
        {
          if (!is.null(algorithm))
          {
            shiny::updateSelectInput(session, "algorithm", selected = algorithm)
            # (so that choosing the section does not fill in its own choices over these)
            filled_in <<- as.list(found[match(algorithm, found$name), ])
          }
          shiny::updateSelectInput(session, "entry", selected = entry)
          for (name in intersect(names(given), c("chains", "starts", "particles", "burn_in", "thin", "seed", "draws")))
            shiny::updateNumericInput(session, name, value = given[[name]])
          if (!is.null(parallel)) shiny::updateCheckboxInput(session, "parallel", value = isTRUE(parallel))
          if (!is.null(correct)) shiny::updateCheckboxInput(session, "correct", value = isTRUE(correct))
          if (!is.null(initial_values)) shiny::updateTextAreaInput(session, "initial", value = initial_values)
          if (!is.null(store)) shiny::updateTextInput(session, "store", value = store)
          if (!is.null(other)) shiny::updateTextAreaInput(session, "other", value = other)
          bslib::nav_select("tab", "Run", session = session)
          "The settings are filled in on the Run tab. Nothing has been started: the user presses Run."
        }
        else paste("Nothing was changed.", problem)
      }),
      check_ilike_model = function(text) in_session(
      {
        model = tryCatch(temporary_copy(text), error = function(e) conditionMessage(e))
        if (is.character(model)) paste("ERROR:", model)
        else
        {
          log = tempfile("log_", folder, ".txt")
          process = app_start_worker("app_task_check", list(file = model$path), dirname(model$path), log)
          chat_checks[[model$path]] <<- list(process = process, path = model$path)
          app_when_done(process, function(late)
          {
            result = app_job_result(process, log, model, "model.ilike")
            unlink(model$path)
            chat_checks[[model$path]] <<- NULL
            if (late) "ERROR: the file was still compiling after five minutes, so the check was stopped." else result$message
          })
        }
      }))

    # The chat is made when the panel is first opened: it fetches the book
    chat_started = FALSE
    start_chat = function()
    {
      if (chat_started)
        return(TRUE)
      problem = app_missing_for_chat()
      if (is.null(problem))
      {
        notice = shiny::showNotification("Getting the documentation for the assistant.", duration = NULL, session = session)
        on.exit(shiny::removeNotification(notice, session = session))
        problem = tryCatch(
        {
          client = app_chat_client(assistant, assistant_tools)
          shinychat::chat_server("chat", client, history = FALSE, session = session)
          NULL
        }, error = function(e) paste("The assistant could not be started:", conditionMessage(e)))
      }
      chat_started <<- is.null(problem)
      state$chat_problem = if (is.null(problem)) app_missing_key(assistant$chat) else problem
      chat_started
    }
    ask_button = function(id, label) if (!is.null(assistant)) shiny::div(shiny::actionButton(id, label, class = "btn-sm"))
    ask = function(question)
    {
      bslib::toggle_sidebar("chat_panel", open = TRUE, session = session)
      if (start_chat())
        shinychat::update_chat_user_input("chat", value = question, submit = TRUE, session = session)
    }
    if (!is.null(assistant))
    {
      shiny::observeEvent(input$chat_panel, if (isTRUE(input$chat_panel)) start_chat())
      output$chat_problem = shiny::renderUI(
      {
        shiny::req(state$chat_problem)
        shiny::div(class = "alert alert-warning app-report", state$chat_problem)
      })
      # (the text is in the question, since pressing the button asks to send it)
      shiny::observeEvent(input$explain_check, ask(paste0("Checking my file gave this error. What does it mean, and how do I fix it?\n\n```\n", app_shorten(state$check$message), "\n```")))
      shiny::observeEvent(input$explain_run, ask(paste0("Running my file gave this error. What does it mean, and how do I fix it?\n\n```\n", app_shorten(state$run$message), "\n```")))
      shiny::observeEvent(input$ask_results, ask(paste0("These are the results of my run. Did it work well, and what should I change if not?\n\n```\n", app_shorten(app_describe_run(state$run)), "\n```")))
    }

    output$proposal = shiny::renderUI(
    {
      proposal = state$proposal
      shiny::req(proposal)
      bslib::card(
        bslib::card_header("The assistant proposes these changes"),
        shiny::p(proposal$explanation),
        app_diff_ui(text(), proposal$text),
        shiny::div(shiny::actionButton("accept_proposal", "Accept", class = "btn-primary btn-sm"), " ",
                   shiny::actionButton("reject_proposal", "Reject", class = "btn-sm"),
                   shiny::span(class = "small text-muted", " Accepting changes the text in the editor, not the saved file.")))
    })
    shiny::observeEvent(input$accept_proposal,
    {
      shiny::req(state$proposal)
      set_editor(state$proposal$text)
      state$proposal = NULL
      state$last_proposal = "accepted"
    })
    shiny::observeEvent(input$reject_proposal,
    {
      state$proposal = NULL
      state$last_proposal = "rejected"
    })
  }
}
