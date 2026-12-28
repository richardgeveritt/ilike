# Help with writing ilike files from AI assistants (dev/interface.md, "AI
# assistants"): a checker that any assistant can call, the agent skill shipped
# in inst/skills/ilike, and a chat assistant built on ellmer that uses both.

#' Check that ilike files compile
#'
#' Compiles a model, given as files or as the text of one file, and reports
#' the result in a short form meant for AI assistants and scripts: \code{"OK"},
#' or the error with its file, line and column. The arguments of built-in
#' functions (moves, proposals, ...) are checked only when an algorithm starts,
#' so a file that compiles can still fail when it is run.
#'
#' @param files The .ilike files to compile together.
#' @param text Instead of \code{files}, the text of one .ilike file. It is
#'   written to a file called \code{model.ilike} in \code{directory} and
#'   compiled there.
#' @param directory The folder in which \code{text} is written: files the model
#'   imports or reads by relative paths are looked for there.
#' @return A character string: \code{"OK: ..."} or \code{"ERROR: ..."}, with
#'   any warnings, and the attribute \code{ok} (\code{TRUE} or \code{FALSE}).
#' @examples
#' \dontrun{
#' check_ilike_model(system.file("extdata", "lang_model_schools.ilike", package = "ilike"))
#' }
#' @export
check_ilike_model = function(files = NULL, text = NULL, directory = file.path(tempdir(), "ilike_check"))
{
  if (is.null(files) == is.null(text))
    stop("Give either files or text.")
  if (!is.null(text))
  {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    files = file.path(directory, "model.ilike")
    writeLines(text, files)
  }
  compile_and_report(files)$report
}

# The files compiled, with the report check_ilike_model() returns, and the
# recipe (NULL after an error) and what was printed (the compiler's messages),
# which ilike_app() uses.
compile_and_report = function(files)
{
  recipe = NULL
  warnings = character(0)
  error = NULL
  printed = utils::capture.output(withCallingHandlers(
    tryCatch(recipe <- compile(files), error = function(e) error <<- conditionMessage(e)),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage")))
  result = if (is.null(error)) paste0("OK: ", paste(basename(files), collapse = ", "), " compiled.")
           else paste0("ERROR: ", error)
  if (length(warnings) > 0)
    result = paste0(result, "\nWarnings:\n", paste("-", unique(warnings), collapse = "\n"))
  list(report = structure(result, ok = is.null(error)), recipe = recipe, printed = printed)
}

#' Install the ilike skill for AI coding agents
#'
#' Copies the agent skill that ships with ilike (a \code{SKILL.md} file and a
#' script that checks model files) into a folder that an AI coding agent reads
#' skills from. The skill tells the agent where the ilike documentation is,
#' which example files to start from, and to check every file it writes with
#' \code{\link{check_ilike_model}}.
#'
#' Agents read skills from different folders: for Claude Code, a skill for all
#' your projects goes in \code{~/.claude/skills} and one for a single project in
#' \code{.claude/skills} inside it; see your agent's documentation for others.
#'
#' @param path The folder of skills. The skill is written to \code{path/ilike}.
#' @param overwrite If TRUE, replace a skill already installed there (for
#'   example after updating the package).
#' @return The folder the skill was written to, invisibly.
#' @examples
#' \dontrun{
#' install_ilike_skill("~/.claude/skills")
#' }
#' @export
install_ilike_skill = function(path, overwrite = FALSE)
{
  source = system.file("skills", "ilike", package = "ilike")
  if (source == "")
    stop("The ilike skill is not in this installation of ilike.")
  target = file.path(path.expand(path), "ilike")
  if (dir.exists(target))
  {
    if (!overwrite)
      stop("A skill is already installed in ", target, ": use overwrite = TRUE to replace it.")
    unlink(target, recursive = TRUE)
  }
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  file.copy(list.files(source, full.names = TRUE), target, recursive = TRUE)
  message("Installed the ilike skill in ", target, ".")
  invisible(target)
}

ilike_documentation_url = "https://richardgeveritt.github.io/ilike_documentation"

# The book as one markdown file ("core" or "full", written by the book's
# _llms.R). Fetched from the book's site, and kept in the cache so that it is
# still there when offline; NULL if it has never been fetched.
ilike_documentation_text = function(which = c("core", "full"))
{
  which = match.arg(which)
  name = paste0("llms-", which, ".txt")
  cache = file.path(tools::R_user_dir("ilike", "cache"), "assistant")
  cached = file.path(cache, name)
  text = tryCatch(suppressWarnings(readLines(url(paste(ilike_documentation_url, name, sep = "/")), warn = FALSE, encoding = "UTF-8")),
                  error = function(e) NULL)
  if (!is.null(text) && length(text) > 0)
  {
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    writeLines(text, cached)
  }
  else if (file.exists(cached))
    text = readLines(cached, warn = FALSE, encoding = "UTF-8")
  else
    return(NULL)
  paste(text, collapse = "\n")
}

# The example files installed with the package: they compile with this version.
ilike_example_files = function()
{
  files = list.files(system.file("extdata", package = "ilike"), pattern = "\\.ilike$", full.names = TRUE)
  stats::setNames(files, basename(files))
}

ilike_list_examples = function()
{
  files = ilike_example_files()
  first = vapply(files, function(f)
  {
    line = readLines(f, n = 1, warn = FALSE)
    if (length(line) == 1 && grepl("^//", line)) sub("^//\\s*", "", line) else ""
  }, character(1))
  paste0(names(files), ifelse(first == "", "", paste0(": ", first)), collapse = "\n")
}

ilike_read_example = function(name)
{
  files = ilike_example_files()
  if (!(name %in% names(files)))
    return(paste0("No example called ", name, ". The examples are:\n", ilike_list_examples()))
  paste(readLines(files[[name]], warn = FALSE), collapse = "\n")
}

# The sections of the book (split at its headings) that mention the words of
# the query most often, best first.
ilike_search_documentation = function(query, full_text, sections = 3, characters = 6000)
{
  if (is.null(full_text))
    return("The documentation could not be fetched (no internet connection?).")
  lines = strsplit(full_text, "\n", fixed = TRUE)[[1]]
  in_code = cumsum(grepl("^```", lines)) %% 2 == 1
  starts = which(grepl("^#+ ", lines) & !in_code)
  ends = c(starts[-1] - 1, length(lines))
  texts = mapply(function(a, b) paste(lines[a:b], collapse = "\n"), starts, ends)
  terms = unique(tolower(strsplit(query, "[^[:alnum:]_]+")[[1]]))
  terms = terms[nchar(terms) > 1]
  if (length(terms) == 0)
    return("Give some words to search for.")
  # Sections that contain more of the words come first (a word in the heading
  # counts double); among those, the ones that use them more often, with a
  # logarithm so that one word repeated in a long section does not win.
  lower = tolower(texts)
  score = vapply(seq_along(texts), function(i)
  {
    counts = vapply(terms, function(term) lengths(regmatches(lower[i], gregexpr(term, lower[i], fixed = TRUE))), numeric(1))
    heading = vapply(terms, function(term) grepl(term, tolower(lines[starts[i]]), fixed = TRUE), logical(1))
    if (sum(counts) == 0) 0 else 100 * (sum(counts > 0) + sum(heading)) + sum(log1p(counts))
  }, numeric(1))
  best = order(score, decreasing = TRUE)
  best = utils::head(best[score[best] > 0], sections)
  if (length(best) == 0)
    return(paste0("Nothing in the documentation matches \"", query, "\"."))
  paste(vapply(best, function(i) substr(texts[i], 1, characters), character(1)), collapse = "\n\n---\n\n")
}

ilike_assistant_prompt = function(documentation, check_models, in_app = FALSE)
{
  skill = readLines(system.file("skills", "ilike", "SKILL.md", package = "ilike"), warn = FALSE)
  rules = paste(skill[grep("^## Rules", skill):length(skill)], collapse = "\n")
  paste(c(
    "You help users of ilike, an R package for Bayesian computation with intractable likelihoods, to write .ilike files (models, data and the settings of inference algorithms) and the R code that runs them and loads their output.",
    "",
    "The ilike language is specific to ilike. It looks a little like Stan or BUGS but is neither, so never guess its syntax: take it from the documentation below, the example files (tools list_ilike_examples and read_ilike_example; they compile with the user's installed version of ilike) and the rest of the book (tool search_ilike_documentation). If the documentation and an example disagree, the example is right.",
    "",
    if (check_models) c(
      "Before you give the user an .ilike file, check it with the tool check_ilike_model, which compiles it with the user's installed ilike, and fix every error it reports. Say that you checked it. A file that compiles can still fail when the algorithm starts (the arguments of moves and proposals are checked then), so tell the user to run it briefly first, with a small number of iterations given as a constant.")
    else
      "You cannot compile files here, so tell the user that the file has not been checked, and that they should check it with ilike::check_ilike_model(\"model.ilike\").",
    "",
    if (in_app) app_assistant_prompt()
    else c(
      "Users who prefer not to write R code can use ilike_app(), an app in the browser that edits, checks and runs a file and plots the results (MCMC, SMC, importance sampling, filters, Laplace, INLA and maximise). You are not in that app: do not say that you started a run there.",
      "",
      "Give complete files rather than fragments, followed by the R code that runs them."),
    "",
    "When you are not sure that ilike can do something, say so instead of inventing syntax or arguments.",
    "",
    rules,
    "",
    if (!is.null(documentation)) c("# The ilike documentation: the language, models and distributions, and the syntax of every algorithm, move and setting", "", documentation)
  ), collapse = "\n")
}

# Stop unless the packages load. One that is installed but does not load (usually
# because a package it uses is older than the one it was built with) is reported
# as that, with R's own error: installing it again would not help.
check_assistant_packages = function(needed, caller = "ilike_assistant()")
{
  missing = needed[!vapply(needed, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(missing) > 0)
    stop(caller, " needs the package", if (length(missing) > 1) "s" else "", " ",
         paste(missing, collapse = " and "), ": install.packages(c(",
         paste0("\"", missing, "\"", collapse = ", "), ")).", call. = FALSE)
  for (p in needed)
  {
    problem = tryCatch({ loadNamespace(p); NULL }, error = conditionMessage)
    if (!is.null(problem))
      stop(caller, " needs the package ", p, ", which is installed but does not load. ",
           "A package it uses is probably out of date: run update.packages(ask = FALSE), ",
           "then restart R. The error was: ", problem, call. = FALSE)
  }
  invisible(NULL)
}

#' Chat with an AI assistant that knows ilike
#'
#' Starts a chat with a large language model that has the ilike documentation
#' and the example files that come with the package, and that checks the ilike
#' files it writes by compiling them in your R session
#' (\code{\link{check_ilike_model}}). The chat uses the \pkg{ellmer} package,
#' and your own account with the model's provider: you pay the provider for
#' what you use, and nothing goes to the authors of ilike. Set up the
#' provider's key as \pkg{ellmer} describes (for the default, Anthropic's
#' Claude, set the environment variable \code{ANTHROPIC_API_KEY}).
#'
#' The documentation is fetched from the book's website when the chat starts,
#' and kept for use offline. The part of the book that is needed to
#' write a file (the language, models and distributions, and the syntax of every
#' algorithm, move and setting: roughly 115,000 tokens) is put in the model's instructions;
#' with providers that cache instructions (\pkg{ellmer} does this for
#' Anthropic), only the first message of a chat pays for all of it. The rest
#' of the book is searched by the model when it needs it.
#'
#' The model can ask your R session to compile files that it has written:
#' compiling builds C++ code from the file, and the file may contain code in
#' C++ and R, so turn this off with \code{check_models = FALSE} if you do not
#' want the model's code compiled on your computer.
#'
#' @param chat The chat to use: an \pkg{ellmer} chat object (e.g.
#'   \code{ellmer::chat_openai()}, \code{ellmer::chat_ollama(model = ...)}),
#'   or a string naming a provider and model for \code{ellmer::chat()}, e.g.
#'   \code{"anthropic/claude-sonnet-4-5"}. If NULL, \code{ellmer::chat_anthropic()}.
#'   Its system prompt is replaced by the assistant's.
#' @param interface \code{"browser"} for a chat app in the browser (needs
#'   \pkg{shinychat}), \code{"console"} to chat in the R console, or
#'   \code{"none"} to return the chat object for use from code
#'   (\code{chat$chat("...")}).
#' @param documentation How much of the book to put in the model's
#'   instructions: \code{"core"} (what is needed to write
#'   a file), \code{"full"} (the whole book, roughly 300,000 tokens: only for
#'   models with large contexts), or \code{"none"} (the model searches the book
#'   when it needs to: cheaper per message, but it may miss things).
#' @param check_models If TRUE, the model can compile the files it writes in
#'   this R session, to check them.
#' @param save_chat For \code{interface = "browser"}: if TRUE, \pkg{shinychat}
#'   (version 0.5.0 or later) saves the conversation in a folder called
#'   \code{.shinychat} in the working directory, and the menu at the top left
#'   of the page opens the earlier ones again. The folder holds everything you
#'   and the model wrote, so you may want to keep it out of a shared project or
#'   a repository. If FALSE, nothing is saved. The other interfaces never save.
#' @return The \pkg{ellmer} chat object, invisibly.
#' @examples
#' \dontrun{
#' ilike_assistant()
#' ilike_assistant(save_chat = FALSE)
#' ilike_assistant(ellmer::chat_openai(), interface = "console")
#' }
#' @export
ilike_assistant = function(chat = NULL,
                           interface = c("browser", "console", "none"),
                           documentation = c("core", "full", "none"),
                           check_models = TRUE,
                           save_chat = TRUE)
{
  interface = match.arg(interface)
  documentation = match.arg(documentation)
  if (!isTRUE(save_chat) && !isFALSE(save_chat))
    stop("ilike_assistant: save_chat must be TRUE or FALSE.")
  check_assistant_packages(c("ellmer", if (interface == "browser") "shinychat"))
  chat = assistant_chat(chat, documentation, check_models)
  switch(interface,
         browser = assistant_browser(chat, save_chat),
         console = ellmer::live_console(chat))
  invisible(chat)
}

# The chat in the browser. ellmer::live_browser() has no way to turn off the
# history that shinychat saves (from 0.5.0) in .shinychat in the working
# directory, so without it the page is opened here, as live_browser() does.
# Older versions of shinychat have no history to turn off.
assistant_browser = function(chat, save_chat)
{
  if (save_chat || !("history" %in% names(formals(shinychat::chat_app))))
    return(ellmer::live_browser(chat))
  message("Chat in the browser; press Ctrl+C (Esc in RStudio) to quit. The conversation is not saved.")
  app = shinychat::chat_app(chat, history = FALSE, app_options = list(quiet = TRUE))
  tryCatch(shiny::runGadget(app), interrupt = function(condition) NULL)
}

# The chat, with its prompt and its tools. check_tool compiles the text of a
# file and returns the report (or a promise of it): ilike_app() gives one that
# does so in a process of its own.
assistant_chat = function(chat, documentation, check_models, in_app = FALSE,
                          check_tool = function(text) as.character(check_ilike_model(text = text)))
{
  full_text = ilike_documentation_text("full")
  in_prompt = switch(documentation, core = ilike_documentation_text("core"), full = full_text, none = NULL)
  if (documentation != "none" && is.null(in_prompt))
    warning("The ilike documentation could not be fetched from ", ilike_documentation_url,
            ", so the assistant has only the example files.", call. = FALSE)
  prompt = ilike_assistant_prompt(in_prompt, check_models, in_app)

  if (is.null(chat))
    chat = ellmer::chat_anthropic(system_prompt = prompt)
  else if (is.character(chat))
    chat = ellmer::chat(chat, system_prompt = prompt)
  else
    chat$set_system_prompt(prompt)

  chat$register_tool(ellmer::tool(
    function() ilike_list_examples(),
    name = "list_ilike_examples",
    description = "List the example .ilike files installed with ilike, with the first comment line of each. They compile with the user's version of ilike."))
  chat$register_tool(ellmer::tool(
    function(name) ilike_read_example(name),
    name = "read_ilike_example",
    description = "Read one of the example .ilike files installed with ilike.",
    arguments = list(name = ellmer::type_string("The file name, as list_ilike_examples gives it, e.g. \"lang_model_schools.ilike\"."))))
  chat$register_tool(ellmer::tool(
    function(query) ilike_search_documentation(query, full_text),
    name = "search_ilike_documentation",
    description = "Search the whole ilike book (MCMC moves, SMC and particle filter settings, state-space models, writing C++/R/Python/Julia functions, loading output) and return the sections that match best.",
    arguments = list(query = ellmer::type_string("Words to look for, e.g. \"adaptive random walk scale\"."))))
  if (check_models)
    chat$register_tool(ellmer::tool(
      check_tool,
      name = "check_ilike_model",
      description = "Compile the text of an .ilike file with the user's installed ilike. Returns \"OK\" or the error, with line and column. The first compile takes a few seconds.",
      arguments = list(text = ellmer::type_string("The complete text of the .ilike file."))))

  chat
}
