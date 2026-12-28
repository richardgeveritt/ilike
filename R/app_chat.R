# The assistant's panel in ilike_app() (dev/interface.md, "The chat help, built
# in"): the chat of ilike_assistant(), with tools that read what is in the app
# and propose changes. The tools themselves are in app_server(), which holds the
# state they read; here are their descriptions, what they say, and the panel.

# Added to the assistant's prompt when it runs in the app
app_assistant_prompt = function()
{
  c("You are in a panel of ilike_app(), an app in which the user edits an .ilike file (tab Model), runs it by MCMC(), SMC(), IS(), PF(), KF(), EnKF(), IENKI(), Laplace(), INLA() or maximise() (tab Run) and looks at the results (tab Results).",
    "",
    "- When the user speaks of \"my model\", \"this file\" or \"the error\", read it with read_editor, read_last_check or read_last_run before answering. Do not ask them to paste what you can read.",
    "- To change or write the file, check your version with check_ilike_model if you have it, then call propose_file with the complete text. The user sees the changes and accepts or rejects them; you cannot change the editor or a file on disk. Do not repeat the file in your reply: say briefly what you changed and why. Change only what is needed, and keep the user's comments and layout.",
    "- You cannot start or stop a run, and must never say that you did. set_run_settings fills in the Run tab; then tell the user to press Run. When they have run it, read_last_run gives the results.",
    "- Judge a run by the numbers read_last_run gives (R-hat, effective sample sizes, how often each value moved, the effective sample size at each target), and say which number a suggestion rests on. Treat a number that is missing as unknown.",
    "- To use the results elsewhere, the user can keep them in a folder or download them (CSV for other software, .rds for R) at the bottom of the Results tab. Results that are not kept are deleted at the next run.",
    "- The app shows the R code of each run, so give R code only when it is asked for.")
}

# NULL, or what to install
app_missing_for_chat = function()
{
  missing = Filter(function(p) !requireNamespace(p, quietly = TRUE), c("ellmer", "shinychat"))
  if (length(missing) == 0 && utils::packageVersion("shinychat") < "0.5.0")
    missing = "shinychat"
  if (length(missing) == 0)
    return(NULL)
  paste0("The assistant needs ellmer and shinychat (0.5.0 or later): install.packages(c(", paste0("\"", missing, "\"", collapse = ", "), ")), then start the app again.")
}

# What to do when the default provider has no key, or NULL
app_missing_key = function(chat)
{
  if (!is.null(chat) || nzchar(Sys.getenv("ANTHROPIC_API_KEY")))
    return(NULL)
  paste0("No key is set for the default provider, Anthropic. Put ANTHROPIC_API_KEY = ... in your .Renviron file and restart R, ",
         "or use another provider, for example ilike_app(chat = ellmer::chat_openai()). See ?ilike_assistant.")
}

# A session's chat. A chat object the user gave is copied, so that two pages do
# not share a conversation.
app_chat_client = function(assistant, tools)
{
  chat = assistant$chat
  if (inherits(chat, "Chat"))
    chat = chat$clone()
  chat = suppressMessages(assistant_chat(chat, assistant$documentation, assistant$check_models, in_app = TRUE, check_tool = tools$check_ilike_model))
  text = function(description, required = TRUE) ellmer::type_string(description, required = required)
  whole = function(description) ellmer::type_integer(description, required = FALSE)
  chat$register_tool(ellmer::tool(tools$read_editor, name = "read_editor",
    description = "Read the .ilike file in the app's editor: its name, whether it is saved, its algorithm sections, its text with line numbers (which are not part of the file), and what the user did with your last proposal."))
  chat$register_tool(ellmer::tool(tools$read_last_check, name = "read_last_check",
    description = "Read the result of the last time the user pressed Check: OK, or the error with its line and column."))
  chat$register_tool(ellmer::tool(tools$read_last_run, name = "read_last_run",
    description = "Read the last run: the R code, any error and warnings, and a summary of the results. For MCMC, each parameter's mean, SD, quantiles, effective sample size, R-hat and the share of iterations at which it moved. For the others, the log marginal likelihood or its estimate, the effective sample sizes of weighted particles, and the summary at the last target or time; for Laplace and INLA, the approximation; for maximise, the optimum, its objective and standard errors, and each start."))
  chat$register_tool(ellmer::tool(tools$propose_file, name = "propose_file",
    description = "Propose a new version of the file in the editor. The user sees the changes and accepts or rejects them; nothing changes until then.",
    arguments = list(text = text("The complete text of the file, without line numbers."),
                     explanation = text("One or two sentences for the user: what changes, and why."))))
  chat$register_tool(ellmer::tool(tools$set_run_settings, name = "set_run_settings",
    description = "Fill in inputs of the Run tab, for the user to look at before pressing Run. Give only those to change. This does not start a run. The number of iterations is in the file, not here.",
    arguments = list(
      algorithm = text("The algorithm section to run, by its name in the file.", FALSE),
      run_by = text("The function to run it by: MCMC, SMC, IS, PF, KF, EnKF, IENKI, Laplace, INLA or maximise. If left out, the one the section seems to be for.", FALSE),
      chains = whole("MCMC: the number of chains."),
      starts = whole("maximise, with optimiser moves and no initial_values: the number of starts drawn from the prior."),
      particles = whole("The number of particles (SMC, PF), importance points (IS) or ensemble members (EnKF, IENKI)."),
      burn_in = whole("MCMC: the first iterations of each chain to leave out."),
      thin = whole("MCMC: store one iteration in this many."),
      seed = whole("The seed."),
      parallel = ellmer::type_boolean("Run in parallel threads.", required = FALSE),
      store = text("MCMC, SMC and IS: the variables to store, separated by commas; empty for all.", FALSE),
      initial_values = text("Laplace, INLA and maximise: where the search starts, as R code, e.g. mu = 0, tau = 1. For maximise, one line for each start.", FALSE),
      draws = whole("Laplace: the number of draws from the approximation."),
      correct = ellmer::type_boolean("Laplace: weight the draws by the posterior.", required = FALSE),
      other = text("Other arguments of the function, as R code, e.g. constants = list(n_iter = 1000).", FALSE))))
  chat
}

# A promise of what finish(late) returns, called when the process has ended, or
# when it has been stopped for taking too long
app_when_done = function(process, finish, seconds = 300)
{
  end = Sys.time() + seconds
  promises::promise(function(resolve, reject)
  {
    look = function()
    {
      late = process$is_alive() && Sys.time() > end
      if (process$is_alive() && !late)
        return(later::later(look, 0.2))
      if (late)
        app_stop_worker(process)
      tryCatch(resolve(finish(late)), error = reject)
    }
    look()
  })
}

# ---- What the tools say ----

app_describe_editor = function(text, name, changed, proposal, last_proposal)
{
  lines = strsplit(text, "\r?\n")[[1]]
  sections = app_algorithm_sections(text)
  paste(c(
    if (is.null(name)) "File: not saved yet." else paste0("File: ", name, if (changed) " (with changes that are not saved)", "."),
    if (nrow(sections) > 0) paste0("Algorithm sections: ", paste0(sections$name, " (", sections$entry, ")", collapse = ", "), "."),
    if (!is.null(proposal)) "Your proposal is waiting for the user to accept or reject it; the text below is without it."
    else if (!is.null(last_proposal)) paste0("The user ", last_proposal, " your last proposal."),
    "",
    if (!nzchar(trimws(text))) "The editor is empty." else sprintf("%4d  %s", seq_along(lines), lines)), collapse = "\n")
}

app_describe_table = function(table, most = 40)
{
  shown = app_format_table(utils::head(table, most))
  c(paste(names(shown), collapse = " | "), do.call(paste, c(unname(as.list(shown)), sep = " | ")),
    if (nrow(table) > most) paste("... and", nrow(table) - most, "more parameters"))
}

app_describe_run = function(run)
{
  results = if (!run$ok) c("The run failed:", run$message)
  else tryCatch(
  {
    if (run$entry == "MCMC")
    {
      table = app_mcmc_table(run$output, run$chains)
      # the worst first, so that they are among those shown
      table = table[order(table$ESS, na.last = FALSE), ]
      c(paste0(attr(run$output, "nChains"), " chains of ", attr(run$output, "nIterations"), " stored iterations (after a burn-in of ",
               attr(run$output, "nBurnin"), ", one stored in ", attr(run$output, "nThin"), "). ",
               "ESS is over all chains; Moved is the share of stored iterations at which the value changed. Lowest ESS first."),
        app_describe_table(table))
    }
    else
      app_describe_results(run)
  }, error = function(e) paste("The results could not be summarised:", conditionMessage(e)))
  paste(c("R code:", run$code, "", if (run$ok) paste0("Finished in ", app_format_time(run$elapsed), "."),
          if (length(run$warnings) > 0) c("Warnings:", paste("-", run$warnings)), results), collapse = "\n")
}

app_shorten = function(text, most = 6000) if (nchar(text) > most) paste0(substr(text, 1, most), "\n...") else text

# ---- The changes of a proposal ----

# The lines of two texts, each "same", "removed" or "added": the longest common
# subsequence, after the lines that agree at both ends
app_line_diff = function(old, new)
{
  split = function(text) strsplit(sub("\\s+$", "", gsub("\r", "", text)), "\n", fixed = TRUE)[[1]]
  a = split(old)
  b = split(new)
  shortest = min(length(a), length(b))
  start = if (shortest == 0) 0 else sum(cumprod(a[seq_len(shortest)] == b[seq_len(shortest)]))
  rest = shortest - start
  end = if (rest == 0) 0 else sum(cumprod(rev(a)[seq_len(rest)] == rev(b)[seq_len(rest)]))
  middle_a = a[seq_len(length(a) - start - end) + start]
  middle_b = b[seq_len(length(b) - start - end) + start]
  n = length(middle_a)
  m = length(middle_b)
  kind = character(0)
  line = character(0)
  if (n == 0 || m == 0 || n*m > 1e6)
  {
    kind = c(rep("removed", n), rep("added", m))
    line = c(middle_a, middle_b)
  }
  else
  {
    common = matrix(0, n + 1, m + 1)
    for (i in n:1)
      for (j in m:1)
        common[i, j] = if (middle_a[i] == middle_b[j]) common[i + 1, j + 1] + 1 else max(common[i + 1, j], common[i, j + 1])
    i = 1
    j = 1
    while (i <= n || j <= m)
    {
      if (i <= n && j <= m && middle_a[i] == middle_b[j])
      {
        kind = c(kind, "same"); line = c(line, middle_a[i]); i = i + 1; j = j + 1
      }
      else if (j > m || (i <= n && common[i + 1, j] >= common[i, j + 1]))
      {
        kind = c(kind, "removed"); line = c(line, middle_a[i]); i = i + 1
      }
      else
      {
        kind = c(kind, "added"); line = c(line, middle_b[j]); j = j + 1
      }
    }
  }
  data.frame(kind = c(rep("same", start), kind, rep("same", end)),
             line = c(a[seq_len(start)], line, a[seq_len(end) + length(a) - end]))
}

app_diff_ui = function(old, new, context = 3)
{
  diff = app_line_diff(old, new)
  changed = which(diff$kind != "same")
  near = unique(unlist(lapply(changed, function(i) max(1, i - context):min(nrow(diff), i + context))))
  rows = list()
  last = 0
  for (i in sort(near))
  {
    if (i > last + 1)
      rows = c(rows, list(shiny::div(class = "text-muted", "...")))
    sign = switch(diff$kind[i], same = "  ", added = "+ ", removed = "- ")
    rows = c(rows, list(shiny::div(class = switch(diff$kind[i], same = NULL, added = "app-added", removed = "app-removed"), paste0(sign, diff$line[i]))))
    last = i
  }
  if (last < nrow(diff) && last > 0)
    rows = c(rows, list(shiny::div(class = "text-muted", "...")))
  if (length(rows) == 0)
    rows = list(shiny::div("No line differs from the text in the editor now."))
  shiny::tags$pre(class = "app-diff", rows)
}

# ---- The panel ----

app_chat_ui = function()
{
  bslib::sidebar(id = "chat_panel", title = "Assistant", position = "right", open = "closed", width = 380,
    shiny::uiOutput("chat_problem"),
    if (is.null(app_missing_for_chat()))
      shinychat::chat_ui("chat", placeholder = "Ask about your model", show_history = FALSE, width = "100%",
                         height = "max(280px, calc(100vh - 400px))", fill = FALSE),
    shiny::checkboxInput("chat_share", "It may read the editor, the last check and the last run", TRUE, width = "100%"),
    shiny::div(class = "small text-muted", "What you write, and what it reads, is sent to the model's provider, on your own account."))
}
