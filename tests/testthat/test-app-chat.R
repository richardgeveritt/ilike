# The assistant's panel in ilike_app() (R/app_chat.R). Its tools are called as
# functions, and through ellmer with a stand-in for the model
# (helper-app-chat.R); no provider is needed.

skip_without_app_chat = function()
{
  for (package in c("shiny", "bslib", "callr", "ellmer", "shinychat", "promises", "later", "httpuv", "jsonlite"))
    skip_if_not_installed(package)
  skip_if(utils::packageVersion("shinychat") < "0.5.0")
}

no_book = list(chat = NULL, documentation = "none", check_models = TRUE)

chat_test_inputs = list(entry = "MCMC", algorithm = "mcmc", chains = 2, burn_in = 0, thin = 1, particles = 500, seed = 1, parallel = FALSE,
                        threads = 2, store = "", results_name = "", other = "", chat_share = TRUE)

test_that("the changes between two texts are found, and give back both texts", {
  diff = ilike:::app_line_diff("a\nb\nc\nd", "a\nx\nc\nd\ne")
  expect_equal(diff, data.frame(kind = c("same", "removed", "added", "same", "same", "added"), line = c("a", "b", "x", "c", "d", "e")))
  set.seed(1)
  for (i in 1:30)
  {
    old = sample(letters[1:4], sample(1:12, 1), TRUE)
    new = sample(letters[1:4], sample(1:12, 1), TRUE)
    diff = ilike:::app_line_diff(paste(old, collapse = "\n"), paste(new, collapse = "\n"))
    expect_identical(diff$line[diff$kind != "added"], old)
    expect_identical(diff$line[diff$kind != "removed"], new)
  }
  expect_equal(ilike:::app_line_diff("", "a\nb")$kind, c("added", "added"))
  expect_true(all(ilike:::app_line_diff("a\nb", "a\nb\n")$kind == "same"))
})

test_that("the app's prompt is given in the app only", {
  outside = ilike:::ilike_assistant_prompt(NULL, TRUE)
  inside = ilike:::ilike_assistant_prompt(NULL, TRUE, in_app = TRUE)
  expect_match(outside, "You are not in that app", fixed = TRUE)
  expect_no_match(outside, "propose_file", fixed = TRUE)
  expect_match(inside, "propose_file", fixed = TRUE)
  expect_no_match(inside, "You are not in that app", fixed = TRUE)
  expect_match(inside, "Rules that are easy to get wrong", fixed = TRUE)
})

test_that("a missing key is explained, for the default provider only", {
  withr::local_envvar(ANTHROPIC_API_KEY = "")
  expect_match(ilike:::app_missing_key(NULL), "ANTHROPIC_API_KEY", fixed = TRUE)
  expect_null(ilike:::app_missing_key("openai"))
  withr::local_envvar(ANTHROPIC_API_KEY = "dummy")
  expect_null(ilike:::app_missing_key(NULL))
})

test_that("ilike_app() checks its chat, and the panel can be left out", {
  skip_without_app_chat()
  expect_error(ilike::ilike_app(chat = 3), "chat must be", fixed = TRUE)
  expect_match(as.character(ilike:::app_ui("", tempdir(), FALSE, no_book)), "chat_panel", fixed = TRUE)
  expect_no_match(as.character(ilike:::app_ui("", tempdir(), FALSE)), "chat_panel", fixed = TRUE)
})

test_that("the tools read the app, and change nothing until the user accepts", {
  skip_without_app_workers()
  skip_without_app_chat()
  skip_if_not_installed("ggmcmc")
  work = tempfile("chat_test")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  work = normalizePath(work, "/")
  path = file.path(work, "model.ilike")
  file.copy(system.file("extdata", "lang_gaussian_posterior.ilike", package = "ilike"), path)
  before = readLines(path)
  shiny::testServer(ilike:::app_server(path, work, FALSE, no_book),
  {
    tools = assistant_tools
    do.call(session$setInputs, c(chat_test_inputs, list(editor = state$saved)))
    expect_match(tools$read_editor(), "File: model.ilike.", fixed = TRUE)
    expect_match(tools$read_editor(), "Algorithm sections: mcmc (MCMC), smc (SMC).", fixed = TRUE)
    expect_match(tools$read_editor(), "\n   3  data {", fixed = TRUE)
    expect_match(tools$read_last_check(), "Nothing has been checked", fixed = TRUE)
    expect_match(tools$read_last_run(), "Nothing has been run", fixed = TRUE)

    # a proposal
    new_text = sub("iterations(10000)", "iterations(2000)", state$saved, fixed = TRUE)
    expect_match(tools$propose_file(state$saved, "nothing"), "same as the text", fixed = TRUE)
    expect_null(state$proposal)
    expect_match(tools$propose_file(new_text, "fewer iterations"), "the user decides", fixed = TRUE)
    session$flushReact()
    expect_identical(state$proposal$text, new_text)
    expect_match(output$proposal$html, "+   termination = iterations(2000)", fixed = TRUE)
    expect_false(changed())
    expect_match(tools$read_editor(), "waiting for the user", fixed = TRUE)
    session$setInputs(reject_proposal = 1)
    expect_null(state$proposal)
    expect_match(tools$read_editor(), "The user rejected your last proposal.", fixed = TRUE)
    tools$propose_file(new_text, "fewer iterations")
    session$setInputs(accept_proposal = 1)
    expect_match(tools$read_editor(), "The user accepted your last proposal.", fixed = TRUE)
    expect_identical(readLines(path), before)

    # the run's settings: wrong ones change nothing, right ones start nothing
    expect_match(tools$set_run_settings(), "No setting was given", fixed = TRUE)
    expect_match(tools$set_run_settings(algorithm = "nuts"), "It has: mcmc, smc.", fixed = TRUE)
    expect_match(tools$set_run_settings(chains = 0L), "Nothing was changed. The number of chains", fixed = TRUE)
    expect_match(tools$set_run_settings(other = "seed = 2"), "Nothing was changed.", fixed = TRUE)
    expect_match(tools$set_run_settings(run_by = "HMC"), "The app does not run HMC", fixed = TRUE)
    expect_match(tools$set_run_settings(run_by = "Laplace", initial_values = "3"), "Nothing was changed.", fixed = TRUE)
    expect_match(tools$set_run_settings(algorithm = "smc", particles = 200L), "the user presses Run", fixed = TRUE)
    expect_null(state$job)

    # what a run gives
    session$setInputs(run = 1)
    expect_match(tools$read_last_run(), "A run is going", fixed = TRUE)
    end = Sys.time() + 120
    while (!is.null(state$job) && Sys.time() < end) { Sys.sleep(0.1); session$elapse(300) }
    said = tools$read_last_run()
    expect_match(said, "2 chains of 10000 stored iterations", fixed = TRUE)
    expect_match(said, "Parameter | Mean | SD", fixed = TRUE)
    expect_match(said, "theta_1 | ", fixed = TRUE)
    expect_match(said, "ilike::MCMC(\"model.ilike\"", fixed = TRUE)

    # the user's box turns the reading off
    session$setInputs(chat_share = FALSE)
    for (tool in c("read_editor", "read_last_check", "read_last_run"))
      expect_match(tools[[tool]](), "turned off reading", fixed = TRUE)
  })
})

test_that("the assistant reads, checks in another process and proposes, through ellmer", {
  skip_without_app_workers()
  skip_without_app_chat()
  work = tempfile("chat_test")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE))
  work = normalizePath(work, "/")
  broken = "model {\n  x ~ norm(0, 1\n}\nalgorithm mcmc {\n  move m = metropolis(norm_rw(x, 1))\n  termination = iterations(100)\n}"
  mended = sub("norm(0, 1\n", "norm(0, 1)\n", broken, fixed = TRUE)
  # reads the file, checks it as it is, checks the mended one, proposes it
  model = stand_in_model(function(messages)
  {
    results = stand_in_tool_results(messages)
    switch(length(results) + 1,
           list(tool = "read_editor", arguments = structure(list(), names = character(0))),
           list(tool = "check_ilike_model", arguments = list(text = broken)),
           list(tool = "check_ilike_model", arguments = list(text = mended)),
           list(tool = "propose_file", arguments = list(text = mended, explanation = "A bracket was missing.")),
           "Done.")
  })
  on.exit(model$server$stop(), add = TRUE)
  assistant = list(chat = model$chat, documentation = "none", check_models = TRUE)
  shiny::testServer(ilike:::app_server(NULL, work, FALSE, assistant),
  {
    session$setInputs(editor = broken, chat_share = TRUE)
    client = ilike:::app_chat_client(assistant, assistant_tools)
    expect_setequal(names(client$get_tools()), c("list_ilike_examples", "read_ilike_example", "search_ilike_documentation", "check_ilike_model",
                                                 "read_editor", "read_last_check", "read_last_run", "propose_file", "set_run_settings"))
    answer = wait_for_promise(client$chat_async("Why does this not compile?"))
    expect_equal(as.character(answer$value), "Done.")
    results = stand_in_tool_results(model$requests$bodies[[length(model$requests$bodies)]]$messages)
    expect_match(results[1], "   2    x ~ norm(0, 1", fixed = TRUE)
    expect_match(results[2], "^ERROR: .*model.ilike:3:1")
    expect_match(results[3], "^OK: model.ilike compiled")
    expect_identical(state$proposal$text, mended)
    expect_length(chat_checks, 0)
    # the chat the user gave is left as it was
    expect_length(model$chat$get_turns(), 0)
  })
  expect_length(list.files(work, all.files = TRUE, no.. = TRUE), 0)
})

test_that("a check that takes too long is stopped, and one going when the page closes is too", {
  skip_without_app_chat()
  process = callr::r_bg(function() Sys.sleep(60))
  outcome = wait_for_promise(ilike:::app_when_done(process, function(late) late, seconds = 0.5), 30)
  expect_true(outcome$value)
  process$wait(5000)
  expect_false(process$is_alive())
})
