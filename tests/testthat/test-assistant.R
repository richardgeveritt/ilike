# AI-assistant support (C540): check_ilike_model, the agent skill and the
# pieces of ilike_assistant() that do not need a model provider.

test_that("check_ilike_model reports OK for a file that compiles", {
  file = system.file("extdata", "lang_model_schools.ilike", package = "ilike")
  result = check_ilike_model(file)
  expect_true(attr(result, "ok"))
  expect_match(result, "^OK: lang_model_schools.ilike compiled")
})

test_that("check_ilike_model reports a syntax error with its line and column", {
  result = check_ilike_model(text = "model {\n  theta ~ norm(0, 1\n}\n")
  expect_false(attr(result, "ok"))
  expect_match(result, "^ERROR: .*model.ilike:3:1")
})

test_that("check_ilike_model takes either files or text", {
  expect_error(check_ilike_model(), "either files or text")
  expect_error(check_ilike_model("a.ilike", text = "model { }"), "either files or text")
})

test_that("install_ilike_skill copies the skill and does not overwrite it unasked", {
  path = file.path(tempfile("skills_"))
  target = suppressMessages(install_ilike_skill(path))
  expect_true(file.exists(file.path(target, "SKILL.md")))
  expect_true(file.exists(file.path(target, "scripts", "check_ilike.R")))
  expect_match(readLines(file.path(target, "SKILL.md"))[2], "^name: ilike$")
  expect_error(install_ilike_skill(path), "overwrite = TRUE")
  expect_no_error(suppressMessages(install_ilike_skill(path, overwrite = TRUE)))
  unlink(path, recursive = TRUE)
})

test_that("the assistant's prompt holds the skill's rules and the documentation", {
  prompt = ilike:::ilike_assistant_prompt("DOCUMENTATION TEXT", check_models = TRUE)
  expect_match(prompt, "Rules that are easy to get wrong", fixed = TRUE)
  expect_match(prompt, "check_ilike_model", fixed = TRUE)
  expect_match(prompt, "DOCUMENTATION TEXT$")
  expect_match(ilike:::ilike_assistant_prompt(NULL, check_models = FALSE), "has not been checked", fixed = TRUE)
})

test_that("the assistant's example and search tools", {
  expect_match(ilike:::ilike_list_examples(), "lang_model_schools.ilike: eight schools", fixed = TRUE)
  expect_match(ilike:::ilike_read_example("lang_model_schools.ilike"), "^// eight schools")
  expect_match(ilike:::ilike_read_example("none.ilike"), "^No example called none.ilike")
  book = paste("# Models", "Statements.", "## Moves", "metropolis moves and a metropolis kernel", "```",
               "# not a heading: metropolis", "```", "## Output", "load the output", sep = "\n")
  found = ilike:::ilike_search_documentation("metropolis", book)
  expect_match(found, "^## Moves")
  expect_no_match(found, "## Output", fixed = TRUE)
  expect_match(ilike:::ilike_search_documentation("zzz", book), "^Nothing in the documentation")
  expect_match(ilike:::ilike_search_documentation("x", NULL), "could not be fetched")
})

test_that("ilike_assistant builds an ellmer chat with its tools (no request is sent)", {
  skip_if_not_installed("ellmer")
  skip_on_cran()
  key = Sys.getenv("ANTHROPIC_API_KEY", NA)
  Sys.setenv(ANTHROPIC_API_KEY = "dummy")
  on.exit(if (is.na(key)) Sys.unsetenv("ANTHROPIC_API_KEY") else Sys.setenv(ANTHROPIC_API_KEY = key))
  chat = suppressWarnings(suppressMessages(ilike_assistant(interface = "none")))
  expect_s3_class(chat, "Chat")
  expect_setequal(names(chat$get_tools()), c("list_ilike_examples", "read_ilike_example",
                                             "search_ilike_documentation", "check_ilike_model"))
  expect_match(chat$get_system_prompt(), "Rules that are easy to get wrong", fixed = TRUE)
  chat = suppressWarnings(suppressMessages(ilike_assistant("anthropic", interface = "none", documentation = "none",
                                                           check_models = FALSE)))
  expect_false("check_ilike_model" %in% names(chat$get_tools()))
})

test_that("save_chat = FALSE turns off the history of the chat in the browser", {
  expect_error(ilike_assistant(save_chat = NA), "save_chat must be TRUE or FALSE", fixed = TRUE)
  skip_if_not_installed("ellmer")
  skip_if_not_installed("shinychat", "0.5.0")
  skip_if_not_installed("shiny")
  chat = ellmer::chat_openai_compatible("http://127.0.0.1:1", credentials = function() "none", model = "stand-in")
  used = NULL
  # live_browser() is ellmer's own way to open the page, which saves the chat
  local_mocked_bindings(live_browser = function(chat, ...) used <<- "saved", .package = "ellmer")
  local_mocked_bindings(chat_app = function(client, ..., history = TRUE) used <<- history, .package = "shinychat")
  local_mocked_bindings(runGadget = function(...) NULL, .package = "shiny")
  ilike_assistant(chat, documentation = "none")
  expect_identical(used, "saved")
  expect_message(ilike_assistant(chat, documentation = "none", save_chat = FALSE), "not saved", fixed = TRUE)
  expect_identical(used, FALSE)
})

test_that("a package that is not installed and one that does not load get different messages", {
  expect_error(ilike:::check_assistant_packages("notapackage"), "install.packages(c(\"notapackage\"))", fixed = TRUE)
  # A folder with a DESCRIPTION only: found, but R cannot load it.
  lib = tempfile("lib")
  dir.create(file.path(lib, "brokenpackage"), recursive = TRUE)
  writeLines(c("Package: brokenpackage", "Version: 1.0"), file.path(lib, "brokenpackage", "DESCRIPTION"))
  old = .libPaths()
  .libPaths(c(lib, old))
  on.exit({ .libPaths(old); unlink(lib, recursive = TRUE) })
  expect_error(ilike:::check_assistant_packages("brokenpackage"), "installed but does not load")
})
