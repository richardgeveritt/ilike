# For the tests of ilike_app() that load ilike in a worker process: under
# AddressSanitizer the worker would start without the sanitizer runtime (Rscript
# drops DYLD_INSERT_LIBRARIES)
skip_without_app_workers = function()
{
  skip_if(nzchar(Sys.getenv("ASAN_OPTIONS")), "not under AddressSanitizer")
}

# A stand-in for a language model: a local web server that speaks the protocol
# of OpenAI's chat completions, and answers by a function of the conversation,
# so that the assistant of ilike_app() can be tested without a provider.
#
# reply(messages) returns either a string (the answer) or a list with tool (a
# tool's name) and arguments (a named list): a call of that tool.
stand_in_model = function(reply, port = httpuv::randomPort())
{
  requests = new.env()
  requests$bodies = list()
  chunk = function(delta, finish = NULL)
    paste0("data: ", jsonlite::toJSON(list(id = "x", object = "chat.completion.chunk", created = 1, model = "stand-in",
      choices = list(list(index = 0, delta = delta, finish_reason = finish))), auto_unbox = TRUE, null = "null", digits = NA), "\n\n")
  server = httpuv::startServer("127.0.0.1", port, list(call = function(request)
  {
    body = jsonlite::fromJSON(rawToChar(request$rook.input$read()), simplifyVector = FALSE)
    requests$bodies[[length(requests$bodies) + 1]] = body
    answer = reply(body$messages)
    call = if (!is.character(answer))
      list(id = paste0("call_", length(requests$bodies)), type = "function",
           `function` = list(name = answer$tool, arguments = as.character(jsonlite::toJSON(answer$arguments, auto_unbox = TRUE, digits = NA))))
    end = if (is.null(call)) "stop" else "tool_calls"
    if (!isTRUE(body$stream))
    {
      message = if (is.null(call)) list(role = "assistant", content = answer) else list(role = "assistant", content = NULL, tool_calls = list(call))
      return(list(status = 200L, headers = list("Content-Type" = "application/json"), body = enc2utf8(as.character(jsonlite::toJSON(
        list(id = "x", object = "chat.completion", created = 1, model = "stand-in", choices = list(list(index = 0, message = message, finish_reason = end))),
        auto_unbox = TRUE, null = "null")))))
    }
    nothing = structure(list(), names = character(0))
    first = if (is.null(call)) list(role = "assistant", content = answer) else list(role = "assistant", tool_calls = list(c(list(index = 0), call)))
    list(status = 200L, headers = list("Content-Type" = "text/event-stream"),
         body = enc2utf8(paste0(chunk(first), chunk(nothing, end), "data: [DONE]\n\n")))
  }))
  list(server = server, requests = requests,
       chat = ellmer::chat_openai_compatible(paste0("http://127.0.0.1:", port), credentials = function() "none", model = "stand-in"))
}

# The results of the tools called since the user's last message
stand_in_tool_results = function(messages)
{
  roles = vapply(messages, function(m) m$role, character(1))
  later = messages[seq_along(messages) > max(which(roles == "user"))]
  results = Filter(function(m) m$role == "tool", later)
  vapply(results, function(m) if (is.character(m$content)) m$content else paste(vapply(m$content, function(p) p$text, ""), collapse = ""), character(1))
}

# Wait for a promise: list(value) or list(error)
wait_for_promise = function(promise, seconds = 120)
{
  outcome = NULL
  promises::then(promise, function(value) outcome <<- list(value = value), function(error) outcome <<- list(error = conditionMessage(error)))
  end = Sys.time() + seconds
  while (is.null(outcome) && Sys.time() < end)
    later::run_now(0.1)
  outcome
}
