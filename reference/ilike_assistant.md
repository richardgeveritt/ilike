# Chat with an AI assistant that knows ilike

Starts a chat with a large language model that has the ilike
documentation and the example files that come with the package, and that
checks the ilike files it writes by compiling them in your R session
([`check_ilike_model`](https://richardgeveritt.github.io/ilike/reference/check_ilike_model.md)).
The chat uses the ellmer package, and your own account with the model's
provider: you pay the provider for what you use, and nothing goes to the
authors of ilike. Set up the provider's key as ellmer describes (for the
default, Anthropic's Claude, set the environment variable
`ANTHROPIC_API_KEY`).

## Usage

``` r
ilike_assistant(
  chat = NULL,
  interface = c("browser", "console", "none"),
  documentation = c("core", "full", "none"),
  check_models = TRUE,
  save_chat = TRUE
)
```

## Arguments

- chat:

  The chat to use: an ellmer chat object (e.g.
  [`ellmer::chat_openai()`](https://ellmer.tidyverse.org/reference/chat_openai.html),
  `ellmer::chat_ollama(model = ...)`), or a string naming a provider and
  model for
  [`ellmer::chat()`](https://ellmer.tidyverse.org/reference/chat-any.html),
  e.g. `"anthropic/claude-sonnet-4-5"`. If NULL,
  [`ellmer::chat_anthropic()`](https://ellmer.tidyverse.org/reference/chat_anthropic.html).
  Its system prompt is replaced by the assistant's.

- interface:

  `"browser"` for a chat app in the browser (needs shinychat),
  `"console"` to chat in the R console, or `"none"` to return the chat
  object for use from code (`chat$chat("...")`).

- documentation:

  How much of the book to put in the model's instructions: `"core"`
  (what is needed to write a file), `"full"` (the whole book, roughly
  300,000 tokens: only for models with large contexts), or `"none"` (the
  model searches the book when it needs to: cheaper per message, but it
  may miss things).

- check_models:

  If TRUE, the model can compile the files it writes in this R session,
  to check them.

- save_chat:

  For `interface = "browser"`: if TRUE, shinychat (version 0.5.0 or
  later) saves the conversation in a folder called `.shinychat` in the
  working directory, and the menu at the top left of the page opens the
  earlier ones again. The folder holds everything you and the model
  wrote, so you may want to keep it out of a shared project or a
  repository. If FALSE, nothing is saved. The other interfaces never
  save.

## Value

The ellmer chat object, invisibly.

## Details

The documentation is fetched from the book's website when the chat
starts, and kept for use offline. The part of the book that is needed to
write a file (the language, models and distributions, and the syntax of
every algorithm, move and setting: roughly 115,000 tokens) is put in the
model's instructions; with providers that cache instructions (ellmer
does this for Anthropic), only the first message of a chat pays for all
of it. The rest of the book is searched by the model when it needs it.

The model can ask your R session to compile files that it has written:
compiling builds C++ code from the file, and the file may contain code
in C++ and R, so turn this off with `check_models = FALSE` if you do not
want the model's code compiled on your computer.

## Examples

``` r
if (FALSE) { # \dontrun{
ilike_assistant()
ilike_assistant(save_chat = FALSE)
ilike_assistant(ellmer::chat_openai(), interface = "console")
} # }
```
