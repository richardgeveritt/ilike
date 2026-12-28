# ilike

Implementations of a number of ABC algorithms and pseudo-marginal
methods for dynamic models. Documentation at
<https://richardgeveritt.github.io/ilike_documentation/>

## Installation

`ilike` is installed from source, so it needs a working compiler
toolchain for R, including the Fortran libraries that R links against
(ilike uses LAPACK via RcppArmadillo), and the HDF5 C library.

### 1. Install the compiler toolchain

**macOS**

1.  Install the Xcode command line tools:

    ``` bash
    xcode-select --install
    ```

2.  Install the gfortran build that CRAN uses, from
    <https://mac.r-project.org/tools/>. It installs into
    `/opt/gfortran`, which is where R looks for the Fortran libraries.
    The gfortran **version must match the one your R was built with**:
    run

    ``` bash
    R CMD config FLIBS
    ```

    and look at the version number in the first path, e.g.
    `-L/opt/gfortran/lib/gcc/aarch64-apple-darwin20.0/14.2.0` means
    gfortran 14.2 (used by R 4.5 and later). An older gfortran in
    `/opt/gfortran` gives the same linker errors as a missing one; the
    CRAN page explains how to remove it before installing the right
    version.

    Homebrew’s `gfortran` (`brew install gcc`) is **not** a substitute:
    it lives in a different place, so linking fails with errors such as

        ld: warning: search path '/opt/gfortran/lib' not found
        ld: library 'emutls_w' not found

    (You can see where R expects the libraries with
    `R CMD config FLIBS`.)

**Linux**

Install R’s development toolchain, which includes gfortran, e.g.
`sudo apt-get install r-base-dev` (Debian / Ubuntu) or
`sudo dnf install R-devel` (Fedora / RHEL).

**Windows**

Install [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
matching your R version; it includes the compilers and Fortran
libraries.

### 2. Install the HDF5 system library

`ilike` requires the HDF5 C library. Install it for your platform before
installing the R package.

**macOS**

``` bash
brew install hdf5
```

**Linux (Debian / Ubuntu)**

``` bash
sudo apt-get install libhdf5-dev
```

**Linux (Fedora / RHEL / CentOS)**

``` bash
sudo dnf install hdf5-devel
```

**Windows**

HDF5 is distributed via the
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) toolchain. Open
an Rtools MSYS2 shell (e.g. `C:\rtools45\ucrt64.exe`) and run:

``` bash
pacman -Sy mingw-w64-x86_64-hdf5
```

> **Note:** Rtools must already be installed. `pacman` is the package
> manager bundled with Rtools 4.x.

If you upgrade HDF5 to a new major version later (e.g. with
`brew upgrade hdf5`), reinstall ilike so that it links against the new
library.

### 3. Install ilike

``` r

# install.packages("remotes")
remotes::install_github("richardgeveritt/ilike")
```

## An app

[`ilike_app()`](https://richardgeveritt.github.io/ilike/reference/ilike_app.md)
opens an app in the browser, on your own machine, that edits, checks and
runs `.ilike` files (MCMC, SMC, importance sampling, filters, Laplace,
INLA and maximise) and plots the results. It needs some more packages:

``` r

install.packages(c("shiny", "bslib", "callr", "shinyAce", "ggmcmc"))
remotes::install_github("richardgeveritt/ggsmc")   # the plots of the algorithms with particles
remotes::install_github("richardgeveritt/ggilike") # the summary of MCMC (optional)
```

The results of a run can be kept in a folder beside the model, for the
`load_` functions, or downloaded as CSV files or as an `.rds` file.

The app has a panel with the chat of
[`ilike_assistant()`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md)
(below), which there can read your file, its errors and the results of a
run, and propose changes for you to accept:
`ilike_app(chat = ellmer::chat_openai())`, for example, or
`chat = FALSE` to leave it out.

## Help from AI assistants

The ilike language is specific to ilike, so AI assistants need its
documentation to write ilike files. The book is published as plain text
for them
(<https://richardgeveritt.github.io/ilike_documentation/llms.txt>), and
the package has:

- `install_ilike_skill(path)`: installs a skill for AI coding agents
  (for Claude Code, `path = "~/.claude/skills"`; for OpenAI’s Codex,
  `path = "~/.agents/skills"`);
- [`ilike_assistant()`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md):
  a chat assistant in R, built on
  [ellmer](https://ellmer.tidyverse.org), using your own model provider
  (see below for how to set it up);
- `check_ilike_model("model.ilike")`: compiles a file and reports the
  result briefly, for assistants and scripts.

### Setting up `ilike_assistant()`

The assistant sends your messages to a language model run by a provider
that you choose, using your own account with them. The steps below are
for Anthropic (the Claude models), which is the default.

1.  **Install the R packages it uses**, then restart R:

    ``` r

    install.packages(c("ellmer", "shinychat", "S7"))
    ```

    (`S7` is listed because `shinychat` does not load with older
    versions of it.)

2.  **Get an API key.** Sign up at the [Claude
    Console](https://platform.claude.com), buy some credit on its
    Billing page, and create a key on its API keys page
    ([instructions](https://platform.claude.com/docs/en/get-api-key)).
    Copy the key when it is shown, since it is shown only once. It
    starts with `sk-ant-`.

    This account is separate from a Claude subscription (the one used
    for the Claude app): a subscription does not by itself give you a
    key, although [some plans include API
    credits](https://support.claude.com/en/articles/17154008-monthly-api-credits-for-max-ultra-and-team-plans).

3.  **Tell R the key.** Open your `.Renviron` file, which R reads each
    time it starts:

    ``` r

    file.edit("~/.Renviron")
    ```

    Add this line, with your own key in place of the dots, and end it
    with a new line:

        ANTHROPIC_API_KEY=sk-ant-...

    Save the file and **restart R**. Treat the key like a password:
    anyone who has it can spend your credit, so keep it out of scripts
    and out of anything you share or put on GitHub.

4.  **Check that it works.** This should print `TRUE`, then a short
    reply from the model:

    ``` r

    nzchar(Sys.getenv("ANTHROPIC_API_KEY"))
    ellmer::chat_anthropic()$chat("Say hello")
    ```

5.  **Start the assistant:**

    ``` r

    library(ilike)
    ilike_assistant()                        # in the browser
    ilike_assistant(interface = "console")   # or in the R console
    ```

If you see `` Can't find env var `ANTHROPIC_API_KEY` ``, R has not found
the key: check the line in `.Renviron`, and that you have restarted R
since adding it. If your project folder has its own `.Renviron`, R reads
that one instead of the one in your home folder.

You pay the provider for what you use. The first message of a chat costs
the most, because it sends the model roughly 115,000 tokens of ilike’s
documentation; `ilike_assistant(documentation = "none")` sends roughly
20,000, and the model looks things up in the book when it needs to.

With shinychat 0.5.0 or later, the chat in the browser saves your
conversations in a folder called `.shinychat` in the working directory,
so that you can open them again from the menu at the top left of the
page. If the working directory is shared or is a git repository, you may
want to leave that folder out, or use
`ilike_assistant(save_chat = FALSE)`, which saves nothing.

### Using OpenAI models

**In
[`ilike_assistant()`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md).**
Follow the steps above, with these differences:

- sign up at the [OpenAI platform](https://platform.openai.com), buy
  some credit ([how billing
  works](https://help.openai.com/en/articles/8264644-how-can-i-set-up-prepaid-billing)),
  and create a key on its [API keys
  page](https://platform.openai.com/api-keys);

- the line in `.Renviron` is `OPENAI_API_KEY=...`;

- to check that it works, use `ellmer::chat_openai()$chat("Say hello")`;

- start the assistant with

  ``` r

  ilike_assistant(ellmer::chat_openai())
  ```

ellmer chooses the model unless you name one, as in
`ellmer::chat_openai(model = "...")`;
[`ellmer::models_openai()`](https://ellmer.tidyverse.org/reference/chat_openai.html)
lists those your key can use. The note above on cost applies here too,
so consider `documentation = "none"`.

The API is paid for separately from ChatGPT: a ChatGPT subscription does
not by itself give you access, although [some plans include API
credits](https://help.openai.com/en/articles/20001626-api-credits-benefit-for-eligible-chatgpt-subscriptions).

**In Codex.** OpenAI’s coding agent can use the ilike skill, which tells
it where the documentation is and to check the files it writes:

``` r

ilike::install_ilike_skill("~/.agents/skills")
```

**In ChatGPT.** Download
[`llms-core.txt`](https://richardgeveritt.github.io/ilike_documentation/llms-core.txt),
attach it to a chat, and ask for the file you want. This needs no key,
but ChatGPT cannot compile ilike files, so check them with
`check_ilike_model("model.ilike")`.

### Other providers

[`ilike_assistant()`](https://richardgeveritt.github.io/ilike/reference/ilike_assistant.md)
accepts any of ellmer’s chats. The [ellmer
website](https://ellmer.tidyverse.org) lists the providers and what each
one needs.

### Free options

**Google Gemini, free tier.** Google offers some of its Gemini models
free of charge, with limits on how much you can use them per minute and
per day. Follow the steps above, with these differences:

- create the key in [Google AI
  Studio](https://aistudio.google.com/docs/api-key);

- the line in `.Renviron` is `GEMINI_API_KEY=...`;

- start the assistant with

  ``` r

  gemini = ellmer::chat_google_gemini(model = "gemini-3.6-flash")
  ilike_assistant(gemini, documentation = "none")
  ```

`documentation = "none"` keeps the messages small, which helps to stay
within the limits. If the answers are slow, asking the model to think
less is another thing to try, though it may make little difference:

``` r

gemini = ellmer::chat_google_gemini(model = "gemini-3.6-flash", params = ellmer::params(reasoning_effort = "low"))
```

Which models are free changes over time: see Google’s [price
list](https://ai.google.dev/gemini-api/docs/pricing). Read the
[terms](https://ai.google.dev/gemini-api/terms) too: depending on where
you live, Google may use what you send on the free tier to improve its
products, and people may read it.

**A model on your own computer.** [Ollama](https://ollama.com) runs
models locally, so there is no key and nothing to pay, and your messages
stay on your computer. It needs a computer with a lot of memory, and a
model that can use tools. Set Ollama’s [context
length](https://docs.ollama.com/context-length) to at least 64,000
tokens, since the instructions alone take roughly 20,000. Then, with
Ollama running and the name of a model you have downloaded:

``` r

local = ellmer::chat_ollama(model = "...")
ilike_assistant(local, documentation = "none")
```

One to try is OpenAI’s open model `gpt-oss:20b`, which can use tools.
[OpenAI
recommends](https://developers.openai.com/cookbook/articles/gpt-oss/run-locally-ollama)
at least 16 GB of graphics or unified memory for it, and a long context
needs more.

**A chat outside R.** Add the book as a source in
[NotebookLM](https://notebooklm.google.com), using the address
<https://richardgeveritt.github.io/ilike_documentation/llms-full.txt>,
and ask it questions. It needs no key and no R packages, but it cannot
compile the files it writes, so check them with
`check_ilike_model("model.ilike")`.

Free and smaller models are more likely to make mistakes in ilike files,
so check what they write with particular care.
