# The tests are run by testthat. By default this is testthat's usual
# test_check(), as before.
#
# With the environment variable ILIKE_TESTS_PER_FILE set to "true" (the
# GitHub workflow sets it), each test file runs in an R process of its own,
# TESTTHAT_CPUS of them at a time. The reason: every model a session compiles
# stays loaded, R allows at most 1000 loaded libraries in a process, and the
# full suite compiles more models than that in a worker that runs half of its
# files. A process per file also gives back its memory when the file ends.

library(testthat)
library(ilike)

if (!identical(tolower(Sys.getenv("ILIKE_TESTS_PER_FILE")), "true"))
{
  test_check("ilike")
} else
{
  files = sort(list.files("testthat", pattern = "^test.*\\.[rR]$"))
  # (ILIKE_TEST_FILES, a regular expression, runs only the files whose names match)
  if (nzchar(Sys.getenv("ILIKE_TEST_FILES")))
    files = files[grepl(Sys.getenv("ILIKE_TEST_FILES"), files)]
  # (ILIKE_TEST_PART, "i/n", runs one part of n of the files: the i-th, (i + n)-th,
  # ... in the order of their names, so that the parts are about as long as
  # each other, files with like names being like tests. On GitHub a full run,
  # with the slow tests, takes longer than a job may: it is run as n jobs)
  part = Sys.getenv("ILIKE_TEST_PART")
  part_note = ""
  if (nzchar(part))
  {
    of = suppressWarnings(as.integer(strsplit(part, "/", fixed = TRUE)[[1]]))
    if ((length(of) != 2) || anyNA(of) || (of[2] < 1) || (of[1] < 1) || (of[1] > of[2]))
      stop("ILIKE_TEST_PART must be i/n with 1 <= i <= n (for example 1/2), not \"", part, "\".", call. = FALSE)
    all_files = length(files)
    files = files[(seq_along(files) - 1) %% of[2] == (of[1] - 1)]
    part_note = paste0(" (part ", of[1], " of ", of[2], " of the ", all_files, " files)")
  }
  workers = suppressWarnings(as.integer(Sys.getenv("TESTTHAT_CPUS", "2")))
  if (is.na(workers) || (workers < 1))
    workers = 2L
  # (minutes one file may take before its process is stopped, so that a file
  # that hangs does not use up the whole job)
  limit = suppressWarnings(as.numeric(Sys.getenv("ILIKE_TEST_FILE_MINUTES", "90")))
  if (is.na(limit) || (limit <= 0))
    limit = 90
  # (minutes the whole run may take, ILIKE_TESTS_MINUTES; none by default. On
  # GitHub the step that runs the check is stopped at a fixed time, and a run
  # stopped there reports nothing at all. With a limit of its own, set below
  # that time, this script stops instead: no file is started after the limit,
  # the files then running are stopped at it, and what has finished is
  # reported, with the files that were stopped and those never started)
  budget = suppressWarnings(as.numeric(Sys.getenv("ILIKE_TESTS_MINUTES", "")))
  if (is.na(budget) || (budget <= 0))
    budget = Inf
  out = normalizePath("per-file", winslash = "/", mustWork = FALSE)
  unlink(out, recursive = TRUE)
  dir.create(out)
  rscript = file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

  # what one file's process runs: the file, its failures to the log, its counts to a file
  one_file = file.path(out, "one_file.R")
  writeLines(c(
    "a = commandArgs(trailingOnly = TRUE)",
    "Sys.setenv(TESTTHAT_IS_CHECKING = \"true\")",
    "library(testthat)",
    "library(ilike)",
    "res = testthat::test_file(file.path(\"testthat\", a[1]), reporter = \"silent\", stop_on_failure = FALSE, stop_on_warning = FALSE,",
    "                          load_package = \"installed\", package = \"ilike\")",
    "for (t in res)",
    "  for (e in t$results)",
    "    if (inherits(e, c(\"expectation_failure\", \"expectation_error\")))",
    "    {",
    "      where = if (!is.null(e$srcref)) paste0(a[1], \":\", e$srcref[1]) else a[1]",
    "      cat(\"\\n-- \", if (inherits(e, \"expectation_error\")) \"Error\" else \"Failure\", \" ('\", where, \"'): \", t$test, \"\\n\",",
    "          conditionMessage(e), \"\\n\", sep = \"\")",
    "    }",
    "r = as.data.frame(res)",
    "saveRDS(data.frame(file = rep(a[1], nrow(r)), test = as.character(r$test), nb = r$nb, passed = if (is.null(r$passed)) r$nb - r$failed else r$passed, failed = r$failed, error = as.logical(r$error),",
    "                   skipped = as.logical(r$skipped), warning = r$warning, seconds = r$real, stringsAsFactors = FALSE), a[2])"), one_file)
  # what watches it: starts the file's process, waits for it, and notes how it
  # ended (a process that crashes writes nothing itself)
  watch = file.path(out, "watch.R")
  writeLines(c(
    "a = commandArgs(trailingOnly = TRUE)",
    "q = function(x) shQuote(x, type = if (.Platform$OS.type == \"windows\") \"cmd\" else \"sh\")",
    "status = suppressWarnings(system2(a[1], c(q(a[2]), q(a[3]), q(a[4])), stdout = a[5], stderr = a[5], timeout = as.numeric(a[7])))",
    "writeLines(as.character(status), a[6])"), watch)

  log_of = function(f) file.path(out, paste0(f, ".log"))
  rds_of = function(f) file.path(out, paste0(f, ".rds"))
  end_of = function(f) file.path(out, paste0(f, ".end"))
  # (Windows starts a program without a shell, and takes double quotes)
  q = function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
  # (seconds: a file is stopped at its own limit, or at the limit of the whole run if that comes first)
  start = function(f, seconds)
    system2(rscript, c(q(watch), q(rscript), q(one_file), q(f), q(rds_of(f)), q(log_of(f)), q(end_of(f)), seconds),
            wait = FALSE, stdout = FALSE, stderr = FALSE)

  waiting = files
  running = character(0)
  not_started = character(0)
  began = Sys.time()
  minutes_so_far = function() as.numeric(difftime(Sys.time(), began, units = "mins"))
  while ((length(waiting) > 0) || (length(running) > 0))
  {
    if ((length(waiting) > 0) && (minutes_so_far() >= budget))
    {
      not_started = waiting
      waiting = character(0)
      cat(format(round(minutes_so_far(), 1), nsmall = 1), "min: the limit of", budget, "minutes for the whole run is reached;", length(not_started),
          "file(s) are not started\n")
    }
    while ((length(running) < workers) && (length(waiting) > 0))
    {
      start(waiting[1], max(1, ceiling(min(limit, budget - minutes_so_far()) * 60)))
      running = c(running, waiting[1])
      waiting = waiting[-1]
    }
    Sys.sleep(1)
    ended = running[file.exists(end_of(running))]
    for (f in ended)
      cat(format(round(minutes_so_far(), 1), nsmall = 1), "min:", f,
          if (file.exists(rds_of(f))) "" else "DID NOT FINISH", "\n")
    running = setdiff(running, ended)
  }

  finished = files[file.exists(rds_of(files))]
  unfinished = setdiff(files, c(finished, not_started))
  results = do.call(rbind, lapply(finished, function(f) readRDS(rds_of(f))))
  if (is.null(results))
    results = data.frame(file = character(0), failed = numeric(0), error = logical(0), warning = numeric(0), skipped = logical(0), passed = numeric(0),
                         seconds = numeric(0))
  bad_files = unique(c(unfinished, results$file[(results$failed > 0) | results$error]))
  for (f in bad_files)
  {
    cat("\n==== ", f, if (f %in% unfinished) paste0(" did not finish (its process crashed, or ran for more than ", limit, " minutes, or was stopped at the limit of the whole run; exit status ",
                                                    paste(readLines(end_of(f), warn = FALSE), collapse = " "), "): the end of its output") else "",
        " ====\n", sep = "")
    lines = if (file.exists(log_of(f))) readLines(log_of(f), warn = FALSE) else character(0)
    writeLines(if (f %in% unfinished) utils::tail(lines, 40) else lines[cumsum(grepl("^-- (Error|Failure) ", lines)) > 0])
  }
  cat("\n[ FAIL ", sum(results$failed) + sum(results$error), " | WARN ", sum(results$warning), " | SKIP ", sum(results$skipped), " | PASS ",
      sum(results$passed), " ]\n", sep = "")
  cat(length(files), " test files", part_note, ", each in an R process of its own, ", workers, " at a time; ", length(unfinished), " did not finish",
      if (length(not_started) > 0) paste0("; ", length(not_started), " were not started (the run reached its limit of ", budget, " minutes): ",
                                          paste(not_started, collapse = ", ")) else "", ".\n", sep = "")
  slowest = sort(tapply(results$seconds, results$file, sum), decreasing = TRUE)
  if (length(slowest) > 0)
    cat("The slowest files (minutes): ", paste0(names(slowest)[1:min(10, length(slowest))], " ", round(slowest[1:min(10, length(slowest))] / 60, 1),
                                                 collapse = ", "), "\n", sep = "")
  if ((length(bad_files) > 0) || (length(not_started) > 0))
    stop(if (length(bad_files) > 0) paste0("Test failures in ", length(bad_files), " file(s): ", paste(bad_files, collapse = ", "), ". ") else "",
         if (length(not_started) > 0) paste0(length(not_started), " file(s) were not run: the tests took longer than ", budget, " minutes.") else "",
         call. = FALSE)
}
