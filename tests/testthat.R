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
  workers = suppressWarnings(as.integer(Sys.getenv("TESTTHAT_CPUS", "2")))
  if (is.na(workers) || (workers < 1))
    workers = 2L
  # (minutes one file may take before its process is stopped, so that a file
  # that hangs does not use up the whole job)
  limit = suppressWarnings(as.numeric(Sys.getenv("ILIKE_TEST_FILE_MINUTES", "90")))
  if (is.na(limit) || (limit <= 0))
    limit = 90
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
  start = function(f)
    system2(rscript, c(q(watch), q(rscript), q(one_file), q(f), q(rds_of(f)), q(log_of(f)), q(end_of(f)), limit * 60),
            wait = FALSE, stdout = FALSE, stderr = FALSE)

  waiting = files
  running = character(0)
  began = Sys.time()
  while ((length(waiting) > 0) || (length(running) > 0))
  {
    while ((length(running) < workers) && (length(waiting) > 0))
    {
      start(waiting[1])
      running = c(running, waiting[1])
      waiting = waiting[-1]
    }
    Sys.sleep(1)
    ended = running[file.exists(end_of(running))]
    for (f in ended)
      cat(format(round(as.numeric(difftime(Sys.time(), began, units = "mins")), 1), nsmall = 1), "min:", f,
          if (file.exists(rds_of(f))) "" else "DID NOT FINISH", "\n")
    running = setdiff(running, ended)
  }

  finished = files[file.exists(rds_of(files))]
  unfinished = setdiff(files, finished)
  results = do.call(rbind, lapply(rds_of(finished), readRDS))
  bad_files = unique(c(unfinished, results$file[(results$failed > 0) | results$error]))
  for (f in bad_files)
  {
    cat("\n==== ", f, if (f %in% unfinished) paste0(" did not finish (its process crashed, or ran for more than ", limit, " minutes; exit status ",
                                                    paste(readLines(end_of(f), warn = FALSE), collapse = " "), "): the end of its output") else "",
        " ====\n", sep = "")
    lines = if (file.exists(log_of(f))) readLines(log_of(f), warn = FALSE) else character(0)
    writeLines(if (f %in% unfinished) utils::tail(lines, 40) else lines[cumsum(grepl("^-- (Error|Failure) ", lines)) > 0])
  }
  cat("\n[ FAIL ", sum(results$failed) + sum(results$error), " | WARN ", sum(results$warning), " | SKIP ", sum(results$skipped), " | PASS ",
      sum(results$passed), " ]\n", sep = "")
  cat(length(files), " test files, each in an R process of its own, ", workers, " at a time; ", length(unfinished), " did not finish.\n", sep = "")
  slowest = sort(tapply(results$seconds, results$file, sum), decreasing = TRUE)
  cat("The slowest files (minutes): ", paste0(names(slowest)[1:min(10, length(slowest))], " ", round(slowest[1:min(10, length(slowest))] / 60, 1),
                                               collapse = ", "), "\n", sep = "")
  if (length(bad_files) > 0)
    stop("Test failures in ", length(bad_files), " file(s): ", paste(bad_files, collapse = ", "), call. = FALSE)
}
