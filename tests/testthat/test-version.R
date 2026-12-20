# Versions of .ilike files (R/version.R; CLAUDE.md, "Old .ilike files keep working").

test_that("the version history has the installed version, with dates in order", {
  v = ilike_versions()
  expect_true(as.character(utils::packageVersion("ilike")) %in% v$version)
  expect_equal(tail(v$version, 1), as.character(utils::packageVersion("ilike")))
  expect_false(any(is.na(v$date)))
  expect_false(is.unsorted(v$date))
})

test_that("a file's version line is read, checked and set", {
  current = as.character(utils::packageVersion("ilike"))
  expect_true(is.na(ilike:::ilike_file_version(c("ilike 1.0", "model { }"))))
  expect_equal(ilike:::ilike_file_version(c("// ilike-version: 0.0.2.4", "model { }")), "0.0.2.4")
  expect_equal(ilike:::ilike_file_version(c("  //ilike-version:0.0.2.4  ", "model { }")), "0.0.2.4")
  expect_error(ilike:::ilike_file_version(c("// ilike-version: 0.0.2.4", "// ilike-version: 0.0.2.3")), "more than one ilike version")
  expect_error(ilike:::ilike_file_version("// ilike-version: latest"), "should be")
  expect_error(ilike:::ilike_file_version("// ilike-version: 99.0.0.0"), "newer than this ilike")
  expect_equal(ilike:::set_ilike_version_line(c("model { }"), current), c(paste0("// ilike-version: ", current), "model { }"))
  expect_equal(ilike:::set_ilike_version_line(c("// ilike-version: 0.0.2.4", "model { }"), "0.0.3.0"), c("// ilike-version: 0.0.3.0", "model { }"))
  # the language's parser and detector skip the line, as a comment
  expect_true(ilike:::is_ilike_language_text(paste0("// ilike-version: ", current, "\nmodel { }")))
})

test_that("conversion applies the steps between two versions, in order, both ways", {
  steps = list(list(at = "0.0.3.0", note = "b renamed c", up = function(l) sub("b", "c", l), down = function(l) sub("c", "b", l)),
               list(at = "0.0.2.4", note = "a renamed b", up = function(l) sub("a", "b", l), down = function(l) sub("b", "a", l)),
               list(at = "0.0.3.1", note = "new feature", up = function(l) l, down = NULL))
  convert = function(lines, from, to) ilike:::convert_ilike_version_lines(lines, from, to, steps = steps)
  expect_equal(convert("a", "0.0.2.3", "0.0.3.0"), "c")
  expect_equal(convert("a", "0.0.2.4", "0.0.3.0"), "a")   # 0.0.2.4 already reads b
  expect_equal(convert("b", "0.0.2.4", "0.0.3.0"), "c")
  expect_equal(convert("c", "0.0.3.0", "0.0.2.3"), "a")
  expect_equal(convert("a", "0.0.2.3", "0.0.2.3"), "a")
  expect_error(convert("c", "0.0.3.1", "0.0.3.0"), "no earlier form \\(new feature\\)")
})

test_that("convert_ilike_version converts files, and asks for a version where a file names none", {
  current = as.character(utils::packageVersion("ilike"))
  f = tempfile(fileext = ".ilike")
  writeLines(c("// ilike-version: 0.0.2.4", "ilike 1.0", "model { }"), f)
  out = tempfile(fileext = ".ilike")
  converted = convert_ilike_version(f, output = out)
  # the step at 0.0.3.3 drops the line "ilike 1.0"
  expect_equal(readLines(out), c(paste0("// ilike-version: ", current), "model { }"))
  expect_equal(converted[[f]], readLines(out))
  expect_error(convert_ilike_version(f, output = out), "exists")
  expect_error(convert_ilike_version(f, to = "99.0"), "newer than this ilike")
  g = tempfile(fileext = ".ilike")
  writeLines(c("model { }"), g)
  expect_error(convert_ilike_version(g), "does not name the ilike version.*suggested from the file's dates")
  expect_equal(convert_ilike_version(g, from = "0.0.2.4")[[g]][1], paste0("// ilike-version: ", current))
})

test_that("the suggested version is the one current when the file was last modified", {
  f = tempfile(fileext = ".ilike")
  writeLines(c("model { }"), f)
  Sys.setFileTime(f, as.POSIXct("2024-07-01 12:00:00", tz = "UTC"))
  r = recommend_ilike_version(f)
  expect_equal(r$version, "0.0.2.2")   # made 2024-06-30; 0.0.2.3 on 2024-09-19
  expect_match(r$reason, "0.0.2.2 was current when it was last modified \\(2024-07-01\\)")
})

test_that("compile() reads a file's version line, and points to it when a file without one fails", {
  current = as.character(utils::packageVersion("ilike"))
  f = tempfile(fileext = ".ilike")
  writeLines(c("// ilike-version: 99.0.0.0", "model { }"), f)
  expect_error(compile(f), "newer than this ilike")
  writeLines(c("model {", "  theta ~", "}"), f)
  Sys.setFileTime(f, as.POSIXct("2024-07-01 12:00:00", tz = "UTC"))
  expect_error(compile(f), "add a line naming it, \"// ilike-version: a.b.c.d\".*ilike-version: 0.0.2.2")
  # with a version line, the error is the parser's alone
  writeLines(c(paste0("// ilike-version: ", current), "model {", "  theta ~", "}"), f)
  err = tryCatch(compile(f), error = function(e) conditionMessage(e))
  expect_false(grepl("add a line naming it", err))
})

test_that("the line \"ilike 1.0\" is dropped at 0.0.3.3, and converted both ways", {
  old = c("// ilike-version: 0.0.3.2", "// a model", "ilike 1.0", "model { }")
  new = ilike:::convert_ilike_version_lines(old, "0.0.3.2", "0.0.3.3")
  expect_equal(new, c("// ilike-version: 0.0.3.2", "// a model", "model { }"))
  expect_equal(ilike:::convert_ilike_version_lines(new, "0.0.3.3", "0.0.3.2"), old)
  # a file for an earlier version is read without the line; one naming no
  # version, with the line, is refused with how to fix it
  f = tempfile(fileext = ".ilike")
  writeLines(old, f)
  prepared = ilike:::prepare_ilike_versions(f)
  on.exit(unlink(prepared$temporary), add = TRUE)
  expect_false(any(readLines(prepared$files) == "ilike 1.0"))
  writeLines(c("ilike 1.0", "model { }"), f)
  expect_error(compile(f), "the line \"ilike 1.0\" is no longer used.*ilike-version")
})

test_that("files in the old format are refused, with how to convert them", {
  old = system.file("extdata", "old_format", "test_gaussian_posterior.ilike", package = "ilike")
  expect_error(compile(old), "old .ilike format.*no longer reads.*convert_ilike_file\\(")
})

test_that("a failure to load a built model does not ask for a version line", {
  # (the nightly CI of 2026-12-10 reached R's limit on loaded DLLs, and the
  # error asked for a version line; ilike_version_error is called as compile()
  # calls it, on the error as compile_cpp re-raises it)
  f = tempfile(fileext = ".ilike")
  writeLines(c("model { }"), f)
  prepared = list(files = f, unversioned = f, temporary = character(0))
  limit = simpleError("unable to load shared object '/a/sourceCpp_1.so':\n  `maximal number of DLLs reached...")
  e = ilike:::as_ilike_load_error(limit)
  expect_s3_class(e, "ilike_load_error")
  expect_error(ilike:::ilike_version_error(e, prepared), "maximal number of DLLs reached.*R_MAX_NUM_DLLS")
  expect_no_match(tryCatch(ilike:::ilike_version_error(e, prepared), error = conditionMessage), "ilike-version")
  # other errors are left as they are, and still get the note
  other = simpleError("a parse error")
  expect_identical(ilike:::as_ilike_load_error(other), other)
  expect_error(ilike:::ilike_version_error(other, prepared), "a parse error.*ilike-version: ")
})

# (ML1e) subsample = m under annealing gives minibatch gradients from 0.0.123.0; before, it had no effect
# there, so older files lose it (and control_variate(...), which needs it) in sections that anneal
test_that("the version step: older files drop subsample = m and control_variate(...) where a section anneals", {
  old = c("algorithm a {",
          "  move m = unadjusted(langevin(mu, 0.01, subsample = 5), adapt = control_variate(until = iterations(10))) // subsample = 3",
          "  move t = pgd(theta, iterations = 10, subsample = 20, rate = 1)",
          "  sequence = annealing(power, [0, 1])",
          "}",
          "algorithm b {",
          "  move m = unadjusted(langevin(mu, 0.01, subsample = 5), adapt = [precondition(until = iterations(5)), control_variate(until = iterations(10))])",
          "}")
  up = ilike:::convert_ilike_version_lines(old, "0.0.122.0", "0.0.123.0")
  expect_equal(up, c(old[1], "  move m = unadjusted(langevin(mu, 0.01)) // subsample = 3",
                     "  move t = pgd(theta, iterations = 10, rate = 1)", old[4:8]))
  expect_equal(ilike:::convert_ilike_version_lines(up, "0.0.123.0", "0.0.122.0"), up)
  expect_error(ilike:::convert_ilike_version_lines(old, "0.0.123.0", "0.0.122.0"), "no earlier form")
})

# (GB13) pro(…) without rate = means rate = copies from 0.0.144.0; older files get rate = 1
test_that("the version step: older pro(…) factors without a rate get rate = 1", {
  old = c("model {", "  mu ~ norm(0, 2)", "  for (i in 1:n) y[i] ~ norm(mu, 1)", "  factor f = pro(y, copies = 4) // pro(y, copies = 2)",
          "  factor g = pro(y, copies = 2, rate = 3)", "}")
  up = ilike:::convert_ilike_version_lines(old, "0.0.143.0", "0.0.144.0")
  expect_equal(up, c(old[1:3], "  factor f = pro(y, copies = 4, rate = 1) // pro(y, copies = 2)", old[5:6]))
  expect_equal(ilike:::convert_ilike_version_lines(up, "0.0.144.0", "0.0.143.0"), up)
  expect_error(ilike:::convert_ilike_version_lines(old, "0.0.144.0", "0.0.143.0"), "no earlier form")
})

# (Q-DA6) from 0.0.165.0 a screened move without refresh = refreshes its
# estimated surrogates in MCMC(); older files get refresh = false (screened
# moves only: refresh needs a screen)
test_that("the version step: older screened moves without refresh get refresh = false", {
  old = c("algorithm mcmc {", "  move m = metropolis(norm_rw(theta, 1), screen = [s])",
          "  move n = metropolis(norm_rw(theta, 0.5))", "  move e = exchange(norm_rw(beta, 1), screen = [s], refresh = true)", "}")
  up = ilike:::convert_ilike_version_lines(old, "0.0.164.0", "0.0.165.0")
  expect_equal(up, c(old[1], "  move m = metropolis(norm_rw(theta, 1), screen = [s], refresh = false)", old[3:5]))
  expect_equal(ilike:::convert_ilike_version_lines(up, "0.0.165.0", "0.0.164.0"), up)
})
