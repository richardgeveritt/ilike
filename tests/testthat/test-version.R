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

test_that("the version step: older am() and rb_am() on hmc, nuts and hug get random_walk_step = true", {
  steps = Filter(function(s) s$at == "0.0.248.2", ilike:::.ilike_version_steps)[[1]]
  old = c("algorithm mcmc {",
          "  move m1 = metropolis_hastings(hmc(x, step = 0.1, steps = 5),",
          "    adapt = am())",
          "  move m2 = nuts(y, step = 0.1, adapt = rb_am(kappa = 0.7)) // am()",
          "  move m3 = metropolis(mvnorm_rw(z, diag(2)), adapt = am())",
          "  move m4 = metropolis_hastings(hug(w, step = 0.1, steps = 5), adapt = scaled_am())",
          "}")
  new = steps$up(old)
  expect_identical(new[3], "    adapt = am(random_walk_step = true))")
  expect_identical(new[4], "  move m2 = nuts(y, step = 0.1, adapt = rb_am(kappa = 0.7, random_walk_step = true)) // am()")
  expect_identical(new[-(3:4)], old[-(3:4)])
  expect_identical(steps$up(new), new)
  expect_identical(steps$down(new), old)
  expect_error(steps$down(old), "have no earlier form")
})

test_that("the version step: older MFDS sections get noise = estimated and the stochastic update", {
  steps = Filter(function(s) s$at == "0.0.249.0", ilike:::.ilike_version_steps)[[1]]
  old = c("algorithm mfds { // noise = known",
          "  ensemble_members = 100",
          "}",
          "algorithm my_mfds { shifter = adjustment() }",
          "algorithm other { delta_t = 0.2 }",
          "algorithm mcmc { move m = metropolis(norm_rw(x, 1)) }", "")
  new = steps$up(old)
  expect_identical(new, c("algorithm mfds { noise = estimated; shifter = stochastic(); // noise = known",
                          old[2:3],
                          "algorithm my_mfds { noise = estimated; shifter = adjustment() }",
                          "algorithm other { noise = estimated; shifter = stochastic(); delta_t = 0.2 }",
                          old[6:7]))
  expect_identical(steps$up(new), new)
  expect_no_match(steps$down(new)[4:5], "noise")
  expect_error(steps$down(old), "has no earlier form")
})

test_that("the version step: older MFDS sections of files with gaussian_abc get noise = estimated", {
  steps = Filter(function(s) s$at == "0.0.269.0", ilike:::.ilike_version_steps)[[1]]
  old = c("  factor f = sbi(gaussian_abc(number_of_points = 1), simulate = cpp::s, data = y)", "algorithm mfds { termination = iterations(5) }")
  new = steps$up(old)
  expect_identical(new, c(old[1], "algorithm mfds { noise = estimated; termination = iterations(5) }"))
  expect_identical(steps$down(new), new)
  expect_error(steps$down(old), "has no earlier form")
  other = sub("gaussian_abc", "euclidean_uniform_abc", old)
  expect_identical(steps$up(other), other)
  expect_identical(steps$down(other), other)
})

test_that("the version step: older target = ess(...) becomes cess(...)", {
  steps = Filter(function(s) s$at == "0.0.273.1", ilike:::.ilike_version_steps)[[1]]
  old = c("algorithm smc { // target = ess(0.1)", "  target = ess(0.5); resampling = ess(0.5)", "  target =", "    ilike::ess(0.4)",
          "  target = all_of(ess( 0.9 ), khat(0.5))", "  resampling = all_of(ess(0.5), khat(0.7))", "  move m = metropolis(norm_rw(x, 1), adapt = scale(target = 0.3))",
          "  subspace s = active_subspace(x, k = ess(0.2))", "}", "")
  new = steps$up(old)
  expect_identical(new, c(old[1], "  target = cess(0.5); resampling = ess(0.5)", old[3], "    ilike::cess(0.4)", "  target = all_of(cess( 0.9 ), khat(0.5))", old[6:10]))
  expect_identical(steps$up(new), new)
  expect_identical(steps$down(new), new)
})

test_that("target = ess(...) is refused, and an older file that has it runs as with cess(...)", {
  folder = tempfile(); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  file = file.path(folder, "m.ilike")
  write = function(target, version = NULL) writeLines(c(version, "data { y = 1.5 }", "model { theta ~ norm(0, 1); y ~ norm(theta, 0.2) }", "algorithm s {",
    "  move = metropolis(norm_rw(theta, 1))", "  sequence = annealing(p, [0, 1])", paste0("  target = ", target), "}"), file)
  for (target in c("ess(0.5)", "all_of(khat(0.7), ess(0.5))"))
  {
    write(target)
    expect_error(ilike::compile(file), "m.ilike:6:.*use target = cess\\(...\\)")
  }
  run = function() as.numeric(suppressMessages(ilike::SMC(file, number_of_particles = 50, seed = 1)))
  write("cess(0.5)")
  value = run()
  write("ess(0.5)", "// ilike-version: 0.0.270.0")
  expect_identical(run(), value)
  # a prepared recipe that names ess is refused too
  write("cess(0.5)")
  recipe = suppressMessages(ilike::compile(file))
  recipe$algorithms$s$method = lapply(recipe$algorithms$s$method, function(m) { if (!is.null(m$adaptive_target)) m$adaptive_target$type = "ess"; m })
  expect_error(suppressMessages(ilike::SMC(recipe, number_of_particles = 50, seed = 1)), "use target = cess(...)", fixed = TRUE)
})

# (C5250) a sequence whose variable has the name of a variable of the model
test_that("the version step: an older sequence variable with a name of the model gets another", {
  convert = function(lines, from = "0.0.284.14", to = "0.0.284.15") ilike:::convert_ilike_version_lines(lines, from, to)
  old = c("model {", "  power ~ norm(0, 1)", "  y ~ norm(power, 1) // sequence = annealing(power, [0, 1])", "}", "algorithm a {",
          "  move m = metropolis(norm_rw(power, 1))", "  sequence = annealing(power, [0, 0.5, 1], steps = 2)", "}", "")
  expect_message(up <- convert(old), "is called beta here")
  expect_equal(up, sub("  sequence = annealing(power,", "  sequence = annealing(beta,", old, fixed = TRUE))
  expect_equal(convert(up, "0.0.284.15", "0.0.284.14"), up)
  # other kinds, an inner SMC, a name already used, an element of a vector, and repeat
  changed = function(statement, line) suppressMessages(convert(c(statement, line)))[2]
  expect_equal(changed("  power[j] ~ norm(0, 1)", "  sequence = tempering( power , [0, 1])"), "  sequence = tempering( beta , [0, 1])")
  expect_equal(changed("  l ~ norm(beta, 1)", "  sequence = nested_sampling(l)"), "  sequence = nested_sampling(temperature)")
  expect_equal(changed("  power ~ norm(0, 1)", "  integrate u with smc(particles = 5, sequence = annealing(power, [0, 1]), move = g)"),
               "  integrate u with smc(particles = 5, sequence = annealing(beta, [0, 1]), move = g)")
  expect_equal(changed("  power ~ norm(0, 1)", "  sequence = repeat(5)"), "  sequence = repeat(5, variable = beta)")
  # nothing to do: no clash, and a sequence of the model's own variable
  for (line in c("  sequence = annealing(power, [0, 1])", "  sequence = repeat(5)", "  sequence = parameter(s, [2, 1])"))
  {
    expect_silent(same <- convert(c("  s ~ norm(0, 1)", line)))
    expect_equal(same[2], line)
  }
  expect_error(convert("  sequence = repeat(5, variable = beta)", "0.0.284.15", "0.0.284.14"), "no earlier form")
})

test_that("an older file with a clash of names is compiled with the sequence renamed, also from two files", {
  folder = tempfile("clash"); dir.create(folder); on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  model = function(v) c("data { y = 3 }", "model {", paste0("  ", v, " ~ norm(0, 1)"), paste0("  y ~ norm(", v, ", 1)"), "}")
  algorithm = function(v, s) c("algorithm a {", paste0("  move m = metropolis(norm_rw(", v, ", 1))"), paste0("  sequence = annealing(", s, ", [0, 0.5, 1])"), "}")
  line = "// ilike-version: 0.0.280.0"
  run = function(...) { files = file.path(folder, paste0(seq_along(list(...)), ".ilike")); Map(writeLines, list(...), files)
    suppressMessages(as.numeric(ilike::SMC(ilike::compile(files), number_of_particles = 200, seed = 1))) }
  right = run(c(model("theta"), algorithm("theta", "beta")))
  expect_identical(run(c(line, model("power"), algorithm("power", "power"))), right)
  expect_identical(run(c(line, model("power")), c(line, algorithm("power", "power"))), right)
  # without a version line the file is taken to be current, and refused
  expect_error(run(c(model("power"), algorithm("power", "power"))), "power is a variable of the model")
})

test_that("the core knows the last version that changed what files mean", {
  steps = vapply(ilike:::.ilike_version_steps, function(s) s$at, character(1))
  expect_identical(ilike:::last_version_step(), as.character(max(package_version(steps))))
})
