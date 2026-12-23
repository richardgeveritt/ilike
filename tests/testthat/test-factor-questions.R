# (dev/engine.md CD0) A factor under an annealing power is wrapped. Every
# question a factor can be asked (a virtual function of LikelihoodEstimator that
# returns a bool, int or double) must be answered by the wrapper on purpose:
# passed on to the factor inside, or answered there. A new question that is not
# fails here. (Reads the source, so only where the tests are beside it.)
test_that("the annealing wrapper answers every question a factor can be asked", {
  headers = file.path("..", "..", "src", c("likelihood_estimator.h", "annealed_likelihood_estimator.h"))
  skip_if_not(all(file.exists(headers)), "the package's source")
  text = lapply(headers, function(f) paste(sub("//.*", "", readLines(f)), collapse = "\n"))
  found = regmatches(text[[1]], gregexpr("virtual\\s+(bool|int|double)\\s+[A-Za-z_]+\\(", text[[1]]))[[1]]
  questions = unique(sub(".*\\s([A-Za-z_]+)\\($", "\\1", found))
  expect_gt(length(questions), 20)
  answered = vapply(questions, function(q) grepl(paste0("\\b", q, "\\("), text[[2]], perl = TRUE), logical(1))
  expect_identical(questions[!answered], character(0))
})
