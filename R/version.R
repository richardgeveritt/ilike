# Versions of .ilike files (owner, 2026-12-09; CLAUDE.md, "Old .ilike files
# keep working"; dev/interface.md, "Versions of .ilike files").
#
# A file names the package version it was written for with the line
#   // ilike-version: 0.0.3.1
# (a comment in both the ilike language and the old /***…***/ format, so the
# parsers need not know about it). A file without one is read as the current
# version. compile() converts every file from its version to the current one
# before reading it; the conversion is a chain of steps, one for each change
# to the package that altered the meaning or syntax of existing files.

ilike_version_line_pattern = "^[[:space:]]*//[[:space:]]*ilike-version[[:space:]]*:"
ilike_version_pattern = "^[[:space:]]*//[[:space:]]*ilike-version[[:space:]]*:[[:space:]]*([0-9]+(\\.[0-9]+)+)[[:space:]]*$"

# The conversion steps. Each is
#   list(at = "a.b.c.d", up = function(lines) …, down = function(lines) … or NULL,
#        note = "what changed")
# where `at` is the version that made the change: `up` rewrites the lines of a
# file written for a version before `at` into the form `at` reads, and `down`
# does the reverse (NULL when it cannot be done, e.g. a new feature with no old
# form). Converting a file from version v to version w applies, in order, `up`
# of every step with v < at <= w (or, when w < v, `down` of every step with
# w < at <= v, last first).
ilike_language_version_line = "^[[:space:]]*ilike[[:space:]]+[0-9]+(\\.[0-9]+)*[[:space:]]*$"
.ilike_version_steps = list(
  # 0.0.3.3 (owner, 2026-12-09): the ilike language's first line, "ilike 1.0",
  # is dropped; the package version is named by the "// ilike-version:" line
  list(at = "0.0.3.3", note = "the line \"ilike 1.0\" is dropped",
       up = function(lines) {
         i = grep(ilike_language_version_line, lines)
         if (length(i) > 0) lines[-i[1]] else lines
       },
       down = function(lines) {
         if (!ilike_lines_in_language(lines) || length(grep(ilike_language_version_line, lines)) > 0)
           return(lines)
         # before the first line that is not blank or a // comment
         body = which(!grepl("^[[:space:]]*(//.*)?$", lines))
         at = if (length(body) == 0) length(lines) + 1 else body[1]
         append(lines, "ilike 1.0", after = at - 1)
       }),
  # 0.0.3.64 (owner, 2026-12-11, C527): bouncy's default bounce is outer
  # (Sherlock & Thiery's); before, it was the bounce now called normal
  list(at = "0.0.3.64", note = "bouncy(...) without bounce = means bounce = outer, not normal",
       up = function(lines) ilike_add_missing_argument(lines, "bouncy", "bounce", "normal"),
       down = function(lines) ilike_add_missing_argument(lines, "bouncy", "bounce", "outer")),
  # 0.0.39.0 (owner, 2026-12-13, Z-Q3, C593): gradient = spsa(...) and
  # zeroth_order(...) difference only the factors with no exact gradient
  # (factors = estimated); before, every factor of the move (factors = all)
  list(at = "0.0.39.0", note = "gradient = spsa(...) and zeroth_order(...) without factors = mean factors = all, not estimated",
       up = function(lines) {
         for (f in c("spsa", "zeroth_order"))
           lines = ilike_add_missing_argument(lines, f, "factors", "all", after = "gradient[[:space:]]*=[[:space:]]*$")
         lines
       },
       down = function(lines) {
         for (f in c("spsa", "zeroth_order"))
         {
           missing = ilike_add_missing_argument(lines, f, "factors", "estimated", after = "gradient[[:space:]]*=[[:space:]]*$")
           if (!identical(missing, lines) ||
               any(grepl(paste0("gradient[[:space:]]*=[[:space:]]*", f, "\\([^)]*factors[[:space:]]*=[[:space:]]*estimated"), lines)))
             stop("gradient = ", f, "(...) with factors = estimated (the default since 0.0.39.0) has no earlier form: ",
                  "before 0.0.39.0 every factor of the move was differenced (give factors = all to convert the file).", call. = FALSE)
           lines = gsub(paste0("(gradient[[:space:]]*=[[:space:]]*", f, "\\([^)]*?),[[:space:]]*factors[[:space:]]*=[[:space:]]*all"), "\\1", lines, perl = TRUE)
         }
         lines
       }),
  # 0.0.123.0 (owner, 2026-12-16, ML1e): under annealing, subsample = m
  # gives minibatch gradients (before, the annealed factors passed it over and
  # the gradient was exact), and adapt = control_variate(...) is refused
  # (accepted since 0.0.126.0, C895: files written for 0.0.123.0 to 0.0.125.0
  # with it failed, so no step is needed; older ones lose it here with subsample)
  list(at = "0.0.123.0", note = "subsample = m in a section with annealing gives minibatch gradients; before, it had no effect there",
       up = function(lines) ilike_drop_annealed_subsampling(lines),
       down = function(lines) {
         if (!identical(ilike_drop_annealed_subsampling(lines), lines))
           stop("subsample = m in a section with annealing has no earlier form: before 0.0.123.0 it had no effect there ",
                "(remove it to convert the file).", call. = FALSE)
         lines
       }),
  # 0.0.144.0 (owner, 2026-12-16, GB13, C990): pro(…) without rate = means
  # rate = copies (the Bayes scale on the diagonal); before, rate = 1
  list(at = "0.0.144.0", note = "pro(...) without rate = means rate = copies, not 1",
       up = function(lines) ilike_add_missing_argument(lines, "pro", "rate", "1"),
       down = function(lines) {
         if (!identical(ilike_add_missing_argument(lines, "pro", "rate", "1"), lines))
           stop("pro(...) without rate = (rate = copies, the default since 0.0.144.0) has no earlier form written this way: ",
                "give rate = the number of copies to convert the file.", call. = FALSE)
         lines
       }),
  # 0.0.165.0 (owner, 2026-12-19, Q-DA6): in MCMC(), a screened move without
  # refresh = refreshes its estimated surrogates; before, it never refreshed
  list(at = "0.0.165.0", note = "a screened move without refresh = refreshes its estimated surrogates in MCMC(), not never",
       up = function(lines) {
         for (f in c("metropolis", "metropolis_hastings", "independent_mh", "exchange"))
           lines = ilike_add_missing_argument(lines, f, "refresh", "false", only_if = "screen[[:space:]]*=")
         lines
       },
       # (refresh did not exist before: nothing to write)
       down = function(lines) lines),
  # 0.0.248.2 (owner, 2026-12-23, C2420): am() and rb_am() on hmc, nuts and hug
  # keep the step given; before, they set it to 2.38/sqrt(d)
  list(at = "0.0.248.2", note = "am() and rb_am() on hmc, nuts and hug keep the step given, not 2.38/sqrt(d)",
       up = function(lines) ilike_random_walk_step(lines),
       down = function(lines) {
         if (!identical(ilike_random_walk_step(lines), lines))
           stop("am() and rb_am() on hmc, nuts and hug, which keep the step given since 0.0.248.2, have no earlier form: before, they set the step ",
                "to 2.38/sqrt(d) (give random_walk_step = true to convert the file).", call. = FALSE)
         gsub("(,[[:space:]]*)?random_walk_step[[:space:]]*=[[:space:]]*(true|false)", "", lines)
       }),
  # 0.0.249.0 (owner, 2026-12-23, MK): MFDS() uses the model's own noise
  # covariance where it can, and then the adjustment update; before, it always
  # estimated the noise, with the stochastic update by default. (A file does
  # not say which function runs a section: MFDS sections are those named
  # ...mfds... or setting delta_t, which only MFDS has.)
  list(at = "0.0.249.0", note = "MFDS without noise = uses the known noise covariance and shifter = adjustment() where it can, not noise = estimated and stochastic()",
       up = function(lines) {
         lines = ilike_add_mfds_setting(lines, "shifter", "stochastic()")
         ilike_add_mfds_setting(lines, "noise", "estimated")
       },
       down = function(lines) {
         if (!identical(ilike_add_mfds_setting(lines, "noise", "estimated"), lines) ||
             any(grepl("(?<![A-Za-z0-9_.])noise[[:space:]]*=[[:space:]]*(auto|known)(?![A-Za-z0-9_.])", sub("//.*", "", lines), perl = TRUE)))
           stop("MFDS with the known noise covariance (the default since 0.0.249.0) has no earlier form: before, the noise was estimated ",
                "(give noise = estimated to convert the file).", call. = FALSE)
         gsub("(?<![A-Za-z0-9_.])noise[[:space:]]*=[[:space:]]*estimated[[:space:]]*;?[[:space:]]?", "", lines, perl = TRUE)
       }),
  # 0.0.269.0 (owner, 2026-12-23, MA): with gaussian_abc, MFDS() adds the kernel's
  # variance to the noise; before, it used the simulator alone
  list(at = "0.0.269.0", note = "MFDS without noise = uses the kernel of gaussian_abc as part of the noise, not noise = estimated",
       up = function(lines) if (ilike_has_gaussian_abc(lines)) ilike_add_mfds_setting(lines, "noise", "estimated") else lines,
       down = function(lines) {
         if (ilike_has_gaussian_abc(lines) &&
             (!identical(ilike_add_mfds_setting(lines, "noise", "estimated"), lines) ||
              any(grepl("(?<![A-Za-z0-9_.])noise[[:space:]]*=[[:space:]]*(auto|known)(?![A-Za-z0-9_.])", sub("//.*", "", lines), perl = TRUE))))
           stop("MFDS with the kernel of gaussian_abc as part of the noise (the default since 0.0.269.0) has no earlier form: before, the tolerance was ",
                "ignored (give noise = estimated to convert the file).", call. = FALSE)
         lines
       }),
  # 0.0.273.1 (owner, 2026-12-24, C3370): target = ess(...) is refused; cess, equal
  # to it when the particles are resampled at every step, takes its place.
  # (Back: earlier versions have cess too, but not in IENKI(), and a file does
  # not say which function runs a section.)
  list(at = "0.0.273.1", note = "target = ess(...) is not available: cess(...) takes its place",
       up = function(lines) ilike_target_cess(lines),
       down = function(lines) lines),
  # 0.0.284.15 (owner, 2026-12-28, C5250): the variable of a sequence (the power
  # of annealing, ...) may not have the name of a variable of the model: before,
  # it was set over the model's, which gave a wrong evidence or an error
  list(at = "0.0.284.15", note = "the variable of a sequence has a name that is not a variable of the model",
       up = function(lines) ilike_rename_sequence_variable(lines),
       down = function(lines) {
         if (any(grepl("(?<![A-Za-z0-9_.])repeat[[:space:]]*\\([^)]*variable[[:space:]]*=", sub("//.*", "", lines), perl = TRUE)))
           stop("sequence = repeat(T, variable = ...) has no earlier form: before 0.0.284.15 the variable was always called power ",
                "(remove variable = to convert the file).", call. = FALSE)
         lines
       })
)

# (C5250) sequence = annealing(power, ...), where power is also a variable of the
# model (it has a statement power ~ ... in this file or in one compiled with
# it): the sequence's gets a name that nothing in the files uses, with a
# message, since the results change. repeat(T) gets variable = (its own is
# power). Not converted: a section with no sequence (it may be MCMC's), and a
# prior written as a function, whose variables are not seen here.
ilike_rename_sequence_variable = function(lines)
{
  text = paste(lines, collapse = "\n")
  mask = function(text, blank = " ")
  {
    chars = strsplit(text, "")[[1]]
    chars[!ilike_code_characters(chars) & chars != "\n"] = blank
    paste(chars, collapse = "")
  }
  plain = mask(text)
  everything = paste(c(plain, vapply(.ilike_env$converted_together, function(other) mask(paste(other, collapse = "\n")), character(1))), collapse = "\n")
  statements = regmatches(everything, gregexpr("(?<![A-Za-z0-9_.])[A-Za-z_][A-Za-z0-9_]*(?=[[:space:]]*(\\[[^]]*\\])?[[:space:]]*~)", everything, perl = TRUE))[[1]]
  # (every word of the files, strings and C++ code included: a name to avoid)
  words = unique(unlist(regmatches(c(text, unlist(.ilike_env$converted_together)), gregexpr("[A-Za-z_][A-Za-z0-9_]*", c(text, unlist(.ilike_env$converted_together))))))
  free = setdiff(c("beta", "temperature", paste0("sequence_variable", c("", seq_len(length(words))))), words)[1]
  before = "(?<![A-Za-z0-9_.])sequence[[:space:]]*=[[:space:]]*(ilike::)?"
  replace = function(text, plain, pattern, clash, new, called = identity)
  {
    found = gregexpr(pattern, plain, perl = TRUE)[[1]]
    if (found[1] == -1)
      return(text)
    start = attr(found, "capture.start")[, "name"]
    end = start + attr(found, "capture.length")[, "name"] - 1
    for (k in rev(seq_along(start)))
    {
      old = substr(plain, start[k], end[k])
      if (!clash(old))
        next
      text = paste0(substr(text, 1, start[k] - 1), new(old), substr(text, end[k] + 1, nchar(text)))
      message("An older .ilike file: the variable of its sequence has the name of a variable of the model (",
              called(old), "), so it is called ", free, " here. The results differ from those of the version it was written for, ",
              "which mixed the two up.")
    }
    text
  }
  renamed = replace(text, plain, paste0(before, "(annealing|tempering|data|level_set|nested_sampling)[[:space:]]*\\([[:space:]]*(variable[[:space:]]*=[[:space:]]*)?(?<name>[A-Za-z_][A-Za-z0-9_]*)"),
                    function(old) old %in% statements, function(old) free)
  # (the text's positions after a repeat(T) are not used again)
  renamed = replace(renamed, mask(renamed), paste0(before, "repeat[[:space:]]*\\((?<name>[^(),=]*)\\)"),
                    function(old) "power" %in% statements, function(old) paste0(old, ", variable = ", free), function(old) "power")
  if (identical(renamed, text))
    return(lines)
  out = strsplit(renamed, "\n", fixed = TRUE)[[1]]
  c(out, rep("", length(lines) - length(out))) # (strsplit drops empty last lines)
}

# (C3370) target = ess(...) becomes target = cess(...), also in target = all_of(...)
ilike_target_cess = function(lines)
{
  text = paste(lines, collapse = "\n")
  chars = strsplit(text, "")[[1]]
  masked = chars
  masked[!ilike_code_characters(chars) & chars != "\n"] = " "
  plain = paste(masked, collapse = "")
  found = gregexpr("(?<![A-Za-z0-9_.])target[[:space:]]*=[[:space:]]*(ilike::)?(ess|all_of)[[:space:]]*\\(", plain, perl = TRUE)[[1]]
  if (found[1] == -1)
    return(lines)
  at = integer(0)
  for (k in seq_along(found))
  {
    open = found[k] + attr(found, "match.length")[k] - 1
    depth = cumsum((masked[open:length(masked)] == "(") - (masked[open:length(masked)] == ")"))
    close = open + which(depth == 0)[1] - 1
    if (is.na(close))
      next
    # (for ess(...) its own name is the only one: nothing in its arguments is a criterion)
    names = gregexpr("(?<![A-Za-z0-9_.])ess(?=[[:space:]]*\\()", substr(plain, found[k], close), perl = TRUE)[[1]]
    if (names[1] != -1)
      at = c(at, found[k] + names - 1)
  }
  if (length(at) == 0)
    return(lines)
  chars[at] = paste0("c", chars[at])
  out = strsplit(paste(chars, collapse = ""), "\n", fixed = TRUE)[[1]]
  c(out, rep("", length(lines) - length(out))) # (strsplit drops empty last lines)
}

ilike_has_gaussian_abc = function(lines) any(grepl("(?<![A-Za-z0-9_.])gaussian_abc[[:space:]]*\\(", sub("//.*", "", lines), perl = TRUE))

# (MK) Each algorithm section for MFDS (its name has mfds in it, or it sets
# delta_t) that does not set `name` gets "name = value;" at its start.
ilike_add_mfds_setting = function(lines, name, value)
{
  text = paste(lines, collapse = "\n")
  chars = strsplit(text, "")[[1]]
  code = ilike_code_characters(chars)
  masked = chars
  masked[!code & chars != "\n"] = " "
  plain = paste(masked, collapse = "")
  sections = gregexpr("(?<![A-Za-z0-9_.])algorithm[[:space:]]+[A-Za-z_][A-Za-z0-9_.]*[[:space:]]*\\{", plain, perl = TRUE)[[1]]
  if (sections[1] == -1)
    return(lines)
  for (k in rev(seq_along(sections)))
  {
    open = sections[k] + attr(sections, "match.length")[k] - 1
    header = substr(plain, sections[k], open)
    depth = cumsum((masked[open:length(masked)] == "{") - (masked[open:length(masked)] == "}"))
    close = open + which(depth == 0)[1] - 1
    if (is.na(close))
      next
    body = substr(plain, open, close)
    sets = function(setting) grepl(paste0("(?<![A-Za-z0-9_.])", setting, "[[:space:]]*=(?!=)"), body, perl = TRUE)
    if ((!grepl("mfds", header, ignore.case = TRUE) && !sets("delta_t")) || sets(name))
      next
    text = paste0(substr(text, 1, open), " ", name, " = ", value, ";", substr(text, open + 1, nchar(text)))
  }
  out = strsplit(text, "\n", fixed = TRUE)[[1]]
  c(out, rep("", length(lines) - length(out))) # (strsplit drops empty last lines)
}

# (C2420) am() and rb_am() in moves made with hmc, nuts or hug
ilike_random_walk_step = function(lines)
{
  for (f in c("am", "rb_am"))
    lines = ilike_add_missing_argument(lines, f, "random_walk_step", "true", move = "(?<![A-Za-z0-9_.])(hmc|nuts|hug)[[:space:]]*\\(")
  lines
}

# (C527) Each call of the built-in `builtin` (or ilike::builtin) in the lines
# that has no argument `argument` gets ", argument = value" before its
# closing parenthesis; comments and strings are skipped.
#
# (C593) after: only calls whose preceding code ends with a match of this
# regular expression (e.g. "gradient = " before spsa(...)).
# (only_if: a pattern the call's arguments must match, e.g. moves with a
# screen; NULL: every call)
# (move: a pattern that the code between "move" and the call must match, e.g.
# the adaptors of moves made with hmc)
ilike_add_missing_argument = function(lines, builtin, argument, value, after = NULL, only_if = NULL, move = NULL)
{
  text = paste(lines, collapse = "\n")
  chars = strsplit(text, "")[[1]]
  n = length(chars)
  code = ilike_code_characters(chars)
  starts = gregexpr(paste0("(?<![A-Za-z0-9_.])", builtin, "[[:space:]]*\\("), text, perl = TRUE)[[1]]
  if (starts[1] == -1)
    return(lines)
  insertions = integer(0)
  for (k in seq_along(starts))
  {
    open = starts[k] + attr(starts, "match.length")[k] - 1
    if (!code[starts[k]])
      next
    if (!is.null(after) && !grepl(after, substr(text, max(1, starts[k] - 80), starts[k] - 1)))
      next
    # (move: what the statement "move ..." has before the call)
    if (!is.null(move))
    {
      before = seq_len(starts[k] - 1)
      statement = strsplit(paste(chars[before][code[before]], collapse = ""), "(?<![A-Za-z0-9_.])move(?![A-Za-z0-9_.])", perl = TRUE)[[1]]
      if ((length(statement) < 2) || !grepl(move, statement[length(statement)], perl = TRUE))
        next
    }
    depth = 0
    close = NA
    for (j in open:n)
    {
      if (!code[j]) next
      if (chars[j] == "(") depth = depth + 1
      if (chars[j] == ")") { depth = depth - 1; if (depth == 0) { close = j; break } }
    }
    if (is.na(close))
      next
    inside = if (close > open + 1) paste(chars[(open + 1):(close - 1)][code[(open + 1):(close - 1)]], collapse = "") else ""
    if (!is.null(only_if) && !grepl(only_if, inside))
      next
    if (!grepl(paste0("(^|[,(])[[:space:]]*", argument, "[[:space:]]*="), inside))
      insertions = c(insertions, close)
  }
  for (j in sort(insertions, decreasing = TRUE))
  {
    inserted = paste0(if (inside_is_empty(chars, j)) "" else ", ", argument, " = ", value)
    chars = append(chars, strsplit(inserted, "")[[1]], after = j - 1)
  }
  # (the number of lines is unchanged; strsplit drops trailing empty ones)
  out = strsplit(paste(chars, collapse = ""), "\n", fixed = TRUE)[[1]]
  c(out, rep("", length(lines) - length(out)))
}

# which characters are code (not in a // comment, /* */ comment or string)
ilike_code_characters = function(chars)
{
  n = length(chars)
  code = rep(TRUE, n)
  i = 1
  while (i <= n)
  {
    if ((chars[i] == "/") && (i < n) && (chars[i + 1] == "/"))
    {
      j = i
      while ((j <= n) && (chars[j] != "\n")) j = j + 1
      code[i:(j - 1)] = FALSE
      i = j
    }
    else if ((chars[i] == "/") && (i < n) && (chars[i + 1] == "*"))
    {
      j = i + 2
      while ((j < n) && !((chars[j] == "*") && (chars[j + 1] == "/"))) j = j + 1
      code[i:min(n, j + 1)] = FALSE
      i = j + 2
    }
    else if (chars[i] == "\"")
    {
      j = i + 1
      while ((j <= n) && (chars[j] != "\"")) j = j + if (chars[j] == "\\") 2 else 1
      code[i:min(n, j)] = FALSE
      i = j + 1
    }
    else
      i = i + 1
  }
  code
}

# (ML1e) In every algorithm section that anneals (has annealing(...)), the
# arguments subsample = m and the adaptors control_variate(...) are removed,
# with their commas (and adapt = when control_variate(...) is its value).
# Comments and strings are skipped; the number of lines is unchanged.
ilike_drop_annealed_subsampling = function(lines)
{
  text = paste(lines, collapse = "\n")
  chars = strsplit(text, "")[[1]]
  n = length(chars)
  if (n == 0)
    return(lines)
  code = ilike_code_characters(chars)
  # the code alone (other characters as spaces), for the regular expressions
  plain = paste(ifelse(code, chars, ifelse(chars == "\n", "\n", " ")), collapse = "")
  # the position of the bracket closing the one at `open`, NA if none
  closing = function(open)
  {
    depth = 0
    for (j in open:n)
    {
      if (!code[j]) next
      if (chars[j] %in% c("(", "[", "{")) depth = depth + 1
      if (chars[j] %in% c(")", "]", "}")) { depth = depth - 1; if (depth == 0) return(j) }
    }
    NA
  }
  # the end of an argument's value starting at `from`: the last character
  # before a comma or closing bracket at its own depth
  value_end = function(from)
  {
    depth = 0
    for (j in from:n)
    {
      if (!code[j]) next
      if (chars[j] %in% c("(", "[", "{")) depth = depth + 1
      if (chars[j] %in% c(")", "]", "}")) { if (depth == 0) return(j - 1); depth = depth - 1 }
      if ((chars[j] == ",") && (depth == 0)) return(j - 1)
    }
    n
  }
  # an item [a, b] of an argument list removed with one of its commas
  with_comma = function(a, b)
  {
    k = a - 1
    while ((k >= 1) && grepl("[[:space:]]", chars[k])) k = k - 1
    if ((k >= 1) && (chars[k] == ","))
      return(c(k, b))
    k = b + 1
    while ((k <= n) && grepl("[[:space:]]", chars[k])) k = k + 1
    if ((k <= n) && (chars[k] == ","))
    {
      k = k + 1
      while ((k <= n) && (chars[k] == " ")) k = k + 1
      return(c(a, k - 1))
    }
    c(a, b)
  }
  removals = list()
  sections = gregexpr("(?<![A-Za-z0-9_.])algorithm[[:space:]]+[A-Za-z_][A-Za-z0-9_.]*[[:space:]]*\\{", plain, perl = TRUE)[[1]]
  if (sections[1] == -1)
    return(lines)
  for (k in seq_along(sections))
  {
    open = sections[k] + attr(sections, "match.length")[k] - 1
    close = closing(open)
    if (is.na(close))
      next
    body = substr(plain, open, close)
    if (!grepl("(?<![A-Za-z0-9_.])annealing[[:space:]]*\\(", body, perl = TRUE))
      next
    hits = gregexpr("(?<![A-Za-z0-9_.])subsample[[:space:]]*=", body, perl = TRUE)[[1]]
    if (hits[1] != -1)
      for (h in seq_along(hits))
      {
        a = open + hits[h] - 1
        removals[[length(removals) + 1]] = with_comma(a, value_end(a + attr(hits, "match.length")[h]))
      }
    hits = gregexpr("(?<![A-Za-z0-9_.])control_variate[[:space:]]*\\(", body, perl = TRUE)[[1]]
    if (hits[1] != -1)
      for (h in seq_along(hits))
      {
        a = open + hits[h] - 1
        b = closing(a + attr(hits, "match.length")[h] - 1)
        if (is.na(b))
          next
        before = substr(plain, max(1, a - 40), a - 1)
        adapt = regexpr("adapt[[:space:]]*=[[:space:]]*$", before)
        if (adapt != -1)
          a = a - (nchar(before) - adapt + 1)
        removals[[length(removals) + 1]] = with_comma(a, b)
      }
  }
  if (length(removals) == 0)
    return(lines)
  keep = rep(TRUE, n)
  for (r in removals)
    keep[r[1]:r[2]] = FALSE
  keep[chars == "\n"] = TRUE
  out = strsplit(paste(chars[keep], collapse = ""), "\n", fixed = TRUE)[[1]]
  c(out, rep("", length(lines) - length(out)))
}

# whether the parentheses closing at position j enclose nothing but spaces
inside_is_empty = function(chars, j)
{
  k = j - 1
  while ((k >= 1) && grepl("[[:space:]]", chars[k])) k = k - 1
  (k >= 1) && (chars[k] == "(")
}

# Whether lines are in the ilike language (not the old /***...***/ format).
ilike_lines_in_language = function(lines)
{
  is_ilike_language_text(paste(lines, collapse = "\n"))
}

#' Versions of the ilike package and their dates
#'
#' The versions of the package, with the date each was first made and a note
#' on what it changed. \code{\link{recommend_ilike_version}} uses the dates.
#'
#' @return A data frame with columns \code{version} (character), \code{date}
#'   (Date) and \code{note} (character), oldest first.
#' @export
ilike_versions <- function()
{
  f = system.file("ilike_versions.csv", package = "ilike")
  if (!nzchar(f))
    stop("ilike_versions: the version history (inst/ilike_versions.csv) is missing from the installed package.")
  v = utils::read.csv(f, colClasses = "character", na.strings = character(0))
  v$date = as.Date(v$date)
  v[order(package_version(v$version)), , drop = FALSE]
}

current_ilike_version = function()
{
  as.character(utils::packageVersion("ilike"))
}

# A version given by the user (an argument or a file's line), checked.
checked_ilike_version = function(version, what)
{
  v = tryCatch(package_version(version), error = function(e) NULL)
  if (is.null(v) || length(v) != 1)
    stop(paste0(what, " \"", version, "\" is not a version number (a.b.c.d, e.g. ", current_ilike_version(), ")."), call. = FALSE)
  if (v > package_version(current_ilike_version()))
    stop(paste0(what, " ", version, " is newer than this ilike (", current_ilike_version(),
                "): install that version of ilike, or a later one, to read it."), call. = FALSE)
  as.character(v)
}

# The version a file names, or NA if it names none.
ilike_file_version = function(lines, filename = "the file")
{
  candidates = grep(ilike_version_line_pattern, lines, value = TRUE)
  if (length(candidates) == 0)
    return(NA_character_)
  bad = candidates[!grepl(ilike_version_pattern, candidates)]
  if (length(bad) > 0)
    stop(paste0(filename, ": the version line \"", trimws(bad[1]), "\" should be \"// ilike-version: a.b.c.d\" (e.g. ",
                current_ilike_version(), ")."), call. = FALSE)
  found = unique(sub(ilike_version_pattern, "\\1", candidates))
  if (length(found) > 1)
    stop(paste0(filename, " names more than one ilike version (", paste(found, collapse = ", "),
                "): keep one \"// ilike-version:\" line."), call. = FALSE)
  checked_ilike_version(found, paste0(filename, ": version"))
}

# The lines with their version line set to `version` (added at the top if
# there is none).
set_ilike_version_line = function(lines, version)
{
  line = paste0("// ilike-version: ", version)
  i = grep(ilike_version_line_pattern, lines)
  if (length(i) == 0)
    return(c(line, lines))
  lines[i[1]] = line
  if (length(i) > 1)
    lines = lines[-i[-1]]
  lines
}

# Converts the lines of a file from version `from` to version `to` by the
# steps (see .ilike_version_steps).
convert_ilike_version_lines = function(lines, from, to, filename = "the file", steps = .ilike_version_steps)
{
  from = package_version(from)
  to = package_version(to)
  if (length(steps) == 0 || from == to)
    return(lines)
  at = package_version(vapply(steps, function(s) s$at, character(1)))
  steps = steps[order(at)]
  at = sort(at)
  if (to > from)
  {
    for (s in steps[at > from & at <= to])
      lines = s$up(lines)
  }
  else
  {
    for (s in rev(steps[at > to & at <= from]))
    {
      if (is.null(s$down))
        stop(paste0(filename, ": cannot be converted back to version ", as.character(to), ", since version ", s$at,
                    " changed something with no earlier form (", s$note, ")."), call. = FALSE)
      lines = s$down(lines)
    }
  }
  lines
}

#' Convert .ilike files between versions of the package
#'
#' Rewrites .ilike files written for one version of the package in the form
#' another version reads. A file names the version it was written for with the
#' line \code{// ilike-version: a.b.c.d}; \code{\link{compile}} calls this
#' conversion on every file it reads, so files written for older versions keep
#' working.
#'
#' @param filenames The .ilike files.
#' @param from (optional) The version the files were written for. By default,
#'   the version each file names; a file that names none is an error (see
#'   \code{\link{recommend_ilike_version}}).
#' @param to (optional) The version to convert to; by default this ilike's
#'   version.
#' @param output (optional) Names of the files to write, one per input. If not
#'   given, nothing is written.
#' @param overwrite (optional) If TRUE, existing output files are replaced.
#' @return Invisibly, a list with the converted lines of each file (with the
#'   version line set to \code{to}).
#' @export
convert_ilike_version <- function(filenames, from = NULL, to = current_ilike_version(), output = NULL, overwrite = FALSE)
{
  if (length(filenames) == 0)
    stop("convert_ilike_version: no files given.", call. = FALSE)
  if (!is.null(output) && length(output) != length(filenames))
    stop("convert_ilike_version: give one output file per input file.", call. = FALSE)
  to = checked_ilike_version(to, "convert_ilike_version: the version to convert to,")
  if (!is.null(from))
    from = checked_ilike_version(from, "convert_ilike_version: the version to convert from,")
  result = list()
  # (C5250) what a step may need of the files compiled with the one converted
  on.exit(.ilike_env$converted_together <- NULL, add = TRUE)
  for (i in seq_along(filenames))
  {
    f = filenames[i]
    if (!file.exists(f))
      stop(paste0("convert_ilike_version: the file ", f, " does not exist."), call. = FALSE)
    lines = readLines(f, warn = FALSE)
    named = ilike_file_version(lines, f)
    .ilike_env$converted_together = lapply(filenames[-i][file.exists(filenames[-i])], readLines, warn = FALSE)
    v = if (!is.null(from)) from else named
    if (is.na(v))
    {
      r = recommend_ilike_version(f)
      stop(paste0("convert_ilike_version: ", f, " does not name the ilike version it was written for. Add the line \"// ilike-version: a.b.c.d\" ",
                  "or give `from`; ", r$reason, "."), call. = FALSE)
    }
    if (!is.na(named) && !is.null(from) && named != from)
      warning(paste0("convert_ilike_version: ", f, " names version ", named, " but is converted from ", from, ", as asked."), call. = FALSE)
    converted = set_ilike_version_line(convert_ilike_version_lines(lines, v, to, f), to)
    if (!is.null(output))
    {
      if (file.exists(output[i]) && !overwrite)
        stop(paste0("convert_ilike_version: ", output[i], " exists (overwrite = TRUE replaces it)."), call. = FALSE)
      writeLines(converted, output[i])
    }
    result[[f]] = converted
  }
  invisible(result)
}

# The time a file was created, where the system records it (NA otherwise).
ilike_file_birth_time = function(filename)
{
  sys = Sys.info()[["sysname"]]
  args = if (sys == "Darwin") c("-f", "%B") else if (sys == "Linux") c("-c", "%W") else return(NA)
  out = tryCatch(suppressWarnings(system2("stat", c(args, shQuote(filename)), stdout = TRUE, stderr = FALSE)),
                 error = function(e) character(0))
  seconds = suppressWarnings(as.numeric(out[1]))
  if (length(out) == 0 || is.na(seconds) || seconds <= 0)
    return(NA)
  as.POSIXct(seconds, origin = "1970-01-01")
}

#' Suggest the package version an .ilike file was written for
#'
#' For a file without a version line, suggests the version of ilike that was
#' current when the file was last modified (from the dates in
#' \code{\link{ilike_versions}}), and lists the versions current between its
#' creation (where the system records it) and its last modification.
#'
#' @param filename The .ilike file.
#' @return A list with \code{version} (the suggestion), \code{versions} (every
#'   version current while the file was written), \code{created} and
#'   \code{modified} (times; \code{created} is NA where the system does not
#'   record it) and \code{reason} (a sentence explaining the suggestion).
#' @export
recommend_ilike_version <- function(filename)
{
  if (!file.exists(filename))
    stop(paste0("recommend_ilike_version: the file ", filename, " does not exist."), call. = FALSE)
  v = ilike_versions()
  modified = file.info(filename)$mtime
  created = ilike_file_birth_time(filename)
  # the version current on a date: the last one made on or before it
  in_force = function(t) {
    i = which(v$date <= as.Date(t))
    if (length(i) == 0) 1 else max(i)
  }
  last = in_force(modified)
  first = if (is.na(created) || created > modified) last else in_force(created)
  version = v$version[last]
  versions = v$version[first:last]
  reason = paste0("suggested from the file's dates: version ", version, " was current when it was last modified (",
                  format(as.Date(modified)), ")",
                  if (length(versions) > 1) paste0(", and versions ", versions[1], " to ", version, " while it was written (created ",
                                                   format(as.Date(created)), ")") else "")
  list(version = version, versions = versions, created = created, modified = modified, reason = reason)
}

# For compile(): converts each file from the version it names to the current
# one. Files whose text the conversion changes are written to a temporary
# copy, beside the original where possible (so that files they name by
# relative path are still found).
prepare_ilike_versions = function(filenames)
{
  current = current_ilike_version()
  files = filenames
  unversioned = character(0)
  temporary = character(0)
  on.exit(.ilike_env$converted_together <- NULL, add = TRUE) # (C5250)
  for (i in seq_along(filenames))
  {
    lines = readLines(filenames[i], warn = FALSE)
    v = ilike_file_version(lines, filenames[i])
    .ilike_env$converted_together = lapply(filenames[-i], readLines, warn = FALSE)
    if (is.na(v))
    {
      unversioned = c(unversioned, filenames[i])
      next
    }
    converted = convert_ilike_version_lines(lines, v, current, filenames[i])
    if (!identical(converted, lines))
    {
      copy = file.path(dirname(filenames[i]), paste0(".ilike-converted-", basename(filenames[i])))
      if (!tryCatch(file.create(copy, showWarnings = FALSE), error = function(e) FALSE))
        copy = file.path(tempfile("ilike_version"), basename(filenames[i]))
      dir.create(dirname(copy), showWarnings = FALSE, recursive = TRUE)
      writeLines(set_ilike_version_line(converted, current), copy)
      files[i] = copy
      temporary = c(temporary, copy)
    }
  }
  list(files = files, unversioned = unversioned, temporary = temporary)
}

# For compile(): an error while reading files without a version line may come
# from a file written for an older ilike, so the error says how to name the
# version, with a suggestion for each such file.
ilike_version_error = function(e, prepared)
{
  # (not for a refusal of the old format, which says what to do, nor for a
  # failure to load a built model, which no version line explains)
  if (length(prepared$unversioned) == 0 || inherits(e, c("ilike_old_format_error", "ilike_load_error")))
    stop(e)
  suggestions = vapply(prepared$unversioned, function(f) {
    r = recommend_ilike_version(f)
    paste0("  ", f, ": \"// ilike-version: ", r$version, "\" (", r$reason, ")")
  }, character(1))
  stop(paste0(conditionMessage(e), "\n\n",
              "A file without a version line is read as written for this ilike (", current_ilike_version(), "). ",
              "If a file was written for an older version, add a line naming it, \"// ilike-version: a.b.c.d\":\n",
              paste(suggestions, collapse = "\n")), call. = FALSE)
}
