# write_model(): a model in the ilike language written as mathematics, in LaTeX
# or markdown (dev/interface.md, "Writing out a model and an algorithm").
#
# It works from the syntax tree, so the model is described as it is written and
# nothing is compiled. A statement is either written exactly or listed under
# "Not described" with its source: nothing is left out silently. Whatever cannot
# be written exactly calls not_described(), which gives up that one statement.

not_described <- function(reason)
  stop(structure(class = c("ilike_not_described", "error", "condition"), list(message = reason, call = NULL)))

# --- the source text of a piece of the tree (for "Not described" and code) ---

source_text <- function(e)
{
  if (is.null(e))
    return("")
  listed = function(x)
  {
    keys = names(x)
    text = vapply(x, source_text, character(1))
    if (!is.null(keys))
      text = ifelse(keys == "", text, paste(keys, "=", text))
    paste(text, collapse = ", ")
  }
  prefix = if (is.null(e$namespace) || e$namespace == "") "" else paste0(e$namespace, "::")
  switch(e$expression,
         number = number_source(e$value),
         string = paste0("\"", e$value, "\""),
         logical = if (isTRUE(e$value)) "true" else "false",
         empty = "",
         name = paste0(prefix, e$name),
         member = paste0(source_text(e$target), "$", e$name),
         call = if (e[["function"]] %in% condition_operators) condition_source(e)
                else paste0(prefix, e[["function"]], "(", listed(e$arguments), ")"),
         vector = paste0("[", listed(e$elements), "]"),
         index = paste0(source_text(e$target), "[", listed(e$indices), "]"),
         unary = paste0(e$operator, source_operand(e$operand)),
         binary = if (e$operator %in% c("^", ":")) paste0(source_operand(e$left), e$operator, source_operand(e$right))
                  else paste(source_operand(e$left), e$operator, source_operand(e$right)),
         sum = paste0(if (is.null(e$reduce)) "sum" else e$reduce, "(", e$index, " in ", source_text(e$range), ", ", source_text(e$body), ")"),
         "...")
}

# (C2530) the condition of ifelse(condition, a, b): its operators are calls
# named by their symbols
condition_operators <- c(">", ">=", "<", "<=", "==", "!=", "&&", "||", "!")

condition_source <- function(e)
{
  f = e[["function"]]
  inside = function(x) if ((f %in% c("&&", "||", "!")) && (x$expression == "call") && (x[["function"]] %in% condition_operators))
    paste0("(", source_text(x), ")") else source_text(x)
  if (f == "!") paste0("!", inside(e$arguments[[1]])) else paste(inside(e$arguments[[1]]), f, inside(e$arguments[[2]]))
}

# (brackets around every compound operand: always right, if not always needed)
source_operand <- function(e)
  if (e$expression %in% c("binary", "unary")) paste0("(", source_text(e), ")") else source_text(e)

number_source <- function(v)
  if (is.infinite(v)) (if (v > 0) "Inf" else "-Inf") else format(v, digits = 15)

statement_source <- function(st)
{
  if (identical(st$keyword, "for"))
    return(paste0("for (", st$index, " in ", source_text(st$range), ") { ",
                  paste(vapply(st$body, statement_source, character(1)), collapse = "; "), " }"))
  left = paste(c(if (nzchar(st$keyword)) st$keyword, source_text(st$target)), collapse = " ")
  text = if (is.null(st$value)) left else paste(left, st$operator, source_text(st$value))
  if (length(st$body) > 0)
    text = paste0(text, " { ", paste(vapply(st$body, statement_source, character(1)), collapse = "; "), " }")
  text
}

# --- symbols --------------------------------------------------------------------

greek_letters = c("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda", "mu", "nu",
                  "xi", "pi", "rho", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega", "Gamma", "Delta", "Theta",
                  "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi", "Psi", "Omega")

upright <- function(name)
  paste0("\\mathrm{", gsub("_", "\\_", name, fixed = TRUE), "}")

# The symbol of a name: a Greek or single letter, or either with a subscript
# (tau0, sigma_obs; a superscript in brackets when the variable has indices of
# its own, so that theta1[j] is not read as theta[1, j]), or else upright text.
default_symbol <- function(name, indexed)
{
  letter = function(x) if (x %in% greek_letters) paste0("\\", x) else if (nchar(x) == 1) x else NULL
  if (!is.null(letter(name)))
    return(letter(name))
  parts = regmatches(name, regexec("^([A-Za-z]+?)(_[A-Za-z0-9_]+|[0-9]+)$", name, perl = TRUE))[[1]]
  if ((length(parts) == 3) && !is.null(letter(parts[2])))
  {
    label = sub("^_", "", parts[3])
    if (!grepl("^([0-9]+|[A-Za-z])$", label))
      label = upright(label)
    return(paste0(letter(parts[2]), if (indexed) paste0("^{(", label, ")}") else paste0("_{", label, "}")))
  }
  upright(name)
}

# the names in the model, and those written with indices
names_in <- function(x, found = list(all = character(0), indexed = character(0)))
{
  if (!is.list(x))
    return(found)
  if (identical(x$expression, "name") && identical(x$namespace, ""))
    found$all = c(found$all, x$name)
  if (identical(x$expression, "index") && identical(x$target$expression, "name"))
    found$indexed = c(found$indexed, x$target$name)
  if (is.character(x$index))
    found$all = c(found$all, x$index)
  for (item in x)
    found = names_in(item, found)
  found
}

# (timed: names that take the subscript of a state-space model's index)
model_symbols <- function(trees, given, timed = character(0))
{
  found = names_in(trees)
  found$indexed = c(found$indexed, timed)
  all_names = unique(found$all)
  symbols = vapply(all_names, function(n) default_symbol(n, n %in% found$indexed), character(1))
  names(symbols) = all_names
  symbols[names(given)] = unlist(given)
  # two names must not share a symbol (theta1 and theta_1)
  shared = symbols %in% symbols[duplicated(symbols)] & !(names(symbols) %in% names(given))
  symbols[shared] = vapply(names(symbols)[shared], upright, character(1))
  symbols
}

# --- expressions ------------------------------------------------------------------

# An expression as {tex, level}: level 1 a sum or a leading minus, 2 a product,
# 3 a fraction, 4 something with a superscript, 5 anything that needs no brackets.
# minus: level 1 only because of a leading minus (a product can follow it).
bracketed <- function(tex) paste0("\\left(", tex, "\\right)")

at_level <- function(part, level)
  if (part$level < level) bracketed(part$tex) else part$tex

number_tex <- function(v)
{
  if (is.infinite(v))
    return(if (v > 0) "\\infty" else "-\\infty")
  text = format(v, digits = 15)
  if (grepl("e", text, fixed = TRUE))
  {
    parts = strsplit(text, "e", fixed = TRUE)[[1]]
    power = paste0("10^{", as.integer(parts[2]), "}")
    return(if (parts[1] == "1") power else paste0(parts[1], " \\times ", power))
  }
  text
}

is_number <- function(e, value = NULL)
  identical(e$expression, "number") && (is.null(value) || (e$value == value))

# numbers written out: a number, a vector or a matrix (NULL: something else)
literal_value <- function(e)
{
  if (is_number(e))
    return(e$value)
  if (!identical(e$expression, "vector") || (length(e$elements) == 0))
    return(NULL)
  if (all(vapply(e$elements, is_number, logical(1))))
    return(vapply(e$elements, function(x) as.numeric(x$value), numeric(1)))
  rows = lapply(e$elements, literal_value)
  if (any(vapply(rows, function(r) is.null(r) || is.matrix(r), logical(1))) || (length(unique(lengths(rows))) != 1) ||
      !all(vapply(e$elements, function(x) identical(x$expression, "vector"), logical(1))))
    return(NULL)
  do.call(rbind, rows)
}

tex <- function(e, w) tex_part(e, w)$tex

tex_part <- function(e, w)
{
  part = function(text, level = 5) list(tex = text, level = level)
  switch(e$expression,
         number = {
           text = number_tex(e$value)
           if (e$value < 0)
             return(list(tex = text, level = 1, minus = TRUE))
           part(text, if (grepl("times", text, fixed = TRUE)) 2 else if (grepl("^", text, fixed = TRUE)) 4 else 5)
         },
         name = {
           if (nzchar(e$namespace) || !(e$name %in% names(w$symbols)))
             not_described(paste0("it uses ", source_text(e)))
           symbol = timed_symbol(e$name, w)
           part(symbol, if (grepl("^", symbol, fixed = TRUE)) 4 else 5)
         },
         index = {
           target = tex_part(e$target, w)
           if (!identical(e$target$expression, "name"))
             not_described("it indexes an expression")
           indices = vapply(e$indices, index_tex, character(1), w = w)
           indices = paste(indices, collapse = ", ")
           timed = e$target$name %in% names(w$timed) # (x_{t} and its element 1: x_{t, 1})
           part(if (timed) with_subscript(target$tex, indices) else paste0(target$tex, "_{", indices, "}"), target$level)
         },
         vector = {
           rows = vapply(e$elements, function(x) identical(x$expression, "vector"), logical(1))
           if (any(rows))
           {
             if (!all(rows))
               not_described("it has a vector mixing numbers and rows")
             lines = vapply(e$elements, function(r) paste(vapply(r$elements, tex, character(1), w = w), collapse = " & "), character(1))
             part(paste0("\\begin{pmatrix} ", paste(lines, collapse = " \\\\ "), " \\end{pmatrix}"))
           }
           else
             part(bracketed(paste(vapply(e$elements, tex, character(1), w = w), collapse = ", ")))
         },
         unary = {
           if (e$operator != "-")
             not_described(paste("it uses the operator", e$operator))
           list(tex = paste0("-", at_level(tex_part(e$operand, w), 2)), level = 1, minus = TRUE)
         },
         binary = binary_tex(e, w),
         sum = if (!is.null(e$reduce))
         {
           # max(k in a:b, ...) and min: the terms in braces, so that what follows is not taken in
           part(paste0(sub("sum", e$reduce, sum_sign(e$index, e$range, w, under = TRUE), fixed = TRUE), " \\left\\{", tex(e$body, w), "\\right\\}"))
         }
         else
         {
           body = at_level(tex_part(e$body, w), 2)
           part(paste0(sum_sign(e$index, e$range, w), " ", body), 1)
         },
         call = call_tex(e, w),
         not_described(paste0("it uses ", source_text(e))))
}

index_tex <- function(e, w)
{
  if (e$expression == "empty")
    return("\\cdot")
  if (identical(e$operator, ":"))
    return(paste0(tex(e$left, w), "{:}", tex(e$right, w)))
  tex(e, w)
}

binary_tex <- function(e, w)
{
  op = e$operator
  left = tex_part(e$left, w)
  right = tex_part(e$right, w)
  # (a leading minus is safe on the left of a product, a sum is not)
  leading_minus = isTRUE(left$minus)
  signed = function(text) if (startsWith(text, "-")) bracketed(text) else text
  if (op == "/")
    return(list(tex = paste0("\\frac{", left$tex, "}{", right$tex, "}"), level = 3))
  if (op == "^")
    return(list(tex = paste0(at_level(left, 5), "^{", right$tex, "}"), level = 4))
  if (op %in% c("*", "%*%"))
  {
    if (op == "%*%")
      w$matrix_product = TRUE
    a = if (leading_minus) left$tex else at_level(left, 2)
    b = signed(at_level(right, 2))
    # (two numbers side by side would read as one)
    times = if (grepl("^[0-9]", b)) " \\times " else " \\, "
    return(list(tex = paste0(a, times, b), level = if (leading_minus) 1 else 2, minus = leading_minus))
  }
  if (op %in% c("+", "-"))
  {
    # (a sum sign would take in what follows it)
    a = if (ends_with_sum(e$left)) bracketed(left$tex) else left$tex
    b = signed(if (op == "-") at_level(right, 2) else right$tex)
    return(list(tex = paste(a, op, b), level = 1))
  }
  not_described(paste("it uses the operator", op))
}

ends_with_sum <- function(e)
  ((e$expression == "sum") && is.null(e$reduce)) || ((e$expression == "binary") && (e$operator %in% c("+", "-")) && ends_with_sum(e$right)) ||
  ((e$expression == "unary") && ends_with_sum(e$operand))

call_tex <- function(e, w)
{
  f = e[["function"]]
  if (nzchar(e$namespace))
    not_described(paste0("it calls ", source_text(e)))
  arguments = e$arguments
  if (!is.null(names(arguments)) && any(names(arguments) != ""))
    not_described(paste0("it calls ", f, " with named arguments"))
  n = length(arguments)
  parts = lapply(arguments, tex_part, w = w)
  text = vapply(parts, function(p) p$tex, character(1))
  part = function(tex, level = 5) list(tex = tex, level = level)
  # (C2530) ifelse and its condition: a number is true unless 0
  if (f %in% condition_operators)
  {
    truth = function(k)
    {
      x = arguments[[k]]
      if ((x$expression == "call") && (x[["function"]] %in% condition_operators)) at_level(parts[[k]], 2) else paste(text[k], "\\neq 0")
    }
    if (f == "!")
      return(part(paste0("\\text{not } ", truth(1)), 1))
    if (f %in% c("&&", "||"))
      return(part(paste(truth(1), if (f == "&&") "\\text{ and }" else "\\text{ or }", truth(2)), 1))
    sign = c(">" = ">", ">=" = "\\ge", "<" = "<", "<=" = "\\le", "==" = "=", "!=" = "\\neq")[[f]]
    return(part(paste(text[1], sign, text[2]), 2))
  }
  if (f == "ifelse")
  {
    x = arguments[[1]]
    condition = if ((x$expression == "call") && (x[["function"]] %in% condition_operators)) text[1] else paste(text[1], "\\neq 0")
    return(part(paste0("\\begin{cases} ", text[2], " & \\text{if } ", condition, " \\\\ ", text[3], " & \\text{otherwise} \\end{cases}")))
  }
  named = c("exp", "log", "sin", "cos", "tanh", "min", "max")
  if ((f %in% named) && (n == (if (f %in% c("min", "max")) 2 else 1)))
    return(part(paste0("\\", f, bracketed(paste(text, collapse = ", ")))))
  if (n == 1)
  {
    a = parts[[1]]
    switch(f,
           sqrt = return(part(paste0("\\sqrt{", a$tex, "}"))),
           abs = return(part(paste0("\\left|", a$tex, "\\right|"))),
           inv_logit = , ilogit = return(part(paste0("\\operatorname{logit}^{-1}", bracketed(a$tex)))),
           logit = return(part(paste0("\\operatorname{logit}", bracketed(a$tex)))),
           lgamma = return(part(paste0("\\log\\Gamma", bracketed(a$tex)))),
           log1p = return(part(paste0("\\log", bracketed(paste("1 +", if (startsWith(a$tex, "-")) bracketed(a$tex) else a$tex))))),
           expm1 = return(part(paste0("\\exp", bracketed(a$tex), " - 1"), 1)),
           step = return(part(paste0("\\mathbf{1}\\left\\{", a$tex, " \\ge 0\\right\\}"))),
           t = return(part(paste0(at_level(a, 5), "^{\\top}"), 4)),
           solve = return(part(paste0(at_level(a, 5), "^{-1}"), 4)),
           diag = {
             x = arguments[[1]]
             size = is_number(x) || ((x$expression == "name") && identical(w$constant_types[[x$name]], "int"))
             if (size)
               return(part(paste0("\\mathbf{I}_{", a$tex, "}")))
             if (x$expression == "vector")
               return(part(paste0("\\operatorname{diag}", bracketed(paste(vapply(x$elements, tex, character(1), w = w), collapse = ", ")))))
           })
  }
  if ((n == 1) && (f %in% c("length", "nrow", "ncol")))
  {
    w$notes = unique(c(w$notes, switch(f, length = "$\\operatorname{length}(y)$ is the number of elements of $y$.", nrow = "$\\operatorname{nrow}(y)$ is the number of rows of $y$.", ncol = "$\\operatorname{ncol}(y)$ is the number of columns of $y$.")))
    return(part(paste0("\\operatorname{", f, "}", bracketed(text))))
  }
  if (n == 2)
    switch(f,
           rep = {
             w$notes = unique(c(w$notes, "$\\mathbf{1}_{n}$ is a vector of $n$ ones."))
             ones = paste0("\\mathbf{1}_{", text[2], "}")
             return(if (is_number(arguments[[1]], 1)) part(ones) else part(paste0(at_level(parts[[1]], 2), " \\, ", ones), 2))
           },
           pow = return(binary_tex(list(expression = "binary", operator = "^", left = arguments[[1]], right = arguments[[2]]), w)),
           equals = return(part(paste0("\\mathbf{1}\\left\\{", text[1], " = ", text[2], "\\right\\}"))),
           solve = return(part(paste0(at_level(parts[[1]], 5), "^{-1} \\, ", at_level(parts[[2]], 3)), 2)))
  not_described(paste0("it uses the function ", f))
}

# --- loops ----------------------------------------------------------------------

range_ends <- function(range)
  if (identical(range$operator, ":")) list(range$left, range$right) else NULL

# "j = 1, ..., J" or "j in {1, 3, 5}"
range_tex <- function(index, range, w)
{
  symbol = w$symbols[[index]]
  ends = range_ends(range)
  if (is.null(ends))
  {
    if (range$expression == "vector")
      return(paste0(symbol, " \\in \\left\\{", paste(vapply(range$elements, tex, character(1), w = w), collapse = ", "), "\\right\\}"))
    return(paste0(symbol, " \\in ", tex(range, w)))
  }
  if (is_number(ends[[1]]) && is_number(ends[[2]]) && (ends[[2]]$value - ends[[1]]$value <= 2) && (ends[[2]]$value >= ends[[1]]$value))
    return(paste0(symbol, " = ", paste(seq(ends[[1]]$value, ends[[2]]$value), collapse = ", ")))
  paste0(symbol, " = ", tex(ends[[1]], w), ", \\ldots, ", tex(ends[[2]], w))
}

# (under: the whole range below the sign, as for a maximum)
sum_sign <- function(index, range, w, under = FALSE)
{
  ends = range_ends(range)
  if (under || is.null(ends))
    return(paste0("\\sum_{", range_tex(index, range, w), "}"))
  paste0("\\sum_{", w$symbols[[index]], " = ", tex(ends[[1]], w), "}^{", tex(ends[[2]], w), "}")
}

loops_tex <- function(loops, w)
  paste(vapply(loops, function(l) range_tex(l$index, l$range, w), character(1)), collapse = ", \\; ")

# --- distributions ----------------------------------------------------------------

# Each distribution of the model statements: its arguments' names, how it is
# written from them (a: their LaTeX; e: their expressions), and what the notation
# means. The meanings follow the densities ilike evaluates.
square_tex <- function(e, w)
{
  if (is_number(e, 0) || is_number(e, 1))
    return(tex(e, w))
  # (the square of a square root is what is under it)
  if (identical(e$expression, "call") && identical(e[["function"]], "sqrt") && identical(e$namespace, "") && (length(e$arguments) == 1))
    return(tex(e$arguments[[1]], w))
  tex(list(expression = "binary", operator = "^", left = e, right = list(expression = "number", value = 2)), w)
}

named_family <- function(name) function(a, e, w) paste0("\\mathrm{", name, "}", bracketed(paste(a, collapse = ", ")))

normal_note = "$\\mathcal{N}(m, v)$ is the normal distribution with mean $m$ and variance $v$ (a covariance matrix for a vector)."

model_distributions = list(
  norm = list(c("mean", "sd"), function(a, e, w) paste0("\\mathcal{N}", bracketed(paste0(a[1], ", ", square_tex(e[[2]], w)))), normal_note),
  mvnorm = list(c("mean", "cov"), function(a, e, w) paste0("\\mathcal{N}", bracketed(paste(a, collapse = ", "))), normal_note),
  lnorm = list(c("meanlog", "sdlog"), function(a, e, w) paste0("\\mathrm{LogNormal}", bracketed(paste0(a[1], ", ", square_tex(e[[2]], w)))),
               "$\\mathrm{LogNormal}(m, v)$ is the distribution of $x$ when $\\log x$ is normal with mean $m$ and variance $v$ (a covariance matrix for a vector)."),
  mvlnorm = list(c("meanlog", "covlog"), named_family("LogNormal"),
                 "$\\mathrm{LogNormal}(m, v)$ is the distribution of $x$ when $\\log x$ is normal with mean $m$ and variance $v$ (a covariance matrix for a vector)."),
  gamma = list(c("shape", "rate"), named_family("Gamma"), "$\\mathrm{Gamma}(a, b)$ has shape $a$ and rate $b$ (mean $a / b$)."),
  invgamma = list(c("shape", "scale"), named_family("InvGamma"),
                  "$\\mathrm{InvGamma}(a, b)$ has density $b^{a} x^{-a - 1} e^{-b / x} / \\Gamma(a)$ on $x > 0$."),
  exp = list("rate", named_family("Exponential"), "$\\mathrm{Exponential}(r)$ has rate $r$ (mean $1 / r$)."),
  unif = list(c("lower", "upper"), named_family("Uniform"), "$\\mathrm{Uniform}(l, u)$ is uniform between $l$ and $u$."),
  tnorm = list(c("mean", "sd", "lower", "upper"),
               function(a, e, w) paste0("\\mathcal{N}_{\\left[", a[3], ", ", a[4], "\\right]}", bracketed(paste0(a[1], ", ", square_tex(e[[2]], w)))),
               "$\\mathcal{N}_{[l, u]}(m, v)$ is the normal distribution with mean $m$ and variance $v$, truncated to $[l, u]$."),
  beta = list(c("a", "b"), named_family("Beta"), "$\\mathrm{Beta}(a, b)$ has density proportional to $x^{a - 1} (1 - x)^{b - 1}$ on $(0, 1)$."),
  t = list(c("df", "location", "scale"), named_family("StudentT"),
           "$\\mathrm{StudentT}(\\nu, m, s)$ is the distribution of $m + s T$, with $T$ a standard $t$ variable with $\\nu$ degrees of freedom."),
  cauchy = list(c("location", "scale"), named_family("Cauchy"), "$\\mathrm{Cauchy}(m, s)$ has location $m$ and scale $s$."),
  halfnorm = list("scale", function(a, e, w) paste0("\\mathcal{N}^{+}", bracketed(paste0("0, ", square_tex(e[[1]], w)))),
                  "$\\mathcal{N}^{+}(0, v)$ is the distribution of $|x|$ for $x$ normal with mean 0 and variance $v$."),
  flat = list(c("lower", "upper"), function(a, e, w) if (length(a) == 0) "\\mathrm{Flat}" else paste0("\\mathrm{Flat}", bracketed(paste(a, collapse = ", "))),
              "$\\mathrm{Flat}$ is the improper prior with density proportional to 1, and $\\mathrm{Flat}(l, u)$ between the limits $l$ and $u$."),
  halfcauchy = list("scale", named_family("HalfCauchy"), "$\\mathrm{HalfCauchy}(s)$ is the distribution of $|x|$ for $x$ Cauchy with location 0 and scale $s$."),
  halft = list(c("df", "scale"), named_family("HalfT"),
               "$\\mathrm{HalfT}(\\nu, s)$ is the distribution of $s |T|$, with $T$ a standard $t$ variable with $\\nu$ degrees of freedom."),
  vonmises = list(c("mu", "kappa"), named_family("VonMises"),
                  "$\\mathrm{VonMises}(m, k)$ has density proportional to $\\exp(k \\cos(x - m))$ on the circle."),
  chisq = list("df", named_family("ChiSquared"), "$\\mathrm{ChiSquared}(k)$ has $k$ degrees of freedom."),
  weibull = list(c("shape", "scale"), named_family("Weibull"),
                 "$\\mathrm{Weibull}(k, l)$ has shape $k$ and scale $l$: $P(X > x) = \\exp(-(x / l)^{k})$."),
  laplace = list(c("location", "scale"), named_family("Laplace"), "$\\mathrm{Laplace}(m, b)$ has density $e^{-|x - m| / b} / (2b)$."),
  logis = list(c("location", "scale"), named_family("Logistic"),
               "$\\mathrm{Logistic}(m, s)$ has distribution function $1 / (1 + e^{-(x - m) / s})$."),
  mvt = list(c("df", "location", "scale"), named_family("MultivariateT"),
             "$\\mathrm{MultivariateT}(\\nu, m, S)$ has $\\nu$ degrees of freedom, location $m$ and scale matrix $S$ (not the covariance)."),
  dirichlet = list("alpha", named_family("Dirichlet"), "$\\mathrm{Dirichlet}(a)$ has the vector $a$ of concentrations."),
  wishart = list(c("df", "S"), named_family("Wishart"), "$\\mathrm{Wishart}(\\nu, S)$ has $\\nu$ degrees of freedom and scale matrix $S$ (mean $\\nu S$)."),
  matnorm = list(c("M", "U", "V", "v"), function(a, e, w) paste0("\\mathcal{MN}", bracketed(paste(a, collapse = ", "))),
                 "$\\mathcal{MN}(M, U, V)$ is the matrix normal distribution: a matrix $Y$ whose columns, one below the other, are normal with mean that of $M$ (each element, if it is one number) and covariance $V \\otimes U$, so that $U$ is the covariance of the rows and $V$ of the columns. $\\mathcal{MN}(M, U, V, v)$ has independent noise of variance $v$ added to each element: covariance $V \\otimes U + v \\mathbf{I}$."),
  invwishart = list(c("df", "S"), named_family("InvWishart"),
                    "$\\mathrm{InvWishart}(\\nu, S)$ has $\\nu$ degrees of freedom and scale matrix $S$ (mean $S / (\\nu - p - 1)$ for a $p \\times p$ matrix)."),
  lkj = list(c("eta", "d"), function(a, e, w) paste0("\\mathrm{LKJ}", bracketed(a[1])),
             "$\\mathrm{LKJ}(h)$ is the distribution of a correlation matrix $R$ with density proportional to $\\det(R)^{h - 1}$."),
  pois = list("lambda", named_family("Poisson"), "$\\mathrm{Poisson}(m)$ has mean $m$."),
  bern = list("p", named_family("Bernoulli"), "$\\mathrm{Bernoulli}(p)$ is 1 with probability $p$ and 0 otherwise."),
  binom = list(c("n", "p"), named_family("Binomial"), "$\\mathrm{Binomial}(n, p)$ has $n$ trials, each a success with probability $p$."),
  negbinom = list(c("size", "prob"), named_family("NegBinomial"),
                  "$\\mathrm{NegBinomial}(r, p)$ is the number of failures before $r$ successes, each trial a success with probability $p$."),
  geom = list("prob", named_family("Geometric"),
              "$\\mathrm{Geometric}(p)$ is the number of failures before the first success, each trial a success with probability $p$."),
  categorical = list("p", named_family("Categorical"), "$\\mathrm{Categorical}(p)$ is $k$ with probability $p_{k} / \\sum_{j} p_{j}$, $k = 1, 2, \\ldots$"),
  grid = list(c("values", "log_weights"), named_family("Grid"),
              "$\\mathrm{Grid}(v, w)$ is $v_{k}$ with probability $e^{w_{k}} / \\sum_{j} e^{w_{j}}$, for each value $v_{k}$ of the grid."),
  multinom = list(c("n", "p"), named_family("Multinomial"), "$\\mathrm{Multinomial}(n, p)$ has $n$ trials and the vector $p$ of probabilities, divided by their sum."),
  gmrf = list(c("Q", "s"), named_family("GMRF"),
              "$\\mathrm{GMRF}(Q, s)$ is the normal distribution with mean 0 and precision matrix $Q / s^{2}$; when $Q$ is singular, its rank and pseudo-determinant are used."),
  whittle = list(c("f", "w"), named_family("Whittle"),
                 "$S \\sim \\mathrm{Whittle}(f)$ means that the ordinates $S_{k}$ are independent and exponential with means $f_{k}$; $\\mathrm{Whittle}(f, w)$ multiplies the log-likelihood by $w$."))

# distributions of the language that are listed under "Not described" for now
model_distributions_not_described = "unnormalised"

# the arguments of a call in the order of the names in formal, as R matches them
matched_arguments <- function(call, formal, optional = character(0))
{
  given = call$arguments
  keys = names(given)
  if (is.null(keys))
    keys = rep("", length(given))
  out = list()
  for (k in which(keys != ""))
  {
    if (!(keys[k] %in% formal))
      not_described(paste0("it has the argument ", keys[k], " = ", source_text(given[[k]])))
    out[[keys[k]]] = given[[k]]
  }
  left = setdiff(formal, names(out))
  positional = which(keys == "")
  if (length(positional) > length(left))
    not_described(paste(call[["function"]], "has more arguments than expected"))
  for (k in seq_along(positional))
    out[[left[k]]] = given[[positional[k]]]
  missing = setdiff(formal, c(names(out), optional))
  if (length(missing) > 0)
    not_described(paste0(call[["function"]], " has no ", paste(missing, collapse = ", ")))
  out[intersect(formal, names(out))]
}

distribution_tex <- function(call, w)
{
  f = call[["function"]]
  if (!identical(call$expression, "call") || !(call$namespace %in% c("", "ilike")))
    not_described("its right-hand side is not a distribution of the language")
  if (f == "ordered") # (C2790) ordered(K), or ordered(D, K)
  {
    a = call$arguments
    if (!(length(a) %in% 1:2) || any(nzchar(names(a))))
      not_described("ordered takes a distribution and the number of elements, in order")
    size = tex(a[[length(a)]], w)
    w$notes = unique(c(w$notes, "$\\mathrm{Ordered}_{K}(D)$ is the distribution of $K$ independent draws from $D$ put in increasing order: on $x_{1} < \\cdots < x_{K}$ its density is $K! \\prod_{k} D(x_{k})$, or $\\prod_{k} D(x_{k})$ when $D$ is $\\mathrm{Flat}$."))
    inner = if (length(a) == 2) distribution_tex(a[[1]], w) else distribution_tex(list(expression = "call", "function" = "flat", namespace = "", arguments = list()), w)
    return(paste0("\\mathrm{Ordered}_{", size, "}", bracketed(inner)))
  }
  if ((f == "whittle") && (call_of(call$arguments[[1]], spectral_densities) || ("mean" %in% names(call$arguments))))
    return(whittle_series_tex(call, w))
  if (f %in% names(model_fields))
    return(model_fields[[f]](call, w))
  entry = model_distributions[[f]]
  if (is.null(entry))
    not_described(paste("the distribution", f, "is not written out yet"))
  e = matched_arguments(call, entry[[1]], optional = switch(f, tnorm = c("lower", "upper"), lkj = "d", matnorm = "v", whittle = "w", flat = c("lower", "upper"), character(0)))
  if (f == "tnorm")
  {
    infinite = function(v) list(expression = "number", value = v)
    if (is.null(e$lower)) e$lower = infinite(-Inf)
    if (is.null(e$upper)) e$upper = infinite(Inf)
    e = e[entry[[1]]]
  }
  text = entry[[2]](vapply(e, tex, character(1), w = w), e, w)
  w$notes = unique(c(w$notes, entry[[3]]))
  text
}

# --- structured priors, written as the statements they stand for ----------------------

structured_prior <- function(st, w)
{
  f = st$value[["function"]]
  x = st$target
  number = function(v) list(expression = "number", value = v)
  binary = function(op, a, b) list(expression = "binary", operator = op, left = a, right = b)
  call = function(f, ...) list(expression = "call", "function" = f, namespace = "", arguments = list(...))
  e = matched_arguments(st$value, c(if (f == "ar1") "rho", "s", "n", if (f %in% c("rw1", "rw2")) "constraint"), optional = "constraint")
  i = list(expression = "name", name = "i", namespace = "")
  # (an index name that the model does not use)
  i$name = setdiff(c("i", "j", "k", "l", "m", "h"), names(w$symbols))[1]
  if (is.na(i$name))
    not_described("no letter is free for its index")
  w$symbols[[i$name]] = i$name
  on.exit(w$symbols <- w$symbols[names(w$symbols) != i$name])
  at = function(index) list(expression = "index", target = x, indices = list(index))
  back = function(k) at(binary("-", i, number(k)))
  line = function(target, mean, sd, from = NULL)
  {
    statement = list(keyword = "", operator = "~", target = target, value = call("norm", mean, sd))
    tilde_line(statement, if (is.null(from)) list() else list(list(index = i$name, range = binary(":", number(from), e$n))), w)
  }
  lines = switch(f,
                 iid = line(at(i), number(0), e$s, 1),
                 rw1 = line(at(i), back(1), e$s, 2),
                 rw2 = line(at(i), binary("-", binary("*", number(2), back(1)), back(2)), e$s, 3),
                 ar1 = c(line(at(number(1)), number(0), binary("/", e$s, call("sqrt", binary("-", number(1), call("pow", e$rho, number(2)))))),
                         line(at(i), binary("*", e$rho, back(1)), e$s, 2)))
  if (f %in% c("rw1", "rw2"))
  {
    constraint = if (is.null(e$constraint)) "soft" else source_text(e$constraint)
    total = paste0(sum_sign(i$name, binary(":", number(1), e$n), w), " ", tex(at(i), w))
    name = w$symbols[[x$name]]
    if (constraint == "soft")
    {
      # (its normalising constant is left out, as in the factor ilike adds)
      f_name = factor_symbol(paste0(x$name, "_sum_to_zero"))
      lines = c(lines, paste0("\\log ", f_name, " &= -\\frac{1}{2} \\left(\\frac{", total, "}{0.001 \\, \\sqrt{", tex(e$n, w), "}}\\right)^{2}"))
      w$factors = c(w$factors, f_name)
    }
    else if (constraint == "exact")
    {
      w$exact_sums = TRUE
      lines = c(lines, paste0(total, " &= 0"))
    }
    else if (constraint != "none")
      not_described(paste("it has constraint =", constraint))
    w$notes = unique(c(w$notes, paste0("$", name, "$ is a random walk whose first ", if (f == "rw1") "element has" else "two elements have",
                                       " no distribution of ", if (f == "rw1") "its" else "their", " own (flat).")))
  }
  lines
}

# --- statements ------------------------------------------------------------------

factor_symbol <- function(name) paste0("f_{", upright(name), "}")

# (w$range: the times at which a statement of a state-space model holds)
with_loops <- function(text, loops, w)
{
  over = c(w$range, if (length(loops) > 0) loops_tex(loops, w))
  if (length(over) == 0) text else paste0(text, ", && ", paste(over, collapse = ", \\; "))
}

tilde_line <- function(st, loops, w)
  with_loops(paste0(tex(st$target, w), " &\\sim ", distribution_tex(st$value, w)), loops, w)

# one term of factor name += ...: its LaTeX (summed over the loops), whether it is a loss
term_of_factor <- function(st, loops, w)
{
  value = st$value
  loss = identical(value$expression, "call") && identical(value[["function"]], "loss") && identical(value$namespace, "")
  if (loss)
  {
    if (length(value$arguments) != 1)
      not_described("loss(...) has more than one argument")
    value = value$arguments[[1]]
  }
  part = tex_part(value, w)
  signs = vapply(loops, function(l) sum_sign(l$index, l$range, w), character(1))
  # (a sum sign takes in one product: a sum, or a leading minus, needs brackets)
  text = if (length(signs) == 0) part$tex else paste(c(signs, at_level(part, 2)), collapse = " ")
  list(name = st$target$name, tex = text, loss = loss)
}

is_sde_call <- function(e) identical(e$expression, "call") && identical(e[["function"]], "sde") && identical(e$namespace, "")

# x ~ sde(...): dx = (...) dt + Sigma dW, each part as it is written
sde_statement <- function(st, loops, w)
{
  a = st$value$arguments
  keys = names(a)
  if (length(loops) > 0 || is.null(keys) || !all(keys %in% c("drift", "linear", "nonlinear", "diffusion", "flow", "inverse_flow", "log_jacobian")) || is.null(a[["diffusion"]]))
    not_described("this form of sde(...) is not written out")
  listed = identical(st$target$expression, "vector")
  names_of_state = if (listed) vapply(st$target$elements, function(e) e$name, character(1)) else st$target$name
  column = function(x) if (length(x) == 1) x else paste0("\\begin{pmatrix} ", paste(x, collapse = " \\\\ "), " \\end{pmatrix}")
  used = unname(w$symbols)
  unused = function(candidates) c(setdiff(candidates, used), candidates[length(candidates)])[1]
  time = "t" # (in a state-space model a t of the file is the time too)
  brownian = unused(c("W", "B", "\\mathrm{W}"))
  state = column(vapply(names_of_state, function(n) w$symbols[[n]], character(1)))
  # (each explained in the notation)
  function_of = function(e, arguments)
    if ((e$expression == "name") && nzchar(e$namespace)) value_part(e, w, "f", of = if (nzchar(arguments)) sub("^\\\\left\\((.*)\\\\right\\)$", "\\1", arguments) else NULL)$tex else NULL
  # a matrix: a number, a name, an expression, or a function of the file (of the parameters)
  factor = function(e, first = FALSE)
  {
    f = function_of(e, "")
    if (!is.null(f)) return(f)
    part = tex_part(e, w)
    if (first && isTRUE(part$minus)) part$tex else at_level(part, 2)
  }
  expressions = function(e)
  {
    elements = e$elements
    if (length(elements) == 1 && !listed)
      elements = lapply(elements, function(x) whole_state_name(x, names_of_state))
    if (length(elements) == 1) tex_part(elements[[1]], w) else list(tex = column(vapply(elements, tex, character(1), w = w)), level = 5)
  }
  parts = list()
  if (!is.null(a[["drift"]]))
    parts = list(if (identical(a[["drift"]]$expression, "vector")) expressions(a[["drift"]]) else not_described("its drift is not a list of expressions"))
  else
  {
    if (!is.null(a[["linear"]]))
      parts = c(parts, list(list(tex = paste(factor(a[["linear"]], TRUE), "\\,", state), level = 2)))
    given = if (is.null(a[["nonlinear"]])) NULL else if (identical(a[["nonlinear"]]$expression, "vector")) expressions(a[["nonlinear"]]) else
      list(tex = function_of(a[["nonlinear"]], bracketed(state)), level = 5)
    if (is.null(given) && !is.null(a[["flow"]]))
      not_described("its nonlinear part is given only by its flow")
    if (!is.null(given)) parts = c(parts, list(given))
  }
  if (length(parts) == 0 || is.null(parts[[length(parts)]]$tex))
    not_described("this form of sde(...) is not written out")
  drift = if (length(parts) == 1) at_level(parts[[1]], 2) else bracketed(paste0(parts[[1]]$tex, if (startsWith(parts[[2]]$tex, "-")) " " else " + ", parts[[2]]$tex))
  w$lines = c(w$lines, paste0("\\mathrm{d} ", state, " &= ", drift, " \\, \\mathrm{d} ", time, " + ", factor(a[["diffusion"]]), " \\, \\mathrm{d} ", brownian))
  w$notes = unique(c(w$notes, paste0("$", brownian, "$ is a Brownian motion", if (length(names_of_state) > 1) " (a vector of independent ones)" else "", ".")))
  w$random = unique(c(w$random, names_of_state))
  w$sde_state = c(w$sde_state, names_of_state)
}
# x[1] of a state of one element, in its drift, as x
whole_state_name <- function(e, name)
{
  if (!is.list(e))
    return(e)
  if (identical(e$expression, "index") && identical(e$target$name, name) && length(e$indices) == 1 && is_number(e$indices[[1]], 1))
    return(e$target)
  lapply(e, whole_state_name, name = name)
}

is_ode_call <- function(e) identical(e$expression, "call") && identical(e[["function"]], "ode") && identical(e$namespace, "")

# z <- ode(...): the equation of each element of the state with its initial
# value, then the node as the solution at the times. A state named as a whole
# has the elements z_k; one given by names, [u, v], has its own symbols
ode_statement <- function(st, loops, w)
{
  a = st$value$arguments
  unknown = setdiff(names(a), c("drift", "initial", "initial_time", "times", "time"))
  if (length(loops) > 1 || length(unknown) > 0 || is.null(a$drift$elements) || is.null(a$initial$elements) || is.null(a$times))
    not_described("this form of ode(...) is not written out")
  # (in a loop over j, the elements u[j], v[j] of an equation for each j)
  each = length(loops) == 1
  listed = identical(st$target$expression, "vector") || each
  targets = if (identical(st$target$expression, "vector")) st$target$elements else list(st$target)
  names_of_state = vapply(targets, function(e) if (each) e$target$name else e$name, character(1))
  subject = if (each) w$symbols[[loops[[1]]$index]] else NULL
  d = length(a$drift$elements)
  if (length(a$initial$elements) != d || (listed && length(names_of_state) != d))
    not_described("its drift and initial state have different sizes")
  used = unname(w$symbols)
  unused = function(candidates) c(setdiff(candidates, used), candidates[length(candidates)])[1]
  time = if (is.null(a[["time"]])) unused(c("t", "\\tau", "\\mathrm{time}")) else tex(a[["time"]], w)
  index = unused(c("n", "m", "i", "\\ell", "n'"))
  element = function(k) if (each) paste0(w$symbols[[names_of_state[k]]], "_{", subject, "}") else if (listed) w$symbols[[names_of_state[k]]] else paste0(w$symbols[[names_of_state]], "_{", k, "}")
  start = if (is.null(a$initial_time)) "0" else tex(a$initial_time, w)
  row = identical(a$times$expression, "index") # (ts[j, ]: row j of the data)
  at = if (row) paste0(tex(a$times$target, w), "_{", subject, ", ", index, "}") else paste0(tex(a$times, w), "_{", index, "}")
  over = if (each) paste0(", && ", loops_tex(loops, w)) else ""
  range = if (identical(a$times$expression, "vector") && length(a$times$elements) > 0) paste0(index, " = 1, \\ldots, ", length(a$times$elements)) else
    paste0(index, " = 1, 2, \\ldots")
  drift = a$drift$elements
  if (!listed && d == 1) # (z alone is its only element)
    drift = lapply(drift, function(e) whole_state_element(e, names_of_state))
  # (inside the equation of subject j, u is u_j)
  equation = function(k)
  {
    if (each)
    {
      symbols = w$symbols
      on.exit(w$symbols <- symbols)
      for (i in seq_len(d)) w$symbols[[names_of_state[i]]] = paste0(symbols[[names_of_state[i]]], "_{", subject, "}")
    }
    tex(drift[[k]], w)
  }
  for (k in seq_len(d))
    w$lines = c(w$lines, paste0("\\frac{\\mathrm{d} ", element(k), "}{\\mathrm{d} ", time, "} &= ", equation(k), ", && ",
                                element(k), "\\left(", start, "\\right) = ", tex(a$initial$elements[[k]], w), over))
  for (k in seq_len(d))
    w$lines = c(w$lines, paste0(if (each) paste0(w$symbols[[names_of_state[k]]], "_{", subject, ", ", index, "}") else if (listed) paste0(element(k), "_{", index, "}") else paste0(w$symbols[[names_of_state]], "_{", index, ", ", k, "}"),
                                " &= ", element(k), "\\left(", at, "\\right), && ", range, sub(", &&", ", \\;", over, fixed = TRUE)))
  w$defined = c(w$defined, names_of_state)
  w$read = setdiff(w$read, c(a[["time"]]$name, names_of_state))
}
whole_state_element <- function(e, name)
{
  if (!is.list(e) || identical(e$expression, "index") && identical(e$target$name, name))
    return(e)
  if (identical(e$expression, "name") && identical(e$name, name) && identical(e$namespace, ""))
    return(list(expression = "index", target = e, indices = list(list(expression = "number", value = 1))))
  lapply(e, whole_state_element, name = name)
}

# one statement: those of a state-space model at the times at which they hold
model_statement <- function(st, loops, w)
{
  if (is_time_statement(st))
    return(invisible(NULL))
  own = switch(st$keyword, transition = transition_statement, integrate = integrate_statement, reparameterise = reparameterise_statement, NULL)
  if (!is.null(own))
  {
    if (length(loops) > 0)
      not_described("it is in a loop")
    return(own(st, w))
  }
  if (is.null(w$time) || (st$operator == "="))
    return(plain_statement(st, loops, w))
  target = if (identical(st$operator, "~") && is_sde_call(st$value)) NULL else listed_names(st$target)
  if ((st$operator == "~") && !is.null(target) && all(target %in% w$time$states))
    at_time(w, number_tex(w$time$first), plain_statement(st, loops, w))
  else if ((st$operator == "+=") || (!is.null(target) && any(target %in% w$time$timed)) || ((st$operator == "~") && !is.null(target)))
    at_time(w, w$time$i, plain_statement(st, loops, w), range = time_range(w))
  else
    plain_statement(st, loops, w)
}

plain_statement <- function(st, loops, w)
{
  keyword = st$keyword
  op = st$operator
  if (op %in% c("~", "<-", "+="))
    w$read = unique(c(w$read, variables_read(st$value), variables_read(st$target$indices), variables_read(lapply(loops, function(l) l$range))))
  w$read = setdiff(w$read, vapply(loops, function(l) l$index, character(1)))
  if ((keyword == "") && (op == "~") && is_sde_call(st$value))
    sde_statement(st, loops, w)
  else if ((keyword == "") && (op == "~"))
  {
    if (call_of(st$value, "unnormalised"))
      return(unnormalised_statement(st, loops, w))
    if (length(st$body) > 0)
      not_described("a distribution written as a block is not written out yet")
    structured = identical(st$value$expression, "call") && (st$value[["function"]] %in% c("iid", "rw1", "rw2", "ar1"))
    lines = if (structured && (length(loops) == 0)) structured_prior(st, w) else tilde_line(st, loops, w)
    w$lines = c(w$lines, lines)
    w$random = unique(c(w$random, if (identical(st$target$expression, "index")) st$target$target$name else st$target$name))
  }
  else if ((keyword == "") && (op == "<-") && is_ode_call(st$value))
    ode_statement(st, loops, w)
  else if ((keyword == "") && (op == "<-"))
  {
    w$defined = c(w$defined, if (identical(st$target$expression, "index")) st$target$target$name else st$target$name)
    w$lines = c(w$lines, with_loops(paste0(tex(st$target, w), " &= ", tex(st$value, w)), loops, w))
  }
  else if ((keyword == "factor") && (op == "+="))
  {
    # (all the terms of one factor make one line, put where the first is)
    term = term_of_factor(st, loops, w)
    if (is.null(w$terms[[term$name]]))
      w$lines = c(w$lines, paste0("@", term$name))
    w$terms[[term$name]] = c(w$terms[[term$name]], list(term))
  }
  else if ((keyword == "factor") && (op == "=") && (length(loops) == 0) && call_of(st$value, c("linear_gaussian", "nonlinear_gaussian")))
    gaussian_data_statement(st, w)
  else if ((keyword %in% c("factor", "surrogate")) && (op == "=") && (length(loops) == 0) && call_of(st$value, model_likelihoods))
    likelihood_statement(st, w)
  else if ((keyword %in% c("prior", "factor", "surrogate")) && (op == "=") && (length(loops) == 0))
    w$functions = c(w$functions, list(function_factor(st, w)))
  else if ((keyword == "rate") && (op == "="))
    w$rates[[st$target$name]] = st$value
  else
    not_described(if (keyword == "") "this kind of statement is not written out yet"
                  else paste("statements with", keyword, "are not written out yet"))
}

# prior p = ..., factor f = ...: a log density given by a function
function_factor <- function(st, w)
{
  value = st$value
  foreign = function(e) (e$expression %in% c("name", "call")) && !(e$namespace %in% c("", "ilike"))
  out = list(kind = st$keyword, name = st$target$name, also = character(0), loss = FALSE, rate = NULL)
  if (foreign(value))
    out$log = source_text(value)
  else if (identical(value$expression, "call") && (value[["function"]] %in% c("density", "loss")))
  {
    out$loss = value[["function"]] == "loss"
    first = if (out$loss) "loss" else "log"
    arguments = value$arguments
    keys = names(arguments)
    if (is.null(keys))
      keys = rep("", length(arguments))
    keys[(keys == "") & (seq_along(keys) == 1)] = first
    # (the ones that give derivatives or draws do not change the density)
    aside = c("simulate", "gradient", "second_gradient", "hessian", "maximum", "reads")
    for (k in seq_along(keys))
    {
      if ((keys[k] == first) && foreign(arguments[[k]]))
        out$log = source_text(arguments[[k]])
      else if ((keys[k] == "previous") && !is.null(w$time))
        out$previous = listed_names(arguments[[k]])
      else if (keys[k] == "rate")
        out$rate = at_level(tex_part(arguments[[k]], w), 2)
      else if (keys[k] %in% aside)
        out$also = c(out$also, paste(keys[k], "=", source_text(arguments[[k]])))
      else
        not_described(paste0("it has the argument ", if (keys[k] == "") "" else paste(keys[k], "= "), source_text(arguments[[k]])))
    }
  }
  if (is.null(out$log))
    not_described(paste0("its right-hand side is ", if (identical(value$expression, "call")) paste0(value[["function"]], "(...), which is not written out yet")
                                                    else "not a function"))
  out
}

# the variables an expression reads (not its sums' indices; loops' indices are
# taken off by the caller's walk, which knows them)
variables_read <- function(e)
{
  if (!is.list(e))
    return(character(0))
  if (identical(e$expression, "name"))
    return(if (identical(e$namespace, "")) e$name else character(0))
  # (settings such as constraint = exact name no variable)
  if (identical(e$expression, "call") && !is.null(names(e$arguments)))
    e$arguments = e$arguments[!(names(e$arguments) %in% c("constraint", "scaled", "normaliser", "simulate", "gradient", "likelihood", "statistic"))]
  found = unique(unlist(lapply(e, variables_read)))
  if (identical(e$expression, "sum")) setdiff(found, e$index) else found
}

# visit the statements, giving up on those that cannot be written exactly
walk_statements <- function(statements, loops, w)
{
  for (st in statements)
  {
    if (identical(st$keyword, "for"))
    {
      walk_statements(st$body, c(loops, list(list(index = st$index, range = st$range))), w)
      next
    }
    before = mget(c("lines", "random", "read", "defined", "terms", "functions", "rates", "notes", "factors", "matrix_product"), envir = w)
    tryCatch(model_statement(st, loops, w),
             ilike_not_described = function(e)
             {
               for (name in names(before))
                 assign(name, before[[name]], envir = w)
               text = statement_source(st)
               for (l in rev(loops))
                 text = paste0("for (", l$index, " in ", source_text(l$range), ") ", text)
               w$missing = c(w$missing, list(list(source = text, reason = conditionMessage(e))))
             })
  }
}

# --- data, constants, parameters -----------------------------------------------------

value_or_size <- function(value, max_values)
{
  size = length(value)
  if (is.matrix(value))
  {
    if (size > max_values)
      return(paste0("a $", nrow(value), " \\times ", ncol(value), "$ matrix"))
    rows = apply(value, 1, function(r) paste(vapply(r, number_tex, character(1)), collapse = " & "))
    return(paste0("$\\begin{pmatrix} ", paste(rows, collapse = " \\\\ "), " \\end{pmatrix}$"))
  }
  if (size > max_values)
    return(paste("a vector of", size, "values"))
  text = paste(vapply(value, number_tex, character(1)), collapse = ", ")
  paste0("$", if (size == 1) text else bracketed(text), "$")
}

# "$tau$ = 5 (tau)": the symbol, the value (or its size), the name in the file
declared_items <- function(statements, w, max_values, none)
  vapply(statements, function(st)
  {
    name = st$target$name
    if (is.null(name) || identical(st$keyword, "for"))
      return(paste0(w$code(statement_source(st))))
    value = if (is.null(st$value)) none
            else if (!is.null(literal_value(st$value))) value_or_size(literal_value(st$value), max_values)
            else w$code(source_text(st$value))
    paste0("$", w$symbols[[name]], "$ (", w$code(name), "): ", value)
  }, character(1))

parameter_items <- function(statements, w)
  vapply(statements, function(st)
  {
    bound = function(key, otherwise) if (is.null(st$constraints[[key]])) otherwise else tex(st$constraints[[key]], w)
    lower = bound("lower", "-\\infty")
    upper = bound("upper", "\\infty")
    integer = st$keyword %in% c("int", "integer")
    bounded = length(st$constraints) > 0
    set = if (!bounded) (if (integer) "\\mathbb{Z}" else "\\mathbb{R}")
          else paste0(if (is.null(st$constraints$lower)) "\\left(" else "\\left[", lower, ", ", upper,
                      if (is.null(st$constraints$upper)) "\\right)" else "\\right]")
    size = if (length(st$type_arguments) == 0) ""
           else paste0("^{", paste(vapply(st$type_arguments, tex, character(1), w = w), collapse = " \\times "), "}")
    if (st$keyword == "any")
      return(paste0("$", w$symbols[[st$target$name]], "$ (", w$code(st$target$name), "): of any type"))
    paste0("$", w$symbols[[st$target$name]], " \\in ", set, size, "$ (", w$code(st$target$name), ")",
           if (integer && bounded) ", a whole number" else "",
           if ((st$keyword %in% c("vector", "matrix")) && (size == "")) paste0(", for each element of a ", st$keyword) else "")
  }, character(1))

# --- the document -----------------------------------------------------------------

escape_latex <- function(text)
{
  text = gsub("\\", "\001", text, fixed = TRUE)
  text = gsub("([{}_%&#$])", "\\\\\\1", text)
  text = gsub("^", "\\textasciicircum{}", text, fixed = TRUE)
  text = gsub("~", "\\textasciitilde{}", text, fixed = TRUE)
  text = gsub("\"", "\\textquotedbl{}", text, fixed = TRUE)
  gsub("\001", "\\textbackslash{}", text, fixed = TRUE)
}

document_writer <- function(format)
{
  latex = format == "latex"
  list(code = function(text) if (latex) paste0("\\texttt{", escape_latex(text), "}") else paste0("`", text, "`"),
       heading = function(text) if (latex) c(paste0("\\subsection*{", text, "}"), "") else c(paste("##", text), ""),
       paragraph = function(text) c(text, ""),
       items = function(text) if (latex) c("\\begin{itemize}", paste("  \\item", text), "\\end{itemize}", "") else c(paste("-", text), ""),
       # a numbered list; an item that is a list is its text, then the steps inside it
       steps = function(steps)
       {
         numbered = function(steps, indent)
         {
           pad = strrep(" ", indent)
           lines = character(0)
           for (k in seq_along(steps))
           {
             step = steps[[k]]
             lines = c(lines, if (latex) paste0(pad, "  \\item ", step[[1]]) else paste0(pad, k, ". ", step[[1]]))
             if (length(step) > 1)
               lines = c(lines, numbered(step[-1], indent + if (latex) 2 else 3))
           }
           if (latex) c(paste0(pad, "\\begin{enumerate}"), lines, paste0(pad, "\\end{enumerate}")) else lines
         }
         c(numbered(steps, 0), "")
       },
       display = function(lines)
       {
         lines = paste0("  ", lines, c(rep(" \\\\", length(lines) - 1), ""))
         if (latex) c("\\begin{align*}", lines, "\\end{align*}", "") else c("$$", "\\begin{aligned}", lines, "\\end{aligned}", "$$", "")
       },
       verbatim = function(text, language)
         if (latex) c("\\begin{verbatim}", text, "\\end{verbatim}", "") else c(paste0("```", language), text, "```", ""))
}

#' Write a model as mathematics
#'
#' Writes the model of an ilike file in LaTeX or markdown: its data, constants and parameters, its statements as equations, and the functions it uses. The model is read, not compiled or run, and it is written as in the file (constants keep their names).
#'
#' Every statement is either written exactly or listed, with its source, in a section "Not described", so that nothing is left out without saying so. Written out now are the distributions of model statements (section "Model statements" of the book), loops, deterministic nodes, differential equations (\code{ode}, and \code{sde} for a state), terms \code{factor name += ...} and losses, learning rates, the priors \code{iid}, \code{rw1}, \code{rw2} and \code{ar1}, and priors and likelihoods given by functions, which are named with their source in the file. State-space models are written with their times (\code{time = ssm(...)}), transitions and measurements, and so are the Gaussian data models. For a likelihood made by simulation (\code{sbi}) the text says what it is an expectation or a density of, and for one computed by a filter (\code{pf(inner)}, ...) the imported model is written too. Variables that are integrated out (\code{integrate}), \code{reparameterise}, surrogates, \code{pro}, spectral likelihoods, the priors \code{besag} and \code{bym2}, partitions, and Ising and Potts fields are written as well, and so are distributions known up to a constant (\code{unnormalised(...)}, by a function or by a block of statements), \code{multifidelity}, and the points of an integral that are kept as a variable (\code{as = T}). How an estimate is computed is for \code{\link{write_algorithm}}. The algorithm sections are not part of the model.
#'
#' Normal distributions are written with their variance, although \code{norm} takes a standard deviation in the file; the notation of each distribution used is explained in the output.
#'
#' @param filenames An ilike file, or a vector of ilike files that make one model.
#' @param format (optional) "latex" (default) or "markdown" (with the mathematics between dollar signs).
#' @param file (optional) A file to write the text to.
#' @param overwrite (optional) If TRUE, replace \code{file} if it exists. Default FALSE.
#' @param symbols (optional) A named list or vector giving the LaTeX symbols of some of the names in the file, e.g. \code{list(prior_sd = "\\\\sigma_0")}. By default the names of Greek letters become those letters, a number or a word after an underscore becomes a subscript (\code{tau0}, \code{sigma_obs}), or a superscript in brackets when the variable is indexed, and other names are written upright.
#' @param code (optional) If TRUE (default), include the source of the file's code sections when a function in them is used by the model.
#' @param max_values (optional) Data and constants with more values than this are described by their size only (default 12).
#' @param standalone (optional) If TRUE, a LaTeX document that can be compiled on its own (with the amsmath, amssymb and textcomp packages); by default, text to include in a document. No effect for markdown.
#' @param strict (optional) If TRUE, stop if any statement cannot be written exactly, instead of listing it. Default FALSE.
#' @return The text (a character string, which prints as it is), invisibly if it is written to a file. Its attribute "not_described" holds the statements not written out.
#' @examples
#' write_model(system.file("extdata", "lang_model_schools.ilike", package = "ilike"), format = "markdown")
#' @export
write_model <- function(filenames, format = c("latex", "markdown"), file = NULL, overwrite = FALSE, symbols = list(), code = TRUE,
                        max_values = 12, standalone = FALSE, strict = FALSE)
{
  format = match.arg(format)
  text = model_text(filenames, format, symbols, code, max_values, strict, file, overwrite)
  finish_document(text$lines, format, standalone, file, text$missing)
}

# The lines of the text for the files of one model, and what is not described in them. alias: the name under which
# another model imports it (its headings then have the name); importing: the files of the models around it
model_text <- function(filenames, format, symbols, code, max_values, strict, file = NULL, overwrite = FALSE, alias = NULL, importing = character(0))
{
  if (!is.character(filenames) || (length(filenames) == 0))
    stop("write_model: give the name of an ilike file (or several); a compiled recipe no longer has the model's statements.", call. = FALSE)
  for (f in filenames)
    if (!file.exists(f))
      stop("write_model: the file ", f, " does not exist.", call. = FALSE)
  check_writer_arguments("write_model", file, overwrite, symbols)

  # the files, converted to this version's language as compile() does
  prepared = prepare_ilike_versions(filenames)
  on.exit(unlink(prepared$temporary), add = TRUE)
  texts = vapply(prepared$files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
  old = !vapply(texts, is_ilike_language_text, logical(1))
  if (any(old))
    stop("write_model: ", paste(filenames[old], collapse = ", "), " is in the old .ilike format: convert it with convert_ilike_file().", call. = FALSE)
  trees = lapply(seq_along(texts), function(i) ilike_language_syntax_tree(texts[[i]], filenames[i], FALSE))
  sections = do.call(c, lapply(trees, function(t) t$sections))
  of_kind = function(kind) Filter(function(s) s$section == kind, sections)
  statements = function(kind) do.call(c, lapply(of_kind(kind), function(s) s$statements))
  model = statements("model")
  if (length(model) == 0)
    stop(structure(class = c("ilike_no_model", "error", "condition"), list(message = paste0("write_model: ", paste(filenames, collapse = ", "), " has no model statements."), call = NULL)))

  data = statements("data")
  constants = statements("constants")
  parameters = statements("parameters")
  target_names = function(x) unlist(lapply(x, function(st) st$target$name))
  document = document_writer(format)
  if (!is.null(alias))
  {
    plain_heading = document$heading
    document$heading = function(text) plain_heading(paste0("Model ", document$code(alias), ": ", tolower(substr(text, 1, 1)), substr(text, 2, nchar(text))))
  }

  # what the statements' visit collects
  w = new.env()
  w$code = document$code
  w$symbols = model_symbols(list(model, data, constants, parameters), symbols)
  w$notes = character(0)
  w$time = find_time(model, data, w)
  if (!is.null(w$time))
  {
    w$symbols = model_symbols(list(model, data, constants, parameters), symbols, w$time$timed)
    w$time = find_time(model, data, w)
  }
  w$constant_types = list()
  for (st in constants)
    w$constant_types[[st$target$name]] = if (st$keyword == "integer") "int" else st$keyword
  w$lines = w$random = w$read = w$defined = w$notes = w$factors = character(0)
  w$terms = w$functions = w$rates = w$missing = list()
  w$matrix_product = FALSE
  w$timed = NULL
  w$integrated = list()
  w$given_functions = list()
  w$exact_sums = FALSE
  w$letters = w$sde_state = w$observed_by_factors = w$factor_variables = character(0)
  walk_statements(model, list(), w)

  if (!is.null(w$time))
    w$random = unique(c(w$random, w$time$states))

  # the factors made of terms, each on the line of its first term
  for (name in names(w$terms))
  {
    terms = w$terms[[name]]
    losses = vapply(terms, function(t) t$loss, logical(1))
    text = vapply(terms, function(t) t$tex, character(1))
    total = text[1]
    for (t in text[-1])
      total = paste(if (grepl("\\sum", total, fixed = TRUE)) bracketed(total) else total, "+", if (startsWith(t, "-")) bracketed(t) else t)
    rate = w$rates[[name]]
    w$rates[[name]] = NULL
    scaled = !is.null(rate) || any(losses)
    if (scaled)
    {
      single = (length(text) == 1) && !startsWith(total, "-") && grepl("^\\\\sum", total)
      # (one summed term, or brackets)
      total = paste0(if (any(losses)) "-" else "", if (is.null(rate)) "" else paste0(at_level(tex_part(rate, w), 2), " \\, "),
                     if (single) total else bracketed(total))
    }
    symbol = if (is.null(w$time)) factor_symbol(name) else with_subscript(factor_symbol(name), w$time$i)
    w$lines[w$lines == paste0("@", name)] = paste0("\\log ", symbol, " &= ", total, if (is.null(w$time)) "" else paste0(", && ", time_range(w)))
    w$factors = c(w$factors, symbol)
  }
  # (a rate for something that is not described cannot be explained)
  for (name in setdiff(names(w$rates), w$random))
  {
    w$missing = c(w$missing, list(list(source = paste("rate", name, "=", source_text(w$rates[[name]])),
                                       reason = paste("the factor", name, "is not written out"))))
    w$rates[[name]] = NULL
  }

  if (strict && (length(w$missing) > 0))
    stop("write_model: not written out: ",
         paste(vapply(w$missing, function(m) paste0(m$source, " (", m$reason, ")"), character(1)), collapse = "; "), ".", call. = FALSE)

  out = character(0)
  add = function(x) out <<- c(out, x)
  is_all_data = vapply(data, function(st) identical(st$target$name, "data"), logical(1))
  data_known = !any(is_all_data)
  data_names = setdiff(target_names(data), "data")
  if (length(data) > 0)
  {
    add(document$heading("Data"))
    items = declared_items(data[!is_all_data], w, max_values, "given when running")
    for (st in data[is_all_data])
      items = c(items, paste("all the data are given by", document$code(source_text(st$value))))
    add(document$items(items))
  }
  if (length(constants) > 0)
  {
    add(document$heading("Constants"))
    add(document$paragraph("The values are those in the file; a run may be given others."))
    add(document$items(declared_items(constants, w, max_values, "given when compiling or running")))
  }
  if (length(parameters) > 0)
  {
    add(document$heading("Parameters declared"))
    add(document$items(parameter_items(parameters, w)))
  }

  add(document$heading(if (is.null(alias)) "Model" else "Statements"))
  if (length(w$lines) > 0)
    add(document$display(w$lines))
  if (!is.null(w$time))
    add(time_text(w, document))
  if (length(w$functions) > 0)
  {
    add(document$paragraph(if (all(vapply(w$functions, function(f) is.null(f$text), logical(1)))) "Densities given by functions:" else "Densities given in other ways:"))
    add(document$items(vapply(w$functions, function(f)
    {
      timed = !is.null(w$time) && (f$kind != "prior")
      symbol = if (timed) with_subscript(factor_symbol(f$name), w$time$i) else factor_symbol(f$name)
      kind = switch(f$kind, prior = if (is.null(w$time)) "a prior density" else paste("the density of the state at index", number_tex(w$time$first)),
                    surrogate = "a surrogate (not part of the posterior density; moves may use it to screen their proposals)", if (isTRUE(f$loss)) "a loss" else "a likelihood factor")
      if (!is.null(f$text))
        return(paste0("$", symbol, "$, ", kind, ", ", document$code(f$source), if (startsWith(f$text, "which")) ", " else ": ", if (!is.null(w$copies) && (f$name == w$copies$name)) paste(f$text, w$copies$text(w$copies$inner %in% w$random)) else f$text))
      paste0("$", symbol, "$, ", kind,
             ", with $\\log ", symbol, "$ equal to ",
             if (is.null(f$rate)) (if (f$loss) "minus " else "") else paste0("$", if (f$loss) "-" else "", f$rate, "$ times "),
             "the value of ", document$code(f$log),
             if (timed) paste0(" at the state, the data and the time of index $", w$time$i, "$") else "",
             if (is.null(f$previous)) "" else paste0(", which also reads $", paste(vapply(f$previous, function(n) with_subscript(w$symbols[[n]], paste(w$time$i, "- 1")), character(1)), collapse = "$, $"), "$ (at the first index there is no such factor)"),
             if (length(f$also) == 0) "" else paste0(" (also given: ", paste(vapply(f$also, document$code, character(1)), collapse = ", "), ")"))
    }, character(1))))
    shown = Filter(function(f) f$kind != "surrogate", w$functions)
    w$factors = c(w$factors, vapply(shown, function(f) if (is.null(w$time) || (f$kind == "prior")) factor_symbol(f$name) else with_subscript(factor_symbol(f$name), w$time$i), character(1)))
  }

  symbols_of = function(x) paste0("$", paste(vapply(x, over_time, character(1), w = w), collapse = "$, $"), "$")
  integrated = unlist(lapply(w$integrated, function(x) x$names))
  sentences = character(0)
  if (data_known)
  {
    # (a file that another imports may leave its data to that one)
    if (!is.null(alias))
      data_names = unique(c(data_names, w$observed_by_factors))
    observed = intersect(unique(c(w$random, w$observed_by_factors)), data_names)
    unknown = setdiff(w$random, c(data_names, integrated, w$reparameterised$variable))
    unknown = c(unknown, setdiff(w$reparameterised$new, integrated))
    if (length(observed) > 0)
      sentences = c(sentences, paste0("Observed: ", symbols_of(observed), "."))
    if (length(unknown) > 0)
      sentences = c(sentences, paste0("Unknown: ", symbols_of(unknown), "."))
    if (length(integrated) > 0)
      sentences = c(sentences, paste0("Integrated out: ", symbols_of(integrated), "."))
    # (names whose prior is a function's, or in another file)
    read = setdiff(w$read, c(w$random, w$defined, data_names, target_names(constants), w$time$index, w$time$time, w$time$difference))
    if ((length(read) > 0) && !is.null(alias))
      sentences = c(sentences, paste0("Given by the model that imports this one: ", symbols_of(read), "."))
    else if (length(read) > 0)
      sentences = c(sentences, paste0("Also unknown, with no distribution in the equations: ", symbols_of(read), "."))
  }
  else if (length(w$random) > 0)
    sentences = c(sentences, "The variables with distributions that are among the data are observed; the others are unknown.")
  with_density = setdiff(w$random, w$factor_variables)
  parts = c(if (length(with_density) > 0) paste0("the densities of the variables with distributions", if (is.null(w$time)) "" else if (length(w$factors) > 0) ", at every index," else ", at every index"),
            if (length(w$factors) > 0) paste0("$", paste(w$factors, collapse = "$, $"), "$", if (is.null(w$time) || !any(grepl(with_subscript("", w$time$i), w$factors, fixed = TRUE) | grepl(paste0(", ", w$time$i, "}"), w$factors, fixed = TRUE))) "" else paste0(" for every $", w$time$i, "$")))
  if (!is.null(w$copies))
  {
    # (pro: the priors of the copies, and the score of their mixture)
    parts = c("the prior densities of all the copies", paste0("$", paste(setdiff(w$factors, factor_symbol(w$copies$inner)), collapse = "$, $"), "$"))
  }
  if (length(parts) > 0)
    sentences = c(sentences, paste0("The ", if (is.null(alias)) "posterior density of the unknowns" else "density of the unknowns and the data", " is ", if (is.null(alias)) "proportional to " else "", "the product of ", paste(parts, collapse = " and "),
                                    if (length(integrated) > 0) paste0(", integrated over ", symbols_of(integrated)) else "", ".",
                                    if (length(w$missing) > 0) " This leaves out what is listed under \"Not described\"." else ""))
  for (name in names(w$rates))
    sentences = c(sentences, paste0("In that product the density of $", w$symbols[[name]], "$ is raised to the power $", tex(w$rates[[name]], w), "$."))
  if (!is.null(w$reparameterised))
    sentences = c(sentences, w$reparameterised$text)
  sentences = c(sentences, vapply(w$integrated, integral_text, character(1), w = w))
  # (ilike cannot tell what a function reads: it takes it in when it can only read what is integrated)
  given = vapply(Filter(function(f) is.null(f$text) && (f$kind == "factor"), w$functions), function(f) factor_symbol(f$name), character(1))
  if ((length(integrated) > 0) && (length(given) > 0) && is.null(w$reparameterised) && (length(setdiff(unknown_names(w, data_names), integrated)) > 0))
    sentences = c(sentences, paste0("$", paste(given, collapse = "$, $"), "$, given by a function, is taken not to depend on ", symbols_of(integrated), "."))
  add(document$paragraph(paste(sentences, collapse = " ")))

  if (w$matrix_product)
    w$notes = c(w$notes, "Products of matrices and vectors are matrix products, a vector being taken as a row or a column as the sizes need; that of two vectors of the same length is their inner product.")
  w$notes = c(w$notes, function_notes(w))
  if (length(w$notes) > 0)
  {
    add(document$heading("Notation"))
    add(document$items(w$notes))
  }

  if (length(w$missing) > 0)
  {
    add(document$heading("Not described"))
    add(document$paragraph("These statements are part of the model, and are not in the equations above:"))
    add(document$items(vapply(w$missing, function(m)
      paste0(document$code(m$source), ": ", if (format == "latex") escape_latex(m$reason) else m$reason, "."), character(1))))
  }
  # the models it imports, each written after it
  imports = of_kind("import")
  missing = vapply(w$missing, function(m) m$source, character(1))
  inner = character(0)
  if (length(imports) > 0)
  {
    add(document$heading("Imported files"))
    add(document$items(vapply(imports, function(s) paste0(document$code(s$alias), ": ", document$code(s$path)), character(1))))
    around = c(importing, normalizePath(filenames, mustWork = FALSE))
    for (s in imports)
    {
      path = Filter(file.exists, unique(c(file.path(dirname(filenames), s$path), s$path)))
      if (!grepl("\\.ilike$", s$path) || (length(path) == 0) || (normalizePath(path[1]) %in% around))
        next
      text = tryCatch(model_text(path[1], format, symbols, code, max_values, strict, alias = s$alias, importing = around),
                      ilike_no_model = function(e) NULL)
      if (!is.null(text))
      {
        inner = c(inner, text$lines)
        missing = c(missing, text$missing)
      }
    }
  }

  # the code sections in a language of which the model uses a function
  used = foreign_namespaces(list(model, data))
  if (code)
    for (language in intersect(c("cpp", "r", "py", "jl"), used))
      add(code_section(of_kind(language), language, document))

  list(lines = c(out, inner), missing = missing)
}

unknown_names <- function(w, data_names) setdiff(c(setdiff(w$random, w$reparameterised$variable), w$reparameterised$new, w$read), c(data_names, w$defined))

# --- shared with write_algorithm() ---------------------------------------------------

check_writer_arguments <- function(name, file, overwrite, symbols)
{
  if ((length(symbols) > 0) && (is.null(names(symbols)) || any(names(symbols) == "")))
    stop(name, ": symbols is a named list, e.g. symbols = list(prior_sd = \"\\\\sigma_0\").", call. = FALSE)
  if (!is.null(file) && file.exists(file) && !overwrite)
    stop(name, ": ", file, " exists (use overwrite = TRUE to replace it).", call. = FALSE)
}

# the source of the code sections of one language
code_section <- function(sections, language, document)
{
  if (length(sections) == 0)
    return(character(0))
  c(document$heading(paste("Code in", c(cpp = "C++", r = "R", py = "Python", jl = "Julia")[[language]])),
    unlist(lapply(sections, function(s)
      document$verbatim(gsub("^\n+|\\s+$", "", s$code), c(cpp = "cpp", r = "r", py = "python", jl = "julia")[[language]]))))
}

# the lines as one text, returned or written to a file
finish_document <- function(out, format, standalone, file, missing)
{
  if (standalone && (format == "latex"))
    out = c("\\documentclass{article}", "\\usepackage[T1]{fontenc}", "\\usepackage{amsmath, amssymb, textcomp}", "\\begin{document}", "",
            out, "\\end{document}")
  text = paste(sub("\\s+$", "", out), collapse = "\n")
  text = sub("\n+$", "", text)
  result = structure(text, class = "ilike_text", format = format, not_described = missing)
  if (is.null(file))
    return(result)
  writeLines(text, file)
  invisible(result)
}

foreign_namespaces <- function(x)
{
  if (!is.list(x))
    return(character(0))
  own = if (is.character(x$namespace) && nzchar(x$namespace)) x$namespace else character(0)
  unique(c(own, unlist(lapply(x, foreign_namespaces))))
}

#' @export
print.ilike_text <- function(x, ...)
{
  cat(x, "\n", sep = "")
  invisible(x)
}
