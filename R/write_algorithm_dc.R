# write_algorithm() for SMC() with tree = ...: divide-and-conquer SMC. Written
# from DCSMC (src/dc_smc.cpp) and the node's factors in get_likelihood_estimators
# (src/recipe_factors.cpp). Each node is one of the SMC samplers of
# write_algorithm_smc.R, whose steps are used here with another start.

# "mu[3]" (an element as dc_tree() writes it) in TeX
element_tex <- function(label, w)
{
  name = sub("\\[.*$", "", label)
  symbol = symbol_of(name, w)
  if (!grepl("[", label, fixed = TRUE))
    return(symbol)
  if (grepl("_", symbol, fixed = TRUE))
    symbol = paste0("{", symbol, "}")
  paste0(symbol, "_{", sub("^[^[]*\\[(.*)\\]$", "\\1", label), "}")
}

# the elements that a row of dc_tree() lists ("a, b[1, 2]": no split inside brackets)
node_elements <- function(text)
  if (text == "(none)") character(0) else strsplit(text, ", (?![0-9]+\\])", perl = TRUE)[[1]]

# the nodes, with their settings and the moves that each runs
dc_nodes <- function(run)
{
  recipe = run$recipe
  entries = recipe$dc_tree
  # (a stream of its own, so that nothing of the session's is used)
  table = suppressMessages(if (!is.null(run$given_values)) do_dc_tree_given(c(recipe[setdiff(names(recipe), "data")], run$outer_data), run$constants, run$given_values, 1)
                           else do_dc_tree(recipe, run$constants, if (is.null(run$seed)) 1 else run$seed))
  K = nrow(table)
  elements = lapply(as.character(table$elements), node_elements)
  names_of = function(labels) sub("\\[.*$", "", labels)
  # which entry of the tree each node is from (nodes(v): one leaf for each element of v)
  entry = rep(1L, K)
  if (!identical(entries[[1]]$kind, "automatic"))
  {
    k = 1
    for (e in seq_along(entries))
    {
      entry[k] = e
      if (entries[[e]]$kind == "each")
        while ((k < K) && identical(names_of(elements[[k + 1]]), entries[[e]]$variables))
        {
          k = k + 1
          entry[k] = e
        }
      k = k + 1
    }
  }
  below = lapply(seq_len(K), function(k) k)
  for (k in rev(seq_len(K)))
    if (!is.na(table$parent[k]))
      below[[table$parent[k]]] = c(below[[table$parent[k]]], below[[k]])
  all_elements = unlist(elements)
  # the elements that each move changes, as labels; NULL for a function, which may change any
  position = c(0, 0, 0, 0)
  moves = lapply(recipe$order_of_mcmc, function(code)
  {
    position[code] <<- position[code] + 1
    node = recipe[[move_kinds[code]]][[position[code]]]
    if (!is.null(node$m_elements))
    {
      e = node$m_elements
      sizes = all_elements[names_of(all_elements) == e$variable]
      index = regmatches(sizes, regexpr("\\[.*\\]", sizes))
      columns = if (length(index) == 0) 0 else lengths(strsplit(index[1], ","))
      labels = if (columns == 0) e$variable
               else if (columns == 2) paste0(e$variable, "[", e$rows + 1, ", ", e$columns + 1, "]")
               else paste0(e$variable, "[", pmax(e$rows, e$columns) + 1, "]")
      return(list(scan = TRUE, elements = labels, whole = e$variable))
    }
    proposal = node[[move_kinds[code]]]
    if (!is.list(proposal)) list(scan = FALSE, elements = NULL) else
      list(scan = FALSE, elements = all_elements[names_of(all_elements) %in% variable_names(proposal$variables)])
  })
  refuse = function(why) stop("write_algorithm: SMC() stops for this tree: ", why, ".", call. = FALSE)
  lapply(seq_len(K), function(k)
  {
    settings = entries[[entry[k]]]
    inside = unlist(elements[below[[k]]])
    root = is.na(table$parent[k])
    can = vapply(moves, function(m) if (is.null(m$elements)) root else if (m$scan) any(m$elements %in% inside) || (m$whole %in% inside) else all(m$elements %in% inside), logical(1))
    kernel = if (is.null(settings$kernel)) NULL else settings$kernel + 1
    listed = if (is.null(settings$moves)) NULL else settings$moves + 1
    if (!is.null(kernel) && (moves[[kernel]]$scan || !can[kernel]))
      refuse("a node's kernel must change variables of its subtree only, as one proposal")
    if (any(!can[setdiff(listed, kernel)]))
      refuse("a move listed for a node changes variables outside its subtree, or nothing in it")
    if (root && !is.null(settings$prior))
      refuse("the root has no artificial prior")
    list(number = k, parent = table$parent[k], children = which(table$parent %in% k), elements = elements[[k]], terms = table$terms[k], entry = entry[k], settings = settings,
         kernel = kernel, weighting = if (is.null(settings$weighting)) "invariant" else settings$weighting,
         moves = if (!is.null(listed)) sort(setdiff(listed, kernel)) else if (!is.null(kernel)) integer(0) else which(can))
  })
}

# prior = d(a, b) or proposal = d(a, b) of a node, for each of its elements
node_distribution <- function(d)
{
  v = lapply(d$arguments, number_tex)
  paste0("$", switch(d$family, norm = paste0("\\mathcal{N}\\left(", v[[1]], ", ", bracket_negative(v[[2]]), "^{2}\\right)"),
                     lnorm = paste0("\\mathrm{LogNormal}\\left(", v[[1]], ", ", bracket_negative(v[[2]]), "^{2}\\right)"),
                     gamma = paste0("\\mathrm{Gamma}\\left(", v[[1]], ", ", v[[2]], "\\right)"), unif = paste0("\\mathcal{U}\\left(", v[[1]], ", ", v[[2]], "\\right)"),
                     not_described(paste("a node has the distribution", d$family))), "$")
}

# one line of the list of nodes, for nodes that differ only in their element
node_item <- function(group, w)
{
  first = group[[1]]
  several = length(group) > 1
  numbers = vapply(group, function(n) n$number, numeric(1))
  labels = if (several) vapply(group, function(n) element_tex(n$elements, w), character(1)) else vapply(first$elements, element_tex, character(1), w = w)
  shown = if (length(labels) <= w$max_values) paste(labels, collapse = ", ") else paste0(paste(labels[1:2], collapse = ", "), ", \\ldots, ", labels[length(labels)])
  s = first$settings
  paste0(if (several) paste0("Nodes ", numbers[1], " to ", numbers[length(numbers)]) else paste("Node", numbers), if (is.na(first$parent)) " (the root)" else "",
         if (length(labels) == 0) " holds no parameters" else if (several) paste0(" hold one each of $", shown, "$") else paste0(" holds $", shown, "$"),
         if (is.na(first$parent)) "" else paste0("; ", if (several) "each " else "", "a child of node ", first$parent),
         "; ", first$terms, " of the terms", if (several) " each" else "",
         if (!is.null(first$kernel)) paste0("; weighting ", first$weighting, ", with a kernel"),
         if (length(first$moves) > 0) paste0("; move", if (length(first$moves) > 1) "s " else " ", paste(first$moves, collapse = ", ")) else "; no moves",
         if (!is.null(s$particles)) paste0("; $", number_tex(s$particles), "$ particles"),
         if (!is.null(s$schedule)) paste0("; values of $\\lambda_{t}$ ", number_list(s$schedule[-1], w)),
         if (isTRUE(s$mixture > 1)) paste0("; mixture $", number_tex(s$mixture), "$"),
         if (!is.null(s$prior)) paste0("; $a = $ ", node_distribution(s$prior), " for ", if (several || (length(labels) == 1)) "its element" else "each of its elements"),
         if (!is.null(s$proposal)) paste0("; $q$ is ", if (s$proposal$family == "generated") "the distribution given as its proposal in the file" else paste0(node_distribution(s$proposal), if (length(labels) == 1) "" else " for each of its elements")), ".")
}

describe_dc <- function(run, w)
{
  document = w$document
  recipe = run$recipe
  out = character(0)
  add = function(x) out <<- c(out, x)
  # (inside a factor: a sampler over the variable that is integrated out, given the others)
  inside = !is.null(run$given_values)
  head = function(text) document$heading(paste0(text, if (inside) paste0(" (the sampler for $", run$symbol, "$)") else ""))
  refuse = function(why) stop("write_algorithm: SMC() stops for this algorithm: with tree = ..., ", why, ".", call. = FALSE)
  if (!is.null(run$weights$func))
    refuse("weights for a random sweep of the moves are not available")
  samplers_not_described(run, w)
  w$whole = c(w$whole, path_drawn(w))
  part = function(expression) tryCatch(expression, ilike_not_described = function(e) { w$whole = c(w$whole, conditionMessage(e)); NULL })
  if (!is.null(recipe$is_proposal))
    w$whole = c(w$whole, "a proposal for the whole section beside its tree")
  # (the factors' indices of the moves are not used in a node, which evaluates all its factors)
  for (kind in move_kinds)
    for (j in seq_along(recipe[[kind]]))
    {
      if (any(grepl("cut_factor_index", names(recipe[[kind]][[j]]), fixed = TRUE)))
        refuse("a move with cut_factors is not available")
      recipe[[kind]][[j]][grepl("factor_index", names(recipe[[kind]][[j]]), fixed = TRUE)] = NULL
    }
  sequence = part(describe_sequence(run, w))
  if (!is.null(sequence) && (sequence$name != "annealing"))
    refuse("the sequence is annealing(power, [0, ..., 1])")
  # (with an adaptive target a node goes from 0 to 1 whatever values the section lists)
  adaptive = bound_arguments(run$target, "adaptive_target", w$constants)$name != "positive"
  if (!is.null(sequence) && adaptive)
    sequence$schedule = c(0, 1)
  if (!is.null(sequence) && ((sequence$schedule[1] != 0) || (sequence$schedule[length(sequence$schedule)] != 1) || any(diff(sequence$schedule) <= 0)))
    refuse("the annealing schedule goes from 0 to 1, and increases")
  choice = if (is.null(sequence)) NULL else part(describe_next_target(run, sequence, w))
  resampling = part(describe_resampling(run, w))
  iterations = part(describe_iterations(run, w))
  nodes = dc_nodes(run)
  root = nodes[[1]]
  setting = function(name) vapply(nodes, function(n) !is.null(n$settings[[name]]), logical(1))
  proposing = any(setting("proposal")[-1])
  mixed = Filter(function(n) isTRUE(n$settings$mixture > 1), nodes)
  length_of = function(n) length(if (is.null(n$settings$schedule)) sequence$schedule else n$settings$schedule)
  if (adaptive && any(vapply(mixed, length_of, numeric(1)) > 2))
    w$whole = c(w$whole, "a mixture merge with both a schedule and an adaptive target")

  if (inside)
    add(document$paragraph("It is divide-and-conquer sequential Monte Carlo, for the density $\\gamma\\left(X\\right) = p\\left(X \\mid OUTER\\right) \\, g\\left(X, OUTER\\right)$."))
  else
  {
    add(head("Target"))
    add(document$paragraph("Divide-and-conquer sequential Monte Carlo is used for the distribution of the parameters $X$ whose density is proportional to"))
    add(document$display(paste0("\\gamma\\left(X\\right) &= ", factor_product(w$target_factors, w))))
    add(factor_items(w))
    add(fixed_items(run, w))
  }

  # the tree, with like leaves together
  add(head("The tree"))
  add(document$paragraph("The parameters are divided between the nodes of a tree. Each node has a sampler of its own, for the parameters that it and the nodes below it hold. A statement of the model gives one term of $\\gamma$, or one for each value of its loops. A term belongs to the lowest node that, with the nodes below it, holds every parameter that the term reads. Terms that read no parameters, and factors that are not written as statements, belong to the root."))
  # (a prior that is one function, as inside a factor, is not divided into terms)
  if (inside && is.null(recipe$factor[[1]]$plate))
    add(document$paragraph("$p\\left(X \\mid OUTER\\right)$ is an exception: the whole of it is a term of the root, beside those counted here, so the nodes below have only terms of $g$."))
  if (identical(recipe$dc_tree[[1]]$kind, "automatic"))
    add(document$paragraph("The tree is made from the model (tree = automatic). The root holds the parameters whose priors read no other parameter. The rest fall into parts that no term links, and each part is a subtree made in the same way. If the parameters are in such parts from the start, the node above them holds nothing."))
  groups = list()
  alike = function(a, b)
    identical(a$parent, b$parent) && (length(a$elements) == 1) && (length(b$elements) == 1) && identical(sub("\\[.*$", "", a$elements), sub("\\[.*$", "", b$elements)) &&
      (length(a$children) + length(b$children) == 0) && (a$terms == b$terms) && (a$entry == b$entry) && identical(a$moves, b$moves)
  for (n in nodes)
    if ((length(groups) > 0) && alike(groups[[length(groups)]][[1]], n)) groups[[length(groups)]] = c(groups[[length(groups)]], list(n)) else groups[[length(groups) + 1]] = list(n)
  most = 40
  items = part(vapply(groups[seq_len(min(most, length(groups)))], node_item, character(1), w = w))
  add(document$items(c(items, if (length(groups) > most) paste0("The other nodes, up to node ", length(nodes), ", are given by ", document$code("dc_tree()"), "."))))

  # the targets
  add(head("The targets of a node"))
  add(document$paragraph("For node $\\nu$, let $X_{\\nu}$ be the parameters that it holds and $\\tau_{\\nu}\\left(X\\right)$ the product of its terms. $j < \\nu$ marks the nodes below $\\nu$, and $c \\to \\nu$ its children. While node $\\nu$ is run its targets are $\\gamma_{0}, \\gamma_{1}, \\ldots$, with"))
  add(document$display(c("\\gamma_{t}\\left(X\\right) &= \\tau_{\\nu}\\left(X\\right)^{\\lambda_{t}} \\, \\prod_{j < \\nu} \\tau_{j}\\left(X\\right) \\, \\left(q\\left(X_{\\nu}\\right) \\prod_{c \\to \\nu} a_{c}\\left(X_{c}\\right)\\right)^{1 - \\lambda_{t}}, && \\text{at the root}",
                         if (any(!setting("proposal")[-1])) "\\gamma_{t}\\left(X\\right) &= a_{\\nu}\\left(X_{\\nu}\\right) \\, \\tau_{\\nu}\\left(X\\right)^{\\lambda_{t}} \\, \\prod_{j < \\nu} \\tau_{j}\\left(X\\right) \\, \\left(\\prod_{c \\to \\nu} a_{c}\\left(X_{c}\\right)\\right)^{1 - \\lambda_{t}}, && \\text{below it}",
                         if (proposing) "\\gamma_{t}\\left(X\\right) &= \\left(a_{\\nu}\\left(X_{\\nu}\\right) \\, \\tau_{\\nu}\\left(X\\right)\\right)^{\\lambda_{t}} \\, \\prod_{j < \\nu} \\tau_{j}\\left(X\\right) \\, \\left(q\\left(X_{\\nu}\\right) \\prod_{c \\to \\nu} a_{c}\\left(X_{c}\\right)\\right)^{1 - \\lambda_{t}}, && \\text{below it, with a proposal}")))
  add(document$paragraph(paste0("$\\lambda_{t}$ goes from 0 to 1, so the last target of the root is $\\gamma$. $a_{\\nu}$ is an artificial prior: it stands in for the terms of the nodes above, and is taken out again by the parent. $q$ is the distribution from which the root", if (proposing) ", or a node with a proposal in the list," else "", " draws its own parameters.")))
  fitted = any(!setting("prior")[-1] & (vapply(nodes[-1], function(n) length(n$elements), numeric(1)) > 0)) || (is.null(root$settings$proposal) && (length(root$elements) > 0))
  if (fitted)
    add(document$paragraph(paste0("Unless the list of nodes gives them, $a_{\\nu}$ and $q$ are fitted before the first node is run, to ", if (inside) "200 draws from $p\\left(\\cdot \\mid OUTER\\right)$, new ones for each value of $OUTER$" else "1000 draws from the prior of the model", ". They are products over the single elements. If every draw of an element is positive it has a lognormal density, with the mean and the standard deviation of the logarithms of its draws; if not, a normal density with those of the draws.")))
  if (any(vapply(nodes, function(n) length(n$elements) == 0, logical(1))))
    add(document$paragraph("For a node that holds no parameters, $a_{\\nu}$ (or $q$) is 1."))
  if (!inside)
    add(notation_sentence(w))

  kernels = Filter(function(n) !is.null(n$kernel), nodes)
  order = recipe$order_of_mcmc
  add(head("Settings"))
  add(document$items(c(
    paste0("Number of particles of a node: $P = ", number_tex(run$number_of_particles), "$", if (any(setting("particles"))) ", unless the list of nodes gives it" else ""),
    if (!is.null(choice)) paste0(sub("\\.$", "", sub(" The first value of the schedule.*$", "", sub(" None is added.*$", "", choice$setting))), if (any(setting("schedule"))) ", unless the list of nodes gives them" else "", if (!adaptive && is.null(get_method(recipe, "adaptive_target"))) ". None is added between them (default)" else ""),
    if (!is.null(resampling)) paste0("Resampling: ", resampling$rule, ". Scheme: ", resampling$scheme),
    if (length(order) > length(unique(vapply(kernels, function(n) n$kernel, numeric(1))))) iterations$setting,
    seed_item(run))))

  # the moves, and the kernels among them
  moves = describe_moves(recipe, order, w)
  used = sort(unique(unlist(lapply(nodes, function(n) n$moves))))
  position_in_kind = function(k) sum(order[seq_len(k)] == order[k])
  kernel_moves = unique(vapply(kernels, function(n) n$kernel, numeric(1)))
  if (any(order[kernel_moves] != 1))
    refuse("a node's kernel is a move of the form metropolis_hastings(...)")
  described_kernels = lapply(kernel_moves, function(k) try_move(recipe$mh_proposal[[position_in_kind(k)]], "mh_proposal", paste("the kernel, move", k), w, kernel = TRUE))

  add(head("Algorithm"))
  if (length(w$whole) > 0)
    add(whole_not_described(w))
  else
  {
    add(document$steps(c(
      if (fitted) list("Fit the $a_{\\nu}$ and $q$ that are not given."),
      list(if (length(nodes) > 1) "Run the nodes one by one, each after its children, by the steps below. Each gives weighted particles and an estimate $\\hat{Z}_{\\nu}$ of the normalising constant of its last target." else "Run the only node, by the steps below."),
      list(if (inside) paste0("The value of $", run$symbol, "\\left(OUTER\\right)$ is $\\hat{Z}$ of the root. ", unbiased_text(run, list(adaptive = adaptive), NULL, run$symbol), ", and it is used wherever $", run$symbol, "\\left(OUTER\\right)$ is written. Each new value of $OUTER$ has a new run.")
           else "The result is $\\log \\hat{Z}$ of the root, an estimate of the normalising constant of $\\gamma$, and the root's weighted particles."))))
    if (length(nodes) > 1)
      add(document$paragraph("Nodes that are not above or below each other do not depend on each other's random numbers, so the order in which they are run changes nothing."))
    # the start of every node
    joined = paste0(if (all(vapply(nodes, function(n) length(n$children) == 0, logical(1)))) "" else "For each child $c$ of the node, draw one of the child's particles, particle $k$ with probability $W_{k}$ (the child's weights), and take from it the parameters that $c$ and the nodes below it hold. ")
    start = paste0("For $i = 1, \\ldots, P$, independently, make $X_{i}$: ", sub("^F", "f", sub("\\. $", "; then ", joined)), "draw $X_{\\nu}$ from $a_{\\nu}$ (from $q$ at the root", if (proposing) " and for a node with a proposal" else "", "). Set $W_{i} = 1 / P$ and $\\hat{Z} = \\prod_{c \\to \\nu} \\hat{Z}_{c}$ (1 for a node without children).")
    section = function(title, members, weighting, kernel = NULL)
    {
      several = length(unique(lapply(members, function(n) n$moves))) > 1
      moving = Filter(function(n) length(n$moves) > 0, members)
      sweep = if (length(moving) == 0) NULL else if (several || (length(order) > 1)) list("Make each move that the list of nodes gives for the node, in that order.") else list("Make move 1.")
      inner = within_run(run, weighting = weighting)
      add(head(title))
      first = list(start = if (weighting == "invariant") start else sub("$\\hat{Z} = ", "$\\tilde{Z}_{0} = ", start, fixed = TRUE))
      add(if (weighting == "invariant") moves_sampler_steps(inner, w, first, choice, resampling, iterations, "", sweep, recipe) else kernel_sampler_steps(inner, w, first, sequence, choice, resampling, iterations, "", sweep, kernel))
      if ((length(moving) > 0) && (length(moving) < length(members)))
        add(document$paragraph("A node without moves goes from resampling to the next target."))
      for (n in Filter(function(n) isTRUE(n$settings$mixture > 1), members))
      {
        k = number_tex(n$settings$mixture)
        add(document$paragraph(paste0("Node ", n$number, " has mixture $", k, "$: ",
          if (length_of(n) == 2) paste0("it is run with $", k, " P$ particles in place of $P$.")
          else paste0("its first step makes $", k, " P$ particles. They are weighted for $\\gamma_{1}$, $w_{i} = \\gamma_{1}\\left(X_{i}\\right) / \\gamma_{0}\\left(X_{i}\\right)$, and $", if (weighting == "invariant") "\\hat{Z}" else "\\tilde{Z}_{0}", "$ is multiplied by the average of the $w_{i}$. Then $P$ of them are drawn, independently, particle $i$ with probability proportional to $w_{i}$, and given equal weights. They are not moved, and the loop begins at $t = 2$."))))
      }
    }
    plain = Filter(function(n) is.null(n$kernel), nodes)
    if (length(plain) > 0)
      section(if (length(kernels) == 0) "The steps of a node" else "The steps of a node without a kernel", plain, "invariant")
    for (n in kernels)
      section(paste0("The steps of node ", n$number, ", with the kernel $K$ of move ", n$kernel), list(n), n$weighting, described_kernels[[match(n$kernel, kernel_moves)]])
    if (length(used) > 0)
      add(document$paragraph(paste0("A node moves only parameters that it or the nodes below it hold", if (any(vapply(recipe$m_proposal, function(e) !is.null(e$m_elements), logical(1)))) ", so a move on elements takes only those elements in turn" else "", ".",
                                    if (uses_particles(recipe)) " Moves are adapted by each node for itself, from its own particles: \"all the parameters\" are then those of these nodes." else "")))
  }

  for (j in seq_along(kernel_moves))
  {
    add(head(paste0("The kernel $K$ of move ", kernel_moves[j], ": ", described_kernels[[j]]$title, move_name(described_kernels[[j]], w))))
    add(document$paragraph("$K\\left(\\cdot \\mid X\\right)$ changes the parameters below and keeps the others."))
    add(described_kernels[[j]]$body)
  }
  for (k in seq_along(moves))
    if ((k %in% used) || !(k %in% kernel_moves))
      add(c(head(paste0("Move ", k, ": ", moves[[k]]$title, move_name(moves[[k]], w), if (k %in% used) "" else " (no node uses it)")), moves[[k]]$body))

  run$recipe = recipe
  list_what_is_left(run, w, c("order_of_mcmc", move_kinds, "dc_tree", "smc_estimator", "record_schedule", "ilike_pass_allowed", "move_only_after_resampling", "waste_free_chains", "waste_free_chunk_size", "tsmc", "subspaces", "saem", "pgd", "twisting", "annealing_objective", "annealing_from", "initial_points", "prior_supports"),
                    c("mcmc_termination", "mcmc_weights", "smc_sequence", "enk_sequence", "adaptive_target", "adaptive_resampling", "resampling_scheme", "smoothing", "smoothing_above", "dc_tree"), "SMC")
  out
}
