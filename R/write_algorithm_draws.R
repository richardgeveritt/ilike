# write_algorithm(): where the random numbers of an estimate come from, when they are not new and independent each time:
# correlated = ... (they are kept from one estimate to the next) and random_numbers = rqmc (quasi-random points), of
# pf(), enkf() and is(). Written from src/particle_filter.cpp (correlated_simulate_smc, correlated_resample),
# src/ensemble_kalman_output.cpp (prepare_member_seeds), src/sequential_ensemble_kalman_worker.cpp,
# src/element_importance_estimator_output.cpp, src/normal_source.h and src/rqmc_points.h.

# list(kind, ...): "independent", "rqmc" (scramble), "normals" (sd) or "blocks" (refresh)
random_draws <- function(random_numbers = "independent", scramble = "owen", correlated = FALSE, sd = NULL, refresh = 1)
{
  if (is.null(random_numbers))
    random_numbers = "independent"
  kind = if (as.character(random_numbers) == "rqmc") "rqmc" else if (!isTRUE(as.logical(correlated))) "independent" else if (is.null(sd)) "blocks" else "normals"
  if (!(as.character(random_numbers) %in% c("independent", "rqmc")))
    not_described(paste("random_numbers =", random_numbers))
  if ((kind == "rqmc") && isTRUE(as.logical(correlated)))
    stop("write_algorithm: random_numbers = rqmc and correlated = ... are not available together, so the run would stop.", call. = FALSE)
  list(kind = kind, scramble = if (is.null(scramble)) "owen" else as.character(scramble), sd = sd, refresh = refresh)
}

# the settings of pf(...) or enkf(...) that say it
filter_draws <- function(a, type)
{
  sd = if (is_given(a, "crank_nicolson_sd")) argument(a, "crank_nicolson_sd") else NULL
  correlated = argument(a, "correlated")
  if ((type == "pf") && isTRUE(as.logical(correlated)) && is.null(sd))
    stop("write_algorithm: pf(...) takes correlated = crank_nicolson(sd = s), not correlated = true, so the run would stop.", call. = FALSE)
  random_draws(argument(a, "random_numbers"), argument(a, "rqmc_scramble"), correlated, sd, if (type == "enkf") argument(a, "refresh") else 1)
}

# the factors whose estimates keep random numbers
correlated_factors <- function(w)
  which(vapply(w$factors, function(f)
  {
    node = f$algorithmic_likelihood
    if (isTRUE(f$unnormalised_normaliser$block_poisson$correlated) || isTRUE(f$sbi_debias$correlated))
      return(TRUE)
    is.list(node) && (isTRUE(as.logical(node$parameters$correlated)) || isTRUE(as.logical(node$element$correlated)))
  }, logical(1)))

# those that a move uses
correlated_in_move <- function(entry, kind, w)
{
  kept = correlated_factors(w)
  used = factor_numbers(entry, paste0(sub("_proposal", "", kind), "_factor_index"))
  if (is.null(used)) kept else intersect(used, kept)
}

# the text below is about a move that makes proposals from a point and accepts or rejects them
check_correlated_move <- function(entry, kind, w)
{
  if (length(correlated_in_move(entry, kind, w)) == 0)
    return(invisible(NULL))
  if (!is.null(entry$conditional_smc) && isTRUE(entry$conditional_smc$model_variable))
    stop("write_algorithm: conditional_smc() on a variable of the model cannot carry a correlated estimate, so the run would stop.", call. = FALSE)
  simple = c("m_proposal", "mh_proposal", "imh_proposal")
  other = c("annealed", "averaged", "involution", "split_merge", "coupling", "subspace", jump_moves, particle_moves)
  node = entry[[kind]]
  if (!(kind %in% simple) || any(other %in% names(entry)) || (is.list(node) && !is.null(node$parameters$spsa_c)))
    not_described("a factor that it uses has correlated estimates (correlated = ...)")
}

# which numbers the points of a move with several proposals change (MultipleTryStep, DelayedRejectionMCMC)
several_proposals_note <- function(entry, kind, w)
{
  if (length(correlated_in_move(entry, kind, w)) == 0)
    return(NULL)
  if (!is.null(entry$multiple_try))
    "The estimates are correlated: that of each try is made from the random numbers of the current point, and that of each new reference point from the numbers of the chosen try, changed as described with the estimate, each time independently."
  else if (!is.null(entry$delayed_rejection))
    "This move does not use the change of random numbers that is described with the estimate: at every stage the estimate at the proposal is made with new random numbers, independent of all the others. (With changed ones, the acceptance probabilities after the first stage would need a term for the change.) The numbers behind the estimate of an accepted proposal are kept."
}

# the P points of a randomised Sobol' point set; where: "step" for a filter, "" for one set for each estimate
rqmc_text <- function(P, scramble, where)
{
  each = if (nzchar(where)) paste0("each ", where, " and each run") else "each estimate"
  paste0("The quasi-random points of a", if (nzchar(where)) paste0(" ", where) else "n estimate", " are the first $", P, "$ points of the Sobol' sequence, with coordinates in $\\left(0, 1\\right)$, randomised by ",
         if (scramble == "shift") "a random digital shift: the binary digits of a coordinate are combined, by exclusive or, with random digits that are the same for all the points"
         else "nested uniform scrambling (Owen, 1995; made by hash functions as in Burley, 2020)",
         ". This is done afresh and independently for each coordinate, ", each, ". Each point is then uniform on the unit cube, but together the points cover it evenly, so they are not independent.")
}

# correlated estimates: numbers names what is kept, change says how it is replaced
correlated_text <- function(f, numbers, change, w)
{
  if (!(w$run_name %in% c("MCMC", "SMC_with_MCMC", "IS")))
    not_described(paste0("correlated estimates in ", w$run_name, "()"))
  document = w$document
  value = paste0("$", f, "\\left(X\\right)$")
  c(document$paragraph(paste0("The estimates are correlated: ", numbers, " kept together with $X$ and the value of ", value, " that they gave. At the first $X$", if (w$smc) " of each particle" else " of the chain",
                              " they are new.", if (w$run_name == "IS") "" else paste0(" When a move evaluates $", f, "$ at a proposed value $X'$, the estimate there is made from those of the current $X$, changed like this:"))),
    if (w$run_name != "IS") c(change, document$paragraph(paste0("If $X'$ is accepted, the changed numbers are kept in place of the old ones; if not, the old ones stay. The change leaves the distribution of the numbers as it is, and is as likely in one direction as in the other, so the acceptance ratio has no term for it.",
                               if (w$smc) " A particle that is copied in a resampling is copied with its numbers." else ""))))
}

normals_change <- function(sd, w)
  c(w$document$display("z' &= \\sqrt{1 - s^{2}} \\, z + s \\, \\varepsilon, \\quad \\varepsilon \\sim \\mathcal{N}\\left(0, \\mathbf{I}\\right)"),
    w$document$paragraph(paste0("for all the numbers $z$ at once, with ", where_item("s", sd, w), ".")))

# --- a particle filter that resamples sorted particles at every step ----------------------------------

sorted_filter_steps <- function(draws, w, particles, s, g, index)
{
  document = w$document
  P = number_tex(particles)
  rqmc = draws$kind == "rqmc"
  after = paste0(s, " + 1")
  document$steps(list(
    paste0("For $i = 1, \\ldots, P$: set $X_{i}$ to a draw from $p$ made with the numbers $z_{1, i}$, and $W_{i} = 1 / P$. Set $\\hat{Z} = 1$."),
    list(paste0("For $", s, " = 1, 2, \\ldots$:"),
         paste0("Weight: $w_{i} = ", g, "$, then $\\hat{Z} \\leftarrow \\hat{Z} \\sum_{i} W_{i} w_{i}$ and $W_{i} \\leftarrow W_{i} w_{i} / \\sum_{k} W_{k} w_{k}$."),
         paste0("Stop if $", s, "$ is the last step."),
         "Sort the particles, as below: $\\sigma\\left(1\\right), \\ldots, \\sigma\\left(P\\right)$ are their numbers in this order.",
         paste0("Resample: for each $i$, $A_{i} = \\sigma\\left(k\\right)$ with the smallest $k$ for which $\\sum_{j \\le k} W_{\\sigma\\left(j\\right)} \\ge v_{", s, ", i}$. Then set $X_{i} \\leftarrow X_{A_{i}}$ for every $i$ at once, and $W_{i} = 1 / P$."),
         paste0("Move each particle: set $X_{i}$ to a draw from $f\\left(\\cdot \\mid X_{i}\\right)$", several_times(index), " made with the numbers $z_{", after, ", i}$."))))
}

sorted_filter_text <- function(draws, w, particles, s, steps_of)
{
  document = w$document
  c(document$paragraph(paste0("The order of the particles is that of their values if the state is a number. If it is a vector, each coordinate is standardised by its mean and standard deviation over the particles and mapped to $\\left(0, 1\\right)$ by $1 / \\left(1 + e^{-x}\\right)$, and the particles are put in their order along a Hilbert curve (Skilling, 2004), with $\\min\\left\\{12, \\left\\lfloor 64 / k \\right\\rfloor\\right\\}$ binary digits for each of the $k$ coordinates.")),
    if (draws$kind == "rqmc") c(
      document$paragraph(paste0("This is sequential quasi-Monte Carlo (Gerber and Chopin, 2015). ", rqmc_text("P", draws$scramble, "step"))),
      document$items(c("At the first step $z_{1, i}$ has the elements $\\Phi^{-1}\\left(u\\right)$, with $u$ the coordinates of point $i$ and $\\Phi$ the distribution function of $\\mathcal{N}\\left(0, 1\\right)$.",
                       paste0("Later, sort the points of step $", s, " + 1$ by their first coordinate. $v_{", s, ", 1} < \\ldots < v_{", s, ", P}$ are these first coordinates, and $z_{", s, " + 1, i}$ has the elements $\\Phi^{-1}\\left(u\\right)$, with $u$ the other coordinates of the point that has $v_{", s, ", i}$."))))
    else document$paragraph(paste0("The numbers $z_{", s, ", i}$ are independent and $\\mathcal{N}\\left(0, 1\\right)$, as many as the draw takes. The resampling is systematic: $v_{", s, ", i} = \\left(i - 1 + \\Phi\\left(\\zeta_{", s, "}\\right)\\right) / P$, with $\\zeta_{", s, "} \\sim \\mathcal{N}\\left(0, 1\\right)$, one number for each step, and $\\Phi$ the distribution function of $\\mathcal{N}\\left(0, 1\\right)$.")),
    document$paragraph("A draw from $\\mathcal{N}\\left(m, V\\right)$ made with the numbers $z$ is $m + L z$, where $V = L L^{\\top}$ (Cholesky). All the draws have to be from normal distributions of ilike's own, or the run stops."))
}

# after the steps of a filter that is a likelihood
filter_correlated_text <- function(draws, type, f, w)
{
  if (draws$kind == "normals")
    correlated_text(f, if (type == "pf") "the numbers $z$, that is, all the $z_{t, i}$ and $\\zeta_{t}$, are" else "the numbers $z$, that is, all the $z_{t, j}$, are", normals_change(draws$sd, w), w)
  else if (draws$kind == "blocks")
    correlated_text(f, "the numbers $z$, that is, all the $z_{t, j}$, are", w$document$paragraph(
      paste0(if (draws$refresh == 1) "one member $j$ is chosen uniformly from the $N$, and its numbers $z_{t, j}$, at all the steps $t$, are drawn again" else paste0("$", number_tex(draws$refresh), "$ different members $j$ (or all, if there are fewer) are chosen uniformly from the $N$, and their numbers $z_{t, j}$, at all the steps $t$, are drawn again"),
             ". The numbers of the other members stay the same (Tran, Kohn, Quiroz and Villani, 2016).")), w)
}

# the numbers behind the draws of an ensemble's members
ensemble_draws_text <- function(draws, noise, w)
{
  if (draws$kind == "independent")
    return(NULL)
  document = w$document
  what = paste0("everything that is drawn for member $j$ at step $t$, that is, $X_{j}$", if (noise) " and then the noise in its update" else "", ",")
  if (draws$kind == "blocks")
    return(document$paragraph(paste0(toupper(substr(what, 1, 1)), substring(what, 2), " is made with random numbers $z_{t, j}$ of its own, independent of those of the other members and steps. With the same numbers and other parameters a draw changes only as its distribution does.")))
  c(document$paragraph(paste0(toupper(substr(what, 1, 1)), substring(what, 2), " is made with standard normal numbers $z_{t, j}$: a draw from $\\mathcal{N}\\left(m, V\\right)$ made with the numbers $z$ is $m + L z$, where $V = L L^{\\top}$ (Cholesky). All the draws have to be from normal distributions of ilike's own, or the run stops. ",
                              if (draws$kind == "normals") "The numbers are independent and $\\mathcal{N}\\left(0, 1\\right)$." else
                                "The elements of $z_{t, j}$ are $\\Phi^{-1}\\left(u\\right)$, with $\\Phi$ the distribution function of $\\mathcal{N}\\left(0, 1\\right)$ and $u$ the coordinates of the quasi-random point of step $t$ that is given to member $j$. The points are given to the members in a uniformly random order, a new one at each step.")),
    if (draws$kind == "rqmc") document$paragraph(rqmc_text("N", draws$scramble, "step")))
}

# is(..., by = element, correlated = blocks(K))
element_blocks_text <- function(blocks, x, f, w)
{
  K = number_tex(blocks)
  c(w$document$paragraph(paste0("The $T$ elements of $", x, "$ are in $", K, "$ blocks: element $j$ is in block $\\left\\lfloor \\left(j - 1\\right) ", K, " / T \\right\\rfloor + 1$. Each block has random numbers of its own, which make its elements in all the points. With the same numbers and another $X$, the elements change only as their distribution $p$ does.")),
    correlated_text(f, "the random numbers of the blocks are", w$document$paragraph(paste0("one of the $", K, "$ blocks is chosen uniformly, and its random numbers are drawn again. Those of the other blocks stay the same (Tran, Kohn, Quiroz and Villani, 2016).")), w))
}
