#' Ask an equity question of a learned network
#'
#' `bn_ask()` answers one of the six equity questions of the tutorial's
#' translation table (Table 1) with the network quantity that matches
#' it, and prints beside the values the condition under which the
#' quantity has the reading the question wants and the sample-size
#' support it needs.
#'
#' \describe{
#'   \item{`"decoupling"`}{Are `x` and `z` independent? d-separation in
#'     the learned DAG, bootstrap strength of the pair and a marginal
#'     permutation mutual-information test. Needs `seed`.}
#'   \item{`"screening_off"`}{For each outcome Y, does `z` screen off
#'     `x` (Y independent of `x` given `z`), and the reverse? Permutation
#'     tests in the order Y _||_ `x` | `z`, then Y _||_ `z` | `x`, outcome
#'     by outcome, with the matching d-separation statements. Needs
#'     `seed`.}
#'   \item{`"channel_exclusivity"`}{Does `x` reach an outcome directly
#'     or only through other variables? Direct arc and number of
#'     indirect directed paths; total effect, edge-specific (natural
#'     direct) contrast along the arc and the range of the controlled
#'     direct effect over mediator settings with probability at least
#'     `min_p` under do(`x` = lo).}
#'   \item{`"compensability"`}{Can more of `z` make up for missing `x`?
#'     P(Y | do(`a`)) against P(Y | do(`b`)). By default `a` sets `x` to
#'     its last level and `z` to its second-to-last level, and `b` sets
#'     `x` to its first level and `z` to its last level.}
#'   \item{`"leverage"`}{Which single intervention moves an outcome
#'     most? Risk difference and ratio of each outcome under do() on each
#'     variable in `x` (by default every variable outside the last tier),
#'     and the largest absolute difference per outcome.}
#'   \item{`"access_vs_engagement"`}{Is the use variable `x` linked to
#'     the others? Its adjacencies in the DAG and its strongest bootstrap
#'     pair strength against the threshold.}
#' }
#'
#' Interventional quantities are exact (junction tree on the mutilated
#' network) and hold only under causal sufficiency and the stated tier
#' order, and only as well as the structure was learned; use
#' [bn_effect()] for an interval.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param question One of `"decoupling"`, `"screening_off"`,
#'   `"channel_exclusivity"`, `"compensability"`, `"leverage"`,
#'   `"access_vs_engagement"`.
#' @param x,z Variable names; see Details for their role in each
#'   question.
#' @param outcomes Outcome variables; by default the last tier (without
#'   `x` and `z`).
#' @param levels Outcome levels, a named character vector; by default
#'   the last level of each outcome.
#' @param contrasts Levels `c(lo, hi)` for the variables set by do():
#'   a named list, or for a single variable a character vector; by
#'   default the first and last levels.
#' @param a,b For compensability, the two interventions compared: named
#'   lists of levels.
#' @param B Number of permutations for the tests.
#' @param seed A whole number, required for the two testing questions.
#' @param min_p Smallest probability of a mediator setting used for the
#'   controlled direct effect.
#' @return An object of class `bn_answer`, printed and returned
#'   invisibly: a list with `question`, `quantity`, `identification`,
#'   `needed` (support level), `value` (a data frame or list of the
#'   values) and `support`.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' bn_ask(fit, "compensability", x = "EngLC", z = "FamilyEcon",
#'   outcomes = "Metacog")
#' bn_ask(fit, "access_vs_engagement", x = "GAIFreq")
#' }
#' @export
bn_ask <- function(fit, question = c("decoupling", "screening_off",
  "channel_exclusivity", "compensability", "leverage",
  "access_vs_engagement"), x = NULL, z = NULL, outcomes = NULL,
  levels = NULL, contrasts = NULL, a = NULL, b = NULL, B = 50000,
  seed = NULL, min_p = 0.05) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  question <- match.arg(question)
  data <- fit$data$data
  nodes <- names(data)
  need_x <- function(single = TRUE) {
    if (is.null(x))
      stop("This question needs `x`.", call. = FALSE)
    check_vars(x, nodes, "x", single = single)
  }
  need_z <- function() {
    if (is.null(z))
      stop("This question needs `z`.", call. = FALSE)
    check_vars(z, nodes, "z", single = TRUE)
    if (z %in% x) stop("`x` and `z` must differ.", call. = FALSE)
  }
  last_tier <- utils::tail(fit$data$tiers, 1)[[1]]
  get_outcomes <- function() {
    o <- if (is.null(outcomes)) setdiff(last_tier, c(x, z)) else outcomes
    check_vars(o, nodes, "outcomes")
    if (any(o %in% c(x, z)))
      stop("An outcome cannot also be `x` or `z`.", call. = FALSE)
    o
  }
  contrast_of <- function(v) {
    ct <- if (is.list(contrasts)) contrasts[[v]] else if
      (is.character(contrasts) && length(x) == 1) contrasts else NULL
    check_contrast(data, v, ct)
  }

  ans <- switch(question,
    decoupling = {
      need_x(); need_z()
      check_seed(seed, example = 20261212)
      ask_decoupling(fit, x, z, B, seed)
    },
    screening_off = {
      need_x(); need_z()
      check_seed(seed, example = 20261213)
      ask_screening(fit, x, z, get_outcomes(), B, seed)
    },
    channel_exclusivity = {
      need_x()
      o <- get_outcomes()
      ask_channel(fit, x, contrast_of(x), outcome_levels(data, o, levels),
        min_p)
    },
    compensability = {
      need_x(); need_z()
      o <- get_outcomes()
      ab <- compensability_settings(data, x, z, a, b)
      ask_compensability(fit, x, z, ab$a, ab$b,
        outcome_levels(data, o, levels))
    },
    leverage = {
      if (is.null(x)) x <- setdiff(nodes, last_tier)
      need_x(single = FALSE)
      o <- get_outcomes()
      ask_leverage(fit, x, lapply(stats::setNames(x, x), contrast_of),
        outcome_levels(data, o, levels))
    },
    access_vs_engagement = {
      need_x()
      ask_access(fit, x)
    })
  ans$support <- fit$support
  ans$question_id <- question
  ans <- structure(ans, class = "bn_answer")
  print(ans)
  invisible(ans)
}

pair_strength <- function(bs, u, v)
  bs$strength[bs$from == u & bs$to == v]

ask_decoupling <- function(fit, x, z, B, seed) {
  t <- ci_tests(fit, x, z, NULL, B, seed)
  same <- fit$data$tier_of[[x]] == fit$data$tier_of[[z]]
  list(question = sprintf("Decoupling: are %s and %s independent?", x, z),
    quantity = sprintf("Marginal independence of %s and %s: d-separation in the learned DAG, bootstrap strength of the pair, marginal permutation mutual-information test (B = %s).",
      x, z, format(B, big.mark = ",")),
    identification = paste0("Faithfulness: an independence then rules out both a direct link and a common cause. Were the pair dependent, telling a direct link from a common cause would need causal sufficiency",
      if (same) " and an orientation the tiers do not give (both are in the same tier)." else
        " and the tier order."),
    needed = "skeleton",
    value = data.frame(pair = paste(x, "-", z), dsep = t$dsep,
      strength = t$strength, threshold = fit$threshold, p_perm = t$p_perm,
      p_asym = t$p_asym, low_expected = t$low_expected),
    tests = t)
}

ask_screening <- function(fit, x, z, outcomes, B, seed) {
  k <- length(outcomes)
  t <- ci_tests(fit, x = rep(outcomes, each = 2), y = rep(c(x, z), k),
    z = as.list(rep(c(z, x), k)), B = B, seed = seed)
  i1 <- seq(1, 2 * k, by = 2)
  i2 <- i1 + 1
  list(question = sprintf("Screening off: does %s screen off %s for each outcome, and the reverse?",
      z, x),
    quantity = sprintf("For each outcome Y, Y _||_ %s | %s and Y _||_ %s | %s: permutation mutual-information tests (B = %s) and the matching d-separation statements in the learned DAG.",
      x, z, z, x, format(B, big.mark = ",")),
    identification = sprintf("Faithfulness, with the power of the test as its practical limit; a non-rejection is not evidence of independence. Reading screening off as %s carrying (or not carrying) the influence of %s needs causal sufficiency and correct tier order.",
      z, x),
    needed = "skeleton",
    needed_note = "for the graph reading; the test itself needs no graph",
    value = data.frame(outcome = outcomes,
      p_x_given_z = t$p_perm[i1], dsep_x_given_z = t$dsep[i1],
      p_z_given_x = t$p_perm[i2], dsep_z_given_x = t$dsep[i2],
      low_expected = pmax(t$low_expected[i1], t$low_expected[i2]),
      row.names = NULL),
    x = x, z = z, tests = t)
}

ask_channel <- function(fit, x, contrast, levels, min_p) {
  f <- fit$fitted
  dag <- fit$network
  outcomes <- names(levels)
  lo <- stats::setNames(list(contrast[[1]]), x)
  hi <- stats::setNames(list(contrast[[2]]), x)
  p0 <- do_probs(f, lo, levels)
  p1 <- do_probs(f, hi, levels)
  rows <- lapply(outcomes, function(y) {
    arc <- y %in% bnlearn::children(dag, x)
    de <- pdo_edge(f, x, y, levels[[y]], contrast[[2]], contrast[[1]]) -
      p0[[y]]
    te <- p1[[y]] - p0[[y]]
    cde <- cde_range(f, dag, x, contrast, y, levels[[y]], min_p = min_p)
    data.frame(outcome = y, level = levels[[y]], arc = arc,
      indirect_paths = n_paths(dag, x, y) - arc, TE = te, direct = de,
      indirect = te - de, cde_min = cde[1], cde_max = cde[2],
      mediators = paste(mediators(dag, x, y), collapse = ", "),
      row.names = NULL, stringsAsFactors = FALSE)
  })
  v <- do.call(rbind, rows)
  # Within-tier arcs on the paths from x whose direction the
  # bootstrap does not identify
  on_path <- unique(c(x, outcomes, unlist(lapply(outcomes, function(y)
    mediators(dag, x, y)))))
  o <- fit$orientation
  o <- o[!o$identified & o$from %in% on_path & o$to %in% on_path, ,
    drop = FALSE]
  list(question = sprintf("Channel exclusivity: does %s reach each outcome directly or only through other variables?",
      x),
    quantity = sprintf("Direct arc %s -> Y against directed paths through other variables; total effect (TE), edge-specific contrast along %s -> Y (natural direct effect, all mediators jointly) and controlled direct effect (CDE) with every mediator fixed (range over mediator settings with probability >= %s under do(%s = %s)), all exact on the mutilated graph; %s against %s.",
      x, x, fmt_p(min_p, 2), x, contrast[[1]], contrast[[2]], contrast[[1]]),
    identification = sprintf("Causal sufficiency for %s and the variables on its paths to the outcomes (no unmeasured common cause of two of them); correct tier order; correct orientation of the arcs within tiers, which decides whether a path is direct or runs through another outcome.",
      x),
    needed = "interventional",
    needed_note = "directed paths alone need the CPDAG level",
    value = v, unidentified = o, contrast = contrast)
}

compensability_settings <- function(data, x, z, a, b) {
  lx <- levels(data[[x]])
  lz <- levels(data[[z]])
  if (is.null(a)) a <- stats::setNames(list(lx[length(lx)],
    lz[max(1, length(lz) - 1)]), c(x, z))
  if (is.null(b)) b <- stats::setNames(list(lx[1], lz[length(lz)]),
    c(x, z))
  for (s in list(a, b)) {
    if (!is.list(s) || is.null(names(s)) || !setequal(names(s), c(x, z)))
      stop("`a` and `b` must be named lists setting both ", x, " and ", z,
        ".", call. = FALSE)
    for (v in names(s)) if (!s[[v]] %in% levels(data[[v]]))
      stop("\"", s[[v]], "\" is not a level of ", v, ".", call. = FALSE)
  }
  list(a = a[c(x, z)], b = b[c(x, z)])
}

ask_compensability <- function(fit, x, z, a, b, levels) {
  f <- fit$fitted
  pa <- do_probs(f, a, levels)
  pb <- do_probs(f, b, levels)
  roots <- !length(bnlearn::parents(fit$network, x)) &&
    !length(bnlearn::parents(fit$network, z))
  set_txt <- function(s) paste(sprintf("%s = %s", names(s), unlist(s)),
    collapse = ", ")
  list(question = sprintf("Compensability: can %s make up for missing %s?",
      z, x),
    quantity = sprintf("P(Y | do(%s)) against P(Y | do(%s)): difference and ratio.",
      set_txt(a), set_txt(b)),
    identification = paste0(sprintf("Causal sufficiency (no unmeasured common cause of %s or %s and the outcome) and correct tier order.",
      x, z),
      if (roots) " Both are roots of the network, so do() equals conditioning." else
        " Not both are roots, so do() differs from conditioning and their parent sets must be right."),
    needed = "interventional",
    value = data.frame(outcome = names(levels), level = unname(levels),
      p_a = pa, p_b = pb, RD = pa - pb, RR = pa / pb, row.names = NULL),
    a = a, b = b)
}

ask_leverage <- function(fit, x, contrasts, levels) {
  f <- fit$fitted
  dag <- fit$network
  probs <- lapply(x, function(v) list(
    lo = do_probs(f, stats::setNames(list(contrasts[[v]][1]), v), levels),
    hi = do_probs(f, stats::setNames(list(contrasts[[v]][2]), v), levels)))
  names(probs) <- x
  L <- expand.grid(x = x, y = names(levels), stringsAsFactors = FALSE)
  L$lo <- vapply(L$x, function(v) contrasts[[v]][1], "")
  L$hi <- vapply(L$x, function(v) contrasts[[v]][2], "")
  L$p_lo <- mapply(function(v, y) probs[[v]]$lo[[y]], L$x, L$y)
  L$p_hi <- mapply(function(v, y) probs[[v]]$hi[[y]], L$x, L$y)
  L$RD <- L$p_hi - L$p_lo
  L$RR <- L$p_hi / L$p_lo
  rownames(L) <- NULL
  best <- do.call(rbind, lapply(names(levels), function(y) {
    l <- L[L$y == y, , drop = FALSE]
    l[which.max(abs(l$RD)), , drop = FALSE]
  }))
  rownames(best) <- NULL
  pa <- lapply(stats::setNames(x, x), function(v) bnlearn::parents(dag, v))
  t_of <- fit$data$tier_of
  with_pa <- x[lengths(pa) > 0]
  pa_txt <- if (length(with_pa)) paste0("; for ", paste(vapply(with_pa,
    function(v) {
      same <- pa[[v]][t_of[pa[[v]]] == t_of[[v]]]
      paste0(v, " also its parent set {", paste(pa[[v]], collapse = ", "),
        "}", if (length(same)) paste0(" and the within-tier orientation ",
          paste(same, "->", v, collapse = ", ")) else "")
    }, ""), collapse = "; for "), ".") else "."
  list(question = "Leverage: which single intervention moves each outcome most?",
    quantity = sprintf("Risk difference (RD) and ratio (RR) of each outcome under do() on %s, last listed level against first; largest |RD| per outcome.",
      paste(sprintf("%s (%s vs %s)", x, vapply(contrasts, `[`, "", 2),
        vapply(contrasts, `[`, "", 1)), collapse = ", ")),
    identification = paste0("Causal sufficiency and correct tier order",
      pa_txt),
    needed = "interventional",
    value = L, best = best)
}

ask_access <- function(fit, x) {
  s <- as.data.frame(fit$strength)
  s <- s[s$from == x, , drop = FALSE]
  i <- which.max(s$strength)
  adj <- bnlearn::nbr(fit$network, x)
  list(question = sprintf("Access vs engagement: is %s linked to the other variables?",
      x),
    quantity = sprintf("Adjacencies of %s in the learned DAG and its strongest bootstrap pair strength against the threshold.",
      x),
    identification = if (!length(adj)) sprintf("Faithfulness only: under it a node with no adjacencies has no causal link to anything measured. No causal assumption is needed to say that %s carries no information about the other variables in the fitted network.",
      x) else sprintf("Faithfulness: under it an adjacency is a dependence that no set of the other variables removes. Reading an adjacency of %s as a causal link needs causal sufficiency and correct tier order as well.",
      x),
    needed = "skeleton",
    value = list(adjacent = adj, top = s$to[i], strength = s$strength[i],
      threshold = fit$threshold))
}

#' @export
print.bn_answer <- function(x, ...) {
  wrap(x$question, indent = 2)
  wrap(paste("Quantity:", x$quantity))
  cat("\n")
  v <- x$value
  switch(x$question_id,
    decoupling = {
      wrap(sprintf("%s: %s in the network; bootstrap strength %s (threshold %s); permutation p = %s, asymptotic p = %s (%s of expected counts below 5).",
        v$pair, if (v$dsep) "d-separated" else "not d-separated",
        fmt_p(v$strength), fmt_p(v$threshold), fmt_pval(v$p_perm,
          attr(x$tests, "B")), fmt_pval(v$p_asym),
        sprintf("%.0f%%", 100 * v$low_expected)))
    },
    screening_off = {
      B <- attr(x$tests, "B")
      y <- data.frame(outcome = v$outcome,
        a = fmt_pval(v$p_x_given_z, B),
        da = ifelse(v$dsep_x_given_z, "yes", "no"),
        b = fmt_pval(v$p_z_given_x, B),
        db = ifelse(v$dsep_z_given_x, "yes", "no"))
      names(y) <- c("outcome", sprintf("p: Y_||_%s|%s", x$x, x$z),
        "d-sep", sprintf("p: Y_||_%s|%s", x$z, x$x), "d-sep")
      print(y, right = FALSE, row.names = FALSE)
      wrap(sprintf("(p: permutation p-value; d-sep: whether the learned network implies the independence. In these tests %s of expected counts are below 5, which the permutation p-values do not rely on.)",
        if (diff(range(v$low_expected)) < 0.005) sprintf("%.0f%%",
          100 * v$low_expected[1]) else sprintf("%.0f%% to %.0f%%",
          100 * min(v$low_expected), 100 * max(v$low_expected))),
        indent = 1)
    },
    channel_exclusivity = {
      cde <- ifelse(abs(v$cde_max - v$cde_min) < 0.0005, fmt_p(v$cde_min),
        paste(fmt_p(v$cde_min), "to", fmt_p(v$cde_max)))
      y <- data.frame(outcome = paste0(v$outcome, " = ", v$level),
        arc = ifelse(v$arc, "yes", "no"), paths = v$indirect_paths,
        TE = fmt_p(v$TE), direct = fmt_p(v$direct),
        indirect = fmt_p(v$indirect), CDE = cde)
      print(y, right = FALSE, row.names = FALSE)
      wrap("(arc: direct arc; paths: indirect directed paths; TE, direct, indirect, CDE: risk differences, hi against lo.)",
        indent = 1)
      if (nrow(x$unidentified))
        wrap(sprintf("Orientation: on these paths the bootstrap does not identify the direction of %s, so whether a path is direct or indirect is not settled by the data.",
          paste(sprintf("%s -> %s (%s)", x$unidentified$from,
            x$unidentified$to, fmt_p(x$unidentified$direction)),
            collapse = ", ")))
    },
    compensability = {
      y <- data.frame(outcome = paste0(v$outcome, " = ", v$level),
        `P(a)` = fmt_p(v$p_a), `P(b)` = fmt_p(v$p_b), RD = fmt_p(v$RD),
        RR = fmt_rr(v$RR), check.names = FALSE)
      print(y, right = FALSE, row.names = FALSE)
      st <- function(s) paste(sprintf("%s = %s", names(s), unlist(s)),
        collapse = ", ")
      wrap(sprintf("(a: do(%s); b: do(%s); RD and RR: a against b. A ratio above 1 means %s does not make up for missing %s at these levels.)",
        st(x$a), st(x$b), names(x$b)[2], names(x$a)[1]), indent = 1)
    },
    leverage = {
      y <- data.frame(outcome = v$y, `do()` = v$x, `P(lo)` = fmt_p(v$p_lo),
        `P(hi)` = fmt_p(v$p_hi), RD = fmt_p(v$RD), RR = fmt_rr(v$RR),
        check.names = FALSE)
      print(y, right = FALSE, row.names = FALSE)
      b <- x$best
      wrap(sprintf("Largest |RD|: %s.", paste(sprintf("%s, do(%s) (RD %s)",
        b$y, b$x, fmt_p(b$RD)), collapse = "; ")))
    },
    access_vs_engagement = {
      wrap(sprintf("Adjacent in the network: %s. Strongest bootstrap pair: %s, strength %s against the threshold %s%s.",
        if (length(v$adjacent)) paste(v$adjacent, collapse = ", ") else "none",
        v$top, fmt_p(v$strength), fmt_p(v$threshold),
        if (abs(v$strength - v$threshold) < 0.05) " (within .05 of it)" else ""))
    })
  cat("\n")
  wrap(paste("Identification:", x$identification))
  s <- support_needed(x$support, x$needed)
  if (!is.null(x$needed_note))
    s <- sub("; in the", paste0(" (", x$needed_note, "); in the"), s,
      fixed = TRUE)
  wrap(s)
  invisible(x)
}
