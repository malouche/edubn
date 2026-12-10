#' Learn a tiered Bayesian network by bootstrap averaging
#'
#' `bn_learn()` runs the tutorial's structure-learning pipeline: the
#' structure is relearned in each of `R` bootstrap resamples (tabu
#' search with the BDe score and the tier prior), arcs are kept when
#' their bootstrap strength exceeds the threshold, the averaged network
#' is extended to a DAG, and its parameters are estimated with a
#' Bayesian (Dirichlet) prior.
#'
#' Without being asked, it prints what a reader needs to judge the
#' network: the sample-size support for this n and number of nodes,
#' the pairs whose strength lies within .05 of the threshold, arcs
#' dropped by cycle avoidance, how the averaged network was extended to
#' a DAG, within-tier arcs whose direction is not identified, parent
#' configurations with no or few cases, and every setting used.
#'
#' The random-number generator is set to L'Ecuyer-CMRG (with Inversion
#' and Rejection) for the bootstrap only; the caller's generator kind
#' and state are restored on exit. The resamples are drawn in the main
#' process, so the result does not depend on `cores`.
#'
#' @param d A `bn_data` object from [bn_data()].
#' @param algorithm Score-based search: `"tabu"` (default) or `"hc"`
#'   (hill climbing).
#' @param score `"bde"` (default) or `"bic"`.
#' @param iss Imaginary sample size of the BDe score (ignored for BIC).
#' @param R Number of bootstrap resamples.
#' @param threshold `"data"` for the data-driven threshold of bnlearn
#'   (default), or a number between 0 and 1. Arcs need a strength
#'   strictly above it.
#' @param prior `"hard"` (default): the tier blacklist, no arc into an
#'   earlier tier, with strengths computed on CPDAGs. `"soft"`: arcs
#'   into the first tier stay forbidden and other backward arcs get
#'   prior probability `back` (Castelo-Siebes prior), with strengths
#'   computed on DAGs.
#' @param back Prior probability of a backward arc under the soft
#'   prior.
#' @param param_iss Imaginary sample size of the Dirichlet prior used
#'   to estimate the conditional probability tables.
#' @param cores Number of cores for the bootstrap.
#' @param seed A whole number. Required, so that the bootstrap can be
#'   reproduced.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_fit`, returned invisibly after the
#'   report is printed, with elements `network` (the DAG, class `bn`),
#'   `averaged` (the averaged network before extension), `fitted` (the
#'   `bn.fit` object), `strength` (bootstrap strengths and direction
#'   probabilities, class `bn.strength`), `threshold`, the diagnostics
#'   `near`, `at_threshold`, `dropped`, `extension`, `orientation`,
#'   `sparse`, `support`, `resample_arcs`, the input `data` and the
#'   `settings`.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' summary(fit)
#' }
#' @export
bn_learn <- function(d, algorithm = c("tabu", "hc"),
  score = c("bde", "bic"), iss = 10, R = 500, threshold = "data",
  prior = c("hard", "soft"), back = 0.05, param_iss = 10, cores = 1,
  seed, verbose = TRUE) {
  if (!inherits(d, "bn_data"))
    stop("`d` must come from bn_data(), which checks the variables and ",
      "builds the tier blacklist.", call. = FALSE)
  if (missing(seed)) seed <- NULL
  check_seed(seed)
  algorithm <- match.arg(algorithm)
  score <- match.arg(score)
  prior <- match.arg(prior)
  check_R(R)
  check_threshold(threshold)
  check_cores(cores)
  if (score == "bde" && (!is.numeric(iss) || iss <= 0))
    stop("`iss` must be a positive number.", call. = FALSE)
  if (prior == "soft" && score != "bde")
    stop("The soft tier prior is a prior over graphs and needs a ",
      "Bayesian score: use score = \"bde\" or prior = \"hard\".",
      call. = FALSE)

  data <- d$data
  nodes <- names(data)
  args <- learn_args(d, score, iss, prior, back)
  cpdag <- prior == "hard"

  boot <- boot_learn(data, algorithm, args, cpdag, R, seed, cores)
  nets <- boot$nets
  bs <- boot$strength
  thr <- if (identical(threshold, "data")) attr(bs, "threshold") else
    threshold

  # Averaged network; cycle-avoidance warnings are recorded below.
  av <- withCallingHandlers(bnlearn::averaged.network(bs, threshold = thr),
    warning = function(w)
      if (grepl("introduce cycles", conditionMessage(w)))
        invokeRestart("muffleWarning"))
  ext <- extend_dag(av, d$tiers)
  fit <- bnlearn::bn.fit(ext$dag, data, method = "bayes", iss = param_iss)

  out <- structure(list(
    network = ext$dag, averaged = av, fitted = fit, strength = bs,
    threshold = thr,
    near = near_threshold(bs, thr),
    at_threshold = at_threshold(bs, thr),
    dropped = dropped_arcs(bs, thr, av),
    extension = ext[c("ok", "repaired")],
    orientation = orientation(ext$dag, bs, d$tier_of),
    sparse = sparse_cells(ext$dag, data),
    support = support_lookup(nrow(data), length(nodes),
      rule = if (identical(threshold, 0.5)) "fixed" else "dd",
      iss = if (score == "bde") iss else 10),
    resample_arcs = vapply(nets, bnlearn::narcs, numeric(1)),
    data = d,
    settings = list(algorithm = algorithm, score = score,
      iss = if (score == "bde") iss else NA, R = R,
      threshold_rule = if (identical(threshold, "data")) "data-driven" else "fixed",
      threshold = thr, prior = prior,
      back = if (prior == "soft") back else NA, cpdag = cpdag,
      param_method = "bayes", param_iss = param_iss, seed = seed,
      rng_kind = edubn_rng, cores = as.integer(cores),
      bnlearn = as.character(utils::packageVersion("bnlearn")),
      n = nrow(data), nodes = length(nodes))),
    class = "bn_fit")
  if (verbose) print(out)
  invisible(out)
}

# Arguments of the structure-learning call: blacklist (and soft
# prior), score and iss.
learn_args <- function(d, score, iss, prior, back) {
  args <- if (prior == "hard") list(blacklist = d$blacklist) else {
    sp <- soft_prior(d$tiers, names(d$data), back = back)
    list(blacklist = sp$blacklist, prior = "cs", beta = sp$beta)
  }
  args$score <- score
  if (score == "bde") args$iss <- iss
  args
}

# Bootstrap: resample rows and shuffle columns exactly as
# bnlearn::boot.strength() does, under L'Ecuyer-CMRG, restoring
# the caller's generator afterwards. Returns the resample networks
# and their strengths.
boot_learn <- function(data, algorithm, args, cpdag, R, seed, cores) {
  draws <- withr::with_seed(seed, draw_resamples(nrow(data), ncol(data),
    R), .rng_kind = edubn_rng[1], .rng_normal_kind = edubn_rng[2],
    .rng_sample_kind = edubn_rng[3])
  boot_from_draws(draws, data, algorithm, args, cpdag, cores)
}

# Row and column draws of boot.strength(), from the current
# generator.
draw_resamples <- function(n, p, R)
  lapply(seq_len(R), function(r)
    list(rows = sample(n, n, replace = TRUE), cols = sample(p, p)))

# Networks and strengths for given draws.
boot_from_draws <- function(draws, data, algorithm, args, cpdag, cores) {
  nets <- learn_resamples(draws, data, algorithm, args, cpdag,
    as.integer(cores))
  list(nets = nets,
    conflicts = vapply(nets, function(n) attr(n, "conflicts"), integer(1)),
    strength = bnlearn::custom.strength(nets, nodes = names(data),
      cpdag = FALSE))
}

edubn_rng <- c("L'Ecuyer-CMRG", "Inversion", "Rejection")

# Learn one network per resample. The learning itself draws no
# random numbers, so cores only changes the speed.
learn_resamples <- function(draws, data, algorithm, args, cpdag, cores) {
  one <- function(dr) {
    # PC-stable warns once per conflicting v-structure; count them.
    conflicts <- 0L
    net <- withCallingHandlers(
      do.call(utils::getFromNamespace(algorithm, "bnlearn"),
        c(list(x = data[dr$rows, dr$cols, drop = FALSE]), args)),
      warning = function(w) if (grepl("^vstructure .* is not applicable",
        conditionMessage(w))) {
        conflicts <<- conflicts + 1L
        invokeRestart("muffleWarning")
      })
    if (cpdag) net <- bnlearn::cpdag(net, wlbl = TRUE)
    attr(net, "conflicts") <- conflicts
    net
  }
  if (cores <= 1) return(lapply(draws, one))
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    return(parallel::parLapply(cl, draws, one))
  }
  nets <- parallel::mclapply(draws, one, mc.cores = cores,
    mc.set.seed = FALSE)
  failed <- vapply(nets, inherits, logical(1), what = "try-error")
  if (any(failed))
    stop("Structure learning failed in ", sum(failed),
      " resample(s): ", as.character(nets[[which(failed)[1]]]),
      call. = FALSE)
  nets
}

# Extend the averaged network to a DAG. If cextend() fails,
# orient the remaining undirected arcs by tier order (within a
# tier, by the order the tier lists its variables).
extend_dag <- function(av, tiers) {
  dag <- tryCatch(bnlearn::cextend(av), error = function(e) NULL)
  if (!is.null(dag))
    return(list(dag = dag, ok = TRUE, repaired = character(0)))
  und <- bnlearn::undirected.arcs(av)
  und <- und[und[, 1] < und[, 2], , drop = FALSE]
  dag <- bnlearn::pdag2dag(av, ordering = unlist(tiers, use.names = FALSE))
  A <- bnlearn::arcs(dag)
  key <- paste(pmin(A[, 1], A[, 2]), pmax(A[, 1], A[, 2]))
  rep <- A[key %in% paste(und[, 1], und[, 2]), , drop = FALSE]
  list(dag = dag, ok = FALSE,
    repaired = paste(rep[, 1], "->", rep[, 2]))
}

pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b))

# Pairs whose strength is within `band` of the threshold.
near_threshold <- function(bs, thr, band = 0.05) {
  s <- as.data.frame(bs)
  s <- s[abs(s$strength - thr) < band, , drop = FALSE]
  s <- s[!duplicated(pair_key(s$from, s$to)), , drop = FALSE]
  s <- s[order(-s$strength), , drop = FALSE]
  if (!nrow(s))
    return(data.frame(pair = character(0), strength = numeric(0)))
  data.frame(pair = paste(s$from, "-", s$to), strength = s$strength,
    row.names = NULL)
}

# Pairs exactly at the threshold: dropped, as the inequality is
# strict.
at_threshold <- function(bs, thr) {
  s <- as.data.frame(bs)
  s <- s[abs(s$strength - thr) < 1e-12, , drop = FALSE]
  s <- s[!duplicated(pair_key(s$from, s$to)), , drop = FALSE]
  if (!nrow(s)) return(character(0))
  paste(s$from, "-", s$to)
}

# Arcs above the threshold that averaged.network() left out to
# avoid a cycle (03_structure.R).
dropped_arcs <- function(bs, thr, av) {
  s <- as.data.frame(bs)
  A <- bnlearn::arcs(av)
  up <- s[s$strength > thr & s$direction >= 0.5, , drop = FALSE]
  dr <- up[!pair_key(up$from, up$to) %in% pair_key(A[, 1], A[, 2]), ,
    drop = FALSE]
  dr <- dr[!duplicated(pair_key(dr$from, dr$to)), , drop = FALSE]
  data.frame(from = dr$from, to = dr$to, strength = dr$strength,
    direction = dr$direction, row.names = NULL)
}

# Bootstrap direction probability of every arc inside a tier.
orientation <- function(dag, bs, t_of) {
  A <- bnlearn::arcs(dag)
  win <- t_of[A[, 1]] == t_of[A[, 2]]
  A <- A[win, , drop = FALSE]
  dir <- vapply(seq_len(nrow(A)), function(i)
    bs$direction[bs$from == A[i, 1] & bs$to == A[i, 2]], numeric(1))
  data.frame(from = A[, 1], to = A[, 2], direction = dir,
    identified = !(dir >= 0.4 & dir <= 0.6), row.names = NULL)
}

# Rows behind each parent configuration of every node
# (01_data.R): configurations, empty ones, ones with 1-4 rows.
sparse_cells <- function(dag, data) {
  cfg <- function(v) {
    pa <- bnlearn::parents(dag, v)
    nq <- if (length(pa)) as.vector(table(data[pa])) else nrow(data)
    c(configs = length(nq), empty = sum(nq == 0),
      n1to4 = sum(nq >= 1 & nq <= 4))
  }
  t(vapply(names(data), cfg, numeric(3)))
}

wrap <- function(x, indent = 2)
  cat(strwrap(x, width = 80, exdent = indent), sep = "\n")

#' @export
print.bn_fit <- function(x, ...) {
  s <- x$settings
  cat(sprintf("edubn network: %d arcs among %d nodes (n = %d)\n",
    bnlearn::narcs(x$network), s$nodes, s$n))
  alg <- c(tabu = "tabu search", hc = "hill climbing")[[s$algorithm]]
  sc <- if (s$score == "bde") sprintf("BDe score (iss %s)", format(s$iss)) else
    "BIC score"
  pr <- if (s$prior == "hard")
    sprintf("hard tier blacklist (%d arcs), strengths on CPDAGs",
      nrow(x$data$blacklist)) else
    sprintf("soft tier prior (backward arc prior %s), strengths on DAGs",
      fmt_p(s$back, 2))
  wrap(sprintf("Settings: %s, %s, %d bootstrap resamples with the structure relearned in each, %s threshold %s, %s; parameters: Bayesian, iss %s; seed %s, RNG %s; bnlearn %s.",
    alg, sc, s$R, s$threshold_rule, fmt_p(s$threshold), pr,
    format(s$param_iss), format(s$seed), paste(s$rng_kind, collapse = "/"),
    s$bnlearn))
  cat(format_support(x$support), sep = "\n")

  mc_se <- sqrt(x$threshold * (1 - x$threshold) / s$R)
  if (nrow(x$near)) {
    wrap(sprintf("Threshold: %d pair(s) within .05 of %s (Monte Carlo SE at the threshold %s); their inclusion could change with another seed: %s.",
      nrow(x$near), fmt_p(x$threshold), fmt_p(mc_se),
      paste(sprintf("%s (%s)", x$near$pair, fmt_p(x$near$strength)),
        collapse = ", ")))
  } else wrap(sprintf("Threshold: no pair within .05 of %s.",
    fmt_p(x$threshold)))
  if (length(x$at_threshold))
    wrap(sprintf("  Exactly at the threshold, so dropped (the inequality is strict): %s.",
      paste(x$at_threshold, collapse = ", ")))

  if (nrow(x$dropped)) {
    wrap(sprintf("Cycle avoidance: %d arc(s) above the threshold left out because they would close a cycle: %s.",
      nrow(x$dropped), paste(sprintf("%s -> %s (strength %s, direction %s)",
        x$dropped$from, x$dropped$to, fmt_p(x$dropped$strength),
        fmt_p(x$dropped$direction)), collapse = ", ")))
  } else cat("Cycle avoidance: no arc above the threshold was left out.\n")

  if (x$extension$ok) {
    cat("Extension to a DAG: cextend() succeeded, no repair needed.\n")
  } else wrap(sprintf("Extension to a DAG: cextend() failed; %d undirected arc(s) oriented by tier order with pdag2dag(): %s.",
    length(x$extension$repaired), paste(x$extension$repaired,
      collapse = ", ")))

  o <- x$orientation[!x$orientation$identified, , drop = FALSE]
  if (nrow(o)) {
    wrap(sprintf("Orientation: %d within-tier arc(s) with direction probability between .4 and .6, so not identified: %s.",
      nrow(o), paste(sprintf("%s -> %s (%s)", o$from, o$to,
        fmt_p(o$direction)), collapse = ", ")))
  } else cat("Orientation: every within-tier arc has direction probability outside .4 to .6.\n")

  sp <- x$sparse[x$sparse[, "empty"] > 0 | x$sparse[, "n1to4"] > 0, ,
    drop = FALSE]
  if (nrow(sp)) {
    wrap(sprintf("Sparse CPTs (parent configurations with 0 or 1-4 cases; the prior fills them): %s.",
      paste(sprintf("%s %d empty and %d with 1-4 of %d", rownames(sp),
        sp[, "empty"], sp[, "n1to4"], sp[, "configs"]), collapse = "; ")))
  } else cat("Sparse CPTs: every parent configuration has at least 5 cases.\n")
  invisible(x)
}

#' Summarise a learned network
#'
#' The arc table of a [bn_learn()] result: every arc of the DAG with
#' its bootstrap strength, its direction probability, whether it lies
#' inside a tier, and whether its strength is within .05 of the
#' threshold.
#'
#' @param object A `bn_fit` object.
#' @param ... Not used.
#' @return A data frame of class `summary.bn_fit`.
#' @export
summary.bn_fit <- function(object, ...) {
  A <- bnlearn::arcs(object$network)
  bs <- object$strength
  get <- function(col) vapply(seq_len(nrow(A)), function(i)
    bs[[col]][bs$from == A[i, 1] & bs$to == A[i, 2]], numeric(1))
  t_of <- object$data$tier_of
  st <- get("strength")
  out <- data.frame(from = A[, 1], to = A[, 2], strength = st,
    direction = get("direction"),
    tiers = ifelse(t_of[A[, 1]] == t_of[A[, 2]], "within", "between"),
    near_threshold = abs(st - object$threshold) < 0.05,
    row.names = NULL)
  out <- out[order(-out$strength), , drop = FALSE]
  rownames(out) <- NULL
  structure(out, threshold = object$threshold,
    resample_arcs = object$resample_arcs, class = c("summary.bn_fit",
      "data.frame"))
}

#' @export
print.summary.bn_fit <- function(x, ...) {
  ra <- attr(x, "resample_arcs")
  cat(sprintf("%d arcs, threshold %s; resample networks have a median of %s arcs (range %s to %s)\n",
    nrow(x), fmt_p(attr(x, "threshold")), format(stats::median(ra)),
    min(ra), max(ra)))
  y <- as.data.frame(x)
  y$strength <- fmt_p(y$strength)
  y$direction <- fmt_p(y$direction)
  y$near_threshold <- ifelse(y$near_threshold, "yes", "")
  print(y, right = FALSE, row.names = FALSE)
  invisible(x)
}

#' Plot a learned network
#'
#' Draws the DAG of a [bn_learn()] result with bnlearn's base-graphics
#' plot method. Use `summary()` for the strengths behind each arc.
#'
#' @param x A `bn_fit` object.
#' @param ... Passed to bnlearn's plot method for `bn` objects.
#' @return `x`, invisibly.
#' @export
plot.bn_fit <- function(x, ...) {
  plot(x$network, ...)
  invisible(x)
}
