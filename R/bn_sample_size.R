#' Sample-size guidance from the simulation study
#'
#' `bn_sample_size()` looks up what the tutorial's simulation study
#' (P5) found for a network of `p` nodes learned from `n` respondents
#' with the tutorial's pipeline: the highest level supported for weak,
#' moderate and strong effects, the operating characteristics behind
#' it, and the smallest simulated sample size that reaches each level.
#'
#' The levels and their criteria: skeleton, mean true-positive rate
#' (TPR) of adjacencies at least .80 and false-discovery rate (FDR) at
#' most .20; CPDAG, in addition at least .80 of compelled arcs oriented
#' correctly; interventional, in addition 90% interval coverage of the
#' focal risk ratio and at most 5% sign errors. The simulated designs
#' have 7, 10 and 14 nodes and n = 60, 92, 150, 250, 500 and 1000; the
#' lookup is conservative, using the largest simulated n not above `n`
#' and the smallest simulated p not below `p`. Effects are odds ratios
#' of 1.5 (weak), 2.5 (moderate) and 4.5 (strong) per arc.
#'
#' The guidance describes simulated networks, not yours. To check what
#' your own fitted network can recover at your sample size, use
#' [bn_power()].
#'
#' @param n Number of complete cases.
#' @param p Number of nodes.
#' @param effect Effect sizes to report: any of `"weak"`, `"moderate"`,
#'   `"strong"`.
#' @param threshold `"data"` for the data-driven threshold (default) or
#'   `"fixed"` for the threshold .50.
#' @param iss Imaginary sample size of the BDe score; values other than
#'   10 were simulated only for 10 nodes with moderate effects.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return A data frame of class `bn_sample_size`, printed and returned
#'   invisibly, one row per effect: the grid point used, the level at
#'   `n`, TPR, FDR, orientation accuracy, coverage and sign-error rate
#'   there, and the smallest simulated n reaching the skeleton, CPDAG
#'   and interventional levels (`NA` if none up to 1000).
#' @examples
#' bn_sample_size(92, 10)
#' bn_sample_size(250, 7, effect = "strong")
#' @export
bn_sample_size <- function(n, p, effect = c("weak", "moderate", "strong"),
  threshold = c("data", "fixed"), iss = 10, verbose = TRUE) {
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 1)
    stop("`n` must be a positive number.", call. = FALSE)
  if (!is.numeric(p) || length(p) != 1 || is.na(p) || p < 2 || p != round(p))
    stop("`p` must be a whole number of at least 2.", call. = FALSE)
  effect <- match.arg(effect, several.ok = TRUE)
  threshold <- match.arg(threshold)
  rule <- c(data = "dd", fixed = "fixed")[[threshold]]
  s <- support_lookup(n, p, rule = rule, iss = iss)
  s <- s[s$effect %in% effect, , drop = FALSE]
  g <- guidance$table
  p_use <- attr(s, "p_grid")
  rank <- c(none = 0, skeleton = 1, CPDAG = 2, interventional = 3)
  first_n <- function(e, lev) {
    h <- g[g$p == p_use & g$effect == e & g$rule == rule & g$iss == 10, ]
    h <- h[order(h$n), ]
    ok <- rank[h$level] >= rank[[lev]]
    if (any(ok)) h$n[which(ok)[1]] else NA_real_
  }
  at <- function(e, col) {
    if (is.na(attr(s, "n_grid"))) return(NA_real_)
    h <- g[g$p == p_use & g$effect == e & g$rule == rule &
      g$n == attr(s, "n_grid"), ]
    hi <- h[h$iss == iss, ]
    if (!nrow(hi)) hi <- h[h$iss == 10, ]
    hi[[col]]
  }
  out <- data.frame(effect = s$effect, odds_ratio = effect_or[s$effect],
    level = s$level, tpr = s$tpr, fdr = s$fdr,
    orientation = s$orientation,
    coverage = vapply(s$effect, at, numeric(1), col = "focal_cover"),
    sign_error = vapply(s$effect, at, numeric(1), col = "focal_sign_error"),
    n_skeleton = vapply(s$effect, first_n, numeric(1), lev = "skeleton"),
    n_cpdag = vapply(s$effect, first_n, numeric(1), lev = "CPDAG"),
    n_interventional = vapply(s$effect, first_n, numeric(1),
      lev = "interventional"), row.names = NULL)
  out <- structure(out, n = n, p = p, n_grid = attr(s, "n_grid"),
    p_grid = p_use, rule = rule, iss = iss, support = s,
    class = c("bn_sample_size", "data.frame"))
  if (verbose) print(out)
  invisible(out)
}

#' @export
print.bn_sample_size <- function(x, ...) {
  cat(format_support(attr(x, "support")), sep = "\n")
  cat("\n")
  fn <- function(v) ifelse(is.na(v), "not up to 1000", format(v))
  y <- data.frame(effect = x$effect,
    TPR = fmt_p(x$tpr, 2), FDR = fmt_p(x$fdr, 2),
    orient = fmt_p(x$orientation, 2), cover = fmt_p(x$coverage, 2),
    `sign err` = fmt_p(x$sign_error, 2), check.names = FALSE)
  y[is.na(x$tpr), -1] <- ""
  cat(sprintf("At the grid point (n = %s, p = %d):\n",
    if (is.na(attr(x, "n_grid"))) "below 60" else attr(x, "n_grid"),
    attr(x, "p_grid")))
  print(y, right = FALSE, row.names = FALSE)
  cat(sprintf("\nSmallest simulated n reaching each level (p = %d):\n",
    attr(x, "p_grid")))
  z <- data.frame(effect = x$effect, skeleton = fn(x$n_skeleton),
    CPDAG = fn(x$n_cpdag), interventional = fn(x$n_interventional))
  print(z, right = FALSE, row.names = FALSE)
  wrap("These figures describe simulated networks with odds ratios of 1.5, 2.5 and 4.5 per arc, not your network; bn_power() checks what your fitted network can recover at your sample size.")
  invisible(x)
}

#' What a fitted network can recover at a given sample size
#'
#' `bn_power()` treats the fitted network as the truth, draws `K`
#' samples of size `n` from it, reruns the learning pipeline of the fit
#' on each (with `R_inner` bootstrap resamples), and compares what comes
#' back with the fitted network: the true-positive and false-discovery
#' rates of the adjacencies, the share of arcs recovered with their
#' direction, the recovery rate of each arc, and, if an exposure is
#' given, the distribution of the risk ratios against their values in
#' the fitted network (osf/R/08_sample_size.R).
#'
#' This relearns the network `K` times with `R_inner` resamples each,
#' `K * R_inner` structure searches in all, and can take several
#' minutes; a message gives the count before it starts. Replicate i
#' uses the i-th L'Ecuyer-CMRG stream after `seed`, so the result does
#' not depend on `cores`; the caller's generator is restored.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param n Sample size of the simulated samples; by default that of
#'   the fit.
#' @param K Number of simulated samples.
#' @param R_inner Bootstrap resamples in each relearning.
#' @param exposure,outcomes,contrast,levels Optional: an exposure and
#'   outcomes whose risk ratios are recovered, as in [bn_effect()].
#' @param seed A whole number. Required.
#' @param cores Number of cores.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_power`, printed and returned
#'   invisibly: a list with `summary` (TPR, FDR, orientation, share of
#'   samples recovering every arc), `arcs` (recovery of each fitted
#'   arc, as an adjacency and with its direction), `effects` (if an
#'   exposure was given: true risk ratio, median and 95% range over the
#'   samples, share equal to 1, sign errors), `replicates` and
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
#' bn_power(fit, K = 5, R_inner = 10, exposure = "EngLC",
#'   outcomes = "Recognition", seed = 2)
#' }
#' @export
bn_power <- function(fit, n = fit$settings$n, K = 100, R_inner = 100,
  exposure = NULL, outcomes = NULL, contrast = NULL, levels = NULL,
  seed = NULL, cores = 1, verbose = TRUE) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  check_seed(seed, example = 20261229)
  check_R(K)
  check_R(R_inner)
  check_cores(cores)
  if (!is.numeric(n) || length(n) != 1 || n < 2 || n != round(n))
    stop("`n` must be a whole number of at least 2.", call. = FALSE)
  d <- fit$data
  data <- d$data
  s <- fit$settings
  nodes <- names(data)
  if (!is.null(exposure)) {
    check_vars(exposure, nodes, "exposure", single = TRUE)
    if (is.null(outcomes))
      outcomes <- setdiff(utils::tail(d$tiers, 1)[[1]], exposure)
    check_vars(outcomes, nodes, "outcomes")
    contrast <- check_contrast(data, exposure, contrast)
    levels <- outcome_levels(data, outcomes, levels)
    ev_lo <- stats::setNames(list(contrast[[1]]), exposure)
    ev_hi <- stats::setNames(list(contrast[[2]]), exposure)
  }
  if (verbose) message(sprintf("bn_power(): %d samples of %d, each relearned with %d bootstrap resamples (%s structure searches); this can take several minutes.",
    K, n, R_inner, format(K * R_inner, big.mark = ",")))

  args <- learn_args(d, s$score, s$iss, s$prior, s$back)
  p <- length(nodes)
  draws <- with_edubn_seed(seed, {
    st <- get(".Random.seed", envir = globalenv())
    lapply(seq_len(K), function(i) {
      st <<- parallel::nextRNGStream(st)
      assign(".Random.seed", st, envir = globalenv())
      list(sample = bnlearn::rbn(fit$fitted, n = n),
        inner = draw_resamples(n, p, R_inner))
    })
  })
  TA <- bnlearn::arcs(fit$network)
  t_dir <- paste(TA[, 1], "->", TA[, 2])
  t_adj <- pair_key(TA[, 1], TA[, 2])
  one <- function(dr) {
    ds <- dr$sample
    r <- count_unobserved({
      b <- boot_from_draws(dr$inner, ds, s$algorithm, args, s$cpdag, 1)
      thr <- if (s$threshold_rule == "data-driven")
        attr(b$strength, "threshold") else s$threshold
      av <- withCallingHandlers(
        bnlearn::averaged.network(b$strength, threshold = thr),
        warning = function(w)
          if (grepl("introduce cycles", conditionMessage(w)))
            invokeRestart("muffleWarning"))
      ext <- extend_dag(av, d$tiers)
      f <- if (!is.null(exposure)) bnlearn::bn.fit(ext$dag, ds,
        method = "bayes", iss = s$param_iss)
      list(dag = ext$dag, fit = f)
    })
    A <- bnlearn::arcs(r$value$dag)
    adj <- pair_key(A[, 1], A[, 2])
    dir <- paste(A[, 1], "->", A[, 2])
    c(tp = sum(t_adj %in% adj), fp = sum(!adj %in% t_adj),
      oriented = sum(t_dir %in% dir), unobserved = r$unobserved,
      stats::setNames(as.numeric(t_adj %in% adj), paste0("adj.", t_dir)),
      stats::setNames(as.numeric(t_dir %in% dir), paste0("dir.", t_dir)),
      if (!is.null(exposure))
        effect_row(r$value$fit, ev_lo, ev_hi, levels))
  }
  reps <- do.call(rbind, map_cores(draws, one, cores))
  nt <- length(t_adj)
  fdr <- ifelse(reps[, "tp"] + reps[, "fp"] == 0, 0,
    reps[, "fp"] / (reps[, "tp"] + reps[, "fp"]))
  summ <- c(tpr = mean(reps[, "tp"]) / nt, fdr = mean(fdr),
    orientation = mean(reps[, "oriented"]) / nt,
    all_arcs = mean(reps[, "tp"] == nt),
    unobserved = sum(reps[, "unobserved"]))
  arcs <- data.frame(from = TA[, 1], to = TA[, 2],
    adjacency = colMeans(reps[, paste0("adj.", t_dir), drop = FALSE]),
    direction = colMeans(reps[, paste0("dir.", t_dir), drop = FALSE]),
    row.names = NULL)
  effects <- NULL
  if (!is.null(exposure)) {
    truth <- effect_probs(fit$fitted, ev_lo, ev_hi, levels)
    rr_true <- truth$p_hi / truth$p_lo
    effects <- do.call(rbind, lapply(outcomes, function(y) {
      v <- reps[, paste0("RR.", y)]
      q <- pci(v)
      data.frame(outcome = y, level = levels[[y]], RR_true = rr_true[[y]],
        RR_median = q[2], RR_lower = q[1], RR_upper = q[3],
        RR_one = mean(abs(v - 1) < 1e-9),
        sign_error = if (abs(rr_true[[y]] - 1) < 1e-9) NA_real_ else
          mean(sign(v - 1) == -sign(rr_true[[y]] - 1)), row.names = NULL)
    }))
  }
  out <- structure(list(summary = summ, arcs = arcs, effects = effects,
    replicates = reps,
    settings = list(n = n, K = K, R_inner = R_inner, seed = seed,
      rng_kind = edubn_rng, exposure = exposure, contrast = contrast,
      fit_arcs = nt, n_fit = s$n)), class = "bn_power")
  if (verbose) print(out)
  invisible(out)
}

#' @export
print.bn_power <- function(x, ...) {
  st <- x$settings
  sm <- x$summary
  cr <- guidance$criteria
  wrap(sprintf("edubn self-check: %d samples of %d drawn from the fitted network (%d arcs) and relearned with %d bootstrap resamples each (seed %s, RNG %s).",
    st$K, st$n, st$fit_arcs, st$R_inner, format(st$seed),
    paste(st$rng_kind, collapse = "/")))
  mark <- function(ok) if (ok) "meets" else "misses"
  wrap(sprintf("Adjacencies: TPR %s (%s the .80 criterion), FDR %s (%s the .20 criterion). Arcs recovered with their direction: %s of the fitted arcs. Samples recovering every fitted arc: %s.",
    fmt_p(sm[["tpr"]]), mark(sm[["tpr"]] >= cr[["tpr"]]), fmt_p(sm[["fdr"]]),
    mark(sm[["fdr"]] <= cr[["fdr"]]), fmt_p(sm[["orientation"]]),
    sprintf("%.0f%%", 100 * sm[["all_arcs"]])))
  a <- x$arcs[order(x$arcs$adjacency), , drop = FALSE]
  low <- a[a$adjacency < 0.5, , drop = FALSE]
  if (nrow(low))
    wrap(sprintf("Fitted arcs recovered as adjacencies in fewer than half of the samples: %s.",
      paste(sprintf("%s -> %s (%s)", low$from, low$to, fmt_p(low$adjacency)),
        collapse = ", ")))
  if (!is.null(x$effects)) {
    e <- x$effects
    cat("\n")
    y <- data.frame(outcome = paste0(e$outcome, " = ", e$level),
      `RR (fit)` = fmt_rr(e$RR_true), median = fmt_rr(e$RR_median),
      `95% of samples` = sprintf("%s to %s", fmt_rr(e$RR_lower),
        fmt_rr(e$RR_upper)),
      `RR = 1` = sprintf("%.0f%%", 100 * e$RR_one),
      `wrong sign` = ifelse(is.na(e$sign_error), "",
        sprintf("%.0f%%", 100 * e$sign_error)), check.names = FALSE)
    print(y, right = FALSE, row.names = FALSE)
    wrap(sprintf("(Risk ratios of do(%s = %s) against do(%s = %s); RR = 1: samples whose relearned network has no directed path.)",
      st$exposure, st$contrast[2], st$exposure, st$contrast[1]), indent = 1)
  }
  if (sm[["unobserved"]] > 0)
    wrap(sprintf("In %d sample(s) a level of some variable did not occur; the Dirichlet prior filled those cells.",
      sm[["unobserved"]]))
  wrap("The fitted network stands in for the truth here, so these rates describe how well a network like yours is recovered at this n, not how close your network is to the truth.")
  invisible(x)
}
