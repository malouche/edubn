#' Interventional effect of one variable on outcomes
#'
#' `bn_effect()` computes the probability of each outcome level under
#' `do(exposure = lo)` and `do(exposure = hi)`, exactly, by variable
#' elimination on the mutilated network (a junction tree compiled with
#' gRain), and from them the risk difference and the risk ratio. Beside
#' each it gives the same contrast by ordinary conditioning, which
#' differs from do() when the exposure has parents, and the E-value of
#' the risk ratio.
#'
#' Three intervals are available, as in the tutorial
#' (osf/R/07_uncertainty.R). All are percentile intervals, drawn on
#' L'Ecuyer-CMRG streams in the main process, so the result does not
#' depend on `cores`; the caller's generator is restored.
#'
#' * `"fixed"` (method (a)): `B` samples of size n are drawn from the
#'   fitted network and the parameters re-estimated on each, with the
#'   structure held fixed. It ignores uncertainty about the structure:
#'   with no directed path from the exposure to an outcome, the risk
#'   ratio is 1 in every sample. Default `B = 500`.
#' * `"pipeline"` (method (b), or (c) when the fit used the soft tier
#'   prior): the rows are resampled and the whole pipeline is rerun on
#'   each resample, bootstrap averaging with `control$R_inner` inner
#'   resamples included. A resample of n rows holds only about 63% of
#'   distinct rows; the duplicates look like strong evidence to the
#'   score, so the resample networks are denser than the fit and this
#'   interval is overconfident about structure. Default `B = 200`.
#' * `"bma"` (method (d)): DAGs are sampled from their posterior by
#'   partition MCMC (BiDAG package) with the fit's BDe score and the
#'   tier blacklist, `B` DAGs are taken evenly from the pooled chains,
#'   and parameters are drawn from their Dirichlet posterior given each.
#'   This is the preferred measure of structural uncertainty. Chain k
#'   uses seed `seed + k - 1` and the parameter draws `seed + chains`.
#'   The gamma variates are drawn on the log scale, so the draws differ
#'   slightly from the tutorial's. Default `B = 1000`.
#'
#' The effects are effects only under causal sufficiency (no unmeasured
#' common cause of the exposure and an outcome, or of two variables on a
#' path between them) and the stated tier order, and only as well as the
#' structure was learned. The E-value (VanderWeele and Ding, 2017) is
#' the smallest risk ratio that an unmeasured confounder would need with
#' both the exposure and the outcome to move the estimate to 1; for the
#' interval it is computed at the limit nearer 1, and is 1 when the
#' interval contains 1.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param exposure Name of the variable set by do().
#' @param outcomes Names of the outcome variables; by default the
#'   variables of the last tier.
#' @param contrast Two levels of `exposure`, `c(lo, hi)`; by default its
#'   first and last levels. Effects are `hi` against `lo`.
#' @param levels Outcome levels whose probability is reported: a named
#'   character vector, one per outcome; by default the last level of
#'   each outcome.
#' @param interval `"fixed"`, `"pipeline"`, `"bma"` (see Details) or
#'   `"none"`.
#' @param B Number of replicates: parametric samples, pipeline
#'   resamples or posterior draws. By default 500, 200 or 1000.
#' @param control Settings of the pipeline and BMA intervals, a list
#'   with any of `R_inner` (inner bootstrap resamples, default 100),
#'   `iterations` (MCMC iterations per chain, default 1e5), `stepsave`
#'   (keep every `stepsave`-th DAG, default 50), `chains` (default 2) and
#'   `burnin` (share of each chain discarded, default 0.2).
#' @param conf Coverage of the percentile interval.
#' @param seed A whole number; required for the interval.
#' @param cores Number of cores for the replicates (and the chains).
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_effect`, printed and returned
#'   invisibly: a data frame with one row per outcome (`outcome`,
#'   `level`, `p_lo`, `p_hi`, `RD`, `RR`, the conditional `p_lo_cond`,
#'   `p_hi_cond`, `RD_cond`, the number of directed `paths` from the
#'   exposure, the interval limits `RD_lower`, `RD_upper`, `RR_lower`,
#'   `RR_median`, `RR_upper`, `RR_one` (share of replicates with a risk
#'   ratio of 1, that is no directed path), `E_value` and `E_value_ci`),
#'   with the replicates in attribute `replicates` and the diagnostics of
#'   the interval in attribute `diagnostics`.
#' @references VanderWeele, T. J. and Ding, P. (2017). Sensitivity
#'   analysis in observational research: introducing the E-value.
#'   *Annals of Internal Medicine*, 167(4), 268-274.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' bn_effect(fit, "EngLC", c("ErrorDetect", "Recognition"), B = 100,
#'   seed = 2)
#' }
#' @export
bn_effect <- function(fit, exposure, outcomes = NULL, contrast = NULL,
  levels = NULL, interval = c("fixed", "pipeline", "bma", "none"),
  B = NULL, conf = 0.95, seed = NULL, cores = 1, control = list(), verbose = TRUE) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  interval <- match.arg(interval)
  ctrl <- effect_control(control)
  if (is.null(B)) B <- c(fixed = 500, pipeline = 200, bma = 1000,
    none = NA)[[interval]]
  data <- fit$data$data
  check_vars(exposure, names(data), "exposure", single = TRUE)
  if (is.null(outcomes)) outcomes <- setdiff(utils::tail(fit$data$tiers,
    1)[[1]], exposure)
  check_vars(outcomes, names(data), "outcomes")
  if (exposure %in% outcomes)
    stop("The exposure cannot also be an outcome.", call. = FALSE)
  contrast <- check_contrast(data, exposure, contrast)
  levels <- outcome_levels(data, outcomes, levels)
  if (interval != "none") {
    check_seed(seed, example = c(fixed = 20261223, pipeline = 20261224,
      bma = 20261225)[[interval]])
    check_R(B)
    check_cores(cores)
    if (!is.numeric(conf) || length(conf) != 1 || conf <= 0 || conf >= 1)
      stop("`conf` must be between 0 and 1.", call. = FALSE)
  }

  fitted <- fit$fitted
  dag <- fit$network
  ev_lo <- stats::setNames(list(contrast[[1]]), exposure)
  ev_hi <- stats::setNames(list(contrast[[2]]), exposure)
  est <- effect_probs(fitted, ev_lo, ev_hi, levels)
  c_lo <- cond_probs(fitted, ev_lo, levels)
  c_hi <- cond_probs(fitted, ev_hi, levels)
  out <- data.frame(outcome = outcomes, level = unname(levels[outcomes]),
    p_lo = est$p_lo, p_hi = est$p_hi, RD = est$p_hi - est$p_lo,
    RR = est$p_hi / est$p_lo, p_lo_cond = c_lo, p_hi_cond = c_hi,
    RD_cond = c_hi - c_lo,
    paths = vapply(outcomes, function(y) n_paths(dag, exposure, y),
      numeric(1)), row.names = NULL, stringsAsFactors = FALSE)
  reps <- NULL
  diag <- list()
  if (interval != "none") {
    iv <- switch(interval,
      fixed = interval_fixed(fit, ev_lo, ev_hi, levels, B, seed, cores),
      pipeline = interval_pipeline(fit, ev_lo, ev_hi, levels, B,
        ctrl$R_inner, seed, cores),
      bma = interval_bma(fit, ev_lo, ev_hi, levels, B, ctrl$iterations,
        ctrl$stepsave, ctrl$chains, ctrl$burnin, seed, cores))
    reps <- iv$reps
    diag <- iv$diag
    a <- (1 - conf) / 2
    q <- function(v) pci(v, c(a, 0.5, 1 - a))
    rd <- vapply(outcomes, function(y) q(reps[, paste0("RD.", y)]),
      numeric(3))
    rr <- vapply(outcomes, function(y) q(reps[, paste0("RR.", y)]),
      numeric(3))
    out$RD_lower <- rd[1, ]
    out$RD_upper <- rd[3, ]
    out$RR_lower <- rr[1, ]
    out$RR_median <- rr[2, ]
    out$RR_upper <- rr[3, ]
    out$RR_one <- vapply(outcomes, function(y)
      mean(abs(reps[, paste0("RR.", y)] - 1) < 1e-9), numeric(1))
  } else {
    out[c("RD_lower", "RD_upper", "RR_lower", "RR_median",
      "RR_upper", "RR_one")] <- NA_real_
  }
  out$E_value <- e_value(out$RR)
  out$E_value_ci <- e_value_ci(out$RR, out$RR_lower, out$RR_upper)
  out <- structure(out, exposure = exposure, contrast = contrast,
    root = !length(bnlearn::parents(dag, exposure)),
    interval = interval, B = B, conf = conf, seed = seed,
    rng_kind = edubn_rng, n = nrow(data), nodes = ncol(data),
    support = fit$support, param_iss = fit$settings$param_iss,
    replicates = reps, diagnostics = diag, control = ctrl,
    fit_arcs = bnlearn::arcs(dag), class = c("bn_effect", "data.frame"))
  if (verbose) print(out)
  invisible(out)
}

effect_control <- function(control) {
  def <- list(R_inner = 100, iterations = 1e5, stepsave = 50, chains = 2,
    burnin = 0.2)
  if (!is.list(control) || (length(control) && is.null(names(control))))
    stop("`control` must be a named list.", call. = FALSE)
  bad <- setdiff(names(control), names(def))
  if (length(bad))
    stop("Unknown `control` setting(s): ", paste(bad, collapse = ", "),
      ". Use: ", paste(names(def), collapse = ", "), ".", call. = FALSE)
  out <- utils::modifyList(def, control)
  whole <- c("R_inner", "iterations", "stepsave", "chains")
  for (k in whole) if (!is.numeric(out[[k]]) || length(out[[k]]) != 1 ||
    out[[k]] < 1 || out[[k]] != round(out[[k]]))
    stop("control$", k, " must be a whole number of at least 1.",
      call. = FALSE)
  if (out$R_inner < 2)
    stop("control$R_inner must be at least 2.", call. = FALSE)
  if (!is.numeric(out$burnin) || out$burnin < 0 || out$burnin >= 1)
    stop("control$burnin must be in [0, 1).", call. = FALSE)
  out
}

# Exact P(y = level | do(ev)) for several outcomes: one junction
# tree per intervention.
do_probs <- function(fitted, ev, levels) {
  g <- compiled_grain(bnlearn::mutilated(fitted, evidence = ev))
  p <- query_grain(g, nodes = names(levels))
  vapply(names(levels), function(y) unname(p[[y]][[levels[[y]]]]),
    numeric(1))
}

effect_probs <- function(fitted, ev_lo, ev_hi, levels)
  list(p_lo = do_probs(fitted, ev_lo, levels),
    p_hi = do_probs(fitted, ev_hi, levels))

# Exact P(y = level | ev) by conditioning, several outcomes.
cond_probs <- function(fitted, ev, levels) {
  g <- grain_guard(gRain::setEvidence(compiled_grain(fitted),
    nodes = names(ev), states = unlist(ev, use.names = FALSE)))
  p <- query_grain(g, nodes = names(levels))
  vapply(names(levels), function(y) unname(p[[y]][[levels[[y]]]]),
    numeric(1))
}

# Percentile interval over finite values (07_uncertainty.R).
pci <- function(x, probs = c(0.025, 0.5, 0.975))
  stats::quantile(x[is.finite(x)], probs, names = FALSE)

# E-value of a risk ratio (VanderWeele and Ding, 2017).
e_value <- function(rr) {
  r <- ifelse(rr < 1, 1 / rr, rr)
  r + sqrt(r * (r - 1))
}

# E-value at the interval limit nearer 1; 1 if the interval
# contains 1.
e_value_ci <- function(rr, lower, upper) {
  lim <- ifelse(rr >= 1, lower, upper)
  out <- e_value(lim)
  out[(lower <= 1 & upper >= 1) %in% TRUE] <- 1
  out
}

# lapply over cores without random numbers.
map_cores <- function(x, f, cores) {
  cores <- as.integer(cores)
  if (cores <= 1) return(lapply(x, f))
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    return(parallel::parLapply(cl, x, f))
  }
  res <- parallel::mclapply(x, f, mc.cores = cores, mc.set.seed = FALSE)
  bad <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]), call. = FALSE)
  res
}

check_vars <- function(v, nodes, what, single = FALSE) {
  if (!is.character(v) || !length(v) || (single && length(v) != 1))
    stop("`", what, "` must be ", if (single) "one variable name" else
      "variable names", ".", call. = FALSE)
  bad <- setdiff(v, nodes)
  if (length(bad))
    stop("Not variables of the network: ", paste(bad, collapse = ", "),
      ".", call. = FALSE)
  if (anyDuplicated(v))
    stop("`", what, "` names a variable twice.", call. = FALSE)
  invisible(v)
}

# Two levels of x, c(lo, hi); first and last by default.
check_contrast <- function(data, x, contrast) {
  lv <- levels(data[[x]])
  if (is.null(contrast)) return(c(lv[1], lv[length(lv)]))
  if (!is.character(contrast) || length(contrast) != 2 ||
    !all(contrast %in% lv) || contrast[1] == contrast[2])
    stop("The contrast for ", x, " must be two different levels of it, ",
      "c(lo, hi), from: ", paste(lv, collapse = ", "), ".", call. = FALSE)
  contrast
}

# Outcome levels as a named vector; last level by default.
outcome_levels <- function(data, outcomes, levels) {
  out <- vapply(outcomes, function(y) {
    lv <- levels(data[[y]])
    if (!is.null(levels) && !is.null(levels[[y]])) {
      if (!levels[[y]] %in% lv)
        stop("\"", levels[[y]], "\" is not a level of ", y, " (",
          paste(lv, collapse = ", "), ").", call. = FALSE)
      levels[[y]]
    } else lv[length(lv)]
  }, character(1))
  if (!is.null(levels)) {
    extra <- setdiff(names(levels), outcomes)
    if (length(extra))
      stop("`levels` names variables that are not outcomes: ",
        paste(extra, collapse = ", "), ".", call. = FALSE)
  }
  out
}

fmt_rr <- function(x) ifelse(is.na(x), "", formatC(x, format = "f",
  digits = 2))

# Sentence on the simulated support for a needed level.
support_needed <- function(support, needed) {
  rank <- c(none = 0, skeleton = 1, CPDAG = 2, interventional = 3)
  ok <- rank[support$level] >= rank[[needed]]
  what <- c(skeleton = "adjacencies (skeleton level)",
    CPDAG = "directions (CPDAG level)",
    interventional = "effect sizes (interventional level)")[[needed]]
  reach <- if (all(ok)) "reached for weak, moderate and strong effects" else
    if (!any(ok)) "not reached for weak, moderate or strong effects" else
    sprintf("reached for %s effects only", paste(support$effect[ok],
      collapse = " and "))
  sprintf("Support: this needs %s; in the simulation for n = %d and %d nodes it is %s.",
    what, attr(support, "n"), attr(support, "p"), reach)
}

#' @export
print.bn_effect <- function(x, ...) {
  ct <- attr(x, "contrast")
  ex <- attr(x, "exposure")
  method <- attr(x, "interval")
  iv <- method != "none"
  dg <- attr(x, "diagnostics")
  cl <- attr(x, "control")
  rng <- sprintf("seed %s, RNG %s", format(attr(x, "seed")),
    paste(attr(x, "rng_kind"), collapse = "/"))
  wrap(sprintf("edubn effect of do(%s): %s against %s (n = %d).",
    ex, ct[2], ct[1], attr(x, "n")))
  desc <- switch(method,
    none = "",
    fixed = sprintf(" Interval: parametric bootstrap with the structure fixed, %d samples of %d refitted with iss %s (%s), %s%% percentile.",
      attr(x, "B"), attr(x, "n"), format(attr(x, "param_iss")), rng,
      format(100 * attr(x, "conf"))),
    pipeline = sprintf(" Interval: full-pipeline bootstrap, %d resamples of the rows, each relearned with %d inner bootstrap resamples%s, averaged, extended and refitted (%s; one stream per resample), %s%% percentile.",
      attr(x, "B"), cl$R_inner, if (dg$prior == "soft")
        " under the soft tier prior" else "", rng,
      format(100 * attr(x, "conf"))),
    bma = sprintf(" Interval: Bayesian model averaging, partition MCMC (BiDAG) with BDe (chi = %s, edgepf = 1) and the hard tier blacklist, %d chains of %s iterations keeping every %dth DAG, %s%% burn-in: %d DAGs; %d taken evenly, with parameters drawn from their Dirichlet posterior (%s; chain k uses seed + k - 1), %s%% percentile.",
      format(dg$chi), dg$chains, format(dg$iterations, big.mark = ",",
        scientific = FALSE), dg$stepsave, format(100 * dg$burnin),
      dg$n_pool, attr(x, "B"), rng, format(100 * attr(x, "conf")))
  )
  wrap(paste0("Exact probabilities on the mutilated network (junction tree).",
    desc))
  cat("\n")
  y <- data.frame(outcome = paste0(x$outcome, " = ", x$level),
    `P(lo)` = fmt_p(x$p_lo), `P(hi)` = fmt_p(x$p_hi),
    RD = fmt_p(x$RD), RR = fmt_rr(x$RR), check.names = FALSE)
  if (iv) y$interval <- sprintf("%s to %s", fmt_rr(x$RR_lower),
    fmt_rr(x$RR_upper))
  y$`E-value` <- if (iv) sprintf("%s (%s)", fmt_rr(x$E_value),
    fmt_rr(x$E_value_ci)) else fmt_rr(x$E_value)
  print(y, right = FALSE, row.names = FALSE)
  wrap(sprintf("(P(lo), P(hi): under do(%s = %s) and do(%s = %s); RD, RR: hi against lo%s.)",
    ex, ct[1], ex, ct[2], if (iv) "; E-value of the estimate (of the interval)" else ""), indent = 1)
  if (attr(x, "root")) {
    wrap(sprintf("Conditioning: %s has no parents in the network, so conditioning on it gives the same probabilities as do().",
      ex))
  } else {
    wrap(sprintf("Conditioning: %s has parents, so conditioning differs from do(); RD by conditioning: %s.",
      ex, paste(sprintf("%s %s", x$outcome, fmt_p(x$RD_cond)),
        collapse = ", ")))
  }
  np <- x$paths == 0
  if (any(np))
    wrap(sprintf("No directed path from %s to %s in the fitted network: the risk ratio is 1 by construction%s.",
      ex, paste(x$outcome[np], collapse = ", "),
      if (method == "fixed") ", and the fixed-structure interval cannot show otherwise" else ""))
  pct <- function(v) sprintf("%.0f%%", 100 * v)
  if (method %in% c("pipeline", "bma"))
    wrap(sprintf("Risk ratio exactly 1 (no directed path from %s) in %s of the %s.",
      ex, paste(sprintf("%s (%s)", pct(x$RR_one), x$outcome),
        collapse = ", "), if (method == "bma") "posterior draws" else
        "resample networks"))
  if (method == "pipeline") {
    fa <- nrow(attr(x, "fit_arcs"))
    wrap(sprintf("Resample networks: median %s arcs (range %s to %s) against %d in the fit; %s denser than the fit. Distinct rows per resample: median %s of %d. Arc %s -> outcome present in %s. cextend() failed and arcs were oriented by tier order in %d resample(s).",
      format(stats::median(dg$arcs)), min(dg$arcs), max(dg$arcs), fa,
      pct(mean(dg$arcs > fa)), format(stats::median(dg$rows)), attr(x, "n"),
      ex, paste(sprintf("%s (%s)", pct(dg$arc), names(dg$arc)),
        collapse = ", "), dg$repaired))
    wrap("Duplicated rows look like strong evidence to the score, so resample networks are denser than the fit and this interval is overconfident about structure; interval = \"bma\" measures structural uncertainty better.")
  }
  if (method == "bma") {
    ep <- dg$edge_prob
    adj <- ep + t(ep)
    fa <- attr(x, "fit_arcs")
    pa <- adj[fa]
    low <- order(pa)[pa[order(pa)] < 0.5]
    wrap(sprintf("Posterior probability of the arc %s -> outcome: %s. Adjacencies with posterior probability above .5: %d (the fit has %d arcs)%s.",
      ex, paste(sprintf("%s (%s)", fmt_p(dg$arc), names(dg$arc)),
        collapse = ", "), sum(adj[upper.tri(adj)] > 0.5), nrow(fa),
      if (length(low)) paste0("; fitted arcs whose adjacency has posterior probability below .5: ",
        paste(sprintf("%s -> %s (%s)", fa[low, 1], fa[low, 2],
          fmt_p(pa[low])), collapse = ", ")) else ""))
    if (dg$prior == "soft")
      wrap("The fit used the soft tier prior; the MCMC uses the hard blacklist.")
  }
  if (isTRUE(dg$unobserved > 0))
    wrap(sprintf("In %d of the %s a level of some variable did not occur; the Dirichlet prior filled those cells (bnlearn's warnings were silenced).",
      dg$unobserved, if (method == "fixed") "samples" else "resamples"))
  wrap("Reading: effects under causal sufficiency (no unmeasured common cause of the exposure and an outcome, or of variables on a path between them) and the stated tier order, and only as well as the structure was learned. The E-value is the risk ratio an unmeasured confounder would need with both the exposure and the outcome to explain the estimate away.")
  if (method == "fixed")
    wrap("The fixed-structure interval ignores uncertainty about the structure itself.")
  wrap(support_needed(attr(x, "support"), "interventional"))
  invisible(x)
}
