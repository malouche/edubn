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
#' The interval holds the structure fixed (method (a) of the tutorial,
#' osf/R/07_uncertainty.R): `B` samples of size n are drawn from the
#' fitted network, the parameters are re-estimated on each with the
#' same Dirichlet prior, and the effects are recomputed. The samples are
#' drawn in one L'Ecuyer-CMRG stream in the main process, so the result
#' does not depend on `cores`; the caller's generator is restored. This
#' interval ignores uncertainty about the structure: when the network
#' has no directed path from the exposure to an outcome, the risk ratio
#' is exactly 1 in every sample. Intervals that relearn the structure
#' (`"pipeline"`) and Bayesian model averaging (`"bma"`) are planned.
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
#' @param interval `"fixed"` (structure fixed, parametric bootstrap) or
#'   `"none"`.
#' @param B Number of parametric bootstrap samples.
#' @param conf Coverage of the percentile interval.
#' @param seed A whole number; required for the interval.
#' @param cores Number of cores for refitting the samples.
#' @return An object of class `bn_effect`, printed and returned
#'   invisibly: a data frame with one row per outcome (`outcome`,
#'   `level`, `p_lo`, `p_hi`, `RD`, `RR`, the conditional `p_lo_cond`,
#'   `p_hi_cond`, `RD_cond`, the number of directed `paths` from the
#'   exposure, the interval limits `RD_lower`, `RD_upper`, `RR_lower`,
#'   `RR_median`, `RR_upper`, `E_value` and `E_value_ci`), with the
#'   bootstrap replicates in attribute `replicates`.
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
  levels = NULL, interval = c("fixed", "none"), B = 500, conf = 0.95,
  seed = NULL, cores = 1) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  if (identical(interval, "pipeline") || identical(interval, "bma"))
    stop("interval = \"", interval, "\" is not available yet; use ",
      "\"fixed\" (structure held fixed) for now.", call. = FALSE)
  interval <- match.arg(interval)
  data <- fit$data$data
  check_vars(exposure, names(data), "exposure", single = TRUE)
  if (is.null(outcomes)) outcomes <- setdiff(utils::tail(fit$data$tiers,
    1)[[1]], exposure)
  check_vars(outcomes, names(data), "outcomes")
  if (exposure %in% outcomes)
    stop("The exposure cannot also be an outcome.", call. = FALSE)
  contrast <- check_contrast(data, exposure, contrast)
  levels <- outcome_levels(data, outcomes, levels)
  if (interval == "fixed") {
    check_seed(seed, example = 20261223)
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
  if (interval == "fixed") {
    n <- nrow(data)
    sims <- withr::with_seed(seed, lapply(seq_len(B), function(b)
      bnlearn::rbn(fitted, n = n)), .rng_kind = edubn_rng[1],
      .rng_normal_kind = edubn_rng[2], .rng_sample_kind = edubn_rng[3])
    one <- function(sim) {
      f <- bnlearn::bn.fit(dag, sim, method = "bayes",
        iss = fit$settings$param_iss)
      e <- effect_probs(f, ev_lo, ev_hi, levels)
      c(stats::setNames(e$p_hi - e$p_lo, paste0("RD.", outcomes)),
        stats::setNames(e$p_hi / e$p_lo, paste0("RR.", outcomes)))
    }
    reps <- map_cores(sims, one, cores)
    reps <- do.call(rbind, reps)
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
  } else {
    out[c("RD_lower", "RD_upper", "RR_lower", "RR_median",
      "RR_upper")] <- NA_real_
  }
  out$E_value <- e_value(out$RR)
  out$E_value_ci <- e_value_ci(out$RR, out$RR_lower, out$RR_upper)
  out <- structure(out, exposure = exposure, contrast = contrast,
    root = !length(bnlearn::parents(dag, exposure)),
    interval = interval, B = B, conf = conf, seed = seed,
    rng_kind = edubn_rng, n = nrow(data), nodes = ncol(data),
    support = fit$support, param_iss = fit$settings$param_iss,
    replicates = reps, class = c("bn_effect", "data.frame"))
  print(out)
  invisible(out)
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
  wrap(sprintf("edubn effect of do(%s): %s against %s (n = %d).",
    ex, ct[2], ct[1], attr(x, "n")))
  iv <- attr(x, "interval") == "fixed"
  wrap(paste0("Exact probabilities on the mutilated network (junction tree).",
    if (iv) sprintf(" Interval: parametric bootstrap with the structure fixed, %d samples of %d refitted with iss %s (seed %s, RNG %s), %s%% percentile.",
      attr(x, "B"), attr(x, "n"), format(attr(x, "param_iss")),
      format(attr(x, "seed")), paste(attr(x, "rng_kind"), collapse = "/"),
      format(100 * attr(x, "conf"))) else ""))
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
    wrap(sprintf("No directed path from %s to %s: the risk ratio is 1 by construction%s.",
      ex, paste(x$outcome[np], collapse = ", "),
      if (iv) ", and the fixed-structure interval cannot show otherwise" else ""))
  wrap("Reading: effects under causal sufficiency (no unmeasured common cause of the exposure and an outcome, or of variables on a path between them) and the stated tier order, and only as well as the structure was learned. The E-value is the risk ratio an unmeasured confounder would need with both the exposure and the outcome to explain the estimate away.")
  if (iv) wrap("The fixed-structure interval ignores uncertainty about the structure itself.")
  wrap(support_needed(attr(x, "support"), "interventional"))
  invisible(x)
}
