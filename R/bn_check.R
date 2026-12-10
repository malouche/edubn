#' Verification checklist for a learned network
#'
#' `bn_check()` runs the 12 checks of the tutorial's verification
#' checklist (Section 9, osf/R/09_verification.R) on a [bn_learn()]
#' result. Each check gets a status: `"ok"`, `"flag"` (something a
#' reader must be told), `"manual"` (a comparison only the analyst can
#' make, with what to compare) or `"not checked"` (the input it needs
#' was not given).
#'
#' 1. Settings: every setting is recorded, and the averaged network can
#'    be rebuilt from strengths rounded to three decimals, as a report
#'    prints them.
#' 2. Random numbers: the generator kind is recorded with the seed.
#' 3. Masked functions: which package supplies `parents()`,
#'    `children()`, `nodes()` and `ancestors()` in the current session.
#' 4. Threshold: pairs within two Monte Carlo standard errors of the
#'    threshold, and pairs exactly at it.
#' 5. Cycle avoidance: arcs above the threshold left out.
#' 6. Extension to a DAG: whether `cextend()` succeeded.
#' 7. Complete arc list: the arcs of the network against
#'    `reported_arcs`, the arcs named in the text.
#' 8. Orientation: within-tier arcs with direction probability between
#'    .4 and .6.
#' 9. Interventional computation: edubn computes do() on the mutilated
#'    network; nodes with parents, for which conditioning differs from
#'    do(), are listed.
#' 10. Independence tests: the tests in `tests` record their statistic,
#'    reference distribution, permutations and seed.
#' 11. Power and uncertainty: the simulated support at this n, and
#'    whether the intervals in `effects` include structural uncertainty.
#' 12. Coding: the variables and levels, to compare with the measures
#'    described in the text.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param reported_arcs Optional: the arcs named in the text, as a
#'   character vector such as `"EngLC -> Recognition"` or a two-column
#'   matrix or data frame (from, to).
#' @param tests Optional: a [bn_ci_test()] result or a list of them.
#' @param effects Optional: a [bn_effect()] result or a list of them.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return A data frame of class `bn_check` (`item`, `check`, `status`,
#'   `finding`), printed and returned invisibly.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' bn_check(fit)
#' }
#' @export
bn_check <- function(fit, reported_arcs = NULL, tests = NULL,
  effects = NULL, verbose = TRUE) {
  out <- check_items(fit, reported_arcs, tests, effects)
  if (verbose) print(out)
  invisible(out)
}

check_items <- function(fit, reported_arcs = NULL, tests = NULL,
  effects = NULL) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  if (inherits(tests, "bn_ci_test")) tests <- list(tests)
  if (inherits(effects, "bn_effect")) effects <- list(effects)
  if (!is.null(tests) && !all(vapply(tests, inherits, logical(1),
    what = "bn_ci_test")))
    stop("`tests` must be bn_ci_test() results.", call. = FALSE)
  if (!is.null(effects) && !all(vapply(effects, inherits, logical(1),
    what = "bn_effect")))
    stop("`effects` must be bn_effect() results.", call. = FALSE)
  s <- fit$settings
  bs <- fit$strength
  thr <- fit$threshold
  dag <- fit$network
  item <- function(check, status, finding)
    data.frame(check = check, status = status, finding = finding,
      stringsAsFactors = FALSE)
  rows <- list()

  # 1. Settings, and the rebuild from rounded strengths
  rb <- rebuild_rounded(fit)
  rows[[1]] <- item("Settings", if (rb) "ok" else "flag", sprintf(
    "%s, %s score%s, %d bootstrap resamples, %s threshold %s, %s prior, parameters Bayesian with iss %s. Rebuilding the averaged network from strengths rounded to three decimals %s.",
    s$algorithm, c(bde = "BDe", bic = "BIC")[[s$score]], if (s$score == "bde")
      sprintf(" (iss %s)", format(s$iss)) else "", s$R, s$threshold_rule,
    fmt_p(thr), s$prior, format(s$param_iss), if (rb)
      "gives the same network" else
      "gives a different network: report strengths with more decimals"))
  # 2. Random numbers
  rows[[2]] <- item("Random numbers", "ok", sprintf(
    "Seed %s with RNG %s, recorded in the fit; the same seed under another generator kind gives other resamples.",
    format(s$seed), paste(s$rng_kind, collapse = "/")))
  # 3. Masked functions
  fns <- c("parents", "children", "nodes", "ancestors")
  src <- vapply(fns, function(f) {
    w <- utils::find(f)
    if (length(w)) w[1] else "not attached"
  }, "")
  bad <- src %in% c("package:gRbase", "package:gRain")
  rows[[3]] <- item("Masked functions", if (any(bad)) "flag" else "ok",
    paste0(paste(sprintf("%s(): %s", fns, sub("^package:", "", src)),
      collapse = ", "), if (any(bad))
      ". gRbase masks bnlearn here: call bnlearn::parents() and the others with the prefix." else
      ". edubn calls bnlearn with the prefix and never attaches gRbase."))
  # 4. Threshold
  se <- sqrt(thr * (1 - thr) / s$R)
  sdf <- as.data.frame(bs)
  sdf <- sdf[!duplicated(pair_key(sdf$from, sdf$to)), , drop = FALSE]
  near <- sdf[abs(sdf$strength - thr) < 2 * se, , drop = FALSE]
  near <- near[order(-near$strength), , drop = FALSE]
  rows[[4]] <- item("Threshold", if (nrow(near) || length(fit$at_threshold))
    "flag" else "ok", paste0(sprintf(
      "%d pair(s) within two Monte Carlo standard errors (%s) of %s",
      nrow(near), fmt_p(2 * se), fmt_p(thr)),
      if (nrow(near)) paste0(": ", paste(sprintf("%s - %s (%s)", near$from,
        near$to, fmt_p(near$strength)), collapse = ", ")) else "",
      if (length(fit$at_threshold)) paste0("; exactly at it, so dropped: ",
        paste(fit$at_threshold, collapse = ", ")) else "", "."))
  # 5. Cycle avoidance
  dr <- fit$dropped
  rows[[5]] <- item("Cycle avoidance", if (nrow(dr)) "flag" else "ok",
    if (nrow(dr)) paste0("Left out to avoid a cycle: ", paste(sprintf(
      "%s -> %s (strength %s)", dr$from, dr$to, fmt_p(dr$strength)),
      collapse = ", "), ".") else "No arc above the threshold was left out.")
  # 6. Extension
  ex <- fit$extension
  rows[[6]] <- item("Extension to a DAG", if (ex$ok) "ok" else "flag",
    if (ex$ok) "cextend() succeeded." else paste0(
      "cextend() failed; oriented by tier order: ",
      paste(ex$repaired, collapse = ", "), "."))
  # 7. Complete arc list
  A <- bnlearn::arcs(dag)
  net <- paste(A[, 1], "->", A[, 2])
  rows[[7]] <- if (is.null(reported_arcs)) {
    item("Complete arc list", "not checked", sprintf(
      "Pass reported_arcs to compare the %d arcs of the network with those named in the text.",
      length(net)))
  } else {
    rep_arcs <- normalise_arcs(reported_arcs)
    miss <- setdiff(net, rep_arcs)
    extra <- setdiff(rep_arcs, net)
    item("Complete arc list", if (length(miss) || length(extra)) "flag" else
      "ok", if (!length(miss) && !length(extra))
      sprintf("The %d reported arcs are exactly the arcs of the network.",
        length(net)) else paste0(
      if (length(miss)) paste0("In the network but not reported: ",
        paste(miss, collapse = ", "), ". ") else "",
      if (length(extra)) paste0("Reported but not in the network: ",
        paste(extra, collapse = ", "), ".") else ""))
  }
  # 8. Orientation
  o <- fit$orientation
  un <- o[!o$identified, , drop = FALSE]
  rows[[8]] <- item("Orientation", if (nrow(un)) "flag" else "ok",
    if (!nrow(o)) "No arc inside a tier." else paste0(sprintf(
      "%d within-tier arc(s), %d not identified (direction probability .4 to .6)%s",
      nrow(o), nrow(un), if (nrow(un)) ": " else ""), if (nrow(un)) paste(sprintf("%s -> %s (%s)", un$from, un$to,
        fmt_p(un$direction)), collapse = ", ") else "", "."))
  # 9. Interventional computation
  has_pa <- names(fit$data$data)[vapply(names(fit$data$data), function(v)
    length(bnlearn::parents(dag, v)) > 0, logical(1))]
  rows[[9]] <- item("Interventional computation", "ok", paste0(
    "edubn computes do() exactly on the mutilated network (mutilated(), then a junction tree), never by conditioning. Nodes with parents, for which conditioning is not do(): ",
    if (length(has_pa)) paste(has_pa, collapse = ", ") else "none", "."))
  # 10. Independence tests
  rows[[10]] <- if (is.null(tests)) {
    item("Independence tests", "not checked",
      "Pass the bn_ci_test() results to record them.")
  } else {
    n_t <- sum(vapply(tests, nrow, integer(1)))
    item("Independence tests", "ok", sprintf(
      "%d test(s): mutual information with permutation p-values (%s), the asymptotic p-value beside each; reproducible from the seeds.",
      n_t, paste(vapply(tests, function(t) sprintf("B = %s, seed %s",
        format(attr(t, "B"), big.mark = ","), format(attr(t, "seed"))), ""),
        collapse = "; ")))
  }
  # 11. Power and uncertainty
  sup <- fit$support
  lv <- stats::setNames(sup$level, sup$effect)
  sup_txt <- sprintf("Simulated support at n = %d and %d nodes: %s.",
    s$n, s$nodes, paste(sprintf("%s effects %s", names(lv),
      ifelse(lv == "none", "nothing", lv)), collapse = ", "))
  iv_txt <- ""
  iv_flag <- FALSE
  if (!is.null(effects)) {
    m <- vapply(effects, function(e) attr(e, "interval"), "")
    iv_flag <- any(m %in% c("fixed", "none"))
    iv_txt <- sprintf(" Effect intervals: %s%s.", paste(m, collapse = ", "),
      if (iv_flag) "; fixed or no intervals ignore structural uncertainty, use interval = \"bma\"" else "")
  } else iv_txt <- " Pass the bn_effect() results to check their intervals."
  rows[[11]] <- item("Power and uncertainty",
    if (iv_flag || all(lv == "none")) "flag" else "ok",
    paste0(sup_txt, iv_txt))
  # 12. Coding
  lev <- vapply(fit$data$data, function(v) paste(levels(v), collapse = "/"),
    "")
  rows[[12]] <- item("Coding", "manual", paste0(
    "Compare with the measures in the text: ", paste(sprintf("%s (%s)",
      names(lev), lev), collapse = "; "), "."))
  out <- do.call(rbind, rows)
  out <- cbind(item = seq_len(nrow(out)), out)
  structure(out, rebuild = rb, near = near, class = c("bn_check",
    "data.frame"))
}

# Rebuild the averaged network from strengths and threshold
# rounded to three decimals (09_verification.R).
rebuild_rounded <- function(fit) {
  bs3 <- fit$strength
  bs3$strength <- round(bs3$strength, 3)
  av3 <- withCallingHandlers(bnlearn::averaged.network(bs3,
    threshold = round(fit$threshold, 3)), warning = function(w)
      if (grepl("introduce cycles", conditionMessage(w)))
        invokeRestart("muffleWarning"))
  isTRUE(all.equal(fit$averaged, av3))
}

normalise_arcs <- function(a) {
  if (is.character(a) && is.null(dim(a))) {
    p <- strsplit(a, "\\s*->\\s*")
    if (!all(lengths(p) == 2))
      stop("Write each reported arc as \"from -> to\".", call. = FALSE)
    return(vapply(p, function(z) paste(trimws(z[1]), "->", trimws(z[2])), ""))
  }
  a <- as.matrix(a)
  if (ncol(a) != 2)
    stop("`reported_arcs` needs two columns, from and to.", call. = FALSE)
  paste(a[, 1], "->", a[, 2])
}

#' @export
print.bn_check <- function(x, ...) {
  cat(sprintf("edubn verification checklist: %d ok, %d flagged, %d manual, %d not checked\n\n",
    sum(x$status == "ok"), sum(x$status == "flag"),
    sum(x$status == "manual"), sum(x$status == "not checked")))
  for (i in seq_len(nrow(x))) {
    cat(sprintf("%2d. %s [%s]\n", x$item[i], x$check[i], x$status[i]))
    cat(strwrap(x$finding[i], width = 80, indent = 4, exdent = 4),
      sep = "\n")
  }
  invisible(x)
}
