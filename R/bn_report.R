#' Word report of a learned network
#'
#' `bn_report()` writes a .docx file with what a report of a
#' Bayesian-network analysis needs, collected from the objects rather
#' than typed (tutorial Section 10): the data and settings, the
#' software, the verification checklist ([bn_check()]), and Table C1,
#' every pair of nodes with its bootstrap strength and direction
#' probability, the number of sensitivity settings that keep it (from
#' [bn_sensitivity()]) and its posterior probability under model
#' averaging (from a [bn_effect()] result with `interval = "bma"`).
#' Effects passed in `effects` get one table each.
#'
#' The report uses the officer and flextable packages, which must be
#' installed.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param file Path of the .docx file to write.
#' @param check Optional [bn_check()] result; computed if missing.
#' @param sensitivity Optional [bn_sensitivity()] result.
#' @param effects Optional [bn_effect()] result or list of them.
#' @param overwrite Set to `TRUE` to replace an existing file.
#' @return The path of the file, invisibly.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' if (requireNamespace("officer", quietly = TRUE) &&
#'   requireNamespace("flextable", quietly = TRUE))
#'   bn_report(fit, file.path(tempdir(), "edubn_report.docx"))
#' }
#' @export
bn_report <- function(fit, file, check = NULL, sensitivity = NULL,
  effects = NULL, overwrite = FALSE) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  for (p in c("officer", "flextable"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("bn_report() needs the ", p, " package: install.packages(\"",
        p, "\").", call. = FALSE)
  if (missing(file) || !is.character(file) || length(file) != 1 ||
    !grepl("\\.docx$", file, ignore.case = TRUE))
    stop("`file` must be a path ending in .docx.", call. = FALSE)
  if (file.exists(file) && !overwrite)
    stop(file, " exists; set overwrite = TRUE to replace it.", call. = FALSE)
  if (inherits(effects, "bn_effect")) effects <- list(effects)
  if (!is.null(effects) && !all(vapply(effects, inherits, logical(1),
    what = "bn_effect")))
    stop("`effects` must be bn_effect() results.", call. = FALSE)
  if (!is.null(sensitivity) && !inherits(sensitivity, "bn_sensitivity"))
    stop("`sensitivity` must be a bn_sensitivity() result.", call. = FALSE)
  if (is.null(check)) check <- check_items(fit, effects = effects)
  if (!inherits(check, "bn_check"))
    stop("`check` must be a bn_check() result.", call. = FALSE)

  bma <- NULL
  for (e in effects) if (attr(e, "interval") == "bma")
    bma <- attr(e, "diagnostics")$edge_prob

  doc <- officer::read_docx()
  doc <- officer::body_add_par(doc, "Bayesian-network analysis report",
    style = "heading 1")
  doc <- officer::body_add_par(doc, sprintf(
    "Written by edubn %s on %s. Every value below is taken from the fitted objects.",
    utils::packageVersion("edubn"), format(Sys.Date())), style = "Normal")
  doc <- add_table(doc, "Data and settings", report_settings(fit))
  doc <- add_table(doc, "Verification checklist", data.frame(
    Check = paste0(check$item, ". ", check$check), Status = check$status,
    Finding = check$finding, check.names = FALSE))
  tc <- table_c1(fit, sensitivity, bma)
  doc <- add_table(doc, "Table C1. Every pair of nodes", tc, note = paste0(
    "Arrows mark the arcs of the network; a dash marks a pair not in it, shown in its more frequent bootstrap orientation. ",
    sprintf("Strength: share of %d bootstrap networks containing the pair (threshold %s, strictly above). ",
      fit$settings$R, fmt_p(fit$threshold)),
    "Direction: share of those networks orienting it as shown.",
    if (!is.null(sensitivity)) sprintf(
      " Settings: number of the %d sensitivity settings whose network contains the pair.",
      length(sensitivity$networks)) else "",
    if (!is.null(bma))
      " Posterior: probability of an arc in either direction under model averaging." else ""))
  for (e in effects)
    doc <- add_table(doc, sprintf("Effect of do(%s): %s against %s",
      attr(e, "exposure"), attr(e, "contrast")[2], attr(e, "contrast")[1]),
      effect_table(e), note = sprintf(
        "Exact probabilities on the mutilated network; interval: %s, %s%% percentile. Effects under causal sufficiency and the stated tier order.",
        c(fixed = "structure fixed (parametric bootstrap)",
          pipeline = "full-pipeline bootstrap",
          bma = "Bayesian model averaging", none = "none")[[attr(e,
            "interval")]], format(100 * attr(e, "conf"))))
  print(doc, target = file)
  message("Wrote ", file, ".")
  invisible(file)
}

add_table <- function(doc, title, df, note = NULL) {
  doc <- officer::body_add_par(doc, title, style = "heading 2")
  ft <- flextable::flextable(df)
  ft <- flextable::fontsize(ft, size = 9, part = "all")
  ft <- flextable::align(ft, align = "left", part = "all")
  ft <- flextable::autofit(ft)
  doc <- flextable::body_add_flextable(doc, ft)
  if (!is.null(note))
    doc <- officer::body_add_par(doc, paste("Note.", note), style = "Normal")
  doc
}

report_settings <- function(fit) {
  s <- fit$settings
  pk <- c("bnlearn", "gRain", "gRbase", "BiDAG", "edubn")
  ver <- vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(utils::packageVersion(p)) else "not installed", "")
  data.frame(Item = c("Complete cases", "Rows read", "Nodes", "Tiers",
    "Structure learning", "Bootstrap", "Threshold", "Tier prior",
    "Extension to a DAG", "Arcs", "Parameters", "Random numbers",
    "R", "Packages"),
    Value = c(s$n, fit$data$n_rows, s$nodes,
      paste(vapply(fit$data$tiers, paste, "", collapse = ", "),
        collapse = " | "),
      sprintf("%s, %s%s", s$algorithm, c(bde = "BDe", bic = "BIC")[[s$score]],
        if (s$score == "bde") sprintf(" (iss %s)", format(s$iss)) else ""),
      sprintf("%d resamples, strengths on %s", s$R,
        if (s$cpdag) "CPDAGs" else "DAGs"),
      sprintf("%s, %s", s$threshold_rule, fmt_p(s$threshold)),
      if (s$prior == "hard") sprintf("hard blacklist (%d arcs)",
        nrow(fit$data$blacklist)) else sprintf("soft (backward arcs %s)",
        fmt_p(s$back, 2)),
      if (fit$extension$ok) "cextend()" else
        paste("pdag2dag() by tier order:", paste(fit$extension$repaired,
          collapse = ", ")),
      bnlearn::narcs(fit$network),
      sprintf("Bayesian, iss %s", format(s$param_iss)),
      sprintf("seed %s, %s", format(s$seed), paste(s$rng_kind,
        collapse = "/")),
      R.version.string,
      paste(sprintf("%s %s", pk, ver), collapse = ", ")),
    stringsAsFactors = FALSE)
}

# Every pair of nodes: strength, direction, robustness, posterior.
table_c1 <- function(fit, sensitivity = NULL, bma = NULL) {
  bs <- as.data.frame(fit$strength)
  A <- bnlearn::arcs(fit$network)
  ak <- pair_key(A[, 1], A[, 2])
  bs$k <- pair_key(bs$from, bs$to)
  pairs <- bs[bs$from < bs$to, , drop = FALSE]
  rows <- lapply(seq_len(nrow(pairs)), function(i) {
    u <- pairs$from[i]
    v <- pairs$to[i]
    j <- match(pairs$k[i], ak)
    if (!is.na(j)) {
      fr <- A[j, 1]
      to <- A[j, 2]
    } else {
      d_uv <- bs$direction[bs$from == u & bs$to == v]
      if (d_uv >= 0.5) { fr <- u; to <- v } else { fr <- v; to <- u }
    }
    dir <- bs$direction[bs$from == fr & bs$to == to]
    data.frame(Pair = paste(fr, if (!is.na(j)) "\u2192" else "\u2013", to),
      `In network` = if (!is.na(j)) "Yes" else "No",
      Strength = pairs$strength[i],
      Direction = if (pairs$strength[i] > 0) fmt_p(dir) else "\u2014",
      check.names = FALSE, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!is.null(sensitivity)) {
    out$Settings <- vapply(seq_len(nrow(pairs)), function(i)
      sum(vapply(sensitivity$networks, function(g) {
        B <- bnlearn::arcs(g)
        pairs$k[i] %in% pair_key(B[, 1], B[, 2])
      }, logical(1))), numeric(1))
  }
  if (!is.null(bma)) {
    adj <- bma + t(bma)
    out$Posterior <- fmt_p(adj[cbind(pairs$from, pairs$to)])
  }
  out <- out[order(-out$Strength, out$Pair), , drop = FALSE]
  out$Strength <- fmt_p(out$Strength)
  rownames(out) <- NULL
  out
}

effect_table <- function(e) {
  iv <- attr(e, "interval") != "none"
  out <- data.frame(Outcome = paste0(e$outcome, " = ", e$level),
    `P(lo)` = fmt_p(e$p_lo), `P(hi)` = fmt_p(e$p_hi), RD = fmt_p(e$RD),
    RR = fmt_rr(e$RR), check.names = FALSE)
  if (iv) out$`Interval (RR)` <- sprintf("%s to %s", fmt_rr(e$RR_lower),
    fmt_rr(e$RR_upper))
  out$`E-value` <- fmt_rr(e$E_value)
  out
}
