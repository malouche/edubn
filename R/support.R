# Sample-size support from the P5 simulation, shipped as the
# internal object `guidance` (R/sysdata.rda, built by
# tools/make_sysdata.R from aggregate simulation results only).

effect_or <- c(weak = 1.5, moderate = 2.5, strong = 4.5)

level_label <- c(
  none = "nothing supported",
  skeleton = "adjacencies (skeleton)",
  CPDAG = "adjacencies and within-tier directions (CPDAG)",
  interventional = "adjacencies, directions and effect sizes")

# Look up the highest level supported for n respondents and p
# nodes. Grid choices are conservative: the largest simulated n
# not above n, and the smallest simulated p not below p.
support_lookup <- function(n, p, rule = c("dd", "fixed"), iss = 10) {
  rule <- match.arg(rule)
  g <- guidance$table
  p_grid <- sort(unique(g$p))
  n_grid <- sort(unique(g$n))
  p_use <- if (p > max(p_grid)) max(p_grid) else min(p_grid[p_grid >= p])
  n_use <- if (n < min(n_grid)) NA_integer_ else max(n_grid[n_grid <= n])
  rows <- lapply(names(effect_or), function(e) {
    if (is.na(n_use))
      return(data.frame(effect = e, level = "none", tpr = NA_real_,
        fdr = NA_real_, orientation = NA_real_, iss = NA_integer_))
    h <- g[g$p == p_use & g$effect == e & g$n == n_use & g$rule == rule, ]
    hi <- h[h$iss == iss, ]
    if (!nrow(hi)) hi <- h[h$iss == 10, ]
    data.frame(effect = e, level = hi$level, tpr = hi$skeleton_TPR,
      fdr = hi$skeleton_FDR, orientation = hi$compelled_orientation,
      iss = hi$iss)
  })
  out <- do.call(rbind, rows)
  structure(out, n = n, p = p, n_grid = n_use, p_grid = p_use,
    rule = rule, iss_requested = iss)
}

# Printable lines for a support_lookup() result.
format_support <- function(s) {
  n <- attr(s, "n"); p <- attr(s, "p")
  rule <- if (attr(s, "rule") == "dd") "data-driven threshold" else
    "threshold .50"
  head <- if (is.na(attr(s, "n_grid")))
    sprintf("Simulated support for n = %d and %d nodes: n is below the smallest simulated sample (60), so nothing is supported.",
      n, p)
  else sprintf("Simulated support for n = %d and %d nodes (P5 grid n = %d, p = %d, %s):",
    n, p, attr(s, "n_grid"), attr(s, "p_grid"), rule)
  lines <- head
  if (!is.na(attr(s, "n_grid"))) {
    lab <- sprintf("%-8s effects (OR %.1f):", s$effect, effect_or[s$effect])
    det <- ifelse(is.na(s$tpr), "", sprintf(" (TPR %s, FDR %s)",
      fmt_p(s$tpr, 2), fmt_p(s$fdr, 2)))
    lines <- c(lines, sprintf("  %s %s%s", lab, level_label[s$level], det))
  }
  if (p > attr(s, "p_grid"))
    lines <- c(lines, sprintf("  %d nodes is beyond the simulated range (7 to 14); the 14-node figures are optimistic.", p))
  if (any(!is.na(s$iss) & s$iss != attr(s, "iss_requested")))
    lines <- c(lines, sprintf("  iss = %s was simulated only for 10 moderate-effect nodes; figures use iss = 10.",
      format(attr(s, "iss_requested"))))
  cr <- guidance$criteria
  c(lines, sprintf("  Criteria: skeleton needs TPR >= %s and FDR <= %s; directions add orientation accuracy >= %s; effect sizes add %d%% interval coverage and sign errors <= %d%%.",
    fmt_p(cr[["tpr"]], 2), fmt_p(cr[["fdr"]], 2), fmt_p(cr[["orient"]], 2),
    round(100 * cr[["cover"]]), round(100 * cr[["sign"]])))
}

# Probability without the leading zero, as in the tutorial.
fmt_p <- function(x, digits = 3) {
  x[!is.na(x) & abs(x) < 0.5 * 10^-digits] <- 0  # no "-.000"
  sub("^(-?)0\\.", "\\1.", formatC(x, format = "f", digits = digits))
}
