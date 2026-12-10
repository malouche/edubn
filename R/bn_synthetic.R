#' Synthetic data from a fitted network, with a disclosure summary
#'
#' `bn_synthetic()` draws `n` rows from the fitted network (`rbn()`) and
#' reports what a release of them would disclose about the respondents
#' behind the fit (the checks of the tutorial's synthetic-data
#' validation, P4):
#'
#' * synthetic rows that coincide with the answer pattern of a real
#'   complete case, against the number the model implies (the sum of
#'   the model probabilities of the real patterns) and its binomial 95%
#'   range, and the same probability with the variables independent at
#'   their real margins, which shows how far the dependences of the
#'   model concentrate it on real patterns;
#' * real complete cases whose pattern occurs in the synthetic file,
#'   against the expected number;
#' * real patterns held by only one or two respondents that occur in the
#'   synthetic file, against the expected number;
#' * conditional-probability-table cells estimated from one to four
#'   respondents, which a release carries in smoothed form.
#'
#' Only counts are printed and returned; the patterns themselves are
#' never listed. Synthetic rows are not respondents: a row that
#' coincides with a real pattern was drawn from the model, which gives
#' that pattern some probability, not copied. Respondents dropped by
#' [bn_data()] for missing values are not part of the checks.
#'
#' With `file`, the rows are written as CSV only after the summary is
#' printed and the release is confirmed: interactively by a question,
#' otherwise by `confirm = TRUE`.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param n Number of synthetic rows; by default the number of complete
#'   cases in the fit.
#' @param seed A whole number. Required.
#' @param file Optional path of a CSV file to write.
#' @param confirm Set to `TRUE` to write `file` without being asked.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_synthetic`, printed and returned
#'   invisibly: a list with `data` (the synthetic rows), `disclosure`
#'   (the counts above), `sparse` (the sparse CPT cells, by node) and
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
#' s <- bn_synthetic(fit, seed = 3)
#' head(s$data)
#' }
#' @export
bn_synthetic <- function(fit, n = fit$settings$n, seed = NULL, file = NULL,
  confirm = FALSE, verbose = TRUE) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  check_seed(seed)
  if (!is.numeric(n) || length(n) != 1 || n < 1 || n != round(n))
    stop("`n` must be a whole number of at least 1.", call. = FALSE)
  if (!is.null(file) && (!is.character(file) || length(file) != 1))
    stop("`file` must be one file path.", call. = FALSE)
  fitted <- fit$fitted
  real <- fit$data$data
  syn <- with_edubn_seed(seed, bnlearn::rbn(fitted, n = n))
  syn <- syn[names(real)]
  disc <- disclosure(fitted, real, syn)
  out <- structure(list(data = syn, disclosure = disc$counts,
    sparse = disc$sparse, settings = list(n = n, seed = seed,
      rng_kind = edubn_rng, n_real = nrow(real),
      n_dropped = fit$data$n_dropped)), class = "bn_synthetic")
  if (verbose) print(out)
  if (!is.null(file)) {
    ok <- confirm
    if (!ok && interactive())
      ok <- isTRUE(utils::askYesNo(sprintf(
        "Write %d synthetic rows to %s after reading the disclosure summary above?",
        n, file), default = FALSE))
    if (!ok)
      stop("Nothing written. Read the disclosure summary, then call again with confirm = TRUE to write ",
        file, ".", call. = FALSE)
    utils::write.csv(syn, file, row.names = FALSE)
    message("Wrote ", n, " synthetic rows to ", file, ".")
  }
  invisible(out)
}

# Disclosure counts of a synthetic file against the real complete
# cases, from the model probabilities of the real patterns.
disclosure <- function(fitted, real, syn) {
  key <- function(df) do.call(paste, c(lapply(df, as.character),
    sep = "\r"))
  k_real <- key(real)
  k_syn <- key(syn)
  n <- nrow(syn)
  tab <- table(k_real)
  first <- real[match(names(tab), k_real), , drop = FALSE]
  p_pat <- exp(stats::logLik(fitted, first, by.sample = TRUE))
  names(p_pat) <- names(tab)
  p_row <- p_pat[k_real]
  p_chance <- sum(p_pat)
  # Baseline without dependences: product of the real marginals
  marg <- lapply(real, function(v) prop.table(table(v)))
  p_indep <- sum(Reduce(`*`, lapply(names(real), function(v)
    as.vector(marg[[v]][as.character(first[[v]])]))))
  obs <- sum(k_syn %in% names(tab))
  rare <- names(tab)[tab <= 2]
  counts <- list(
    n_syn = n, n_real = nrow(real), distinct_real = length(tab),
    p_real = p_chance, p_real_indep = p_indep,
    matches = obs, matches_expected = n * p_chance,
    matches_lo95 = stats::qbinom(0.025, n, p_chance),
    matches_hi95 = stats::qbinom(0.975, n, p_chance),
    matches_p = stats::pbinom(obs - 1, n, p_chance, lower.tail = FALSE),
    reproduced = sum(k_real %in% k_syn),
    reproduced_expected = sum(1 - (1 - p_row)^n),
    rare_real = length(rare),
    rare_in_syn = sum(rare %in% k_syn),
    rare_expected = sum(1 - (1 - p_pat[rare])^n))
  list(counts = counts, sparse = cpt_sparsity(fitted, real))
}

# Parent configurations supported by 1-4 complete cases: how many,
# the largest conditional probability estimated in one, and the
# respondents behind them.
cpt_sparsity <- function(fitted, real) {
  do.call(rbind, lapply(names(real), function(v) {
    cpt <- stats::coef(fitted[[v]])
    pa <- names(dimnames(cpt))[-1]
    if (is.null(dim(cpt)) || !length(pa))
      return(data.frame(node = v, configs = 1L, empty = 0L, n1to4 = 0L,
        max_p_in_n1to4 = NA_real_, respondents_in_n1to4 = 0L))
    tb <- table(real[, c(v, pa), drop = FALSE])
    np <- apply(tb, seq_along(dim(tb))[-1], sum)
    mp <- apply(cpt, seq_along(dim(cpt))[-1], max)
    sp <- np >= 1 & np <= 4
    data.frame(node = v, configs = length(np), empty = sum(np == 0),
      n1to4 = sum(sp), max_p_in_n1to4 = if (any(sp)) max(mp[sp]) else NA_real_,
      respondents_in_n1to4 = sum(np[sp]))
  }))
}

#' @export
print.bn_synthetic <- function(x, ...) {
  d <- x$disclosure
  st <- x$settings
  wrap(sprintf("edubn synthetic file: %d rows drawn from the fitted network (seed %s, RNG %s); disclosure checked against the %d complete cases behind the fit.",
    d$n_syn, format(st$seed), paste(st$rng_kind, collapse = "/"), d$n_real))
  if (st$n_dropped > 0)
    wrap(sprintf("The %d respondents dropped by bn_data() for missing values are not part of these checks.",
      st$n_dropped))
  cat("\n")
  wrap(sprintf("Rows equal to a real answer pattern: %d of %d. The model gives the real patterns a total probability of %s, so %s are expected (95%% range %d to %d)%s; with the variables independent, at their real margins, the probability would be %s.",
    d$matches, d$n_syn, fmt_p(d$p_real),
    formatC(d$matches_expected, format = "f", digits = 1),
    d$matches_lo95, d$matches_hi95,
    if (d$matches > d$matches_hi95 || d$matches < d$matches_lo95)
      "; this file falls outside that range by chance, since its rows are drawn from the model" else "",
    fmt_p(d$p_real_indep)))
  wrap(sprintf("Real complete cases whose pattern occurs in the file: %d of %d (expected %s).",
    d$reproduced, d$n_real, formatC(d$reproduced_expected, format = "f",
      digits = 1)))
  wrap(sprintf("Real patterns held by one or two respondents that occur in the file: %d of %d (expected %s). They are not listed.",
    d$rare_in_syn, d$rare_real, formatC(d$rare_expected, format = "f",
      digits = 1)))
  sp <- x$sparse[x$sparse$n1to4 > 0, , drop = FALSE]
  if (nrow(sp))
    wrap(sprintf("CPT cells estimated from 1-4 respondents, which the file carries in smoothed form: %s.",
      paste(sprintf("%s %d of %d configurations (largest probability %s, %d respondents)",
        sp$node, sp$n1to4, sp$configs, fmt_p(sp$max_p_in_n1to4),
        sp$respondents_in_n1to4), collapse = "; ")))
  else cat("Every parent configuration rests on 0 or at least 5 respondents.\n")
  wrap("Synthetic rows are not respondents: a row equal to a real pattern was drawn from the model, which gives that pattern some probability, not copied. No row should be described or analysed as an individual.")
  invisible(x)
}
