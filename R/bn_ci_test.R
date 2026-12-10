#' Conditional-independence tests by permutation
#'
#' `bn_ci_test()` tests whether `x` and `y` are independent given `z`
#' with the mutual-information statistic. The p-value comes from `B`
#' permutations of the data (bnlearn's `"mc-mi"` test), which does not
#' rely on large expected counts; the asymptotic chi-square p-value is
#' reported beside it, with the share of expected counts below 5, so
#' that the two can be compared. When the data come from a fitted
#' network, each row also says whether the network d-separates `x` and
#' `y` given `z`, and gives the bootstrap strength of the pair.
#'
#' Several tests can be run in one call: `x` and `y` are recycled to a
#' common length, and `z` is either one conditioning set for every test
#' (a character vector) or one set per test (a list). The tests run in
#' that order on a single random-number stream, so a call is reproduced
#' by its `seed` alone. The generator is L'Ecuyer-CMRG; the caller's
#' generator and state are restored on exit.
#'
#' @param fit A `bn_fit` object from [bn_learn()], or a `bn_data` object
#'   from [bn_data()] (then no d-separation or strength is given).
#' @param x,y Character vectors of variable names.
#' @param z Conditioning set: `NULL` or `character(0)` for a marginal
#'   test, a character vector used for every test, or a list with one
#'   character vector per test.
#' @param B Number of permutations.
#' @param seed A whole number. Required, so that the permutation
#'   p-values can be reproduced.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return A data frame of class `bn_ci_test`, printed before it is
#'   returned invisibly, with one row per test: `x`, `y`, `z`, the
#'   statistic (\eqn{2n} times the mutual information, in nats), its
#'   degrees of freedom `df`, the permutation p-value `p_perm` and its
#'   Monte Carlo standard error `mc_se`, the asymptotic p-value
#'   `p_asym`, `low_expected` (the share of expected counts below 5,
#'   over all strata of `z`), `dsep` and `strength`.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' # Is the effect of family economic capital on error detection
#' # screened off by the inherited language capital?
#' bn_ci_test(d, "ErrorDetect", "FamilyEcon", z = "EngLC", B = 5000,
#'   seed = 1)
#' @export
bn_ci_test <- function(fit, x, y, z = NULL, B = 50000, seed, verbose = TRUE) {
  if (missing(seed)) seed <- NULL
  out <- ci_tests(fit, x, y, z, B, seed)
  if (verbose) print(out)
  invisible(out)
}

# The tests of bn_ci_test(), without printing.
ci_tests <- function(fit, x, y, z = NULL, B = 50000, seed = NULL) {
  d <- if (inherits(fit, "bn_fit")) fit$data else fit
  if (!inherits(d, "bn_data"))
    stop("`fit` must come from bn_learn() or bn_data().", call. = FALSE)
  check_seed(seed, example = 20261213)
  if (!is.numeric(B) || length(B) != 1 || is.na(B) || B < 1 || B != round(B))
    stop("`B` must be a whole number of at least 1.", call. = FALSE)
  if (!is.character(x) || !is.character(y) || !length(x) || !length(y))
    stop("`x` and `y` must be variable names.", call. = FALSE)
  k <- max(length(x), length(y))
  if (k %% length(x) || k %% length(y))
    stop("The lengths of `x` and `y` must divide each other.", call. = FALSE)
  x <- rep_len(x, k)
  y <- rep_len(y, k)
  if (is.null(z)) z <- character(0)
  if (is.list(z)) {
    if (length(z) != k)
      stop("A list `z` needs one conditioning set per test (", k, ").",
        call. = FALSE)
    z <- lapply(z, function(s) if (is.null(s)) character(0) else s)
    if (!all(vapply(z, is.character, logical(1))))
      stop("Each element of `z` must be a character vector.", call. = FALSE)
  } else if (is.character(z)) {
    z <- rep(list(z), k)
  } else stop("`z` must be NULL, a character vector or a list.",
    call. = FALSE)

  data <- d$data
  bad <- setdiff(unique(c(x, y, unlist(z))), names(data))
  if (length(bad))
    stop("Not variables of the network: ", paste(bad, collapse = ", "), ".",
      call. = FALSE)
  for (i in seq_len(k)) {
    if (x[i] == y[i] || any(c(x[i], y[i]) %in% z[[i]]) ||
      anyDuplicated(z[[i]]))
      stop("Test ", i, ": `x`, `y` and `z` must be distinct variables.",
        call. = FALSE)
  }

  one <- function(test, i) {
    args <- list(x = x[i], y = y[i], data = data, test = test)
    if (length(z[[i]])) args$z <- z[[i]]
    if (test == "mc-mi") args$B <- B
    do.call(bnlearn::ci.test, args)
  }
  perm <- withr::with_seed(seed, lapply(seq_len(k), function(i)
    one("mc-mi", i)), .rng_kind = edubn_rng[1],
    .rng_normal_kind = edubn_rng[2], .rng_sample_kind = edubn_rng[3])
  asym <- lapply(seq_len(k), function(i) one("mi", i))

  p_perm <- vapply(perm, function(t) t$p.value, numeric(1))
  out <- data.frame(x = x, y = y,
    z = vapply(z, paste, "", collapse = ", "),
    statistic = vapply(asym, function(t) unname(t$statistic), numeric(1)),
    df = vapply(asym, function(t) unname(t$parameter[["df"]]), numeric(1)),
    p_perm = p_perm, mc_se = sqrt(p_perm * (1 - p_perm) / B),
    p_asym = vapply(asym, function(t) t$p.value, numeric(1)),
    low_expected = vapply(seq_len(k), function(i)
      low_expected(data, x[i], y[i], z[[i]]), numeric(1)),
    stringsAsFactors = FALSE)
  if (inherits(fit, "bn_fit")) {
    out$dsep <- vapply(seq_len(k), function(i) {
      if (length(z[[i]])) bnlearn::dsep(fit$network, x[i], y[i], z[[i]])
      else bnlearn::dsep(fit$network, x[i], y[i])
    }, logical(1))
    bs <- fit$strength
    out$strength <- vapply(seq_len(k), function(i)
      bs$strength[bs$from == x[i] & bs$to == y[i]], numeric(1))
  } else {
    out$dsep <- NA
    out$strength <- NA_real_
  }
  structure(out, B = B, seed = seed, rng_kind = edubn_rng,
    n = nrow(data), class = c("bn_ci_test", "data.frame"))
}

# Share of expected counts below 5 in the x-by-y table of each
# stratum of z (05_ci_tests.R); empty strata count as below 5.
low_expected <- function(data, x, y, z) {
  if (!length(z)) {
    m <- table(data[[y]], data[[x]])
    e <- outer(rowSums(m), colSums(m)) / max(sum(m), 1)
    return(mean(e < 5))
  }
  s <- interaction(data[z], drop = FALSE)
  t3 <- table(data[[y]], data[[x]], s)
  e <- apply(t3, 3, function(m)
    outer(rowSums(m), colSums(m)) / max(sum(m), 1))
  mean(e < 5)
}

#' @export
print.bn_ci_test <- function(x, ...) {
  B <- attr(x, "B")
  wrap(sprintf("edubn conditional-independence tests: mutual information, p-values from %s permutations (seed %s, RNG %s) and from the asymptotic chi-square; n = %d.",
    format(B, big.mark = ","), format(attr(x, "seed")),
    paste(attr(x, "rng_kind"), collapse = "/"), attr(x, "n")))
  y <- data.frame(test = sprintf("%s _||_ %s%s", x$x, x$y,
      ifelse(nzchar(x$z), paste0(" | ", x$z), "")),
    stat = formatC(x$statistic, format = "f", digits = 2),
    df = format(x$df),
    p_perm = fmt_pval(x$p_perm, B),
    p_asym = fmt_pval(x$p_asym),
    `exp<5` = sprintf("%.0f%%", 100 * x$low_expected),
    check.names = FALSE)
  if (!all(is.na(x$dsep))) {
    y$`d-sep` <- ifelse(x$dsep, "yes", "no")
    y$strength <- fmt_p(x$strength)
  }
  print(y, right = FALSE, row.names = FALSE)
  if (any(x$low_expected > 0.2))
    wrap("Where more than 20% of expected counts are below 5, the asymptotic p-value is unreliable; use the permutation p-value.")
  if (!all(is.na(x$dsep)))
    wrap("d-sep: whether the learned network implies the independence. A small p-value where d-sep is yes points to a dependence the network misses; a large p-value where d-sep is no may only reflect low power at this sample size.")
  invisible(x)
}

# p-values to three decimals, "<.001" below that; with B, "< 1/B"
# when no permuted statistic reached the observed one. The exact
# values stay in the returned data frame.
fmt_pval <- function(p, B = NULL) {
  out <- ifelse(p < 0.001, "<.001", fmt_p(p))
  if (!is.null(B)) out[p == 0] <- paste0("<", fmt_p(1 / B, 6))
  out
}
