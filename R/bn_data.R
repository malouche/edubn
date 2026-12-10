#' Prepare survey data and tiers for a Bayesian network
#'
#' `bn_data()` checks that every variable is categorical, sets the
#' order of its levels, keeps the complete cases, and builds the tier
#' blacklist: no arc may point from a later tier into an earlier one.
#' It prints a short report on what it did, the sparse levels, and
#' the sample-size support for the number of rows and variables.
#'
#' The package is written for cross-sectional surveys with categorical
#' variables and a defensible ordering of the variables into tiers
#' (for example family background, schooling, technology use,
#' engagement). Clustered or multilevel data, survey weights,
#' longitudinal waves and continuous variables are not supported.
#' `bn_data()` says so when a dropped column looks like a cluster
#' identifier, and stops when a variable in `tiers` is numeric with
#' many distinct values: discretise such a variable first, with a
#' stated rule.
#'
#' @param data A data frame, or the path to a CSV file.
#' @param tiers A list of character vectors, one per tier, from the
#'   earliest to the latest. Columns of `data` not named in `tiers`
#'   are dropped.
#' @param levels Optional named list giving the order of the levels
#'   of some or all variables. Without it, factors keep their levels
#'   and other columns get their levels in sorted order. The order
#'   matters for reading results: the last level is the "top" level.
#' @param missing How to handle missing values. Only `"complete"`
#'   (drop incomplete rows) is available.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_data`, returned invisibly after the
#'   report is printed: the prepared `data`, the `tiers`, the
#'   `blacklist`, the number of rows dropped, the sparse levels and the
#'   simulated `support`.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' @export
bn_data <- function(data, tiers, levels = NULL, missing = "complete", verbose = TRUE) {
  missing <- match.arg(missing, "complete")
  if (is.character(data) && length(data) == 1) {
    if (!file.exists(data))
      stop("File not found: ", data, call. = FALSE)
    data <- utils::read.csv(data, stringsAsFactors = FALSE,
      check.names = FALSE)
  }
  if (!is.data.frame(data))
    stop("`data` must be a data frame or the path to a CSV file.",
      call. = FALSE)
  data <- as.data.frame(data)
  n_rows <- nrow(data)
  tiers <- check_tiers(tiers, names(data))
  nodes <- unlist(tiers, use.names = FALSE)
  notes <- character(0)

  # Columns left out of the tiers: dropped, with a warning when
  # one looks like a cluster identifier.
  extra <- setdiff(names(data), nodes)
  clustered <- character(0)
  for (v in extra) {
    x <- data[[v]]
    if (anyDuplicated(x[!is.na(x)]) &&
      grepl("(^|[^a-z])(id|school|class|cluster|group|teacher|site)",
        tolower(v)) && length(unique(x)) > 1)
      clustered <- c(clustered, v)
  }
  if (length(extra))
    notes <- c(notes, sprintf("Dropped %d column(s) not named in `tiers`: %s.",
      length(extra), paste(extra, collapse = ", ")))
  if (length(clustered))
    notes <- c(notes, sprintf("Column(s) %s repeat values and look like a cluster identifier (for example students within schools). Clustered or multilevel data are not supported: the network treats rows as independent, so strengths and intervals will be too optimistic.",
      paste(clustered, collapse = ", ")))
  data <- data[nodes]

  # Levels
  if (!is.null(levels)) {
    if (!is.list(levels) || is.null(names(levels)))
      stop("`levels` must be a named list of character vectors.",
        call. = FALSE)
    bad <- setdiff(names(levels), nodes)
    if (length(bad))
      stop("`levels` names variables not in `tiers`: ",
        paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  converted <- character(0)
  for (v in nodes) {
    x <- data[[v]]
    if (is.numeric(x)) {
      k <- length(unique(x[!is.na(x)]))
      if (k > 10)
        stop(sprintf("`%s` is numeric with %d distinct values. Continuous variables are not supported: discretise it with a stated rule (for example cut() at substantive thresholds) and pass the result as a factor.",
          v, k), call. = FALSE)
    }
    if (is.ordered(x)) x <- factor(x, ordered = FALSE)
    if (v %in% names(levels)) {
      lv <- as.character(levels[[v]])
      out <- setdiff(unique(as.character(x[!is.na(x)])), lv)
      if (length(out))
        stop(sprintf("`%s` has values not listed in `levels`: %s.", v,
          paste(out, collapse = ", ")), call. = FALSE)
      x <- factor(as.character(x), levels = lv)
    } else if (!is.factor(x)) {
      x <- factor(x)
      converted <- c(converted, v)
    }
    data[[v]] <- x
  }
  if (length(converted))
    notes <- c(notes, sprintf("Converted to factors with sorted levels: %s. Pass `levels` if another order is meant.",
      paste(converted, collapse = ", ")))

  # Missing values
  cc <- stats::complete.cases(data)
  n_drop <- sum(!cc)
  data <- data[cc, , drop = FALSE]
  rownames(data) <- NULL
  if (nrow(data) == 0)
    stop("No complete cases remain.", call. = FALSE)

  # Level counts
  counts <- lapply(data, table)
  one <- names(counts)[vapply(counts, function(t) sum(t > 0) < 2,
    logical(1))]
  if (length(one))
    stop("These variables take a single value in the complete cases ",
      "and cannot enter a network: ", paste(one, collapse = ", "), ".",
      call. = FALSE)
  sparse <- do.call(rbind, lapply(nodes, function(v) {
    t <- counts[[v]]
    if (!any(t < 5)) return(NULL)
    data.frame(variable = v, level = names(t)[t < 5],
      count = as.integer(t[t < 5]))
  }))
  if (is.null(sparse))
    sparse <- data.frame(variable = character(0), level = character(0),
      count = integer(0))

  out <- structure(list(data = data, tiers = tiers,
    blacklist = tier_blacklist(tiers), tier_of = tier_of(tiers),
    n = nrow(data), n_rows = n_rows, n_dropped = n_drop,
    sparse = sparse, n_cells = prod(vapply(data, nlevels, numeric(1))),
    clustered = clustered, notes = notes,
    support = support_lookup(nrow(data), length(nodes))),
    class = "bn_data")
  if (verbose) print(out)
  invisible(out)
}

#' @export
print.bn_data <- function(x, ...) {
  cat(sprintf("edubn data: %d complete cases of %d rows (%d dropped), %d variables in %d tiers\n",
    x$n, x$n_rows, x$n_dropped, ncol(x$data), length(x$tiers)))
  for (i in seq_along(x$tiers)) {
    v <- x$tiers[[i]]
    cat(sprintf("  Tier %d: %s\n", i, paste(sprintf("%s (%d)", v,
      vapply(x$data[v], nlevels, integer(1))), collapse = ", ")))
  }
  cat(sprintf("Tier blacklist: %d forbidden arcs (no arc into an earlier tier)\n",
    nrow(x$blacklist)))
  cat(sprintf("Full contingency table: %s cells for %d rows\n",
    format(x$n_cells, big.mark = ","), x$n))
  if (nrow(x$sparse)) {
    cat("Sparse levels (fewer than 5 cases):",
      paste(sprintf("%s = %s (%d)", x$sparse$variable, x$sparse$level,
        x$sparse$count), collapse = "; "), "\n")
  } else cat("Sparse levels (fewer than 5 cases): none\n")
  for (n in x$notes) cat(strwrap(paste("Note:", n), exdent = 2), sep = "\n")
  cat(format_support(x$support), sep = "\n")
  invisible(x)
}
