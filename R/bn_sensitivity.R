#' Sensitivity of the learned network to the score and the algorithm
#'
#' `bn_sensitivity()` relearns the network under other scores and
#' algorithms and shows which arcs survive. Each setting is run on the
#' same bootstrap resamples (same `seed` and `R`), with the hard tier
#' blacklist, and its averaged network is extended to a DAG as in
#' [bn_learn()]. The result is one arc table: every arc found under at
#' least one setting, the settings that find it, and how many do.
#'
#' The default settings follow the tutorial (osf/R/03_structure.R) and
#' add the BDe score with iss 5, PC-stable and MMHC:
#'
#' * tabu search with the BDe score, iss 1, 5, 10 and 20;
#' * tabu search with BIC;
#' * hill climbing with the BDe score, iss 10;
#' * PC-stable (mutual-information test, alpha .05);
#' * MMHC (max-min parents and children, then hill climbing with BIC).
#'
#' A setting identical to the one behind `fit` (same algorithm, score
#' and iss, hard prior, same `seed`, `R` and threshold rule) is not
#' relearned: the fitted network is used.
#'
#' @param fit A `bn_fit` object from [bn_learn()].
#' @param settings `NULL` for the default settings, a character vector
#'   naming some of them (see Details for the names), or a named list of
#'   settings, each a list with element `algorithm` (a bnlearn
#'   structure-learning function such as `"tabu"`, `"hc"`,
#'   `"pc.stable"` or `"mmhc"`) and further arguments passed to it (for
#'   example `score = "bde", iss = 5`).
#' @param R Number of bootstrap resamples; by default that of `fit`.
#' @param threshold `"data"` or a number between 0 and 1; by default the
#'   rule used for `fit`.
#' @param seed A whole number; by default the seed of `fit`, so that all
#'   settings, and the fit, use the same resamples.
#' @param cores Number of cores for the bootstrap.
#' @param verbose If `TRUE` (the default), print the result before
#'   returning it; `FALSE` returns it silently.
#' @return An object of class `bn_sensitivity`, returned invisibly after
#'   it is printed, with elements `table` (one row per setting: threshold,
#'   arcs, arcs shared with the fitted network in the same direction,
#'   reversed, missing and extra adjacencies), `arcs` (the arc table, with
#'   one logical column per setting, `in_fit`, `n_settings` for the same
#'   direction and `n_adjacent` for either direction), `strength` and
#'   `direction` (matrices, arcs by settings), `networks`, `boot` (the
#'   `bn.strength` object of each setting), `conflicts` (resamples in
#'   which PC-stable met conflicting v-structures) and `info`.
#' @examples
#' f <- system.file("extdata", "synthetic_aucgai_n92.csv",
#'   package = "edubn")
#' tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
#'   "GAIFreq",
#'   c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
#' d <- bn_data(f, tiers)
#' \donttest{
#' fit <- bn_learn(d, R = 50, seed = 1)
#' bn_sensitivity(fit, settings = c("tabu, BIC", "PC-stable"))
#' }
#' @export
bn_sensitivity <- function(fit, settings = NULL, R = fit$settings$R,
  threshold = NULL, seed = fit$settings$seed, cores = 1, verbose = TRUE) {
  if (!inherits(fit, "bn_fit"))
    stop("`fit` must come from bn_learn().", call. = FALSE)
  check_seed(seed)
  check_R(R)
  check_cores(cores)
  fs <- fit$settings
  if (is.null(threshold))
    threshold <- if (fs$threshold_rule == "data-driven") "data" else
      fs$threshold
  check_threshold(threshold)
  settings <- resolve_settings(settings)

  d <- fit$data
  data <- d$data
  fit_label <- NULL
  res <- lapply(names(settings), function(nm) {
    st <- settings[[nm]]
    if (reuses_fit(st, fs, R, seed, threshold)) {
      fit_label <<- nm
      return(list(dag = fit$network, strength = fit$strength,
        threshold = fit$threshold, ok = fit$extension$ok,
        conflicts = 0L))
    }
    args <- c(list(blacklist = d$blacklist), st[names(st) != "algorithm"])
    b <- boot_learn(data, st$algorithm, args, cpdag = TRUE, R = R,
      seed = seed, cores = cores)
    thr <- if (identical(threshold, "data"))
      attr(b$strength, "threshold") else threshold
    av <- withCallingHandlers(
      bnlearn::averaged.network(b$strength, threshold = thr),
      warning = function(w)
        if (grepl("introduce cycles", conditionMessage(w)))
          invokeRestart("muffleWarning"))
    ext <- extend_dag(av, d$tiers)
    list(dag = ext$dag, strength = b$strength, threshold = thr,
      ok = ext$ok, conflicts = sum(b$conflicts > 0))
  })
  names(res) <- names(settings)
  nets <- lapply(res, `[[`, "dag")

  # Arc table: union of directed arcs over settings and the fit.
  arc_keys <- function(g) {
    A <- bnlearn::arcs(g)
    if (nrow(A)) paste(A[, 1], "->", A[, 2]) else character(0)
  }
  fit_arcs <- arc_keys(fit$network)
  keys <- unique(c(fit_arcs, unlist(lapply(nets, arc_keys))))
  ft <- do.call(rbind, strsplit(keys, " -> ", fixed = TRUE))
  in_set <- vapply(nets, function(g) keys %in% arc_keys(g),
    logical(length(keys)))
  in_set <- matrix(in_set, nrow = length(keys),
    dimnames = list(keys, names(nets)))
  adj <- vapply(nets, function(g) {
    A <- bnlearn::arcs(g)
    pair_key(ft[, 1], ft[, 2]) %in% pair_key(A[, 1], A[, 2])
  }, logical(length(keys)))
  adj <- matrix(adj, nrow = length(keys))
  arcs <- data.frame(from = ft[, 1], to = ft[, 2],
    in_fit = keys %in% fit_arcs, in_set, check.names = FALSE,
    row.names = NULL)
  arcs$n_settings <- rowSums(in_set)
  arcs$n_adjacent <- rowSums(adj)
  ord <- order(-arcs$in_fit, -arcs$n_settings, -arcs$n_adjacent)
  arcs <- arcs[ord, , drop = FALSE]
  rownames(arcs) <- NULL

  get_bs <- function(col) {
    m <- vapply(res, function(r) {
      s <- r$strength
      vapply(seq_len(nrow(arcs)), function(i)
        s[[col]][s$from == arcs$from[i] & s$to == arcs$to[i]], numeric(1))
    }, numeric(nrow(arcs)))
    matrix(m, nrow = nrow(arcs), dimnames = list(paste(arcs$from, "->",
      arcs$to), names(res)))
  }

  # One row per setting, compared with the fitted network.
  fA <- bnlearn::arcs(fit$network)
  table <- do.call(rbind, lapply(names(res), function(nm) {
    A <- bnlearn::arcs(res[[nm]]$dag)
    k <- arc_keys(res[[nm]]$dag)
    rev_k <- paste(A[, 2], "->", A[, 1])
    data.frame(setting = nm, threshold = res[[nm]]$threshold,
      arcs = nrow(A), shared = sum(k %in% fit_arcs),
      reversed = sum(rev_k %in% fit_arcs),
      missing = sum(!pair_key(fA[, 1], fA[, 2]) %in% pair_key(A[, 1], A[, 2])),
      extra = sum(!pair_key(A[, 1], A[, 2]) %in% pair_key(fA[, 1], fA[, 2])),
      extended = res[[nm]]$ok, row.names = NULL)
  }))

  out <- structure(list(table = table, arcs = arcs,
    strength = get_bs("strength"), direction = get_bs("direction"),
    networks = nets, boot = lapply(res, `[[`, "strength"),
    conflicts = vapply(res, `[[`, integer(1), "conflicts"),
    info = list(R = R, seed = seed, threshold_rule = if (identical(
      threshold, "data")) "data-driven" else "fixed",
      threshold = threshold, reused = fit_label, settings = settings,
      rng_kind = edubn_rng, fit_arcs = nrow(fA),
      fit_prior = fs$prior)),
    class = "bn_sensitivity")
  if (verbose) print(out)
  invisible(out)
}

sensitivity_defaults <- function() list(
  "tabu, BDe iss 1" = list(algorithm = "tabu", score = "bde", iss = 1),
  "tabu, BDe iss 5" = list(algorithm = "tabu", score = "bde", iss = 5),
  "tabu, BDe iss 10" = list(algorithm = "tabu", score = "bde", iss = 10),
  "tabu, BDe iss 20" = list(algorithm = "tabu", score = "bde", iss = 20),
  "tabu, BIC" = list(algorithm = "tabu", score = "bic"),
  "hill climbing, BDe iss 10" = list(algorithm = "hc", score = "bde",
    iss = 10),
  "PC-stable" = list(algorithm = "pc.stable"),
  "MMHC" = list(algorithm = "mmhc"))

resolve_settings <- function(settings) {
  def <- sensitivity_defaults()
  if (is.null(settings)) return(def)
  if (is.character(settings)) {
    bad <- setdiff(settings, names(def))
    if (length(bad))
      stop("Unknown setting(s): ", paste(bad, collapse = ", "),
        ". Choose from: ", paste(names(def), collapse = ", "), ".",
        call. = FALSE)
    return(def[settings])
  }
  ok <- is.list(settings) && length(settings) > 0 &&
    !is.null(names(settings)) && all(nzchar(names(settings))) &&
    !anyDuplicated(names(settings)) &&
    all(vapply(settings, function(s) is.list(s) &&
      is.character(s$algorithm) && length(s$algorithm) == 1, logical(1)))
  if (!ok)
    stop("`settings` must be NULL, names of default settings, or a named ",
      "list of lists, each with an `algorithm` element.", call. = FALSE)
  known <- c("tabu", "hc", "pc.stable", "gs", "iamb", "fast.iamb",
    "inter.iamb", "iamb.fdr", "mmpc", "si.hiton.pc", "hpc", "mmhc",
    "rsmax2", "h2pc")
  bad <- setdiff(vapply(settings, `[[`, "", "algorithm"), known)
  if (length(bad))
    stop("Unknown algorithm(s): ", paste(bad, collapse = ", "), ".",
      call. = FALSE)
  settings
}

# Whether a setting is the one behind the fit, with the same
# resamples, so the fitted network can be used as it is.
reuses_fit <- function(st, fs, R, seed, threshold) {
  same_thr <- if (identical(threshold, "data"))
    fs$threshold_rule == "data-driven" else
    fs$threshold_rule == "fixed" && isTRUE(all.equal(threshold, fs$threshold))
  extra <- setdiff(names(st), c("algorithm", "score", "iss"))
  st_iss <- if (identical(st$score, "bde")) {
    if (is.null(st$iss)) 1 else st$iss
  } else NA
  fs$prior == "hard" && !length(extra) && identical(st$algorithm,
    fs$algorithm) && identical(st$score, fs$score) &&
    identical(as.numeric(st_iss), as.numeric(fs$iss)) && R == fs$R &&
    seed == fs$seed && same_thr
}

#' @export
print.bn_sensitivity <- function(x, ...) {
  i <- x$info
  t <- x$table
  K <- nrow(t)
  wrap(sprintf("edubn sensitivity: %d settings on the same %d bootstrap resamples (seed %s, RNG %s), hard tier blacklist, %s threshold.",
    K, i$R, format(i$seed), paste(i$rng_kind, collapse = "/"),
    i$threshold_rule))
  if (!is.null(i$reused))
    wrap(sprintf("Setting \"%s\" is the fitted network itself.", i$reused))
  if (i$fit_prior == "soft")
    wrap("The fitted network used the soft tier prior; every setting here uses the hard blacklist.")
  cat("\n")
  y <- t
  y$threshold <- fmt_p(y$threshold)
  y$extended <- ifelse(y$extended, "cextend", "tier order")
  names(y)[names(y) == "extended"] <- "DAG by"
  print(y, right = FALSE, row.names = FALSE)
  cat(sprintf("(shared, reversed, missing and extra are counted against the %d arcs of the fitted network.)\n\n",
    i$fit_arcs))

  a <- x$arcs
  sets <- names(x$networks)
  short <- sprintf("S%d", seq_along(sets))
  m <- as.data.frame(lapply(a[sets], function(z) ifelse(z, "x", ".")),
    col.names = short, check.names = FALSE)
  shown <- data.frame(arc = paste(a$from, "->", a$to),
    fit = ifelse(a$in_fit, "x", "."), m, n = a$n_settings,
    check.names = FALSE)
  cat("Arcs (x: in the DAG of that setting; n: settings with the arc in this direction):\n")
  print(shown, right = FALSE, row.names = FALSE)
  wrap(sprintf("Columns: %s.", paste(sprintf("%s = %s", short, sets),
    collapse = "; ")))

  fa <- a[a$in_fit, , drop = FALSE]
  n0 <- sum(fa$n_settings == 0)
  wrap(sprintf("Robustness: %d of the %d fitted arcs appear in the same direction under all %d settings, and %d are adjacent under all of them; %d %s under none in this direction%s.",
    sum(fa$n_settings == K), nrow(fa), K, sum(fa$n_adjacent == K), n0,
    if (n0 == 1) "appears" else "appear",
    if (n0) paste0(" (", paste(fa$from[fa$n_settings == 0], "->",
      fa$to[fa$n_settings == 0], collapse = ", "), ")") else ""))
  cf <- x$conflicts[x$conflicts > 0]
  if (length(cf))
    wrap(sprintf("Conflicting v-structures: %s; the warnings were silenced, and the directions of arcs in such v-structures are less reliable.",
      paste(sprintf("%s in %d of the %d resamples", names(cf), cf, i$R),
        collapse = ", ")))
  invisible(x)
}
