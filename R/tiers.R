# Tier handling: validation, the hard blacklist and the soft
# (Castelo-Siebes) arc prior. Ported from osf/R/00_preamble.R
# (tiers2blacklist) and osf/R/02_tiers.R (bl_soft, beta_cs).

# Validate a tier list against the variables available.
# Returns the tiers as a list of character vectors.
check_tiers <- function(tiers, nodes = NULL) {
  if (!is.list(tiers) || is.data.frame(tiers))
    stop("`tiers` must be a list of character vectors, one per ",
      "tier, from earliest to latest, for example\n",
      "  list(c(\"EngLC\", \"FamilyEcon\"), \"GAIFreq\", ",
      "c(\"Metacog\", \"Verify\"))", call. = FALSE)
  if (length(tiers) < 2)
    stop("`tiers` must have at least two tiers: with a single ",
      "tier there is no temporal ordering to use.", call. = FALSE)
  ok <- vapply(tiers, function(t) is.character(t) && length(t) > 0 &&
    !anyNA(t) && all(nzchar(t)), logical(1))
  if (!all(ok))
    stop("Tier(s) ", paste(which(!ok), collapse = ", "),
      " of `tiers` are empty or not character vectors of ",
      "variable names.", call. = FALSE)
  all_nodes <- unlist(tiers, use.names = FALSE)
  dup <- unique(all_nodes[duplicated(all_nodes)])
  if (length(dup))
    stop("Each variable may sit in one tier only. Repeated: ",
      paste(dup, collapse = ", "), ".", call. = FALSE)
  if (!is.null(nodes)) {
    miss <- setdiff(all_nodes, nodes)
    if (length(miss))
      stop("These variables are named in `tiers` but are not ",
        "columns of the data: ", paste(miss, collapse = ", "), ".",
        call. = FALSE)
  }
  lapply(unname(tiers), as.character)
}

# Tier index of every node, named by node.
tier_of <- function(tiers)
  stats::setNames(rep(seq_along(tiers), lengths(tiers)),
    unlist(tiers, use.names = FALSE))

# Hard prior: no arc may point into an earlier tier.
tier_blacklist <- function(tiers) {
  bl <- bnlearn::tiers2blacklist(tiers)
  colnames(bl) <- c("from", "to")
  bl
}

# Soft prior (02_tiers.R). Arcs into tier 1 stay blacklisted;
# every other between-tier pair gets prior probability `fwd`
# for the forward arc, `back` for the backward arc and
# 1 - fwd - back for no arc. Pairs are enumerated in `nodes`
# order, as in the tutorial.
soft_prior <- function(tiers, nodes, back = 0.05, fwd = 0.5 - back) {
  if (!is.numeric(back) || length(back) != 1 || back <= 0 ||
    back >= 0.5)
    stop("`back` must be a single number strictly between 0 and ",
      "0.5.", call. = FALSE)
  t_of <- tier_of(tiers)
  bl <- tier_blacklist(tiers)
  bl_soft <- bl[t_of[bl[, "to"]] == 1, , drop = FALSE]
  pr <- NULL
  for (u in nodes) for (v in nodes)
    if (t_of[[u]] >= 2 && t_of[[u]] < t_of[[v]])
      pr <- rbind(pr, data.frame(from = c(u, v), to = c(v, u),
        prob = c(fwd, back)))
  list(blacklist = bl_soft, beta = pr)
}
