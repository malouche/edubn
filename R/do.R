# Exact interventional and conditional queries by junction
# tree. Ported from osf/R/00_preamble.R (pdo, pdo_edge,
# mediators, n_paths, cde_range) and 06_interventions.R
# (pcond). gRain and gRbase are used through their namespaces
# only: neither is attached, so bnlearn's parents(), children(),
# nodes() and ancestors() are never masked. compile() is
# gRbase::compile, with the method registered by gRain.

# gRain's C++ propagation (propagateLS__) attaches gRbase as a
# side effect on every query. Evaluate `expr` and detach gRbase
# or gRain again if they were not on the search path before, so
# the caller's search path is never changed.
grain_guard <- function(expr) {
  before <- search()
  on.exit({
    added <- setdiff(intersect(c("package:gRbase", "package:gRain"),
      search()), before)
    for (p in added) detach(p, character.only = TRUE)
  }, add = TRUE)
  suppressPackageStartupMessages(expr)
}

# Compiled junction tree of a discrete bn.fit.
compiled_grain <- function(fit)
  grain_guard(gRbase::compile(bnlearn::as.grain(fit)))

# querygrain() inside the guard.
query_grain <- function(g, ...)
  grain_guard(gRain::querygrain(g, ...))

# Exact P(y = level | do(ev)) on the mutilated network.
# `ev` is a named list of single levels.
pdo <- function(fit, ev, y, level) {
  g <- compiled_grain(bnlearn::mutilated(fit, evidence = ev))
  unname(query_grain(g, nodes = y)[[y]][[level]])
}

# Exact P(y = level | ev) by ordinary conditioning, for
# comparison with do().
pcond <- function(fit, ev, y, level) {
  g <- grain_guard(gRain::setEvidence(compiled_grain(fit),
    nodes = names(ev), states = unlist(ev, use.names = FALSE)))
  unname(query_grain(g, nodes = y)[[y]][[level]])
}

# Edge-specific do(): the arc x -> y sees x = x_edge, every
# other path from x sees x = x_rest. If x is not a parent of y
# this is pdo() with x = x_rest.
pdo_edge <- function(fit, x, y, level, x_edge, x_rest) {
  if (!x %in% bnlearn::parents(fit, y))
    return(pdo(fit, stats::setNames(list(x_rest), x), y, level))
  cpt <- stats::coef(fit[[y]])
  idx <- rep(list(TRUE), length(dim(cpt)))
  idx[[match(x, names(dimnames(cpt)))]] <- x_edge
  g2 <- bnlearn::drop.arc(bnlearn::bn.net(fit), x, y)
  pa <- bnlearn::parents(g2, y)
  cpt_y <- do.call(`[`, c(list(cpt), idx))
  if (length(pa) > 0) cpt_y <- aperm(cpt_y, c(y, pa))
  dist <- lapply(bnlearn::nodes(fit), function(v)
    stats::coef(fit[[v]]))
  names(dist) <- bnlearn::nodes(fit)
  dist[[y]] <- as.table(cpt_y)
  pdo(bnlearn::custom.fit(g2, dist), stats::setNames(list(x_rest), x),
    y, level)
}

# Nodes on directed paths from x to y.
mediators <- function(dag, x, y)
  intersect(bnlearn::descendants(dag, x), bnlearn::ancestors(dag, y))

# Number of directed paths from x to y.
n_paths <- function(dag, x, y) {
  if (x == y) return(1)
  sum(vapply(bnlearn::children(dag, x),
    function(z) n_paths(dag, z, y), numeric(1)))
}

# Controlled direct effect of x on y with every mediator fixed:
# range over mediator settings with probability >= min_p under
# do(x = x_lo). `x_levels` is c(x_lo, x_hi); the effect is
# P(y = level | do(x_hi, m)) - P(y = level | do(x_lo, m)).
cde_range <- function(fit, dag, x, x_levels, y, level, min_p = 0.05) {
  ev <- function(xv, m) c(stats::setNames(list(xv), x), m)
  cde <- function(m)
    pdo(fit, ev(x_levels[[2]], m), y, level) -
      pdo(fit, ev(x_levels[[1]], m), y, level)
  M <- mediators(dag, x, y)
  if (!length(M)) return(rep(cde(list()), 2))
  g0 <- compiled_grain(bnlearn::mutilated(fit,
    stats::setNames(list(x_levels[[1]]), x)))
  pm <- query_grain(g0, nodes = M, type = "joint")
  g <- expand.grid(dimnames(pm), stringsAsFactors = FALSE)
  g <- g[as.vector(pm) >= min(min_p, max(pm)), , drop = FALSE]
  range(vapply(seq_len(nrow(g)),
    function(i) cde(as.list(g[i, , drop = FALSE])), numeric(1)))
}
