# Intervals for bn_effect(): (a) structure fixed, (b) full
# pipeline, (d) Bayesian model averaging, as in
# osf/R/07_uncertainty.R. Each returns the replicate matrix
# (columns RD.<outcome> and RR.<outcome>) and diagnostics.

# Evaluate expr, silencing bnlearn's warning about levels that do
# not occur in a sample (the Dirichlet prior fills those cells);
# returns the value and whether the warning occurred.
count_unobserved <- function(expr) {
  hit <- 0L
  value <- withCallingHandlers(expr, warning = function(w)
    if (grepl("levels that are not observed", conditionMessage(w))) {
      hit <<- 1L
      invokeRestart("muffleWarning")
    })
  list(value = value, unobserved = hit)
}

# Risk differences and ratios of one fitted network.
effect_row <- function(fitted, ev_lo, ev_hi, levels) {
  e <- effect_probs(fitted, ev_lo, ev_hi, levels)
  ys <- names(levels)
  c(stats::setNames(e$p_hi - e$p_lo, paste0("RD.", ys)),
    stats::setNames(e$p_hi / e$p_lo, paste0("RR.", ys)))
}

with_edubn_seed <- function(seed, code)
  withr::with_seed(seed, code, .rng_kind = edubn_rng[1],
    .rng_normal_kind = edubn_rng[2], .rng_sample_kind = edubn_rng[3])

# (a) Parametric bootstrap: B samples of size n from the fitted
# network, parameters re-estimated, structure fixed.
interval_fixed <- function(fit, ev_lo, ev_hi, levels, B, seed, cores) {
  n <- fit$settings$n
  sims <- with_edubn_seed(seed, lapply(seq_len(B), function(b)
    bnlearn::rbn(fit$fitted, n = n)))
  one <- function(sim) {
    r <- count_unobserved(bnlearn::bn.fit(fit$network, sim,
      method = "bayes", iss = fit$settings$param_iss))
    c(effect_row(r$value, ev_lo, ev_hi, levels), unobserved = r$unobserved)
  }
  out <- do.call(rbind, map_cores(sims, one, cores))
  list(reps = out[, colnames(out) != "unobserved", drop = FALSE],
    diag = list(unobserved = sum(out[, "unobserved"])))
}

# (b) Full pipeline: resample the rows, rerun the bootstrap
# averaging with R_inner resamples, extend, refit. Replicate i
# uses the i-th L'Ecuyer stream after `seed`, so the result does
# not depend on `cores`. With a soft-prior fit this is method (c).
interval_pipeline <- function(fit, ev_lo, ev_hi, levels, B, R_inner, seed,
  cores) {
  d <- fit$data
  data <- d$data
  s <- fit$settings
  n <- nrow(data)
  p <- ncol(data)
  args <- learn_args(d, s$score, s$iss, s$prior, s$back)
  draws <- with_edubn_seed(seed, {
    st <- get(".Random.seed", envir = globalenv())
    lapply(seq_len(B), function(i) {
      st <<- parallel::nextRNGStream(st)
      assign(".Random.seed", st, envir = globalenv())
      idx <- sample.int(n, replace = TRUE)
      list(idx = idx, inner = draw_resamples(n, p, R_inner))
    })
  })
  x <- names(ev_lo)
  ys <- names(levels)
  one <- function(dr) {
    db <- data[dr$idx, , drop = FALSE]
    rownames(db) <- NULL
    r <- count_unobserved({
      b <- boot_from_draws(dr$inner, db, s$algorithm, args, s$cpdag, 1)
      thr <- if (s$threshold_rule == "data-driven")
        attr(b$strength, "threshold") else s$threshold
      av <- withCallingHandlers(
        bnlearn::averaged.network(b$strength, threshold = thr),
        warning = function(w)
          if (grepl("introduce cycles", conditionMessage(w)))
            invokeRestart("muffleWarning"))
      ext <- extend_dag(av, d$tiers)
      list(ext = ext, fit = bnlearn::bn.fit(ext$dag, db, method = "bayes",
        iss = s$param_iss))
    })
    ext <- r$value$ext
    c(effect_row(r$value$fit, ev_lo, ev_hi, levels),
      arcs = bnlearn::narcs(ext$dag), rows = length(unique(dr$idx)),
      repaired = !ext$ok, unobserved = r$unobserved,
      stats::setNames(ys %in% bnlearn::children(ext$dag, x),
        paste0("arc.", ys)))
  }
  out <- do.call(rbind, map_cores(draws, one, cores))
  eff <- grep("^R[DR]\\.", colnames(out))
  list(reps = out[, eff, drop = FALSE],
    diag = list(arcs = out[, "arcs"], rows = out[, "rows"],
      repaired = sum(out[, "repaired"]),
      unobserved = sum(out[, "unobserved"]),
      arc = stats::setNames(colMeans(out[, paste0("arc.", ys),
        drop = FALSE]), ys),
      R_inner = R_inner, prior = s$prior))
}

# (d) Bayesian model averaging: DAGs sampled by partition MCMC
# (BiDAG) with the BDe score of the fit (chi = iss, edgepf = 1,
# which equals bnlearn's BDe with that iss) and the hard tier
# blacklist; B DAGs taken evenly from the pooled chains, with
# parameters drawn from their Dirichlet posterior. Chain k uses
# seed + k - 1 and the parameter draws seed + chains.
interval_bma <- function(fit, ev_lo, ev_hi, levels, B, iterations,
  stepsave, chains, burnin, seed, cores, dirichlet = c("log", "floor")) {
  dirichlet <- match.arg(dirichlet)
  if (!requireNamespace("BiDAG", quietly = TRUE))
    stop("interval = \"bma\" needs the BiDAG package: ",
      "install.packages(\"BiDAG\").", call. = FALSE)
  s <- fit$settings
  if (s$score != "bde")
    stop("interval = \"bma\" uses the BDe score; refit with score = ",
      "\"bde\".", call. = FALSE)
  data <- fit$data$data
  nd <- names(data)
  p <- length(nd)
  d01 <- as.data.frame(lapply(data, function(v) as.integer(v) - 1L))
  sp <- BiDAG::scoreparameters("bdecat", d01,
    bdecatpar = list(chi = s$iss, edgepf = 1))
  bl <- fit$data$blacklist
  BL <- matrix(0L, p, p, dimnames = list(nd, nd))
  BL[cbind(bl[, "from"], bl[, "to"])] <- 1L
  SS <- 1L - diag(p)
  dimnames(SS) <- list(nd, nd)
  chain <- function(k) with_edubn_seed(seed + k - 1, {
    pm <- suppressWarnings(BiDAG::partitionMCMC(sp, startspace = SS,
      blacklist = BL, iterations = iterations, stepsave = stepsave))
    inc <- pm$traceadd$incidence
    inc <- inc[-seq_len(floor(burnin * length(inc)))]
    lapply(inc, function(M) {
      M <- as.matrix(M)
      dimnames(M) <- list(nd, nd)
      M
    })
  })
  pool <- unlist(map_cores(seq_len(chains), chain, min(cores, chains)),
    recursive = FALSE)
  edgep <- Reduce(`+`, pool) / length(pool)
  pick <- round(seq(1, length(pool), length.out = B))
  fits <- with_edubn_seed(seed + chains, lapply(pick, function(k) {
    g <- bnlearn::empty.graph(nd)
    bnlearn::amat(g) <- pool[[k]]
    draw_fit(g, data, s$iss, dirichlet)
  }))
  one <- function(f) effect_row(f, ev_lo, ev_hi, levels)
  x <- names(ev_lo)
  list(reps = do.call(rbind, map_cores(fits, one, cores)),
    diag = list(edge_prob = edgep, n_pool = length(pool),
      arc = edgep[x, names(levels)], iterations = iterations,
      stepsave = stepsave, chains = chains, burnin = burnin,
      chi = s$iss, prior = s$prior))
}

# Parameters of DAG g drawn from their Dirichlet posterior with
# the BDeu prior of imaginary sample size chi. "log" draws the
# gamma variates on the log scale, so small shapes cannot
# underflow; "floor" is the tutorial's rgamma() floored at
# 1e-300, kept to reproduce its values.
draw_fit <- function(g, data, chi, dirichlet = "log") {
  nd <- names(data)
  dist <- lapply(nd, function(v) {
    pa <- bnlearn::parents(g, v)
    tab <- table(data[, c(v, pa), drop = FALSE])
    r <- dim(tab)[1]
    q <- length(tab) / r
    a <- as.vector(tab) + chi / (r * q)
    if (dirichlet == "floor") {
      x <- array(pmax(stats::rgamma(length(a), a), 1e-300), dim(tab),
        dimnames(tab))
      x <- if (length(pa)) prop.table(x, seq_along(dim(x))[-1]) else
        x / sum(x)
    } else {
      # log G(a) = log G(a + 1) + log(U) / a
      lg <- log(stats::rgamma(length(a), a + 1)) +
        log(stats::runif(length(a))) / a
      m <- matrix(lg, nrow = r)
      m <- exp(sweep(m, 2, apply(m, 2, max)))
      m <- sweep(m, 2, colSums(m), "/")
      x <- array(m, dim(tab), dimnames(tab))
    }
    as.table(x)
  })
  bnlearn::custom.fit(g, stats::setNames(dist, nd))
}
