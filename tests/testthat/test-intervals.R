# Long reproductions of the tutorial's intervals run only with
# EDUBN_FULL_TESTS=true (several minutes).
skip_full <- function() {
  skip_on_cran()
  if (!identical(Sys.getenv("EDUBN_FULL_TESTS"), "true"))
    skip("Set EDUBN_FULL_TESTS=true to run the full interval tests.")
}

test_that("control settings are checked", {
  f <- quick_fit(R = 5)
  expect_error(bn_effect(f, "EngLC", seed = 1, control = list(foo = 1)),
    "Unknown `control`")
  expect_error(bn_effect(f, "EngLC", seed = 1, control = list(chains = 0)),
    "control\\$chains")
  expect_error(bn_effect(f, "EngLC", seed = 1, control = list(burnin = 1)),
    "control\\$burnin")
  expect_error(bn_effect(f, "EngLC", interval = "pipeline"), "Set `seed`")
})

test_that("pipeline interval follows the tutorial's streams", {
  skip_on_cran()
  f <- quick_fit(R = 10)
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(6)
  state <- get(".Random.seed", globalenv())
  kind <- RNGkind()
  before <- search()
  out <- capture_output(e <- bn_effect(f, "EngLC", c("ErrorDetect",
    "Recognition"), interval = "pipeline", B = 3, seed = 11,
    control = list(R_inner = 6)))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(RNGkind(), kind)
  expect_identical(search(), before)
  r <- attr(e, "replicates")
  dg <- attr(e, "diagnostics")
  expect_identical(dim(r), c(3L, 4L))
  expect_length(dg$arcs, 3)
  expect_match(squish(out), "overconfident about structure")

  # Replicate 2 by hand, as in osf/R/07_uncertainty.R
  d <- f$data$data
  rr <- withr::with_seed(11, {
    s <- get(".Random.seed", globalenv())
    s <- parallel::nextRNGStream(parallel::nextRNGStream(s))
    assign(".Random.seed", s, envir = globalenv())
    db <- d[sample.int(nrow(d), replace = TRUE), ]
    rownames(db) <- NULL
    b <- bnlearn::boot.strength(db, R = 6, algorithm = "tabu",
      cpdag = TRUE, algorithm.args = list(blacklist = f$data$blacklist,
        score = "bde", iss = 10))
    a <- suppressWarnings(bnlearn::averaged.network(b))
    g <- tryCatch(bnlearn::cextend(a), error = function(e)
      bnlearn::pdag2dag(a, ordering = names(d)))
    fb <- bnlearn::bn.fit(g, db, method = "bayes", iss = 10)
    p1 <- pdo(fb, list(EngLC = "Inherited"), "Recognition", "Correct")
    p0 <- pdo(fb, list(EngLC = "NotInherited"), "Recognition", "Correct")
    p1 / p0
  }, .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection")
  expect_equal(r[2, "RR.Recognition"], rr, tolerance = 1e-12,
    ignore_attr = TRUE)

  skip_on_os("windows")
  out2 <- capture_output(e2 <- bn_effect(f, "EngLC", c("ErrorDetect",
    "Recognition"), interval = "pipeline", B = 3, seed = 11, cores = 2,
    control = list(R_inner = 6)))
  expect_identical(attr(e2, "replicates"), r)
})

test_that("Dirichlet draws: log scale and the tutorial's floor", {
  d <- dat()$data
  g <- tut_fit()$dag
  f1 <- withr::with_seed(3, draw_fit(g, d, 10, "log"))
  for (v in names(d)) {
    cp <- stats::coef(f1[[v]])
    expect_false(anyNA(cp))
    m <- matrix(cp, nrow = dim(cp)[1])
    expect_equal(colSums(m), rep(1, ncol(m)))
  }
  # The floor version is the tutorial's draw_fit()
  f2 <- withr::with_seed(3, draw_fit(g, d, 10, "floor"),
    .rng_kind = "L'Ecuyer-CMRG")
  ref_fit <- withr::with_seed(3, {
    dist <- lapply(names(d), function(v) {
      pa <- bnlearn::parents(g, v)
      tab <- table(d[, c(v, pa), drop = FALSE])
      r <- dim(tab)[1]; q <- length(tab) / r
      a <- as.vector(tab) + 10 / (r * q)
      x <- array(pmax(rgamma(length(a), a), 1e-300), dim(tab), dimnames(tab))
      as.table(if (length(pa)) prop.table(x, seq_along(dim(x))[-1]) else
        x / sum(x))
    })
    bnlearn::custom.fit(g, stats::setNames(dist, names(d)))
  }, .rng_kind = "L'Ecuyer-CMRG")
  for (v in names(d))
    expect_identical(stats::coef(f2[[v]]), stats::coef(ref_fit[[v]]))
  # Tiny shapes do not underflow on the log scale
  big <- withr::with_seed(1, draw_fit(g, d, 1e-4, "log"))
  expect_false(anyNA(unlist(lapply(names(d), function(v)
    stats::coef(big[[v]])))))
})

test_that("BMA interval runs, respects the blacklist, no side effects", {
  skip_on_cran()
  skip_if_not_installed("BiDAG")
  f <- quick_fit(R = 5)
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(8)
  state <- get(".Random.seed", globalenv())
  before <- search()
  ctl <- list(iterations = 2000, stepsave = 20)
  out <- capture_output(e <- bn_effect(f, "EngLC", "Recognition",
    interval = "bma", B = 20, seed = 4, control = ctl))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(search(), before)
  dg <- attr(e, "diagnostics")
  bl <- f$data$blacklist
  expect_true(all(dg$edge_prob[cbind(bl[, "from"], bl[, "to"])] == 0))
  expect_identical(dim(attr(e, "replicates")), c(20L, 2L))
  expect_match(squish(out), "Bayesian model averaging, partition MCMC")
  skip_on_os("windows")
  out2 <- capture_output(e2 <- bn_effect(f, "EngLC", "Recognition",
    interval = "bma", B = 20, seed = 4, control = ctl, cores = 2))
  expect_identical(attr(e2, "replicates"), attr(e, "replicates"))
})

test_that("BMA needs the BDe score", {
  skip_on_cran()
  out <- capture_output(f <- bn_learn(dat(), score = "bic", R = 3, seed = 1))
  expect_error(bn_effect(f, "EngLC", interval = "bma", seed = 1),
    "uses the BDe score")
})

test_that("full pipeline interval reproduces the tutorial (method b)", {
  skip_full()
  f <- full_fit()
  Y <- names(tut_Y)
  s7 <- ref$res$s7
  cores <- if (.Platform$OS.type == "windows") 1 else 4
  out <- capture_output(e <- bn_effect(f, "EngLC", Y, interval = "pipeline",
    seed = ref$seeds[["full"]], cores = cores))
  expect_equal(rbind(e$RR_lower, e$RR_median, e$RR_upper),
    unname(s7$ivl$b[, Y]), tolerance = 1e-12, ignore_attr = TRUE)
  dg <- attr(e, "diagnostics")
  expect_equal(stats::quantile(dg$arcs, c(0, .5, 1), names = FALSE),
    s7$arcs_b)
  expect_equal(stats::quantile(dg$rows, c(0, .5, 1), names = FALSE),
    s7$rows_b)
  expect_equal(dg$repaired, s7$repaired_b)
  expect_equal(unname(dg$arc), unname(s7$lc_b))
  expect_equal(e$RR_one, unname(s7$one_b[Y]))
})

test_that("BMA reproduces the tutorial with its Dirichlet draws (method d)", {
  skip_full()
  skip_if_not_installed("BiDAG")
  f <- full_fit()
  Y <- names(tut_Y)
  s7 <- ref$res$s7
  lv <- outcome_levels(f$data$data, Y, NULL)
  cores <- if (.Platform$OS.type == "windows") 1 else 2
  iv <- interval_bma(f, list(EngLC = "NotInherited"),
    list(EngLC = "Inherited"), lv, 1000, 1e5, 50, 2, 0.2,
    ref$seeds[["bma1"]], cores, dirichlet = "floor")
  expect_identical(iv$diag$n_pool, s7$n_pool)
  expect_equal(unname(iv$diag$arc), unname(s7$edgep_lc), tolerance = 1e-12)
  ep <- iv$diag$edge_prob
  expect_identical(sum((ep + t(ep))[upper.tri(ep)] > 0.5), s7$adj_half)
  q <- apply(iv$reps[, paste0("RR.", Y)], 2, pci)
  expect_equal(unname(q), unname(s7$ivl$d[, Y]), tolerance = 1e-12)
  expect_equal(unname(colMeans(abs(iv$reps[, paste0("RR.", Y)] - 1) < 1e-9)),
    unname(s7$one_d[Y]))
})
