test_that("bn_sensitivity checks its input", {
  d <- dat()
  expect_error(bn_sensitivity(d), "must come from bn_learn")
  f <- quick_fit(R = 5)
  expect_error(bn_sensitivity(f, settings = "tabu, BDe iss 3"),
    "Unknown setting")
  expect_error(bn_sensitivity(f, settings = list(list(algorithm = "tabu"))),
    "named")
  expect_error(bn_sensitivity(f, settings = list(a = list(algorithm = "foo"))),
    "Unknown algorithm")
  expect_error(bn_sensitivity(f, seed = 1.5), "Set `seed`")
  expect_error(bn_sensitivity(f, R = 1), "`R`")
})

test_that("short run: arc table, reuse of the fit, no side effects", {
  skip_on_cran()
  f <- quick_fit(R = 20)
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(2)
  state <- get(".Random.seed", globalenv())
  kind <- RNGkind()
  before <- search()
  st <- c("tabu, BDe iss 10", "tabu, BIC", "PC-stable", "MMHC")
  out <- capture_output(s <- bn_sensitivity(f, settings = st))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(RNGkind(), kind)
  expect_identical(search(), before)

  # The fit's own setting is not relearned
  expect_identical(s$info$reused, "tabu, BDe iss 10")
  expect_identical(s$networks[["tabu, BDe iss 10"]], f$network)
  expect_match(squish(out), "is the fitted network itself", fixed = TRUE)
  # ... unless the seed differs
  out2 <- capture_output(s2 <- bn_sensitivity(f, settings = st[1:2],
    seed = 5))
  expect_null(s2$info$reused)

  # Arc table is consistent with the networks
  a <- s$arcs
  expect_identical(a$n_settings, as.numeric(rowSums(a[st])))
  for (nm in st) {
    A <- bnlearn::arcs(s$networks[[nm]])
    expect_setequal(paste(a$from, a$to)[a[[nm]]], paste(A[, 1], A[, 2]))
    expect_identical(s$table$arcs[s$table$setting == nm], nrow(A))
  }
  expect_identical(sum(a$in_fit), bnlearn::narcs(f$network))
  expect_true(all(a$n_adjacent >= a$n_settings))
  i <- which(a$from == "EngLC" & a$to == "Recognition")
  b <- s$boot[["tabu, BIC"]]
  expect_identical(s$strength[i, "tabu, BIC"],
    b$strength[b$from == "EngLC" & b$to == "Recognition"])

  # Constraint-based settings use the same resamples as boot.strength()
  bs <- suppressWarnings(withr::with_seed(f$settings$seed,
    bnlearn::boot.strength(f$data$data, R = 20, algorithm = "pc.stable",
      cpdag = TRUE, algorithm.args = list(blacklist = f$data$blacklist)),
    .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"))
  expect_equal(as.data.frame(s$boot[["PC-stable"]]), as.data.frame(bs),
    ignore_attr = TRUE)
  expect_true(s$conflicts[["PC-stable"]] >= 0)
  expect_identical(s$conflicts[["MMHC"]], 0L)
})

test_that("full run reproduces the tutorial's sensitivity table", {
  skip_on_cran()
  f <- quick_fit(R = 2)
  st <- c("tabu, BDe iss 10", "tabu, BDe iss 1", "tabu, BDe iss 20",
    "tabu, BIC", "hill climbing, BDe iss 10")
  cores <- if (.Platform$OS.type == "windows") 1 else 2
  out <- capture_output(s <- bn_sensitivity(f, settings = st, R = 500,
    seed = ref$seeds[["sens"]], cores = cores))
  Y <- names(tut_Y)
  mine <- t(vapply(st, function(nm) {
    g <- s$networks[[nm]]
    b <- s$boot[[nm]]
    c(threshold = s$table$threshold[s$table$setting == nm],
      arcs = bnlearn::narcs(g),
      lc_arcs = sum(Y %in% bnlearn::children(g, "EngLC")),
      vapply(Y, function(y) b$strength[b$from == "EngLC" & b$to == y], 0))
  }, numeric(7)))
  expect_equal(unname(mine), unname(ref$res$s3$sens), tolerance = 1e-12)
})
