test_that("bn_ci_test checks its input", {
  d <- dat()
  expect_error(bn_ci_test(syn_data(), "EngLC", "FamilyEcon", seed = 1),
    "must come from")
  expect_error(bn_ci_test(d, "EngLC", "FamilyEcon"), "Set `seed`")
  expect_error(bn_ci_test(d, "EngLC", "Foo", seed = 1), "Not variables")
  expect_error(bn_ci_test(d, "EngLC", "EngLC", seed = 1), "distinct")
  expect_error(bn_ci_test(d, "EngLC", "Metacog", z = "EngLC", seed = 1),
    "distinct")
  expect_error(bn_ci_test(d, c("EngLC", "Metacog"), "FamilyEcon",
    z = list("SchoolType"), seed = 1), "one conditioning set per test")
  expect_error(bn_ci_test(d, "EngLC", "FamilyEcon", B = 0, seed = 1), "`B`")
})

test_that("decoupling test reproduces the tutorial", {
  d <- dat()
  out <- capture_output(r <- bn_ci_test(d, "EngLC", "FamilyEcon",
    seed = ref$seeds[["decouple"]]))
  expect_equal(r$p_perm, ref$res$s5$decouple[["p"]], tolerance = 1e-12)
  expect_true(is.na(r$dsep))
  expect_false(grepl("d-sep", out))
})

test_that("screening-off tests reproduce the tutorial", {
  skip_on_cran()
  d <- dat()
  Y <- names(tut_Y)
  s5 <- ref$res$s5
  out <- capture_output(r <- bn_ci_test(d, x = rep(Y, each = 2),
    y = rep(c("FamilyEcon", "EngLC"), 4),
    z = as.list(rep(c("EngLC", "FamilyEcon"), 4)),
    seed = ref$seeds[["screen"]]))
  expect_equal(r$p_perm, c(s5$screen[1:2, ]), tolerance = 1e-12)
  expect_equal(r$p_asym, c(s5$asym[1:2, ]), tolerance = 1e-12)
  expect_equal(r$df, c(s5$asym[3:4, ]))
  expect_equal(r$low_expected, c(s5$low_exp), tolerance = 1e-12)
  expect_match(squish(out), "the asymptotic p-value is unreliable",
    fixed = TRUE)
  expect_match(out, "<.001", fixed = TRUE)
  # d-separation in the tutorial's network
  f <- quick_fit(R = 5)
  f$network <- tut_fit()$dag
  out <- capture_output(r2 <- bn_ci_test(f, x = rep(Y, each = 2),
    y = rep(c("FamilyEcon", "EngLC"), 4),
    z = as.list(rep(c("EngLC", "FamilyEcon"), 4)), B = 10, seed = 1))
  expect_identical(r2$dsep, as.logical(c(s5$screen[3:4, ])))
})

test_that("fit input gives d-separation and strength; no side effects", {
  f <- quick_fit(R = 5)
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(3)
  state <- get(".Random.seed", globalenv())
  kind <- RNGkind()
  out <- capture_output(r <- bn_ci_test(f, "Verify", c("EngLC", "GAIFreq"),
    z = c("Metacog", "Recognition"), B = 2000, seed = 4))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(RNGkind(), kind)
  expect_identical(r$z, rep("Metacog, Recognition", 2))
  for (i in 1:2) {
    expect_identical(r$dsep[i], bnlearn::dsep(f$network, "Verify", r$y[i],
      c("Metacog", "Recognition")))
    bs <- f$strength
    expect_identical(r$strength[i],
      bs$strength[bs$from == "Verify" & bs$to == r$y[i]])
  }
  # Same seed, same p-values; tests run on one stream in order
  out2 <- capture_output(r3 <- bn_ci_test(f, "Verify", "EngLC",
    z = c("Metacog", "Recognition"), B = 2000, seed = 4))
  expect_identical(r3$p_perm, r$p_perm[1])
  expect_equal(r$mc_se, sqrt(r$p_perm * (1 - r$p_perm) / 2000))
})

test_that("share of small expected counts", {
  d <- dat()$data
  m <- table(d$GAIFreq, d$EngLC)
  e <- outer(rowSums(m), colSums(m)) / sum(m)
  expect_identical(low_expected(d, "EngLC", "GAIFreq", character(0)),
    mean(e < 5))
  # Two conditioning variables: strata are their combinations,
  # empty ones included
  s <- interaction(d$SchoolType, d$SchoolLang, drop = FALSE)
  ex <- unlist(lapply(levels(s), function(l) {
    m <- table(d$Metacog[s == l], d$EngLC[s == l])
    outer(rowSums(m), colSums(m)) / max(sum(m), 1)
  }))
  expect_identical(low_expected(d, "EngLC", "Metacog",
    c("SchoolType", "SchoolLang")), mean(ex < 5))
})
