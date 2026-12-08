test_that("exact do() values reproduce the tutorial to 1e-9", {
  tf <- tut_fit(); fit <- tf$fit; dag <- tf$dag
  s6 <- ref$res$s6
  # Risk ratios under do(EngLC) and compensability
  rr <- vapply(names(tut_Y), function(y)
    pdo(fit, list(EngLC = "Inherited"), y, tut_Y[[y]]) /
      pdo(fit, list(EngLC = "NotInherited"), y, tut_Y[[y]]), 0)
  expect_equal(rr, s6$q_hat[names(tut_Y)], tolerance = 1e-9)
  p_a <- pdo(fit, list(EngLC = "Inherited", FamilyEcon = "Comfortable"),
    "Metacog", "High")
  p_b <- pdo(fit, list(EngLC = "NotInherited", FamilyEcon = "VeryComf"),
    "Metacog", "High")
  expect_equal(c(p_a, p_b, p_a - p_b, p_a / p_b), unname(s6$comp),
    tolerance = 1e-9)
  # Leverage table
  X <- list(EngLC = c("NotInherited", "Inherited"),
    FamilyEcon = c("Modest", "VeryComf"),
    SchoolType = c("Public", "International"),
    SchoolLang = c("Arabic", "English"))
  L <- s6$leverage
  p_lo <- mapply(function(x, y) pdo(fit, stats::setNames(list(X[[x]][1]),
    x), y, tut_Y[[y]]), L$x, L$y)
  p_hi <- mapply(function(x, y) pdo(fit, stats::setNames(list(X[[x]][2]),
    x), y, tut_Y[[y]]), L$x, L$y)
  expect_equal(unname(p_lo), L$p_lo, tolerance = 1e-9)
  expect_equal(unname(p_hi), L$p_hi, tolerance = 1e-9)
  expect_true(not_attached())
})

test_that("conditioning vs do(): SchoolLang -> Recognition", {
  fit <- tut_fit()$fit
  s6 <- ref$res$s6
  lang <- function(p) c(
    English = p(fit, list(SchoolLang = "English"), "Recognition",
      "Correct"),
    Arabic = p(fit, list(SchoolLang = "Arabic"), "Recognition",
      "Correct"))
  lc <- lang(pcond); ld <- lang(pdo)
  expect_equal(lc, s6$lang_cond, tolerance = 1e-9)
  expect_equal(ld, s6$lang_do, tolerance = 1e-9)
  expect_equal(round(unname(diff(lc)), 3), 0.173)
  expect_equal(round(unname(diff(ld)), 3), 0.004)
  # For a root, conditioning and do() coincide
  gap <- max(abs(vapply(names(tut_Y), function(y)
    pcond(fit, list(EngLC = "Inherited"), y, tut_Y[[y]]) -
      pdo(fit, list(EngLC = "Inherited"), y, tut_Y[[y]]), 0)))
  expect_lt(gap, 1e-12)
  expect_true(not_attached())
})

test_that("channel decomposition and CDE range reproduce the tutorial", {
  tf <- tut_fit(); fit <- tf$fit; dag <- tf$dag
  ch <- vapply(names(tut_Y), function(y) {
    lv <- tut_Y[[y]]
    p0 <- pdo(fit, list(EngLC = "NotInherited"), y, lv)
    te <- pdo(fit, list(EngLC = "Inherited"), y, lv) - p0
    de <- pdo_edge(fit, "EngLC", y, lv, "Inherited", "NotInherited") - p0
    arc <- y %in% bnlearn::children(dag, "EngLC")
    c(arc = arc, indirect_paths = n_paths(dag, "EngLC", y) - arc,
      TE = te, direct = de, indirect = te - de,
      cde = cde_range(fit, dag, "EngLC", c("NotInherited", "Inherited"),
        y, lv))
  }, numeric(7))
  expect_equal(unname(ch), unname(ref$res$s6$channel), tolerance = 1e-9)
  expect_true(not_attached())
})

test_that("mediators and path counts", {
  dag <- tut_fit()$dag
  expect_true("Metacog" %in% mediators(dag, "FamilyEcon", "Verify"))
  expect_identical(mediators(dag, "GAIFreq", "Metacog"), character(0))
  expect_identical(n_paths(dag, "Verify", "Verify"), 1)
  expect_identical(n_paths(dag, "GAIFreq", "EngLC"), 0)
})

test_that("gRain queries never change the search path", {
  fit <- tut_fit()$fit
  before <- search()
  p <- pdo(fit, list(EngLC = "Inherited"), "Verify", "Multi")
  expect_identical(search(), before)
  # A caller who attached gRbase keeps it
  suppressPackageStartupMessages(library(gRbase))
  on.exit(detach("package:gRbase", character.only = TRUE))
  pdo(fit, list(EngLC = "Inherited"), "Verify", "Multi")
  expect_true("package:gRbase" %in% search())
})
