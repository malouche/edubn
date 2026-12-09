test_that("bn_effect checks its input", {
  f <- quick_fit(R = 5)
  expect_error(bn_effect(dat(), "EngLC", seed = 1), "must come from bn_learn")
  expect_error(bn_effect(f, "EngLC", interval = "bma", seed = 1),
    "not available yet")
  expect_error(bn_effect(f, "Foo", seed = 1), "Not variables")
  expect_error(bn_effect(f, c("EngLC", "FamilyEcon"), seed = 1),
    "one variable name")
  expect_error(bn_effect(f, "EngLC", "EngLC", seed = 1), "cannot also be")
  expect_error(bn_effect(f, "EngLC", contrast = c("Inherited", "Yes"),
    seed = 1), "two different levels")
  expect_error(bn_effect(f, "EngLC", "Metacog", levels = c(Metacog = "Mid"),
    seed = 1), "not a level of Metacog")
  expect_error(bn_effect(f, "EngLC", "Metacog"), "Set `seed`")
})

test_that("exact effects, conditioning against do(), defaults", {
  f <- tut_bn_fit()
  Y <- names(tut_Y)
  out <- capture_output(e <- bn_effect(f, "EngLC", Y, interval = "none"))
  expect_identical(e$level, unname(tut_Y[Y]))   # last levels by default
  expect_equal(e$RR, unname(ref$res$s6$q_hat[Y]), tolerance = 1e-9)
  expect_equal(e$RD, unname(ref$res$s6$channel["TE", Y]), tolerance = 1e-9)
  expect_equal(e$p_lo_cond, e$p_lo, tolerance = 1e-12)  # a root
  expect_match(squish(out), "has no parents in the network")
  # Default outcomes: the last tier
  out <- capture_output(e2 <- bn_effect(f, "EngLC", interval = "none"))
  expect_identical(e2$outcome, tut_tiers[[4]])
  # A node with parents: conditioning and do() differ (Section 6)
  out <- capture_output(e3 <- bn_effect(f, "SchoolLang", "Recognition",
    contrast = c("Arabic", "English"), interval = "none"))
  s6 <- ref$res$s6
  expect_equal(c(e3$p_hi_cond, e3$p_lo_cond), unname(s6$lang_cond),
    tolerance = 1e-9)
  expect_equal(c(e3$p_hi, e3$p_lo), unname(s6$lang_do), tolerance = 1e-9)
  expect_match(squish(out), "RD by conditioning: Recognition -.173",
    fixed = TRUE)
  expect_match(squish(out), "Recognition = Correct .621 .618 -.004",
    fixed = TRUE)
})

test_that("E-values", {
  expect_equal(e_value(1.7), 1.7 + sqrt(1.7 * 0.7))
  expect_equal(e_value(0.5), 2 + sqrt(2))
  expect_identical(e_value(1), 1)
  expect_identical(e_value_ci(1.7, 0.96, 2.58), 1)
  expect_equal(e_value_ci(1.8, 1.29, 2.43), e_value(1.29))
  expect_equal(e_value_ci(0.5, 0.3, 0.8), e_value(0.8))
})

test_that("fixed interval: no side effects, cores, no-path outcomes", {
  skip_on_cran()
  f <- tut_bn_fit()
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(5)
  state <- get(".Random.seed", globalenv())
  kind <- RNGkind()
  before <- search()
  out <- capture_output(e <- bn_effect(f, "GAIFreq",
    c("Production", "Recognition"), B = 20, seed = 7))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(RNGkind(), kind)
  expect_identical(search(), before)
  expect_identical(e$paths, c(1, 0))
  r <- attr(e, "replicates")
  expect_identical(dim(r), c(20L, 4L))
  expect_true(all(abs(r[, "RR.Recognition"] - 1) < 1e-9))
  expect_match(squish(out), "No directed path from GAIFreq to Recognition")
  skip_on_os("windows")
  out2 <- capture_output(e2 <- bn_effect(f, "GAIFreq",
    c("Production", "Recognition"), B = 20, seed = 7, cores = 2))
  expect_identical(attr(e2, "replicates"), r)
})

test_that("fixed interval reproduces the tutorial (method a)", {
  skip_on_cran()
  f <- tut_bn_fit()
  Y <- names(tut_Y)
  cores <- if (.Platform$OS.type == "windows") 1 else 2
  out <- capture_output(e <- bn_effect(f, "EngLC", Y,
    seed = ref$seeds[["param"]], cores = cores))
  a <- ref$res$s7$ivl$a[, Y]
  expect_equal(rbind(e$RR_lower, e$RR_median, e$RR_upper), unname(a),
    tolerance = 1e-12, ignore_attr = TRUE)
  expect_match(squish(out), "ErrorDetect = Detected .244 .415 .171 1.70 0.96 to 2.58",
    fixed = TRUE)
})
