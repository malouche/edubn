test_that("bn_ask checks its input", {
  f <- quick_fit(R = 5)
  expect_error(bn_ask(dat(), "leverage"), "must come from bn_learn")
  expect_error(bn_ask(f, "nonsense"), "should be one of")
  expect_error(bn_ask(f, "decoupling", z = "EngLC", seed = 1), "needs `x`")
  expect_error(bn_ask(f, "decoupling", x = "EngLC", seed = 1), "needs `z`")
  expect_error(bn_ask(f, "decoupling", x = "EngLC", z = "FamilyEcon"),
    "Set `seed`")
  expect_error(bn_ask(f, "decoupling", x = "EngLC", z = "EngLC", seed = 1),
    "must differ")
  expect_error(bn_ask(f, "channel_exclusivity", x = "EngLC",
    outcomes = c("Metacog", "EngLC")), "cannot also be")
  expect_error(bn_ask(f, "compensability", x = "EngLC", z = "FamilyEcon",
    a = list(EngLC = "Inherited")), "named lists setting both")
})

test_that("interventional questions reproduce the tutorial", {
  f <- tut_bn_fit()
  Y <- names(tut_Y)
  s6 <- ref$res$s6
  before <- search()
  out <- capture_output(ch <- bn_ask(f, "channel_exclusivity", x = "EngLC",
    outcomes = Y))
  v <- ch$value
  expect_equal(rbind(v$arc, v$indirect_paths, v$TE, v$direct, v$indirect,
    v$cde_min, v$cde_max), unname(s6$channel), tolerance = 1e-9,
    ignore_attr = TRUE)
  expect_match(squish(out), "-.073 to .876", fixed = TRUE)
  expect_false(grepl("-.000", out, fixed = TRUE))

  out <- capture_output(cp <- bn_ask(f, "compensability", x = "EngLC",
    z = "FamilyEcon", outcomes = "Metacog"))
  expect_identical(cp$a, list(EngLC = "Inherited", FamilyEcon = "Comfortable"))
  expect_identical(cp$b, list(EngLC = "NotInherited", FamilyEcon = "VeryComf"))
  expect_equal(unlist(cp$value[c("p_a", "p_b", "RD", "RR")]),
    s6$comp, tolerance = 1e-9, ignore_attr = TRUE)
  expect_match(squish(out), "Both are roots of the network")

  out <- capture_output(lv <- bn_ask(f, "leverage", x = c("EngLC",
    "FamilyEcon", "SchoolType", "SchoolLang"), outcomes = Y))
  expect_identical(lv$value$x, s6$leverage$x)
  expect_identical(lv$value$y, s6$leverage$y)
  expect_equal(as.matrix(lv$value[c("p_lo", "p_hi", "RD", "RR")]),
    as.matrix(s6$leverage[c("p_lo", "p_hi", "RD", "RR")]),
    tolerance = 1e-9, ignore_attr = TRUE)
  expect_match(squish(out), "within-tier orientation SchoolType -> SchoolLang",
    fixed = TRUE)
  expect_identical(search(), before)
})

test_that("testing questions reproduce the tutorial", {
  skip_on_cran()
  f <- tut_bn_fit()
  Y <- names(tut_Y)
  s5 <- ref$res$s5
  out <- capture_output(dc <- bn_ask(f, "decoupling", x = "EngLC",
    z = "FamilyEcon", seed = ref$seeds[["decouple"]]))
  expect_equal(dc$value$p_perm, s5$decouple[["p"]], tolerance = 1e-12)
  expect_true(dc$value$dsep)
  expect_match(squish(out), "both are in the same tier")
  out <- capture_output(sc <- bn_ask(f, "screening_off", x = "FamilyEcon",
    z = "EngLC", outcomes = Y, seed = ref$seeds[["screen"]]))
  expect_equal(sc$value$p_x_given_z, unname(s5$screen["p_econ_given_LC", ]),
    tolerance = 1e-12)
  expect_equal(sc$value$p_z_given_x, unname(s5$screen["p_LC_given_econ", ]),
    tolerance = 1e-12)
  expect_identical(sc$value$dsep_x_given_z,
    as.logical(s5$screen["dsep_econ", ]))
  expect_match(squish(out), "33% to 42% of expected counts are below 5",
    fixed = TRUE)
})

test_that("full fit: decoupling strength and access row", {
  skip_on_cran()
  f <- full_fit()
  out <- capture_output(dc <- bn_ask(f, "decoupling", x = "EngLC",
    z = "FamilyEcon", B = 100, seed = 1))
  expect_equal(dc$value$strength, ref$res$s5$decouple[["strength"]])
  out <- capture_output(ac <- bn_ask(f, "access_vs_engagement",
    x = "GAIFreq"))
  acc <- ref$res$s3$access
  expect_identical(ac$value$adjacent, acc$adjacent)
  expect_identical(ac$value$top, acc$top)
  expect_equal(ac$value$strength, acc$strength)
  expect_equal(ac$value$threshold, acc$threshold)
  expect_match(squish(out), "within .05 of it", fixed = TRUE)
})

test_that("leverage defaults to every variable outside the last tier", {
  f <- tut_bn_fit()
  out <- capture_output(lv <- bn_ask(f, "leverage", outcomes = "Metacog"))
  expect_identical(lv$value$x, unlist(tut_tiers[1:3]))
})
