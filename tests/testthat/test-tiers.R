test_that("hard blacklist matches the tutorial", {
  bl <- tier_blacklist(tut_tiers)
  expect_identical(nrow(bl), as.integer(ref$res$s2$n_bl))
  t_of <- tier_of(tut_tiers)
  expect_true(all(t_of[bl[, "from"]] > t_of[bl[, "to"]]))
})

test_that("soft prior matches the tutorial", {
  sp <- soft_prior(tut_tiers, names(tut_levels), back = 0.05)
  expect_identical(nrow(sp$blacklist), as.integer(ref$res$s2$n_bl_soft))
  expect_identical(nrow(sp$beta) / 2, ref$res$s2$n_beta_pairs)
  expect_true(all(tier_of(tut_tiers)[sp$blacklist[, "to"]] == 1))
  expect_setequal(unique(sp$beta$prob), c(0.45, 0.05))
  expect_error(soft_prior(tut_tiers, names(tut_levels), back = 0.6),
    "strictly between")
})

test_that("bad tiers give clear errors", {
  nodes <- names(tut_levels)
  expect_error(check_tiers(c("EngLC", "GAIFreq"), nodes),
    "must be a list")
  expect_error(check_tiers(list(nodes), nodes), "at least two tiers")
  expect_error(check_tiers(list("EngLC", character(0)), nodes),
    "empty or not character")
  expect_error(check_tiers(list("EngLC", c("EngLC", "GAIFreq")), nodes),
    "one tier only. Repeated: EngLC")
  expect_error(check_tiers(list("EngLC", "Typo"), nodes),
    "not columns of the data: Typo")
  expect_identical(check_tiers(tut_tiers, nodes), tut_tiers)
})
