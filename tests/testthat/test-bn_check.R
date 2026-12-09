test_that("bn_check reproduces the tutorial's verification values", {
  skip_on_cran()
  f <- full_fit()
  s9 <- ref$res$s9
  A <- bnlearn::arcs(f$network)
  out <- capture_output(ck <- bn_check(f,
    reported_arcs = paste(A[, 1], "->", A[, 2])))
  expect_identical(nrow(ck), 12L)
  expect_identical(attr(ck, "rebuild"), s9$rebuild)
  expect_identical(length(f$at_threshold), as.integer(s9$at_thr))
  expect_identical(nrow(f$dropped), s9$dropped)
  expect_equal(stats::setNames(f$orientation$direction,
    paste(f$orientation$from, "->", f$orientation$to)), s9$dir_within)
  st <- stats::setNames(ck$status, ck$check)
  expect_identical(st[["Complete arc list"]], "ok")
  expect_identical(st[["Cycle avoidance"]], "flag")
  expect_identical(st[["Threshold"]], "flag")
  expect_identical(st[["Coding"]], "manual")
  expect_match(squish(out), "exactly at it, so dropped: SchoolLang - Production",
    fixed = TRUE)
  # A wrong arc list is flagged
  out <- capture_output(ck2 <- bn_check(f, reported_arcs = c(
    paste(A[-1, 1], "->", A[-1, 2]), "Verify -> EngLC")))
  expect_identical(ck2$status[ck2$check == "Complete arc list"], "flag")
  expect_match(ck2$finding[7], "Reported but not in the network: Verify -> EngLC",
    fixed = TRUE)
})

test_that("bn_check flags masking, tests and fixed intervals", {
  f <- tut_bn_fit()
  out <- capture_output(e <- bn_effect(f, "EngLC", "Recognition",
    interval = "none"))
  out <- capture_output(t <- bn_ci_test(f, "EngLC", "FamilyEcon", B = 100,
    seed = 1))
  out <- capture_output(ck <- bn_check(f, tests = t, effects = e))
  st <- stats::setNames(ck$status, ck$check)
  expect_identical(st[["Independence tests"]], "ok")
  expect_identical(st[["Power and uncertainty"]], "flag")
  expect_identical(st[["Masked functions"]], "ok")
  # The caller attaches gRbase after bnlearn: flagged
  withr::local_package("bnlearn")
  withr::local_package("gRbase")
  out <- capture_output(ck2 <- bn_check(f))
  expect_identical(ck2$status[ck2$check == "Masked functions"], "flag")
  expect_error(bn_check(f, tests = list(1)), "bn_ci_test")
})
