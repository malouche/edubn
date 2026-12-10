test_that("bn_data reads the synthetic file and builds the blacklist", {
  expect_output(d <- bn_data(syn_file(), tut_tiers, levels = tut_levels),
    "92 complete cases of 92 rows \\(0 dropped\\), 10 variables in 4 tiers")
  expect_s3_class(d, "bn_data")
  expect_identical(d$data, syn_data())
  expect_identical(nrow(d$blacklist), as.integer(ref$res$s2$n_bl))
  expect_identical(d$n_cells, ref$res$s1$n_cells)
  # P5: at n = 92 only the 7-node strong design reaches the skeleton
  expect_identical(d$support$level, rep("none", 3))
  expect_identical(support_lookup(92, 7)$level[3], "skeleton")
})

test_that("bn_data drops incomplete rows and extra columns, with notes", {
  x <- syn_data()
  x$school_id <- rep(1:23, each = 4)
  x$Metacog[c(3, 10, 40)] <- NA
  out <- capture_output(d <- bn_data(x, tut_tiers))
  expect_identical(d$n, 89L)
  expect_identical(d$n_dropped, 3L)
  expect_identical(d$clustered, "school_id")
  expect_match(out, "look like a cluster")
  expect_match(out, "Dropped 1 column")
  expect_false("school_id" %in% names(d$data))
})

test_that("bn_data converts characters and reports sparse levels", {
  x <- utils::read.csv(syn_file())
  out <- capture_output(d <- bn_data(x, tut_tiers))
  expect_match(out, "Converted to factors with sorted levels")
  expect_identical(levels(d$data$EngLC), c("Inherited", "NotInherited"))
  expect_true(all(d$sparse$count < 5))
})

test_that("bn_data gives clear errors", {
  x <- syn_data()
  x$GAIFreq <- seq_len(nrow(x)) / 7
  expect_error(bn_data(x, tut_tiers), "numeric with 92 distinct values")
  expect_error(bn_data(syn_data(), list("EngLC", "Nope")),
    "not columns of the data: Nope")
  expect_error(bn_data(syn_data(), tut_tiers,
    levels = list(EngLC = c("Inherited"))), "values not listed")
  x <- syn_data(); x$Verify[] <- "Few"
  expect_error(bn_data(x, tut_tiers), "single value")
  expect_error(bn_data(1:3, tut_tiers), "data frame or the path")
  expect_error(bn_data("no_such_file.csv", tut_tiers), "File not found")
})

test_that("support lookup is conservative off the grid", {
  s <- support_lookup(120, 9)
  expect_identical(attr(s, "n_grid"), 92L)
  expect_identical(attr(s, "p_grid"), 10L)
  s <- support_lookup(40, 10)
  expect_true(all(s$level == "none"))
  expect_match(format_support(s)[1], "below the smallest")
  expect_match(paste(format_support(support_lookup(92, 20)),
    collapse = " "), "beyond the simulated range")
})

test_that("bn_data(verbose = FALSE) prints nothing", {
  f <- system.file("extdata", "synthetic_aucgai_n92.csv", package = "edubn")
  tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
    "GAIFreq",
    c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
  expect_silent(d <- bn_data(f, tiers, verbose = FALSE))
  expect_s3_class(d, "bn_data")
})
