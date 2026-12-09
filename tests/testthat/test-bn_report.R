test_that("bn_report writes a Word file with Table C1", {
  skip_if_not_installed("officer")
  skip_if_not_installed("flextable")
  f <- tut_bn_fit()
  out <- capture_output(e <- bn_effect(f, "EngLC", "Recognition",
    interval = "none"))
  tmp <- tempfile(fileext = ".docx")
  expect_message(bn_report(f, tmp, effects = e), "Wrote")
  x <- officer::docx_summary(officer::read_docx(tmp))
  txt <- x$text
  expect_true(all(c("Data and settings", "Verification checklist",
    "Table C1. Every pair of nodes") %in% txt))
  arcs <- bnlearn::arcs(f$network)
  expect_true(paste(arcs[1, 1], "→", arcs[1, 2]) %in% txt)
  tc <- table_c1(f)
  expect_equal(nrow(tc), choose(10, 2))
  expect_identical(sum(tc$`In network` == "Yes"), bnlearn::narcs(f$network))
  expect_error(bn_report(f, tmp), "exists")
  expect_error(bn_report(f, sub("docx$", "html", tmp)), "ending in .docx")
})
