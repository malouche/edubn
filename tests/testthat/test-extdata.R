test_that("the synthetic n = 92 file is shipped unchanged", {
  f <- system.file("extdata", "synthetic_aucgai_n92.csv",
    package = "edubn")
  expect_true(nzchar(f))
  expect_identical(unname(tools::md5sum(f)),
    "8ea06d8a95168518ba0e7166136e8f3e")
  d <- utils::read.csv(f)
  expect_identical(dim(d), c(92L, 10L))
  expect_false(anyNA(d))
})
