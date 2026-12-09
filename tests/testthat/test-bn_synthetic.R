test_that("bn_synthetic draws reproducibly and counts disclosure", {
  f <- tut_bn_fit()
  withr::local_preserve_seed()
  set.seed(4)
  state <- get(".Random.seed", globalenv())
  out <- capture_output(s <- bn_synthetic(f, seed = 3))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(dim(s$data), c(92L, 10L))
  expect_identical(names(s$data), names(f$data$data))
  out2 <- capture_output(s2 <- bn_synthetic(f, seed = 3))
  expect_identical(s$data, s2$data)
  d <- s$disclosure
  key <- function(df) do.call(paste, c(lapply(df, as.character), sep = "|"))
  expect_identical(d$matches, sum(key(s$data) %in% key(f$data$data)))
  expect_identical(d$reproduced, sum(key(f$data$data) %in% key(s$data)))
  # Expected matches: probabilities of the real patterns from the full joint
  grid <- expand.grid(lapply(f$data$data, levels))
  p <- exp(stats::logLik(f$fitted, grid, by.sample = TRUE))
  expect_equal(sum(p), 1)
  expect_equal(d$p_real, sum(p[key(grid) %in% key(f$data$data)]))
  expect_true(d$p_real_indep < d$p_real)
  # Sparse cells match the fit's diagnostics
  sp <- s$sparse
  expect_identical(sp$n1to4, as.integer(f$sparse[sp$node, "n1to4"]))
  expect_false(grepl("\r", out, fixed = TRUE))
  expect_match(squish(out), "They are not listed")
})

test_that("bn_synthetic writes only when confirmed", {
  f <- tut_bn_fit()
  tmp <- tempfile(fileext = ".csv")
  out <- capture_output(expect_error(bn_synthetic(f, seed = 1, file = tmp),
    "Nothing written"))
  expect_false(file.exists(tmp))
  out <- capture_output(expect_message(bn_synthetic(f, n = 10, seed = 1,
    file = tmp, confirm = TRUE), "Wrote 10"))
  expect_identical(nrow(utils::read.csv(tmp)), 10L)
  expect_error(bn_synthetic(f), "Set `seed`")
})
