test_that("bn_sample_size looks up the simulation conservatively", {
  out <- capture_output(s <- bn_sample_size(92, 10))
  expect_identical(s$level, rep("none", 3))
  expect_equal(s$tpr, guidance$table$skeleton_TPR[guidance$table$p == 10 &
    guidance$table$n == 92 & guidance$table$rule == "dd" &
    guidance$table$iss == 10][match(c("weak", "moderate", "strong"),
      guidance$table$effect[guidance$table$p == 10 &
        guidance$table$n == 92 & guidance$table$rule == "dd" &
        guidance$table$iss == 10])])
  expect_identical(s$n_skeleton, c(NA, 500, 150))
  # 7 nodes, strong effects: skeleton at 92 (Section 8)
  out <- capture_output(s7 <- bn_sample_size(92, 7, effect = "strong"))
  expect_identical(s7$level, "skeleton")
  # Between grid points: the smaller n and the larger p are used
  out <- capture_output(s2 <- bn_sample_size(140, 8, effect = "strong"))
  expect_equal(attr(s2, "n_grid"), 92)
  expect_equal(attr(s2, "p_grid"), 10)
  out <- capture_output(s3 <- bn_sample_size(40, 10))
  expect_true(all(is.na(s3$tpr)))
  expect_match(squish(out), "below the smallest simulated sample")
  expect_error(bn_sample_size(92, 1), "`p`")
})

test_that("bn_power: reproducible, cores, no side effects", {
  skip_on_cran()
  f <- quick_fit(R = 10)
  withr::local_preserve_seed()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(9)
  state <- get(".Random.seed", globalenv())
  before <- search()
  expect_message(out <- capture_output(p1 <- bn_power(f, K = 3,
    R_inner = 5, exposure = "EngLC", outcomes = "Recognition", seed = 2)),
    "structure searches")
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(search(), before)
  sm <- p1$summary
  expect_true(sm[["tpr"]] >= 0 && sm[["tpr"]] <= 1)
  expect_identical(nrow(p1$arcs), bnlearn::narcs(f$network))
  expect_identical(nrow(p1$replicates), 3L)
  expect_equal(p1$effects$RR_true, {
    e <- effect_probs(f$fitted, list(EngLC = "NotInherited"),
      list(EngLC = "Inherited"), c(Recognition = "Correct"))
    unname(e$p_hi / e$p_lo)
  })
  skip_on_os("windows")
  out2 <- capture_output(p2 <- suppressMessages(bn_power(f, K = 3,
    R_inner = 5, exposure = "EngLC", outcomes = "Recognition", seed = 2,
    cores = 2)))
  expect_identical(p2$replicates, p1$replicates)
})

test_that("verbose = FALSE returns the result without printing", {
  expect_silent(s <- bn_sample_size(250, 7, effect = "strong", verbose = FALSE))
  expect_s3_class(s, "bn_sample_size")
  expect_output(bn_sample_size(250, 7, effect = "strong"), "250")
})
