dat <- function() {
  out <- capture_output(d <- bn_data(syn_file(), tut_tiers,
    levels = tut_levels))
  d
}

test_that("bn_learn checks its input", {
  d <- dat()
  expect_error(bn_learn(syn_data(), seed = 1), "must come from bn_data")
  expect_error(bn_learn(d), "Set `seed`")
  expect_error(bn_learn(d, seed = 1.5), "Set `seed`")
  expect_error(bn_learn(d, seed = 1, threshold = 2), "`threshold`")
  expect_error(bn_learn(d, seed = 1, R = 1), "`R`")
})

test_that("short run: reproducible, equal to boot.strength, no side effects", {
  skip_on_cran()
  d <- dat()
  withr::local_preserve_seed()
  # Caller uses Mersenne-Twister with a known state
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(1)
  state <- get(".Random.seed", globalenv())
  kind <- RNGkind()
  before <- search()
  out <- capture_output(f1 <- bn_learn(d, R = 50, seed = 20261222))
  expect_identical(get(".Random.seed", globalenv()), state)
  expect_identical(RNGkind(), kind)
  expect_identical(search(), before)
  out2 <- capture_output(f2 <- bn_learn(d, R = 50, seed = 20261222))
  expect_identical(f1$strength$strength, f2$strength$strength)
  expect_identical(out, out2)
  # Same resamples as bnlearn::boot.strength() under L'Ecuyer-CMRG
  bs <- withr::with_seed(20261222, bnlearn::boot.strength(d$data, R = 50,
    algorithm = "tabu", cpdag = TRUE, algorithm.args = list(
      blacklist = d$blacklist, score = "bde", iss = 10)),
    .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection")
  expect_equal(as.data.frame(f1$strength), as.data.frame(bs),
    ignore_attr = TRUE)
  expect_identical(f1$threshold, attr(bs, "threshold"))
  # Cores change the speed only
  skip_on_os("windows")
  out3 <- capture_output(f3 <- bn_learn(d, R = 50, seed = 20261222,
    cores = 2))
  expect_identical(f3$strength$strength, f1$strength$strength)
})

test_that("no caller seed: none is left behind", {
  skip_on_cran()
  d <- dat()
  withr::local_preserve_seed()
  if (exists(".Random.seed", globalenv()))
    rm(".Random.seed", envir = globalenv())
  out <- capture_output(bn_learn(d, R = 5, seed = 3))
  expect_false(exists(".Random.seed", globalenv()))
})

test_that("soft prior, BIC and a fixed threshold run", {
  skip_on_cran()
  d <- dat()
  expect_error(bn_learn(d, seed = 5, prior = "soft", score = "bic"),
    "needs a Bayesian score")
  out <- capture_output(f <- bn_learn(d, R = 20, seed = 5,
    prior = "soft", back = 0.2, threshold = 0.5))
  expect_match(squish(out), "soft tier prior \\(backward arc prior .20\\)")
  expect_identical(f$threshold, 0.5)
  expect_identical(attr(f$support, "rule"), "fixed")
  expect_false(f$settings$cpdag)
  out <- capture_output(f <- bn_learn(d, R = 20, seed = 5, score = "bic",
    algorithm = "hc"))
  expect_match(squish(out), "hill climbing, BIC score")
  expect_true(is.na(f$settings$iss))
})

test_that("full R = 500 run reproduces the tutorial", {
  skip_on_cran()
  d <- dat()
  out <- capture_output(fit <- bn_learn(d, seed = 20261211))
  s3 <- ref$res$s3
  # Same strengths, threshold and DAG
  key <- function(x) paste(x$from, x$to)
  b <- as.data.frame(fit$strength)
  r <- s3$boot
  expect_equal(b$strength[match(key(r), key(b))], r$strength,
    tolerance = 1e-12)
  expect_equal(b$direction[match(key(r), key(b))], r$direction,
    tolerance = 1e-12)
  expect_identical(fit$threshold, s3$threshold)
  expect_identical(bnlearn::narcs(fit$network), 20L)
  A <- bnlearn::arcs(fit$network)
  expect_setequal(key(data.frame(from = A[, 1], to = A[, 2])),
    key(data.frame(from = s3$arc_list[, 1], to = s3$arc_list[, 2])))
  # Diagnostics
  expect_identical(fit$dropped$from, "Recognition")
  expect_identical(fit$dropped$to, "ErrorDetect")
  expect_equal(fit$dropped$strength, 0.914)
  expect_identical(nrow(fit$near), s3$n_near)
  srt <- function(x) vapply(strsplit(x, " (- )?"), function(z)
    paste(sort(z), collapse = " "), "")
  expect_setequal(srt(fit$near$pair), srt(s3$near))
  expect_true(fit$extension$ok)
  # SchoolLang - Production sits exactly at .502: dropped (strict >)
  expect_length(fit$at_threshold, ref$res$s9$at_thr)
  expect_identical(fit$at_threshold, "SchoolLang - Production")
  expect_identical(fit$sparse, ref$res$s1$sparse)
  dw <- ref$res$s9$dir_within
  expect_equal(fit$orientation$direction[match(names(dw),
    paste(fit$orientation$from, "->", fit$orientation$to))], unname(dw),
    tolerance = 1e-12)
  # The fitted parameters give the tutorial's do() values
  rr <- pdo(fit$fitted, list(EngLC = "Inherited"), "ErrorDetect",
    "Detected") / pdo(fit$fitted, list(EngLC = "NotInherited"),
    "ErrorDetect", "Detected")
  expect_equal(rr, ref$res$s6$q_hat[["ErrorDetect"]], tolerance = 1e-9)
  expect_equal(round(rr, 2), 1.70)
  # Printed diagnostics
  out <- squish(out)
  expect_match(out, "20 arcs among 10 nodes \\(n = 92\\)")
  expect_match(out, "threshold .502")
  expect_match(out, "Recognition -> ErrorDetect \\(strength .914")
  expect_match(out, "10 pair\\(s\\) within .05")
  expect_match(out, "cextend\\(\\) succeeded")
  expect_match(out, "Exactly at the threshold, so dropped \\(the inequality is strict\\): SchoolLang - Production")
  expect_match(out, "Production 28 empty and 40 with 1-4 of 72")
  expect_match(out, "seed 20261211, RNG L'Ecuyer-CMRG/Inversion/Rejection")
  # Methods
  s <- summary(fit)
  expect_s3_class(s, "summary.bn_fit")
  expect_identical(nrow(s), 20L)
  expect_output(print(s), "20 arcs, threshold .502")
  pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(fit))
})
