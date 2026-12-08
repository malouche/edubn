# Builds tests/testthat/fixtures/tutorial_values.rds from the
# OSF archive. Run from the package root:
#   Rscript tools/make_fixtures.R <path to DariaNovember2026>
# Only values computed on the synthetic n = 92 file are kept.
# Section s8 is dropped: it describes a network estimated from
# the real survey (bn_final) and must not enter this package.
args <- commandArgs(trailingOnly = TRUE)
proj <- if (length(args)) args[[1]] else
  "~/Documents/GitHub/DariaNovember2026"
x <- readRDS(file.path(proj, "osf", "results",
  "tutorial_values.rds"))
keep <- c("s1", "s2", "s3", "s4", "s5", "s6", "s7", "s9")
out <- list(res = x$res[keep], seeds = x$seeds,
  rng = c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
  source = "osf/results/tutorial_values.rds",
  created = x$created)
saveRDS(out, file.path("tests", "testthat", "fixtures",
  "tutorial_values.rds"), version = 2)
