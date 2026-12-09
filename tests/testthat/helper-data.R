# Reference values from the OSF archive (synthetic file only)
# and the tutorial's factor coding.
ref <- readRDS(test_path("fixtures", "tutorial_values.rds"))

tut_levels <- list(EngLC = c("NotInherited", "Inherited"),
  FamilyEcon = c("Modest", "Comfortable", "VeryComf"),
  SchoolType = c("Public", "Private", "International"),
  SchoolLang = c("Arabic", "Bilingual", "English"),
  GAIFreq = c("Low", "Mid", "High"),
  Metacog = c("Low", "High"),
  Production = c("Minimal", "Elaborated"),
  ErrorDetect = c("NotDetected", "Detected"),
  Recognition = c("Incorrect", "Correct"),
  Verify = c("Few", "Multi"))

tut_tiers <- list(c("EngLC", "FamilyEcon"),
  c("SchoolType", "SchoolLang"), "GAIFreq",
  c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))

tut_Y <- c(ErrorDetect = "Detected", Recognition = "Correct",
  Metacog = "High", Production = "Elaborated")

syn_file <- function()
  system.file("extdata", "synthetic_aucgai_n92.csv", package = "edubn")

syn_data <- function() {
  d <- utils::read.csv(syn_file())
  for (v in names(tut_levels))
    d[[v]] <- factor(d[[v]], levels = tut_levels[[v]])
  d
}

# The tutorial's relearned network, rebuilt from the stored
# arc list (no bootstrap needed) and fitted as in Box 1.
tut_fit <- function() {
  d <- syn_data()
  dag <- bnlearn::empty.graph(names(d))
  bnlearn::arcs(dag) <- ref$res$s3$arc_list
  list(dag = dag, fit = bnlearn::bn.fit(dag, d, method = "bayes",
    iss = 10), data = d)
}

not_attached <- function()
  !any(c("package:gRbase", "package:gRain") %in% search())

# Printed output with line wrapping removed
squish <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))

# The synthetic file as a bn_data object, without printing
dat <- function() {
  out <- capture_output(d <- bn_data(syn_file(), tut_tiers,
    levels = tut_levels))
  d
}

# A short bn_learn() run, without printing
quick_fit <- function(R = 20, seed = 20261211, ...) {
  out <- capture_output(f <- bn_learn(dat(), R = R, seed = seed, ...))
  f
}

# A bn_fit whose network and parameters are the tutorial's
# relearned network (from the stored arc list); its strengths
# come from a short run and are not the tutorial's.
tut_bn_fit <- function() {
  f <- quick_fit(R = 5)
  tf <- tut_fit()
  f$network <- tf$dag
  f$fitted <- tf$fit
  f$orientation <- orientation(tf$dag, f$strength, f$data$tier_of)
  f$sparse <- sparse_cells(tf$dag, f$data$data)
  f
}

# The full R = 500 fit of Box 1, computed once per test run.
.edubn_cache <- new.env()
full_fit <- function() {
  if (is.null(.edubn_cache$fit))
    .edubn_cache$fit <- quick_fit(R = 500, seed = ref$seeds[["relearn"]])
  .edubn_cache$fit
}
