# Precomputes the long results shown in vignettes/edubn.Rmd, on the
# synthetic n = 92 file only, and saves them to
# vignettes/edubn_cache.rds. Run from the package root:
#   Rscript tools/make_vignette_cache.R
# About 7 minutes on 6 cores.
devtools::load_all(quiet = TRUE)
f <- system.file("extdata", "synthetic_aucgai_n92.csv", package = "edubn")
lev <- list(EngLC = c("NotInherited", "Inherited"),
  FamilyEcon = c("Modest", "Comfortable", "VeryComf"),
  SchoolType = c("Public", "Private", "International"),
  SchoolLang = c("Arabic", "Bilingual", "English"),
  GAIFreq = c("Low", "Mid", "High"),
  Metacog = c("Low", "High"),
  Production = c("Minimal", "Elaborated"),
  ErrorDetect = c("NotDetected", "Detected"),
  Recognition = c("Incorrect", "Correct"),
  Verify = c("Few", "Multi"))
tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
  "GAIFreq",
  c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
Y <- c("ErrorDetect", "Recognition", "Metacog", "Production")
cores <- max(1L, min(6L, parallel::detectCores() - 1L))
d <- bn_data(f, tiers, levels = lev)
fit <- bn_learn(d, seed = 20261211, cores = cores)
t0 <- Sys.time()
sens <- bn_sensitivity(fit, seed = 20261222, cores = cores)
pipeline <- bn_effect(fit, "EngLC", Y, interval = "pipeline",
  seed = 20261224, cores = cores)
bma <- bn_effect(fit, "EngLC", Y, interval = "bma", seed = 20261225,
  cores = cores)
power <- bn_power(fit, K = 100, R_inner = 100, exposure = "EngLC",
  outcomes = Y, seed = 20261229, cores = cores)
cache <- list(sens = sens, pipeline = pipeline, bma = bma, power = power,
  created = Sys.time(), minutes = as.numeric(Sys.time() - t0,
    units = "mins"),
  versions = vapply(c("edubn", "bnlearn", "gRain", "gRbase", "BiDAG"),
    function(p) as.character(utils::packageVersion(p)), ""))
saveRDS(cache, file.path("vignettes", "edubn_cache.rds"), version = 2)
