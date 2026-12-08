# Builds R/sysdata.rda: the aggregate sample-size guidance of
# the P5 simulation (sim/P5_guidance.csv). Run from the package
# root:
#   Rscript tools/make_sysdata.R <path to DariaNovember2026>
# Only the nine synthetic designs (p = 7, 10, 14 nodes; weak,
# moderate, strong effects) are kept. The anchor design, whose
# truth was a network estimated from the real survey, is dropped.
args <- commandArgs(trailingOnly = TRUE)
proj <- if (length(args)) args[[1]] else
  "~/Documents/GitHub/DariaNovember2026"
g <- utils::read.csv(file.path(proj, "sim", "P5_guidance.csv"),
  stringsAsFactors = FALSE)
g <- g[g$effect %in% c("weak", "moderate", "strong"), c("design",
  "p", "effect", "n", "iss", "rule", "reps", "R_boot",
  "skeleton_TPR", "skeleton_FDR", "compelled_orientation",
  "focal_cover", "focal_sign_error", "level")]
rownames(g) <- NULL
guidance <- list(table = g,
  criteria = c(tpr = 0.80, fdr = 0.20, orient = 0.80, cover = 0.90,
    sign = 0.05),
  source = "P5 simulation (sim/P5_guidance.csv), synthetic designs only")
save(guidance, file = file.path("R", "sysdata.rda"), compress = "xz",
  version = 2)
