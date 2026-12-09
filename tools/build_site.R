# Builds the pkgdown site into docs/ (local only; docs/ is not committed).
# pkgdown turns every .md file in the package root into a page, so the
# site is built from a temporary copy without CLAUDE.md and SPEC.md,
# which are notes for development, not documentation. Run from the
# package root:
#   Rscript tools/build_site.R
root <- normalizePath(".")
tmp <- file.path(tempdir(), "edubn-site")
unlink(tmp, recursive = TRUE)
dir.create(tmp)
keep <- setdiff(list.files(root, all.files = TRUE, no.. = TRUE),
  c(".git", "docs", "CLAUDE.md", "SPEC.md", ".Rproj.user"))
invisible(file.copy(file.path(root, keep), tmp, recursive = TRUE))
unlink(file.path(root, "docs"), recursive = TRUE)
pkgdown::build_site(tmp, preview = FALSE, install = TRUE,
  new_process = TRUE,
  override = list(destination = file.path(root, "docs")))
unlink(tmp, recursive = TRUE)
