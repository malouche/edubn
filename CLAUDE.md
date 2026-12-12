# edubn

R package for tiered categorical Bayesian networks in education equity
research. Read SPEC.md (in the handoff folder, or copied beside this
file) before any change.

- Data privacy: never copy files from
  ~/Documents/GitHub/DariaNovember2026/data-raw/ or output/real/ into
  this repo. Only the synthetic files in osf/data/ may be used.
- Never attach gRbase; write pkg::fun. Never change the caller’s RNG
  state.
- Run devtools::document(), devtools::test() and devtools::check()
  before every commit.
- Prose (README, vignettes, help pages): plain academic English, short
  paragraphs, no stock AI phrases. Reports are .docx, never HTML.
- Commit after each build step with a clear message.
