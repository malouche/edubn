# edubn: design spec (name chosen 8 Dec 2026)

## Purpose and scope

An R package that lets education researchers with little R experience
run the tiered categorical Bayesian-network workflow of the Daria
tutorial in a handful of calls. Scope is exactly what the tutorial
covers: tiered categorical BNs for equity questions. Not a general
Bayesian toolbox (brms, rstanarm, BayesFactor, JASP already cover
regression and Bayes factors).

## Source of truth

Everything is ported from ~/Documents/GitHub/DariaNovember2026/osf/R/
(00_preamble.R to 10_reporting.R, about 780 lines, all reproducing
osf/results/tutorial_values.rds). Read them first. Also read
output/P8_checklist.csv (12 checks), sim/P5_guidance.csv (sample-size
guidance) and osf/data/codebook.md. The manuscript is
manuscript/tutorial.qmd.

## Hard rules

1.  Simple commands, honest output. Every learning function prints,
    without being asked: support for the user’s n and number of nodes
    (from P5_guidance, shipped as aggregate sysdata), arcs within .05 of
    the threshold, arcs dropped by cycle avoidance, cextend() repairs,
    and the settings used (iss, threshold, seed, R, RNG kind).
2.  Every causal quantity is labelled “under causal sufficiency”, comes
    with its interval type and an E-value, and is never called causal
    without that label.
3.  Never attach gRbase (it masks bnlearn
    parents/children/nodes/ancestors). Always write pkg::fun. Never
    change the caller’s RNG state or kind: set L’Ecuyer-CMRG inside,
    restore on exit (withr or on.exit).
4.  No real survey data, no row-level extract, no bn_final.rds or CPTs
    estimated from real data in the package, tests, vignettes or
    examples. Test only on the synthetic n = 92 file
    (osf/data/synthetic_aucgai_n92.csv, copy to inst/extdata/).
5.  Defaults must equal the tutorial: tabu, BDe iss = 10, 500 bootstraps
    with the structure relearned in each replicate, data-driven
    threshold, hard tier blacklist, permutation CI tests B = 50,000,
    parameter iss = 10.

## Proposed API (names open to revision)

- bn_data(data, tiers, missing = “complete”): checks factors and levels,
  builds the tier blacklist (port of tiers2blacklist), reports complete
  cases and sparse cells.
- bn_learn(d, algorithm = “tabu”, score = “bde”, iss = 10, R = 500,
  threshold = “data”, prior = c(“hard”, “soft”), back = 0.05, cores = 1,
  seed): returns class bn_fit (averaged network, strengths, direction
  probabilities, fitted parameters, settings). print, summary, plot
  methods.
- bn_sensitivity(fit): iss 1/5/10/20, BIC, hill-climbing, PC-stable,
  MMHC in one arc matrix with robustness counts (osf 03_structure.R).
- bn_ci_test(fit, x, y, z, B = 50000): permutation mutual-information
  test (05_ci_tests.R).
- bn_ask(fit, question, …): question is one of decoupling,
  screening_off, channel_exclusivity, compensability, leverage,
  access_vs_engagement (the translation table, 06_interventions.R and
  00_preamble.R: pdo, pdo_edge, cde_range).
- bn_effect(fit, exposure, outcome, interval = c(“fixed”, “pipeline”,
  “bma”)): exact do() risk ratio and difference by variable elimination
  (mutilated graph + gRain), interval from 07_uncertainty.R, E-value.
  BMA via BiDAG in Suggests, with a clear message if missing.
- bn_sample_size(n, p, effect = c(“weak”, “moderate”, “strong”)): lookup
  in P5 guidance; optional bn_power() running the simulation
  (08_sample_size.R) with a time warning.
- bn_check(fit): the 12-item verification checklist (09_verification.R,
  P8_checklist.csv).
- bn_synthetic(fit, n, seed): rbn() release with the disclosure summary
  of P4 (rows equal to a real case, CPT cells supported by 1-4 cases),
  warns before saving.
- bn_report(fit, file): Word table of the reporting checklist and the
  arc table (Table C1) using flextable/officer in Suggests; reports are
  .docx, never HTML. Target user script: about eight calls from CSV to
  report.

## Dependencies

Imports: bnlearn, gRain, gRbase (namespace only), parallel, stats,
utils, withr. Suggests: BiDAG, flextable, officer, testthat (\>= 3),
knitr, rmarkdown.

## Tests (testthat)

Each exported function must reproduce the stored values in
osf/results/tutorial_values.rds on the synthetic file with the
tutorial’s seeds: exact do() values to 1e-9, same seed gives the same
strengths, same DAG (20 arcs, threshold .502), conditioning vs do()
-.173 vs -.004 for SchoolLang -\> Recognition, risk ratio for error
detection 1.70 with the relearned network. Long tests use R = 50 and
skip_on_cran(); one full R = 500 test runs locally. Also test: gRbase
masking never occurs, caller’s RNG state unchanged, bad tiers give clear
errors, empty CPT cells are reported.

## Known traps (from P1-P8)

- as.grain() attaches gRbase and masks bnlearn functions.
- Seeds reproduce only under the same RNG kind (Mersenne-Twister vs
  L’Ecuyer: strengths differ by up to .22).
- averaged.network() keeps strength \> threshold (strict), so an arc
  exactly at the threshold is dropped; cycle avoidance can silently drop
  an arc such as Recognition -\> ErrorDetect.
- cextend() can fail on bootstrap networks; repair with pdag2dag() along
  the tier order (the OSF fallback orders by column order: do it by tier
  order in the package).
- MLE leaves CPT entries NA, not NaN. Draw Dirichlet variates on the log
  scale (rgamma underflow), unlike the OSF script that floors at 1e-300.
- Resample networks are denser than the data fit (median 33 arcs vs 19):
  the full-pipeline bootstrap interval is overconfident about structure;
  prefer BMA and say so.
- compile() is gRbase::compile, not gRain::.

## Build order

1.  usethis skeleton, licence, CLAUDE.md in the repo. 2. Port internals
    (pdo, pdo_edge, cde_range, tier blacklist). 3. bn_data, bn_learn
    plus tests. 4. bn_sensitivity, bn_ci_test. 5. bn_ask, bn_effect
    (fixed interval). 6. Pipeline and BMA intervals. 7. bn_sample_size,
    bn_check, bn_report, bn_synthetic. 8. Vignette reproducing the
    tutorial’s synthetic-data sections.
2.  R CMD check clean (no errors, warnings or notes), then commit after
    each step.

## Out of scope for now

Shiny app (Daria’s browser-app idea; later, on top of this package),
Bayesian regression, continuous nodes, dynamic BNs.

## Who the input data are for (scope clarification)

Any cross-sectional survey or questionnaire dataset with categorical
variables (or continuous ones the user can discretise, with a stated
rule) and a defensible ordering of the variables into tiers (for example
family background, schooling, technology use, engagement). It is not
tied to one survey design. Not supported in v1: clustered or multilevel
data (students in schools), survey weights, longitudinal waves,
continuous nodes. bn_data() must say so in a message when the user’s
data look clustered (an id column repeated) or contain numeric columns
with many distinct values, and bn_sample_size() must be shown for the
user’s n.
