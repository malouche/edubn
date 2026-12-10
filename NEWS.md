# edubn 0.1.0

First CRAN release, ported from the tutorial's OSF scripts.

* `bn_data()` and `bn_learn()`: tier blacklist, bootstrap-averaged
  structure learning with the data-driven threshold, extension to a DAG
  by tier order when `cextend()` fails, and printed diagnostics.
* `bn_sensitivity()` and `bn_ci_test()`: other scores and algorithms on
  the same resamples; permutation tests of conditional independence.
* `bn_ask()` and `bn_effect()`: the six equity questions and exact
  interventional effects, with fixed-structure, full-pipeline and
  model-averaged (BiDAG) intervals and E-values.
* `bn_sample_size()`, `bn_power()`, `bn_check()`, `bn_synthetic()` and
  `bn_report()`: simulated support, a self-check of the fitted network,
  the verification checklist, synthetic data with a disclosure summary,
  and a Word report.
* A vignette reproducing the tutorial's synthetic-data sections.
* Every function that prints its result has a `verbose` argument;
  `verbose = FALSE` returns the result silently.
