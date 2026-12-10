# Changelog

## edubn 0.1.0

First CRAN release, ported from the tutorial’s OSF scripts.

- [`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md)
  and
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md):
  tier blacklist, bootstrap-averaged structure learning with the
  data-driven threshold, extension to a DAG by tier order when
  `cextend()` fails, and printed diagnostics.
- [`bn_sensitivity()`](https://malouche.github.io/edubn/reference/bn_sensitivity.md)
  and
  [`bn_ci_test()`](https://malouche.github.io/edubn/reference/bn_ci_test.md):
  other scores and algorithms on the same resamples; permutation tests
  of conditional independence.
- [`bn_ask()`](https://malouche.github.io/edubn/reference/bn_ask.md) and
  [`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md):
  the six equity questions and exact interventional effects, with
  fixed-structure, full-pipeline and model-averaged (BiDAG) intervals
  and E-values.
- [`bn_sample_size()`](https://malouche.github.io/edubn/reference/bn_sample_size.md),
  [`bn_power()`](https://malouche.github.io/edubn/reference/bn_power.md),
  [`bn_check()`](https://malouche.github.io/edubn/reference/bn_check.md),
  [`bn_synthetic()`](https://malouche.github.io/edubn/reference/bn_synthetic.md)
  and
  [`bn_report()`](https://malouche.github.io/edubn/reference/bn_report.md):
  simulated support, a self-check of the fitted network, the
  verification checklist, synthetic data with a disclosure summary, and
  a Word report.
- A vignette reproducing the tutorial’s synthetic-data sections.
- Every function that prints its result has a `verbose` argument;
  `verbose = FALSE` returns the result silently.
