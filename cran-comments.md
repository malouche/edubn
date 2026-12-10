## Submission

This is the first submission of edubn.

The package implements the workflow of a tutorial on tiered categorical
Bayesian networks for equity questions in education. The tutorial is in
preparation and has no DOI yet; a reference will be added to the
Description in a later version.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Examples and tests

Examples that relearn a network with bootstrap resampling are wrapped in
\donttest{} because they take longer than 5 seconds. The interval tests
that take several minutes are skipped unless the environment variable
EDUBN_FULL_TESTS is set to "true". Examples, tests and the vignette use
one core.
