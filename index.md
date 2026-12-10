# edubn

edubn runs the tiered categorical Bayesian-network workflow of the
tutorial on equity questions in education research. It takes a survey
file with categorical variables and an ordering of those variables into
temporal tiers. From these it learns a network by bootstrap averaging,
answers six kinds of equity question, computes interventional effects
exactly on the mutilated network, and writes a Word report.

Each function prints the diagnostics a reader needs to judge its result:
arcs dropped at the threshold or to avoid a cycle, directions the data
do not identify, sparse conditional probability tables, how far the
intervals account for uncertainty about the structure, and the support
the tutorial’s simulation study gives at the sample size and number of
nodes. The last of these is usually the sobering one. At n = 92 with ten
nodes, not even the skeleton of a network with strong effects is
recovered reliably.

## Installation

From CRAN, once it is available there:

``` r

install.packages("edubn")
```

From a copy of the source:

``` r

# install.packages("devtools")
devtools::install()
```

BiDAG (model-averaged intervals), officer and flextable (Word report)
are suggested packages; install them to use those features.

## From a CSV file to a report

The package ships the synthetic file of 92 rows used in the tutorial. It
contains no real respondent.

``` r

library(edubn)
f <- system.file("extdata", "synthetic_aucgai_n92.csv", package = "edubn")
tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
  "GAIFreq",
  c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
lev <- list(EngLC = c("NotInherited", "Inherited"),
  FamilyEcon = c("Modest", "Comfortable", "VeryComf"),
  SchoolType = c("Public", "Private", "International"),
  SchoolLang = c("Arabic", "Bilingual", "English"),
  GAIFreq = c("Low", "Mid", "High"),
  Metacog = c("Low", "High"), Production = c("Minimal", "Elaborated"),
  ErrorDetect = c("NotDetected", "Detected"),
  Recognition = c("Incorrect", "Correct"), Verify = c("Few", "Multi"))
Y <- c("ErrorDetect", "Recognition", "Metacog", "Production")

d    <- bn_data(f, tiers, levels = lev)          # checks, blacklist, support at this n
fit  <- bn_learn(d, seed = 20261211)             # bootstrap-averaged network
sens <- bn_sensitivity(fit, seed = 20261222)     # eight other scores and algorithms
bn_ask(fit, "screening_off", x = "FamilyEcon", z = "EngLC", outcomes = Y,
  seed = 20261213)                               # one of the six equity questions
eff  <- bn_effect(fit, "EngLC", Y, interval = "bma", seed = 20261225)
bn_check(fit, effects = eff)                     # the twelve-item checklist
bn_report(fit, "edubn_report.docx", sensitivity = sens, effects = eff)
```

If you would rather not write the calls by hand, the [code
helper](https://malouche.github.io/edubn/code-helper.html) on the
package site writes this script from a short form. It runs in your
browser and does not send your file anywhere.

Every function that draws random numbers requires a seed. It sets the
L’Ecuyer-CMRG generator for its own draws and leaves the caller’s
random-number state unchanged, so results do not depend on the number of
cores. The vignette works through all of the tutorial’s synthetic-data
sections:
[`vignette("edubn")`](https://malouche.github.io/edubn/articles/edubn.md).

## Other functions

[`bn_ci_test()`](https://malouche.github.io/edubn/reference/bn_ci_test.md)
runs permutation tests of conditional independence.
[`bn_sample_size()`](https://malouche.github.io/edubn/reference/bn_sample_size.md)
reads the simulation study for a given n and number of nodes, and
[`bn_power()`](https://malouche.github.io/edubn/reference/bn_power.md)
relearns samples drawn from the fitted network to show what it can
recover at that
n. [`bn_synthetic()`](https://malouche.github.io/edubn/reference/bn_synthetic.md)
draws a synthetic file and reports what releasing it would disclose.

## Scope

Any cross-sectional survey with categorical variables (or continuous
ones discretised by a stated rule) and a defensible tier order.
Clustered or multilevel data, survey weights, longitudinal waves and
continuous nodes are not supported;
[`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md)
says so when a file looks clustered or has numeric columns with many
distinct values.

Test results are associations. Interventional quantities are effects
only under causal sufficiency and the stated tier order, and only as
well as the structure was learned.
