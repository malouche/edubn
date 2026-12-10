# What a fitted network can recover at a given sample size

`bn_power()` treats the fitted network as the truth, draws `K` samples
of size `n` from it, reruns the learning pipeline of the fit on each
(with `R_inner` bootstrap resamples), and compares what comes back with
the fitted network: the true-positive and false-discovery rates of the
adjacencies, the share of arcs recovered with their direction, the
recovery rate of each arc, and, if an exposure is given, the
distribution of the risk ratios against their values in the fitted
network (osf/R/08_sample_size.R).

## Usage

``` r
bn_power(
  fit,
  n = fit$settings$n,
  K = 100,
  R_inner = 100,
  exposure = NULL,
  outcomes = NULL,
  contrast = NULL,
  levels = NULL,
  seed = NULL,
  cores = 1,
  verbose = TRUE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- n:

  Sample size of the simulated samples; by default that of the fit.

- K:

  Number of simulated samples.

- R_inner:

  Bootstrap resamples in each relearning.

- exposure, outcomes, contrast, levels:

  Optional: an exposure and outcomes whose risk ratios are recovered, as
  in
  [`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md).

- seed:

  A whole number. Required.

- cores:

  Number of cores.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_power`, printed and returned invisibly: a list
with `summary` (TPR, FDR, orientation, share of samples recovering every
arc), `arcs` (recovery of each fitted arc, as an adjacency and with its
direction), `effects` (if an exposure was given: true risk ratio, median
and 95% range over the samples, share equal to 1, sign errors),
`replicates` and `settings`.

## Details

This relearns the network `K` times with `R_inner` resamples each,
`K * R_inner` structure searches in all, and can take several minutes; a
message gives the count before it starts. Replicate i uses the i-th
L'Ecuyer-CMRG stream after `seed`, so the result does not depend on
`cores`; the caller's generator is restored.

## Examples

``` r
f <- system.file("extdata", "synthetic_aucgai_n92.csv",
  package = "edubn")
tiers <- list(c("EngLC", "FamilyEcon"), c("SchoolType", "SchoolLang"),
  "GAIFreq",
  c("Metacog", "Production", "ErrorDetect", "Recognition", "Verify"))
d <- bn_data(f, tiers)
#> edubn data: 92 complete cases of 92 rows (0 dropped), 10 variables in 4 tiers
#>   Tier 1: EngLC (2), FamilyEcon (3)
#>   Tier 2: SchoolType (3), SchoolLang (3)
#>   Tier 3: GAIFreq (3)
#>   Tier 4: Metacog (2), Production (2), ErrorDetect (2), Recognition (2), Verify (2)
#> Tier blacklist: 33 forbidden arcs (no arc into an earlier tier)
#> Full contingency table: 5,184 cells for 92 rows
#> Sparse levels (fewer than 5 cases): none
#> Note: Converted to factors with sorted levels: EngLC, FamilyEcon,
#>   SchoolType, SchoolLang, GAIFreq, Metacog, Production, ErrorDetect,
#>   Recognition, Verify. Pass `levels` if another order is meant.
#> Simulated support for n = 92 and 10 nodes (P5 grid n = 92, p = 10, data-driven threshold):
#>   weak     effects (OR 1.5): nothing supported (TPR .55, FDR .59)
#>   moderate effects (OR 2.5): nothing supported (TPR .75, FDR .45)
#>   strong   effects (OR 4.5): nothing supported (TPR .85, FDR .31)
#>   Criteria: skeleton needs TPR >= .80 and FDR <= .20; directions add orientation accuracy >= .80; effect sizes add 90% interval coverage and sign errors <= 5%.
# \donttest{
fit <- bn_learn(d, R = 50, seed = 1)
#> edubn network: 18 arcs among 10 nodes (n = 92)
#> Settings: tabu search, BDe score (iss 10), 50 bootstrap resamples with the
#>   structure relearned in each, data-driven threshold .500, hard tier blacklist
#>   (33 arcs), strengths on CPDAGs; parameters: Bayesian, iss 10; seed 1, RNG
#>   L'Ecuyer-CMRG/Inversion/Rejection; bnlearn 5.2.1.
#> Simulated support for n = 92 and 10 nodes (P5 grid n = 92, p = 10, data-driven threshold):
#>   weak     effects (OR 1.5): nothing supported (TPR .55, FDR .59)
#>   moderate effects (OR 2.5): nothing supported (TPR .75, FDR .45)
#>   strong   effects (OR 4.5): nothing supported (TPR .85, FDR .31)
#>   Criteria: skeleton needs TPR >= .80 and FDR <= .20; directions add orientation accuracy >= .80; effect sizes add 90% interval coverage and sign errors <= 5%.
#> Threshold: 5 pair(s) within .05 of .500 (Monte Carlo SE at the threshold .071);
#>   their inclusion could change with another seed: EngLC - SchoolLang (.520),
#>   SchoolType - Recognition (.500), SchoolLang - Verify (.500), EngLC -
#>   SchoolType (.480), GAIFreq - Production (.480).
#> Exactly at the threshold, so dropped (the inequality is strict): SchoolType -
#>   Recognition, SchoolLang - Verify.
#> Cycle avoidance: no arc above the threshold was left out.
#> Extension to a DAG: cextend() succeeded, no repair needed.
#> Orientation: 4 within-tier arc(s) with direction probability between .4 and .6,
#>   so not identified: Metacog -> Production (.531), ErrorDetect -> Metacog
#>   (.523), ErrorDetect -> Production (.533), Recognition -> Metacog (.533).
#> Sparse CPTs (parent configurations with 0 or 1-4 cases; the prior fills them):
#>   Metacog 1 empty and 4 with 1-4 of 12; Production 34 empty and 33 with 1-4 of
#>   72; ErrorDetect 0 empty and 1 with 1-4 of 6; Recognition 0 empty and 2 with
#>   1-4 of 6; Verify 0 empty and 2 with 1-4 of 8.
bn_power(fit, K = 5, R_inner = 10, exposure = "EngLC",
  outcomes = "Recognition", seed = 2)
#> bn_power(): 5 samples of 92, each relearned with 10 bootstrap resamples (50 structure searches); this can take several minutes.
#> edubn self-check: 5 samples of 92 drawn from the fitted network (18 arcs) and
#>   relearned with 10 bootstrap resamples each (seed 2, RNG
#>   L'Ecuyer-CMRG/Inversion/Rejection).
#> Adjacencies: TPR .767 (misses the .80 criterion), FDR .310 (misses the .20
#>   criterion). Arcs recovered with their direction: .622 of the fitted arcs.
#>   Samples recovering every fitted arc: 0%.
#> Fitted arcs recovered as adjacencies in fewer than half of the samples: EngLC
#>   -> SchoolLang (.200), FamilyEcon -> Metacog (.200).
#> 
#>  outcome                 RR (fit) median 95% of samples RR = 1 wrong sign
#>  Recognition = Incorrect 3.51     2.29   1.41 to 3.45   0%     0%        
#> (Risk ratios of do(EngLC = NotInherited) against do(EngLC = Inherited); RR = 1:
#>  samples whose relearned network has no directed path.)
#> The fitted network stands in for the truth here, so these rates describe how
#>   well a network like yours is recovered at this n, not how close your network
#>   is to the truth.
# }
```
