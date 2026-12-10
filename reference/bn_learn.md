# Learn a tiered Bayesian network by bootstrap averaging

`bn_learn()` runs the tutorial's structure-learning pipeline: the
structure is relearned in each of `R` bootstrap resamples (tabu search
with the BDe score and the tier prior), arcs are kept when their
bootstrap strength exceeds the threshold, the averaged network is
extended to a DAG, and its parameters are estimated with a Bayesian
(Dirichlet) prior.

## Usage

``` r
bn_learn(
  d,
  algorithm = c("tabu", "hc"),
  score = c("bde", "bic"),
  iss = 10,
  R = 500,
  threshold = "data",
  prior = c("hard", "soft"),
  back = 0.05,
  param_iss = 10,
  cores = 1,
  seed,
  verbose = TRUE
)
```

## Arguments

- d:

  A `bn_data` object from
  [`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md).

- algorithm:

  Score-based search: `"tabu"` (default) or `"hc"` (hill climbing).

- score:

  `"bde"` (default) or `"bic"`.

- iss:

  Imaginary sample size of the BDe score (ignored for BIC).

- R:

  Number of bootstrap resamples.

- threshold:

  `"data"` for the data-driven threshold of bnlearn (default), or a
  number between 0 and 1. Arcs need a strength strictly above it.

- prior:

  `"hard"` (default): the tier blacklist, no arc into an earlier tier,
  with strengths computed on CPDAGs. `"soft"`: arcs into the first tier
  stay forbidden and other backward arcs get prior probability `back`
  (Castelo-Siebes prior), with strengths computed on DAGs.

- back:

  Prior probability of a backward arc under the soft prior.

- param_iss:

  Imaginary sample size of the Dirichlet prior used to estimate the
  conditional probability tables.

- cores:

  Number of cores for the bootstrap.

- seed:

  A whole number. Required, so that the bootstrap can be reproduced.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_fit`, returned invisibly after the report is
printed, with elements `network` (the DAG, class `bn`), `averaged` (the
averaged network before extension), `fitted` (the `bn.fit` object),
`strength` (bootstrap strengths and direction probabilities, class
`bn.strength`), `threshold`, the diagnostics `near`, `at_threshold`,
`dropped`, `extension`, `orientation`, `sparse`, `support`,
`resample_arcs`, the input `data` and the `settings`.

## Details

Without being asked, it prints what a reader needs to judge the network:
the sample-size support for this n and number of nodes, the pairs whose
strength lies within .05 of the threshold, arcs dropped by cycle
avoidance, how the averaged network was extended to a DAG, within-tier
arcs whose direction is not identified, parent configurations with no or
few cases, and every setting used.

The random-number generator is set to L'Ecuyer-CMRG (with Inversion and
Rejection) for the bootstrap only; the caller's generator kind and state
are restored on exit. The resamples are drawn in the main process, so
the result does not depend on `cores`.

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
summary(fit)
#> 18 arcs, threshold .500; resample networks have a median of 22.5 arcs (range 17 to 27)
#>  from        to          strength direction tiers   near_threshold
#>  EngLC       Recognition 1.000    1.000     between               
#>  FamilyEcon  SchoolType  1.000    1.000     between               
#>  SchoolType  SchoolLang  1.000    .890      within                
#>  Metacog     Production  .980     .531      within                
#>  Recognition Verify      .960     .667      within                
#>  FamilyEcon  ErrorDetect .920     1.000     between               
#>  ErrorDetect Metacog     .880     .523      within                
#>  Metacog     Verify      .860     .651      within                
#>  Recognition ErrorDetect .840     .714      within                
#>  FamilyEcon  Metacog     .640     1.000     between               
#>  FamilyEcon  Production  .640     1.000     between               
#>  EngLC       Production  .620     1.000     between               
#>  SchoolLang  Recognition .620     1.000     between               
#>  ErrorDetect Production  .600     .533      within                
#>  Recognition Metacog     .600     .533      within                
#>  ErrorDetect Verify      .580     .655      within                
#>  SchoolLang  Production  .580     1.000     between               
#>  EngLC       SchoolLang  .520     1.000     between yes           
# }
```
