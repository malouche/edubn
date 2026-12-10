# Sensitivity of the learned network to the score and the algorithm

`bn_sensitivity()` relearns the network under other scores and
algorithms and shows which arcs survive. Each setting is run on the same
bootstrap resamples (same `seed` and `R`), with the hard tier blacklist,
and its averaged network is extended to a DAG as in
[`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).
The result is one arc table: every arc found under at least one setting,
the settings that find it, and how many do.

## Usage

``` r
bn_sensitivity(
  fit,
  settings = NULL,
  R = fit$settings$R,
  threshold = NULL,
  seed = fit$settings$seed,
  cores = 1,
  verbose = TRUE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- settings:

  `NULL` for the default settings, a character vector naming some of
  them (see Details for the names), or a named list of settings, each a
  list with element `algorithm` (a bnlearn structure-learning function
  such as `"tabu"`, `"hc"`, `"pc.stable"` or `"mmhc"`) and further
  arguments passed to it (for example `score = "bde", iss = 5`).

- R:

  Number of bootstrap resamples; by default that of `fit`.

- threshold:

  `"data"` or a number between 0 and 1; by default the rule used for
  `fit`.

- seed:

  A whole number; by default the seed of `fit`, so that all settings,
  and the fit, use the same resamples.

- cores:

  Number of cores for the bootstrap.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_sensitivity`, returned invisibly after it is
printed, with elements `table` (one row per setting: threshold, arcs,
arcs shared with the fitted network in the same direction, reversed,
missing and extra adjacencies), `arcs` (the arc table, with one logical
column per setting, `in_fit`, `n_settings` for the same direction and
`n_adjacent` for either direction), `strength` and `direction`
(matrices, arcs by settings), `networks`, `boot` (the `bn.strength`
object of each setting), `conflicts` (resamples in which PC-stable met
conflicting v-structures) and `info`.

## Details

The default settings follow the tutorial (osf/R/03_structure.R) and add
the BDe score with iss 5, PC-stable and MMHC:

- tabu search with the BDe score, iss 1, 5, 10 and 20;

- tabu search with BIC;

- hill climbing with the BDe score, iss 10;

- PC-stable (mutual-information test, alpha .05);

- MMHC (max-min parents and children, then hill climbing with BIC).

A setting identical to the one behind `fit` (same algorithm, score and
iss, hard prior, same `seed`, `R` and threshold rule) is not relearned:
the fitted network is used.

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
bn_sensitivity(fit, settings = c("tabu, BIC", "PC-stable"))
#> edubn sensitivity: 2 settings on the same 50 bootstrap resamples (seed 1, RNG
#>   L'Ecuyer-CMRG/Inversion/Rejection), hard tier blacklist, data-driven
#>   threshold.
#> 
#>  setting   threshold arcs shared reversed missing extra DAG by 
#>  tabu, BIC .540      8    8      0        10      0     cextend
#>  PC-stable .520      6    3      3        12      0     cextend
#> (shared, reversed, missing and extra are counted against the 18 arcs of the fitted network.)
#> 
#> Arcs (x: in the DAG of that setting; n: settings with the arc in this direction):
#>  arc                        fit S1 S2 n
#>  EngLC -> Recognition       x   x  x  2
#>  FamilyEcon -> SchoolType   x   x  x  2
#>  SchoolType -> SchoolLang   x   x  x  2
#>  Metacog -> Production      x   x  .  1
#>  Metacog -> Verify          x   x  .  1
#>  Recognition -> Verify      x   x  .  1
#>  ErrorDetect -> Metacog     x   x  .  1
#>  Recognition -> ErrorDetect x   x  .  1
#>  EngLC -> SchoolLang        x   .  .  0
#>  EngLC -> Production        x   .  .  0
#>  FamilyEcon -> Metacog      x   .  .  0
#>  FamilyEcon -> Production   x   .  .  0
#>  FamilyEcon -> ErrorDetect  x   .  .  0
#>  SchoolLang -> Production   x   .  .  0
#>  SchoolLang -> Recognition  x   .  .  0
#>  ErrorDetect -> Production  x   .  .  0
#>  ErrorDetect -> Verify      x   .  .  0
#>  Recognition -> Metacog     x   .  .  0
#>  Production -> Metacog      .   .  x  1
#>  Verify -> Metacog          .   .  x  1
#>  Verify -> Recognition      .   .  x  1
#> Columns: S1 = tabu, BIC; S2 = PC-stable.
#> Robustness: 3 of the 18 fitted arcs appear in the same direction under all 2
#>   settings, and 6 are adjacent under all of them; 10 appear under none in this
#>   direction (EngLC -> SchoolLang, EngLC -> Production, FamilyEcon -> Metacog,
#>   FamilyEcon -> Production, FamilyEcon -> ErrorDetect, SchoolLang ->
#>   Production, SchoolLang -> Recognition, ErrorDetect -> Production, ErrorDetect
#>   -> Verify, Recognition -> Metacog).
#> Conflicting v-structures: PC-stable in 25 of the 50 resamples; the warnings
#>   were silenced, and the directions of arcs in such v-structures are less
#>   reliable.
# }
```
