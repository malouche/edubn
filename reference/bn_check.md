# Verification checklist for a learned network

`bn_check()` runs the 12 checks of the tutorial's verification checklist
(Section 9, osf/R/09_verification.R) on a
[`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md)
result. Each check gets a status: `"ok"`, `"flag"` (something a reader
must be told), `"manual"` (a comparison only the analyst can make, with
what to compare) or `"not checked"` (the input it needs was not given).

## Usage

``` r
bn_check(
  fit,
  reported_arcs = NULL,
  tests = NULL,
  effects = NULL,
  verbose = TRUE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- reported_arcs:

  Optional: the arcs named in the text, as a character vector such as
  `"EngLC -> Recognition"` or a two-column matrix or data frame (from,
  to).

- tests:

  Optional: a
  [`bn_ci_test()`](https://malouche.github.io/edubn/reference/bn_ci_test.md)
  result or a list of them.

- effects:

  Optional: a
  [`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md)
  result or a list of them.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

A data frame of class `bn_check` (`item`, `check`, `status`, `finding`),
printed and returned invisibly.

## Details

1.  Settings: every setting is recorded, and the averaged network can be
    rebuilt from strengths rounded to three decimals, as a report prints
    them.

2.  Random numbers: the generator kind is recorded with the seed.

3.  Masked functions: which package supplies `parents()`, `children()`,
    `nodes()` and `ancestors()` in the current session.

4.  Threshold: pairs within two Monte Carlo standard errors of the
    threshold, and pairs exactly at it.

5.  Cycle avoidance: arcs above the threshold left out.

6.  Extension to a DAG: whether `cextend()` succeeded.

7.  Complete arc list: the arcs of the network against `reported_arcs`,
    the arcs named in the text.

8.  Orientation: within-tier arcs with direction probability between .4
    and .6.

9.  Interventional computation: edubn computes do() on the mutilated
    network; nodes with parents, for which conditioning differs from
    do(), are listed.

10. Independence tests: the tests in `tests` record their statistic,
    reference distribution, permutations and seed.

11. Power and uncertainty: the simulated support at this n, and whether
    the intervals in `effects` include structural uncertainty.

12. Coding: the variables and levels, to compare with the measures
    described in the text.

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
bn_check(fit)
#> edubn verification checklist: 6 ok, 3 flagged, 1 manual, 2 not checked
#> 
#>  1. Settings [ok]
#>     tabu, BDe score (iss 10), 50 bootstrap resamples, data-driven threshold
#>     .500, hard prior, parameters Bayesian with iss 10. Rebuilding the averaged
#>     network from strengths rounded to three decimals gives the same network.
#>  2. Random numbers [ok]
#>     Seed 1 with RNG L'Ecuyer-CMRG/Inversion/Rejection, recorded in the fit; the
#>     same seed under another generator kind gives other resamples.
#>  3. Masked functions [ok]
#>     parents(): not attached, children(): not attached, nodes(): not attached,
#>     ancestors(): not attached. edubn calls bnlearn with the prefix and never
#>     attaches gRbase.
#>  4. Threshold [flag]
#>     19 pair(s) within two Monte Carlo standard errors (.141) of .500:
#>     FamilyEcon - Metacog (.640), FamilyEcon - Production (.640), EngLC -
#>     Production (.620), SchoolLang - Recognition (.620), Metacog - Recognition
#>     (.600), Production - ErrorDetect (.600), ErrorDetect - Verify (.580),
#>     SchoolLang - Production (.580), EngLC - SchoolLang (.520), SchoolType -
#>     Recognition (.500), SchoolLang - Verify (.500), EngLC - SchoolType (.480),
#>     GAIFreq - Production (.480), SchoolLang - ErrorDetect (.440), GAIFreq -
#>     ErrorDetect (.420), EngLC - ErrorDetect (.400), SchoolLang - Metacog
#>     (.400), GAIFreq - Verify (.400), Production - Verify (.400); exactly at it,
#>     so dropped: SchoolType - Recognition, SchoolLang - Verify.
#>  5. Cycle avoidance [ok]
#>     No arc above the threshold was left out.
#>  6. Extension to a DAG [ok]
#>     cextend() succeeded.
#>  7. Complete arc list [not checked]
#>     Pass reported_arcs to compare the 18 arcs of the network with those named
#>     in the text.
#>  8. Orientation [flag]
#>     9 within-tier arc(s), 4 not identified (direction probability .4 to .6):
#>     Metacog -> Production (.531), ErrorDetect -> Metacog (.523), ErrorDetect ->
#>     Production (.533), Recognition -> Metacog (.533).
#>  9. Interventional computation [ok]
#>     edubn computes do() exactly on the mutilated network (mutilated(), then a
#>     junction tree), never by conditioning. Nodes with parents, for which
#>     conditioning is not do(): SchoolType, SchoolLang, Metacog, Production,
#>     ErrorDetect, Recognition, Verify.
#> 10. Independence tests [not checked]
#>     Pass the bn_ci_test() results to record them.
#> 11. Power and uncertainty [flag]
#>     Simulated support at n = 92 and 10 nodes: weak effects nothing, moderate
#>     effects nothing, strong effects nothing. Pass the bn_effect() results to
#>     check their intervals.
#> 12. Coding [manual]
#>     Compare with the measures in the text: EngLC (Inherited/NotInherited);
#>     FamilyEcon (Comfortable/Modest/VeryComf); SchoolType
#>     (International/Private/Public); SchoolLang (Arabic/Bilingual/English);
#>     GAIFreq (High/Low/Mid); Metacog (High/Low); Production
#>     (Elaborated/Minimal); ErrorDetect (Detected/NotDetected); Recognition
#>     (Correct/Incorrect); Verify (Few/Multi).
# }
```
