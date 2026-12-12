# Word report of a learned network

`bn_report()` writes a .docx file with what a report of a
Bayesian-network analysis needs, collected from the objects rather than
typed (tutorial Section 10): the data and settings, the software, the
verification checklist
([`bn_check()`](https://malouche.github.io/edubn/reference/bn_check.md)),
and Table C1, every pair of nodes with its bootstrap strength and
direction probability, the number of sensitivity settings that keep it
(from
[`bn_sensitivity()`](https://malouche.github.io/edubn/reference/bn_sensitivity.md))
and its posterior probability under model averaging (from a
[`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md)
result with `interval = "bma"`). Effects passed in `effects` get one
table each.

## Usage

``` r
bn_report(
  fit,
  file,
  check = NULL,
  sensitivity = NULL,
  effects = NULL,
  overwrite = FALSE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- file:

  Path of the .docx file to write.

- check:

  Optional
  [`bn_check()`](https://malouche.github.io/edubn/reference/bn_check.md)
  result; computed if missing.

- sensitivity:

  Optional
  [`bn_sensitivity()`](https://malouche.github.io/edubn/reference/bn_sensitivity.md)
  result.

- effects:

  Optional
  [`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md)
  result or list of them.

- overwrite:

  Set to `TRUE` to replace an existing file.

## Value

The path of the file, invisibly.

## Details

The report uses the officer and flextable packages, which must be
installed.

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
if (requireNamespace("officer", quietly = TRUE) &&
  requireNamespace("flextable", quietly = TRUE))
  bn_report(fit, file.path(tempdir(), "edubn_report.docx"))
#> Wrote /var/folders/0d/qgxjv4kj29qb3zjdq9q75qth0000gn/T//Rtmpk0cXiA/edubn_report.docx.
# }
```
