# Synthetic data from a fitted network, with a disclosure summary

`bn_synthetic()` draws `n` rows from the fitted network (`rbn()`) and
reports what a release of them would disclose about the respondents
behind the fit (the checks of the tutorial's synthetic-data validation,
P4):

## Usage

``` r
bn_synthetic(
  fit,
  n = fit$settings$n,
  seed = NULL,
  file = NULL,
  confirm = FALSE,
  verbose = TRUE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- n:

  Number of synthetic rows; by default the number of complete cases in
  the fit.

- seed:

  A whole number. Required.

- file:

  Optional path of a CSV file to write.

- confirm:

  Set to `TRUE` to write `file` without being asked.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_synthetic`, printed and returned invisibly: a
list with `data` (the synthetic rows), `disclosure` (the counts above),
`sparse` (the sparse CPT cells, by node) and `settings`.

## Details

- synthetic rows that coincide with the answer pattern of a real
  complete case, against the number the model implies (the sum of the
  model probabilities of the real patterns) and its binomial 95% range,
  and the same probability with the variables independent at their real
  margins, which shows how far the dependences of the model concentrate
  it on real patterns;

- real complete cases whose pattern occurs in the synthetic file,
  against the expected number;

- real patterns held by only one or two respondents that occur in the
  synthetic file, against the expected number;

- conditional-probability-table cells estimated from one to four
  respondents, which a release carries in smoothed form.

Only counts are printed and returned; the patterns themselves are never
listed. Synthetic rows are not respondents: a row that coincides with a
real pattern was drawn from the model, which gives that pattern some
probability, not copied. Respondents dropped by
[`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md) for
missing values are not part of the checks.

With `file`, the rows are written as CSV only after the summary is
printed and the release is confirmed: interactively by a question,
otherwise by `confirm = TRUE`.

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
s <- bn_synthetic(fit, seed = 3)
#> edubn synthetic file: 92 rows drawn from the fitted network (seed 3, RNG
#>   L'Ecuyer-CMRG/Inversion/Rejection); disclosure checked against the 92
#>   complete cases behind the fit.
#> 
#> Rows equal to a real answer pattern: 22 of 92. The model gives the real
#>   patterns a total probability of .216, so 19.8 are expected (95% range 12 to
#>   28); with the variables independent, at their real margins, the probability
#>   would be .052.
#> Real complete cases whose pattern occurs in the file: 25 of 92 (expected 20.3).
#> Real patterns held by one or two respondents that occur in the file: 15 of 79
#>   (expected 14.1). They are not listed.
#> CPT cells estimated from 1-4 respondents, which the file carries in smoothed
#>   form: Metacog 4 of 12 configurations (largest probability .773, 5
#>   respondents); Production 33 of 72 configurations (largest probability .983,
#>   53 respondents); ErrorDetect 1 of 6 configurations (largest probability .607,
#>   3 respondents); Recognition 2 of 6 configurations (largest probability .853,
#>   8 respondents); Verify 2 of 8 configurations (largest probability .722, 2
#>   respondents).
#> Synthetic rows are not respondents: a row equal to a real pattern was drawn
#>   from the model, which gives that pattern some probability, not copied. No row
#>   should be described or analysed as an individual.
head(s$data)
#>          EngLC  FamilyEcon    SchoolType SchoolLang GAIFreq Metacog Production
#> 1    Inherited      Modest        Public     Arabic     Low     Low    Minimal
#> 2 NotInherited Comfortable       Private    English     Mid    High Elaborated
#> 3 NotInherited Comfortable International    English    High     Low    Minimal
#> 4 NotInherited Comfortable International    English     Low     Low    Minimal
#> 5 NotInherited      Modest        Public    English    High     Low    Minimal
#> 6    Inherited Comfortable       Private    English     Mid     Low Elaborated
#>   ErrorDetect Recognition Verify
#> 1 NotDetected     Correct  Multi
#> 2    Detected     Correct  Multi
#> 3 NotDetected   Incorrect    Few
#> 4 NotDetected   Incorrect    Few
#> 5 NotDetected     Correct  Multi
#> 6 NotDetected   Incorrect    Few
# }
```
