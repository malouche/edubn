# Conditional-independence tests by permutation

`bn_ci_test()` tests whether `x` and `y` are independent given `z` with
the mutual-information statistic. The p-value comes from `B`
permutations of the data (bnlearn's `"mc-mi"` test), which does not rely
on large expected counts; the asymptotic chi-square p-value is reported
beside it, with the share of expected counts below 5, so that the two
can be compared. When the data come from a fitted network, each row also
says whether the network d-separates `x` and `y` given `z`, and gives
the bootstrap strength of the pair.

## Usage

``` r
bn_ci_test(fit, x, y, z = NULL, B = 50000, seed, verbose = TRUE)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md),
  or a `bn_data` object from
  [`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md)
  (then no d-separation or strength is given).

- x, y:

  Character vectors of variable names.

- z:

  Conditioning set: `NULL` or `character(0)` for a marginal test, a
  character vector used for every test, or a list with one character
  vector per test.

- B:

  Number of permutations.

- seed:

  A whole number. Required, so that the permutation p-values can be
  reproduced.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

A data frame of class `bn_ci_test`, printed before it is returned
invisibly, with one row per test: `x`, `y`, `z`, the statistic (\\2n\\
times the mutual information, in nats), its degrees of freedom `df`, the
permutation p-value `p_perm` and its Monte Carlo standard error `mc_se`,
the asymptotic p-value `p_asym`, `low_expected` (the share of expected
counts below 5, over all strata of `z`), `dsep` and `strength`.

## Details

Several tests can be run in one call: `x` and `y` are recycled to a
common length, and `z` is either one conditioning set for every test (a
character vector) or one set per test (a list). The tests run in that
order on a single random-number stream, so a call is reproduced by its
`seed` alone. The generator is L'Ecuyer-CMRG; the caller's generator and
state are restored on exit.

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
# Is the effect of family economic capital on error detection
# screened off by the inherited language capital?
bn_ci_test(d, "ErrorDetect", "FamilyEcon", z = "EngLC", B = 5000,
  seed = 1)
#> edubn conditional-independence tests: mutual information, p-values from 5,000
#>   permutations (seed 1, RNG L'Ecuyer-CMRG/Inversion/Rejection) and from the
#>   asymptotic chi-square; n = 92.
#>  test                                stat  df p_perm   p_asym exp<5
#>  ErrorDetect _||_ FamilyEcon | EngLC 20.86 4  <.000200 <.001  42%  
#> Where more than 20% of expected counts are below 5, the asymptotic p-value is
#>   unreliable; use the permutation p-value.
```
