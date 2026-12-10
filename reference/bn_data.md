# Prepare survey data and tiers for a Bayesian network

`bn_data()` checks that every variable is categorical, sets the order of
its levels, keeps the complete cases, and builds the tier blacklist: no
arc may point from a later tier into an earlier one. It prints a short
report on what it did, the sparse levels, and the sample-size support
for the number of rows and variables.

## Usage

``` r
bn_data(data, tiers, levels = NULL, missing = "complete", verbose = TRUE)
```

## Arguments

- data:

  A data frame, or the path to a CSV file.

- tiers:

  A list of character vectors, one per tier, from the earliest to the
  latest. Columns of `data` not named in `tiers` are dropped.

- levels:

  Optional named list giving the order of the levels of some or all
  variables. Without it, factors keep their levels and other columns get
  their levels in sorted order. The order matters for reading results:
  the last level is the "top" level.

- missing:

  How to handle missing values. Only `"complete"` (drop incomplete rows)
  is available.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_data`, returned invisibly after the report is
printed: the prepared `data`, the `tiers`, the `blacklist`, the number
of rows dropped, the sparse levels and the simulated `support`.

## Details

The package is written for cross-sectional surveys with categorical
variables and a defensible ordering of the variables into tiers (for
example family background, schooling, technology use, engagement).
Clustered or multilevel data, survey weights, longitudinal waves and
continuous variables are not supported. `bn_data()` says so when a
dropped column looks like a cluster identifier, and stops when a
variable in `tiers` is numeric with many distinct values: discretise
such a variable first, with a stated rule.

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
```
