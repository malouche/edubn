# Sample-size guidance from the simulation study

`bn_sample_size()` looks up what the tutorial's simulation study (P5)
found for a network of `p` nodes learned from `n` respondents with the
tutorial's pipeline: the highest level supported for weak, moderate and
strong effects, the operating characteristics behind it, and the
smallest simulated sample size that reaches each level.

## Usage

``` r
bn_sample_size(
  n,
  p,
  effect = c("weak", "moderate", "strong"),
  threshold = c("data", "fixed"),
  iss = 10,
  verbose = TRUE
)
```

## Arguments

- n:

  Number of complete cases.

- p:

  Number of nodes.

- effect:

  Effect sizes to report: any of `"weak"`, `"moderate"`, `"strong"`.

- threshold:

  `"data"` for the data-driven threshold (default) or `"fixed"` for the
  threshold .50.

- iss:

  Imaginary sample size of the BDe score; values other than 10 were
  simulated only for 10 nodes with moderate effects.

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

A data frame of class `bn_sample_size`, printed and returned invisibly,
one row per effect: the grid point used, the level at `n`, TPR, FDR,
orientation accuracy, coverage and sign-error rate there, and the
smallest simulated n reaching the skeleton, CPDAG and interventional
levels (`NA` if none up to 1000).

## Details

The levels and their criteria: skeleton, mean true-positive rate (TPR)
of adjacencies at least .80 and false-discovery rate (FDR) at most .20;
CPDAG, in addition at least .80 of compelled arcs oriented correctly;
interventional, in addition 90% interval coverage of the focal risk
ratio and at most 5% sign errors. The simulated designs have 7, 10 and
14 nodes and n = 60, 92, 150, 250, 500 and 1000; the lookup is
conservative, using the largest simulated n not above `n` and the
smallest simulated p not below `p`. Effects are odds ratios of 1.5
(weak), 2.5 (moderate) and 4.5 (strong) per arc.

The guidance describes simulated networks, not yours. To check what your
own fitted network can recover at your sample size, use
[`bn_power()`](https://malouche.github.io/edubn/reference/bn_power.md).

## Examples

``` r
bn_sample_size(92, 10)
#> Simulated support for n = 92 and 10 nodes (P5 grid n = 92, p = 10, data-driven threshold):
#>   weak     effects (OR 1.5): nothing supported (TPR .55, FDR .59)
#>   moderate effects (OR 2.5): nothing supported (TPR .75, FDR .45)
#>   strong   effects (OR 4.5): nothing supported (TPR .85, FDR .31)
#>   Criteria: skeleton needs TPR >= .80 and FDR <= .20; directions add orientation accuracy >= .80; effect sizes add 90% interval coverage and sign errors <= 5%.
#> 
#> At the grid point (n = 92, p = 10):
#>  effect   TPR FDR orient cover sign err
#>  weak     .55 .59 .52    .58   .14     
#>  moderate .75 .45 .71    .41   .08     
#>  strong   .85 .31 .93    .57   .02     
#> 
#> Smallest simulated n reaching each level (p = 10):
#>  effect   skeleton       CPDAG          interventional
#>  weak     not up to 1000 not up to 1000 not up to 1000
#>  moderate 500            500            not up to 1000
#>  strong   150            150            not up to 1000
#> These figures describe simulated networks with odds ratios of 1.5, 2.5 and 4.5
#>   per arc, not your network; bn_power() checks what your fitted network can
#>   recover at your sample size.
bn_sample_size(250, 7, effect = "strong")
#> Simulated support for n = 250 and 7 nodes (P5 grid n = 250, p = 7, data-driven threshold):
#>   strong   effects (OR 4.5): adjacencies (skeleton) (TPR .85, FDR .05)
#>   Criteria: skeleton needs TPR >= .80 and FDR <= .20; directions add orientation accuracy >= .80; effect sizes add 90% interval coverage and sign errors <= 5%.
#> 
#> At the grid point (n = 250, p = 7):
#>  effect TPR FDR orient cover sign err
#>  strong .85 .05 .68    .77   .00     
#> 
#> Smallest simulated n reaching each level (p = 7):
#>  effect skeleton CPDAG          interventional
#>  strong 92       not up to 1000 not up to 1000
#> These figures describe simulated networks with odds ratios of 1.5, 2.5 and 4.5
#>   per arc, not your network; bn_power() checks what your fitted network can
#>   recover at your sample size.
```
