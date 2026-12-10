# Interventional effect of one variable on outcomes

`bn_effect()` computes the probability of each outcome level under
`do(exposure = lo)` and `do(exposure = hi)`, exactly, by variable
elimination on the mutilated network (a junction tree compiled with
gRain), and from them the risk difference and the risk ratio. Beside
each it gives the same contrast by ordinary conditioning, which differs
from do() when the exposure has parents, and the E-value of the risk
ratio.

## Usage

``` r
bn_effect(
  fit,
  exposure,
  outcomes = NULL,
  contrast = NULL,
  levels = NULL,
  interval = c("fixed", "pipeline", "bma", "none"),
  B = NULL,
  conf = 0.95,
  seed = NULL,
  cores = 1,
  control = list(),
  verbose = TRUE
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- exposure:

  Name of the variable set by do().

- outcomes:

  Names of the outcome variables; by default the variables of the last
  tier.

- contrast:

  Two levels of `exposure`, `c(lo, hi)`; by default its first and last
  levels. Effects are `hi` against `lo`.

- levels:

  Outcome levels whose probability is reported: a named character
  vector, one per outcome; by default the last level of each outcome.

- interval:

  `"fixed"`, `"pipeline"`, `"bma"` (see Details) or `"none"`.

- B:

  Number of replicates: parametric samples, pipeline resamples or
  posterior draws. By default 500, 200 or 1000.

- conf:

  Coverage of the percentile interval.

- seed:

  A whole number; required for the interval.

- cores:

  Number of cores for the replicates (and the chains).

- control:

  Settings of the pipeline and BMA intervals, a list with any of
  `R_inner` (inner bootstrap resamples, default 100), `iterations` (MCMC
  iterations per chain, default 1e5), `stepsave` (keep every
  `stepsave`-th DAG, default 50), `chains` (default 2) and `burnin`
  (share of each chain discarded, default 0.2).

- verbose:

  If `TRUE` (the default), print the result before returning it; `FALSE`
  returns it silently.

## Value

An object of class `bn_effect`, printed and returned invisibly: a data
frame with one row per outcome (`outcome`, `level`, `p_lo`, `p_hi`,
`RD`, `RR`, the conditional `p_lo_cond`, `p_hi_cond`, `RD_cond`, the
number of directed `paths` from the exposure, the interval limits
`RD_lower`, `RD_upper`, `RR_lower`, `RR_median`, `RR_upper`, `RR_one`
(share of replicates with a risk ratio of 1, that is no directed path),
`E_value` and `E_value_ci`), with the replicates in attribute
`replicates` and the diagnostics of the interval in attribute
`diagnostics`.

## Details

Three intervals are available, as in the tutorial
(osf/R/07_uncertainty.R). All are percentile intervals, drawn on
L'Ecuyer-CMRG streams in the main process, so the result does not depend
on `cores`; the caller's generator is restored.

- `"fixed"` (method (a)): `B` samples of size n are drawn from the
  fitted network and the parameters re-estimated on each, with the
  structure held fixed. It ignores uncertainty about the structure: with
  no directed path from the exposure to an outcome, the risk ratio is 1
  in every sample. Default `B = 500`.

- `"pipeline"` (method (b), or (c) when the fit used the soft tier
  prior): the rows are resampled and the whole pipeline is rerun on each
  resample, bootstrap averaging with `control$R_inner` inner resamples
  included. A resample of n rows holds only about 63% of distinct rows;
  the duplicates look like strong evidence to the score, so the resample
  networks are denser than the fit and this interval is overconfident
  about structure. Default `B = 200`.

- `"bma"` (method (d)): DAGs are sampled from their posterior by
  partition MCMC (BiDAG package) with the fit's BDe score and the tier
  blacklist, `B` DAGs are taken evenly from the pooled chains, and
  parameters are drawn from their Dirichlet posterior given each. This
  is the preferred measure of structural uncertainty. Chain k uses seed
  `seed + k - 1` and the parameter draws `seed + chains`. The gamma
  variates are drawn on the log scale, so the draws differ slightly from
  the tutorial's. Default `B = 1000`.

The effects are effects only under causal sufficiency (no unmeasured
common cause of the exposure and an outcome, or of two variables on a
path between them) and the stated tier order, and only as well as the
structure was learned. The E-value (VanderWeele and Ding, 2017) is the
smallest risk ratio that an unmeasured confounder would need with both
the exposure and the outcome to move the estimate to 1; for the interval
it is computed at the limit nearer 1, and is 1 when the interval
contains 1.

## References

VanderWeele, T. J. and Ding, P. (2017). Sensitivity analysis in
observational research: introducing the E-value. *Annals of Internal
Medicine*, 167(4), 268-274.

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
bn_effect(fit, "EngLC", c("ErrorDetect", "Recognition"), B = 100,
  seed = 2)
#> edubn effect of do(EngLC): NotInherited against Inherited (n = 92).
#> Exact probabilities on the mutilated network (junction tree). Interval:
#>   parametric bootstrap with the structure fixed, 100 samples of 92 refitted
#>   with iss 10 (seed 2, RNG L'Ecuyer-CMRG/Inversion/Rejection), 95% percentile.
#> 
#>  outcome                   P(lo) P(hi) RD   RR   interval     E-value    
#>  ErrorDetect = NotDetected .594  .720  .127 1.21 1.07 to 1.34 1.72 (1.34)
#>  Recognition = Incorrect   .157  .552  .395 3.51 1.79 to 4.63 6.47 (2.97)
#> (P(lo), P(hi): under do(EngLC = Inherited) and do(EngLC = NotInherited); RD,
#>  RR: hi against lo; E-value of the estimate (of the interval).)
#> Conditioning: EngLC has no parents in the network, so conditioning on it gives
#>   the same probabilities as do().
#> Reading: effects under causal sufficiency (no unmeasured common cause of the
#>   exposure and an outcome, or of variables on a path between them) and the
#>   stated tier order, and only as well as the structure was learned. The E-value
#>   is the risk ratio an unmeasured confounder would need with both the exposure
#>   and the outcome to explain the estimate away.
#> The fixed-structure interval ignores uncertainty about the structure itself.
#> Support: this needs effect sizes (interventional level); in the simulation for
#>   n = 92 and 10 nodes it is not reached for weak, moderate or strong effects.
# }
```
