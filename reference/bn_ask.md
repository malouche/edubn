# Ask an equity question of a learned network

`bn_ask()` answers one of the six equity questions of the tutorial's
translation table (Table 1) with the network quantity that matches it,
and prints beside the values the condition under which the quantity has
the reading the question wants and the sample-size support it needs.

## Usage

``` r
bn_ask(
  fit,
  question = c("decoupling", "screening_off", "channel_exclusivity", "compensability",
    "leverage", "access_vs_engagement"),
  x = NULL,
  z = NULL,
  outcomes = NULL,
  levels = NULL,
  contrasts = NULL,
  a = NULL,
  b = NULL,
  B = 50000,
  seed = NULL,
  min_p = 0.05
)
```

## Arguments

- fit:

  A `bn_fit` object from
  [`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md).

- question:

  One of `"decoupling"`, `"screening_off"`, `"channel_exclusivity"`,
  `"compensability"`, `"leverage"`, `"access_vs_engagement"`.

- x, z:

  Variable names; see Details for their role in each question.

- outcomes:

  Outcome variables; by default the last tier (without `x` and `z`).

- levels:

  Outcome levels, a named character vector; by default the last level of
  each outcome.

- contrasts:

  Levels `c(lo, hi)` for the variables set by do(): a named list, or for
  a single variable a character vector; by default the first and last
  levels.

- a, b:

  For compensability, the two interventions compared: named lists of
  levels.

- B:

  Number of permutations for the tests.

- seed:

  A whole number, required for the two testing questions.

- min_p:

  Smallest probability of a mediator setting used for the controlled
  direct effect.

## Value

An object of class `bn_answer`, printed and returned invisibly: a list
with `question`, `quantity`, `identification`, `needed` (support level),
`value` (a data frame or list of the values) and `support`.

## Details

- `"decoupling"`:

  Are `x` and `z` independent? d-separation in the learned DAG,
  bootstrap strength of the pair and a marginal permutation
  mutual-information test. Needs `seed`.

- `"screening_off"`:

  For each outcome Y, does `z` screen off `x` (Y independent of `x`
  given `z`), and the reverse? Permutation tests in the order Y *\|\|*
  `x` \| `z`, then Y *\|\|* `z` \| `x`, outcome by outcome, with the
  matching d-separation statements. Needs `seed`.

- `"channel_exclusivity"`:

  Does `x` reach an outcome directly or only through other variables?
  Direct arc and number of indirect directed paths; total effect,
  edge-specific (natural direct) contrast along the arc and the range of
  the controlled direct effect over mediator settings with probability
  at least `min_p` under do(`x` = lo).

- `"compensability"`:

  Can more of `z` make up for missing `x`? P(Y \| do(`a`)) against P(Y
  \| do(`b`)). By default `a` sets `x` to its last level and `z` to its
  second-to-last level, and `b` sets `x` to its first level and `z` to
  its last level.

- `"leverage"`:

  Which single intervention moves an outcome most? Risk difference and
  ratio of each outcome under do() on each variable in `x` (by default
  every variable outside the last tier), and the largest absolute
  difference per outcome.

- `"access_vs_engagement"`:

  Is the use variable `x` linked to the others? Its adjacencies in the
  DAG and its strongest bootstrap pair strength against the threshold.

Interventional quantities are exact (junction tree on the mutilated
network) and hold only under causal sufficiency and the stated tier
order, and only as well as the structure was learned; use
[`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md)
for an interval.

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
bn_ask(fit, "compensability", x = "EngLC", z = "FamilyEcon",
  outcomes = "Metacog")
#> Compensability: can FamilyEcon make up for missing EngLC?
#> Quantity: P(Y | do(EngLC = NotInherited, FamilyEcon = Modest)) against P(Y |
#>   do(EngLC = Inherited, FamilyEcon = VeryComf)): difference and ratio.
#> 
#>  outcome       P(a) P(b) RD   RR  
#>  Metacog = Low .662 .247 .415 2.68
#> (a: do(EngLC = NotInherited, FamilyEcon = Modest); b: do(EngLC = Inherited,
#>  FamilyEcon = VeryComf); RD and RR: a against b. A ratio above 1 means
#>  FamilyEcon does not make up for missing EngLC at these levels.)
#> 
#> Identification: Causal sufficiency (no unmeasured common cause of EngLC or
#>   FamilyEcon and the outcome) and correct tier order. Both are roots of the
#>   network, so do() equals conditioning.
#> Support: this needs effect sizes (interventional level); in the simulation for
#>   n = 92 and 10 nodes it is not reached for weak, moderate or strong effects.
bn_ask(fit, "access_vs_engagement", x = "GAIFreq")
#> Access vs engagement: is GAIFreq linked to the other variables?
#> Quantity: Adjacencies of GAIFreq in the learned DAG and its strongest bootstrap
#>   pair strength against the threshold.
#> 
#> Adjacent in the network: none. Strongest bootstrap pair: Production, strength
#>   .480 against the threshold .500 (within .05 of it).
#> 
#> Identification: Faithfulness only: under it a node with no adjacencies has no
#>   causal link to anything measured. No causal assumption is needed to say that
#>   GAIFreq carries no information about the other variables in the fitted
#>   network.
#> Support: this needs adjacencies (skeleton level); in the simulation for n = 92
#>   and 10 nodes it is not reached for weak, moderate or strong effects.
# }
```
