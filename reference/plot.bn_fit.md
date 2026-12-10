# Plot a learned network

Draws the DAG of a
[`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md)
result with bnlearn's base-graphics plot method. Use
[`summary()`](https://rdrr.io/r/base/summary.html) for the strengths
behind each arc.

## Usage

``` r
# S3 method for class 'bn_fit'
plot(x, ...)
```

## Arguments

- x:

  A `bn_fit` object.

- ...:

  Passed to bnlearn's plot method for `bn` objects.

## Value

`x`, invisibly.
