# Summarise a learned network

The arc table of a
[`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md)
result: every arc of the DAG with its bootstrap strength, its direction
probability, whether it lies inside a tier, and whether its strength is
within .05 of the threshold.

## Usage

``` r
# S3 method for class 'bn_fit'
summary(object, ...)
```

## Arguments

- object:

  A `bn_fit` object.

- ...:

  Not used.

## Value

A data frame of class `summary.bn_fit`.
