# edubn: tiered categorical Bayesian networks for education equity research

edubn runs the workflow of the tutorial on tiered categorical Bayesian
networks:
[`bn_data()`](https://malouche.github.io/edubn/reference/bn_data.md)
reads the file and builds the tier blacklist,
[`bn_learn()`](https://malouche.github.io/edubn/reference/bn_learn.md)
learns a bootstrap-averaged network,
[`bn_sensitivity()`](https://malouche.github.io/edubn/reference/bn_sensitivity.md)
relearns it under other settings,
[`bn_ask()`](https://malouche.github.io/edubn/reference/bn_ask.md) and
[`bn_ci_test()`](https://malouche.github.io/edubn/reference/bn_ci_test.md)
answer the equity questions,
[`bn_effect()`](https://malouche.github.io/edubn/reference/bn_effect.md)
gives interventional effects with intervals,
[`bn_sample_size()`](https://malouche.github.io/edubn/reference/bn_sample_size.md)
and
[`bn_power()`](https://malouche.github.io/edubn/reference/bn_power.md)
say what the sample size supports,
[`bn_check()`](https://malouche.github.io/edubn/reference/bn_check.md)
runs the verification checklist,
[`bn_synthetic()`](https://malouche.github.io/edubn/reference/bn_synthetic.md)
draws a synthetic file and
[`bn_report()`](https://malouche.github.io/edubn/reference/bn_report.md)
writes a Word report.

## Details

Every function that draws random numbers takes a required seed, uses the
L'Ecuyer-CMRG generator for its own draws and restores the caller's
random-number state. gRbase is used through its namespace only and is
never left attached, so it cannot mask bnlearn's functions.

See
[`vignette("edubn")`](https://malouche.github.io/edubn/articles/edubn.md)
for a worked example on the synthetic file that ships with the package.

## See also

Useful links:

- <https://malouche.github.io/edubn/>

## Author

Dhafer Malouche
