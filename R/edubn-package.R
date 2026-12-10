#' edubn: tiered categorical Bayesian networks for education equity
#' research
#'
#' edubn runs the workflow of the tutorial on tiered categorical
#' Bayesian networks: [bn_data()] reads the file and builds the tier
#' blacklist, [bn_learn()] learns a bootstrap-averaged network,
#' [bn_sensitivity()] relearns it under other settings, [bn_ask()] and
#' [bn_ci_test()] answer the equity questions, [bn_effect()] gives
#' interventional effects with intervals, [bn_sample_size()] and
#' [bn_power()] say what the sample size supports, [bn_check()] runs
#' the verification checklist, [bn_synthetic()] draws a synthetic file
#' and [bn_report()] writes a Word report.
#'
#' Every function that draws random numbers takes a required seed, uses
#' the L'Ecuyer-CMRG generator for its own draws and restores the
#' caller's random-number state. gRbase is used through its namespace
#' only and is never left attached, so it cannot mask bnlearn's
#' functions.
#'
#' See `vignette("edubn")` for a worked example on the synthetic file
#' that ships with the package.
#'
#' @author Dhafer Malouche (\url{https://dhafermalouche.net})
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end

## mockable bindings: start
## mockable bindings: end
NULL
