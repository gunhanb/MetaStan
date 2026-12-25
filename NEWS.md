# MetaStan 1.1.0

The default models of version 1.0.0 are unchanged.

## New features

* `meta_stan()` supports relative risks and risk differences for binomial data, using the new
  argument `transformation` (#13). Based on a contribution by Ryan Field (#14).
* `meta_stan()` supports single-arm studies, e.g. proportions, prevalences, means or rates (#9).
* `MBMA_stan()` supports studies without a placebo arm: the lowest dose of each study is the
  reference (#4).

* Convergence checks follow current recommendations (Vehtari et al, 2021): a warning is given if
  the rank-normalized Rhat is larger than 1.01 (before 1.1), or if the bulk or tail effective
  sample size is smaller than 100 per chain. Hence, warnings may be more frequent.

## Bug fixes which change results

* `meta_stan()` with `ncp = FALSE` returned wrong results: the random effects were not centered
  at the treatment effect `theta`. The default (`ncp = TRUE`) was not affected.
* Poisson likelihood: `exposure` is now given on the original scale (e.g. person-years), as in
  `metastan_data()`. Before, it was undocumented that the logarithm had to be given.
  **Existing code which uses log exposures must be changed.**
* `MBMA_stan()` with normal likelihood: the pointwise log-likelihood, and hence the LOO-IC, was wrong.
* `MBMA_stan()` returned wrong results if the placebo arm was not the first arm of a study.

## Other bug fixes

* `plot()` for `MBMA_stan` objects works for studies with more than four arms.
* `MBMA_stan()` works with `re = FALSE` and with `ncp = FALSE`. Before, it stopped with an error.
* `compare_MBMA()` accepts a list of `MBMA_stan` objects, as documented. Lists of `stanfit`
  objects still work.
* `forest_plot()` supports normal and Poisson likelihoods and fixed-effects models, and
  uses the argument `digits` for all numbers.
* Missing outcomes (e.g. due to wrong `armVars`) and failed sampling
  give informative error messages.
* The Stan output of `MBMA_stan()` no longer contains the matrices `Sigma` and `Sigma_chol`, and
  the one of `meta_stan()` no longer contains unused elements of `u`.

## Maintenance

* Stan programs use the new array syntax, since the old one was removed in Stan 2.33.
  `rstan` (>= 2.26.0) is now required.
* `compare_MBMA()` returned wrong columns (ELPD instead of LOO-IC) with `loo` (>= 2.10.0).
* Invalid values of the arguments `tau_prior_dist`, `ED50_prior_dist`, `param` and `cov`,
  and missing columns in the data give informative error messages.
* The results of Guenhan, Roever and Friede (2020) can be reproduced using the script
  `system.file("scripts", "reproduce_RSM2020.R", package = "MetaStan")`.
* Documentation: the second parameter of the normal priors is the standard deviation,
  not the variance. Treatment and control arms of `dat.Berkey1995` were interchanged.
* Internal code was simplified.
