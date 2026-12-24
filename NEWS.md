# MetaStan 1.0.1

This is a maintenance release. The user interface and the statistical models are unchanged.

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
