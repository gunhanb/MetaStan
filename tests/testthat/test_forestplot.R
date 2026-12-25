
context("Checking forest plot: BCG dataset")
suppressPackageStartupMessages(library(rstan))

## Fitting a binomial-normal hierachical model
test_that("Forest plot is drawn for BCG dataset.", {
  skip_on_cran()

  set.seed(23344)
  ## Load the dataset
  data('dat.Berkey1995', package = "MetaStan")
  ## Fitting a Binomial-Normal Hierarchical model using WIP priors

  dat_long = create_MetaStan_dat(dat = dat.Berkey1995,
                                 armVars = c(responders = "r",
                                             sampleSize = "n"),
                                 nArmsVar = "nd")

  bnhm.wip.bnhm1.stan  <- meta_stan(data = dat_long,
                                    likelihood = "binomial",
                                    mu_prior = c(0, 10),
                                    theta_prior  = c(0, 10),
                                    tau_prior = 0.5,
                                    tau_prior_dist = "half-normal")

  ## The numbers in the plot depend on the MCMC draws. Hence, check the text and
  ## the elements of the plot instead of comparing it with a stored image.
  pdf(NULL)
  on.exit(dev.off())
  forest_plot(x = bnhm.wip.bnhm1.stan,
              xlab = "log-OR",
              labels = dat.Berkey1995$publication)
  labels = unlist(lapply(grid::grid.get("text", grep = TRUE, global = TRUE),
                         function(grob) as.character(grob$label)))

  expect_true(all(c(as.character(dat.Berkey1995$publication), "Summary", "Prediction") %in% labels))
  expect_true("-0.94" %in% labels)                 # observed log-OR of the first study
  expect_true(any(grepl("^Heterogeneity \\(tau\\): 0\\.[56]", labels)))
})
