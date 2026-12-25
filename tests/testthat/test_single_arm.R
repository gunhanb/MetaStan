
context("Checking single-arm studies and dose-response data without placebo")

fit_quietly <- function(...) suppressMessages(suppressWarnings(...))
single_arm_dat <- function(r, n) {
  create_MetaStan_dat(data.frame(r1 = r, n1 = n, nd = 1),
                      armVars = c(responders = "r", sampleSize = "n"))
}

test_that("Pooled proportions agree with metafor.", {
  skip_on_cran()
  skip_if_not_installed("metadat")

  dat <- metadat::dat.crisafulli2020
  reference <- metafor::rma(measure = "PLO", xi = cases, ni = total, data = dat)
  for (ncp in c(TRUE, FALSE)) {
    fit <- fit_quietly(meta_stan(single_arm_dat(dat$cases, dat$total), "binomial",
                                 theta_prior = c(0, 10), tau_prior = 1, ncp = ncp, iter = 4000,
                                 warmup = 1000, seed = 1, refresh = 0))
    expect_true(fit$single_arm)
    expect_lt(abs(fit$fit_sum["theta", "50%"] - as.numeric(reference$b)), 0.05)
    expect_lt(abs(fit$fit_sum["tau[1]", "50%"] - sqrt(reference$tau2)), 0.1)
  }
  expect_output(print(fit), "Pooled proportion")

  pdf(NULL)
  on.exit(dev.off())
  expect_error(forest_plot(fit, labels = dat$study), NA)
})

test_that("Pooled means and rates agree with conjugate results.", {
  skip_on_cran()

  # fixed effect and vague prior: inverse variance weighting, and total count / total exposure
  normal <- list(data_wide = data.frame(nd = rep(1, 3)),
                 data_long = data.frame(study = 1:3, mean = c(1, 2, 4), std.err = c(1, 0.5, 1)))
  fit <- fit_quietly(meta_stan(normal, "normal", theta_prior = c(0, 100), re = FALSE,
                               seed = 1, refresh = 0))
  expect_lt(abs(fit$fit_sum["theta", "mean"] - 13 / 6), 0.05)

  poisson <- list(data_wide = data.frame(nd = rep(1, 3)),
                  data_long = data.frame(study = 1:3, count = c(50, 100, 250),
                                         exposure = c(1000, 1000, 2000)))
  fit <- fit_quietly(meta_stan(poisson, "poisson", theta_prior = c(0, 100), re = FALSE,
                               seed = 1, refresh = 0))
  expect_lt(abs(fit$fit_sum["theta", "50%"] - log(0.1)), 0.02)
})

test_that("Studies must have the same number of arms, and theta_prior is needed.", {
  mixed <- create_MetaStan_dat(data.frame(r1 = 1:2, n1 = 10, r2 = c(NA, 3), n2 = c(NA, 10),
                                          nd = 1:2), armVars = c(responders = "r", sampleSize = "n"))
  expect_error(meta_stan(mixed, "binomial", theta_prior = c(0, 1)), "one arm")
  expect_error(meta_stan(single_arm_dat(1:3, 10), "binomial", delta = 250), "theta_prior")
})

test_that("MBMA_stan uses the lowest dose as reference, if there is no placebo arm.", {
  skip_on_cran()

  # linear dose-response on the log odds scale: slope 0.5, without heterogeneity
  doses <- list(c(1, 2, 4), c(2, 4), c(1, 4), 3)
  long <- do.call(rbind, lapply(seq_along(doses), function(j) {
    data.frame(study = j, dose = doses[[j]], sampleSize = 1e4,
               responders = round(1e4 * plogis(-2 + 0.5 * doses[[j]])))
  }))
  dat <- list(data_long = long, data_wide = data.frame(nd = lengths(doses)))
  for (ncp in c(TRUE, FALSE)) {
    fit <- fit_quietly(MBMA_stan(dat, "binomial", dose_response = "linear", ncp = ncp,
                                   Pred_doses = 0:4, tau_prior = 0.1, seed = 1, refresh = 0))
    expect_lt(abs(fit$fit_sum["alpha", "50%"] - 0.5), 0.05)
    expect_lt(abs(fit$fit_sum["Pred_probs[1]", "50%"] - plogis(-2)), 0.02)
    expect_lt(abs(fit$fit_sum["Pred_probs[5]", "50%"] - plogis(0)), 0.03)
  }
})

test_that("MBMA_stan fits and plots the sorafenib data without placebo arms.", {
  skip_on_cran()
  skip_if_not_installed("metadat")

  dat <- metadat::dat.ursino2021
  id <- match(dat$study, unique(dat$study))
  soraf <- list(data_long = data.frame(study = id, dose = dat$dose, responders = dat$events,
                                       sampleSize = dat$total),
                data_wide = data.frame(nd = as.vector(table(id))))
  expect_message(fit <- suppressWarnings(MBMA_stan(soraf, "binomial", dose_response = "emax",
                                                   Emax_prior = c(0, 10), seed = 1, refresh = 0)),
                 "no placebo")
  expect_lt(fit$Rhat.max, 1.05)
  pdf(NULL)
  on.exit(dev.off())
  expect_error(print(plot(fit)), NA)
})
