
context("Checking relative risks and risk differences")

fit_quietly <- function(...) suppressMessages(suppressWarnings(...))
data("dat.Berkey1995", package = "MetaStan", envir = environment())
BCG <- create_MetaStan_dat(dat.Berkey1995, armVars = c(responders = "r", sampleSize = "n"))
metafor_fit <- function(measure, ...) {
  metafor::rma(measure = measure, ai = r2, n1i = n2, ci = r1, n2i = n1,
               data = dat.Berkey1995, ...)
}

test_that("Relative risk fits agree with metafor.", {
  skip_on_cran()

  reference <- metafor_fit("RR")
  for (param in c("Smith", "Higgins")) {
    fit <- fit_quietly(meta_stan(BCG, "binomial", transformation = "relative_risk", param = param,
                                 theta_prior = c(0, 10), seed = 1, refresh = 0))
    expect_equal(fit$transformation, "relative_risk")
    expect_equal(fit$stanDat$link, 4)
    expect_lt(fit$Rhat.max, 1.05)
    expect_lt(abs(fit$fit_sum["theta", "50%"] - as.numeric(reference$b)), 0.1)
    expect_output(print(fit), "log relative risk scale")
  }
  expect_equal(as.numeric(observed_effects(fit$stanDat)$yi), as.numeric(reference$yi))
})

test_that("Risk difference fits agree with metafor.", {
  skip_on_cran()

  # very large studies: the centered parametrization is needed
  reference <- metafor_fit("RD")
  fit <- fit_quietly(meta_stan(BCG, "binomial", transformation = "risk_difference", ncp = FALSE,
                               theta_prior = c(0, 1), tau_prior = 0.1, seed = 1, refresh = 0))
  expect_equal(fit$stanDat$link, 5)
  expect_lt(fit$Rhat.max, 1.05)
  expect_lt(rstan::get_num_divergent(fit$fit), 5)
  expect_lt(abs(fit$fit_sum["theta", "50%"] - as.numeric(reference$b)), 0.01)
  expect_equal(as.numeric(observed_effects(fit$stanDat)$yi), as.numeric(reference$yi))
})

test_that("Centered and non-centered parametrizations agree for transformations.", {
  skip_on_cran()

  data("dat.Crins2014", package = "MetaStan", envir = environment())
  Crins <- create_MetaStan_dat(dat.Crins2014[complete.cases(dat.Crins2014[c("r1", "r2")]), ],
                               armVars = c(responders = "r", sampleSize = "n"))
  tolerance <- c(relative_risk = 0.06, risk_difference = 0.015)
  for (transformation in names(tolerance)) {
    medians <- sapply(c(TRUE, FALSE), function(ncp) {
      fit <- fit_quietly(meta_stan(Crins, "binomial", transformation = transformation, ncp = ncp,
                                   theta_prior = c(0, 1), tau_prior = 0.1, seed = 1, refresh = 0))
      fit$fit_sum[c("theta", "tau[1]"), "50%"]
    })
    expect_true(all(abs(medians[, 1] - medians[, 2]) < tolerance[[transformation]]))
  }
})

test_that("Fixed-effects and meta-regression models work with transformations.", {
  skip_on_cran()

  fixed <- fit_quietly(meta_stan(BCG, "binomial", transformation = "relative_risk", re = FALSE,
                                 theta_prior = c(0, 10), seed = 1, refresh = 0))
  expect_lt(abs(fixed$fit_sum["theta", "50%"] - as.numeric(metafor::rma.mh(
    measure = "RR", ai = r2, n1i = n2, ci = r1, n2i = n1, data = dat.Berkey1995)$b)), 0.02)

  mreg <- fit_quietly(meta_stan(BCG, "binomial", transformation = "relative_risk", mreg = TRUE,
                                cov = dat.Berkey1995$Latitude, theta_prior = c(0, 10),
                                seed = 1, refresh = 0))
  reference <- metafor_fit("RR", mods = ~ Latitude)
  expect_lt(abs(mreg$fit_sum["beta[1,1]", "50%"] - reference$b[2]), 0.01)
})

test_that("Invalid transformation arguments are rejected.", {
  expect_error(meta_stan(BCG, "binomial", transformation = "log", theta_prior = c(0, 1)),
               "transformation")
  expect_error(meta_stan(BCG, "normal", transformation = "relative_risk", theta_prior = c(0, 1)),
               "only valid for")
  expect_error(meta_stan(BCG, "binomial", transformation = "risk_difference", delta = 250),
               "ratio scale")
})
