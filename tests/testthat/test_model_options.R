
context("Checking model options: parametrization, fixed effects and likelihoods")

fit_quietly <- function(...) suppressMessages(suppressWarnings(...))
median_of <- function(fit, parameter) fit$fit_sum[[parameter, "50%"]]

BCG <- function() {
  data("dat.Berkey1995", package = "MetaStan", envir = environment())
  create_MetaStan_dat(dat.Berkey1995, armVars = c(responders = "r", sampleSize = "n"))
}
Eletriptan <- function() {
  data("dat.Eletriptan", package = "MetaStan", envir = environment())
  create_MetaStan_dat(dat.Eletriptan)
}

test_that("Centered and non-centered parametrizations of meta_stan agree.", {
  skip_on_cran()

  for (param in c("Smith", "Higgins")) {
    fits <- lapply(c(TRUE, FALSE), function(ncp) {
      fit_quietly(meta_stan(BCG(), "binomial", theta_prior = c(0, 10), param = param,
                            ncp = ncp, seed = 1, refresh = 0))
    })
    for (parameter in c("theta", "tau[1]", "theta_pred[1]")) {
      expect_lt(abs(median_of(fits[[1]], parameter) - median_of(fits[[2]], parameter)), 0.06)
    }
  }
})

test_that("MBMA_stan works for all combinations of re and ncp.", {
  skip_on_cran()

  fit_model <- function(re, ncp) {
    fit_quietly(MBMA_stan(Eletriptan(), "binomial", dose_response = "emax",
                          re = re, ncp = ncp, seed = 1, refresh = 0))
  }
  non_centered <- fit_model(TRUE, TRUE)
  centered     <- fit_model(TRUE, FALSE)
  fixed        <- fit_model(FALSE, TRUE)

  expect_lt(abs(median_of(non_centered, "alpha") - median_of(centered, "alpha")), 0.15)
  expect_lt(abs(median_of(non_centered, "tau[1]") - median_of(centered, "tau[1]")), 0.05)
  expect_false("tau[1]" %in% rownames(fixed$fit_sum))
  expect_lt(fixed$Rhat.max, 1.05)
  capture.output(expect_error(print(fixed), NA))

  # lists of MBMA_stan objects and of stanfit objects are accepted
  expect_equal(suppressWarnings(compare_MBMA(list(non_centered, fixed))),
               suppressWarnings(compare_MBMA(list(non_centered$fit, fixed$fit))))
})

test_that("MBMA_stan does not depend on the order of the arms.", {
  skip_on_cran()

  dat <- Eletriptan()
  reversed <- dat
  long <- dat$data_long
  reversed$data_long <- long[order(long$study, -as.numeric(as.character(long$dose))), ]
  fits <- lapply(list(dat, reversed), function(d) {
    fit_quietly(MBMA_stan(d, "binomial", dose_response = "linear", seed = 1, refresh = 0))
  })
  expect_lt(abs(median_of(fits[[1]], "alpha") - median_of(fits[[2]], "alpha")), 0.003)
})

test_that("Pointwise log-likelihood of the normal MBMA uses single observations.", {
  skip_on_cran()

  dat <- list(data_wide = data.frame(nd = c(2, 2, 2)),
              data_long = data.frame(study = c(1, 1, 2, 2, 3, 3), dose = c(0, 1, 0, 2, 0, 3),
                                     mean = c(0, 1, 0.2, 2.1, -0.1, 3), std.err = 0.2))
  fit <- fit_quietly(MBMA_stan(dat, "normal", dose_response = "linear", seed = 1, refresh = 0))
  draws <- rstan::extract(fit$fit, c("theta", "log_lik"))
  expect_equal(unname(draws$log_lik[1, ]),
               dnorm(dat$data_long$mean, draws$theta[1, ], 0.2, log = TRUE), tolerance = 1e-6)
})

test_that("Poisson likelihood uses exposure on the original scale.", {
  skip_on_cran()

  # rate ratio = 0.5; exposures differ between arms
  dat <- list(data_wide = data.frame(nd = c(2, 2, 2)),
              data_long = data.frame(study = rep(1:3, each = 2),
                                     count = c(200, 200, 100, 25, 300, 75),
                                     exposure = c(1000, 2000, 1000, 500, 2000, 1000)))
  expect_message(fit <- suppressWarnings(meta_stan(dat, "poisson", theta_prior = c(0, 10),
                                                   re = FALSE, seed = 1, refresh = 0)),
                 "original scale")
  expect_lt(abs(median_of(fit, "theta") - log(0.5)), 0.03)

  # forest plot of a fixed-effects model: neither prediction interval nor heterogeneity
  pdf(NULL)
  on.exit(dev.off())
  forest_plot(fit)
  labels <- unlist(lapply(grid::grid.get("text", grep = TRUE, global = TRUE),
                          function(grob) as.character(grob$label)))
  expect_true(all(c("Summary", "-0.69") %in% labels))
  expect_false(any(grepl("Prediction|Heterogeneity", labels)))
})

test_that("Observed effects are on the scale of theta for all likelihoods.", {
  # (exposure is stored on the log scale)
  dat <- list(t = c(0, 1), y = c(1, 3), y_se = c(0.3, 0.4), r = c(10, 20), n = c(100, 100),
              count = c(10, 20), exposure = log(c(100, 100)))
  effect <- function(link) unlist(observed_effects(c(dat, link = link))[c("yi", "vi")])

  expect_equal(effect(1), c(yi = 2, vi = 0.25))
  expect_equal(effect(2), c(yi = log((20 * 90) / (80 * 10)), vi = 1/20 + 1/80 + 1/10 + 1/90),
               check.attributes = FALSE)
  expect_equal(effect(3), c(yi = log(2), vi = 1/10 + 1/20), check.attributes = FALSE)
})

test_that("Unsuitable data give informative errors.", {
  dat <- data.frame(r1 = 1:2, n1 = 10, r2 = 3:4, n2 = 10)
  wrong_name <- create_MetaStan_dat(dat, armVars = c(responders = "y", sampleSize = "n"))
  expect_error(meta_stan(wrong_name, "binomial", delta = 250), "armVars")

  two_lowest <- create_MetaStan_dat(cbind(dat, d1 = 0, d2 = c(0, 1), nd = 2))
  expect_error(MBMA_stan(two_lowest, "binomial"), "unique")

  expect_error(prepare_outcome(data.frame(count = 1, exposure = 0), "poisson"), "positive")
  expect_error(compare_MBMA(structure(list(), class = "MBMA_stan")), "list")
})

test_that("A warning is given only if the chains did not converge.", {
  skip_on_cran()

  convergence_warnings <- function(...) {
    messages <- character()
    withCallingHandlers(
      fit <- meta_stan(BCG(), "binomial", theta_prior = c(0, 10), seed = 1, refresh = 0, ...),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(fit = fit, n = sum(grepl("may not have converged", messages)))
  }
  good <- convergence_warnings()
  poor <- convergence_warnings(iter = 60, warmup = 30)

  expect_equal(good$n, 0)
  expect_lte(good$fit$Rhat.max, 1.01)
  expect_gte(good$fit$N_EFF.min, 400)
  expect_equal(poor$n, 1)
})
