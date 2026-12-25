
context("Checking model comparison")

test_that("compare_MBMA returns LOO-IC and its standard error.", {
  skip_on_cran()

  data("dat.Eletriptan", package = "MetaStan")
  datMBMA <- create_MetaStan_dat(dat = dat.Eletriptan)
  fit_model <- function(dose_response) {
    MBMA_stan(data = datMBMA, likelihood = "binomial", dose_response = dose_response,
              chains = 2, seed = 1, refresh = 0)$fit
  }
  fits <- list(fit_model("linear"), fit_model("emax"))
  res  <- suppressWarnings(compare_MBMA(fits))
  loo_emax <- suppressWarnings(loo::loo(loo::extract_log_lik(fits[[2]])))

  expect_equal(colnames(res), c("looic", "se_looic"))
  expect_equal(rownames(res), c("model2", "model1"))      # best model first
  expect_equal(res[["model2", "looic"]], loo_emax$estimates["looic", "Estimate"],
               tolerance = 0.02)
})
