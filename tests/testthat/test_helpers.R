
context("Checking data preparation and argument checks (no sampling)")

test_that("create_MetaStan_dat converts datasets to the long format.", {
  dat <- data.frame(d1 = c(0, 0), r1 = c(1, 2), n1 = c(10, 20),
                    d2 = c(5, 5), r2 = c(3, 4), n2 = c(11, 21),
                    d3 = c(NA, 9), r3 = c(NA, 6), n3 = c(NA, 22),
                    nd = c(2, 3))
  res <- create_MetaStan_dat(dat)

  expect_equal(res$data_long,
               data.frame(study = c(1, 1, 2, 2, 2),
                          dose = c(0, 5, 0, 5, 9),
                          responders = c(1, 3, 2, 4, 6),
                          sampleSize = c(10, 11, 20, 21, 22),
                          na = c(2, 2, 3, 3, 3)))
  expect_equal(res$data_wide, dat)
})

test_that("Studies have two arms, if the number of arms is not given.", {
  dat <- data.frame(r1 = 1:2, n1 = 10, r2 = 3:4, n2 = 10)
  res <- create_MetaStan_dat(dat, armVars = c(responders = "r", sampleSize = "n"))

  expect_equal(res$data_long$responders, c(1, 3, 2, 4))
  expect_equal(res$data_wide$nd, c(2, 2))
})

test_that("Invalid arguments give informative errors.", {
  dat <- create_MetaStan_dat(data.frame(r1 = 1, n1 = 10, r2 = 3, n2 = 10),
                             armVars = c(responders = "r", sampleSize = "n"))

  expect_error(meta_stan(dat, delta = 250), "likelihood")
  expect_error(meta_stan(dat, "gamma", delta = 250), "likelihood")
  expect_error(meta_stan(dat, "binomial"), "theta_prior")
  expect_error(meta_stan(dat, "binomial", delta = 250, theta_prior = c(0, 1)), "not both")
  expect_error(meta_stan(dat, "binomial", delta = 250, tau_prior_dist = "normal"), "tau_prior_dist")
  expect_error(meta_stan(dat, "binomial", delta = 250, param = "smith"), "param")
  expect_error(meta_stan(dat, "binomial", delta = 250, mreg = TRUE), "cov")
  expect_error(meta_stan(dat, "poisson", delta = 250), "exposure")
  expect_error(MBMA_stan(dat, "binomial", dose_response = "cubic"), "dose_response")
})
