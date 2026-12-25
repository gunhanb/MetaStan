
context("Reproducing the results of Guenhan, Roever and Friede (2020)")

test_that("Pediatric transplantation example agrees with the published results.", {
  skip_on_cran()

  script <- system.file("scripts", "reproduce_RSM2020.R", package = "MetaStan")
  env <- new.env()
  capture.output(source(script, local = env))
  results <- env$RSM2020_results
  wip <- results[c("Death, WIP", "PTLD, WIP"), ]

  ## log odds ratios: medians and limits of the highest density intervals
  expect_true(all(abs(log(wip$OR) - log(wip$paper_OR)) < 0.1))
  expect_true(all(abs(log(wip$lower) - log(wip$paper_lower)) < 0.25))
  expect_true(all(abs(log(wip$upper) - log(wip$paper_upper)) < 0.25))
  ## heterogeneity
  expect_true(all(abs(results$tau - results$paper_tau) < 0.05))
})
