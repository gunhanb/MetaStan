# Reproduces the Bayesian results of Section 6 ("Example revisited") in
#   Guenhan BK, Roever C, Friede T (2020). Random-effects meta-analysis of few
#   studies involving rare events. Research Synthesis Methods 11(1):74-90.
#   doi:10.1002/jrsm.1370
#
# Published values are taken from the text of the preprint, arXiv:1809.04407.
#
# Usage: source(system.file("scripts", "reproduce_RSM2020.R", package = "MetaStan"))
#        RSM2020_results

library(MetaStan)
data("dat.Crins2014", package = "MetaStan")

# Analyze one outcome of the Crins dataset (arm 1: control, arm 2: experimental).
# Studies which did not report the outcome are excluded.
fit_outcome <- function(events_control, events_experimental, ...) {
  dat <- data.frame(r1 = events_control,      n1 = dat.Crins2014$cont.total,
                    r2 = events_experimental, n2 = dat.Crins2014$exp.total)
  dat <- dat[complete.cases(dat), ]

  meta_stan(data = create_MetaStan_dat(dat, armVars = c(responders = "r", sampleSize = "n")),
            likelihood = "binomial",
            mu_prior = c(0, 10),
            tau_prior = 0.5, tau_prior_dist = "half-normal",
            chains = 4, iter = 11000, warmup = 1000,
            seed = 2020, refresh = 0, ...)
}

fit_deaths <- function(...) fit_outcome(dat.Crins2014$cont.deaths, dat.Crins2014$exp.deaths, ...)
fit_PTLD   <- function(...) fit_outcome(dat.Crins2014$cont.PTLD.events, dat.Crins2014$exp.PTLD.events, ...)

RSM2020_fits <- list(
  "Death, WIP"   = fit_deaths(delta = 250),
  "Death, Vague" = fit_deaths(theta_prior = c(0, 100)),
  "PTLD, WIP"    = fit_PTLD(delta = 250),
  "PTLD, Vague"  = fit_PTLD(theta_prior = c(0, 100))
)

# Posterior medians, and 95% highest density interval (HDI) for the odds ratio.
# The HDI is computed on the log scale, and then transformed.
summarize_fit <- function(x) {
  theta    <- as.vector(rstan::extract(x$fit, pars = "theta")$theta)
  interval <- exp(HDInterval::hdi(theta, credMass = 0.95))
  c(OR = exp(median(theta)), lower = interval[[1]], upper = interval[[2]],
    tau = x$fit_sum["tau[1]", "50%"])
}

RSM2020_results <- data.frame(
  t(sapply(RSM2020_fits, summarize_fit)),
  # The odds ratios with vague priors are shown only graphically in the paper
  paper_OR    = c(0.57, NA, 1.99, NA),
  paper_lower = c(0.21, NA, 0.20, NA),
  paper_upper = c(1.46, NA, 25.35, NA),
  paper_tau   = c(0.30, 0.28, 0.33, 0.33)
)

print(round(RSM2020_results, 2))
