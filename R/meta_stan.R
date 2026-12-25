#' Fitting a meta-analysis model using Stan
#'
#' `meta_stan` fits a meta-analysis model using Stan.
#'
#' @export
#' @param data Data frame created by `create_MetaStan_dat`. Its long format needs the columns
#' `responders` and `sampleSize` (binomial), `mean` and `std.err` (normal), or `count` and
#' `exposure` (Poisson). Exposure is given on the original scale (e.g. person-years).
#' @param mu_prior A numerical vector specifying the parameter of the normal prior
#' density for baseline risks, first value is parameter for mean, second is for standard deviation.
#' Default is c(0, 10).
#' @param theta_prior A numerical vector specifying the parameter of the normal prior
#' density for treatment effect estimate, first value is parameter for mean, second
#' is for standard deviation. Default is NULL.
#' @param delta A numerical value specifying the upper bound of the a priori interval for
#' treatment effect on odds ratio scale (\emph{Guenhan et al (2020)}). This is used to calculate
#' a normal weakly informative prior.
#' for theta. Thus when this argument is specified, `theta` should be left empty. Default is NULL.
#' @param tau_prior A numerical value specifying the standard dev. of the prior density
#' for heterogeneity stdev. Default is 0.5.
#' @param tau_prior_dist A string specifying the prior density for the heterogeneity standard deviation,
#' option is `half-normal` for half-normal prior, `uniform` for uniform prior, `half-cauchy` for
#' half-cauchy prior.
#' @param beta_prior A numerical vector specifying the parameter of the normal prior
#' density for beta coefficients in a meta-regression model, first value is parameter for mean, second
#' is for standard deviation. Default is c(0, 100).
#' @param param Paramteriztaion used. The default is the `Smith` model suggested by
#' Smith et al (1995). The alternative is `Higgins` is the common meta-analysis
#' model (Simmonds and Higgins, 2014).
#' @param likelihood A string specifying the likelihood function defining the statistical
#' model. Options include  `normal`, `binomial`, and `Poisson`.
#' @param re A string specifying whether random-effects are included to the model. When `FALSE`, the
#' model corresponds to a fixed-effects model. The default is `TRUE`.
#' @param ncp A string specifying whether to use a non-centered parametrization.
#' The default is `TRUE`.
#' @param interval.type A string specifying the type of interval estimate. Options
#'  include
#' shortest credible interval `shortest` (default) and qui-tailed credible interval
#' `central`.
#' @param mreg A string specifying whether to fit a meta-regression model.
#' The default is `FALSE`.
#' @param cov A numeric vector or matrix specifying trial-level covariates (in each row).
#' This is needed when `mreg = TRUE`.
#' @param adapt_delta A numerical value specifying the target average proposal acceptance
#' probability for adaptation. See Stan manual for details. Default is 0.95. In general
#' you should not need to change adapt_delta unless you see a warning message about
#' divergent transitions, in which case you can increase adapt_delta from the
#' default to a value closer to 1 (e.g. from 0.95 to 0.99, or from 0.99 to 0.999, etc).
#' @param iter A positive integer specifying the number of iterations for each chain
#' (including warmup). The default is 2000.
#' @param warmup A positive integer specifying the number of warmup (aka burnin)
#' iterations per chain. The default is 1000.
#' @param chains A positive integer specifying the number of Markov chains.
#' The default is 4.
#' @param ... Further arguments passed to or from other methods.
#' @return an object of class `MetaStan`.
#' @references Guenhan BK, Roever C, Friede T. MetaStan: An R package for meta-analysis
#' and model-based meta-analysis using Stan. In preparation.
#' @references Guenhan BK, Roever C, Friede T. Random-effects meta-analysis of
#' few studies involving
#' rare events \emph{Resarch Synthesis Methods} 2020; doi:10.1002/jrsm.1370.
#' @references Jackson D, Law M, Stijnen T, Viechtbauer W, White IR. A comparison of 7
#' random-effects models for meta-analyses that estimate the summary odds ratio.
#' \emph{Stat Med} 2018;37:1059--1085.
#' @references Kuss O. Statistical methods for meta-analyses including information
#' from studies without any events-add nothing to nothing and succeed nevertheless,
#' \emph{Stat Med}, 2015; 4; 1097--1116, doi: 10.1002/sim.6383.
#'
#' @examples
#' \dontrun{
#'
#' ## TB dataset
#' data('dat.Berkey1995', package = "MetaStan")
#' ## Fitting a Binomial-Normal Hierarchical model using WIP priors
#' dat_MetaStan <- create_MetaStan_dat(dat = dat.Berkey1995,
#'                                     armVars = c(responders = "r", sampleSize = "n"))
#'
#'  ma.stan  <- meta_stan(data = dat_MetaStan,
#'                            likelihood = "binomial",
#'                            mu_prior = c(0, 10),
#'                            theta_prior = c(0, 100),
#'                            tau_prior = 0.5,
#'                            tau_prior_dist = "half-normal")
#' print(ma.stan)
#' forest_plot(ma.stan)
#'
#'
#' meta.reg.stan  <- meta_stan(data = dat_MetaStan,
#'                            likelihood = "binomial",
#'                            mu_prior = c(0, 10),
#'                            theta_prior = c(0, 100),
#'                            tau_prior = 0.5,
#'                            tau_prior_dist = "half-normal",
#'                            mreg = TRUE,
#'                            cov = dat.Berkey1995$Latitude)
#'
#' print(meta.reg.stan)
#' }
#'
meta_stan = function(data = NULL,
                     likelihood = NULL,
                     mu_prior = c(0, 10),
                     theta_prior = NULL,
                     tau_prior = 0.5,
                     tau_prior_dist = "half-normal",
                     beta_prior = c(0, 100),
                     delta = NULL,
                     param = "Smith",
                     re = TRUE,
                     ncp = TRUE,
                     interval.type = "shortest",
                     mreg = FALSE,
                     cov = NULL,
                     chains = 4,
                     iter = 2000,
                     warmup = 1000,
                     adapt_delta = 0.95,
                     ...) {
  ################ check arguments
  link <- option_to_code(likelihood, LIKELIHOOD_CODES, "likelihood")
  tau_prior_dist_num <- option_to_code(tau_prior_dist, TAU_PRIOR_CODES, "tau_prior_dist")

  if (!(param %in% c("Smith", "Higgins"))) {
    stop("Function argument \"param\" must be equal to \"Smith\" or \"Higgins\" !!!")
  }
  if (is.null(delta) && is.null(theta_prior)) {
    stop("Function argument \"delta\" or \"theta_prior\" must be specified !!!")
  }
  if (!is.null(delta) && !is.null(theta_prior)) {
    stop("Either \"delta\" OR \"theta_prior\" can be specified, but not both !!!")
  }
  if (mreg && is.null(cov)) {
    stop("Function argument \"cov\" argument must be specified, when \"mreg\" is TRUE !!!")
  }
  if (mreg && !is.vector(cov)) {
    stop("Function argument \"cov\" must be a vector: only one covariate is supported !!!")
  }

  data_wide <- data$data_wide
  data_long <- data$data_long
  if (!is.data.frame(data_long)) { stop("Data MUST be a data frame!!!") }

  ################ prepare data
  # Weakly informative prior: the odds ratio is between 1/delta and delta
  # with 95% probability (Guenhan et al, 2020, Section 3.2)
  if (!is.null(delta)) {
    theta_prior <- c(0, (log(delta) - log(1/delta)) / (2 * 1.96))
  }

  # One row per covariate, one column per study (zeros without meta-regression)
  if (mreg) {
    cov_matrix <- matrix(cov, nrow = 1)
  } else {
    cov_matrix <- matrix(0, nrow = 1, ncol = nrow(data_wide))
  }

  stanDat <- c(list(Nobs = nrow(data_long),
                    t = rep(0:1, times = nrow(data_wide)),
                    link = link,
                    st = data_long$study),
               prepare_outcome(data_long, likelihood),
               list(mu_prior = mu_prior,
                    theta_prior = theta_prior,
                    tau_prior = tau_prior,
                    tau_prior_dist = tau_prior_dist_num,
                    beta_prior = beta_prior,
                    re = as.numeric(re),
                    ncp = as.numeric(ncp),
                    mreg = as.numeric(mreg),
                    cov = cov_matrix,
                    ncov = nrow(cov_matrix)))

  ################ fit the model
  model <- switch(param,
                  Smith   = stanmodels$SMA,
                  Higgins = stanmodels$SMA_Higgins)

  fit <- rstan::sampling(model,
                         data = stanDat,
                         chains = chains,
                         iter = iter,
                         warmup = warmup,
                         control = list(adapt_delta = adapt_delta),
                         ...)

  fit_sum     <- rstan::summary(fit)$summary
  convergence <- check_convergence(fit, fit_sum)

  out <- list(fit = fit,
              fit_sum = fit_sum,
              data_wide = data_wide,
              data_long = data_long,
              stanDat = stanDat,
              Rhat.max = convergence$Rhat.max,
              N_EFF.min = convergence$N_EFF.min,
              interval.type = interval.type,
              tau_prior_dist = tau_prior_dist)
  class(out) <- "meta_stan"

  return(out)
}
