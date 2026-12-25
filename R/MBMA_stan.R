#' Fitting a model-based meta-analysis model using Stan
#'
#' `MBMA_stan` fits a model-based meta-analysis model using Stan.
#'
#' Treatment effects are modelled relative to the reference arm of each study, which is the
#' arm with the lowest dose. If all studies include placebo (dose = 0), these are effects versus
#' placebo. For studies without placebo, the expected effect of dose d is f(d) - f(d_ref),
#' where f is the dose-response function and d_ref is the lowest dose of the study. Then,
#' `mu` (and its prior) refers to the response in the reference arm. Predictions for
#' doses below the lowest dose, including dose = 0, are extrapolations which rely on f.
#'
#' @export
#' @param data Data frame created by `create_MetaStan_dat`. Its long format needs the columns
#' `responders` and `sampleSize` (binomial), `mean` and `std.err` (normal), or `count` and
#' `exposure` (Poisson). Exposure is given on the original scale (e.g. person-years).
#' The arm with the lowest dose is the reference arm of a study. Usually, this is placebo (dose = 0).
#' See Details for studies without placebo.
#' @param Pred_doses A numerical vector specifying the doses which prediction will be made.
#' @param mu_prior A numerical vector specifying the parameter of the normal prior
#' density for baseline risks, first value is parameter for mean, second is for standard deviation.
#' Default is c(0, 10).
#' @param alpha_prior A numerical vector specifying the parameter of the normal prior
#' density for the alpha parameter, first value is parameter for mean, second is for standard deviation.
#' Default is c(0, 10). Needed for linear and linear log-dose models.
#' @param Emax_prior A numerical vector specifying the parameter of the normal prior
#' density for Emax parameter, first value is parameter for mean, second
#' is for standard deviation. Default is c(0, 10). Needed for emax and sigmoidal models.
#' @param ED50_prior A numerical vector specifying the parameter of the normal prior
#' density for ED50 parameter, first value is parameter for mean, second
#' is for standard deviation. Default is c(0, 10). Needed for emax and sigmoidal models.
#' @param ED50_prior_dist A string specifying the prior density for the ED50 parameter,
#' `functional` is for a functional uniform prior, `half-normal` for uniform prior, `half-cauchy` for
#' half-cauchy prior.
#' @param tau_prior A numerical value specifying the standard dev. of the prior density
#' for heterogenety stdev. Default is 0.5.
#' @param tau_prior_dist A string specifying the prior density for the heterogeneity standard deviation,
#' option is `half-normal` for half-normal prior, `uniform` for uniform prior, `half-cauchy` for
#' half-cauchy prior.
#' @param gamma_prior A numerical vector specifying the parameter of the normal prior
#' density for gamma parameter, first value is parameter for mean, second
#' is for standard deviation. Default is c(1, 2). Needed for sigmoidal model.
#' @param dose_response A string specifying the function defining the dose-response model.
#' Options include "linear", "log-linear", "emax", and "sigmoidal".
#' @param likelihood A string specifying the likelihood of distributions defining the statistical
#' model. Options include "normal", "binomial", and "Poisson".
#' @param re A string specifying whether random-effects are included to the model. When `FALSE`, the
#' model corresponds to a fixed-effects model. The default is `TRUE`.
#' @param ncp A string specifying whether to use a non-centered parametrization.
#' The default is `TRUE`.
#' @param adapt_delta A numerical value specfying the target average proposal acceptance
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
#' @return an object of class `stanfit` returned by `rstan::sampling`
#' @references Boucher M, et al. The many flavors of model-based meta-analysis:
#' Part I-Introduction and landmark data. \emph{CPT: Pharmacometrics and Systems Pharmacology}.
#' 2016;5:54-64.
#' @references Guenhan BK, Roever C, Friede T. MetaStan: An R package for meta-analysis
#' and model-based meta-analysis using Stan. In preparation.
#' @references Mawdsley D, et al. Model-based network meta-analysis: A
#' framework for evidence synthesis of clinical trial data.
#' \emph{CPT: Pharmacometrics and Systems Pharmacology}. 2016;5:393-401.
#' @references  Zhang J, et al. (2014). Network meta-analysis of randomized
#' clinical trials: Reporting the proper summaries. \emph{Clinical Trials}.
#' 11(2), 246–262.
#' @references Dias S, et al. Absolute or relative effects?
#' Arm-based synthesis of trial data. \emph{Research Synthesis Methods}.
#' 2016;7:23–28.
#'
#' @examples
#' \dontrun{
#'## Load the dataset
#' data('dat.Eletriptan', package = "MetaStan")
## Fitting a MBMA model
#' datMBMA = create_MetaStan_dat(dat = dat.Eletriptan,
#'                               armVars = c(dose = "d",
#'                                           responders = "r",
#'                                           sampleSize = "n"),
#'                               nArmsVar = "nd")
#'
#' MBMA.Emax  <- MBMA_stan(data = datMBMA,
#'                         likelihood = "binomial",
#'                         dose_response = "emax",
#'                         Pred_doses = seq(0, 80, length.out = 11),
#'                         mu_prior = c(0, 100),
#'                         Emax_prior = c(0, 100),
#'                         tau_prior_dist = "half-normal",
#'                         tau_prior = 0.5)
#' plot(MBMA.Emax) + ggplot2::xlab("Doses (mg)") + ggplot2::ylab("response probabilities")
#'
#' }
#'
MBMA_stan = function(data = NULL,
                     likelihood = NULL,
                     dose_response = "emax",
                     mu_prior = c(0, 10),
                     Emax_prior = c(0, 100),
                     alpha_prior = c(0, 100),
                     tau_prior = 0.5,
                     tau_prior_dist = "half-normal",
                     ED50_prior = c(-2.5, 1.8),
                     ED50_prior_dist = "functional",
                     gamma_prior = c(1, 2),
                     Pred_doses,
                     re = TRUE,
                     ncp = TRUE,
                     chains = 4,
                     iter = 2000,
                     warmup = 1000,
                     adapt_delta = 0.95,
                     ...) {
  ################ check arguments
  link <- option_to_code(likelihood, LIKELIHOOD_CODES, "likelihood")
  dose_response_num <- option_to_code(dose_response, DOSE_RESPONSE_CODES, "dose_response")
  tau_prior_dist_num <- option_to_code(tau_prior_dist, TAU_PRIOR_CODES, "tau_prior_dist")
  ED50_prior_dist_num <- option_to_code(ED50_prior_dist, ED50_PRIOR_CODES, "ED50_prior_dist")

  data_wide <- data$data_wide
  data_long <- data$data_long
  if (!is.data.frame(data_long)) { stop("Data MUST be a data frame!!!") }

  ################ prepare data
  data_long <- cbind(ID = 1:nrow(data_long), data_long)
  dose <- as.numeric(as.character(data_long$dose))

  # Reference arm of each study: lowest dose (usually placebo)
  if (anyNA(dose)) { stop("Data must not contain missing doses !!!") }
  lowest_dose  <- stats::ave(dose, data_long$study, FUN = min)
  is_reference <- dose == lowest_dose
  if (any(table(data_long$study[is_reference]) != 1)) {
    stop("The lowest dose (reference, usually placebo) must be unique in each study !!!")
  }
  if (any(lowest_dose > 0)) {
    message("Note: ", length(unique(data_long$study[lowest_dose > 0])), " studies have no ",
            "placebo arm (dose = 0). Their lowest dose is used as the reference.")
  }

  if (missing(Pred_doses)) {
    Pred_doses <- seq(from = 0, to = max(dose, na.rm = TRUE), length.out = 30)
  }

  # In Stan, "alpha" is the slope of the (log-)linear models, and Emax otherwise
  if (dose_response %in% c("emax", "sigmoidal")) {
    alpha_prior <- Emax_prior
  }

  stanDat <- c(list(Nobs = nrow(data_long),
                    link = link,
                    st = data_long$study,
                    Nst = max(data_long$study),
                    dose = dose,
                    ndose = data_wide$nd,
                    Npred = length(Pred_doses),
                    Pred_doses = Pred_doses),
               prepare_outcome(data_long, likelihood),
               list(maxdose = max(dose),
                    mu_prior = mu_prior,
                    alpha_prior = alpha_prior,
                    ED50_prior = ED50_prior,
                    gamma_prior = gamma_prior,
                    ED50_prior_dist = ED50_prior_dist_num,
                    tau_prior = tau_prior,
                    tau_prior_dist = tau_prior_dist_num,
                    dose_response = dose_response_num,
                    re = as.numeric(re),
                    ncp = as.numeric(ncp),
                    b_ndx = data_long$ID[is_reference],     # reference arms
                    t_ndx = data_long$ID[!is_reference]))   # other arms

  ################ fit the model
  fit <- rstan::sampling(stanmodels$MBMA,
                         data = stanDat,
                         chains = chains,
                         iter = iter,
                         warmup = warmup,
                         control = list(adapt_delta = adapt_delta),
                         ...)

  if (fit@mode != 0) {
    stop("Sampling failed. See the messages of Stan above !!!")
  }
  fit_sum     <- rstan::summary(fit)$summary
  convergence <- check_convergence(fit, fit_sum)

  out <- list(fit = fit,
              fit_sum = fit_sum,
              data = stanDat,
              data_wide = data_wide,
              data_long = data_long,
              Rhat.max = convergence$Rhat.max,
              N_EFF.min = convergence$N_EFF.min,
              tau_prior_dist = tau_prior_dist,
              ED50_prior_dist = ED50_prior_dist)
  class(out) <- "MBMA_stan"

  return(out)
}
