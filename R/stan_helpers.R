# Internal helpers shared by meta_stan() and MBMA_stan().
# None of these functions are exported.

# Integer codes used in the Stan programs (see the data blocks in inst/stan)
LIKELIHOOD_CODES     <- c("normal" = 1, "binomial" = 2, "poisson" = 3)
TAU_PRIOR_CODES      <- c("half-normal" = 1, "uniform" = 2, "half-cauchy" = 3)
ED50_PRIOR_CODES     <- c("functional" = 1, "half-normal" = 2)
DOSE_RESPONSE_CODES  <- c("linear" = 1, "log-linear" = 2, "emax" = 3, "sigmoidal" = 4)

# Translate a user-facing option (e.g. "binomial") to its Stan code (e.g. 2)
option_to_code <- function(value, codes, argument) {
  if (is.null(value)) {
    stop("Function argument \"", argument, "\" must be specified !!!", call. = FALSE)
  }
  if (length(value) != 1 || !(value %in% names(codes))) {
    stop("Function argument \"", argument, "\" must be equal to ",
         paste0("\"", names(codes), "\"", collapse = " or "), " !!!", call. = FALSE)
  }
  codes[[value]]
}

# Outcome data for all likelihoods. Stan needs every outcome variable to be
# present, so those which do not belong to the chosen likelihood are placeholders.
prepare_outcome <- function(data_long, likelihood) {
  # names: variables in Stan, values: columns in the dataset
  columns <- switch(likelihood,
                    binomial = c(r = "responders", n = "sampleSize"),
                    normal   = c(y = "mean", y_se = "std.err"),
                    poisson  = c(count = "count", exposure = "exposure"))

  missing_columns <- setdiff(columns, names(data_long))
  if (length(missing_columns) > 0) {
    stop("Data must contain the column(s) ",
         paste0("\"", missing_columns, "\"", collapse = ", "),
         " when likelihood is \"", likelihood, "\" !!!", call. = FALSE)
  }

  if (anyNA(data_long[columns])) {
    stop("Column(s) ", paste0("\"", columns, "\"", collapse = ", "), " must not contain ",
         "missing values !!! Is argument \"armVars\" of create_MetaStan_dat() correct?",
         call. = FALSE)
  }

  zeros <- array(rep(0, nrow(data_long)))
  ones  <- array(rep(1, nrow(data_long)))
  outcome <- list(y = zeros, y_se = zeros,
                  r = zeros, n = ones,
                  count = zeros, exposure = zeros)
  outcome[names(columns)] <- as.list(data_long[columns])

  # The Stan programs need the offset, i.e. exposure on the log scale
  if (likelihood == "poisson") {
    if (any(outcome$exposure <= 0)) {
      stop("Column \"exposure\" must be positive (e.g. person-years, not on the log scale) !!!",
           call. = FALSE)
    }
    message("Note: \"exposure\" is expected on the original scale (e.g. person-years). ",
            "Up to MetaStan 1.0.0, it had to be given on the log scale.")
    outcome$exposure <- log(outcome$exposure)
  }
  outcome
}

# Largest Rhat and smallest effective sample size, with warnings if the
# sampler did not converge or had divergent transitions
check_convergence <- function(fit, fit_sum) {
  Rhat.max  <- max(fit_sum[, "Rhat"], na.rm = TRUE)
  N_EFF.min <- min(fit_sum[, "n_eff"], na.rm = TRUE)

  if (Rhat.max > 1.1) {
    warning("Maximal Rhat > 1.1. Consider increasing meta_stan MCMC parameters.",
            call. = FALSE)
  }

  # Divergent transitions are not supposed to happen, and can often be avoided
  # by increasing adapt_delta
  sampler_params <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_divergent <- sum(sapply(sampler_params, function(x) sum(x[, "divergent__"])))
  if (n_divergent > 0) {
    warning("In total ", n_divergent, " divergent transitions occured during ",
            "the sampling phase.\nPlease consider increasing adapt_delta closer to 1.",
            call. = FALSE)
  }

  list(Rhat.max = Rhat.max, N_EFF.min = N_EFF.min)
}

# Posterior median and 95% shortest credible interval of tau
summarize_tau <- function(x) {
  draws    <- coda::mcmc.list(rstan::As.mcmc.list(x$fit, pars = "tau[1]"))
  interval <- HDInterval::hdi(draws, credMass = 0.95)
  c(lower = interval[1], median = x$fit_sum["tau[1]", "50%"], upper = interval[2])
}

# Used by the print methods: "mu prior: Normal(0,10)"
print_prior <- function(label, distribution, parameters) {
  cat(label, " prior:", distribution, "(", paste(parameters, collapse = ","), ")\n",
      sep = "")
}

# Used by the print methods: mean, median and central 95% interval
print_estimate <- function(title, x, parameter, digits) {
  cat(title, "\n", sep = "")
  print(round(x$fit_sum[parameter, c("mean", "2.5%", "50%", "97.5%")], digits))
  cat("\n")
}

# Used by forest_plot(): observed treatment effects (yi) and their variances (vi),
# on the scale of theta. Arms are ordered as control, treatment within each study.
observed_effects <- function(stanDat) {
  control   <- stanDat$t == 0
  treatment <- stanDat$t == 1

  switch(names(LIKELIHOOD_CODES)[stanDat$link],
         normal   = data.frame(yi = stanDat$y[treatment] - stanDat$y[control],
                               vi = stanDat$y_se[treatment]^2 + stanDat$y_se[control]^2),
         binomial = metafor::escalc(measure = "OR",
                                    ai = stanDat$r[treatment], n1i = stanDat$n[treatment],
                                    ci = stanDat$r[control],   n2i = stanDat$n[control]),
         poisson  = metafor::escalc(measure = "IRR",
                                    x1i = stanDat$count[treatment],
                                    t1i = exp(stanDat$exposure[treatment]),
                                    x2i = stanDat$count[control],
                                    t2i = exp(stanDat$exposure[control])))
}
