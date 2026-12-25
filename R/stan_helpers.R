# Internal helpers shared by meta_stan() and MBMA_stan().
# None of these functions are exported.

# Integer codes used in the Stan programs (see the data blocks in inst/stan)
LIKELIHOOD_CODES     <- c("normal" = 1, "binomial" = 2, "poisson" = 3)
TAU_PRIOR_CODES      <- c("half-normal" = 1, "uniform" = 2, "half-cauchy" = 3)
ED50_PRIOR_CODES     <- c("functional" = 1, "half-normal" = 2)
DOSE_RESPONSE_CODES  <- c("linear" = 1, "log-linear" = 2, "emax" = 3, "sigmoidal" = 4)

# Options of "transformation" in meta_stan(), and the scale of theta
EFFECT_MEASURES <- c("none" = "log odds ratio",
                     "relative_risk" = "log relative risk",
                     "risk_difference" = "risk difference")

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

# Largest Rhat and smallest effective sample size (bulk or tail) of all parameters, with
# warnings if the sampler did not converge or had divergent transitions.
# Thresholds: Vehtari et al (2021), doi:10.1214/20-BA1221
check_convergence <- function(fit) {
  draws <- as.array(fit)                       # iterations x chains x parameters
  diagnostic <- function(f) {
    values <- apply(draws, 3, function(x) f(matrix(x, ncol = dim(draws)[2])))
    values[is.finite(values)]                  # constants have no diagnostics
  }
  Rhat.max  <- max(diagnostic(rstan::Rhat))
  N_EFF.min <- min(diagnostic(rstan::ess_bulk), diagnostic(rstan::ess_tail))
  N_EFF.required <- 100 * dim(draws)[2]

  if (Rhat.max > 1.01 || N_EFF.min < N_EFF.required) {
    warning("The chains may not have converged: maximal Rhat is ", signif(Rhat.max, 4),
            " (should be at most 1.01), minimal effective sample size is ", round(N_EFF.min),
            " (should be at least ", N_EFF.required, ").\n",
            "Consider increasing iter and warmup, or changing ncp.",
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

# Initial values of the relative risk and risk difference models: no treatment effect,
# and all arms at the pooled risk
risk_inits <- function(stanDat) {
  p_pooled <- (sum(stanDat$r) + 0.5) / (sum(stanDat$n) + 1)
  Nst <- max(stanDat$st)
  function() {
    inits <- list(theta = 0)
    if (stanDat$re) {
      inits$tau <- array(min(0.1, stanDat$tau_prior / 2), dim = 1)
    }
    if (stanDat$re && !stanDat$ncp) {
      inits$logit_control   <- array(stats::qlogis(p_pooled), dim = Nst)
      inits$logit_treatment <- inits$logit_control
    } else {
      inits$mu_raw <- array(if (stanDat$link == 4) log(p_pooled) else p_pooled, dim = Nst)
      if (stanDat$re) { inits$u <- array(0, dim = c(1, Nst)) }
    }
    if (stanDat$mreg) { inits$beta <- array(0, dim = c(1, stanDat$ncov)) }
    inits
  }
}

# Used by forest_plot(): observed effects (yi) and their variances (vi) on the scale
# of theta. Arms are ordered as control, treatment within each study.
observed_effects <- function(stanDat, single_arm = FALSE) {
  if (single_arm) {
    return(switch(stanDat$link,
                  data.frame(yi = stanDat$y, vi = stanDat$y_se^2),
                  metafor::escalc(measure = "PLO", xi = stanDat$r, ni = stanDat$n),
                  metafor::escalc(measure = "IRLN", xi = stanDat$count,
                                  ti = exp(stanDat$exposure))))
  }

  control   <- stanDat$t == 0
  treatment <- stanDat$t == 1
  binomial_effects <- function(measure) {
    metafor::escalc(measure = measure,
                    ai = stanDat$r[treatment], n1i = stanDat$n[treatment],
                    ci = stanDat$r[control],   n2i = stanDat$n[control])
  }

  switch(stanDat$link,
         data.frame(yi = stanDat$y[treatment] - stanDat$y[control],
                    vi = stanDat$y_se[treatment]^2 + stanDat$y_se[control]^2),
         binomial_effects("OR"),
         metafor::escalc(measure = "IRR",
                         x1i = stanDat$count[treatment],
                         t1i = exp(stanDat$exposure[treatment]),
                         x2i = stanDat$count[control],
                         t2i = exp(stanDat$exposure[control])),
         binomial_effects("RR"),
         binomial_effects("RD"))
}
