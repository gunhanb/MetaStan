#' Print MBMA object
#'
#' Takes an \code{MBMA_stan} object which is obtained by function \code{MBMA_stan} and print
#' the model and data information such as model type used in the model.
#'
#' @param x A \code{MBMA_stan} object.
#' @param digits An integer indicating the number of decimal places.
#' @param ... Further arguments passed to or from other methods.
#' @return The return value is invisible \code{NULL}
#' @export
print.MBMA_stan <- function(x, digits = 2, ...) {
  if (!is.element("MBMA_stan", class(x)))
    stop("Argument 'x' must be an object of class \"MBMA_stan\".")
  cat("Model-based meta-analysis using MetaStan \n\n")
  cat("Maximum Rhat:", signif(x$Rhat.max, digits=digits),"\n")
  cat("Minimum Effective Sample Size:", signif(x$N_EFF.min, digits=digits),"\n\n")

  stanDat       <- x$data
  dose_response <- names(DOSE_RESPONSE_CODES)[stanDat$dose_response]
  has_ED50      <- dose_response %in% c("emax", "sigmoidal")
  has_gamma     <- dose_response == "sigmoidal"
  round_sd      <- function(prior) c(prior[1], round(prior[2], 2))

  print_prior("mu", " Normal", stanDat$mu_prior)
  print_prior("alpha", " Normal", round_sd(stanDat$alpha_prior))
  if (has_ED50) {
    print_prior("ED50", x$ED50_prior_dist, round_sd(stanDat$ED50_prior))
    cat("\n")
  }
  if (has_gamma) {
    print_prior("gamma", " Normal", round_sd(stanDat$gamma_prior))
  }
  if (stanDat$re) {
    print_prior("tau", x$tau_prior_dist, stanDat$tau_prior)
    cat("\n")
  }

  cat("Dose-response function =",
      if (has_gamma) "sigmoidal emax" else dose_response, "\n\n")
  print_estimate(if (has_ED50) "Emax estimates" else "alpha estimates", x, "alpha", digits)
  if (has_ED50) {
    print_estimate("ED50 estimates", x, "ED50[1]", digits)
  }
  if (has_gamma) {
    print_estimate("gamma estimates", x, "gamma[1]", digits)
  }

  if (stanDat$re) {
    # lower limit, median and upper limit of the heterogeneity stdev (tau)
    print(round(unname(summarize_tau(x)), digits))
  }

  return(invisible())
}
