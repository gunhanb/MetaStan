#' Print meta_stan object
#'
#' Takes an \code{meta_stan} object which is obtained by function \code{meta_stan} and print
#' the model and data information such as model type used in the model.
#'
#'
#' @param x A \code{meta_stan} object.
#' @param digits An integer indicating the number of decimal places.
#' @param ... Further arguments passed to or from other methods.
#' @return The return value is invisible \code{NULL}
#' @export
print.meta_stan <- function(x, digits = 2, ...) {
  if (!is.element("meta_stan", class(x)))
    stop("Argument 'x' must be an object of class \"meta_stan\".")
  cat("Meta-analysis using MetaStan \n\n")
  cat("Maximum Rhat:", signif(x$Rhat.max, digits=3),"\n")
  cat("Minimum Effective Sample Size:", signif(x$N_EFF.min, digits=digits),"\n\n")

  stanDat <- x$stanDat
  single_arm <- isTRUE(x$single_arm)
  if (!single_arm) {
    print_prior("mu", " Normal", stanDat$mu_prior)
  }
  print_prior("theta", " Normal", c(stanDat$theta_prior[1], round(stanDat$theta_prior[2], 2)))
  if (stanDat$mreg) {
    print_prior("beta", " Normal", stanDat$beta_prior)
  }
  if (stanDat$re) {
    print_prior("tau", x$tau_prior_dist, stanDat$tau_prior)
    cat("\n")
  }

  if (single_arm) {
    scale <- c("mean", "log odds", "log rate")[stanDat$link]
    print_estimate(paste0("Pooled estimate (theta), ", scale, " scale"), x, "theta", digits)
    if (stanDat$link != 1) {
      # quantiles can be transformed directly (unlike the mean)
      back_transform <- if (stanDat$link == 2) stats::plogis else exp
      cat(if (stanDat$link == 2) "Pooled proportion\n" else "Pooled rate\n")
      print(signif(back_transform(x$fit_sum["theta", c("2.5%", "50%", "97.5%")]), digits + 1))
      cat("\n")
    }
  } else if (stanDat$link > 3) {
    print_estimate(paste0("Treatment effect (theta) estimates, ",
                          EFFECT_MEASURES[[x$transformation]], " scale"), x, "theta", digits)
  } else {
    print_estimate("Treatment effect (theta) estimates", x, "theta", digits)
  }
  if (stanDat$mreg) {
    print_estimate("Beta coeffients", x, "beta[1,1]", digits)
  }

  if (stanDat$re) {
    if (x$interval.type == "shortest") {
      cat("Heterogeneity stdev (tau)\n")
      tau <- summarize_tau(x)
      print(round(cbind("Mean"  = x$fit_sum["tau[1]", "mean"],
                        "Lower" = tau[["lower"]],
                        "50%"   = tau[["median"]],
                        "Upper" = tau[["upper"]]), digits))
    } else {
      print_estimate("Heterogeneity stdev (tau)", x, "tau[1]", digits)
    }
  }

  return(invisible())
}
