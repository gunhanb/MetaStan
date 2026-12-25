#' Compare MBMA fits using LOO-IC
#'
#' Takes a list of \code{MBMA_stan} fits and give
#' the model comparison results based on LOO-IC criteria. This
#' is useful to compare different dose-response models. The function
#' depends on \code{loo_compare} function from \code{loo} package.
#'
#'
#' @param model_list A list of \code{MBMA_stan} objects (or of their \code{stanfit} objects).
#' @param digits An integer indicating the number of decimal places.
#' @param ... Further arguments passed to or from other methods.
#' @references Vehtari, A, A Gelman, and J Gabry (Sept. 2017).
#' "Practical Bayesian model evaluation using leave one-out
#' cross-validation and WAIC." In: Statistics and Computing 27.5, pp. 1413–1432.
#' @seealso \code{loo::loo_compare}
#' @export
compare_MBMA <- function(model_list, digits = 2, ...) {

    if (inherits(model_list, "MBMA_stan") || !is.list(model_list)) {
      stop("Function argument \"model_list\" must be a list of MBMA_stan objects !!!")
    }
    model_list <- lapply(model_list, function(x) if (inherits(x, "MBMA_stan")) x$fit else x)

    log_lik_list <- lapply(model_list, loo::extract_log_lik)
    # optional but recommended
    r_eff_list <- lapply(model_list, function(x) {
      ll_array <- loo::extract_log_lik(x, merge_chains = FALSE)
      loo::relative_eff(exp(ll_array))
    })
    # can also pass a list of psis_loo objects to avoid recomputing loo
    loo_list <- lapply(1:length(log_lik_list), function(j) {
      loo::loo(log_lik_list[[j]], r_eff = r_eff_list[[j]])
    })
    comparison <- loo::loo_compare(loo_list, ...)

    # Select by name: the column positions depend on the version of loo.
    # Since loo 2.10.0, model names are in a column instead of the row names.
    res <- as.matrix(as.data.frame(comparison)[, c("looic", "se_looic")])
    if ("model" %in% colnames(comparison)) {
      rownames(res) <- comparison[["model"]]
    }

    return(round(res, digits))

}
