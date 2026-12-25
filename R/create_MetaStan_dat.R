#' Prepare model-based meta-analysis dataset for Stan.
#'
#' \code{create_MetaStan_dat} converts datasets in the one-study-per-row
#' format to one-arm-per-row format,
#'
#' The resulting data.frame can be used as data argument in \code{MBMA_stan}.
#'
#' @param dat Data in one-study-per-row format.
#' @param armVars Vector of per-arm variables
#'  The name of each component will be the column name in the resulting dataset.
#' @param nArmsVar Variable holding the number of arms for each study.
#' @return A data frame with the generated columns.
#' @author Burak Kuersad Guenhan, \email{burak.gunhan@med.uni-goettingen.de}
#' and Gert van Valkenhoef
#' @seealso \code{gemtc::mtc.data.studyrow} and \code{nmaINLA::create_INLA_dat}
#' @examples
#' \dontrun{
#' data('dat.Eletriptan')
#' ## Create the dataset suitable for MBMA_stan
#' EletriptanDat <- create_MetaStan_dat(dat = dat.Eletriptan,
#'                                      armVars = c(dose = "d",
#'                                                  responders = "r",
#'                                                  sampleSize = "n"),
#'                                      nArmsVar = 'nd')
#' ## Check that the data are correct
#' print(EletriptanDat)
#' }
#' @export
create_MetaStan_dat <- function(dat = NULL,
                                armVars = c(dose = "d",
                                            responders = "r",
                                            sampleSize = "n"),
                                nArmsVar = "nd") {

  # Pairwise meta-analysis datasets have no such column: all studies have two arms
  if (is.null(dat$nd)) { dat$nd <- 2 }

  nArms <- dat[[nArmsVar]]
  if (is.null(nArms)) {
    stop("Column \"", nArmsVar, "\" (argument \"nArmsVar\") is not found in the data !!!")
  }

  # Study (row of dat) and arm number for each row of the long dataset
  study <- rep(1:nrow(dat), times = nArms)
  arm   <- sequence(nArms)

  # Collect one per-arm variable, e.g. "r" from the columns r1, r2, ...
  # (NA if dat has no such column)
  get_arm_variable <- function(prefix) {
    unlist(Map(function(i, j) {
      column <- dat[[paste0(prefix, j)]]
      if (is.null(column)) NA else column[i]
    }, study, arm))
  }

  data_long <- data.frame(study = study,
                          lapply(armVars, get_arm_variable),
                          na = rep(nArms, times = nArms))

  return(list(data_long = data_long,
              data_wide = dat))
}
