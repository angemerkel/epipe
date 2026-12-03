#' Age prediction
#'
#' This function predicts biological age from DNA methylation data.
#'
#' Clocks need all their CpGs. Probe filtering in [prep()] (SNPs, cross-reactive
#' probes, sex chromosomes) removes some of them, which biases the prediction,
#' so pass the normalized data from before the filtering as `beta_source`. The
#' pipeline does this.
#'
#' @param object MethylSet (or other minfi object) whose `colData()` receives the
#'   predicted age.
#' @param clock_name Name of the age clock used to predict age. Default=Horvath (horvath 2013). Currently "Hannum", "Levine", "BNN", "skinHorvath", "PedBE", "Wu", "TL", "BLUP", "EN" are available.
#' @param predict_age Logical value, whether to predict age or not. Default=TRUE
#' @param beta_source Object whose beta values are used for the prediction
#'   (default: `object`). Must contain all samples of `object`.
#'
#' @return `object` with the predicted age in `colData()$predictedAge`. A clock
#'   that cannot be estimated for the data (e.g. too many of its CpGs missing)
#'   gives `NA`, with a warning.
#' @import minfi
#' @export
#'
#' @examples
#' data("mSet_normalized")
#' ageprediction(mSet_normalized,clock_name='Horvath')

ageprediction<-function(object,clock_name='Horvath',predict_age=TRUE,beta_source=object){
  if (predict_age==TRUE){

    beta_values<-minfi::getBeta(beta_source)
    missing_samples <- setdiff(colnames(object), colnames(beta_values))
    if (length(missing_samples) > 0) {
      stop("`beta_source` lacks samples of `object`: ",
           paste(missing_samples, collapse = ", "), call. = FALSE)
    }
    beta_values <- beta_values[, colnames(object), drop = FALSE]

    #Be sure that row names are correctly named (specially for EPICv2 arrays)
    rownames(beta_values)<- sub("_.*$", "", rownames(beta_values))

    #Predict age
    methylclock<-as.data.frame(methylclock::DNAmAge(beta_values,clocks = clock_name))
    predicted_age<-as.numeric(methylclock[[clock_name]])
    predicted_age<-predicted_age[match(colnames(object), methylclock$id)]
    if (all(is.na(predicted_age))) {
      warning("The ", clock_name, " clock could not be estimated for these data ",
              "(e.g. too many of its CpGs are missing); predictedAge is NA.",
              call. = FALSE)
    }

    #Add the predicted age to the object metadata
    object$predictedAge<-predicted_age

  }

  return(object)
}
