#' Read IDAT Files and Assign Array Type
#'
#' Reads IDAT files and assigns the array type based on the provided information or guessed from the data.
#'
#' @param targets A data frame or data.table containing sample metadata, including the paths to the IDAT files.
#' @param arraytype A character string specifying the array platform: "450K", "EPICv1" or "EPICv2" ("EPIC" is accepted for EPIC v1, with a warning). If `NULL` or "guess", the array type detected by minfi is used. Otherwise it must match the detected one.
#'
#' @return RGSet object with assigned array type.
#' @import minfi
#'
read_meth <- function(targets, arraytype = NULL) {
  # Read IDAT files
  rgSet <- minfi::read.metharray.exp(base = NULL, targets = targets, extended = TRUE, recursive = FALSE, verbose = FALSE, force = TRUE)

  # minfi recognises the array when reading the IDATs
  detected <- guess_arraytype(rgSet)
  if (is.null(arraytype) || arraytype == "guess") {
    arraytype <- detected
  } else if (array_info(arraytype)$name != detected) {
    stop("arraytype is '", arraytype, "', but the IDAT files are from a ",
         detected, " array. Set arraytype to \"", detected, "\".", call. = FALSE)
  }
  rgSet <- set_array_annotation(rgSet, arraytype = arraytype)

  return(rgSet)
}
