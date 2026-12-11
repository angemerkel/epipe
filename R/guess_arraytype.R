#' Guess type of DNA methylation array.
#'
#' Returns the array type of an RGChannelSet as epipe names it ("450K",
#' "EPICv1" or "EPICv2"). minfi recognises the array when it reads the IDAT
#' files and records it in `annotation(rgSet)`; this function translates it.
#'
#' @param rgSet An RGChannelSet read by minfi.
#' @return Array type: "450K", "EPICv1" or "EPICv2". Other arrays give an error.
#' @keywords internal

guess_arraytype <- function(rgSet) {
  array_info(minfi::annotation(rgSet)[["array"]])$name
}
