# Helper function to set the array and annotation of a minfi object from
# epipe's array table (see array_info())
set_array_annotation <- function(mSetSqn, arraytype) {
  info <- array_info(arraytype)
  mSetSqn@annotation <- c(array = info$array, annotation = info$annotation)
  return(mSetSqn)
}
