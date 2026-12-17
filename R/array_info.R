# One row per supported array type: the names, annotation and genome build that
# every step uses. minfi's own default annotations are the same (minfi 1.60).
array_table <- data.frame(
  name       = c("450K", "EPICv1", "EPICv2"),
  array      = c("IlluminaHumanMethylation450k", "IlluminaHumanMethylationEPIC",
                 "IlluminaHumanMethylationEPICv2"),
  annotation = c("ilmn12.hg19", "ilm10b4.hg19", "20a1.hg38"),
  genome     = c("hg19", "hg19", "hg38"),
  dmrcate    = c("450K", "EPICv1", "EPICv2"),
  sesame     = c("HM450", "EPIC", "EPIC"),
  dbsnp      = c("147", "147", "151"), # newest common SNPs in the annotation package
  stringsAsFactors = FALSE
)

# Look up an array type: epipe's name ("450K", "EPICv1", "EPICv2") or minfi's
# array name (e.g. "IlluminaHumanMethylationEPIC"). "EPIC" is accepted as the
# former name of EPIC v1, with a warning. Returns the table row as a list.
array_info <- function(arraytype) {
  if (length(arraytype) != 1 || is.na(arraytype)) {
    stop("`arraytype` must be one of: ", paste(array_table$name, collapse = ", "),
         call. = FALSE)
  }
  if (identical(arraytype, "EPIC")) {
    warning('arraytype "EPIC" is deprecated: use "EPICv1" for EPIC v1 arrays.',
            call. = FALSE)
    arraytype <- "EPICv1"
  }
  i <- match(arraytype, array_table$name)
  if (is.na(i)) i <- match(arraytype, array_table$array)
  if (is.na(i)) {
    stop("Unsupported array type '", arraytype, "'. epipe supports: ",
         paste(array_table$name, collapse = ", "), ".", call. = FALSE)
  }
  as.list(array_table[i, ])
}
