#' Age prediction
#'
#' This function predicts age from DNA methylation data with a clock of the
#' methylclock package.
#'
#' Predicted age is a quality-control variable: it helps to spot sample
#' mix-ups and differences between groups. It is not an analysis result.
#'
#' Clocks need all their CpGs. Probe filtering in [prep()] (SNPs, cross-reactive
#' probes, sex chromosomes) removes some of them, which biases the prediction,
#' so pass the normalized data from before the filtering as `beta_source`. The
#' pipeline does this. EPICv2 probe names are reduced to their CpG name
#' (`cg00000029_TC21` to `cg00000029`); replicate probes of the same CpG are
#' averaged.
#'
#' @param object MethylSet (or other minfi object) whose `colData()` receives the
#'   predicted age.
#' @param clock_name Name of one methylclock clock that estimates an age, see
#'   `methylclock::clock_list()`: chronological, phenotypic and causal clocks
#'   (age in years, e.g. "Garma", "Horvath", "AltumAge", "skinHorvath",
#'   "PedBE", "Levine") or gestational clocks (age in weeks, e.g. "Knight",
#'   "Bohlin"). Default "Garma", the only age clock built for 450K, EPIC v1 and
#'   EPICv2 (trained on whole blood). `NULL` skips the prediction.
#' @param predict_age Logical value, whether to predict age or not. Default=TRUE
#' @param beta_source Object whose beta values are used for the prediction
#'   (default: `object`). Must contain all samples of `object`.
#'
#' @return `object` with the predicted age in `colData()$predictedAge` and, in
#'   `metadata()$age_prediction`, the clock, its tissue, the unit and a note
#'   for the report. A clock that cannot be estimated for the data (e.g. too
#'   many of its CpGs missing) gives `NA`, with a warning. A clock trained on
#'   one tissue gives a warning that names alternatives.
#' @import minfi
#' @export
#'
#' @examples
#' data("mSet_normalized")
#' ageprediction(mSet_normalized,clock_name='Garma')

ageprediction<-function(object,clock_name='Garma',predict_age=TRUE,beta_source=object){
  if (predict_age==TRUE && !is.null(clock_name)){
    clock <- age_clock_info(clock_name)

    beta_values<-minfi::getBeta(beta_source)
    missing_samples <- setdiff(colnames(object), colnames(beta_values))
    if (length(missing_samples) > 0) {
      stop("`beta_source` lacks samples of `object`: ",
           paste(missing_samples, collapse = ", "), call. = FALSE)
    }
    beta_values <- collapse_probe_replicates(beta_values[, colnames(object), drop = FALSE])

    #Predict age
    res <- as.data.frame(methylclock::methylclock(beta_values, clocks = clock_name,
                                                  storage = "memory"))
    predicted_age <- as.numeric(res[[clock_name]])[match(colnames(object), res$id)]
    if (all(is.na(predicted_age))) {
      warning("The ", clock_name, " clock could not be estimated for these data ",
              "(e.g. too many of its CpGs are missing); predictedAge is NA.",
              call. = FALSE)
    }
    if (!is.null(clock$note)) warning(clock$note, call. = FALSE)

    #Add the predicted age to the object metadata
    object$predictedAge<-predicted_age
    S4Vectors::metadata(object)$age_prediction <- clock

  }

  return(object)
}

# Clock information for ageprediction(): checks that the clock exists and
# estimates an age, and returns its tissue, unit and a note for tissue-specific
# clocks.
age_clock_info <- function(clock_name) {
  clocks <- methylclock::clock_list()
  age_targets <- c("chronological", "phenotypic", "causal", "gestational")
  age_clocks <- clocks$name[clocks$target %in% age_targets]
  if (length(clock_name) != 1 || !clock_name %in% age_clocks) {
    stop("`clock_name` must be one methylclock clock that estimates an age: ",
         paste(sort(age_clocks), collapse = ", "),
         ". See methylclock::clock_list().", call. = FALSE)
  }
  info <- methylclock::clock_info(clock_name)
  unit <- if (info$target == "gestational" || startsWith(clock_name, "NEO")) "weeks" else "years"
  tissue <- if (is.na(info$tissue)) "tissue not specified" else info$tissue
  note <- NULL
  if (!grepl("multi", tissue)) {
    note <- paste0("The ", clock_name, " clock was trained on ", tissue, " samples; ",
                   "its predictions for other tissues are unreliable. For other tissues, choose ",
                   "another clock with `age_clock` in config.R, e.g. Horvath or AltumAge ",
                   "(multi-tissue), skinHorvath (skin and blood) or PedBE (buccal cells, ",
                   "children); see methylclock::clock_list().")
  }
  list(clock = clock_name, tissue = tissue, unit = unit,
       platform = paste(info$platform, collapse = "/"), source = info$source,
       license = info$license, note = note)
}

# Reduce EPICv2 probe names to their CpG name and average replicate probes of
# the same CpG, so that clocks find one value per CpG.
collapse_probe_replicates <- function(beta_values) {
  cpg <- sub("_.*$", "", rownames(beta_values))
  dup <- cpg %in% cpg[duplicated(cpg)]
  if (!any(dup)) {
    rownames(beta_values) <- cpg
    return(beta_values)
  }
  sums <- rowsum(beta_values[dup, , drop = FALSE], cpg[dup], reorder = FALSE, na.rm = TRUE)
  counts <- rowsum(1L * !is.na(beta_values[dup, , drop = FALSE]), cpg[dup], reorder = FALSE)
  out <- rbind(beta_values[!dup, , drop = FALSE], sums / counts)
  rownames(out) <- c(cpg[!dup], rownames(sums))
  out
}
