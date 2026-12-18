#' Find Differentially Methylated Regions (DMRs) -2
#'
#' This function identifies differentially methylated regions (DMRs) from beta values and a linear model.
#'
#' @title Find DMRs
#'
#' @param beta_values Beta values matrix.
#' @param model Linear model used for differential methylation analysis.
#' @param fdr False Discovery Rate threshold.
#' @param p.value P-value threshold (not recommended, use fdr).
#' @param bcutoff Beta value cutoff.
#' @param min.cpg Minimum number of CpGs in a DMR.
#' @param output_dir Path to folder to save results.
#' @param arraytype Type of array: "450K", "EPICv1" or "EPICv2" ("EPIC" is accepted for EPIC v1, with a warning). Sets DMRcate's annotation and the genome build of the gene names (hg19 for 450K and EPIC v1, hg38 for EPICv2).
#' @param pal Not used. Accepted so that existing `_targets.R` files keep working.
#
#'
#' @return A data.table containing the identified DMRs.
#'
#' @export
#' @import DMRcate
#' @import S4Vectors
#' @import GenomicRanges
#' @import data.table
#'
#'
# @examples
# # Example usage:
# data(beta_matrix)
# data(model)
# dmrs<-find_dmrs(beta_values = beta_matrix,model = model,pal=c("#1B9E77","#7570B3","#D95F02"),output_dir = './',arraytype='EPICv2')


find_dmrs<-function(beta_values,model,fdr = 0.01, p.value = "fdr", bcutoff = 0.05, min.cpg = 5,pal = NULL,output_dir='./',arraytype){

  array <- array_info(arraytype)
  contrast_names <- colnames(model$contrasts)

  # Step 1: prepare the CpGs, once for all contrasts (slow).
  # cpg.annotate() looks up the positions and, for EPICv2, remaps
  # cross-hybridising probes and averages the probes of the same CpG. Its result
  # has two parts:
  #   cpgs@betas   the prepared beta values (CpGs x samples)
  #   cpgs@ranges  the position of each CpG and its statistics for one contrast,
  #                here the first
  cpgs <- cpg.annotate(
    datatype = "array",
    object = beta_to_m(beta_values), # M-values, as in the DMP model (mod())
    what = "M",
    arraytype = array$dmrcate,
    epicv2Filter = "mean", # only used for EPICv2
    analysis.type = "differential",
    design = model$design,
    contrasts = TRUE,
    cont.matrix = model$contrasts,
    coef = contrast_names[1],
    fdr = fdr)

  # Step 2: fit the models for the other contrasts, with the same limma steps as
  # cpg.annotate(): M-values for the tests, beta values for the differences
  if (length(contrast_names) > 1) {
    fit_m <- limma::lmFit(minfi::logit2(cpgs@betas), model$design)
    fit_m <- limma::eBayes(limma::contrasts.fit(fit_m, model$contrasts))
    fit_beta <- limma::lmFit(cpgs@betas, model$design)
    fit_beta <- limma::contrasts.fit(fit_beta, model$contrasts)
  }

  dmr_tables <- list()
  for (contrast in contrast_names) {
    message("contrast: ", contrast)

    # Step 3: put the statistics of this contrast into cpgs. The first contrast
    # already has them, from step 1, so with a single contrast this is skipped.
    if (contrast != contrast_names[1]) {
      p <- unname(fit_m$p.value[, contrast])
      adj_p <- stats::p.adjust(p, method = "BH")
      cpgs@ranges$stat <- unname(fit_m$t[, contrast])
      cpgs@ranges$diff <- unname(fit_beta$coefficients[, contrast])
      cpgs@ranges$rawpval <- p
      cpgs@ranges$ind.fdr <- adj_p
      cpgs@ranges$is.sig <- adj_p < fdr
    }

    # Step 4: join neighbouring significant CpGs into DMRs and add the genes.
    # A contrast without significant CpGs or without DMRs adds no rows.
    if (!any(cpgs@ranges$is.sig, na.rm = TRUE)) next
    dmrs <- dmrcate(cpgs, lambda = 1000, C = 2, betacutoff = bcutoff, min.cpgs = min.cpg)
    if (length(dmrs@coord) == 0) next
    dmr_ranges <- extractRanges(dmrs, genome = array$genome)
    dmr_tables[[contrast]] <- data.table::data.table(as.data.frame(dmr_ranges), Contrast = contrast)
  }

  # No DMRs in any contrast: an empty table with the usual columns
  if (length(dmr_tables) == 0) {
    return(data.table::data.table(
      seqnames = character(), start = numeric(), end = numeric(), width = numeric(),
      strand = character(), no.cpgs = integer(), min_smoothed_fdr = numeric(),
      Stouffer = numeric(), HMFDR = numeric(), Fisher = numeric(), maxdiff = numeric(),
      meandiff = numeric(), overlapping.genes = character(), Contrast = character()))
  }
  data.table::rbindlist(dmr_tables)
}
