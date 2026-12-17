#' Preprocess Methylation Data
#'
#' Removes the probes that can't measure methylation reliably, predicts the sex of
#' the samples, and optionally removes the sex chromosomes.
#'
#' The filters are the same for 450K, EPIC v1 and EPICv2. They follow
#' [DMRcate::rmSNPandCH()] and use its reference data, and are applied in this order,
#' so that every removed probe is counted once:
#'
#' 1. Probes without a position in the genome.
#' 2. Probes that don't measure methylation at a cytosine (IDs other than `cg` and
#'    `ch`, e.g. `rs` genotype and `nv` variant probes).
#' 3. SNP probes: a SNP with a minor allele frequency above `snp_maf`, at most
#'    `snp_dist` bp from the CpG. Data: ExperimentHub `EH3130` (450K, EPIC v1) and
#'    `EH8568` (EPICv2). With `use_dbsnp = TRUE` also the common SNPs of dbSNP at the
#'    CpG or the single-base extension, from the array's annotation package (dbSNP
#'    147 for 450K and EPIC v1, 151 for EPICv2).
#' 4. Cross-reactive probes: the probe sequence also matches another place in the
#'    genome, with at least 47 bp. Data: ExperimentHub `EH3129` (450K, EPIC v1; Chen
#'    et al. 2013, Pidsley et al. 2016) and the `CH_BLAT` column of AnnotationHub
#'    `AH116484` (EPICv2; Peters et al. 2024).
#' 5. Probes on the sex chromosomes, if `remove_sex = TRUE`.
#'
#' The reference data are downloaded the first time they are needed.
#'
#' @param mSetSqn MethylSet object to be preprocessed.
#' @param remove_sex Logical, whether to remove sex chromosomes. Default is TRUE.
#' @param sexchr Vector of chromosome names representing sex chromosomes (default is c("chrX", "chrY")).
#' @param arraytype Type of array used for preprocessing. If provided, array-specific annotation is used.
#' @param sexplot_folder Path to save the sex plot
#' @param predict_sex Logical, whether to predict and plot sex. Default is TRUE.
#' @param snp_maf Minor allele frequency above which a SNP counts, from 0 to 0.05.
#'   Default is 0.01 (1%). A higher value keeps more probes.
#' @param snp_dist Largest distance in bp between the SNP and the CpG, from 0 to 10.
#'   Default is 2. Does not apply to the SNPs added by `use_dbsnp`.
#' @param use_dbsnp Logical, whether to also remove probes with a dbSNP SNP above
#'   `snp_maf`. Default is FALSE. DMRcate's data are nearly complete for SNPs above 5%,
#'   but miss many between 1% and 5%, mostly on EPIC v1.
#'
#' @return Preprocessed MethylSet object with predictedSex added in the colData().
#'   Its `metadata()` lists the removed probes: `removed_unmapped`, `removed_other`,
#'   `removed_Snps`, `removed_xreactive`, `removed_sex` (only if `remove_sex = TRUE`),
#'   and `preprocess` (all of them). `probe_filters` records the settings and the
#'   reference data.
#'
#' @references
#' Chen YA et al. (2013) Discovery of cross-reactive probes and polymorphic CpGs in
#' the Illumina Infinium HumanMethylation450 microarray. Epigenetics 8(2):203-209.
#'
#' Pidsley R et al. (2016) Critical evaluation of the Illumina MethylationEPIC
#' BeadChip microarray for whole-genome DNA methylation profiling. Genome Biology
#' 17:208.
#'
#' Peters TJ et al. (2024) Characterisation and reproducibility of the
#' HumanMethylationEPIC v2.0 BeadChip for DNA methylation profiling. BMC Genomics
#' 25:251.
#'
#' Zhou W, Laird PW, Shen H (2017) Comprehensive characterization, annotation and
#' innovative use of Infinium DNA methylation BeadChip probes. Nucleic Acids Research
#' 45(4):e22.
#'
#' @import minfi
#' @import grDevices
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data("mSet_normalized")
#' prep(mSet_normalized, arraytype = "EPICv2", sexplot_folder = "./")
#' }
#'
prep <- function(mSetSqn, remove_sex = TRUE, sexchr = c("chrX", "chrY"), arraytype = NULL,sexplot_folder= NULL,predict_sex=TRUE,
                 snp_maf = 0.01, snp_dist = 2, use_dbsnp = FALSE) {
  if (!is.numeric(snp_maf) || length(snp_maf) != 1 || is.na(snp_maf) || snp_maf < 0 || snp_maf > 0.05) {
    stop("`snp_maf` must be a number from 0 to 0.05 (5%).", call. = FALSE)
  }
  if (!is.numeric(snp_dist) || length(snp_dist) != 1 || is.na(snp_dist) || snp_dist < 0 || snp_dist > 10) {
    stop("`snp_dist` must be a number from 0 to 10 (bp).", call. = FALSE)
  }

  # Save the initial set of probe IDs
  probeID_start <- rownames(mSetSqn)

  # Step 0: Set array-specific annotation if not provided
  if (length(annotation(mSetSqn)) < 2) {
    # Determine array type if not provided
    if (is.null(arraytype)) {
      stop("`mSetSqn` has no array annotation: set `arraytype`.", call. = FALSE)
    }
    # Set array-specific annotation
    mSetSqn <- set_array_annotation(mSetSqn, arraytype)
  }

  # Step 1: Remove probes without a genome position (done by mapToGenome()) and
  # probes that don't measure methylation (e.g. rs and nv probes)
  mSetSqn <- minfi::mapToGenome(mSetSqn)
  probes <- rownames(mSetSqn)
  unmapped <- setdiff(probeID_start, probes)
  other <- probes[!grepl("^c[gh]", probes)]
  probes <- setdiff(probes, other)

  # Step 2: Remove probes with a SNP at or next to the CpG
  array <- array_info(annotation(mSetSqn)[["array"]])
  reference <- probe_filter_data(array$name)
  snps <- reference$snps
  is_close <- snps$distances >= reference$min_dist & snps$distances <= snp_dist
  snp_probes <- as.character(snps$probe[is_close & snps$mafs > snp_maf])
  snp_source <- reference$snp_source
  if (use_dbsnp) {
    dbsnp <- minfi::getAnnotation(mSetSqn, what = paste0("SNPs.", array$dbsnp, "CommonSingle"))
    is_common <- which(dbsnp$CpG_maf > snp_maf | dbsnp$SBE_maf > snp_maf)
    snp_probes <- union(snp_probes, rownames(dbsnp)[is_common])
    snp_source <- paste0(snp_source, "; dbSNP ", array$dbsnp, " common SNPs at the CpG or the next base")
  }
  snp_probes <- intersect(probes, snp_probes)
  probes <- setdiff(probes, snp_probes)

  # Step 3: Remove cross-reactive probes
  xreactive <- intersect(probes, reference$xreactive)
  probes <- setdiff(probes, xreactive)

  mSetSqn <- mSetSqn[probes, ]
  metadata(mSetSqn)$removed_unmapped <- unmapped
  metadata(mSetSqn)$removed_other <- other
  metadata(mSetSqn)$removed_Snps <- snp_probes
  metadata(mSetSqn)$removed_xreactive <- xreactive
  metadata(mSetSqn)$probe_filters <- list(
    snp_maf = snp_maf,
    snp_dist = snp_dist,
    use_dbsnp = use_dbsnp,
    snp_source = snp_source,
    xreactive_source = reference$xreactive_source,
    remove_sex = remove_sex
  )

  # Step 4: Sex prediction (needs the sex chromosomes) & removal
  if (predict_sex){
    mSetSqn$predictedSex <- minfi::getSex(mSetSqn, cutoff = -2)$predictedSex
    mSetSqn$predictedSex<-as.factor(mSetSqn$predictedSex)
    grDevices::png(file = paste0(sexplot_folder,"sex_estimation.png"))
    plotSex(addSex(minfi::mapToGenome(mSetSqn)))
    grDevices::dev.off()
  }


  # Check if sex chromosomes need to be removed
  if (remove_sex) {
    mSetSqn <- remove_sex_chromosomes(mSetSqn, sexchr)
  }

  # Save the final set of probe IDs
  probeID_end <- rownames(mSetSqn)

  # Capture the probes that were removed during preprocessing and add to metadata
  metadata(mSetSqn)$preprocess <- setdiff(probeID_start, probeID_end)

  # Return preprocessed MethylSet object
  return(mSetSqn)
}


# Load the SNPs near each probe and the cross-reactive probes of an array: the data
# DMRcate::rmSNPandCH() uses. `min_dist` is its smallest SNP distance: for 450K and
# EPIC v1, -1 is a SNP at the base next to the end of the probe.
probe_filter_data <- function(array) {
  hub <- ExperimentHub::ExperimentHub()
  if (array == "EPICv2") {
    manifest <- AnnotationHub::AnnotationHub()[["AH116484"]]
    list(
      snps = hub[["EH8568"]],
      min_dist = 0,
      snp_source = "DMRcate EPICv2 SNPs (ExperimentHub EH8568)",
      xreactive = rownames(manifest)[manifest$CH_BLAT == "Y"],
      xreactive_source = "Peters et al. 2024 (AnnotationHub AH116484, CH_BLAT)"
    )
  } else {
    list(
      snps = hub[["EH3130"]],
      min_dist = -1,
      snp_source = "DMRcate 450K and EPIC v1 SNPs (ExperimentHub EH3130)",
      xreactive = as.character(hub[["EH3129"]]),
      xreactive_source = "Chen et al. 2013, Pidsley et al. 2016 (ExperimentHub EH3129)"
    )
  }
}

# Helper function to remove sex chromosomes
remove_sex_chromosomes <- function(mSetSqn, sexchr) {
  probeID_start <- rownames(mSetSqn)
  # Get Annotation
  anno <- minfi::getAnnotation(mSetSqn)

  # Remove sex chromosomes
  anno <- anno[!(anno$chr %in% sexchr),]
  mSetSqn <- mSetSqn[rownames(anno),]
  sex_rm <- rownames(mSetSqn)
  metadata(mSetSqn)$removed_sex <- setdiff(probeID_start,rownames(mSetSqn))
  return(mSetSqn)
}
