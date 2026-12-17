#' Cell type Deconvolution
#'
#' Estimates the proportions of six blood cell types and a leukocyte fraction
#' for every sample, from DNA methylation data of 450K, EPIC v1 or EPICv2 arrays.
#'
#' The cell types are estimated with the adult blood reference of the
#' FlowSorted.Blood.EPIC package, so they are only meaningful for blood samples.
#' The leukocyte fraction comes from a separate method of the sesame package,
#' made for estimating the infiltration of immune cells in solid tissue.
#'
#' @param raw_object The input raw RGChannelSet.
#' @param object MehtylSet object with normalized data.
#' @param arraytype Vector containing the name of the array platform. Options: "450K", "EPICv1", "EPICv2" ("EPIC" is accepted for EPIC v1, with a warning).
#'
#' @return `object` with the estimates as new columns of its `colData()`: one per
#'   cell type and `leuk.prop` (leukocyte fraction). The parameters of both
#'   estimates are recorded in `metadata()$cell_types` and
#'   `metadata()$leukocyte_fraction`: whether they were estimated, the function,
#'   the package version, the reference, and how it was used.
#'
#' @import FlowSorted.Blood.EPIC
#' @import sesame
#' @import minfi
#'
#' @export
#' @examples
#' data(rgSet)
#' data("mSet_normalized")
#' deconvoluted<-celldeconvolution(rgSet,mSet_normalized,arraytype='EPICv2')
#' colData(deconvoluted)
#' S4Vectors::metadata(deconvoluted)$cell_types


celldeconvolution<-function(raw_object, object, arraytype){
  array <- array_info(arraytype)

  # Step 1: proportions of blood cell types. The reference is named here, not
  # left to the defaults of the package, so that they can't change unnoticed.
  cell_types <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")
  cell_types_record <- list(
    estimated = TRUE,
    method = "FlowSorted.Blood.EPIC::estimateCellCounts2()",
    version = as.character(utils::packageVersion("FlowSorted.Blood.EPIC")),
    reference = "adult blood (FlowSorted.Blood.EPIC, EPIC v1 arrays)",
    probes = "IDOL",
    normalization = "preprocessNoob",
    cell_types = cell_types
  )

  if (array$name %in% c("EPICv1", "450K")){
    cell.type.prop <- estimateCellCounts2(
      raw_object,
      compositeCellType = "Blood",
      referencePlatform = "IlluminaHumanMethylationEPIC",
      processMethod = "preprocessNoob",
      probeSelect = "IDOL",
      cellTypes = cell_types)$prop

  } else if (array$name == 'EPICv2'){
    # estimateCellCounts2() doesn't support EPICv2: use the same reference with
    # the IDOL CpGs that are on the array, one averaged value per CpG
    MSet <-preprocessNoob(raw_object)
    Betas<-getBeta(MSet)
    Betas<- sesame::betasCollapseToPfx(Betas)

    idol <- FlowSorted.Blood.EPIC::IDOLOptimizedCpGs
    idol_used <- idol[which(idol %in% rownames(Betas))]
    cell.type.prop <- projectCellType_CP(
      Betas[idol_used, ],
      FlowSorted.Blood.EPIC::IDOLOptimizedCpGs.compTable[idol_used, cell_types],
      contrastWBC = NULL, nonnegative = TRUE,
      lessThanOne = FALSE
    )
    cell_types_record$method <- "FlowSorted.Blood.EPIC::projectCellType_CP()"
    cell_types_record$cpgs_used <- length(idol_used)
    cell_types_record$cpgs_total <- length(idol)
  }

  # Step 2: leukocyte fraction (sesame), from the normalized beta values
  beta_values<-minfi::getBeta(object)

  # Download the reference data on first use (sesameDataCache skips data that is already cached)
  sesameData::sesameDataCache("leukocyte.betas")

  # sesame has no EPICv2 reference: its EPIC reference is used, with the probe
  # names reduced to their CpG name
  if (array$name == 'EPICv2') rownames(beta_values)<- sub("_.*$", "", rownames(beta_values))
  leuk.prop<-estimateLeukocyte(beta_values,platform=array$sesame)

  # Step 3: add the estimates to the sample data, and record how they were made
  dtf<-data.frame(cbind(cell.type.prop,leuk.prop))
  object@colData<-cbind(object@colData,dtf)
  S4Vectors::metadata(object)$cell_types <- cell_types_record
  S4Vectors::metadata(object)$leukocyte_fraction <- list(
    estimated = TRUE,
    method = "sesame::estimateLeukocyte()",
    version = as.character(utils::packageVersion("sesame")),
    platform = array$sesame
  )

  return(object)
}
