#' Extract DMPs
#'
#' @description
#' This function processes a set of contrasts, extracts Differentially Methylated Positions (DMPs) using `limma::topTable`,
#' and adds gene annotation and methylation values. The function also filters DMPs based on mean methylation difference
#' and allows for saving the results to CSV files.
#'
#' The contrasts are processed one after another. The difference in mean
#' methylation is computed for all probes and contrasts at once as a matrix
#' product, so the beta values are read only once and no parallel workers are
#' started.
#'
#' @param fit A `limma` fit object (e.g., result from `lmFit()` or `eBayes()`).
#'   Its rows must be the probes of `ann` and the rows of the beta matrix, in
#'   the same order.
#' @param ContrastsDM Character vector of contrast names, columns of
#'   `fit$contrasts` (default: all contrasts).
#' @param p.value Threshold for the Benjamini-Hochberg adjusted p-value; only
#'   probes with an adjusted p-value at or below it are returned. Use 1 to
#'   return all probes.
#' @param beta_normalized A matrix of normalized beta values (probes x samples,
#'   with probe names as row names), or a `bigstatsr` FBM.
#' @param betas_idx For an FBM: a list with the probe names (`rn`) and sample
#'   names (`cn`) of its rows and columns.
#' @param mDiff Absolute mean methylation difference between groups to filter by.
#' @param ann Annotation with one row per probe and probe names as row names,
#'   e.g. from `minfi::getAnnotation()`. Required.
#' @param writedir Path prefix for the output files: each contrast is written to
#'   `paste0(writedir, contrast, ".csv")`.
#' @param writeOut Logical, whether to save results as CSV files (default: `TRUE`).
#' @param ncores Deprecated and ignored: contrasts are no longer processed in
#'   parallel.
#' @param columns Unused; kept for backward compatibility.
#'
#' @return A `data.frame` with one row per probe and contrast: the annotation
#'   columns, `rn` (the probe's row in the beta matrix), the `limma` statistics
#'   (`logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `B`), `Type` ("Hyper" or
#'   "Hypo" from `logFC`; replaces an annotation column of that name),
#'   `Contrast` and `diff_meanMeth`. `diff_meanMeth` is the difference of the
#'   mean beta values of the groups in the contrast, not adjusted for
#'   covariates in the model. Row names are the probe names, made unique
#'   across contrasts.
#'
#' @import data.table
#' @import limma
#' @import bigstatsr
#'
#' @export
#'
#
# @examples
#
# betas<-readRDS("data/beta_noob.rds")
# fit<-readRDS("data/fit2.rds")
# ann<-readRDS("data/ann.rds")
# DMPann <- DMPextr(fit = fit,                       # linear contrast model
#                   ContrastsDM = ContrastsDM,          # contrasts
#                   p.value = 0.01,                      # filter significantly different probes based on adjusted p.value
#                   beta_normalized = beta_noob,        # extract mean group betas
#                   mDiff = 0.5,                        # select mean methylation differences
#                   ann = ann,                          # annotate positions (CGI, RefGene, etc)
#                   writeOut = FALSE)                    # write output to file
DMPextr <- function(
    fit, ContrastsDM = colnames(fit$contrasts), p.value, beta_normalized, betas_idx = NULL,
    mDiff, ann = NULL, writedir = "analysis/DMP_", writeOut = TRUE, ncores = NULL, columns = TRUE
) {

  if (is.null(ann)) {
    stop("`ann` is required: an annotation with one row per probe and probe ",
         "names as row names, e.g. from minfi::getAnnotation().", call. = FALSE)
  }
  if (!is.null(ncores)) {
    warning("`ncores` is ignored: DMPextr() no longer runs contrasts in parallel.",
            call. = FALSE)
  }

  # Beta values: an in-memory matrix or a bigstatsr FBM; the annotation is put
  # in the order of the beta rows
  is_fbm <- inherits(beta_normalized, "FBM")
  if (is_fbm) {
    probes <- betas_idx$rn
  } else {
    beta_normalized <- as.matrix(beta_normalized)
    probes <- rownames(beta_normalized)
  }
  ann <- ann[probes, ]
  # A Bioconductor DataFrame (e.g. from minfi::getAnnotation()) has no direct
  # conversion to data.table; setDT() converts the data.frame in place, without
  # the extra copy as.data.table() makes (the annotation has ~900k rows)
  ann <- data.table::setDT(as.data.frame(ann), keep.rownames = "ProbeID")
  ann$rn <- 1:nrow(ann)

  # topTable() and the beta rows are matched to the fit by position, so the
  # probes must be in the same order everywhere
  fit_probes <- rownames(fit$coefficients)
  if (nrow(fit$coefficients) != nrow(ann) ||
      (!is.null(fit_probes) && !identical(fit_probes, ann$ProbeID))) {
    stop("The probes of `fit` do not match the rows of the beta matrix and ",
         "`ann` (same probes in the same order).", call. = FALSE)
  }
  if (NCOL(beta_normalized) != nrow(fit$design)) {
    stop("The beta matrix has ", NCOL(beta_normalized), " samples, the design of `fit` ",
         nrow(fit$design), ".", call. = FALSE)
  }

  # Difference in mean methylation for all probes and contrasts: each column of
  # weights gives, per sample, its contrast coefficient divided by the size of
  # its group, so betas %*% weights is the contrast of the group means
  weights <- vapply(ContrastsDM, function(contrast) {
    coefs <- fit$contrasts[, contrast]
    coefs <- coefs[coefs != 0]
    groups <- fit$design[, names(coefs), drop = FALSE]
    as.vector(groups %*% (coefs / colSums(groups != 0)))
  }, numeric(nrow(fit$design)))
  weights <- matrix(weights, ncol = length(ContrastsDM))
  diffs <- if (is_fbm) {
    bigstatsr::big_prodMat(beta_normalized, weights)
  } else {
    beta_normalized %*% weights
  }

  stats_columns <- c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")
  probe_names <- character()
  results <- vector("list", length(ContrastsDM))
  for (k in seq_along(ContrastsDM)) {
    contrast <- ContrastsDM[k]

    # Extract DMPs using limma::topTable; "rn" is each probe's row in betas
    tt <- limma::topTable(fit, coef = contrast, number = Inf,
                          genelist = data.frame(rn = ann$rn), p.value = p.value)
    if (nrow(tt) == 0) {
      # topTable() returns no statistics columns when no probe passes p.value
      warning("No DMP found for contrast: ", contrast, call. = FALSE)
      tt <- data.frame(rn = integer(), sapply(stats_columns, function(x) numeric(),
                                              simplify = FALSE))
    }

    DMP_1 <- cbind(ann[tt$rn], data.table::as.data.table(tt[, stats_columns]))

    # Add a "Type" column based on logFC
    DMP_1$Type <- "Hyper"
    DMP_1$Type[which(DMP_1$logFC < 0)] <- "Hypo"

    DMP_1$Contrast <- rep(contrast, nrow(DMP_1))
    DMP_1$diff_meanMeth <- diffs[tt$rn, k]

    # Filter for absolute methylation difference
    keep <- which(abs(DMP_1$diff_meanMeth) >= mDiff)
    DMP_1 <- DMP_1[keep]

    # Write output file
    if (writeOut == TRUE) {
      file <- paste0(writedir, contrast, ".csv")
      message("writing ", file)
      data.table::fwrite(DMP_1, file = file)
    }

    probe_names <- c(probe_names, rownames(tt)[keep])
    results[[k]] <- DMP_1
  }

  res <- data.table::rbindlist(results)
  rm(results)
  data.table::setDF(res)
  rownames(res) <- make.unique(probe_names, sep = "")
  res
}
