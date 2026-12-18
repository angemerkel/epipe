#' Construct Models and Contrasts with limma
#'
#' @description
#' This function is used to construct models and contrasts for differential expression analysis using limma.
#' It builds a design matrix based on the group variable and optional covariates, fits the linear model, and generates contrasts
#' for pairwise or singular group comparisons.
#'
#' @param object A matrix of beta values (probes x samples), or a `bigstatsr`
#'   FBM. The model is fitted on the M-values of these beta values.
#' @param betas_idx A matrix or data frame providing the indices for the beta values if object class is FBM.
#' @param group_var  A string specifying the column name for the grouping variable.
#' @param covs.formula Formula for specifying covariates in the model.
#' @param contrasts Optional string of semicolon-separated contrasts. If not provided, automatic contrasts are generated.
#' @param covs A character vector specifying additional covariates.
#' @param metadata The metadata or sample sheet.
#' @param set A boolean vector to subset the observations.
#' @param gr A character vector specifying group variables.
#' @param pairwise Logical indicating whether to create pairwise group comparisons (default: TRUE).
#' @param singular Logical indicating whether to create singular group comparisons (default: FALSE).
#' @param rename Character vector to rename the contrasts.
#'
#' @details
#' The beta values are converted to M-values (`minfi::logit2()`, equal to
#' `minfi::getM()`) and the linear model is fitted on the M-values: the
#' variance of beta values depends on the mean methylation, which goes against
#' limma's assumptions, while M-values largely remove this dependence (Du et
#' al. 2010, BMC Bioinformatics 11:587). Fitting on beta values is also valid,
#' but the M-value test is the usual recommendation, and DMRcate also tests
#' M-values. The coefficients of the fit are therefore differences in M-value;
#' `DMPextr()` reports them as `deltaM`, next to the difference in beta,
#' `deltaBeta`. Beta values closer than 1e-6 to 0 or 1 are set to 1e-6 or
#' 1 - 1e-6 first, with a warning, because they would give infinite M-values;
#' minfi's `betaThreshold` (`minfi::getBeta()`) and ChAMP's `champ.filter()`
#' do the same.
#'
#' @return A limma eBayes model, fitted on M-values.
#'
#' @export
#'
#' @import limma
#' @import data.table
#' @import bigstatsr
#' @import stringi
#'
#' @examples
#' data("beta_matrix")
#' data("samplesheet")
#' mod(beta_matrix,group_var='Condition',contrasts='Treated-Untreated',metadata=samplesheet)
#'
mod <- function(object, betas_idx = NULL, group_var = "Sample_Group", covs.formula = NULL,
                contrasts = NULL, covs = NULL, metadata, set = TRUE, gr = NULL, pairwise = TRUE,
                singular = FALSE, rename = NULL) {

  # Set row and column names for beta values
  if(class(object)[1] == "FBM"){
    beta_values <- object[]
    rownames(beta_values) <- betas_idx$rn
    colnames(beta_values) <- betas_idx$cn
    object<- beta_values
  }

  # Fit the model on M-values, not on beta values: the variance of beta values
  # depends on the mean methylation (small near 0 and 1), which goes against
  # limma's assumptions; M-values largely remove this dependence (Du et al.
  # 2010, BMC Bioinformatics 11:587). DMRcate tests on M-values too, so DMPs and
  # DMRs come from the same kind of test. Effect sizes are still reported and
  # filtered as differences in beta (see DMPextr()).
  object <- beta_to_m(object)


  # Convert metadata to data.table
  metadata <- data.table::setDT(as.data.frame(metadata))

  # Ensure group_var is a valid variable name
  if(!is.null(group_var)){
    if (!is.numeric(unlist(metadata[,.SD,.SDcols=group_var]))) metadata[, c(group_var) := lapply(.SD, function(x) make.names(x)), .SDcols = c(group_var)]
  }
  # Subset metadata based on 'set'
  metadata <- subset(metadata, set)
  metadata <- droplevels(metadata)

  # Build design matrix
  if (is.null(covs.formula)) {
    if (!is.null(covs) & length(covs) > 0) covs.formula <- paste0("+", paste0(covs, collapse = " + ", sep = ""))

    design <- model.matrix(
      formula(
        paste("~ 0 +", paste0(group_var), covs.formula, sep = " ")
      ),
      data = metadata
    )
  } else {
    design <- model.matrix(formula(covs.formula), data = metadata)
    group_var <- names(attributes(design)$contrasts[1])
  }

  colnames(design) <- make.names(colnames(design))

  # Remove group_var prefix
  out <- tryCatch(
    {
      if (!is.null(rename)) {
        colnames(design) <- rename
      } else {
        colnames(design) <- stringi::stri_replace_all_fixed(colnames(design), group_var, "", vectorize_all = FALSE)
      }
    },
    error = function(cond) {
      colnames(design) <- stringi::stri_replace_all_fixed(colnames(design), group_var, "", vectorize_all = FALSE)
      message(cond)
    }
  )


  # Fit linear model
  fit <- limma::lmFit(object, design)

  # Generate contrasts
  cols <- with(metadata,unique(get(group_var)))
  cont_sing = cont_pair = gr_cont_sing = gr_cont_pair = NULL

  if (pairwise) {
    cont_pair <- apply(combn(cols, 2), 2, function(x) paste(x, collapse = "-"))

    if (!is.null(gr)) {
      gr_cols <- sapply(gr, function(x) contgroup(x, colnames(design)))
      gr_cont_pair <- apply(combn(gr_cols, 2), 2, function(x) paste(x, collapse = "-"))
    }
  }

  if (singular) {
    cont_sing <- apply(combn(cols, length(cols) - 1), 2, function(x) {
      var <- setdiff(cols, x)
      group <- contgroup(group_var, levels = x)
      contrast <- paste0(var, "-", group)
      return(contrast)
    })

    if (!is.null(gr)) {
      gr_cols <- sapply(gr, function(x) contgroup(x, colnames(design)))
      gr_cont_sing <- apply(combn(gr_cols, length(gr_cols) - 1), 2, function(x) {
        var <- setdiff(gr_cols, x)
        group <- contgroup(group_var, levels = x)
        contrast <- paste0(var, "-", group)
        return(contrast)
      })
    }
  }

  cont <- c(cont_sing, cont_pair)
  gr_cont <- c(gr_cont_sing, gr_cont_pair)

  if (is.null(contrasts)) {
    contrasts <- c(cont, gr_cont)
  } else {
    contrasts <- unlist(strsplit(contrasts, ";"))
  }

  contMatrix <- limma::makeContrasts(
    contrasts = contrasts,
    levels = colnames(design)
  )

  # Rename contrasts
  if (!is.null(gr)) colnames(contMatrix) <- stringi::stri_replace_all_fixed(colnames(contMatrix), gr_cols, gr, vectorize_all = FALSE)

  large <- colnames(contMatrix) %in% c(cont_sing, gr_cont_sing)
  colnames(contMatrix)[large] <- sapply(
    colnames(contMatrix)[large], function(x) paste0("sing_", strsplit(x, "-")[[1]][1])
  )

  # Fit model and return eBayes model
  fit2 <- limma::contrasts.fit(fit, contMatrix)
  fit2 <- limma::eBayes(fit2)
  rownames(fit2$cov.coefficients)
  return(fit2)
}

# Helper function to generate group contrasts
contgroup <- function(name, levels) {
  cols <- levels[grepl(name, levels, fixed = TRUE)]
  l <- length(cols)
  paste0("(", paste(cols, collapse = "+"), ")/", l)
}


#' Convert beta values to M-values
#'
#' M-values are `log2(beta / (1 - beta))` (`minfi::logit2()`). With minfi's
#' default beta values (no offset) this equals `log2(Meth / Unmeth)`, what
#' `minfi::getM()` returns from the signals. A beta value of exactly 0 or 1
#' would give an infinite M-value, so values closer than `margin` to 0 or 1
#' are set to `margin` or `1 - margin` first, with a warning.
#'
#' This is established practice, not epipe's own rule: minfi does the same
#' with the `betaThreshold` argument of `minfi::getBeta()` (also passed on by
#' `minfi::getM(type = "beta")`), and ChAMP's `champ.filter()` sets beta values
#' of 0 to 1e-6. Here the betas are already a matrix, so minfi's option can't
#' be used directly. With noob normalization (and funnorm, which runs noob)
#' every signal gets an offset, so beta values of exactly 0 or 1 don't occur.
#'
#' @param betas Matrix of beta values.
#' @param margin Smallest distance from 0 and 1 kept (default 1e-6, M-values
#'   within about +-20).
#'
#' @return Matrix of M-values.
#' @noRd
beta_to_m <- function(betas, margin = 1e-6) {
  betas <- as.matrix(betas)
  low <- which(betas < margin)
  high <- which(betas > 1 - margin)
  if (length(low) + length(high) > 0) {
    warning(length(low) + length(high), " beta values closer than ", margin,
            " to 0 or 1 were set to ", margin, " or 1 - ", margin,
            " before converting to M-values.", call. = FALSE)
    betas[low] <- margin
    betas[high] <- 1 - margin
  }
  minfi::logit2(betas)
}
